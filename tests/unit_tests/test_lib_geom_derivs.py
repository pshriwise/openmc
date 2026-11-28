from collections.abc import Mapping
from copy import deepcopy
import os
import xml.etree.ElementTree as ET

import numpy as np
import pytest

import openmc
import openmc.lib


@pytest.fixture(autouse=True)
def require_cross_sections():
    cross_sections = os.environ.get('OPENMC_CROSS_SECTIONS')
    if cross_sections is None:
        pytest.skip('OPENMC_CROSS_SECTIONS is not set')
    if not ET.parse(cross_sections).getroot().findall('library'):
        pytest.skip('OPENMC_CROSS_SECTIONS does not list any libraries')


@pytest.mark.parametrize('parameters', [('r',), ('x0', 'y0', 'z0', 'r')])
def test_geometry_derivative_results_and_reset(mpi_intracomm, parameters):
    openmc.reset_auto_ids()

    material = openmc.Material()
    material.add_nuclide('U235', 1.0)
    material.set_density('g/cm3', 10.0)

    surface = openmc.Sphere(r=1.0, boundary_type='vacuum')
    cell = openmc.Cell(fill=material, region=-surface)

    model = openmc.Model()
    model.geometry.root_universe = openmc.Universe(cells=[cell])
    model.materials.append(material)

    tally = openmc.Tally(tally_id=1)
    tally.estimator = 'collision'
    tally.filters = [openmc.CellFilter([cell])]
    tally.scores = ['flux']
    model.tallies.append(tally)

    geom_deriv = openmc.GeometricDerivative(tally, {surface: parameters}, id=1)
    model.geometry_derivatives = [geom_deriv]

    model.settings.batches = 3
    model.settings.inactive = 0
    model.settings.particles = 100
    model.settings.run_mode = 'fixed source'
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0))
    )
    model.settings.output = {'summary': False}

    with openmc.lib.TemporarySession(
        model, intracomm=mpi_intracomm, output=False
    ):
        geom_derivatives = openmc.lib.geometry_derivatives
        assert isinstance(geom_derivatives, Mapping)
        assert len(geom_derivatives) == 1

        deriv = geom_derivatives[1]
        assert isinstance(deriv, openmc.lib.GeometryDerivative)
        assert deriv.id == 1
        assert deriv.tally_id == tally.id
        assert deriv.surface_ids == [surface.id]
        assert deriv.tally is openmc.lib.tallies[tally.id]

        openmc.lib.simulation_init()
        batch_scores = []
        previous_sum = deriv.results[..., 1].copy()
        try:
            for _ in openmc.lib.iter_batches():
                current_sum = deriv.results[..., 1].copy()
                batch_scores.append(current_sum - previous_sum)
                previous_sum = current_sum
        finally:
            openmc.lib.simulation_finalize()
        if mpi_intracomm is None or mpi_intracomm.rank == 0:
            batch_scores = np.array(batch_scores)
            np.testing.assert_allclose(
                deriv.results[..., 2], (batch_scores**2).sum(axis=0))
            np.testing.assert_allclose(
                deriv.std_dev, batch_scores[:, :, :, 0].std(axis=0, ddof=1)
                / np.sqrt(len(batch_scores)), atol=1e-14)

        assert deriv.surface_parameters == {
            surface.id: list(geom_deriv.surface_parameters[surface])}
        assert deriv.results.shape == (len(parameters), 1, 5, 3)
        assert deriv.mean.shape == (len(parameters), 1)
        assert np.all(np.isfinite(deriv.results))
        assert deriv.num_realizations == model.settings.batches
        if mpi_intracomm is None or mpi_intracomm.rank == 0:
            assert np.any(deriv.mean != 0.0)
            assert np.all(np.isfinite(deriv.std_dev))

        deriv.reset()
        assert deriv.num_realizations == 0
        assert np.all(np.isinf(deriv.std_dev))
        assert np.all(deriv.results == 0.0)

        openmc.lib.run(output=False)
        openmc.lib.reset()
        assert np.all(deriv.results == 0.0)


@pytest.mark.parametrize('event_based', [False, True])
@pytest.mark.parametrize('reverse_surfaces', [False, True])
def test_multiple_surfaces(sphere_model, mpi_intracomm, event_based,
                          reverse_surfaces):
    """Combined derivatives must retain each surface's independent results."""
    openmc.reset_auto_ids()
    model = deepcopy(sphere_model)
    material = model.materials[0]
    material.set_density('g/cm3', 10.0)
    # Deliberately choose IDs that differ from the internal surface indices.
    inner = openmc.Sphere(surface_id=17, r=1.0)
    outer = openmc.Sphere(surface_id=42, r=2.0, boundary_type='vacuum')
    cells = [openmc.Cell(fill=material, region=-inner),
             openmc.Cell(fill=material, region=+inner & -outer)]
    model.geometry = openmc.Geometry(cells)
    model.settings.batches = 3
    model.settings.event_based = event_based
    model.settings.output = {'summary': False}
    tally = openmc.Tally(
        filters=[openmc.CellFilter(cells),
                 openmc.EnergyFilter([0.0, 1.0e6, 20.0e6])],
        scores=['flux', 'total'], estimator='collision')
    model.tallies = [tally]

    parameters = [(outer, ['r', 'x0']), (inner, ['z0', 'r'])]
    if reverse_surfaces:
        parameters.reverse()
    combined = openmc.GeometricDerivative(tally, dict(parameters))
    separate = [openmc.GeometricDerivative(tally, {surface: params})
                for surface, params in parameters]
    model.geometry_derivatives = [combined, *separate]

    with openmc.lib.TemporarySession(
        model, intracomm=mpi_intracomm, output=False
    ):
        derivative = openmc.lib.geometry_derivatives[combined.id]
        assert derivative.surface_ids == [s.id for s, _ in parameters]
        assert list(derivative.surface_parameters.items()) == [
            (s.id, params) for s, params in parameters]

        openmc.lib.run(output=False)

        assert derivative.results.shape == (4, 8, 5, 3)
        assert np.all(np.isfinite(derivative.results))
        for i, ((_, params), single) in enumerate(
                zip(parameters, separate)):
            reference = openmc.lib.geometry_derivatives[single.id]
            np.testing.assert_allclose(
                derivative.results[2*i:2*i + 2], reference.results)
            if mpi_intracomm is None or mpi_intracomm.rank == 0:
                assert np.any(reference.mean[params.index('r')] != 0.0)

        derivative.reset()
        assert np.all(derivative.results == 0.0)
        if mpi_intracomm is None or mpi_intracomm.rank == 0:
            assert np.any(reference.mean != 0.0)
        openmc.lib.reset()
        assert all(np.all(d.results == 0.0)
                   for d in openmc.lib.geometry_derivatives.values())


@pytest.mark.parametrize('reduce_tallies', [True, False])
def test_geometry_derivative_statistics(mpi_intracomm, reduce_tallies):
    """Known batch scores exercise normalization, moments, MPI, and resets."""
    surface = openmc.Sphere(r=1.0, boundary_type='vacuum')
    # Collision tallies in void receive no transport scores. Inject known raw
    # batch values to test accumulation independently of derivative scoring.
    model = openmc.Model(geometry=openmc.Geometry([
        openmc.Cell(region=-surface)]))
    tally = openmc.Tally(scores=['flux', 'total'], estimator='collision')
    model.tallies = [tally]
    geom_deriv = openmc.GeometricDerivative(tally, {surface: ['r', 'x0']})
    model.geometry_derivatives = [geom_deriv]
    model.settings.run_mode = 'fixed source'
    model.settings.batches = 4
    model.settings.particles = 8
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point(), strength=7.0)
    model.settings.output = {'summary': False, 'tallies': False}
    model.settings.statepoint = {'batches': []}
    model.settings.no_reduce = not reduce_tallies
    size = 1 if mpi_intracomm is None else mpi_intracomm.size
    rank = 0 if mpi_intracomm is None else mpi_intracomm.rank

    # Include zero-mean, constant-zero, and constant-nonzero derivative bins.
    samples = np.array([[[-2., 0.], [3., 1.]],
                        [[0., 0.], [3., 2.]],
                        [[2., 0.], [3., 6.]]])
    scale = np.arange(1., 6.)
    with openmc.lib.TemporarySession(
        model, intracomm=mpi_intracomm, output=False
    ):
        openmc.lib.simulation_init()
        try:
            deriv = openmc.lib.geometry_derivatives[geom_deriv.id]
            assert deriv.num_realizations == 0
            assert np.all(np.isinf(deriv.std_dev))
            assert np.all(np.isnan(deriv.rel_err))
            all_samples = []
            for sample in samples:
                local_sample = sample * (rank + 1)
                deriv.results[..., 0] = (
                    local_sample[..., None] * scale
                    * (model.settings.particles // size) / 7.0)
                openmc.lib.next_batch()
                if reduce_tallies:
                    all_samples.append(sample * (size + 1) / 2)
                else:
                    all_samples.extend(sample * (r + 1) for r in range(size))
                expected = np.array(all_samples)
                assert deriv.num_realizations == len(expected)
                assert np.all(deriv.results[..., 0] == 0.)
                if rank == 0:
                    expected_mean = expected.mean(axis=0)
                    np.testing.assert_allclose(deriv.mean, expected_mean)
                    np.testing.assert_allclose(
                        deriv.results[..., 2],
                        ((expected[..., None] * scale)**2).sum(axis=0))
                    if len(expected) > 1:
                        expected_std_dev = (
                            expected.std(axis=0, ddof=1) / np.sqrt(len(expected)))
                        np.testing.assert_allclose(
                            deriv.std_dev, expected_std_dev)
                        nonzero = expected_mean != 0.0
                        np.testing.assert_allclose(
                            deriv.rel_err[nonzero],
                            expected_std_dev[nonzero]
                            / np.abs(expected_mean[nonzero]))
                    else:
                        assert np.all(np.isinf(deriv.std_dev))
                        assert np.all(np.isinf(
                            deriv.rel_err[expected_mean != 0.0]))
                    assert np.all(np.isnan(
                        deriv.rel_err[expected_mean == 0.0]))

            # Reset the derivative alone and verify its next realization uses
            # a fresh count even though the parent tally retains its history.
            deriv.reset()
            assert deriv.num_realizations == 0
            assert np.all(deriv.results == 0.)
            assert np.all(np.isinf(deriv.std_dev))
            assert np.all(np.isnan(deriv.rel_err))
            openmc.lib.next_batch()
            assert deriv.num_realizations == (1 if reduce_tallies else size)
            assert deriv.tally.num_realizations > deriv.num_realizations
            assert np.all(deriv.mean == 0.)
        finally:
            openmc.lib.simulation_finalize()
        openmc.lib.reset()
        assert deriv.num_realizations == 0
        assert np.all(deriv.results == 0.)


def test_geometry_derivative_inactive_batches(sphere_model, mpi_intracomm):
    model = deepcopy(sphere_model)
    model.settings.run_mode = 'eigenvalue'
    model.settings.inactive = 2
    model.settings.batches = 5
    model.settings.generations_per_batch = 2
    model.settings.output = {'summary': False}
    surface, = model.geometry.get_all_surfaces().values()
    surface.r = 10.0
    model.materials[0].set_density('g/cm3', 10.0)
    tally = openmc.Tally(scores=['flux'], estimator='collision')
    model.tallies = [tally]
    geom_deriv = openmc.GeometricDerivative(tally, {surface: ['r']})
    model.geometry_derivatives = [geom_deriv]

    with openmc.lib.TemporarySession(
        model, intracomm=mpi_intracomm, output=False
    ):
        openmc.lib.simulation_init()
        try:
            deriv = openmc.lib.geometry_derivatives[geom_deriv.id]
            for batch, _ in enumerate(openmc.lib.iter_batches(), start=1):
                expected = max(0, batch - model.settings.inactive)
                assert deriv.num_realizations == expected
                assert deriv.num_realizations == deriv.tally.num_realizations
                if expected == 0:
                    assert np.all(deriv.results == 0.)
                    assert np.all(np.isinf(deriv.std_dev))
        finally:
            openmc.lib.simulation_finalize()
