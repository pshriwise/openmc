from collections.abc import Mapping
from ctypes import c_char_p, c_double, c_int, c_int32, c_size_t, POINTER
from weakref import WeakValueDictionary

import numpy as np
from numpy.ctypeslib import as_array

from openmc.exceptions import AllocationError, InvalidIDError
from . import _dll
from .core import _FortranObjectWithID
from .error import _error_handler
from .tally import tallies


__all__ = ['GeometryDerivative', 'geometry_derivatives']


_dll.openmc_get_geometry_derivative_index.argtypes = [
    c_int32, POINTER(c_int32)]
_dll.openmc_get_geometry_derivative_index.restype = c_int
_dll.openmc_get_geometry_derivative_index.errcheck = _error_handler
_dll.openmc_geometry_derivatives_size.restype = c_size_t
_dll.openmc_geometry_derivative_get_id.argtypes = [
    c_int32, POINTER(c_int32)]
_dll.openmc_geometry_derivative_get_id.restype = c_int
_dll.openmc_geometry_derivative_get_id.errcheck = _error_handler
_dll.openmc_geometry_derivative_get_n_realizations.argtypes = [
    c_int32, POINTER(c_int32)]
_dll.openmc_geometry_derivative_get_n_realizations.restype = c_int
_dll.openmc_geometry_derivative_get_n_realizations.errcheck = _error_handler
_dll.openmc_geometry_derivative_get_tally_id.argtypes = [
    c_int32, POINTER(c_int32)]
_dll.openmc_geometry_derivative_get_tally_id.restype = c_int
_dll.openmc_geometry_derivative_get_tally_id.errcheck = _error_handler
_dll.openmc_geometry_derivative_get_surface_ids.argtypes = [
    c_int32, POINTER(POINTER(c_int32)), POINTER(c_size_t)]
_dll.openmc_geometry_derivative_get_surface_ids.restype = c_int
_dll.openmc_geometry_derivative_get_surface_ids.errcheck = _error_handler
_dll.openmc_geometry_derivative_get_surface_parameters.argtypes = [
    c_int32, c_int32, POINTER(c_char_p)]
_dll.openmc_geometry_derivative_get_surface_parameters.restype = c_int
_dll.openmc_geometry_derivative_get_surface_parameters.errcheck = _error_handler
_dll.openmc_geometry_derivative_results.argtypes = [
    c_int32, POINTER(POINTER(c_double)), POINTER(c_size_t*4)]
_dll.openmc_geometry_derivative_results.restype = c_int
_dll.openmc_geometry_derivative_results.errcheck = _error_handler
_dll.openmc_geometry_derivative_reset.argtypes = [c_int32]
_dll.openmc_geometry_derivative_reset.restype = c_int
_dll.openmc_geometry_derivative_reset.errcheck = _error_handler


class GeometryDerivative(_FortranObjectWithID):
    """Geometry derivative stored internally.

    This class exposes a geometry derivative that is stored internally in the
    OpenMC library. To obtain a view of a geometry derivative with a given ID,
    use the :data:`openmc.lib.geometry_derivatives` mapping.

    Parameters
    ----------
    uid : int or None
        Unique ID of the geometry derivative.
    new : bool
        Geometry derivatives cannot be allocated through the C API. This
        argument must remain False when `index` is None.
    index : int or None
        Index in the geometry derivatives array.

    Attributes
    ----------
    id : int
        ID of the geometry derivative.
    mean : numpy.ndarray
        Batch-averaged geometry derivative results.
    num_realizations : int
        Number of accumulated realizations since the last reset. A realization
        is one batch, or one rank's batch when tally reduction is disabled.
    rel_err : numpy.ndarray
        Standard error divided by the absolute mean total derivative. NaN for
        bins with zero mean, including bins with no scores.
    results : numpy.ndarray
        Raw results with axes for geometric parameter, flattened tally bin,
        component, and statistic. Components are the total derivative,
        attenuation contribution, Jacobian contribution, df, and dj. Statistics
        are the current batch accumulator, sum, and sum of squares. Under MPI,
        accumulated statistics are available on the master rank, including
        when tally reduction is disabled.
    std_dev : numpy.ndarray
        Standard error of the mean total derivative. Infinite when fewer than
        two realizations have been accumulated.
    surface_ids : list of int
        IDs of the surfaces, in input order.
    surface_parameters : dict of int to list of str
        Mapping from surface IDs to parameter names. Flattening the values in
        insertion order gives the order of the first results axis.
    tally : openmc.lib.Tally
        Tally to which the geometry derivative is applied.
    tally_id : int
        ID of the tally to which the geometry derivative is applied.

    """
    __instances = WeakValueDictionary()

    def __new__(cls, uid=None, new=False, index=None):
        mapping = geometry_derivatives
        if index is None:
            if new:
                raise NotImplementedError(
                    'Geometry derivative allocation is not implemented.')
            index = mapping[uid]._index

        if index not in cls.__instances:
            instance = super().__new__(cls)
            instance._index = index
            cls.__instances[index] = instance

        return cls.__instances[index]

    @property
    def id(self):
        geom_deriv_id = c_int32()
        _dll.openmc_geometry_derivative_get_id(self._index, geom_deriv_id)
        return geom_deriv_id.value

    @property
    def tally_id(self):
        tally_id = c_int32()
        _dll.openmc_geometry_derivative_get_tally_id(self._index, tally_id)
        return tally_id.value

    @property
    def tally(self):
        return tallies[self.tally_id]

    @property
    def surface_ids(self):
        ids = POINTER(c_int32)()
        n = c_size_t()
        _dll.openmc_geometry_derivative_get_surface_ids(self._index, ids, n)
        return [ids[i] for i in range(n.value)]

    @property
    def surface_parameters(self):
        surface_parameters = {}
        for surface_id in self.surface_ids:
            parameters = c_char_p()
            _dll.openmc_geometry_derivative_get_surface_parameters(
                self._index, surface_id, parameters)
            surface_parameters[surface_id] = parameters.value.decode().split()
        return surface_parameters

    @property
    def results(self):
        data = POINTER(c_double)()
        shape = (c_size_t*4)()
        _dll.openmc_geometry_derivative_results(self._index, data, shape)
        return as_array(data, tuple(shape))

    @property
    def dJ(self):
        """Return the dJ component of the geometry derivative results."""
        return self.results[:, :, 2, 1]

    @property
    def datt(self):
        """Return the datt component of the geometry derivative results."""
        return self.results[:, :, 1, 1]

    @property
    def mean(self):
        n = self.num_realizations
        sum_ = self.results[:, :, 0, 1]
        if n > 0:
            return sum_ / n
        else:
            return sum_.copy()

    @property
    def num_realizations(self):
        n = c_int32()
        _dll.openmc_geometry_derivative_get_n_realizations(self._index, n)
        return n.value

    @property
    def std_dev(self):
        results = self.results
        n = self.num_realizations
        if n < 2:
            return np.full(results.shape[:2], np.inf)

        mean = results[:, :, 0, 1] / n
        variance = (results[:, :, 0, 2] / n - mean**2) / (n - 1)
        # Roundoff can produce a small negative variance for constant samples.
        return np.sqrt(np.maximum(variance, 0.0))

    @property
    def rel_err(self):
        mean = self.mean
        return np.divide(self.std_dev, np.abs(mean),
                         out=np.full(mean.shape, np.nan), where=mean != 0.0)

    def reset(self):
        """Reset geometry derivative results."""
        _dll.openmc_geometry_derivative_reset(self._index)


class _GeometryDerivativeMapping(Mapping):
    def __getitem__(self, key):
        index = c_int32()
        try:
            _dll.openmc_get_geometry_derivative_index(key, index)
        except (AllocationError, InvalidIDError) as e:
            raise KeyError(str(e))
        return GeometryDerivative(index=index.value)

    def __iter__(self):
        for i in range(len(self)):
            yield GeometryDerivative(index=i).id

    def __len__(self):
        return _dll.openmc_geometry_derivatives_size()

    def __repr__(self):
        return repr(dict(self))

    def __delitem__(self, key):
        raise NotImplementedError(
            "GeometryDerivative object remove not implemented")


geometry_derivatives = _GeometryDerivativeMapping()
