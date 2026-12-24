#include "openmc/ray_surface_hits.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iterator>
#include <limits>
#include <string>

#include <fmt/format.h>

#include "openmc/constants.h"
#include "openmc/error.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/particle.h"
#include "openmc/simulation.h"
#include "openmc/surface.h"
#include "openmc/vector.h"

namespace openmc {

bool ray_surface_hits_enabled {false};

namespace {

struct RaySurfaceHit {
  Position r;
  Direction u;
  int32_t cell_id;
  int32_t mesh_cell_id;
  int32_t surface_id;
  int32_t mesh_surface_id;
  double t_hit;
};

std::FILE* ray_file {nullptr};
std::string ray_filename;
uint64_t rays_written {0};
thread_local bool collecting {false};
thread_local vector<RaySurfaceHit> ray_hits;
thread_local fmt::memory_buffer ray_buffer;

// OpenMC's signed surface indices use one-based indexing, unlike user IDs.
int32_t surface_id(int32_t index)
{
  return index == SURFACE_NONE ? -1 : model::surfaces[std::abs(index) - 1]->id_;
}

} // namespace

void open_ray_surface_hits()
{
  const char* filename = std::getenv("OPENMC_RAY_SURFACE_HITS");
  if (filename == nullptr || filename[0] == '\0')
    return;

  ray_filename = filename;
#ifdef OPENMC_MPI
  if (mpi::n_procs > 1) {
    std::filesystem::path path {ray_filename};
    ray_filename =
      (path.parent_path() / fmt::format("{}_p{}{}", path.stem().string(),
                              mpi::rank, path.extension().string()))
        .string();
  }
#endif

  // Refuse to overwrite an existing ray log, including on an accidental rerun.
  ray_file = std::fopen(ray_filename.c_str(), "wx");
  if (!ray_file)
    fatal_error("Could not create ray surface log: " + ray_filename);
  std::setvbuf(ray_file, nullptr, _IOFBF, 1024 * 1024);
  rays_written = 0;

  const char* header =
    "batch,generation,particle,track,segment,cast,particle_type,cell_id,"
    "mesh_cell_id,material_id,origin_x,origin_y,origin_z,dir_x,dir_y,dir_z,"
    "energy,weight,on_surface_id,surface_id,mesh_surface_id,t_hit,"
    "travel_distance,event,boundary_surface_id\n";
  if (std::fputs(header, ray_file) == EOF)
    fatal_error("Could not write ray surface log header: " + ray_filename);
  ray_surface_hits_enabled = true;
}

void close_ray_surface_hits()
{
  if (!ray_file)
    return;

  int status = std::fclose(ray_file);
  ray_file = nullptr;
  ray_surface_hits_enabled = false;
  if (status != 0)
    fatal_error("Could not flush ray surface log: " + ray_filename);
  write_message(
    fmt::format("Wrote {} mesh ray queries to {}", rays_written, ray_filename));
}

void begin_ray_surface_hits()
{
  if (!ray_file)
    return;
  ray_hits.clear();
  collecting = true;
}

void record_ray_surface_hit(Position r, Direction u, int32_t cell_id,
  int32_t mesh_cell_id, int32_t surface_id, int32_t mesh_surface_id,
  double t_hit)
{
  if (!ray_file || !collecting)
    return;
  if (surface_id < 0)
    t_hit = std::numeric_limits<double>::infinity();
  ray_hits.push_back(
    {r, u, cell_id, mesh_cell_id, surface_id, mesh_surface_id, t_hit});
}

void write_ray_surface_hits(
  Particle& p, double travel_distance, TransportEvent event)
{
  if (!ray_file)
    return;
  collecting = false;
  ray_buffer.clear();

  const char* outcome = event == TransportEvent::COLLISION ? "collision"
                        : event == TransportEvent::SURFACE_CROSSING ? "surface"
                                                                    : "cutoff";
  int32_t material_id =
    p.material() == MATERIAL_VOID ? -1 : model::materials[p.material()]->id_;
  int32_t on_surface_id = surface_id(p.surface());
  int32_t boundary_surface_id = surface_id(p.boundary().surface());
  for (size_t i = 0; i < ray_hits.size(); ++i) {
    const auto& hit = ray_hits[i];
    fmt::format_to(std::back_inserter(ray_buffer),
      "{},{},{},{},{},{},{},{},{},{},"
      "{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},"
      "{:.17g},{:.17g},{},{},{},{:.17g},{:.17g},{},{}\n",
      simulation::current_batch, simulation::current_gen, p.id(),
      p.n_tracks() - 1, p.n_event(), i, p.type().pdg_number(), hit.cell_id,
      hit.mesh_cell_id, material_id, hit.r.x, hit.r.y, hit.r.z, hit.u.x,
      hit.u.y, hit.u.z, p.E(), p.wgt(), on_surface_id, hit.surface_id,
      hit.mesh_surface_id, hit.t_hit, travel_distance, outcome,
      boundary_surface_id);
  }

  if (ray_buffer.size() != 0) {
#pragma omp critical(RaySurfaceHits)
    {
      if (std::fwrite(ray_buffer.data(), 1, ray_buffer.size(), ray_file) !=
          ray_buffer.size())
        fatal_error("Could not write ray surface log: " + ray_filename);
      rays_written += ray_hits.size();
    }
  }
  ray_hits.clear();
}

} // namespace openmc
