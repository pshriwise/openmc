#ifndef OPENMC_RAY_SURFACE_HITS_H
#define OPENMC_RAY_SURFACE_HITS_H

#include <cstdint>

#include "openmc/position.h"

namespace openmc {

class Particle;
enum class TransportEvent;

//! Whether mesh ray output is enabled for the current simulation.
extern bool ray_surface_hits_enabled;

//! Enable CSV logging when OPENMC_RAY_SURFACE_HITS names an output file.
void open_ray_surface_hits();

//! Flush and close the ray log at simulation finalization.
void close_ray_surface_hits();

//! Start collecting the mesh ray queries for one particle transport event.
void begin_ray_surface_hits();

//! Store a mesh query's actual result, before choosing collision vs. boundary.
//! Surface IDs are user IDs, with -1 indicating no intersection.
void record_ray_surface_hit(Position r, Direction u, int32_t cell_id,
  int32_t mesh_cell_id, int32_t surface_id, int32_t mesh_surface_id,
  double t_hit);

//! Write every collected query with the pre-flight state and transport outcome.
void write_ray_surface_hits(
  Particle& p, double travel_distance, TransportEvent event);

} // namespace openmc

#endif // OPENMC_RAY_SURFACE_HITS_H
