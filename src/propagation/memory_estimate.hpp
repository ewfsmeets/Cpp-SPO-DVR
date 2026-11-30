#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "grids/angular_grid.hpp"
#include "grids/spatial_grids.hpp"
#include "input/config.hpp"
#include "symmetry/grid_symmetry.hpp"

namespace spodvr {

// One large array of a run.
struct MemoryItem {
  std::string name;
  std::size_t values;  // number of values (per thread for the work arrays)
  std::size_t bytes;   // total size (all threads for the work arrays)
  std::string note;
  bool during_setup;        // allocated while the propagation is set up
  bool during_propagation;  // allocated during the time loop
};

// Expected memory of the large arrays, computed from the input before anything is allocated.
// Small tables (kinetic factors, rotational energies, analysis basis, S-matrix) and the FFT
// plans are not counted.
struct MemoryEstimate {
  std::vector<MemoryItem> items;
  std::size_t setup_bytes = 0;        // while the propagation is set up (potential and exp table together)
  std::size_t propagation_bytes = 0;  // during the time loop
  std::size_t peak_bytes = 0;         // the larger of the two
};

// The arrays of the run mode in config: for a potential-only run (6) the potential grid (with
// PESMorphing also the per-thread morphing work arrays of the set-up), otherwise also the
// exp(-i V dt) table, the wave functions and the per-thread work arrays of the propagation
// operators (n_threads OpenMP threads). The potential and the exp table hold the (x, y)
// representatives of the surface symmetry only; the symmetry maps are listed when they reduce
// anything, in every run mode.
[[nodiscard]] MemoryEstimate estimate_memory(const Config& config, const SpatialGrids& grids,
                                             const AngularGrid& angular, const GridSymmetry& symmetry, int n_threads);

// The same with the symmetry of the run (make_grid_symmetry).
[[nodiscard]] MemoryEstimate estimate_memory(const Config& config, const SpatialGrids& grids,
                                             const AngularGrid& angular, int n_threads);

}  // namespace spodvr
