// Walk test with the library's internal assertions live. This executable
// compiles the library sources itself with NDEBUG undefined (see
// CMakeLists.txt), so the assert() calls in src/ run whatever the build type.
//
// What it checks. On a non-periodic axis of n cells the walk generates
// signed offsets from -(n-1) to n-1 on x (the table stores |i| and the walk
// adds the sign) and from -n to n-1 on y and z (stored as they are); from a
// target cell t, an offset lands outside the box whenever it is below -t or
// above n-1-t. The walks never test the box on those axes: they rely on the
// per-axis window, whose box part is [-t, n-1-t], to keep such offsets from
// reaching the cell lookup. Every walk asserts, before it reads a cell, that the cell lies in
// the box on every non-periodic axis. This test drives every walk from every
// target cell of many small grids, so a window that let one offset through
// would abort here.
//
// Which walks: nearestObject and nearestObjects (point and index forms), the
// radius walks of countObjects and closeObjects below and above the
// whole-cell gates (point and index forms), +inf radii, and the cell-grouped
// index batches (which need at least 100,000 indices, so the batch repeats
// the grid's objects). Grids: every combination of 1, 2, 3, 4 and 7 cells per
// axis with every periodic pattern (where the periodic sides are integer
// multiples of the shortest one, as the library requires), so n even and odd
// on both axis kinds, plus a few larger plain and mixed grids.
//
// Results are also compared with a brute force (counts, and the sets of
// indices), but the brute force here is plain, not hostile: the
// load-bearing comparisons are in test_meshgrid and test_periodic.

#undef NDEBUG

#include "meshsearch/MeshGrid.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <vector>

using meshsearch::MeshGrid;

namespace {

  const double inf = std::numeric_limits<double>::infinity();

  std::mt19937_64 rng(20261127);

  double uniform (const double a, const double b) { return std::uniform_real_distribution<double>(a, b)(rng); }

  void check (const bool ok, const char* const what)
  {
    if (ok) return;
    std::printf("FAILED: %s\n", what);
    std::abort();
  }

  struct Grid {
    std::vector<double> x, y, z;
    std::array<double, 3> L;
    std::array<bool, 3> periodic;
  };

  double dist_sq (const Grid& g, const size_t k, const double X, const double Y, const double Z)
  {
    const double q[3] = {X, Y, Z};
    const double p[3] = {g.x[k], g.y[k], g.z[k]};
    double s = 0.;
    for (int a=0; a<3; ++a) {
      double d = p[a]-q[a];
      if (g.periodic[a]) {
        if (d >= g.L[a]*0.5) d -= g.L[a];
        else if (d < -g.L[a]*0.5) d += g.L[a];
      }
      s += d*d;
    }
    return s;
  }

  std::vector<unsigned int> brute (const Grid& g, const double X, const double Y, const double Z, const double R,
                                   const long self)
  {
    std::vector<unsigned int> out;
    for (size_t k=0; k<g.x.size(); ++k)
      if (long(k) != self && dist_sq(g, k, X, Y, Z) <= R*R) out.push_back(static_cast<unsigned int>(k));
    return out;
  }

  // One grid with n[a] cells of side 1 per axis: limits [0, n[a]] and
  // cellsize 1 give exactly n[a] cells on periodic axes; on non-periodic axes
  // the grid may add cells, so the test reads the cell count back from it.
  void run (const std::array<int, 3>& n, const std::array<bool, 3>& periodic, const bool batches)
  {
    Grid g;
    g.periodic = periodic;
    for (int a=0; a<3; ++a) g.L[a] = n[a];
    const size_t nobj = std::max<size_t>(4, size_t(2*n[0]*n[1]*n[2]));
    for (size_t k=0; k<nobj; ++k) {
      g.x.push_back(uniform(0., g.L[0]));
      g.y.push_back(uniform(0., g.L[1]));
      g.z.push_back(uniform(0., g.L[2]));
    }
    MeshGrid::Options opt;
    opt.limits = std::array<std::array<double,2>,3>{{{{0., g.L[0]}}, {{0., g.L[1]}}, {{0., g.L[2]}}}};
    opt.periodic = periodic;
    const MeshGrid grid(g.x, g.y, g.z, 1., opt);
    const auto cells = grid.get_nCells();
    const auto lims = grid.get_lims();
    const double c = grid.get_cellsize();

    // Every target cell: its centre and a point near its lower corner. The
    // radii cover one shell, a few shells, every shell below the whole-cell
    // gates (which start at 6 to 12 cell sides), above them, and +inf.
    const double radii[] = {0.7*c, 1.6*c, 3.3*c, 7.*c, 13.*c, inf};
    std::vector<unsigned int> got;
    for (unsigned int i=0; i<cells[0]; ++i)
      for (unsigned int j=0; j<cells[1]; ++j)
        for (unsigned int k=0; k<cells[2]; ++k)
          for (const double f : {0.5, 0.01}) {
            const double X = lims[0][0]+(i+f)*c, Y = lims[1][0]+(j+f)*c, Z = lims[2][0]+(k+f)*c;
            if (!grid.contains(X, Y, Z)) continue;
            const unsigned int nearest = grid.nearestObject(X, Y, Z);
            double best = inf;
            for (size_t q=0; q<nobj; ++q) best = std::min(best, dist_sq(g, q, X, Y, Z));
            check(dist_sq(g, nearest, X, Y, Z) == best, "nearestObject is a nearest object");
            got = grid.nearestObjects(static_cast<unsigned int>(nobj), X, Y, Z);
            check(got.size() == nobj, "nearestObjects returns every object");
            for (const double R : radii) {
              const auto want = brute(g, X, Y, Z, R, -1);
              check(grid.countObjects(X, Y, Z, R) == want.size(), "countObjects matches the brute force");
              got = grid.closeObjects(X, Y, Z, R);
              std::sort(got.begin(), got.end());
              check(got == want, "closeObjects matches the brute force");
            }
          }

    // Index forms from every object, so every cell holding an object is a
    // target with a query point anywhere in it.
    for (unsigned int q=0; q<nobj; ++q) {
      grid.nearestObject(q);
      got = grid.nearestObjects(static_cast<unsigned int>(nobj-1), q);
      check(got.size() == nobj-1, "nearestObjects (index) returns every other object");
      for (const double R : radii) {
        const auto want = brute(g, g.x[q], g.y[q], g.z[q], R, long(q));
        check(grid.countObjects(q, R) == want.size(), "countObjects (index) matches the brute force");
        got = grid.closeObjects(q, R);
        std::sort(got.begin(), got.end());
        check(got == want, "closeObjects (index) matches the brute force");
      }
    }

    // Cell-grouped index batches (plain grids only use them): at least
    // 100,000 indices, the grid's objects repeated.
    if (!batches) return;
    std::vector<unsigned int> indices;
    while (indices.size() < 100000)
      for (unsigned int q=0; q<nobj; ++q) indices.push_back(q);
    for (const double R : {0.7*c, 1.6*c, 3.3*c}) {
      const auto counts = grid.countObjects(indices, R);
      const auto batch = grid.closeObjects(indices, R);
      for (unsigned int q=0; q<nobj; ++q) {
        const auto want = brute(g, g.x[q], g.y[q], g.z[q], R, long(q));
        check(counts[q] == want.size(), "grouped countObjects matches the brute force");
        got.assign(batch.indices.begin()+std::ptrdiff_t(batch.offsets[q]),
                   batch.indices.begin()+std::ptrdiff_t(batch.offsets[q+1]));
        std::sort(got.begin(), got.end());
        check(got == want, "grouped closeObjects matches the brute force");
      }
    }
  }

}

int main ()
{
  const int sizes[] = {1, 2, 3, 4, 7};
  size_t grids = 0;
  for (int pattern=0; pattern<8; ++pattern) {
    const std::array<bool, 3> periodic = {(pattern & 1) != 0, (pattern & 2) != 0, (pattern & 4) != 0};
    for (const int nx : sizes)
      for (const int ny : sizes)
        for (const int nz : sizes) {
          // The library requires every periodic side to be an integer
          // multiple of the shortest periodic one.
          const int n[3] = {nx, ny, nz};
          int shortest = 0;
          for (int a=0; a<3; ++a) if (periodic[a] && (shortest == 0 || n[a] < shortest)) shortest = n[a];
          bool valid = true;
          for (int a=0; a<3; ++a) if (periodic[a] && n[a]%shortest != 0) valid = false;
          if (!valid) continue;
          run({nx, ny, nz}, periodic, pattern == 0 && nx*ny*nz <= 64);
          ++grids;
        }
  }
  run({9, 10, 11}, {false, false, false}, true);
  run({12, 9, 12}, {true, false, true}, false);
  run({10, 13, 8}, {false, true, false}, false);
  grids += 3;
  std::printf("walk debug: %zu grids, every target cell, assertions live: OK\n", grids);
  return 0;
}
