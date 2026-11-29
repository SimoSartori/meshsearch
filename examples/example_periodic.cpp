// A periodic box with meshsearch::MeshGrid: neighbours are found across the
// faces of the box, as if it repeated forever in every direction.
//
//   cmake -S . -B build && cmake --build build
//   ./build/example_periodic

#include "meshsearch/MeshGrid.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <random>
#include <vector>

int main ()
{
  const std::size_t n = 5000;
  std::vector<double> X, Y, Z;
  std::mt19937 gen(42);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (std::size_t i=0; i<n; ++i) {
    X.push_back(unit(gen));
    Y.push_back(unit(gen));
    Z.push_back(unit(gen));
  }

  // Two objects on opposite sides of the x faces, 0.004 apart through the
  // boundary and 0.996 apart across the box.
  const unsigned int left = n;
  const unsigned int right = n+1;
  X.push_back(0.002); Y.push_back(0.5); Z.push_back(0.5);
  X.push_back(0.998); Y.push_back(0.5); Z.push_back(0.5);

  // A periodic axis needs its limits: they are the box, and the period is
  // hi-lo. Coordinates are not wrapped, so every point must already lie
  // within them. The periods must be whole multiples of the shortest one. The
  // flags are per axis, so a slab periodic in x and y only would be
  // {true, true, false}.
  const double cellsize = 2.*std::cbrt(1./double(n));
  meshsearch::MeshGrid::Options options;
  options.limits = std::array<std::array<double,2>,3>{{{0.,1.}, {0.,1.}, {0.,1.}}};
  options.periodic = {true, true, true};
  meshsearch::MeshGrid grid(X, Y, Z, cellsize, options);

  // The cell side used is the largest that fits a whole number of times into
  // the shortest period without exceeding the one asked for, so read it back.
  std::printf("cellsize asked %.6f, used %.6f, %ux%ux%u cells\n",
         cellsize, grid.get_cellsize(),
         grid.get_nCells()[0], grid.get_nCells()[1], grid.get_nCells()[2]);

  // The nearest object to `left` is `right`, through the x boundary.
  const unsigned int nearest = grid.nearestObject(left);
  std::printf("nearest to object %u: object %u (expected %u)\n", left, nearest, right);

  // Radii are not limited by the box: +inf returns every object once, each
  // at its nearest image.
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<unsigned int> all = grid.closeObjects(0.5, 0.5, 0.5, inf);
  std::printf("objects within +inf of the centre: %zu of %u\n", all.size(), grid.get_nObjects());

  // A ball around a point at the corner takes in objects from all eight
  // corners of the box.
  const std::vector<unsigned int> corner = grid.closeObjects(0., 0., 0., 0.1);
  std::printf("objects within 0.1 of the corner (0, 0, 0): %zu\n", corner.size());

  // Positions from a simulation can drift just outside the box, and nothing
  // is wrapped: a query point, like an object, must lie within the limits.
  // Reduce each coordinate modulo the period first; one that lands on hi is
  // accepted.
  const double lo = 0., hi = 1.;
  const std::vector<double> drifted = {-0.01, 0.5, 1.01};
  std::vector<double> wrapped;
  for (const double x : drifted) {
    const double w = std::fmod(x-lo, hi-lo);
    wrapped.push_back(w < 0. ? lo+w+(hi-lo) : lo+w);
  }
  const std::vector<double> middle(3, 0.5);
  const std::vector<std::uint8_t> outside = grid.contains(drifted, middle, middle);
  const std::vector<std::uint8_t> inside = grid.contains(wrapped, middle, middle);
  std::printf("x %.2f %.2f %.2f lies in the box: %d %d %d; wrapped to %.2f %.2f %.2f: %d %d %d\n",
              drifted[0], drifted[1], drifted[2], outside[0], outside[1], outside[2],
              wrapped[0], wrapped[1], wrapped[2], inside[0], inside[1], inside[2]);

  const bool wraps = !outside[0] && outside[1] && !outside[2] && inside[0] && inside[1] && inside[2];
  return nearest == right && all.size() == grid.get_nObjects() && wraps ? 0 : 1;
}
