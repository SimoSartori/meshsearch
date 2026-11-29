// A program of a project that builds against the meshsearch pip installed:
// the nearest neighbour of every point of a random set.
//
//   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -Dmeshsearch_DIR="$(python -m meshsearch --cmake-dir)"
//   cmake --build build
//   ./build/neighbours

#include <meshsearch/MeshGrid.h>
#include <meshsearch/Version.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numeric>
#include <random>
#include <vector>

int main ()
{
  const std::size_t n = 100000;
  std::vector<double> X(n), Y(n), Z(n);
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (std::size_t i=0; i<n; ++i) {
    X[i] = unit(gen);
    Y[i] = unit(gen);
    Z[i] = unit(gen);
  }

  // The unit cube as the box, and a cell side of two mean separations.
  meshsearch::MeshGrid::Options options;
  options.limits = std::array<std::array<double,2>,3>{{{0.,1.}, {0.,1.}, {0.,1.}}};
  const meshsearch::MeshGrid grid(X, Y, Z, 2.*std::cbrt(1./double(n)), options);

  std::vector<unsigned int> all(n);
  std::iota(all.begin(), all.end(), 0u);
  const std::vector<unsigned int> nearest = grid.nearestObject(all, meshsearch::Workers(-1));

  double sum = 0.;
  for (std::size_t i=0; i<n; ++i) {
    const double dx = X[nearest[i]]-X[i], dy = Y[nearest[i]]-Y[i], dz = Z[nearest[i]]-Z[i];
    sum += std::sqrt(dx*dx+dy*dy+dz*dz);
  }
  std::printf("meshsearch %s: mean distance to the nearest neighbour %.5f\n", MESHSEARCH_VERSION, sum/double(n));
  return 0;
}
