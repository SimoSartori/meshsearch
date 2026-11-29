// The extension module paircount._core of a package built against the
// meshsearch pip installed. It takes numpy arrays, builds a grid over them and
// returns a numpy array, as any binding of a C++ library does; meshsearch's
// own Python module plays no part in it.

#include <meshsearch/MeshGrid.h>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

using Column = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using Counts = nb::ndarray<nb::numpy, std::int64_t, nb::ndim<1>>;

namespace {

  // For every point, the number of other points within radius of it.
  Counts counts (const Column& x, const Column& y, const Column& z, double cellsize, double radius)
  {
    const std::size_t n = x.shape(0);
    if (y.shape(0) != n || z.shape(0) != n)
      throw meshsearch::Error("x, y and z differ in length");

    std::vector<std::uint64_t> found;
    {
      nb::gil_scoped_release released;
      const meshsearch::MeshGrid grid(x.data(), y.data(), z.data(), n, cellsize);
      std::vector<unsigned int> all(n);
      std::iota(all.begin(), all.end(), 0u);
      grid.countObjects(all, radius, found);
    }

    auto* data = new std::int64_t[n];
    for (std::size_t i=0; i<n; ++i) data[i] = static_cast<std::int64_t>(found[i]);
    nb::capsule owner(data, [] (void* p) noexcept { delete[] static_cast<std::int64_t*>(p); });
    return Counts(data, {n}, owner);
  }

}

NB_MODULE(_core, m)
{
  // meshsearch::Error derives from std::runtime_error, which nanobind raises
  // as RuntimeError; this package raises ValueError instead.
  nb::exception<meshsearch::Error>(m, "Error", PyExc_ValueError);

  m.def("counts", &counts, "x"_a, "y"_a, "z"_a, "cellsize"_a, "radius"_a,
        "For every point (x[i], y[i], z[i]), the number of other points within radius.");
}
