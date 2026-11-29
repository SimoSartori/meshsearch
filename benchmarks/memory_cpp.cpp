// Construction measured from C++, with no Python in the process: what one
// MeshGrid allocates, how much the resident size grows and how long the
// build takes. benchmark_cellsize.py --memory-cpp BINARY writes the points
// and runs this program once per row; it is not meant to be run by hand.
//
//   c++ -O3 -DNDEBUG -std=c++17 -ffp-contract=off -fno-math-errno -pthread
//       -Iinclude src/*.cpp benchmarks/memory_cpp.cpp -o memory_cpp
//   memory_cpp POINTS_FILE N CELLSIZE PERIODIC(0|1)
//
// POINTS_FILE holds N x coordinates, then N y, then N z, as float64. They are
// read straight into three vectors before the baseline, so loading them is
// not counted. The box is the unit cube, as in the Python benchmarks.
//
// Printed, as one JSON object: the bytes the allocator reports in use after
// the build minus before (macOS: malloc_zone_statistics over every zone;
// Linux: mallinfo2), the growth of the resident size, the growth of the peak
// resident size, and the build time.

#include <meshsearch/MeshGrid.h>

#include <sys/resource.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

#if defined(__APPLE__)
#include <mach/mach.h>
#include <malloc/malloc.h>
#else
#include <malloc.h>
#include <unistd.h>
#endif

namespace {

double mallocInUse ()
{
#if defined(__APPLE__)
  malloc_statistics_t stats;
  malloc_zone_statistics(nullptr, &stats);
  return static_cast<double>(stats.size_in_use);
#else
  const struct mallinfo2 info = mallinfo2();
  return static_cast<double>(info.uordblks + info.hblkhd);
#endif
}

double residentBytes ()
{
#if defined(__APPLE__)
  mach_task_basic_info_data_t info;
  mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
  task_info(mach_task_self(), MACH_TASK_BASIC_INFO, reinterpret_cast<task_info_t>(&info), &count);
  return static_cast<double>(info.resident_size);
#else
  long pages = 0, resident = 0;
  std::FILE* f = std::fopen("/proc/self/statm", "r");
  if (f) {
    if (std::fscanf(f, "%ld %ld", &pages, &resident) != 2) resident = 0;
    std::fclose(f);
  }
  return static_cast<double>(resident) * static_cast<double>(sysconf(_SC_PAGESIZE));
#endif
}

double peakBytes ()
{
  struct rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#if defined(__APPLE__)
  return static_cast<double>(usage.ru_maxrss);
#else
  return static_cast<double>(usage.ru_maxrss) * 1024.0;
#endif
}

}

int main (int argc, char** argv)
{
  if (argc != 5) {
    std::fprintf(stderr, "usage: %s POINTS_FILE N CELLSIZE PERIODIC\n", argv[0]);
    return 2;
  }
  const std::size_t n = std::strtoull(argv[2], nullptr, 10);
  const double cellsize = std::strtod(argv[3], nullptr);
  const bool periodic = std::atoi(argv[4]) != 0;

  std::vector<double> x(n), y(n), z(n);
  std::ifstream in(argv[1], std::ios::binary);
  for (std::vector<double>* v : {&x, &y, &z})
    in.read(reinterpret_cast<char*>(v->data()), static_cast<std::streamsize>(n * sizeof(double)));
  if (!in) {
    std::fprintf(stderr, "could not read %zu points from %s\n", n, argv[1]);
    return 1;
  }

  meshsearch::MeshGrid::Options opt;
  opt.limits = std::array<std::array<double, 2>, 3>{{{0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}}};
  opt.periodic = {periodic, periodic, periodic};

  const double mallocBefore = mallocInUse();
  const double rssBefore = residentBytes();
  const double peakBefore = peakBytes();
  const auto start = std::chrono::steady_clock::now();
  meshsearch::MeshGrid grid(x, y, z, cellsize, opt);
  const auto stop = std::chrono::steady_clock::now();
  const double rssAfter = residentBytes();
  const double peakAfter = peakBytes();
  const double mallocAfter = mallocInUse();

  const auto cells = grid.get_nCells();
  const double mib = 1024.0 * 1024.0;
  std::printf("{\"n\": %zu, \"cellsize_used\": %.17g, \"periodic\": %s, \"n_cells\": [%d, %d, %d], "
              "\"cells\": %.0f, \"build_s\": %.6f, \"malloc_mib\": %.3f, \"memory_mib\": %.3f, "
              "\"peak_growth_mib\": %.3f}\n",
              n, grid.get_cellsize(), periodic ? "true" : "false",
              static_cast<int>(cells[0]), static_cast<int>(cells[1]), static_cast<int>(cells[2]),
              static_cast<double>(cells[0]) * cells[1] * cells[2],
              std::chrono::duration<double>(stop - start).count(),
              (mallocAfter - mallocBefore) / mib, (rssAfter - rssBefore) / mib,
              (peakAfter - (peakBefore > rssBefore ? peakBefore : rssBefore)) / mib);
  return 0;
}
