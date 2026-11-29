// A minimal consumer of meshsearch, built by the projects next to it: one
// finds the installed package, one includes the source tree, and one uses
// either CMake block of README.md. Each must
// compile against the header, link meshsearch::meshsearch and get the answer
// right, which is all a consumer's build can tell about the packaging.

#include <meshsearch/MeshGrid.h>
#include <meshsearch/Version.h>

#include <cstdio>

int main ()
{
  meshsearch::MeshGrid::Options opt;
  opt.limits = {{{0., 1.}, {0., 1.}, {0., 1.}}};
  const meshsearch::MeshGrid grid({0.1, 0.5, 0.9}, {0.1, 0.5, 0.9}, {0.1, 0.5, 0.9}, 0.25, opt);

  if (grid.nearestObject(0.45, 0.45, 0.45) != 1) {
    std::printf("wrong nearest object\n");
    return 1;
  }

  std::printf("meshsearch %s consumer: ok\n", MESHSEARCH_VERSION);
  return 0;
}
