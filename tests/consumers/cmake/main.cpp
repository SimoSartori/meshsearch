// Runs the determinism cases against the meshsearch found through the wheel
// and compares them with the reference file given as the only argument,
// tests/determinism_hashes.json. determinism.cmake adds this program to the
// build of the CMake consumer, examples/downstream/cmake.

#include "../common/determinism.h"

#include <meshsearch/Version.h>

#include <cstdio>

int main (int argc, char** argv)
{
  if (argc != 2) {
    std::printf("usage: consumer determinism_hashes.json\n");
    return 2;
  }
  std::printf("meshsearch %s, built from the wheel's sources\n", MESHSEARCH_VERSION);
  return consumer::compareWithReference(argv[1]);
}
