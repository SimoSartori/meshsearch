// The determinism cases of tests/test_determinism.py, computed in C++ against
// the meshsearch a consumer's build found. tests/consumers/run.sh adds them
// to the build of each consumer in examples/downstream and compares them with
// tests/determinism_hashes.json: equal hashes show that the
// sources the package ships compiled into the same library, with the flags
// the results depend on reaching them.

#ifndef MESHSEARCH_CONSUMER_DETERMINISM_H
#define MESHSEARCH_CONSUMER_DETERMINISM_H

#include <map>
#include <string>

namespace consumer {

  /// Every case of test_determinism.compute(), key to SHA-256 hex digest.
  std::map<std::string, std::string> computeHashes ();

  /// Compares computeHashes() with the "hashes" object of the reference file,
  /// prints the outcome, and returns 0 if every key is present in both and
  /// every digest is equal.
  int compareWithReference (const std::string& path);

}

#endif
