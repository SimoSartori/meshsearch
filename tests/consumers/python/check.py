"""Checks the installed wheel of the scikit-build-core consumer.

    python check.py tests/determinism_hashes.json

Two checks, and exits 0 if both pass:

- meshsearch_consumer, the determinism module run.sh adds to the consumer's
  build, computes every recorded key and nothing else, each with the recorded
  digest;
- paircount, the consumer's own package, returns for random points the counts
  meshsearch's Python module returns for the same grid, and raises its own
  error for arrays of different lengths.
"""

import json
import sys

import meshsearch
import meshsearch_consumer
import numpy as np
import paircount


def hashes(path):
    expected = json.load(open(path))["hashes"]
    got = meshsearch_consumer.hashes()
    differ = sorted(k for k in expected if k in got and got[k] != expected[k])
    missing = sorted(set(expected) - set(got))
    extra = sorted(set(got) - set(expected))
    equal = len(expected) - len(differ) - len(missing)
    print(f"meshsearch {meshsearch_consumer.meshsearch_version}: {equal} hashes equal, "
          f"{len(differ)} differ, {len(missing)} not computed, {len(extra)} not in the reference")
    for k in differ:
        print("differs:", k)
    for k in missing:
        print("not computed:", k)
    for k in extra:
        print("not in the reference:", k)
    return bool(equal) and not (differ or missing or extra)


def package():
    rng = np.random.default_rng(5)
    x, y, z = rng.random((3, 20_000))
    cellsize, radius = 0.05, 0.03
    got = paircount.counts(x, y, z, cellsize, radius)
    grid = meshsearch.MeshGrid(x, y, z, cellsize)
    expected = grid.count_objects(np.arange(len(x)), radius)
    same = got.dtype == np.int64 and np.array_equal(got, expected)
    try:
        paircount.counts(x, y[:-1], z, cellsize, radius)
        raised = False
    except paircount.Error:
        raised = True
    print(f"paircount: counts equal to meshsearch's: {same}; arrays of different lengths raise: {raised}")
    return same and raised


if __name__ == "__main__":
    results = [hashes(sys.argv[1]), package()]
    sys.exit(0 if all(results) else 1)
