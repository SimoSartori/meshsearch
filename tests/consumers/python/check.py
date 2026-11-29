"""Compares the installed meshsearch_consumer with the reference hashes.

    python check.py tests/determinism_hashes.json

Exits 0 if the module computes every recorded key and nothing else, each with
the recorded digest.
"""

import json
import sys

import meshsearch_consumer


def main(path):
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
    return 0 if equal and not (differ or missing or extra) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
