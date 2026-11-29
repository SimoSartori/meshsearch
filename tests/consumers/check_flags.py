"""Checks, in a consumer's compile_commands.json, how meshsearch was compiled.

    python check_flags.py BUILD_DIR/compile_commands.json

The determinism hashes cannot tell whether -ffp-contract=off reached
meshsearch's sources: on AppleClang arm64, a build without it contracts
hundreds of operations into FMAs and still matches every recorded hash. Nor can
any result show -fno-math-errno. So this reads the compile commands instead
and requires that

- exactly the wheel's three sources, from site-packages/meshsearch/src, were
  compiled for meshsearch, each with both flags;
- no other translation unit got -ffp-contract=off, since the flags are private
  to meshsearch and must not reach the consumer's own code.

The consumers set neither flag themselves, so the second point holds only if
the wheel's meshsearchConfig.cmake keeps them private.
"""

import json
import shlex
import sys
from pathlib import PurePath

FLAGS = ("-ffp-contract=off", "-fno-math-errno")
SOURCES = {"MeshGrid.cpp", "MeshGridBatch.cpp", "MeshGridWhole.cpp"}


def arguments(entry):
    if "arguments" in entry:
        return entry["arguments"]
    return shlex.split(entry["command"])


def main(path):
    entries = json.load(open(path))
    library, own = [], []
    for e in entries:
        f = PurePath(e["file"])
        (library if f.parent.name == "src" and f.parent.parent.name == "meshsearch" else own).append(e)

    bad = []
    names = sorted(PurePath(e["file"]).name for e in library)
    if set(names) != SOURCES or len(names) != len(SOURCES):
        bad.append(f"meshsearch sources compiled: {names}, expected {sorted(SOURCES)}")
    for e in library:
        if "site-packages" not in PurePath(e["file"]).parts:
            bad.append(f"not from site-packages: {e['file']}")
        missing = [f for f in FLAGS if f not in arguments(e)]
        if missing:
            bad.append(f"{e['file']} without {missing}")
    if not own:
        bad.append("no translation unit of the consumer's own")
    for e in own:
        if FLAGS[0] in arguments(e):
            bad.append(f"{e['file']} got {FLAGS[0]}, which is private to meshsearch")

    print(f"{len(library)} meshsearch translation units, {len(own)} of the consumer's own; "
          f"{len(bad)} problems with {' '.join(FLAGS)}")
    for b in bad:
        print(b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
