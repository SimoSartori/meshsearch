"""Checks that meshsearch wheels hold exactly the files they should.

    python tools/check_wheel.py WHEEL [WHEEL ...]

A wheel holds the package meshsearch (its Python files, the compiled module
_core with its type stub and the py.typed marker that tells type checkers to
read it, the public headers, the library sources with their private headers
and the CMake package that builds them) and its dist-info, and nothing else. The
compiled module is the only binary: no library is prebuilt, since the CMake
package builds the library from source in the consumer's tree. A file the list
does not name, a missing one, or any other library or object file fails the
check, so that a repair tool's bundled library, a stray build product or a
forgotten header shows up here and not on PyPI.
"""

import re
import sys
import zipfile

PACKAGE = {
    "meshsearch/__init__.py",
    "meshsearch/__main__.py",
    "meshsearch/_core.pyi",
    "meshsearch/py.typed",
    "meshsearch/include/meshsearch/MeshGrid.h",
    "meshsearch/include/meshsearch/Version.h",
    "meshsearch/src/MeshGrid.cpp",
    "meshsearch/src/MeshGridBatch.cpp",
    "meshsearch/src/MeshGridWhole.cpp",
    "meshsearch/src/MeshGridWalk.h",
    "meshsearch/src/MeshGridWhole.h",
    "meshsearch/cmake/meshsearchConfig.cmake",
    "meshsearch/cmake/meshsearchConfigVersion.cmake",
}
DIST_INFO = {"METADATA", "WHEEL", "RECORD", "licenses/LICENSE"}
MODULE = re.compile(r"meshsearch/_core\.[A-Za-z0-9_.-]+\.(so|pyd)")
BINARY = re.compile(r"\.(a|lib|o|obj|so|dylib|dll|pyd)$|\.so\.")


def problems(path):
    names = [n for n in zipfile.ZipFile(path).namelist() if not n.endswith("/")]
    version = re.match(r"meshsearch-([^-]+)-", path.replace("\\", "/").split("/")[-1])
    if not version:
        return [f"not a meshsearch wheel name: {path}"]
    expected = PACKAGE | {f"meshsearch-{version.group(1)}.dist-info/{n}" for n in DIST_INFO}

    found = []
    modules = [n for n in names if MODULE.fullmatch(n)]
    if len(modules) != 1:
        found.append(f"{len(modules)} compiled modules meshsearch/_core.*, expected 1: {modules}")
    others = [n for n in names if n not in modules]
    found += [f"prebuilt library or object: {n}" for n in others if BINARY.search(n)]
    found += [f"not expected: {n}" for n in others if n not in expected and not BINARY.search(n)]
    found += [f"missing: {n}" for n in sorted(expected - set(others))]
    return found


def main(wheels):
    if not wheels:
        print("no wheel given")
        return 1
    bad = 0
    for w in wheels:
        found = problems(w)
        print(f"{w}: {'ok' if not found else f'{len(found)} problems'}")
        for p in found:
            print("  " + p)
        bad += len(found)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
