"""Command line of the meshsearch package.

    python -m meshsearch --cmake-dir

prints the directory that holds meshsearchConfig.cmake, to pass to CMake as
-Dmeshsearch_DIR=<directory>.
"""

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m meshsearch",
        description="Locations a C++ build needs to use the installed meshsearch.")
    parser.add_argument(
        "--cmake-dir", action="store_true",
        help="print the directory to pass to CMake as -Dmeshsearch_DIR")
    args = parser.parse_args(argv)
    if not args.cmake_dir:
        parser.print_help()
        return 0
    cmake_dir = Path(__file__).resolve().parent / "cmake"
    if not (cmake_dir / "meshsearchConfig.cmake").is_file():
        print(f"meshsearch: no CMake package in {cmake_dir}", file=sys.stderr)
        return 1
    print(cmake_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
