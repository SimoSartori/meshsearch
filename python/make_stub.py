"""Writes the type stub of the compiled module, meshsearch/_core.pyi.

    python make_stub.py MODULE_DIR OUTPUT PATTERN_FILE

MODULE_DIR is the directory holding the built module _core. The stub is
nanobind's: its generator reads the signatures and docstrings of the module
and writes them out, and PATTERN_FILE holds the few declarations it cannot
derive.

The generator is not run on the module as it is, because the module's types
call themselves meshsearch.MeshGrid and so on, after the package a caller
imports them from, and not meshsearch._core.MeshGrid. Seen from a module
called _core they are names imported from elsewhere, and the stub would be
one line importing them from meshsearch, which imports them from _core. So
the module is given the name its types carry while the stub is written.
"""

import importlib
import sys

from nanobind import stubgen


def main(module_dir, output, pattern_file):
    sys.path.insert(0, module_dir)
    core = importlib.import_module("_core")
    core.__name__ = "meshsearch"
    stubgen.main(["-q", "-m", "_core", "-o", output, "-p", pattern_file])


if __name__ == "__main__":
    main(*sys.argv[1:])
