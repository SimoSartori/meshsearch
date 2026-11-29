"""The installed type stub describes what the module really returns.

The stub, meshsearch/_core.pyi, is generated from the signatures the binding
declares, and those are written by hand: nothing in the build compares them
with the arrays the code hands back. This file does. It reads the return
annotation of every member of MeshGrid from the installed stub, calls that
member in that form, and checks the result against the annotation: the class
for a scalar, the element type for an array, both fields for a Batch.

A static checker cannot do this (it trusts the stub), and stubtest cannot
either (it sees no signature in a compiled function). mypy's side of the
stub is checked by tests/typing/check.py.
"""

import ast
import copy
import pathlib

import numpy as np
import pytest

import meshsearch

PACKAGE = pathlib.Path(meshsearch.__file__).parent
STUB = PACKAGE / "_core.pyi"


def stub_classes():
    tree = ast.parse(STUB.read_text())
    return {node.name: node for node in tree.body if isinstance(node, ast.ClassDef)}


def declared_returns():
    """The return annotation of each form of each member of MeshGrid.

    A form is named by the member and its parameters after self, which is
    enough to tell the overloads apart.
    """
    returns = {}
    for node in stub_classes()["MeshGrid"].body:
        if isinstance(node, ast.FunctionDef):
            arguments = node.args
            names = [a.arg for a in arguments.posonlyargs + arguments.args + arguments.kwonlyargs][1:]
            key = (node.name, tuple(names))
            assert key not in returns, f"two forms of {key} in the stub"
            returns[key] = ast.unparse(node.returns)
    return returns


def declared_fields():
    return {node.target.id: ast.unparse(node.annotation)
            for node in stub_classes()["Batch"].body if isinstance(node, ast.AnnAssign)}


N = 300
POINTS = np.random.default_rng(7).random((N, 3))
X, Y, Z = (POINTS[:, a].copy() for a in range(3))
BOX = [[0.0, 1.0]] * 3
INDICES = np.arange(40, dtype=np.uint32)
QUERIES = len(INDICES)


def make_grid():
    return meshsearch.MeshGrid(POINTS, 0.2, limits=BOX)


# One call for each form the stub declares. A form with out= is called with
# it, and must return that very array: the annotation is then checked on the
# caller's array, which the code has filled.
def with_out(call, shape, dtype):
    def run(grid):
        out = np.empty(shape, dtype=dtype)
        result = call(grid, out)
        assert result is out
        return result
    return run


# __init__ is declared to return None, which only a direct call shows, and it
# can only be called on an instance that has not been initialised yet.
def unbuilt():
    return meshsearch.MeshGrid.__new__(meshsearch.MeshGrid)


CALLS = {
    ("__init__", ("x", "y", "z", "cellsize", "limits", "periodic")):
        lambda g: unbuilt().__init__(X, Y, Z, 0.2, limits=BOX, periodic=False),
    ("__init__", ("pos", "cellsize", "limits", "periodic")):
        lambda g: unbuilt().__init__(POINTS, 0.2, limits=BOX, periodic=False),
    ("__len__", ()): lambda g: len(g),
    ("__repr__", ()): lambda g: repr(g),
    ("__copy__", ()): lambda g: copy.copy(g),
    ("__deepcopy__", ("memo",)): lambda g: copy.deepcopy(g),
    ("lims", ()): lambda g: g.lims,
    ("n_cells", ()): lambda g: g.n_cells,
    ("cellsize", ()): lambda g: g.cellsize,
    ("periodic", ()): lambda g: g.periodic,
    ("is_alive", ("index",)): lambda g: g.is_alive(3),
    ("is_alive", ("indices", "out")): with_out(lambda g, out: g.is_alive(INDICES, out=out), QUERIES, np.bool_),
    ("contains", ("x", "y", "z")): lambda g: g.contains(0.5, 0.5, 0.5),
    ("contains", ("x", "y", "z", "out")): with_out(lambda g, out: g.contains(X, Y, Z, out=out), N, np.bool_),
    ("nearest_object", ("x", "y", "z")): lambda g: g.nearest_object(0.5, 0.5, 0.5),
    ("nearest_object", ("index",)): lambda g: g.nearest_object(3),
    ("nearest_object", ("x", "y", "z", "out", "workers")):
        with_out(lambda g, out: g.nearest_object(X, Y, Z, out=out, workers=2), N, np.uint32),
    ("nearest_object", ("indices", "out", "workers")):
        with_out(lambda g, out: g.nearest_object(INDICES, out=out, workers=2), QUERIES, np.uint32),
    ("nearest_objects", ("n", "x", "y", "z")): lambda g: g.nearest_objects(4, 0.5, 0.5, 0.5),
    ("nearest_objects", ("n", "index")): lambda g: g.nearest_objects(4, 3),
    ("nearest_objects", ("n", "x", "y", "z", "out", "workers")):
        with_out(lambda g, out: g.nearest_objects(4, X, Y, Z, out=out, workers=2), (N, 4), np.uint32),
    ("nearest_objects", ("n", "indices", "out", "workers")):
        with_out(lambda g, out: g.nearest_objects(4, INDICES, out=out, workers=2), (QUERIES, 4), np.uint32),
    ("close_objects", ("x", "y", "z", "rmax", "rmin")): lambda g: g.close_objects(0.5, 0.5, 0.5, 0.2, 0.05),
    ("close_objects", ("index", "rmax", "rmin")): lambda g: g.close_objects(3, 0.2, 0.05),
    ("close_objects", ("x", "y", "z", "rmax", "rmin", "workers")):
        lambda g: g.close_objects(X, Y, Z, 0.2, 0.05, workers=2),
    ("close_objects", ("indices", "rmax", "rmin", "workers")):
        lambda g: g.close_objects(INDICES, 0.2, 0.05, workers=2),
    ("count_objects", ("x", "y", "z", "rmax", "rmin")): lambda g: g.count_objects(0.5, 0.5, 0.5, 0.2, 0.05),
    ("count_objects", ("index", "rmax", "rmin")): lambda g: g.count_objects(3, 0.2, 0.05),
    ("count_objects", ("x", "y", "z", "rmax", "rmin", "out", "workers")):
        with_out(lambda g, out: g.count_objects(X, Y, Z, 0.2, 0.05, out=out, workers=2), N, np.int64),
    ("count_objects", ("indices", "rmax", "rmin", "out", "workers")):
        with_out(lambda g, out: g.count_objects(INDICES, 0.2, 0.05, out=out, workers=2), QUERIES, np.int64),
    ("get_cell", ("x", "y", "z")): lambda g: g.get_cell(0.5, 0.5, 0.5),
    ("get_cell_coords", ("x", "y", "z")): lambda g: g.get_cell_coords(0.5, 0.5, 0.5),
    ("get_objects_in_cell", ("x", "y", "z")): lambda g: g.get_objects_in_cell(0.5, 0.5, 0.5),
    ("remove_object", ("index",)): lambda g: g.remove_object(3),
    ("add_object", ("x", "y", "z")): lambda g: g.add_object(0.5, 0.5, 0.5),
}

# The same batch forms without out=, where the module allocates the array
# itself: a different code path returning under the same annotation.
ALLOCATED = {
    ("is_alive", ("indices", "out")): lambda g: g.is_alive(INDICES),
    ("contains", ("x", "y", "z", "out")): lambda g: g.contains(X, Y, Z),
    ("nearest_object", ("x", "y", "z", "out", "workers")): lambda g: g.nearest_object(X, Y, Z),
    ("nearest_object", ("indices", "out", "workers")): lambda g: g.nearest_object(INDICES),
    ("nearest_objects", ("n", "x", "y", "z", "out", "workers")): lambda g: g.nearest_objects(4, X, Y, Z),
    ("nearest_objects", ("n", "indices", "out", "workers")): lambda g: g.nearest_objects(4, INDICES),
    ("count_objects", ("x", "y", "z", "rmax", "rmin", "out", "workers")): lambda g: g.count_objects(X, Y, Z, 0.2),
    ("count_objects", ("indices", "rmax", "rmin", "out", "workers")): lambda g: g.count_objects(INDICES, 0.2),
}

SCALARS = {"int": int, "bool": bool, "float": float, "str": str}
ARRAY = "numpy.typing.NDArray[numpy."


def check(value, annotation):
    """Assert that value is what the annotation says, exactly."""
    if annotation == "None":
        assert value is None
    elif annotation in SCALARS:
        # the class itself, not a subclass: a numpy scalar is not an int
        assert type(value) is SCALARS[annotation]
    elif annotation.startswith("tuple["):
        items = [item.strip() for item in annotation[len("tuple["):-1].split(",")]
        assert type(value) is tuple and len(value) == len(items)
        for item, expected in zip(value, items):
            check(item, expected)
    elif annotation.startswith(ARRAY):
        dtype = getattr(np, annotation[len(ARRAY):-1])
        assert type(value) is np.ndarray
        assert value.dtype == np.dtype(dtype), f"dtype {value.dtype}, the stub says {annotation}"
    elif annotation == "MeshGrid":
        assert type(value) is meshsearch.MeshGrid
    elif annotation == "Batch":
        assert type(value) is meshsearch.Batch
        fields = declared_fields()
        assert tuple(fields) == meshsearch.Batch._fields
        for name, expected in fields.items():
            check(getattr(value, name), expected)
    else:
        pytest.fail(f"the test does not know how to check the annotation {annotation!r}")


def test_the_wheel_carries_the_stub_and_the_marker():
    assert STUB.is_file()
    assert (PACKAGE / "py.typed").is_file()


def test_every_form_in_the_stub_is_called():
    # A form added to the binding appears in the stub and must be given a
    # call here; one removed must be dropped. Either way this fails first.
    assert set(declared_returns()) == set(CALLS)
    assert set(ALLOCATED) <= set(CALLS)


@pytest.mark.parametrize("form", sorted(CALLS), ids=lambda form: f"{form[0]}({', '.join(form[1])})")
def test_result_matches_the_stub(form):
    check(CALLS[form](make_grid()), declared_returns()[form])


@pytest.mark.parametrize("form", sorted(ALLOCATED), ids=lambda form: f"{form[0]}({', '.join(form[1])})")
def test_allocated_result_matches_the_stub(form):
    check(ALLOCATED[form](make_grid()), declared_returns()[form])


def test_every_array_annotation_names_an_element_type():
    # No array is left as a bare ndarray or as object, in arguments or results.
    text = STUB.read_text()
    tree = ast.parse(text)
    annotations = []
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            arguments = node.args
            annotations += [a.annotation for a in arguments.args + arguments.kwonlyargs if a.annotation is not None]
            annotations.append(node.returns)
        elif isinstance(node, ast.AnnAssign):
            annotations.append(node.annotation)
    texts = {ast.unparse(a) for a in annotations if a is not None}
    assert texts
    for annotation in texts:
        assert "ndarray" not in annotation, annotation
        assert "Any" not in annotation, annotation
        assert annotation.count("NDArray") == annotation.count("NDArray[numpy."), annotation
    # object is the one honest annotation of the memo that copy.deepcopy
    # passes, which the grid ignores; nothing else is an object.
    assert sorted(a for a in texts if "object" in a) == ["object"]
    members = declared_returns()
    assert [form for form, returns in members.items() if returns == "object"] == []
