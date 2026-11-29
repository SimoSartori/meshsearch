"""Every public name and every form of every member, as a type checker sees it.

mypy --strict must accept this file without an error: tests/typing/check.py
runs it. Each call is wrapped in assert_type, which fails the check unless the
stub gives the call exactly that type, so a batch call resolving to the single
form, or the other way round, shows up here. The file is also run, so that
every call the stub accepts is one the module accepts.

The arguments are chosen to cover what the stub allows for each parameter:
Python numbers and numpy scalars for a single query, lists, tuples and numpy
arrays of several dtypes for a batch.
"""

import builtins
import copy

import numpy as np
import numpy.typing as npt
from typing_extensions import assert_type

import meshsearch
from meshsearch import Batch, Error, IndexError, MeshGrid

assert_type(meshsearch.__version__, str)

rng = np.random.default_rng(1)
pos: npt.NDArray[np.float64] = rng.random((200, 3))
x: npt.NDArray[np.float64] = pos[:, 0].copy()
y: npt.NDArray[np.float64] = pos[:, 1].copy()
z: npt.NDArray[np.float64] = pos[:, 2].copy()
box = [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]

# The constructor from three columns: numpy arrays of any real dtype or bools,
# lists and tuples; limits as nested sequences or an array; periodic as one
# bool or three.
grid = MeshGrid(x, y, z, 0.2, limits=box)
assert_type(grid, MeshGrid)
assert_type(MeshGrid(x.astype(np.float32), y.astype(np.float32), z.astype(np.float32), np.float32(0.2)), MeshGrid)
assert_type(MeshGrid(np.zeros(4, dtype=np.int64), np.zeros(4, dtype=np.uint8), np.zeros(4, dtype=np.bool_), 0.5), MeshGrid)
assert_type(MeshGrid([0.1, 0.2], (0.3, 0.4), [0, 1], 1, limits=box), MeshGrid)
assert_type(MeshGrid(x, y, z, 0.25, limits=((0, 1), (0, 1), (0, 1)), periodic=True), MeshGrid)
assert_type(MeshGrid(x, y, z, 0.25, limits=np.array(box), periodic=(True, False, True)), MeshGrid)
assert_type(MeshGrid(x, y, z, 0.25, limits=grid.lims, periodic=[False, False, False]), MeshGrid)
assert_type(MeshGrid(x, y, z, 0.25, limits=box, periodic=np.array([True, True, False])), MeshGrid)
assert_type(MeshGrid(x, y, z, 0.25, limits=box, periodic=np.bool_(True)), MeshGrid)

# The constructor from rows.
assert_type(MeshGrid(pos, 0.2), MeshGrid)
assert_type(MeshGrid(pos.astype(np.float32), 0.2, limits=box, periodic=False), MeshGrid)
assert_type(MeshGrid([(0.1, 0.2, 0.3), (0.4, 0.5, 0.6)], 0.5), MeshGrid)
assert_type(MeshGrid([[0, 0, 0], [1, 1, 1]], 0.5, limits=box, periodic=(False, True, False)), MeshGrid)

# Properties and the special members.
assert_type(grid.lims, npt.NDArray[np.float64])
assert_type(grid.n_cells, tuple[int, int, int])
assert_type(grid.cellsize, float)
assert_type(grid.periodic, tuple[bool, bool, bool])
assert_type(len(grid), int)
assert_type(repr(grid), str)
assert_type(copy.copy(grid), MeshGrid)
assert_type(copy.deepcopy(grid), MeshGrid)

# Arguments of every kind the stub allows.
index = np.uint32(3)
position = np.intp(5)
single = np.float32(0.5)
count = np.int64(4)
indices: npt.NDArray[np.uint32] = np.arange(10, dtype=np.uint32)
signed: npt.NDArray[np.int64] = np.arange(10)
x32: npt.NDArray[np.float32] = x.astype(np.float32)
whole: npt.NDArray[np.int64] = np.zeros(200, dtype=np.int64)
xs = [0.1, 0.2, 0.3]
ys = (0.1, 0.2, 0.3)
zs = [0, 1, 0]

# is_alive and contains: a bool for one, a bool array for several.
assert_type(grid.is_alive(3), bool)
assert_type(grid.is_alive(index), bool)
assert_type(grid.is_alive(indices), npt.NDArray[np.bool_])
assert_type(grid.is_alive([1, 2, 3]), npt.NDArray[np.bool_])
assert_type(grid.is_alive(range(4)), npt.NDArray[np.bool_])
flags: npt.NDArray[np.bool_] = np.empty(10, dtype=np.bool_)
assert_type(grid.is_alive(signed, out=flags), npt.NDArray[np.bool_])

assert_type(grid.contains(0.5, 0.5, 0.5), bool)
assert_type(grid.contains(single, 1, np.float64(0.5)), bool)
assert_type(grid.contains(x, y, z), npt.NDArray[np.bool_])
assert_type(grid.contains(xs, ys, zs), npt.NDArray[np.bool_])
inside: npt.NDArray[np.bool_] = np.empty(200, dtype=np.bool_)
assert_type(grid.contains(x32, whole, z, out=inside), npt.NDArray[np.bool_])

# nearest_object: point and index, single and batch.
assert_type(grid.nearest_object(0.5, 0.5, 0.5), int)
assert_type(grid.nearest_object(single, single, 0), int)
assert_type(grid.nearest_object(3), int)
assert_type(grid.nearest_object(index), int)
assert_type(grid.nearest_object(position), int)
assert_type(grid.nearest_object(x, y, z), npt.NDArray[np.uint32])
assert_type(grid.nearest_object(xs, ys, zs), npt.NDArray[np.uint32])
assert_type(grid.nearest_object(x32, y, z, workers=2), npt.NDArray[np.uint32])
assert_type(grid.nearest_object(indices), npt.NDArray[np.uint32])
assert_type(grid.nearest_object([1, 2, 3], workers=-1), npt.NDArray[np.uint32])
found: npt.NDArray[np.uint32] = np.empty(200, dtype=np.uint32)
assert_type(grid.nearest_object(x, y, z, out=found), npt.NDArray[np.uint32])
some: npt.NDArray[np.uint32] = np.empty(10, dtype=np.uint32)
assert_type(grid.nearest_object(signed, out=some, workers=2), npt.NDArray[np.uint32])

# nearest_objects: always an array, one row per query in a batch.
assert_type(grid.nearest_objects(4, 0.5, 0.5, 0.5), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(count, single, 0.5, 0.5), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(4, 3), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(count, index), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(4, x, y, z), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(4, xs, ys, zs, workers=2), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(4, indices), npt.NDArray[np.uint32])
table: npt.NDArray[np.uint32] = np.empty((10, 4), dtype=np.uint32)
assert_type(grid.nearest_objects(4, indices, out=table), npt.NDArray[np.uint32])
assert_type(grid.nearest_objects(4, [1, 2, 3], workers=2), npt.NDArray[np.uint32])
wide: npt.NDArray[np.uint32] = np.empty((200, 4), dtype=np.uint32)
assert_type(grid.nearest_objects(count, x, y, z, out=wide, workers=2), npt.NDArray[np.uint32])

# close_objects: an array for one query, a Batch for several.
assert_type(grid.close_objects(0.5, 0.5, 0.5, 0.2), npt.NDArray[np.uint32])
assert_type(grid.close_objects(single, 0.5, 0.5, np.float64(0.2), 0.1), npt.NDArray[np.uint32])
assert_type(grid.close_objects(0.5, 0.5, 0.5, rmax=0.2, rmin=0.1), npt.NDArray[np.uint32])
assert_type(grid.close_objects(3, 0.2), npt.NDArray[np.uint32])
assert_type(grid.close_objects(index, 0.2, 0.1), npt.NDArray[np.uint32])
assert_type(grid.close_objects(position, rmax=single), npt.NDArray[np.uint32])
assert_type(grid.close_objects(x, y, z, 0.2), Batch)
assert_type(grid.close_objects(xs, ys, zs, 0.2, 0.1, workers=2), Batch)
assert_type(grid.close_objects(indices, 0.2), Batch)
assert_type(grid.close_objects([1, 2, 3], 0.2, 0.1, workers=2), Batch)

batch = grid.close_objects(indices, 0.2)
assert_type(batch.indices, npt.NDArray[np.uint32])
assert_type(batch.offsets, npt.NDArray[np.int64])
neighbours, offsets = batch
assert_type(neighbours, npt.NDArray[np.uint32])
assert_type(offsets, npt.NDArray[np.int64])
assert_type(Batch(neighbours, offsets), Batch)

# count_objects: an int for one query, an int64 array for several.
assert_type(grid.count_objects(0.5, 0.5, 0.5, 0.2), int)
assert_type(grid.count_objects(single, 0.5, 0.5, 0.2, 0.1), int)
assert_type(grid.count_objects(3, 0.2), int)
assert_type(grid.count_objects(index, 0.2, rmin=0.1), int)
assert_type(grid.count_objects(x, y, z, 0.2), npt.NDArray[np.int64])
assert_type(grid.count_objects(xs, ys, zs, 0.2, 0.1, workers=2), npt.NDArray[np.int64])
assert_type(grid.count_objects(indices, 0.2), npt.NDArray[np.int64])
counts: npt.NDArray[np.int64] = np.empty(10, dtype=np.int64)
assert_type(grid.count_objects(signed, 0.2, out=counts, workers=2), npt.NDArray[np.int64])
many: npt.NDArray[np.int64] = np.empty(200, dtype=np.int64)
assert_type(grid.count_objects(x, y, z, 0.2, 0.1, out=many), npt.NDArray[np.int64])

# Cells.
assert_type(grid.get_cell(0.5, 0.5, 0.5), int)
assert_type(grid.get_cell_coords(single, 0.5, 0.5), tuple[int, int, int])
assert_type(grid.get_objects_in_cell(0.5, 0.5, 0.5), npt.NDArray[np.uint32])

# Adding and removing.
added = grid.add_object(0.5, single, 0.5)
assert_type(added, int)
assert_type(grid.remove_object(added), None)
assert_type(grid.remove_object(index), None)

# The errors: IndexError is an Error and a built-in IndexError, Error a
# ValueError.
try:
    grid.nearest_object(10**6)
except IndexError as error:
    assert_type(error, IndexError)
    as_error: Error = error
    as_builtin: builtins.IndexError = error
try:
    grid.nearest_object(2.0, 2.0, 2.0)
except Error as error:
    assert_type(error, Error)
    as_value_error: ValueError = error
assert_type(meshsearch.Error("message"), Error)
assert_type(meshsearch.IndexError("message"), IndexError)
