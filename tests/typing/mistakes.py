"""The control of tests/typing/usage.py: calls a type checker must refuse.

A stub that accepted everything would pass usage.py, so this file holds
mistakes, one per line, each ending in a comment that names the mypy error
code the line must produce. tests/typing/check.py fails unless mypy reports exactly the marked lines,
each with its code: a marked line that passes means the stub has become too
loose, an unmarked one that fails means the file itself is wrong. The file is
never run.
"""

import numpy as np
import numpy.typing as npt

import meshsearch
from meshsearch import MeshGrid

x: npt.NDArray[np.float64] = np.zeros(8)
indices: npt.NDArray[np.uint32] = np.arange(8, dtype=np.uint32)

# Declared, not built inside the calls below: with the parameter's type as
# context mypy would pick, among numpy's overloads of zeros and empty, one
# that returns an array of unknown dtype, and accept the call.
bools: npt.NDArray[np.bool_] = np.zeros(8, dtype=np.bool_)
int32: npt.NDArray[np.int32] = np.empty(8, dtype=np.int32)
uint64: npt.NDArray[np.uint64] = np.empty(8, dtype=np.uint64)
complexes: npt.NDArray[np.complex128] = np.zeros(8, dtype=np.complex128)
objects: npt.NDArray[np.object_] = np.empty(8, dtype=np.object_)
grid = MeshGrid(x, x, x, 0.5)

# Keyword-only arguments passed by position, and keywords that do not exist.
grid.nearest_object(x, x, x, None, 2)  # E: call-overload
grid.nearest_object(indices, None)  # E: call-overload
grid.close_objects(indices, 0.2, 0.0, 2)  # E: call-overload
grid.nearest_object(x, x, x, worker=2)  # E: call-overload
grid.count_objects(indices, 0.2, radius=0.1)  # E: call-overload
MeshGrid(x, x, x, 0.5, [[0, 1], [0, 1], [0, 1]])  # E: call-overload
MeshGrid(x, x, x, 0.5, limit=[[0, 1], [0, 1], [0, 1]])  # E: call-overload

# Arguments of a batch given to a single query, and an out= where the batched
# close_objects has none.
grid.nearest_object(0.5, 0.5, 0.5, workers=2)  # E: call-overload
grid.count_objects(3, 0.2, out=np.empty(1, dtype=np.int64))  # E: call-overload
grid.close_objects(indices, 0.2, out=indices)  # E: call-overload

# The result of one form used as the result of the other.
grid.nearest_object(0.5, 0.5, 0.5).shape  # E: attr-defined
one: int = grid.nearest_object(indices)  # E: assignment
several: npt.NDArray[np.int64] = grid.count_objects(3, 0.2)  # E: assignment
total: int = grid.count_objects(x, x, x, 0.2)  # E: assignment
alive: bool = grid.is_alive(indices)  # E: assignment
grid.close_objects(indices, 0.2).shape  # E: attr-defined
grid.close_objects(3, 0.2).offsets  # E: attr-defined
first, second, third = grid.close_objects(indices, 0.2)  # E: misc

# Result arrays of the wrong element type.
as_int64: npt.NDArray[np.int64] = grid.nearest_object(indices)  # E: assignment
as_uint32: npt.NDArray[np.uint32] = grid.count_objects(indices, 0.2)  # E: assignment
as_float: npt.NDArray[np.float64] = grid.is_alive(indices)  # E: assignment
offsets: npt.NDArray[np.uint32] = grid.close_objects(indices, 0.2).offsets  # E: assignment

# Single and batched coordinates mixed, and a number where only an array is
# taken.
grid.nearest_object(x, 0.5, 0.5)  # E: call-overload
grid.contains(0.5, x, x)  # E: call-overload
MeshGrid(0.5, 0.5, 0.5, 0.5)  # E: call-overload
MeshGrid(0.5, 0.5)  # E: call-overload
grid.nearest_objects(2, 5.0)  # E: call-overload

# Arguments of the wrong type: a float or a string for an index, floats for
# indices, bools or strings for coordinates, an out= of another dtype.
grid.nearest_object(1.5)  # E: call-overload
grid.is_alive("3")  # E: arg-type
grid.remove_object(1.0)  # E: arg-type
grid.nearest_object(x)  # E: arg-type
grid.count_objects(bools, 0.2)  # E: arg-type
grid.contains(bools, x, x)  # E: arg-type
grid.nearest_object(["a", "b"], x, x)  # E: list-item
grid.get_cell("0.5", 0.5, 0.5)  # E: arg-type
grid.nearest_object(indices, out=int32)  # E: arg-type
grid.count_objects(indices, 0.2, out=uint64)  # E: arg-type
grid.nearest_objects(2.0, indices)  # E: call-overload
grid.nearest_object(indices, workers=1.0)  # E: call-overload
MeshGrid(x, x, x, 0.5, periodic=1)  # E: call-overload
MeshGrid(x, x, x, "0.5")  # E: call-overload

# Complex numbers and arrays of objects where coordinates are taken: every
# one of these raises TypeError when run.
grid.nearest_object(np.complex128(0.5), 0.5, 0.5)  # E: call-overload
grid.contains(0.5, 0.5, 1j)  # E: call-overload
grid.add_object(0.5, np.complex64(0.5), 0.5)  # E: arg-type
grid.get_cell(1j, 0.5, 0.5)  # E: arg-type
grid.count_objects(complexes, x, x, 0.2)  # E: arg-type
grid.contains(x, objects, x)  # E: arg-type
grid.nearest_object(x, x, [1j, 2j])  # E: list-item
MeshGrid(complexes, x, x, 0.5)  # E: arg-type
MeshGrid(x, objects, x, 0.5)  # E: arg-type
MeshGrid(complexes, 0.5)  # E: arg-type
MeshGrid(objects, 0.5)  # E: arg-type

# The same for the other real arguments, cellsize, the radii and limits:
# these too raise TypeError when run.
MeshGrid(x, x, x, np.complex128(0.5))  # E: call-overload
MeshGrid(x, x, x, 1j)  # E: call-overload
grid.count_objects(0.5, 0.5, 0.5, np.complex128(0.2))  # E: call-overload
grid.close_objects(3, 0.2, np.complex64(0.1))  # E: call-overload
grid.close_objects(indices, 1j)  # E: call-overload
grid.count_objects(x, x, x, 0.2, rmin=np.complex128(0.1))  # E: call-overload
MeshGrid(x, x, x, 0.5, limits=complexes)  # E: arg-type
MeshGrid(x, 0.5, limits=objects)  # E: arg-type
MeshGrid(x, x, x, 0.5, limits=[[0j, 1j], [0j, 1j], [0j, 1j]])  # E: list-item

# Names and members that do not exist, and properties that cannot be set.
grid.get_lims()  # E: attr-defined
grid.nearestObject(3)  # E: attr-defined
meshsearch.Grid  # E: attr-defined
grid.cellsize = 1.0  # E: misc
grid.close_objects(indices, 0.2).counts  # E: attr-defined
