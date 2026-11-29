"""Exact neighbour searches in three-dimensional point sets.

MeshGrid holds the points and answers the queries; Batch is what a
batched close_objects returns; Error and IndexError are the errors the
grid raises. IndexError is not in __all__, so that a star import does not
shadow the built-in; import it as meshsearch.IndexError.

The signatures that help() prints give the type of every argument. Eight of
the names in them are shorthands, and mean:

    _Real       a real number: a Python float or int, or a numpy floating
                or integer number.
    _Int        an integer, for an index or a count: a Python int or a
                numpy integer.
    _RealArray  real numbers for a batch of queries: a sequence of them (a
                list or a tuple, for instance) or a numpy array of a
                floating or integer dtype, one-dimensional.
    _IntArray   integers for a batch of indices: a sequence of them or a
                numpy array of an integer dtype, one-dimensional.
    _Column     one coordinate of every point, for the constructor: as
                _RealArray, and a numpy array of bools as well.
    _Rows       the points as rows (x, y, z), for the constructor: a
                sequence of triples of real numbers, or a numpy array of
                shape (N, 3) of a floating, integer or bool dtype.
    _Limits     the box: three pairs (lo, hi) of real numbers, as nested
                sequences or as a numpy array of shape (3, 2).
    _Periodic   one bool for all three axes, or three bools as a sequence
                or a numpy array.

They are defined in the type stub the package installs, meshsearch/_core.pyi,
which is what a type checker reads, and nowhere else: they are names of the
signatures, not objects to import. The other types are numpy's own:
numpy.typing.NDArray[numpy.uint32] is a numpy array of uint32. Complex
numbers and arrays of objects are not real numbers, and raise TypeError
where a coordinate is expected.
"""

from ._core import Batch, Error, IndexError as IndexError, MeshGrid, __version__

__all__ = ["Batch", "Error", "MeshGrid", "__version__"]
