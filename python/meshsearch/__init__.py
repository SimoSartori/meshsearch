"""A uniform cubic mesh over a set of points, for neighbour queries.

MeshGrid holds the points and answers the queries; Batch is what a
batched close_objects returns; Error and IndexError are the errors the
grid raises.
"""

from ._core import Batch, Error, IndexError, MeshGrid, __version__

__all__ = ["Batch", "Error", "IndexError", "MeshGrid", "__version__"]
