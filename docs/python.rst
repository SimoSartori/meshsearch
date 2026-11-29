Python reference
================

Generated from the docstrings of the installed module, which are the ones
``help(meshsearch)`` prints. Every member runs the same code the
:doc:`C++ reference <cpp>` documents, and the :doc:`guide <guide>`
explains how they work together.

The signatures below are also what a type checker reads: the package is
typed, and the stub it installs is generated from them. Where a member takes a
point, ``x``, ``y`` and ``z`` are real numbers; for a batch they are
one-dimensional sequences or arrays of real numbers. A float64 or integer
numpy array is used as it is, anything else is converted by numpy first (in
queries; the constructor reads float64 in place and converts other dtypes).
Where a member takes objects, ``index`` is an integer and ``indices`` a
one-dimensional sequence or array of integers of any dtype, never cast. An
argument that has a length selects the batched form, and the types keep the
two forms apart: a number is never taken for a batch, nor an array for a
single query. Complex numbers and arrays of objects are not real numbers and
raise ``TypeError``. Arrays are returned as numpy arrays of the element type
shown.

The types in the signatures
---------------------------

To keep the signatures readable, the types of the arguments are written with
eight shorthands. They are defined in the stub the package installs,
``meshsearch/_core.pyi``, and nowhere else: they are names of the signatures,
which ``help()`` prints as well, and not objects to import. A type checker
reads through them to the definitions given here. The other types are numpy's
own: ``numpy.typing.NDArray[numpy.uint32]`` is a numpy array of ``uint32``.

.. py:type:: _Real
   :canonical: float | numpy.floating | numpy.integer

   A real number: a Python ``float`` or ``int``, or a numpy floating or
   integer number.

.. py:type:: _Int
   :canonical: int | numpy.integer

   An integer, for an index or a count: a Python ``int`` or a numpy integer.

.. py:type:: _RealArray
   :canonical: Sequence[_Real] | numpy.typing.NDArray[numpy.floating | numpy.integer]

   Real numbers for a batch of queries: a sequence of them, a list or a tuple
   for instance, or a numpy array of a floating or integer dtype;
   one-dimensional.

.. py:type:: _IntArray
   :canonical: Sequence[_Int] | numpy.typing.NDArray[numpy.integer]

   Integers for a batch of indices: a sequence of them, or a numpy array of
   an integer dtype; one-dimensional.

.. py:type:: _Column
   :canonical: Sequence[_Real] | numpy.typing.NDArray[numpy.floating | numpy.integer | numpy.bool_]

   One coordinate of every point, for the constructor: as
   :py:type:`_RealArray`, and a numpy array of bools as well.

.. py:type:: _Rows
   :canonical: Sequence[Sequence[_Real]] | numpy.typing.NDArray[numpy.floating | numpy.integer | numpy.bool_]

   The points as rows (x, y, z), for the constructor: a sequence of triples
   of real numbers, or a numpy array of shape (N, 3) of a floating, integer
   or bool dtype.

.. py:type:: _Limits
   :canonical: Sequence[Sequence[_Real]] | numpy.typing.NDArray[numpy.floating | numpy.integer]

   The box: three pairs (lo, hi) of real numbers, as nested sequences or as a
   numpy array of shape (3, 2).

.. py:type:: _Periodic
   :canonical: bool | numpy.bool_ | Sequence[bool | numpy.bool_] | numpy.typing.NDArray[numpy.bool_]

   One bool for all three axes, or three bools as a sequence or a numpy
   array.

.. module:: meshsearch

The grid
--------

.. autoclass:: meshsearch.MeshGrid
   :members:
   :special-members: __init__, __len__, __repr__, __copy__, __deepcopy__

The result of a batched ``close_objects``
-----------------------------------------

.. autoclass:: meshsearch.Batch
   :members: indices, offsets

The version
-----------

.. autodata:: meshsearch.__version__
   :no-value:

   The version of the library the module was built from, a string such as
   ``"0.3.0"``; the same as ``MESHSEARCH_VERSION`` in C++.

The command line
----------------

``python -m meshsearch --cmake-dir`` prints the directory that holds the
package's ``meshsearchConfig.cmake``, to pass to CMake as
``-Dmeshsearch_DIR``. The section on using meshsearch from another package
in the :doc:`guide <guide>` explains how a C++ project, or a Python package
with a compiled module of its own, uses it.

Errors
------

.. autoexception:: meshsearch.Error
   :show-inheritance:

.. autoexception:: meshsearch.IndexError
   :show-inheritance:
