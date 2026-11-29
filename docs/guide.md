# Guide

The concepts of the library and their use, in the order a new user needs
them. Everything applies to both languages unless stated otherwise; the
[names side by side](naming.md) give each member's spelling in the other.

## Points, indices and the box

A grid is built from the coordinates of the points, a cell side, and
optionally the limits of the box. The coordinates come either as three arrays
of equal length, one per axis, or as one array of points, x, y and z for each
in turn: in C++, three vectors, three pointers with a count, or one pointer to
*n* interleaved triples; in Python, three array-likes, or one of shape
(N, 3). Every form builds the same grid from the same values, with the same
results in the same order. The coordinates are copied into the grid, which
keeps no reference to the caller's arrays. The library prescribes no unit:
coordinates, the cell side and every radius must be in the same one.

An *object* is a point held by the grid, and its *index* is its position in
the arrays passed to the constructor, or its row in an array of points.
Indices are stable for the life of the grid: removing an object leaves its
index permanently invalid, adding one issues a new index, and no index is
reused or renumbered.

The *box* is the region in which the grid accepts points. Every member that
takes a point, a query point or a new object, raises `Error` for a point
outside it; only `contains`, which tests a point, does not.

The box is set in one of two ways.

- **Explicit limits**, `{{xlo, xhi}, {ylo, yhi}, {zlo, zhi}}`, describe the
  region to which the points and every later query point belong: the survey
  volume, the simulation box, the unit cube. Every coordinate passed to the
  constructor must lie within them.
- **Fitted limits**, when none are given, are the range of the points,
  widened by a small margin.

**Pass limits whenever a query point can fall outside the range of the
objects.** With fitted limits, a query point beyond the outermost object, or
drawn from a different sample than the objects, can raise `Error`. Whether it
does depends on how the box was rounded to whole cells, which is not part of
the interface. Fitted limits are safe only when every query point is an
object or is known to lie within their range. An empty set of points requires
explicit limits.

```{literalinclude} ../examples/example.py
:language: python
:start-at: "limits = [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]"
:end-at: "grid = meshsearch.MeshGrid(x, y, z, cellsize, limits=limits)"
```

```{literalinclude} ../examples/example.cpp
:language: cpp
:start-at: "meshsearch::MeshGrid::Options options;"
:end-at: "meshsearch::MeshGrid grid(X, Y, Z, cellsize, options);"
```

The same points as one array of rows, an (N, 3) array in Python and
interleaved triples in C++, build the same grid:

```{literalinclude} ../examples/example.py
:language: python
:start-at: "pos = np.column_stack((x, y, z))"
:end-at: "from_rows = meshsearch.MeshGrid(pos, cellsize, limits=limits)"
```

```{literalinclude} ../examples/example.cpp
:language: cpp
:start-at: "std::vector<double> XYZ;"
:end-at: "const meshsearch::MeshGrid interleaved(XYZ.data(), n, cellsize, options);"
```

The box is then extended to a whole number of cells. On each axis that is not
periodic it is widened symmetrically, so `get_lims()` (`lims` in Python) can
be slightly larger than the limits given, and always contains them; a point
in the added margin is accepted. An axis along which the box has no extent,
because every point has the same coordinate or the limits have `lo == hi`,
gets a single cell, so flat and one-dimensional point sets are accepted. On a
periodic axis the box is exactly the limits; see
[periodic boxes](#periodic-boxes).

## Choosing the cell side

The cell side is the one tuning parameter. A query visits the cells that can
hold a result and tests every object in them: large cells hold many objects
that are too far away, small cells make a query visit many empty cells and
cost memory.
The cell side affects only speed and memory, never results.

The scale against which to set it is the *mean separation* *s*: for *N*
objects in a volume *V*, the cube root of *V*/*N*, the typical distance between
neighbours in a uniform distribution. For a million objects in the unit cube,
*s* = 0.01.

**On uniform data, start between 1.5 and 2.5 mean separations**, a compromise
between the optima of the different queries. If one kind of query dominates,
move towards its optimum:

- **nearest and *N* nearest:** lower, 1 to 1.5 mean separations. Below one
  mean separation the [memory](#memory) grows as the cube of the reduction:
  on a million uniform points, 0.5 mean separations found the nearest object
  12 per cent faster than 1.5, at eight times the memory, slowed the other
  queries, and was not faster on the clustered set;
- **balls and shells:** higher, since the work grows with the radius measured
  in cells. At a radius of two mean separations, the radius query was fastest
  at the largest side tried, four, and within 6 per cent (uniform) and 14 per
  cent (clustered) of that at three; for other radii, measure.

**On clustered data, measure.** The optimum depends on how strongly the data
cluster and where the queries fall, and on the clustered set of the
performance page it differs from the uniform one. Build grids at a few cell
sides between 1 and 4 mean separations and time a batch of queries
like your own.
[`benchmarks/benchmark_cellsize.py`](https://github.com/SimoSartori/meshsearch/blob/main/benchmarks/benchmark_cellsize.py)
does this for the sets of the performance page and reports the occupancy of
the cells; its source shows the steps to repeat on your own points.

The measurements are on the [performance page](benchmark.md#cell-side).

## Queries

There are four queries, each of which can be asked about a point or about an
object already in the grid.

- `nearestObject` returns the index of the nearest object.
- `nearestObjects(N, …)` returns the *N* nearest, nearest first. *N* may be 0,
  which returns nothing, and may not exceed the number of objects that can be
  results.
- `closeObjects(…, Rmax, Rmin)` returns every object at a distance *d* with
  `Rmin <= d <= Rmax`: a *ball* when `Rmin` is 0, its default, and a *shell*
  otherwise. Both ends are included, so `Rmin == Rmax` selects the objects at
  exactly that distance. `Rmax` may be `+inf`. A ball extending past the box
  is truncated at its faces, except along a periodic axis, where it wraps
  ([periodic boxes](#periodic-boxes)).
- `countObjects` returns the number of objects `closeObjects` would return
  for the same arguments, without collecting them.

```{literalinclude} ../examples/example.py
:language: python
:start-at: "nearest = grid.nearest_object(0.5, 0.5, 0.5)"
:end-at: "around = grid.nearest_objects(5, nearest)"
```

```{literalinclude} ../examples/example.cpp
:language: cpp
:start-at: "const unsigned int nearest = grid.nearestObject(0.5, 0.5, 0.5);"
:end-at: "const std::vector<unsigned int> around = grid.nearestObjects(5, nearest);"
```

**A query about an object excludes that object by identity.** Another object
at the same position is a different object, at distance 0, and is returned.
A query about a point excludes nothing: an object lying on the point is at
distance 0 and is returned.

**Distances** are Euclidean, with the [minimum image](#periodic-boxes) along
periodic axes. They are compared through their squares, computed in double
precision, so an object exactly on a radius is decided by that comparison
alone. Objects at equal distance are ranked by ascending index, and a tie at
the *N*-th place keeps the lower indices. The assignment of objects to cells
never changes a result. The order of the indices `closeObjects` returns
carries no meaning; see [reproducibility](#reproducibility).

## Testing points and indices

`contains(x, y, z)` reports whether a point lies in the box, which is the
test every member taking a point applies. It is false for a NaN coordinate,
and never raises for a value of the right type. `isAlive(index)` (`is_alive`
in Python) reports whether an index names an object still in the grid; it is
the one member taking an index that does not raise for a value of the right
type, and returns false for an index out of range or removed, and in Python
for a negative one. Both also take a batch and return one flag
per entry: a `std::vector<std::uint8_t>` of 0 and 1 in C++, a `bool` array in
Python. They serve to screen a batch before it is queried. In the batch
examples of this guide, `x, y, z` are `n_objects` = 200,000 uniform points
in the unit cube, `qx, qy, qz` are 50,000 uniform query points, and `bad_x`
is `qx` with entry 99 moved outside the box.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "accepted = grid.contains(bad_x, qy, qz)"
:end-at: "assert alive.tolist() == [True, True, True, False, False]"
```

```{literalinclude} ../examples/example_batch.cpp
:language: cpp
:start-at: "std::vector<double> screened = QX;"
:end-at: "const std::vector<std::uint8_t> alive = grid.isAlive(asked);"
```

Three members expose the cells: `get_cell` gives the linear index of the cell
holding a point, `get_cellCoords` (`get_cell_coords`) its coordinates
`(ix, iy, iz)`, and `get_objectsInCell` (`get_objects_in_cell`) the objects in
it. The linear index is `(ix * ny + iy) * nz + iz`, with `(nx, ny, nz)` the
cells per axis from `get_nCells()` (`n_cells`). They serve to inspect a grid;
no query requires them.

## Batches

Every query also exists as a *batch*: one call that answers many query points,
or many objects already in the grid. A batch has the name of the single
query, and is selected by its argument: three vectors (C++) or three arrays
(Python) in place of three numbers, or a vector or array of indices in place
of one index.

```{literalinclude} ../examples/example_batch.cpp
:language: cpp
:start-at: "const std::vector<unsigned int> nearest = grid.nearestObject(QX, QY, QZ);"
:end-at: "printf(\"query 12 has %llu neighbours within %.2f\\n\", (unsigned long long)(last-first), radius);"
```

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "nearest = grid.nearest_object(qx, qy, qz)"
:end-at: "five = grid.nearest_objects(5, qx, qy, qz)"
```

**Results are in input order.** The result of query `i` is in position `i`,
and equals that of the single query, in the same order.

**In Python a batch is faster than a loop of single queries**, by about the
cost of a call per query; the [performance page](benchmark.md#per-call) gives
the figures. In C++ a batch can share its queries among
[workers](#workers).

**The shape of the result.** The batches of `nearestObject` and
`nearestObjects` are rectangular: a vector of
`n*N` in C++, with query `i`'s at `[i*N, (i+1)*N)`, and an array of shape
`(n_query, N)` in Python. `countObjects` returns one count per query, as a
`std::vector<std::uint64_t>` or an `int64` array.

A batch of `closeObjects` returns two arrays, since each query finds a
different number of objects: `indices`, every index found,
concatenated in query order, and `offsets`, with one more entry than there
are queries, starting at 0 and ending at the length of `indices`. The result
of query `i` is `indices[offsets[i]]` up to, excluding, `indices[offsets[i+1]]`;
a query that found nothing has two equal offsets. In C++ the two are the
members of a `MeshGrid::Batch`; in Python, `close_objects` returns a named
tuple `meshsearch.Batch` with the fields `indices` and `offsets`, which also
unpacks as a pair. The offsets are 64-bit (`std::uint64_t`; `int64` in
Python), since a batch can find more than 2³² objects in total.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "radius = 0.02"
:end-at: "assert np.array_equal(counts, within)"
```

With the two flat arrays, per-query quantities are single vectorised
expressions: pair each result with its query, then reduce with `np.bincount`
or select with a mask.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "query_of = np.repeat(np.arange(len(qx)), counts)"
:end-at: "mean_distance = np.divide(summed, counts, out=np.zeros(len(qx)), where=counts > 0)"
```

**Batches over objects** take their indices, and exclude each object from its
own result.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "objects = nearest[:1000]"
:end-at: "assert np.array_equal(np.diff(ring_offsets), around)"
```

```{literalinclude} ../examples/example_batch.cpp
:language: cpp
:start-at: "const std::vector<unsigned int> objects = {0, 1, 2};"
:end-at: "const std::vector<std::uint64_t> around = grid.countObjects(objects, radius);"
```

**Arguments in Python.** Query points may be any one-dimensional array-like of
real numbers: a float64 or integer array is used as it is, and anything else,
such as a list or a float32 array, is converted by numpy first. Indices may
be any one-dimensional array-like of integers; an integer array of any dtype
is used as it is, never cast, so a negative index, or one not in the grid,
raises `meshsearch.IndexError`. A list or tuple is converted by numpy first.
An argument that has a length makes the call a batch, so a one-element list
returns a one-element result.

The package is typed. It installs the stub of its module, so a type checker
such as mypy knows from the arguments whether a call is a single query or a
batch, and what it returns: an `int` or an array of `uint32`, for instance.
The [Python reference](python.rst) shows the types.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "queries = rng.random((50_000, 3))"
:end-at: "qz = np.ascontiguousarray(queries[:, 2])"
```

## Reusing memory between calls

**In C++**, each query that returns a container also has a form that writes
into one passed by the caller as the last argument: a
`std::vector<unsigned int>` for indices, a `std::vector<std::uint64_t>` for
counts, a `std::vector<std::uint8_t>` for flags, a `MeshGrid::Batch` for a
batch of balls or shells. The container is cleared, then filled, and keeps
its capacity, so with single queries and small batches a container declared
outside a loop stops allocating once it has reached the largest result. A
large batch may still allocate working space of its own on every call. In
every index batch the container may be the index vector itself (for
`closeObjects`, `Batch::indices`); it then does not keep its capacity. If the call
throws, the content of the container is unspecified.

```{literalinclude} ../examples/example_batch.cpp
:language: cpp
:start-at: "std::vector<unsigned int> found;"
:end-at: "if (rings.indices.size() != totals.back()) return 1;"
```

**In Python**, the batches of `nearest_object` (`uint32`, shape
`(n_query,)`), `nearest_objects` (`uint32`, `(n_query, n)`), `count_objects`
(`int64`, `(n_query,)`), `contains` and `is_alive` (`bool`, `(n_query,)`)
accept an array to fill through the keyword-only argument `out=`, and return
it. The array must have exactly that dtype and shape, and be C-contiguous and
writeable; a C-contiguous view into a larger array, such as one row of a
table, is accepted. Nothing is converted: a wrong dtype, a read-only array or
an object that is not an array raises `TypeError`, and a wrong shape or
layout raises `meshsearch.Error`. The array is checked before any query runs,
and is not written to if the call raises. `close_objects` has no `out=`;
`count_objects` gives the totals in advance.

```{literalinclude} ../examples/example_batch.py
:language: python
:start-at: "neighbours = np.empty((len(qx), 5), dtype=np.uint32)"
:end-at: "assert np.array_equal(neighbours, five)"
```

## Periodic boxes

Any axis of the grid can be *periodic*, as in a simulation box: distances
along it are measured the short way round, as if the box repeated without end
along that axis. This is the *minimum image* convention: of all the periodic
images of an object, a query considers only the nearest, and so finds each
object at most once. Below, `x, y, z` are `n` = 5,000 uniform points in the
unit cube.

```{literalinclude} ../examples/example_periodic.py
:language: python
:start-at: "# Two objects on opposite sides of the x faces"
:end-at: "limits=[[0, 1], [0, 1], [0, 1]], periodic=True)"
```

```{literalinclude} ../examples/example_periodic.cpp
:language: cpp
:start-at: "// Two objects on opposite sides of the x faces"
:end-at: "meshsearch::MeshGrid grid(X, Y, Z, cellsize, options);"
```

In Python, `periodic` is one bool for all three axes or a triple, one per
axis, and `grid.periodic` returns the flags; in C++ they are
`Options::periodic` and `get_periodic()`. Periodic and non-periodic axes can
be mixed, for instance in a slab periodic in two directions.

**The limits are the box.** A periodic axis requires limits, and its period is
`hi - lo`. Its box is exactly the limits, neither widened nor extended to
whole cells. Coordinates are never wrapped: a point outside the limits is an
error, so coordinates must be wrapped into the box before the grid is built.
Query points and new objects must also lie within the limits; nothing is
wrapped. Points at `lo` and at `hi` are both accepted, and along that axis
their distance is 0. An axis of zero extent cannot be periodic. Reducing a
coordinate modulo the period brings it into the box:

```{literalinclude} ../examples/example_periodic.py
:language: python
:start-at: "# Positions from a simulation can drift"
:end-at: "inside = grid.contains(wrapped, middle, middle)"
```

```{literalinclude} ../examples/example_periodic.cpp
:language: cpp
:start-at: "// Positions from a simulation can drift"
:end-at: "const std::vector<std::uint8_t> inside = grid.contains(wrapped, middle, middle);"
```

**The periods must share one cell side.** All cells are cubes of one side, so
every period must be an integer multiple of the shortest: a box of 1 by 1 by 2
is accepted, 1 by 1 by 1.5 is not. Only the periodic axes count, so the
second box is accepted with its third axis not periodic. The match is checked
to a relative 10⁻¹², which absorbs the rounding of limits such as `0.1 * 3`.

**The cell side used can be smaller than the one requested.** The grid uses
the largest side that divides the shortest period without exceeding the
requested one: with a period of 1 and a request of 0.234, five cells of 0.2;
a request at or above the shortest period gives cells as long as that period.
`get_cellsize()` (`cellsize` in Python) returns the side used. Non-periodic
axes use the same side and are extended to whole cells as usual. With no
periodic axis, the side is exactly the one requested.

**Any radius is valid.** A ball may be larger than the box, and `Rmax` may be
`+inf`: since each object is found once, at its nearest image, a ball of
infinite radius returns every object exactly once, and `nearestObjects` can
request as many objects as the grid holds. Along a periodic axis of period
*L* the displacement is taken in [−*L*/2, *L*/2), so the search covers half a
period on either side of the query point, and an object exactly half a period
away is found once.

```{literalinclude} ../examples/example_periodic.py
:language: python
:start-at: "nearest = grid.nearest_object(left)"
:end-at: "corner = grid.close_objects(0.0, 0.0, 0.0, 0.1)"
```

```{literalinclude} ../examples/example_periodic.cpp
:language: cpp
:start-at: "const unsigned int nearest = grid.nearestObject(left);"
:end-at: "const std::vector<unsigned int> corner = grid.closeObjects(0., 0., 0., 0.1);"
```

**The cost.** A periodic query also visits the cells across the faces, and
tests the wrap in the end cells of each periodic axis. Batched queries on a
grid periodic along all three axes took up to about half as long again as on
the same points without periodicity; see the
[performance page](benchmark.md#periodic-boxes). A grid with no periodic axis
does none of this work.

## Changing the grid

`addObject(x, y, z)` adds an object and returns its index, one past the
highest ever issued; the point must lie in the box, which is never refitted.
`removeObject(index)` removes an object, whose index then remains invalid for
the life of the grid.

```{literalinclude} ../examples/example.py
:language: python
:start-at: "grid.remove_object(nearest)"
:end-at: "added = grid.add_object(0.5, 0.5, 0.5)"
```

Neither call releases memory: a removed object's storage remains allocated,
and a cell that fills up moves its objects to a larger block, leaving the old
one unused. Additions and removals suit occasional changes. **To add a
large share of the objects, build a new grid** from the full set of
coordinates: additions do not compact the storage, and the new grid is
compact.

## Memory

What a grid allocates is determined by the number of objects and of cells.
Each object costs **37 bytes**: its coordinates and the bookkeeping that maps
indices to storage. Each cell costs **48 bytes** on a grid with no periodic
axis: 16 for the cell and 32 for its share of a table of cell offsets that the
queries walk. Along a periodic axis the table needs fewer entries, so a grid
periodic along all three axes spends **about 20 bytes** per cell. The table
also holds a few lists for each distance from a cell, whose number grows with
the cells along an axis rather than with their total: they matter only on
small grids, adding about 12 bytes per cell at 15,625 cells, 2.6 at a million
and under 1 at ten million. At one mean separation there are about as many
cells as objects: at ten million objects, 353 MiB for the objects and
461 MiB for the cells, about 0.8 GiB; at two mean separations there are an
eighth as many cells. Empty cells cost the same as full ones, which matters on clustered
data.

Construction allocates nothing beyond the grid itself, and the process grows
by what the grid allocates; in the measurements of the
[performance page](benchmark.md#memory) it never grew by more. In Python,
float64 C-contiguous arrays, which is what numpy creates by default, are read where they are, and so is any other
contiguous float64 buffer, not only numpy. Any other input is converted
first, which costs a temporary 8 bytes per object for each converted
coordinate array: a float32 array, a list, or the columns of an (N, 3) array,
which are strided; pass such an array whole, as `MeshGrid(pos, cellsize)`, to
read it in place. The copy is freed when the constructor returns, but the
allocator may keep the memory in the process.

## Errors

Errors are exceptions, never return codes or empty results.

| raised | C++ | Python |
|---|---|---|
| on any invalid input or impossible query | `meshsearch::Error`, derived from `std::runtime_error` | `meshsearch.Error`, derived from `ValueError` |
| on an index out of range or removed | `meshsearch::IndexError`, derived from `Error` | `meshsearch.IndexError`, derived from both `meshsearch.Error` and the built-in `IndexError` |
| when memory runs out | `std::bad_alloc` | `MemoryError` |
| on an argument of the wrong type | (a compile error) | `TypeError` |

Catching `Error` therefore catches every error the grid itself raises, index
errors included, but not exhaustion of memory or, in Python, a `TypeError`.
`Error` is raised for:

- the constructor: coordinate arrays of different lengths, a coordinate that
  is not finite or lies outside the limits, a cell side that is not finite and
  positive, limits that are not finite or have `lo > hi`, no points and no
  limits, a periodic axis without limits, whose period is not an integer
  multiple of the shortest or is below 2⁻¹⁰⁰⁰, or whose limits are too large
  to shift by the period, and a grid too large to address (a cell side tiny
  against the box or whose reciprocal overflows, more than 2,147,483,647
  cells along an axis, more than 4,294,967,295 objects, or a box so large
  that distances across it overflow a double). In C++ a null pointer with a
  count above zero is refused. Python also requires the limits to be three
  pairs (a flat list of two numbers is a `TypeError`), and the coordinates to
  be one-dimensional arrays, or `pos` of shape (N, 3). A failed constructor
  builds nothing.
- a query point outside the box, and any point query on a default-constructed
  C++ grid, which has no box;
- a negative or NaN radius, or `Rmin > Rmax`;
- an *N* larger than the number of objects that can be results, a negative
  *N* in Python, an empty grid for the nearest object, and `nearestObject`
  about an object when no other object remains (its batch: fewer than two
  objects, even for no index);
- a batch of `nearestObjects` whose result, queries times *N*, is too large
  to count;
- a batch whose coordinate arrays differ in length, or, in Python, an
  argument that is not one-dimensional, a number among arrays included;
- a number of workers that is 0 or below −1;
- `addObject` for a point outside the box, or once 4,294,967,295 indices have
  been issued.

`IndexError` is raised by every member taking an index, except `isAlive`, for
an index out of range or removed, and in Python for a negative index, which is
never counted from the end. In Python a float where an index is expected
raises `TypeError`.

**A batch raises wherever one of its queries would, and returns no partial
result.** In Python the message names the first query that failed, as in
`query 99: X coordinate outside the box`. The checks that do not depend on
the query points (the radii, *N*, the array lengths, an empty grid) are made
even for an empty batch. An `addObject` that fails leaves the grid unchanged.

## Threads

The queries, and every other `const` member in C++, may be called
concurrently on one grid from any number of threads, and each call returns
what it would return alone. `addObject` and `removeObject` may not run while
any other thread uses the grid; the grid takes no lock, so the caller must
ensure this. A container passed to a C++ query, or an `out=` array in Python,
must not be accessed by another thread until the call returns. A batch can
also share its own queries among threads; see [workers](#workers).

In Python, a batch releases the GIL while its queries run, so other Python
threads continue and may query the same grid. The module declares that it
does not require the GIL, so on a free-threaded build of CPython (3.14t)
importing it leaves the GIL disabled, and threads query in parallel under the
same rules.

## Workers

Every batch can share its queries among threads, which it starts for the
call. Its last argument gives their number, at least 1, or −1:
`meshsearch::Workers` in C++, after `Rmin` where there is one, and the
keyword-only `workers=` in Python. One, the default, runs the batch in the
calling thread. **Results do not depend on the number of workers**: any number gives the same indices and
counts, in the same order, and the same error on invalid input.

```{literalinclude} ../examples/example.py
:language: python
:start-at: "qx, qy, qz = rng.random(10_000), rng.random(10_000), rng.random(10_000)"
:end-at: "assert all(np.array_equal(a, b) for a, b in zip(balls, grid.close_objects(qx, qy, qz, 0.05)))"
```

```{literalinclude} ../examples/example.cpp
:language: cpp
:start-at: "std::vector<double> QX, QY, QZ;"
:end-at: "&& balls.indices == single.indices && balls.offsets == single.offsets;"
```

`workers=-1`, or `Workers(-1)`, uses every core available to the process: on
Linux the cores of its CPU affinity set, which is what a job scheduler
assigns, elsewhere every core of the machine. On processors whose cores differ
in speed, such as Apple's, a number equal to the fast cores can be quicker: on
the machine of the [performance page](benchmark.md#workers), eight workers
beat ten on clustered data at 10⁷ points. A number above the cores is
accepted. A batch too small to share uses fewer threads, or
one, and if a thread cannot be started the batch continues on fewer.

More than one worker suits a large batch in a process that is otherwise idle.
A program that already runs batches from threads of its own, as in
[threads](#threads), should leave each at one worker, so that the two do not
compete for the same cores.

## Reproducibility

**The same input gives the same results, in the same order, with the same
version of the library, on Linux and macOS, on x86-64 and ARM, with any
number of threads and of workers.** The same input means the same
coordinates in the same order, the same cell side and options, the same
sequence of additions and removals, and the same queries. This
covers the order of the indices `closeObjects` returns, the order of objects
within a cell that `get_objectsInCell` reports, and every batch; a batch's
result equals that of its single queries. A copy of a grid answers every
query as the original does, in the same order.

The order of the objects within a cell, and therefore the order of the
results of `closeObjects` and `get_objectsInCell`, is not part of the
interface: it may change between versions, and any such change is announced
in the [changelog](https://github.com/SimoSartori/meshsearch/blob/main/CHANGELOG.md).
Code that requires a particular order should sort the results.

## Copies and the version

A grid is copied by its copy constructor and assignment in C++, and by
`copy.copy` and `copy.deepcopy` in Python. A copy is deep and independent:
changing one grid leaves the other unchanged. Moves in C++ transfer the
storage, and leave the source fit only to be destroyed or assigned to. A default-constructed C++ grid holds nothing: every query raises
or returns empty until a grid is assigned to it.

Grids cannot be saved to a file, and a Python grid cannot be pickled. To use
a grid in several processes, rebuild it in each from the coordinates, or use
threads, which share one grid.

`meshsearch.__version__` in Python, and `MESHSEARCH_VERSION` in C++ from the
header `meshsearch/Version.h`, give the version the library was built as; the
header also defines `MESHSEARCH_VERSION_MAJOR`, `_MINOR` and `_PATCH`.

## Using meshsearch from another package

The wheel that `pip install meshsearch` installs carries the C++ library as
source, for packages that build on it: the headers, the library's sources and
a CMake package, which needs CMake 3.16 or later. `find_package(meshsearch)`
reads that package, which creates the static library target
`meshsearch::meshsearch` in your build, from those sources, with your compiler
and your build type. No library is prebuilt, so nothing has to match the
compiler or the standard library the wheel was built with. Build in an
optimised configuration, as on every route ([install](index.md#install)).

The target requires C++17 of whatever links it and brings the platform's
thread library. It compiles meshsearch's sources with `-ffp-contract=off` and
`-fno-math-errno`, which your own sources do not get: the first keeps
distances, and with them boundary and tie decisions, the same on every
platform, so your build returns the same results, in the same order, as every
other build of the same version. The sources are part of your build, so the
compile options of the directory that calls `find_package`, warnings as errors
for one, apply to them too.

`python -m meshsearch --cmake-dir` prints the directory that holds the CMake
package. A plain CMake project passes it as `meshsearch_DIR`:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -Dmeshsearch_DIR="$(python -m meshsearch --cmake-dir)"
```

with a `CMakeLists.txt` such as this one:

```{literalinclude} ../examples/downstream/cmake/CMakeLists.txt
:language: cmake
```

A Python package built with scikit-build-core needs no setting: it lists
meshsearch among its build requirements, pip installs the wheel into the
isolated build environment, and scikit-build-core puts that environment's
site-packages on CMake's search path, where `find_package` finds it. The
`pyproject.toml` of a package whose extension module is written with nanobind:

```{literalinclude} ../examples/downstream/python/pyproject.toml
:language: toml
```

and its `CMakeLists.txt`:

```{literalinclude} ../examples/downstream/python/CMakeLists.txt
:language: cmake
```

Two things follow from how the build environment is assembled. numpy, the
wheel's only dependency, is installed into it as well. And scikit-build-core
searches the site-packages of the interpreter that runs pip before those of the
build environment, so a meshsearch already installed there is the one found;
the version given to `find_package` is still checked against it. The library
compiled into your module is the version the build found.

meshsearch is linked into your module statically: it is needed to build the
module, not to run it, and belongs in your `dependencies` only if your
package also imports `meshsearch`. Your module holds its own copy of the
library and shares no types with meshsearch's Python module: a grid built in
one cannot be passed to the other. Nor does it share meshsearch's binding
library: the CMake package brings none, so your module may use any version of
nanobind, another binding library, or the C API. The CMake package stops with
an error if your build already has a target named `meshsearch`; rename that
target.

The classic CMake install, described in the [README](https://github.com/SimoSartori/meshsearch#install),
installs a prebuilt static archive with its own CMake package, under the same
target name, for projects that do not go through pip. Use the wheel's CMake
package when pip builds your package, and the classic install when your
project is itself installed with CMake; the same `CMakeLists.txt` works with
either.
