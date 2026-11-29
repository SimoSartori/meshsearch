# meshsearch

meshsearch is a C++17 library, with Python bindings, for exact neighbour
searches in three-dimensional point sets. On ten million points, on the
machine of the [performance page](benchmark.md), it builds its index seven to
eight and a half times faster than scipy's `cKDTree` at a cell side of one
mean separation, finds the nearest object 1.6 to 2.0 times faster, and
answers radius queries on clustered data 5.8 times faster.

It achieves this with a cell list, a uniform mesh of cubic cells over the
domain, so that each query examines only the cells that can hold a result.
Results are [reproducible](grid-over-time.md#reproducibility): the same input gives
the same results, in the same order, on Linux and macOS, on x86-64 and ARM.
Any axis of the domain may be periodic.

```{include} ../README.md
:parser: myst_parser.sphinx_
:start-after: <!-- docs:install-start -->
:end-before: <!-- docs:install-end -->
```

```{include} ../README.md
:parser: myst_parser.sphinx_
:start-after: <!-- docs:example-start -->
:end-before: <!-- docs:example-end -->
```

The cell side, 0.2 here, is two *mean separations* of these points, the
typical distance between neighbours. The [guide](getting-started.md#choosing-the-cell-side)
explains how to choose it, and why the limits are given explicitly.

## The pages

- [Guide](guide.md): the concepts and their use, in the order a new user
  needs them, with starting values.
- [C++ reference](cpp.rst) and [Python reference](python.rst): every member,
  its arguments and the errors it raises.
- [Names side by side](naming.md): the C++ and Python spelling of each member.
- [Performance](benchmark.md): the cost of construction, memory and queries,
  against scipy's `cKDTree` and scikit-learn's `BallTree`.

```{toctree}
:maxdepth: 2
:hidden:

guide
cpp
python
naming
benchmark
```
