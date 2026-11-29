# Guide

The concepts of the library and their use, in the order a new user needs
them. Everything applies to both languages unless stated otherwise; the
[names side by side](naming.md) give each member's spelling in the other.

- [Getting started](getting-started.md): points, indices and the box; choosing
  the cell side; queries; testing points and indices; errors.
- [Batches and threads](batches.md): batches; reusing memory between calls;
  workers and threads.
- [Periodic boxes](periodic.md).
- [The grid over time](grid-over-time.md): changing the grid; memory;
  reproducibility; copies and the version.
- [Using meshsearch from another package](downstream.md).

```{toctree}
:hidden:

getting-started
batches
periodic
grid-over-time
downstream
```
