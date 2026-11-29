# Benchmarks

Two scripts measure meshsearch from Python, and a C++ program measures its
construction with no Python in the process. They produced the figures on the
documentation's [performance page](https://simosartori.github.io/meshsearch/benchmark.html)
(`docs/benchmark.md`), collected from their JSON output into the CSV files in
`results/`. The page's cell-side tables are the median of five runs of the
sweep (`results/cellside_runs.csv`). None of them is part of the package:
nothing installs them, and neither the library nor its tests use them.

- `benchmark.py` compares meshsearch with scipy's `cKDTree` and
  scikit-learn's `BallTree`: construction time, memory, and the nearest
  object, the ten nearest and a ball of two mean separations, per call and
  batched; also with several workers (`workers.csv`), and the cost of one
  Python call (`call_overhead.csv`).
- `benchmark_cellsize.py` sweeps meshsearch's cell side from a half to four
  mean separations and reports, for each, construction time, memory, how the
  objects fill the cells, and the same three queries. It also times the
  radius query around a cell side equal to the radius (`radius_step.csv`),
  and runs `memory_cpp` over the same inputs (`memory_cpp.csv`).
- `memory_cpp.cpp` builds one grid from C++ and reports what it allocates,
  the growth of the resident size and the build time; its header gives the
  command that compiles it.

The *mean separation* of *N* points in a volume *V* is the cube root of
*V*/*N*. Cell sides and radii are given in mean separations.

## Inputs and method

Both scripts generate their own points in the unit cube, from a fixed seed:
`uniform`, or `clustered`, a Thomas process with nine tenths of the points in
clusters of about 1000 (the docstring of `benchmark.py` gives the
parameters). Query points come from the same distribution. Both scripts
draw 10,000 new query points for each of three runs, the same draws for every
library and cell side, and report the median, so no run finds what it visits
already in cache from the one before; `--queries repeat` runs the same 1000
points three times instead.
Each row runs in a process of its own, so
that the memory figure, the growth of the process's resident size during the
build, belongs to one structure. Every meshsearch grid is built with the unit
cube as its limits.

## Running them

Build meshsearch in Release mode, from a source checkout, and install the
other libraries:

```
pip install -C cmake.build-type=Release .
pip install scipy scikit-learn psutil
```

(`pip install ".[benchmark]"` installs the same dependencies, with meshsearch
built in the default mode.) Then:

```
python benchmarks/benchmark.py                                      # uniform and clustered, cell sides 1, 2 and 4
python benchmarks/benchmark.py --dists clustered --factors 4        # a selection
python benchmarks/benchmark.py --periodic --sizes 1000000 10000000  # all axes periodic, against cKDTree(boxsize=1)
python benchmarks/benchmark.py --large-batch --sizes 1000000 10000000
python benchmarks/benchmark.py --workers --sizes 1000000 10000000
python benchmarks/benchmark.py --call-overhead
python benchmarks/benchmark_cellsize.py --sweep
python benchmarks/benchmark_cellsize.py --sweep --dists clustered
python benchmarks/benchmark_cellsize.py --radius-step
python benchmarks/benchmark_cellsize.py --memory-cpp ./memory_cpp       # after compiling memory_cpp.cpp
```

| option | script | meaning |
|---|---|---|
| `--sizes N …` | `benchmark.py` | numbers of points; default 10⁵, 10⁶ and 10⁷ |
| `--factors F …` | `benchmark.py` | meshsearch cell sides, in mean separations; default 1, 2 and 4 |
| `--dists D …` | both | `uniform`, `clustered` or both (default) |
| `--periodic` | `benchmark.py` | all three axes periodic; `BallTree` is left out |
| `--large-batch` | `benchmark.py` | one call of 10⁵ and of 10⁶ uniform query points, at each of `--factors` |
| `--reps R` | `benchmark.py` | repetitions of each large batch (default 3) |
| `--workers` | `benchmark.py` | the batched nearest, k = 10, radius and count with workers 1, 2, 4, 8 and −1, at each of `--factors`, against `cKDTree` with workers 1 and −1 |
| `--call-overhead` | `benchmark.py` | one Python call on 10⁶ uniform points at one mean separation, 100 query points repeated, with and without scipy and scikit-learn imported |
| `--queries fresh\|repeat` | both | new query points for every run (default), or the same ones |
| `--sweep` | `benchmark_cellsize.py` | every size (10⁶, 10⁷), cell side and input |
| `--radius-step` | `benchmark_cellsize.py` | the batched radius query on 10⁶ uniform points at cell sides around the radius and 1.5 times it, median of five runs, one process per cell side |
| `--memory-cpp BINARY` | `benchmark_cellsize.py` | runs the compiled `memory_cpp.cpp` at 10⁶ and 10⁷ points, cell sides 0.5, 1, 2 and 4, with no periodic axis and with all three, three times each |
| `--one LIBRARY N` | `benchmark.py` | a single row, as JSON, selected with `--factor F`, `--dist D` and `--periodic`; what the script runs in each subprocess |
| `--one-large LIBRARY N` | `benchmark.py` | a single large-batch row, as JSON, at `--factor F` |
| `--one-sweep N F` | `benchmark_cellsize.py` | a single row of the sweep, as JSON, with `--dist D` selecting the input |

Each script prints its rows as JSON on standard output and its progress on
standard error. On an Apple M1 Pro the comparison, periodic and large-batch
runs took 17 minutes together, most of it in `BallTree`'s per-call radius
queries at ten million points.

The scripts measure the two generated inputs only. To choose a cell side for
your own points, repeat what `benchmark_cellsize.py` does on them: build grids
at a few cell sides and time a batch of queries like your own.
