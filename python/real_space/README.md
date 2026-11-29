# Python numerical backend

The GAP package uses this module for its finite-matrix and lattice-Hamiltonian interfaces. From Python, use `Backend.from_template(...)` for a named symmetry or pass your own GAP definition to `Backend.from_gap_source(...)` in the same Python file (use `Backend.from_gap_file(path)` for an existing GAP file), then call `classify_real_space(backend, model, R=...)`. The same backend can be reused across models and radii.

See the [GAP manual](../../doc/chap0_mj.html) for usage and conventions, and
[paper examples](../../examples/real_space_computation/README.md) for runnable calculations. Direct Python use
requires this package's `python` directory on `PYTHONPATH` and the dependencies
in [requirements.txt](requirements.txt).
