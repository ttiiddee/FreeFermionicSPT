# Real-space classification: upper-hemisphere entry

The default entry constructs a finite Hamiltonian and computes its complete zero-dimensional class. It uses ordinary numerical linear algebra. It does not generate gap certificates, certify a path in system size, or search for a safe radius.

## Construction

For the supplied radius `R > 0`, let

```
phi(x) = min(pi*|x|/(2*R), pi/2)
k0(x) = cos(phi(x))
v(x) = sin(phi(x)) * x/|x|, with v(0) = 0.
```

At and beyond the boundary, the implementation sets `k0 = 0` exactly and retains `v = x/|x|`. A numerical boundary band of width `64*eps*R` is treated as the equator; this prevents rounded coordinates, such as hexagonal sites containing `sqrt(3)`, from splitting boundary orbits. The reported parameterization includes this tolerance. After the onsite Morita extension from `H` to `K`, it assembles

```
m[x,y] = sqrt(k0(x)*k0(y))*K[x,y] + delta[x,y]*e_tilde(v(x))
```

on the sites `|x| < R`. Boundary and exterior blocks decouple exactly. No reference rotation, extra truncation radius `T`, or buffer layer is used. This geometric-mean construction differs from the original endpoint-average `Disc` matrix.

All supplied physical symmetries, including antiunitary, Hamiltonian-anticommuting and projective actions, and the retained Clifford action enter the GAP module reduction. Hoppings between distinct site orbits remain in the matrix. Integer coordinates use normalized inertia; two-torsion coordinates use the full RS-10 reference spectral window. The implementation does not replace the latter with an occupied-state difference.

## Python entry

```python
from real_space import classify_real_space
from real_space.examples import load_example

backend, model, metadata = load_example("D1")
result = classify_real_space(backend, model, R=1.25)
print(result.summary())
```

The successful status is `classified`, with `label["coordinates"]` in the unchanged GAP coordinate convention. The result explicitly contains `certified=False` and `finite_only=True`.

The stages can also be called separately:

```python
from real_space import assemble_hemisphere, classify_finite

finite = assemble_hemisphere(backend, model, R=1.25)
numerical = classify_finite(backend, finite)
```

`finite.components` contains every GAP factor, including empty and topologically trivial factors. Matrices are assembled sparsely in real regular multiplicity coordinates. The current numerical reader converts each factor to a dense Hermitian matrix. `max_dimension` limits the order of each factor before that allocation; the default is 4096. `max_sites`, `max_orbit_dimension`, and query budgets bound assembly work separately.

Reports distinguish lattice sites, the full complex matrix order after Morita extension, and the real regular matrix orders actually passed to the solver. The last two are different quantities.

## Command line

With the package's `lib` directory on `PYTHONPATH`:

```sh
python -m real_space --example majorana --radius 1.25
python -m real_space --example rotation --radius 2 --output rotation.json
python -m real_space --example aii-inversion-clean --radius 2.25
python -m real_space --model my_model.py --backend symmetry.json --radius 3
```

A custom model file defines `build_model(backend)` and returns a `LatticeModel`. It is executed as local Python code. Use `python -m real_space --help` for the full example list and resource limits. Exit codes are 0 for a computed finite class, 2 for an unresolved numerical result, and 1 for invalid input.

`--radius` now means the single hemisphere radius `R`. The old command-line meaning as the independent truncation radius `T` is retired. Old flags such as `--sampling-length`, `--finite-only`, `--scale-strategy`, and `--cutoff-certificate` are rejected instead of silently changing their meaning.

## Input and numerical meaning

`Backend` reads the exact data exported by `RSWriteClassificationData` in FreeFermionicSPT. The schema and GAP convention are unchanged. `LatticeModel` supplies the internal reference, physical symmetry generators, complete finite-ball and neighbor enumerators, and local Hamiltonian blocks. Coordinates are Cartesian; the finite point group fixes the origin and acts orthogonally. Translation symmetry is not required.

`BulkBounds` is optional metadata. A finite calculation accepts `bounds=None`; it does not require a certified bulk gap. If bounds are supplied, propagation and query-error data remain useful consistency checks. Ball, neighbor, self-adjointness, and symmetry checks inspect queried data; they do not prove the corresponding infinite-input assumptions. Quasilocal tails are not automatically truncated.

The near-zero threshold is `max(atol, rtol*max(1, row_norm))`, with defaults `rtol=1e-8`, `atol=1e-10`. Failure returns `near_zero`, `window_unresolved`, `resource_limit`, `empty_window`, `numerical_failure`, or `unresolved`, with no label. It never defaults to a trivial phase. Small algebra-basis computations retain the existing enclosed arithmetic and reconstruction diagnostics; the classification and size checks do not produce certificates.

Repeat the computation at increasing `R` to compare complete labels. Numerical agreement is an observation, not a proof of stability or of the general real-space comparison conjecture. No input-independent minimal radius is claimed.

The bundled examples preserve their historical Hamiltonians and full symmetry data. In particular, `bi-h1`, `bi-h3`, and `bi-stack` use the historical `H/100`. The loader does not change that scale or run an old gap search. A radius that worked with a different profile need not work with the uniform hemisphere.

## Layout and migration

- `core.py`: model data and onsite Morita extension.
- `parameterization.py`, `geometry.py`, `hemisphere.py`: the single-parameter finite construction.
- `backend.py`, `modules.py`, `morita.py`, `structured.py`: complete algebra and orbit reduction.
- `classification.py`: ordinary finite numerical reader.
- `numerics.py`, `matrices.py`: shared arithmetic and containers.
- `examples/`, `tests/`: input definitions and regression checks.

Legacy endpoint averaging, safe-window searches, continuation, positivity/inertia certificates, and profile experiments are archived outside this installable module. The workspace archive is `archive/real_space/2026-10-27/`; it includes the previous installed module, research package, experiment sources and results. Old interfaces are available only by selecting that archived package in a separate process.

Installation uses `release-files.json`, an explicit file list. It does not recursively publish the research directory. The installer backs up the existing installed module before replacement and retains the unrelated GAP package changes.

Run the maintained Python tests with:

```sh
python -m unittest discover -s "$PACKAGE/lib/real_space/tests" -p 'test_*.py' -v
```

The GAP fixture tests are unchanged and continue to check the exact algebra backend independently.
