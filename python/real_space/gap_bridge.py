"""Private JSON standard-stream entry used by the GAP finite-class interfaces.

This script imports the real_space module beside it, not a different installed
version. It never executes expressions received in JSON.
"""
import contextlib
import json
import os
from pathlib import Path
import sys

SCHEMA_REQUEST = "freefermionicSPT.finite.request.v1"
SCHEMA_RESPONSE = "freefermionicSPT.finite.response.v1"


def scalar(x):
    from real_space.numerics import cyclotomic

    if isinstance(x, dict) and set(x) == {"float"}:
        return complex(float(x["float"])), 0.
    return cyclotomic(x)


def matrix(encoded):
    import numpy as np
    from real_space.numerics import Ball, frob

    if not isinstance(encoded, list) or any(not isinstance(row, list) for row in encoded):
        raise ValueError("matrix must be a list of rows")
    if not encoded:
        return Ball(np.empty((0, 0)))
    if any(len(row) != len(encoded) for row in encoded):
        raise ValueError("finite input matrices must be square")
    decoded = [[scalar(x) for x in row] for row in encoded]
    return Ball(np.array([[x[0] for x in row] for row in decoded]),
                frob(np.array([[x[1] for x in row] for row in decoded])))


def handle(request):
    """Decode one finite request and return a JSON-ready classification status.

    GAP supplies the exact algebra and the explicit reference representation.
    The "mass" request requires an involution and uses the flat-input path.
    Coordinates are included only after a successful numerical classification;
    GAP constructs the final group element after checking the returned basis.
    """
    import real_space
    from real_space import Backend, FiniteRepresentation, classify_hamiltonian

    if not isinstance(request, dict) or request.get("schema") != SCHEMA_REQUEST:
        raise ValueError("unsupported finite request schema")
    kind = request.get("kind")
    if kind not in ("mass", "hamiltonian"):
        raise ValueError("kind must be mass or hamiltonian")
    options = request.get("options", {})
    if not isinstance(options, dict) or set(options)-{"max_dimension", "max_input_dimension", "rtol", "atol"}:
        raise ValueError("unknown finite numerical option")
    options = dict(options)
    for key in ("rtol", "atol"):
        if key in options:
            options[key] = float(options[key])

    backend = Backend(request["backend"])
    reference = matrix(request["reference"])
    n = reference.shape[0]
    limit = options.get("max_input_dimension", 1024)
    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
        raise ValueError("max_input_dimension must be a positive integer")
    if n > limit:
        return dict(status="resource_limit", reason="input matrix exceeds max_input_dimension",
                    required_dimension=n, max_input_dimension=limit, certified=False)
    clifford = [matrix(c) for c in request["clifford"]]
    generators = [matrix(g) for g in request["generators"]]
    if any(m.shape != reference.shape for m in clifford+generators):
        raise ValueError("representation matrices must match the reference size")
    # Only defer adjoint compatibility: multiplication is still checked here.
    # The finite reader changes the basis of reference, Clifford, groups and H
    # together if their supplied coordinates do not form a star representation.
    try:
        groups = backend.complete_groups(generators, n)
    except ValueError:
        groups = backend.complete_groups(generators, n, require_unitary=False)
    representation = FiniteRepresentation(reference, clifford, groups)
    answer = classify_hamiltonian(backend, representation, matrix(request["hamiltonian"]),
                                  require_involution=(kind == "mass"), **options)
    response = dict(status=answer["status"], coordinate_basis="complete-wa-reference-grading",
                    moduli=backend.moduli, convention="reference-flip", certified=False,
                    diagnostics=answer, real_space_version=real_space.__version__)
    if answer["status"] == "classified":
        response["coordinates"] = answer["label"]["coordinates"]
        response["gap_estimate"] = answer["gap_estimate"]
    elif "reason" in answer:
        response["reason"] = answer["reason"]
    return response


def main():
    """Read one stdin request and write one response, keeping diagnostics on stderr.

    Import the module beside this worker and report input, resource and backend
    failures as structured statuses. No source expression is evaluated from JSON.
    """
    library = Path(__file__).resolve().parent.parent
    sys.path.insert(0, str(library))
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(name, "1")
    schema = SCHEMA_RESPONSE
    try:
        # Only the response is written to stdout, even if an import is verbose.
        with contextlib.redirect_stdout(sys.stderr):
            request = json.load(sys.stdin)
            is_lattice = isinstance(request, dict) and request.get("schema") == "freefermionicSPT.lattice.request.v1"
            if is_lattice:
                schema = "freefermionicSPT.lattice.response.v1"
            import real_space
            if Path(real_space.__file__).resolve().parent != library/"real_space":
                raise ImportError("unexpected real_space module path")
            if is_lattice:
                from real_space.lattice_bridge import handle_lattice
                response = handle_lattice(request, scalar, matrix)
            else:
                response = handle(request)
    except ImportError as error:
        response = dict(status="backend_unavailable", reason=str(error), certified=False)
    except (ValueError, KeyError, TypeError, IndexError) as error:
        response = dict(status="invalid_input", reason=str(error), certified=False)
    except MemoryError:
        response = dict(status="resource_limit", reason="finite matrix allocation failed", certified=False)
    except Exception as error:
        response = dict(status="backend_error", reason=f"{type(error).__name__}: {error}", certified=False)
    response["schema"] = schema
    print(json.dumps(response, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
