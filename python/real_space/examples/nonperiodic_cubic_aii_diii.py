"""Sec. 4.3 and Appendix D.2. Nonperiodic AII and DIII models on the unit cubic lattice."""
from pathlib import Path
import sys

if __name__ == "__main__" and not __package__:
    example_dir = Path(__file__).resolve().parent
    if example_dir.parent.name == "real_space":
        sys.path.insert(0, str(example_dir.parent.parent))

import math
import numpy as np
from real_space import Backend, BulkBounds, LatticeModel, classify_real_space, integer_lattice

I = np.eye(2)
sigma_x = np.array([[0, 1], [1, 0]])
sigma_y = np.array([[0, -1j], [1j, 0]])
sigma_z = np.diag([1, -1])

Gamma0 = np.kron(I, sigma_z)
Gamma = tuple(np.kron(sigma, sigma_x) for sigma in (sigma_x, sigma_y, sigma_z))
U_T = np.kron(1j * sigma_y, I)
U_C = np.kron(sigma_y, sigma_y)


def nu(n):
    """Nonperiodic field, with b(q) the number of ones in the binary expansion."""
    parity = sum(abs(int(a)).bit_count() for a in n)
    return (-1) ** parity / (1 + sum(a*a for a in n))


def build_model(backend):
    """AII imposes T; DIII imposes both T and C on the same Hamiltonian."""
    zero = (0, 0, 0)
    hops = {}
    for axis, gamma in enumerate(Gamma):
        e = tuple(int(i == axis) for i in range(3))
        hops[e] = (-Gamma0 - 1j * gamma) / 2
        hops[tuple(-a for a in e)] = hops[e].conj().T
    sites, neighbors = integer_lattice(3, [zero, *hops])

    def block(n, m):
        if n == m:
            return (-2 + nu(n) / 10) * Gamma0
        return hops.get(tuple(b - a for a, b in zip(n, m)), np.zeros((4, 4)))

    # Both fix each site. T=U_T K preserves H and squares to -I.
    # DIII also imposes C=U_C K, which reverses H and squares to +I.
    onsite = {False: U_T, True: U_C}
    generators = [np.eye(4) if g == backend.identity else onsite[backend.odd[g]]
                  for g in backend.generators]
    bounds = BulkBounds(norm=6, gap=math.nextafter(0.9, 0), row_sum=9,
                        first_moment=6, propagation=1, query_error=1e-14,
                        justification="The clean gap is one; the onsite perturbation has norm 1/10.")
    return LatticeModel(Gamma0, generators, sites, neighbors, block, bounds,
                        name="nonperiodic cubic Hamiltonian")


def symmetry(az_class, *, gap=None):
    return Backend.from_template(template="point", group="C1", dimension=3,
                                 lift="spinless", azClass=az_class, gap=gap)


if __name__ == "__main__":
    for az_class in ("AII", "DIII"):
        backend = symmetry(az_class)
        model = build_model(backend)
        for R in (2, 3):
            result = classify_real_space(backend, model, R=R)
            if result.status != "classified":
                raise SystemExit(f"{az_class} at R={R}: {result.status} {result.diagnostics}")
            print(f"{az_class} at R={R}: {result.label['coordinates']}  moduli {result.label['moduli']}")
