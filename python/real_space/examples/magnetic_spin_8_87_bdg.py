"""Sec. 4.4 and Appendix D.3. A BdG Hamiltonian with magnetic spin point group 8.87."""
from pathlib import Path
import sys

if __name__ == "__main__" and not __package__:
    example_dir = Path(__file__).resolve().parent
    if example_dir.parent.name == "real_space":
        sys.path.insert(0, str(example_dir.parent.parent))

import numpy as np
from real_space import Backend, BulkBounds, LatticeModel, classify_real_space, integer_lattice

I = np.eye(2)
sigma_x = np.array([[0, 1], [1, 0]])
sigma_y = np.array([[0, -1j], [1j, 0]])
sigma_z = np.diag([1, -1])

def tensor(nambu, orbital, spin):
    return np.kron(nambu, np.kron(orbital, spin))


Gamma0 = tensor(sigma_z, I, I)
Gamma = (tensor(sigma_x, sigma_x, sigma_x),
         -tensor(sigma_y, sigma_z, sigma_z),
         tensor(sigma_x, I, sigma_z))


def build_model():
    """Unit cubic lattice; fixed nearest-neighbor pairing and onsite 2 Gamma0."""
    hops = {(0, 0, 0): 2*Gamma0}
    for axis, gamma in enumerate(Gamma):
        e = tuple(int(i == axis) for i in range(3))
        hops[e] = (-Gamma0 - 1j*gamma)/2
        hops[tuple(-a for a in e)] = hops[e].conj().T
    sites, neighbors = integer_lattice(3, hops)

    def block(n, m):
        d = tuple(b - a for a, b in zip(n, m))
        return hops.get(d, np.zeros((8, 8)))

    # The primed mirrors and C act with complex conjugation.
    U_mx = 1j*tensor(I, I, sigma_z)
    U_my = 1j*tensor(I, I, sigma_y)
    U_mz = -1j*tensor(I, I, sigma_z)
    U_C = tensor(sigma_x, I, I)
    # Catalog order: my' mz', mx my' mz', mx my', C. Since my' is
    # antiunitary, it conjugates the matrix of mz' in their product.
    U_yz = U_my @ U_mz.conj()
    # In the template's normalized pairing gauge C is i times the paper's C.
    generators = [U_yz, U_mx @ U_yz, U_mx @ U_my, 1j*U_C]
    bounds = BulkBounds(norm=5, gap=1, row_sum=8, first_moment=6, propagation=1,
                        justification="The clean Clifford square lies between I and 25 I.")
    return LatticeModel(Gamma0, generators, sites, neighbors, block, bounds,
                        name="magnetic spin-point 8.87 BdG")


def symmetry(*, gap=None):
    """Look up the space and spin actions of SPGENPOS group 8.87 in GAP."""
    # chi(mx,my',mz')=(-1,+1,-1) gives (-1,+1,-1) on the three catalog products.
    return Backend.from_template(
        template="spin-point", group="8.87", lift="spin-half", system="bdg",
        particleHoleSquare=1, pairing={"kind": "character", "representation": [-1, 1, -1]},
        gap=gap,
    )


if __name__ == "__main__":
    backend = symmetry()
    model = build_model()
    for R in (2, 3):
        result = classify_real_space(backend, model, R=R)
        if result.status != "classified":
            raise SystemExit(f"8.87 at R={R}: {result.status} {result.diagnostics}")
        print(f"8.87 BdG at R={R}: {result.label['coordinates']}  moduli {result.label['moduli']}")
