"""Sec. 4.1. The SSH and Majorana chains have the same hoppings and different symmetries."""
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

def build_model(backend):
    """The paper fixes t1=0 and t2=1; its reference is sigma_z."""
    t1, t2 = 0, 1
    hopping = t2 * (sigma_z + 1j * sigma_y) / 2
    blocks = {0: t1 * sigma_z, 1: hopping, -1: hopping.conj().T}
    sites, neighbors = integer_lattice(1, [(0,), (1,), (-1,)])

    def block(x, y):
        return blocks.get(y[0] - x[0], np.zeros((2, 2)))

    # Both fix each site, square to +I and reverse H. SSH uses the linear
    # S = sigma_x; Majorana uses the antiunitary C = sigma_x K.
    generators = [I if g == backend.identity else sigma_x for g in backend.generators]
    bounds = BulkBounds(norm=1, gap=1, row_sum=2, first_moment=2, propagation=1,
                        justification="H^2 = I on the infinite chain.")
    return LatticeModel(sigma_z, generators, sites, neighbors, block, bounds,
                        name="SSH / Majorana chain")


def symmetry(az_class, *, gap=None):
    return Backend.from_template(template="point", group="C1", dimension=1,
                                 lift="spinless", azClass=az_class, gap=gap)


if __name__ == "__main__":
    # The symmetry selects S=sigma_x or C=sigma_x K on the same lattice.
    for name, az_class in [("SSH", "AIII"), ("Majorana", "D")]:
        backend = symmetry(az_class)
        model = build_model(backend)
        result = classify_real_space(backend, model, R=2)
        if result.status != "classified":
            raise SystemExit(f"{name}: {result.status} {result.diagnostics}")
        print(f"{name} at R=2: {result.label['coordinates']}  moduli {result.label['moduli']}")
