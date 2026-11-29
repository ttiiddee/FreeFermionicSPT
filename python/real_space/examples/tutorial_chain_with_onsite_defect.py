"""Sec. 1.3-3. Run this chain with an onsite defect, or pass it to --model."""
from pathlib import Path
import sys

if __name__ == "__main__" and not __package__:
    example_dir = Path(__file__).resolve().parent
    if example_dir.parent.name == "real_space":
        sys.path.insert(0, str(example_dir.parent.parent))

#! @BeginCode Own H Python blocks
import numpy as np
from real_space import Backend, classify_real_space
from real_space import LatticeModel, integer_lattice

sx = np.array([[0, 1], [1, 0]])
sz = np.diag([1, -1])
hop = np.array([[1, 1], [-1, -1]]) / 2

def onsite(n):
    if n == 0:
        return sz / 4
    return np.zeros_like(sz)

def block(x, y):
    n, m = x[0], y[0]
    if m == n:
        return onsite(n)
    if m == n + 1:
        return hop
    if m == n - 1:
        return hop.conj().T
    return np.zeros_like(sz)
#! @EndCode

#! @BeginCode Own H Python model
def build_model(backend):
    sites, neighbors = integer_lattice(1, [(-1,), (0,), (1,)])
    generators = [np.eye(2) if g == backend.identity else sx
                  for g in backend.generators]
    return LatticeModel(reference=sz, generators=generators,
                        sites_in_ball=sites, neighbors=neighbors, block=block)
#! @EndCode

#! @BeginCode Own H Python classify
def chiral_symmetry(*, gap=None):
    return Backend.from_template(template="point", group="C1", dimension=1,
                                 lift="spinless", azClass="AIII", gap=gap)

if __name__ == "__main__":
    symmetry = chiral_symmetry()
    result = classify_real_space(symmetry, build_model(symmetry), R=2)
    if result.status != "classified":
        raise SystemExit(f"{result.status}: {result.diagnostics}")
    print(result.status, result.label["coordinates"],
          "moduli", result.label["moduli"])
#! @EndCode
