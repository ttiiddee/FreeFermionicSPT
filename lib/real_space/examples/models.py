"""Effective infinite models with analytic bulk bounds (no finite-box gap assumption)."""
import math
import numpy as np
from real_space import BulkBounds, LatticeModel, integer_lattice

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)


def chain(kind="D", topological=True, disorder=0.0):
    """Flat Kitaev/chiral/reflection chain; bounded onsite disorder is allowed.

    H_{x,x+1}=(Z+iY)/2, H_{x,x-1}=adjoint.  H^2=1 on the
    infinite line.  Onsite perturbations of norm <=a<1 give gap >=1-a.
    """
    if not 0 <= disorder < 1:
        raise ValueError("disorder must lie in [0,1)")
    source_generator = X if kind in ("D", "AIII") else Z
    forward = (Z + 1j * Y) / 2
    sites, neighbors = integer_lattice(1, [(0,), (1,), (-1,)])

    def block(x, y):
        if x == y:
            # Even disorder also preserves reflection.
            perturbation = disorder * ((int(x[0]) ** 2 % 7) / 3 - 1)
            return ((0 if topological else 1) + perturbation) * Z
        if not topological:
            return np.zeros((2, 2))
        if y[0] == x[0] + 1:
            return forward
        if y[0] == x[0] - 1:
            return forward.conj().T
        return np.zeros((2, 2))

    norm_bound, gap_bound = 1.0, 1.0
    row_bound = float(2 if topological else 1)
    if disorder:
        norm_bound = math.nextafter(1 + disorder, math.inf)
        gap_bound = math.nextafter(1 - disorder, -math.inf)
        row_bound = math.nextafter(row_bound + disorder, math.inf)
    bounds = BulkBounds(norm=norm_bound, gap=gap_bound, row_sum=row_bound,
                        first_moment=2 if topological else 0, propagation=1,
                        justification="H0^2=I on the full infinite line; onsite perturbation norm <= disorder")
    return LatticeModel(Z, [source_generator], sites, neighbors, block, bounds,
                        name=f"{kind} {'topological' if topological else 'reference'} chain")


def chern(mass=-1.0):
    """QWZ H(k)=sin(kx)X+sin(ky)Y+(m+cos(kx)+cos(ky))Z, m=-1.

    H(k)^2=1+2(1-cos(kx))(1-cos(ky)) >=1.  This supplies
    analytic bulk bounds; the implementation itself never uses momentum space.
    """
    if mass != -1:
        raise ValueError("this example's analytic certificate is for mass=-1")
    sites, neighbors = integer_lattice(2, [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)])
    blocks = {(0, 0): -Z, (1, 0): (Z - 1j * X) / 2, (-1, 0): (Z + 1j * X) / 2,
              (0, 1): (Z - 1j * Y) / 2, (0, -1): (Z + 1j * Y) / 2}

    def block(x, y):
        return blocks.get(tuple(b - a for a, b in zip(x, y)), np.zeros((2, 2)))

    bounds = BulkBounds(3, 1, 5, 4, 1, "exact identity H(k)^2=1+2(1-cos kx)(1-cos ky), spectrum bounded by 3")
    return LatticeModel(Z, [np.eye(2)], sites, neighbors, block, bounds, name="two-dimensional Chern model")
