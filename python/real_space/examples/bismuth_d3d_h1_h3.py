"""Sec. 4.2 and Appendix D.1. H1, H3 and their direct sum in the D3d bismuth models."""
from pathlib import Path
import sys

if __name__ == "__main__" and not __package__:
    example_dir = Path(__file__).resolve().parent
    if example_dir.parent.name == "real_space":
        sys.path.insert(0, str(example_dir.parent.parent))

import math
import numpy as np
from scipy.linalg import block_diag
from real_space import Backend, LatticeModel, classify_real_space
from real_space.numerics import Ball

I = np.eye(2)
sigma_x = np.array([[0, 1], [1, 0]])
sigma_y = np.array([[0, -1j], [1j, 0]])
sigma_z = np.diag([1, -1])

sqrt3 = math.sqrt(3)
Gamma0 = np.kron(I, sigma_z)
Gamma1 = np.kron(sigma_z, sigma_x)
Gamma2 = -np.kron(I, sigma_y)
Gamma3 = np.kron(sigma_x, sigma_x)


def physical_position(n):
    """n1 a1 + n2 a2 + n3 a3 in the paper's Cartesian axes."""
    a, b, c = n
    return (a + b/2, sqrt3*b/2, c)


def integer_label(x):
    b = round(2*x[1]/sqrt3)
    return (round(x[0] - b/2), b, round(x[2]))


def sites_in_ball(radius):
    # |x_n|^2 = a^2 + a*b + b^2 + c^2 is an integer. In each (b,c)
    # row, (2*a + b)^2 <= 4*(R^2 - c^2) - 3*b^2.
    p, q = float(radius).as_integer_ratio()
    r2 = (p*p) // (q*q)
    for c in range(-math.isqrt(r2), math.isqrt(r2) + 1):
        layer = 4*(r2 - c*c)
        limit_b = math.isqrt(layer // 3)
        for b in range(-limit_b, limit_b + 1):
            width = math.isqrt(layer - 3*b*b)
            for a in range(-((width + b)//2), (width - b)//2 + 1):
                yield physical_position((a, b, c))


def build_model(j):
    """The forward blocks are the entries of the paper's real-space hopping table."""
    if j == 1:
        forward = {
            (1, 0, 0): Gamma0/2 - 2j*Gamma1/3,
            (0, 1, 0): Gamma0/2 - 1j*Gamma1/3 - 1j*sqrt3*Gamma2/3,
            (-1, 1, 0): Gamma0/2 + 1j*Gamma1/3 - 1j*sqrt3*Gamma2/3,
            (0, 0, 1): Gamma0 - 1j*Gamma3,
        }
        w = np.exp(2j*np.pi/3)
        U_s6 = np.diag([w.conjugate(), -w, w, -w.conjugate()])
    elif j == 3:
        forward = {
            (1, 0, 0): Gamma0/2 + 1j*Gamma1,
            (0, 1, 0): Gamma0/2 - 1j*Gamma1,
            (-1, 1, 0): Gamma0/2 + 1j*Gamma1,
            (0, 0, 1): Gamma0 - 1j*Gamma3,
            (1, 1, 0): 1j*Gamma2/(3*sqrt3),
            (-1, 2, 0): -1j*Gamma2/(3*sqrt3),
            (-2, 1, 0): 1j*Gamma2/(3*sqrt3),
        }
        U_s6 = Gamma0
    else:
        raise ValueError("The paper defines H1 and H3.")
    hops = {(0, 0, 0): -3*Gamma0, **forward}
    for displacement, matrix in forward.items():
        hops[tuple(-k for k in displacement)] = matrix.conj().T

    def neighbors(x):
        n = integer_label(x)
        return [physical_position(tuple(a+b for a, b in zip(n, d))) for d in hops]

    def block(x, y):
        d = tuple(b-a for a, b in zip(integer_label(x), integer_label(y)))
        return Ball(hops.get(d, np.zeros((4, 4))), 1e-13)

    U_mx = 1j*np.kron(sigma_x, I)
    U_T = np.kron(sigma_y, I)
    # symmetry() orders the generators as s6^{-1}, mx, T; only U_T multiplies K.
    generators = [Ball(U_s6.conj().T, 1e-13), Ball(U_mx), Ball(U_T)]
    return LatticeModel(-Gamma0, generators, sites_in_ball, neighbors, block, name=f"H{j}")


def build_stack(H1, H3):
    """H1 direct sum H3, including both symmetry actions and references."""
    generators = [Ball(block_diag(a.value, b.value), max(a.error, b.error))
                  for a, b in zip(H1.generators, H3.generators)]

    def block(x, y):
        a, b = H1.block(x, y), H3.block(x, y)
        return Ball(block_diag(a.value, b.value), max(a.error, b.error))

    # H3 contains every displacement of H1.
    return LatticeModel(block_diag(H1.reference, H3.reference), generators,
                        sites_in_ball, H3.neighbors, block, name="H1 direct sum H3")


def symmetry(*, gap=None):
    """The catalog mirror acts as mx in the paper's Cartesian axes."""
    return Backend.from_template(
        template="point", group="D3d", lift="spin-half", azClass="AII",
        spatialBasis=[[0, -1, 0], [1, 0, 0], [0, 0, 1]], gap=gap,
    )


if __name__ == "__main__":
    backend = symmetry()
    H1, H3 = build_model(1), build_model(3)
    stack = build_stack(H1, H3)
    for R in (2, 3):
        coordinates = []
        for name, model in [("H1", H1), ("H3", H3), ("H1 + H3", stack)]:
            result = classify_real_space(backend, model, R=R)
            if result.status != "classified":
                raise SystemExit(f"{name} at R={R}: {result.status} {result.diagnostics}")
            coordinates.append(result.label["coordinates"])
            print(f"{name} at R={R}: {result.label['coordinates']}  moduli {result.label['moduli']}")
        index_h1, index_h3, index_stack = coordinates
        if [a + b for a, b in zip(index_h1, index_h3)] != index_stack:
            raise ValueError("The three integer indices do not add under direct sum.")
