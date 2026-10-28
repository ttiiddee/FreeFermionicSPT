"""Historical hexagonal H1/H3 hopping models, without a bulk-gap search."""
import math
import numpy as np
from scipy.linalg import block_diag
from real_space import LatticeModel
from real_space.numerics import Ball

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
BETA = np.kron(I2, Z)
GAMMA = [np.kron(Z, X), -np.kron(I2, Y), np.kron(X, X)]
ROOT3 = math.sqrt(3)


def terms(j, mass=2):
    """Return cosine/sine coefficient vectors in (beta,Gx,Gy,Gz) order.

The phases are p=k.a1, q=k.a2, z=kz; a1=(1,0), a2=(1/2,sqrt(3)/2).
H_j = (mass-w) beta + f_jx Gx + f_jy Gy + 2 sin(z) Gz.
w=3-cos(p)-cos(q)-cos(q-p)+2(1-cos z).
"""
    cos = {(0, 0, 0): np.array([mass - 5., 0, 0, 0]),
           (1, 0, 0): np.array([1., 0, 0, 0]),
           (0, 1, 0): np.array([1., 0, 0, 0]),
           (-1, 1, 0): np.array([1., 0, 0, 0]),
           (0, 0, 1): np.array([2., 0, 0, 0])}
    sin = {(0, 0, 1): np.array([0., 0, 0, 2.])}
    if j == 1:
        for offset, direction in [((1, 0, 0), (1., 0.)),
                                  ((0, 1, 0), (.5, ROOT3/2)),
                                  ((-1, 1, 0), (-.5, ROOT3/2))]:
            sin[offset] = np.array([0., 4*direction[0]/3, 4*direction[1]/3, 0.])
    elif j == 3:
        for offset, coefficient in [((1, 0, 0), -2.), ((0, 1, 0), 2.), ((-1, 1, 0), -2.)]:
            sin[offset] = np.array([0., coefficient, 0., 0.])
        c = -2/(3*ROOT3)
        for offset, coefficient in [((1, 1, 0), c), ((-1, 2, 0), -c), ((-2, 1, 0), c)]:
            sin[offset] = np.array([0., 0., coefficient, 0.])
    else:
        raise ValueError('j must be 1 or 3')
    return cos, sin


def build_model(j, mass=2, scale=100):
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError('scale must be positive')
    cos, sin = terms(j, mass)
    matrices = [BETA, *GAMMA]
    hops = {}

    def add(offset, coefficients):
        matrix = sum((a*b for a, b in zip(coefficients, matrices)), np.zeros((4, 4), complex))
        hops[offset] = hops.get(offset, np.zeros((4, 4), complex)) + matrix

    for offset, c in cos.items():
        if offset == (0, 0, 0):
            add(offset, c)
        else:
            add(offset, c/2); add(tuple(-x for x in offset), c/2)
    for offset, c in sin.items():
        add(offset, c/(2j)); add(tuple(-x for x in offset), -c/(2j))
    hops = {o: v/scale for o, v in hops.items()}
    # Exact source is the cyclotomic trigonometric polynomial. Bound query
    # error covers the finite arithmetic in the coefficients above.
    query_error = 1e-12/scale
    gap_report = dict(positive_energy_divisor=scale, bulk_gap_search=False)

    def encode(o):
        return (float(o[0]+o[1]/2), float(ROOT3*o[1]/2), float(o[2]))

    def decode(x):
        b = round(2*x[1]/ROOT3)
        return (round(x[0]-b/2), b, round(x[2]))

    def sites(radius):
        extent = math.ceil(2*radius/ROOT3)+1
        numerator, denominator = float(radius).as_integer_ratio()
        yield encode((0, 0, 0))
        # Expanding integer cube boundaries let the package stop promptly at
        # its dimension limit, even when automatic certified radii are huge.
        for s in range(1, extent+1):
            shell = []
            for b in range(-s, s+1):
                for c in range(-s, s+1):
                    shell.extend(((s,b,c),(-s,b,c)))
            for a in range(-s+1, s):
                for c in range(-s, s+1):
                    shell.extend(((a,s,c),(a,-s,c)))
            for a in range(-s+1, s):
                for b in range(-s+1, s):
                    shell.extend(((a,b,s),(a,b,-s)))
            for a, b, c in shell:
                if (a*a+a*b+b*b+c*c)*denominator**2 <= numerator**2:
                    yield encode((a, b, c))

    def neighbors(x):
        o = decode(x)
        return [encode(tuple(a+b for a, b in zip(o, d))) for d in hops]

    def block(x, y):
        u, v = decode(x), decode(y)
        return Ball(hops.get(tuple(b-a for a, b in zip(u, v)), np.zeros((4, 4))), query_error)

    ss = np.diag([complex(-.5, -ROOT3/2), -complex(-.5, ROOT3/2),
                  complex(-.5, ROOT3/2), -complex(-.5, -ROOT3/2)]) if j == 1 else BETA
    generators = [Ball(ss.conj().T, 1e-13), Ball(1j*np.kron(X, I2)), Ball(np.kron(Y, I2))]
    bounds = None
    model = LatticeModel(-BETA, generators, sites, neighbors, block, bounds,
                         name=f'hexagonal H{j} finite-range regularization, mass={mass}, divisor={scale}')
    return model, gap_report, hops


def build_stack(mass=2, scale=100):
    """Actual direct-sum hopping input, before h, discretization or labeling."""
    one, c1, h1 = build_model(1, mass, scale)
    three, c3, h3 = build_model(3, mass, scale)
    e = block_diag(one.reference, three.reference)
    generators = [Ball(block_diag(a.value, b.value), max(a.error, b.error))
                  for a, b in zip(one.generators, three.generators)]
    def block(x, y):
        a, b = one.block(x, y), three.block(x, y)
        return Ball(block_diag(a.value, b.value), max(a.error, b.error))
    bounds = None
    certificate = dict(positive_energy_divisor=scale, bulk_gap_search=False)
    hops = {o:block_diag(h1.get(o,np.zeros((4,4))),h3.get(o,np.zeros((4,4)))) for o in h1.keys() | h3.keys()}
    return LatticeModel(e, generators, three.sites_in_ball, three.neighbors, block, bounds,
                        name=f'hexagonal H1 direct-sum H3, mass={mass}, divisor={scale}'), certificate, hops


