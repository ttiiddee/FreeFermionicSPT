"""Three-dimensional Wilson--Dirac sources, with global analytic bounds.

These are genuine cubic-lattice models with hopping in all three directions.
These functions supply only the input model. No expected invariant is
supplied to the classification pipeline.
"""
import math
import numpy as np

from real_space import BulkBounds, LatticeModel, integer_lattice
from real_space.numerics import Ball

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1., -1.])
BETA = np.kron(I2, Z)
ALPHA = [np.kron(sigma, X) for sigma in (X, Y, Z)]
TIME_REVERSAL = np.kron(1j*Y, I2)
CHIRAL = np.kron(I2, Y)


def disorder_sign(point):
    """Exact, nonperiodic, invariant under signed coordinate permutations."""
    return 1 - 2*(sum(abs(int(x)).bit_count() for x in point) % 2)


def build_model(symmetry='AII', mass=-1., disorder=0., copies=1, disorder_profile='thue-morse'):
    """H(k)=sum sin(k_j)alpha_j+(mass+sum(1-cos(k_j)))beta.

    For mass=-1, set q_j=1-cos(k_j). Then H(k)^2 equals
    1+2 sum_{i<j}q_i q_j, hence gap >=1 and norm <=5.
    For mass=+1 it equals 1+4 sum q_j+2 sum_{i<j}q_i q_j,
    hence gap >=1 and norm <=7. A bounded onsite beta disorder has
    norm <=disorder and gives a full-space gap >=1-disorder.
    """
    if symmetry not in ('AII', 'AIII', 'AII-inversion'):
        raise ValueError('supported cubic symmetries: AII, AIII, AII-inversion')
    if mass not in (-1., 1.) or not math.isfinite(disorder) or not 0 <= disorder < 1:
        raise ValueError('certified sources require mass = +/-1 and 0 <= disorder < 1')
    if not isinstance(copies, int) or isinstance(copies, bool) or copies < 1:
        raise ValueError('copies must be a positive integer')
    if disorder_profile not in ('thue-morse', 'xz'):
        raise ValueError('supported disorder profiles: thue-morse, xz')
    lift = lambda matrix: np.kron(np.eye(copies), matrix)
    beta, alpha = lift(BETA), [lift(a) for a in ALPHA]
    offsets = [(0, 0, 0)]
    for axis in range(3):
        off = tuple(int(i == axis) for i in range(3))
        offsets.extend((off, tuple(-x for x in off)))
    sites, neighbors = integer_lattice(3, offsets)
    hops = {(0, 0, 0): (mass+3)*beta}
    for axis in range(3):
        off = tuple(int(i == axis) for i in range(3))
        hops[off] = (-beta-1j*alpha[axis])/2
        hops[tuple(-x for x in off)] = hops[off].conj().T
    zero = np.zeros_like(beta)

    def block(x, y):
        off = tuple(int(b-a) for a, b in zip(x, y))
        if x == y:
            if disorder_profile == 'thue-morse':
                weight = disorder_sign(x)
            else:
                # |2*x*z| <= x*x+z*z <= 1+|point|^2. It preserves
                # inversion, but changes sign under reflection in z alone.
                ix, iy, iz = map(int, x)
                weight = (2*ix*iz)/(1+ix*ix+iy*iy+iz*iz)
            return hops[(0, 0, 0)] + disorder*weight*beta
        return hops.get(off, zero)

    generators = [lift(TIME_REVERSAL)] if symmetry != 'AIII' else [lift(CHIRAL)]
    if symmetry == 'AII-inversion':
        generators.append(beta)
    bound = lambda x: math.nextafter(float(x), math.inf)
    gap = math.nextafter(1-disorder, -math.inf)
    norm = bound((5 if mass == -1 else 7)+disorder)
    # Each off-diagonal block has operator norm one, despite its nonnormal
    # form. Its two singular values are 0 and 1 by the Clifford relations.
    bounds = BulkBounds(norm=norm, gap=gap,
        row_sum=bound(abs(mass+3)+6+disorder), first_moment=bound(6), propagation=1.,
        justification='exact cubic Clifford square and Weyl bound for global onsite disorder',
        dirac_commutator=3.,
        dirac_square_cover=((math.nextafter(gap*gap, -math.inf), 3.),),
        dirac_bounds_justification='i sum c_j d_j K has three norm-one terms; onsite disorder commutes with positions',
        query_error=bound(8*np.finfo(float).eps*(abs(mass+3)+disorder+1)))
    return LatticeModel(Ball(beta, 0., 1.), generators, sites, neighbors, block,
                        bounds, name=f'3D cubic {symmetry}, mass={mass}, disorder={disorder}, copies={copies}, profile={disorder_profile}')
