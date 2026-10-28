"""New three-dimensional sources for the generic package cutoff API.

These inputs deliberately vary symmetry, hopping, geometry and disorder.
The global gaps below follow from full-space Fourier identities plus bounded
perturbations. Fourier data never supplies the finite RS-10 label. All three
directions have nonzero hopping. No extra reflection is assumed.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
import json
import math

import numpy as np
from scipy.linalg import block_diag

from real_space import BulkBounds, LatticeModel
from real_space.numerics import Ball, IV, exact_interval, up
from real_space.numerics import operator_bound


I2 = np.eye(2)
X = np.array([[0., 1.], [1., 0.]], complex)
Y = np.array([[0., -1j], [1j, 0.]], complex)
Z = np.diag([1., -1.])
BETA = np.kron(I2, Z)
ALPHA = tuple(np.kron(s, X) for s in (X, Y, Z))
TR = np.kron(1j*Y, I2)
PHS = np.kron(Y, Y)
CHIRAL = np.kron(I2, Y)


@dataclass(frozen=True)
class Example:
    symmetry: str
    mass: int
    velocities: tuple
    disorder: float
    chiral_term: float = 0.
    shear: tuple = ((1., 0., 0.), (0., 1., 0.), (0., 0., 1.))


EXAMPLES = {
    'aii-shear-nonperiodic': Example('AII', -5, (.92, 1.07, 1.03), .04,
        shear=((1., .25, 0.), (0., 1., .125), (0., 0., 1.))),
    'a-broken-tr-reference-phase': Example('A', 1, (1.05, .93, 1.02), .03, .12),
    'diii-anisotropic-nonperiodic': Example('DIII', -5, (1.04, .96, 1.06), .025),
}


def _lower(value):
    return math.nextafter(float(value.a), -math.inf)


def _upper(value):
    return math.nextafter(float(value.b), math.inf)


def disorder_sign(point):
    """A bounded deterministic, genuinely nonperiodic 3D Thue--Morse field."""
    return 1-2*(sum(abs(int(x)).bit_count() for x in point) % 2)


def disorder_weight(point):
    """Nonzero at zero, tends to zero at infinity, hence has no lattice period."""
    return disorder_sign(point)/(1+sum(int(x)**2 for x in point))


def _geometry(matrix, offsets):
    """Exact dyadic sheared-lattice membership and complete finite neighbors."""
    matrix = np.asarray(matrix, float)
    rational = [[Fraction.from_float(float(x)) for x in row] for row in matrix]
    inverse = np.linalg.inv(matrix)
    # All example matrices are upper unit-triangular dyadic shears; check the
    # exact rational inverse, rather than trusting np.linalg.inv for geometry.
    inverse_rational = [[Fraction.from_float(float(x)) for x in row] for row in inverse]
    for i, j in product(range(3), repeat=2):
        if sum(rational[i][k]*inverse_rational[k][j] for k in range(3)) != int(i == j):
            raise ValueError('example geometry needs an exactly representable dyadic inverse')
    inverse_bound = max(sum(abs(x) for x in row) for row in inverse_rational)

    def encode(point):
        return tuple(float(sum(row[k]*int(point[k]) for k in range(3))) for row in rational)

    def decode(point):
        physical = tuple(Fraction.from_float(float(x)) for x in point)
        result = [sum(row[k]*physical[k] for k in range(3)) for row in inverse_rational]
        if any(value.denominator != 1 for value in result):
            raise ValueError('query point is not on the exact example lattice')
        return tuple(int(value) for value in result)

    def sites(radius):
        radius = Fraction.from_float(float(radius))
        extent = math.ceil(inverse_bound*radius)
        for point in product(range(-extent, extent+1), repeat=3):
            physical = [sum(row[k]*point[k] for k in range(3)) for row in rational]
            if sum(x*x for x in physical) <= radius*radius:
                yield encode(point)

    def neighbors(point):
        integer = decode(point)
        return [encode(tuple(x+y for x, y in zip(integer, offset))) for offset in offsets]

    return sites, neighbors, encode, decode


def build_example(name, *, copies=1, add_reference=False):
    """Return (LatticeModel, proof/identity metadata) for a named new source.

    At mass=-1 the isotropic clean square is 1+2 sum_{i<j}q_i q_j.
    H_{-5}(k+(pi,pi,pi))=-H_{-1}(k), so mass=-5 has the same gap/norm.
    Anisotropy changes the full operator by at most sum_j|v_j-1|;
    bounded beta disorder costs at most its amplitude. At mass=+1 the
    anisotropic mass 1+sum q_j is >=1, so arbitrary real velocities retain
    gap>=1 before the two bounded onsite perturbations. The class-A source
    is explicitly homotopic to the reference: turn off the perturbations,
    then contract sin hopping and Wilson mass with mass coefficient >=1.
    TR/PHS matrices use the complete exported projective generator order.
    """
    if name not in EXAMPLES:
        raise ValueError('unknown example')
    if not isinstance(copies, int) or isinstance(copies, bool) or copies < 1:
        raise ValueError('copies must be a positive integer')
    spec = EXAMPLES[name]
    offsets = [(0, 0, 0)]
    hops = {(0, 0, 0): (spec.mass+3)*BETA+spec.chiral_term*CHIRAL}
    for axis, velocity in enumerate(spec.velocities):
        offset = tuple(int(i == axis) for i in range(3))
        offsets.extend((offset, tuple(-x for x in offset)))
        hops[offset] = (-BETA-1j*velocity*ALPHA[axis])/2
        hops[tuple(-x for x in offset)] = hops[offset].conj().T
    sites, neighbors, encode, decode = _geometry(spec.shear, offsets)
    disorder_matrix = np.eye(4) if spec.symmetry == 'A' else BETA
    # GAP's Group(()) exports its identity as the sole generator.
    generators = {'A': [np.eye(4)], 'AII': [TR], 'DIII': [TR, PHS]}[spec.symmetry]
    reference = np.kron(np.eye(copies), BETA)
    generators = [np.kron(np.eye(copies), matrix) for matrix in generators]
    if add_reference:
        reference = block_diag(reference, BETA)
        base_generators = {'A': [np.eye(4)], 'AII': [TR], 'DIII': [TR, PHS]}[spec.symmetry]
        generators = [block_diag(matrix, base) for matrix, base in zip(generators, base_generators)]
    size = len(reference)
    query_error = up(128*np.finfo(float).eps*(abs(spec.mass+3)
                      +sum(spec.velocities)+spec.disorder+spec.chiral_term+1))

    def block(x, y):
        left, right = decode(x), decode(y)
        offset = tuple(b-a for a, b in zip(left, right))
        value = hops.get(offset, np.zeros((4, 4), complex))
        if left == right:
            value = value+spec.disorder*disorder_weight(left)*disorder_matrix
        value = np.kron(np.eye(copies), value)
        if add_reference:
            value = block_diag(value, BETA if left == right else np.zeros((4, 4)))
        return Ball(value, query_error)

    loss = sum((abs(exact_interval(v)-1) for v in spec.velocities), IV.mpf(0))
    gap = 1-exact_interval(spec.disorder)-exact_interval(spec.chiral_term)
    if spec.mass in (-1, -5):
        gap -= loss
    norm = (5 if spec.mass in (-1, -5) else 7)+loss+spec.disorder+spec.chiral_term
    row = IV.mpf(0)
    moment = IV.mpf(0)
    propagation = IV.mpf(0)
    for offset, matrix in hops.items():
        bound = exact_interval(operator_bound(matrix))+exact_interval(query_error)
        if offset == (0, 0, 0):
            bound += spec.disorder
        row += bound
        point = encode(offset)
        distance = IV.sqrt(sum((exact_interval(x)**2 for x in point), IV.mpf(0)))
        moment += distance*bound
        if float(distance.b) > float(propagation.b):
            propagation = distance
    proof = dict(example=name, dimension=3, symmetry=spec.symmetry, mass=spec.mass,
        velocities=list(spec.velocities), disorder=spec.disorder,
        disorder_profile='decaying 3D signed Thue--Morse /(1+|integer point|^2)', chiral_term=spec.chiral_term,
        shear=[list(row) for row in spec.shear], copies=copies,
        reference_summand_added=bool(add_reference), source_internal_dimension=size,
        nonperiodic=spec.disorder > 0, extra_reflection_assumed=False,
        gap_method=('positive Wilson mass with arbitrary anisotropic velocity + Weyl onsite bound'
                    if spec.mass == 1 else 'H_-5(k+pi)=-H_-1(k); exact isotropic Clifford square + full-space Weyl anisotropy/disorder bound'),
        anisotropy_perturbation_upper=_upper(loss), gap_lower=_lower(gap),
        norm_upper=_upper(norm), query_error=query_error,
        exact_dyadic_geometry=True, known_bulk_reference_phase=spec.mass == 1,
        nonperiodicity_proof='field(0)=1 and field(n*v) tends to zero for every nonzero lattice vector v',
        finite_label_not_supplied=True)
    bounds = BulkBounds(norm=_upper(norm), gap=_lower(gap), row_sum=_upper(row),
        first_moment=_upper(moment), propagation=_upper(propagation),
        justification=json.dumps(proof, sort_keys=True), query_error=query_error)
    return LatticeModel(Ball(reference, 0., 1.), generators, sites, neighbors, block,
                        bounds, name=name+f', copies={copies}, reference={add_reference}'), proof
