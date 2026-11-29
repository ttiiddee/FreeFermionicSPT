"""Full GAP simple-module reduction, with all multiplicity couplings."""
from dataclasses import dataclass
import math
import numpy as np
from .modules import decompose_graded_module, site_orbits
from .numerics import (Ball, Inconclusive, IV, cyclotomic, decode_matrix,
                       exact_interval, frob, interval_float, kron, up, gamma,
                       sparse_left_product)

def _real_interval(encoded):
    value, error = cyclotomic(encoded)
    radius = exact_interval(error)+exact_interval(abs(value.imag))
    center = exact_interval(value.real)
    low, high = center-radius, center+radius
    return IV.mpf([math.nextafter(float(low.a), -math.inf), math.nextafter(float(high.b), math.inf)])


class SimpleCommutant:
    """Exact algebra with enclosed normalized basis and real regular matrices."""
    def __init__(self, backend, component):
        if "canonicalCommutants" not in backend.data:
            raise Inconclusive("GAP symmetry data lack canonical commutants for the Morita reduction")
        data = backend.data["canonicalCommutants"][component]
        self.component = component
        self.dimension = d = int(data["dimension"])
        self.simple = backend.canonical_representation(component)
        self.size = self.simple.reference.shape[0]
        norms = [_real_interval(v) for v in data["squaredNorms"]]
        if any(float(v.a) <= 0 for v in norms):
            raise Inconclusive("commutant Gram norm is not separated from zero")
        roots = [IV.sqrt(v) for v in norms]
        self.basis = []
        self.regular = []
        for a in range(d):
            factor, error = interval_float(1/roots[a])
            self.basis.append(decode_matrix(data["basis"][a]).scale(factor, error))
            value, errors = np.zeros((d, d)), np.zeros((d, d))
            for b in range(d):
                for k in range(d):
                    interval = _real_interval(data["multiplication"][a][b][k])*roots[k]/(roots[a]*roots[b])
                    value[k, b], errors[k, b] = interval_float(interval)
            self.regular.append(Ball(value, frob(errors)))
        value, errors = np.zeros((d, d)), np.zeros((d, d))
        for b in range(d):
            for k in range(d):
                value[k, b], errors[k, b] = interval_float(_real_interval(data["grading"][b][k])*roots[k]/roots[b])
        self.grading = Ball(value, frob(errors), up(1+frob(errors)))
        if hasattr(self.simple, "_star_basis_change"):
            self._transport_basis(*self.simple._star_basis_change)
        self.odd_basis = [self.simple.reference @ c for c in self.basis]
        self.odd_regular = [self.grading @ c for c in self.regular]

    def _transport_basis(self, change, inverse):
        """Transport the commutant with its canonical model, then orthonormalize.

        A nonunitary similarity can change the Hilbert-Schmidt Gram matrix of
        the exported commutant basis. The same real coefficient change must
        also be applied to its multiplication and grading matrices. This
        preserves the algebra and coordinate labels used by Morita reduction.
        """
        moved = [inverse @ a @ change for a in self.basis]
        d = self.dimension
        gram_value, gram_error = np.zeros((d, d)), np.zeros((d, d))
        for i, a in enumerate(moved):
            for j, b in enumerate(moved):
                value, error = (a.adjoint() @ b).trace_real()
                gram_value[i, j], gram_error[i, j] = value / self.size, error / self.size
        gram_value = (gram_value + gram_value.T) / 2
        values, vectors = np.linalg.eigh(gram_value)
        uncertainty = frob(gram_error) + gamma(32 * d) * frob(gram_value)
        lower = values[0] - uncertainty
        if lower <= 0:
            raise Inconclusive("normalized canonical commutant has unresolved Gram matrix")
        coefficients = (vectors / np.sqrt(values)) @ vectors.T
        back = (vectors * np.sqrt(values)) @ vectors.T
        forward_error = up(uncertainty / (2 * lower**1.5))
        back_error = up(uncertainty / (2 * math.sqrt(lower)))
        forward = Ball(coefficients, forward_error)
        reverse = Ball(back, back_error)

        def combination(basis, i):
            result = Ball(np.zeros(basis[0].shape, dtype=basis[0].value.dtype))
            for j, a in enumerate(basis):
                result = result + a.scale(coefficients[j, i], forward_error)
            return result

        self.basis = [combination(moved, i) for i in range(d)]
        self.regular = [reverse @ combination(self.regular, i) @ forward for i in range(d)]
        self.grading = reverse @ self.grading @ forward

    def project_centers(self, matrix):
        """Propose real coefficients; later reconstruction certifies projection."""
        n = matrix.shape[0]//self.size
        m = matrix.shape[1]//self.size
        blocks = matrix.reshape(n, self.size, m, self.size)
        return np.array([np.einsum("ij,aibj->ab", q.value.conj(), blocks, optimize=True).real/self.size
                         for q in self.odd_basis])

    def realize(self, coefficients, *, regular=False):
        """Enclose the exact algebra element with the given exact float coefficients."""
        basis = self.odd_regular if regular else self.odd_basis
        rows, columns = coefficients.shape[1:]
        d = basis[0].shape[0]
        result = Ball(np.zeros((rows*d, columns*d), float if regular else complex))
        for values, q in zip(coefficients, basis):
            result = result+kron(Ball(values), q)
        return result

    def coefficients_of_regular(self, a):
        """Numerical inverse on the odd regular image, for diagnostics/lifting."""
        n = a.shape[0]//self.dimension
        blocks = a.reshape(n, self.dimension, n, self.dimension)
        return np.array([np.einsum("ij,aibj->ab", q.value.conj(), blocks, optimize=True).real/self.dimension
                         for q in self.odd_regular])


@dataclass
class ReducedComponent:
    algebra: SimpleCommutant
    matrix: Ball
    parities: np.ndarray
    columns: np.ndarray
    support_sites: np.ndarray | None = None


class MoritaReduction:
    """Reference-preserving simple coordinates, with a full reconstruction bound.

    This dense entrance is for small independent comparisons. The same algebra
    and ReducedComponent are used by an orbit-local sparse entrance so that a
    large original finite matrix need not be allocated.
    """
    def __init__(self, backend, representation, *, decomposition=None, max_dimension=1024):
        self.backend = backend
        self.decomposition = decomposition or decompose_graded_module(backend, representation, max_dimension=max_dimension)
        self.algebras = [SimpleCommutant(backend, i) for i in range(len(backend.moduli))]

    def reduce(self, hamiltonian):
        u = self.decomposition.basis
        transformed = u.adjoint() @ hamiltonian @ u
        reconstruction = Ball(np.zeros(transformed.shape, complex))
        components = []
        block_error = 0.
        for algebra in self.algebras:
            summands = [s for s in self.decomposition.summands if s["component"] == algebra.component]
            if not summands:
                continue
            columns = np.concatenate([np.arange(s["start"], s["stop"]) for s in summands])
            coeff = algebra.project_centers(transformed.value[np.ix_(columns, columns)])
            physical = algebra.realize(coeff)
            physical = (physical+physical.adjoint()).scale(.5)
            reduced = algebra.realize(coeff, regular=True)
            reduced = (reduced+reduced.adjoint()).scale(.5)
            reconstruction.value[np.ix_(columns, columns)] = physical.value
            block_error = max(block_error, physical.error)
            components.append(ReducedComponent(algebra, reduced, np.array([s["parity"] for s in summands]), columns))
        reconstruction.error = block_error
        difference = transformed-reconstruction
        # Ordinary finite classification uses the measured residual. Retain the
        # conservative enclosure separately for callers that need that bound.
        self.reconstruction_residual = frob(difference.value)
        mismatch = up(frob(difference.value)+difference.error)
        return components, mismatch


def assemble_orbits(backend, bott, permutations, neighbors, sample_block, *, coordinate_error=0.,
                    max_orbit_dimension=1024, storage="dense"):
    """Assemble only regular multiplicity matrices from local hopping queries.

    A complete group orbit carries a small invariant representation. Reynolds
    bases are cached by its permutation action, within this fixed onsite
    representation. Hopping between distinct orbits is retained. Each orbit
    pair is projected and reconstructed before it is discarded; a block Schur
    bound certifies the full equivariant comparison, including all discarded
    cross-component couplings. No full finite Hamiltonian is allocated.
    Optional storage="sparse" returns SparseBall multiplicity matrices for
    the numerical finite classifier.
    """
    from .backend import FiniteRepresentation
    from .structured import SiteOperator
    import time
    import hashlib
    from scipy.sparse import coo_matrix
    from .matrices import SparseBall

    if storage not in ("dense", "sparse"):
        raise ValueError("orbit assembly storage must be dense or sparse")

    start = time.monotonic()
    algebras = [SimpleCommutant(backend, i) for i in range(len(backend.moduli))]
    orbits, parts, cache = [], [], {}
    totals = [0]*len(algebras)
    parities = [[] for _ in algebras]
    coordinates = [[] for _ in algebras]
    support_sites = [[] for _ in algebras]
    for raw in site_orbits(permutations):
        # Group traversal gives identical coordinates for repeated stabilizers,
        # even if their spatially sorted coordinates have a different order.
        orbit = tuple(dict.fromkeys(p[min(raw)] for p in permutations))
        if set(orbit) != set(raw):
            raise ValueError("incomplete finite group orbit")
        positions = {site: k for k, site in enumerate(orbit)}
        actions = tuple(tuple(positions[p[s]] for s in orbit) for p in permutations)
        if actions not in cache:
            unit = list(range(len(orbit)))
            rep = FiniteRepresentation(SiteOperator(unit, bott.reference),
                                      [SiteOperator(unit, c) for c in bott.retained],
                                      [SiteOperator(p, g) for p, g in zip(actions, bott.groups)])
            cache[actions] = decompose_graded_module(backend, rep, max_dimension=max_orbit_dimension,
                                                    _canonical=[a.simple for a in algebras])
        decomposition = cache[actions]
        local, global_indices = {}, {}
        physical_indices = (np.array(orbit)[:, None]*bott.size+np.arange(bott.size)).ravel()
        for i, algebra in enumerate(algebras):
            summands = [s for s in decomposition.summands if s["component"] == i]
            if not summands:
                continue
            local[i] = np.concatenate([np.arange(s["start"], s["stop"]) for s in summands])
            begin, end = totals[i], totals[i]+len(summands)
            global_indices[i] = np.arange(begin*algebra.dimension, end*algebra.dimension)
            totals[i] = end
            parities[i].extend(s["parity"] for s in summands)
            coordinates[i].extend(physical_indices[local[i]])
            support_sites[i].extend([orbit[0]]*len(summands))
        parts.append((decomposition.basis, local, global_indices))
        orbits.append(orbit)
    prepared = time.monotonic()
    coordinate_fingerprint = hashlib.sha256()
    for action, decomposition in sorted(cache.items()):
        coordinate_fingerprint.update(repr(action).encode("ascii"))
        coordinate_fingerprint.update(decomposition.basis.value.tobytes())
        coordinate_fingerprint.update(repr(decomposition.basis.error).encode("ascii"))
    arrays = ([np.zeros((m*a.dimension, m*a.dimension)) for m, a in zip(totals, algebras)]
              if storage == "dense" else [([], [], []) for _ in algebras])

    def store_block(component, rows, columns, value):
        if storage == "dense":
            arrays[component][np.ix_(rows, columns)] = value
        else:
            # Orbit pairs occupy disjoint coordinates. Keeping only exact
            # floating zeros introduces no additional truncation error.
            local_rows, local_columns = np.nonzero(value)
            chunks = arrays[component]
            chunks[0].append(rows[local_rows])
            chunks[1].append(columns[local_columns])
            chunks[2].append(value[local_rows, local_columns])
    site_orbit = {s: o for o, orbit in enumerate(orbits) for s in orbit}
    reconstruction_rows = np.zeros(len(orbits))
    regular_rows = np.zeros(len(orbits))
    pair_count = 0
    for o, orbit in enumerate(orbits):
        target_orbits = {site_orbit[t] for s in orbit for t in neighbors[s]}
        u, left_columns, left_indices = parts[o]
        for p in sorted(t for t in target_orbits if t >= o):
            target = orbits[p]
            target_positions = {site: k for k, site in enumerate(target)}
            v, right_columns, right_indices = parts[p]
            value = np.zeros((len(orbit)*bott.size, len(target)*bott.size), complex)
            row_error, col_error = np.zeros(len(orbit)), np.zeros(len(target))
            for a, s in enumerate(orbit):
                for t in neighbors[s]:
                    if t not in target_positions:
                        continue
                    b = target_positions[t]
                    # On a diagonal orbit block, compute each local pair once.
                    if o == p and b < a:
                        continue
                    block = sample_block(s, t)
                    rows = slice(a*bott.size, (a+1)*bott.size)
                    cols = slice(b*bott.size, (b+1)*bott.size)
                    value[rows, cols] = block.value
                    row_error[a] += block.error
                    col_error[b] += block.error
                    if o == p and a != b:
                        value[cols, rows] = block.value.conj().T
                        row_error[b] += block.error
                        col_error[a] += block.error
            uncertainty = up(math.sqrt(float(max(row_error))*float(max(col_error)))/
                             (1-gamma(2*(len(orbit)+len(target))+8)))
            block = Ball(value, uncertainty)
            if o == p:
                block = (block+block.adjoint()).scale(.5)
            # Sparse local hoppings act first; retain the complete transformed
            # block for the same reconstruction/cross-component check below.
            rotated = u.adjoint() @ sparse_left_product(block, v)
            rebuilt = np.zeros(rotated.shape, complex)
            physical_error, regular_error = 0., 0.
            for i, algebra in enumerate(algebras):
                if i not in left_columns or i not in right_columns:
                    continue
                select = np.ix_(left_columns[i], right_columns[i])
                coeff = algebra.project_centers(rotated.value[select])
                physical = algebra.realize(coeff)
                regular = algebra.realize(coeff, regular=True)
                if o == p:
                    physical = (physical+physical.adjoint()).scale(.5)
                    regular = (regular+regular.adjoint()).scale(.5)
                rebuilt[select] = physical.value
                store_block(i, left_indices[i], right_indices[i], regular.value)
                if o != p:
                    store_block(i, right_indices[i], left_indices[i], regular.value.T)
                physical_error = max(physical_error, physical.error)
                regular_error = max(regular_error, regular.error)
            residual = rotated-Ball(rebuilt, physical_error)
            mismatch = up(frob(residual.value)+residual.error)
            reconstruction_rows[o] += mismatch
            regular_rows[o] += regular_error
            if p != o:
                reconstruction_rows[p] += mismatch
                regular_rows[p] += regular_error
            pair_count += 1
    allowance = 1-gamma(2*len(orbits)+8)
    mismatch = up(float(max(reconstruction_rows))/allowance+coordinate_error)
    error = up(float(max(regular_rows))/allowance)
    if storage == "sparse":
        arrays = [coo_matrix((np.concatenate(values) if values else [],
                              (np.concatenate(rows) if rows else [],
                               np.concatenate(columns) if columns else [])),
                             shape=(m*a.dimension, m*a.dimension)).tocsr()
                  for (rows, columns, values), m, a in zip(arrays, totals, algebras)]
    matrix_type = Ball if storage == "dense" else SparseBall
    components = [ReducedComponent(a, matrix_type(value, error), np.asarray(signs), np.asarray(cols), np.asarray(sites))
                  for a, value, signs, cols, sites in zip(algebras, arrays, parities, coordinates, support_sites) if len(signs)]
    report = {"orbit_count": len(orbits), "basis_patterns": len(cache),
              "largest_orbit": max(map(len, orbits)), "assembled_orbit_pairs": pair_count,
              "basis_error": max(u.error for u, _, _ in parts),
              "component_dimensions": [c.matrix.shape[0] for c in components],
              "multiplicities": totals, "regular_assembly_error": error,
              "reconstruction_error": mismatch, "basis_seconds": prepared-start,
              "assembly_seconds": time.monotonic()-prepared,
              "stored_matrix_bytes": sum(a.nbytes for a in arrays) if storage == "dense" else
                  sum(a.data.nbytes+a.indices.nbytes+a.indptr.nbytes for a in arrays),
              "largest_original_block_dimension": max(map(len, orbits))*bott.size,
              "full_matrix_allocated": False, "scalar_field": "real", "storage": storage,
              "coordinate_fingerprint": coordinate_fingerprint.hexdigest()}
    return components, mismatch, report


