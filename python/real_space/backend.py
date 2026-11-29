"""Exact GAP-generated probes applied to the finite spectral-window module."""
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .numerics import Ball, Inconclusive, cyclotomic, decode_matrix, identity, frob, up, gamma, spectral_window


def check_zero(a, message):
    if a.value.size and float(np.max(np.abs(a.value))) > a.error * (1 + 1e-12) + 1e-300:
        raise ValueError(message)


@dataclass
class FiniteRepresentation:
    reference: Ball
    clifford: list[Ball]
    groups: list[Ball]


class Backend:
    """The algebra A_sym^(chi_s V), with its exact WA coordinate convention.

    Build exact data from a GAP symmetry template or definition.
    Untwisting the Clifford action recovers space.
    """

    def __init__(self, data):
        if data.get("schema") != "freefermionicSPT.real_space.v1":
            raise ValueError("unsupported real-space backend schema")
        self.data = data
        self.dimension = int(data["dimension"])
        self.moduli = list(data["moduli"])
        self.real_dimensions = list(data["realDimensions"])
        self.probes = data["probes"]
        if not (len(self.moduli) == len(self.real_dimensions) == len(self.probes)):
            raise ValueError("inconsistent component data")
        if any(m not in (0, 1, 2) for m in self.moduli) or any(d <= 0 for d in self.real_dimensions):
            raise ValueError("invalid classification factors")
        self.anti = [bool(x) for x in data["antiunitary"]]
        self.odd = [bool(x) for x in data["odd"]]
        self.order = len(self.anti)
        self.generators = data["generators"]
        self.identity = data["identity"]
        self.table = data["multiplication"]
        self.phases = [[cyclotomic(z) for z in row] for row in data["multiplier"]]
        self.action = [decode_matrix(x) for x in data["cliffordAction"]]
        self.spatial_action = [r.scale(-1 if a else 1) for r, a in zip(self.action, self.anti)]
        if any(r.value.shape != (self.dimension, self.dimension) for r in self.action):
            raise ValueError("invalid representation dimension")

    @classmethod
    def from_template(cls, *, template, group, gap=None, **options):
        """Build exact data with BuildSymmetryInfo using named GAP template
        fields (e.g. azClass, dimension, lift, pairing).
        """
        from .gap_symmetry import symmetry_data
        spec = dict(template=template, group=group, **options)
        return cls(symmetry_data({"template": spec}, gap))

    @classmethod
    def from_gap_source(cls, source, *, gap=None):
        """Execute a trusted GAP function body returning a symmetry record or algebra."""
        from .gap_symmetry import symmetry_data
        if not isinstance(source, str) or not source.strip():
            raise ValueError("expected a nonempty GAP symmetry definition")
        return cls(symmetry_data({"source": source}, gap))

    @classmethod
    def from_gap_file(cls, filename, *, gap=None):
        """Execute a trusted GAP function body returning a symmetry info record
        or a TwistedGroupCliffordAlgebra. A file may begin with local declarations.
        """
        from .gap_symmetry import symmetry_data
        path = Path(filename).expanduser().resolve(strict=True)
        return cls(symmetry_data({"file": str(path)}, gap))

    def onsite_linear_elements(self):
        """Exact kernel of the spatial action, restricted to linear elements.

        The GAP exporter writes rational 0 and 1 with conductor one. No floating
        coordinate tolerance is used to decide whether a symmetry moves a site.
        """
        def rational_equals(encoded, expected):
            conductor, coefficients = encoded
            return (conductor == 1 and len(coefficients) == 1
                    and coefficients[0][1] > 0
                    and coefficients[0][0] == expected*coefficients[0][1])

        result = []
        for g, action in enumerate(self.data["cliffordAction"]):
            if self.anti[g] or g == self.identity:
                continue
            if len(action) != self.dimension or any(len(row) != self.dimension for row in action):
                continue
            if all(rational_equals(value, int(i == j))
                   for i, row in enumerate(action) for j, value in enumerate(row)):
                result.append(g)
        return result

    def complete_groups(self, generators, dimension, error=0.0, *, require_unitary=True):
        """Expand the projective representation without changing its basis.

        The finite input reader can defer the star condition until the reference,
        Clifford operators and Hamiltonian undergo a COMMON change of basis.
        Multiplication relations are checked even when require_unitary=False.
        """
        if len(generators) != len(self.generators):
            raise ValueError("group matrices must follow the exported generator order")
        generators = [x if isinstance(x, Ball) else Ball(x, error) for x in generators]
        result = [None] * self.order
        result[self.identity] = identity(dimension)
        queue = [self.identity]
        for i in queue:
            for j, gen in enumerate(self.generators):
                b = generators[j].conjugate() if self.anti[i] else generators[j]
                phase, pe = self.phases[i][gen]
                # Exact phases have modulus one, so conjugation is inversion.
                candidate = (result[i] @ b).scale(phase.conjugate(), pe)
                k = self.table[i][gen]
                if result[k] is None:
                    result[k] = candidate
                    if require_unitary:
                        result[k].bound = up(1 + candidate.error)
                    queue.append(k)
                else:
                    check_zero(result[k] - candidate, "projective group generator relations fail")
        if any(r is None for r in result):
            raise ValueError("exported generators do not generate the group")
        # Check all products, including multiplier and antiunitarity.
        for i in range(self.order):
            if require_unitary:
                check_zero(result[i] @ result[i].adjoint() - identity(dimension), "group action is not unitary")
            for j in range(self.order):
                b = result[j].conjugate() if self.anti[i] else result[j]
                phase, pe = self.phases[i][j]
                check_zero(result[i] @ b - result[self.table[i][j]].scale(phase, pe),
                           "projective multiplication table fails")
        return result

    def canonical_representation(self, component=0):
        from .unitarity import prepare_star_representation

        model = self.data["canonicalModels"][component]
        ref = decode_matrix(model["reference"])
        cl = [decode_matrix(x) for x in model["clifford"]]
        generators = [decode_matrix(x) for x in model["generators"]]
        try:
            # Preserve the existing tight norm bounds for already unitary data.
            groups = self.complete_groups(generators, len(ref.value))
        except ValueError:
            groups = self.complete_groups(generators, len(ref.value), require_unitary=False)
        rep, _, _ = prepare_star_representation(self, FiniteRepresentation(ref, cl, groups))
        if rep.reference.bound is None:
            rep.reference.bound = up(1 + rep.reference.error)
        return rep

    def module_projections(self):
        terms = self.data.get("moduleProjections")
        if terms is None:
            raise Inconclusive("GAP symmetry data lack complete module projections")
        if len(terms) != len(self.moduli):
            raise ValueError("inconsistent module projection data")
        return terms

    def trace_algebra_element(self, terms, rep, grading=None):
        """Real trace, also for structured site permutations and polar masses.

        A complex-antilinear operator has real trace zero. Its action is not
        discarded elsewhere; this identity applies only to its real trace.
        """
        value, error = 0., 0.
        for term in terms:
            if self.anti[term["group"]]:
                continue
            coefficient, ce = cyclotomic(term["coefficient"])
            operator = rep.groups[term["group"]]
            for j in reversed(term["clifford"]):
                operator = rep.clifford[j] @ operator
            if grading is not None and hasattr(grading, "trace_product"):
                t, e = grading.trace_product(operator)
            else:
                if grading is not None:
                    operator = grading @ operator
                if hasattr(operator, "trace_complex"):
                    t, e = operator.trace_complex()
                else:
                    t = complex(np.trace(operator.value))
                    e = up(len(operator.value)*operator.error
                           + gamma(2*len(operator.value)+2)*float(np.sum(np.abs(np.diag(operator.value)))))
            v = 2*(coefficient*t).real
            value += v
            error = up(error+2*((abs(coefficient)+ce)*e+ce*abs(t))
                       + gamma(8)*(abs(value)+abs(coefficient)*abs(t)*2))
        return value, error

    def module_multiplicities(self, rep, grading=None, *, validate=False):
        """Identify the full graded A-module, not just its stable quotient.

        For the reference grading this depends only on the representation.
        This inventory does not replace the relative RS-10 flip module,
        especially in components with two-torsion.
        """
        grading = rep.reference if grading is None else grading
        if validate:
            self.validate(rep, grading)
        result = []
        def integer(trace, error, dimension):
            value, radius = trace/dimension, up(error/dimension+gamma(4)*abs(trace/dimension))
            rounded = round(value)
            if abs(value-rounded) > radius or abs(value-rounded)+radius >= .5:
                raise Inconclusive("simple-module multiplicity is not isolated by the trace enclosure")
            return rounded, radius
        for i, terms in enumerate(self.module_projections()):
            trace, error = self.trace_algebra_element(terms, rep)
            total, radius = integer(trace, error, self.real_dimensions[i])
            if total < 0:
                raise Inconclusive("negative simple-module multiplicity")
            entry = {"component": i, "simple_real_dimension": self.real_dimensions[i],
                     "total": total, "total_error": radius,
                     "parity_pair": self.moduli[i] == 0}
            if self.moduli[i] == 0:
                trace, error = self.trace_algebra_element(self.probes[i], rep, grading)
                signed, radius = integer(trace, error, self.real_dimensions[i])
                if abs(signed) > total or (total-signed) % 2:
                    raise Inconclusive("inconsistent parity multiplicities")
                entry.update(positive=(total+signed)//2, negative=(total-signed)//2,
                             signed_error=radius)
            result.append(entry)
        n = grading.shape[0]
        if sum(v["total"]*v["simple_real_dimension"] for v in result) != 2*n:
            raise Inconclusive("simple modules do not account for the complete representation")
        return result

    def validate(self, rep, mass=None, *, check_star=True):
        """Check all algebra relations; optionally defer only adjoint relations.

        check_star=False is for constructing a compatible positive metric. It
        does not relax squares, grading, covariance or projective multiplication.
        """
        if mass is not None and not isinstance(mass, Ball):
            mass = Ball(mass.value, mass.error, mass.norm)
        n = len(rep.reference.value)
        e = rep.reference
        if check_star:
            check_zero(e - e.adjoint(), "reference is not self-adjoint")
        check_zero(e @ e - identity(n), "reference is not an involution")
        if len(rep.clifford) != self.dimension or len(rep.groups) != self.order:
            raise ValueError("incorrect number of symmetry or Clifford operators")
        for i, c in enumerate(rep.clifford):
            if check_star:
                check_zero(c - c.adjoint(), "Clifford generator is not self-adjoint")
            check_zero(c @ c - identity(n), "Clifford square is not +1")
            check_zero(c @ e + e @ c, "Clifford/reference relation fails")
            for d in rep.clifford[:i]:
                check_zero(c @ d + d @ c, "Clifford anticommutation fails")
        for g, U in enumerate(rep.groups):
            if check_star:
                check_zero(U @ U.adjoint() - identity(n), "group action is not unitary")
            for k, W in enumerate(rep.groups):
                wc = W.conjugate() if self.anti[g] else W
                phase, pe = self.phases[g][k]
                check_zero(U @ wc - rep.groups[self.table[g][k]].scale(phase, pe),
                           "projective group multiplication fails")
            sign = -1 if self.odd[g] else 1
            ec = e.conjugate() if self.anti[g] else e
            check_zero(U @ ec - (e @ U).scale(sign), "reference symmetry fails")
            for j, c in enumerate(rep.clifford):
                cc = c.conjugate() if self.anti[g] else c
                target = Ball(np.zeros((n, n)))
                for k, ck in enumerate(rep.clifford):
                    target = target + ck.scale(self.action[g].value[k, j], self.action[g].error)
                check_zero(U @ cc - (target @ U).scale(sign), "Clifford covariance fails")
        if mass is not None:
            if check_star:
                check_zero(mass - mass.adjoint(), "mass is not self-adjoint")
            check_zero(mass @ mass - identity(n), "mass is not an involution")
            for c in rep.clifford:
                check_zero(mass @ c + c @ mass, "mass/Clifford relation fails")
            for g, U in enumerate(rep.groups):
                mc = mass.conjugate() if self.anti[g] else mass
                check_zero(U @ mc - (mass @ U).scale(-1 if self.odd[g] else 1), "mass symmetry fails")

    def evaluate_probe(self, component, rep):
        n = len(rep.reference.value)
        linear = Ball(np.zeros((n, n)))
        antilinear = Ball(np.zeros((n, n)))
        for term in self.probes[component]:
            c, err = cyclotomic(term["coefficient"])
            mat = identity(n).scale(c, err)
            for j in term["clifford"]:
                mat = mat @ rep.clifford[j]
            mat = mat @ rep.groups[term["group"]]
            if self.anti[term["group"]]:
                antilinear = antilinear + mat
            else:
                linear = linear + mat
        check_zero(antilinear, "classification probe is not complex linear")
        linear.bound = up(1 + linear.error)  # exact probe is a projection or graded involution
        return linear

    def classify(self, mass, rep, validate=True, method="window"):
        if validate:
            self.validate(rep, mass)
        if method not in ("window", "trace", "auto"):
            raise ValueError("classification method must be window, trace, or auto")
        if method == "trace" or (method == "auto" and 2 not in self.moduli):
            try:
                return self.classify_integer_traces(mass, rep)
            except Inconclusive:
                if method == "trace":
                    raise
                # A low-rank spectral window can have a sharper trace error
                # than the whole-module integer formula. Both compute RS-10.
        p, window = (mass.spectral_window(rep.reference) if hasattr(mass, "spectral_window")
                     else spectral_window(mass, rep.reference))
        coordinates, raw, errors = [], [], []
        for i, modulus in enumerate(self.moduli):
            if modulus == 1 or p.basis.shape[1] == 0:
                coordinates.append(0); raw.append(0.0); errors.append(0.0)
                continue
            basis = Ball(p.basis)
            compressed = self.compress_probe(i, rep, basis, graded=(modulus == 0))
            trace, err = compressed.trace_real()
            # The exact probe is a projection or a graded involution. The
            # reference is unitary, so the exact tested operator has norm <=1.
            err = up(err + 2 * p.basis.shape[1] * p.subspace_error)
            # Real trace is twice complex real trace.  This is the simple
            # graded module dimension, including all spinor multiplicities.
            scale = 2 / self.real_dimensions[i]
            value, error = trace * scale, up(err * scale + abs(trace * scale) * 1e-15)
            integer = round(value)
            if abs(value - integer) > error or abs(value - integer) + error >= 0.5:
                raise Inconclusive(f"module trace {value:g} +/- {error:g} does not isolate one integer "
                                   f"in component {i}; refine the query or precision")
            coordinates.append(integer if modulus == 0 else integer % modulus)
            raw.append(value); errors.append(error)
        return {"coordinates": coordinates, "moduli": self.moduli, "raw_coordinates": raw,
                "coordinate_error_bounds": errors, "spectral_window": window,
                "method": "spectral-window traces",
                "convention": "reference-flip", "is_zero": all(x == 0 for x in coordinates)}

    def classify_integer_traces(self, mass, rep):
        """Relative integer class Tr_R((e-m) z_i)/(2 n_i).

        This follows from the paper's graded-module trace formula and the
        RS-10 identity [W,m]-[W,e]=-2 ind(m;e). Division by two is valid only
        on Z factors. Reject Z2 rather than erase its torsion information.
        """
        if 2 in self.moduli:
            raise ValueError("relative whole-module traces do not determine Z2 components; use the spectral window")
        coordinates, raw, errors = [], [], []
        for i, modulus in enumerate(self.moduli):
            if modulus == 1:
                coordinates.append(0); raw.append(0.); errors.append(0.)
                continue
            if hasattr(mass, "trace_product") and not any(self.anti[t["group"]] for t in self.probes[i]):
                trace, error = 0j, 0.
                for term in self.probes[i]:
                    coefficient, ce = cyclotomic(term["coefficient"])
                    operator = rep.groups[term["group"]]
                    for j in reversed(term["clifford"]):
                        operator = rep.clifford[j] @ operator
                    et, ee = rep.reference.trace_product(operator)
                    mt, me = mass.trace_product(operator)
                    trace += coefficient*(et-mt)
                    error = up(error + (abs(coefficient)+ce)*(ee+me)
                               + ce*abs(et-mt) + 1e-14*abs(coefficient)*(abs(et)+abs(mt)))
                trace = trace.real
            else:
                probe = self.evaluate_probe(i, rep)
                dense_mass = mass if isinstance(mass, Ball) else Ball(mass.value, mass.error, mass.norm)
                dense_ref = rep.reference if isinstance(rep.reference, Ball) else rep.reference.dense()
                trace, error = ((dense_ref-dense_mass) @ probe).trace_real()
            # Complex real trace is half the real trace, cancelling the 2.
            value = trace/self.real_dimensions[i]
            error = up(error/self.real_dimensions[i]+abs(value)*1e-15)
            integer = round(value)
            if abs(value-integer) > error or abs(value-integer)+error >= .5:
                raise Inconclusive(f"relative trace {value:g} +/- {error:g} does not isolate one integer in component {i}")
            coordinates.append(integer); raw.append(value); errors.append(error)
        return {"coordinates": coordinates, "moduli": self.moduli, "raw_coordinates": raw,
                "coordinate_error_bounds": errors, "spectral_window": None,
                "method": "relative integer traces", "convention": "reference-flip",
                "is_zero": all(x == 0 for x in coordinates)}

    def compress_probe(self, component, rep, basis, *, graded=False):
        """Evaluate B* E Z B (or B* Z B), without forming the dense probe Z.

        Preserve the right-to-left order of each Clifford/group monomial.
        Ball arithmetic encloses every rectangular product. If an exporter
        supplies cancelling antilinear terms, retain the full-matrix check:
        vanishing on B alone would not prove complex linearity.
        """
        if any(self.anti[t["group"]] for t in self.probes[component]):
            probe = self.evaluate_probe(component, rep)
            operator = rep.reference @ probe if graded else probe
            return basis.adjoint() @ operator @ basis
        applied = Ball(np.zeros(basis.value.shape))
        for term in self.probes[component]:
            coefficient, error = cyclotomic(term["coefficient"])
            value = rep.groups[term["group"]] @ basis
            for j in reversed(term["clifford"]):
                value = rep.clifford[j] @ value
            applied = applied + value.scale(coefficient, error)
        if graded:
            applied = rep.reference @ applied
        return basis.adjoint() @ applied
