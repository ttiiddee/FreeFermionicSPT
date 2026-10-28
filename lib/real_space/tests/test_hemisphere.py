"""Mathematical and failure-status regression tests of the public entry."""
from dataclasses import replace
import sys
import unittest
import numpy as np
from scipy.linalg import block_diag, eigvalsh
from real_space import (Ball, BottMap, FiniteRepresentation, HemisphereParameterization,
                        assemble_hemisphere, classify_real_space)
from real_space.examples import load_example
from real_space.morita import MoritaReduction
from real_space.structured import SiteOperator


class HemisphereTests(unittest.TestCase):
    def test_boundary_is_equator_with_exact_zero_hopping_weight(self):
        theta = HemisphereParameterization(2., 2)
        self.assertEqual(theta((0., 0.))[0], 1.)
        for x in ((2., 0.), (3., 0.), (0., -2.)):
            t, v = theta(x)
            self.assertEqual(t, 0.)
            np.testing.assert_allclose(v, np.array(x)/np.linalg.norm(x), atol=1e-14)
            self.assertFalse(theta.contains(x))
        t, v = theta((1., 0.))
        np.testing.assert_allclose([t, *v], [2**-.5, 2**-.5, 0.], atol=1e-14)

    def test_topological_chains_and_near_zero_failure(self):
        for name, expected in [('AIII1', [-1]), ('D1', [1])]:
            backend, model, _ = load_example(name)
            result = classify_real_space(backend, model, R=1.25)
            self.assertEqual(result.status, 'classified')
            self.assertEqual(result.label['coordinates'], expected)
            self.assertEqual(result.finite_system.assembly['sites'], 3)
            self.assertEqual(result.finite_system.assembly['original_dimension'], 12)
            self.assertFalse(result.diagnostics['certified'])
            bad = classify_real_space(backend, model, R=1.)
            self.assertEqual(bad.status, 'near_zero')
            self.assertIsNone(bad.label)

    def test_rounded_hexagonal_boundary_keeps_whole_orbits(self):
        theta = HemisphereParameterization(3., 3)
        for point in ((3., 0., 0.), (1.5, 1.5*np.sqrt(3.), 0.)):
            self.assertFalse(theta.contains(point))
            self.assertEqual(theta(point)[0], 0.)
        backend, model, _ = load_example('bi-h1')
        finite = assemble_hemisphere(backend, model, R=3.)
        self.assertTrue(finite.assembly['all_original_symmetries_retained'])
        self.assertTrue(all(theta.contains(x) for x in finite.sites))

    def test_c4_full_label_and_known_small_radius_mismatch(self):
        backend, model, _ = load_example('rotation2')
        good = classify_real_space(backend, model, R=2.)
        small = classify_real_space(backend, model, R=1.5)
        self.assertEqual(good.label['coordinates'], [1, -1, -1, 0])
        self.assertEqual(small.label['coordinates'], [2, -1, -1, 0])
        self.assertEqual(good.finite_system.assembly['sites'], 9)
        self.assertEqual(len(good.finite_system.components), 4)

    def test_reference_and_two_torsion_additivity(self):
        backend, model, _ = load_example('D1')
        ref = model.reference
        reference_model = replace(model, block=lambda x, y: ref if x == y else np.zeros_like(ref))
        result = classify_real_space(backend, reference_model, R=1.25)
        self.assertEqual(result.label['coordinates'], [0])
        double = replace(model, reference=block_diag(ref, ref),
            generators=[block_diag(g, g) for g in model.generators],
            block=lambda x, y: block_diag(model.block(x, y), model.block(x, y)))
        result = classify_real_space(backend, double, R=1.25)
        self.assertEqual(result.label['coordinates'], [0])

    def test_dense_formula_matches_orbit_assembly(self):
        backend, model, _ = load_example('AIII1')
        finite = assemble_hemisphere(backend, model, R=1.25)
        bott = BottMap(backend, model)
        theta = HemisphereParameterization(1.25, 1)
        sites = finite.sites
        full = np.zeros((len(sites)*bott.size,)*2, complex)
        for i, x in enumerate(sites):
            tx, vx = theta(x)
            for j, y in enumerate(sites):
                ty, _ = theta(y)
                value = np.sqrt(tx*ty)*np.kron(bott.grade.value, model.block(x, y))
                if i == j:
                    value += sum((v*c.value for v, c in zip(vx, bott.plus)), np.zeros_like(value))
                full[i*bott.size:(i+1)*bott.size, j*bott.size:(j+1)*bott.size] = value
        unit = list(range(len(sites)))
        rep = FiniteRepresentation(SiteOperator(unit, bott.reference),
            [SiteOperator(unit, c) for c in bott.retained], [SiteOperator(unit, g) for g in bott.groups])
        components, _ = MoritaReduction(backend, rep).reduce(Ball(full, 1e-12))
        for a, b in zip(components, finite.components):
            np.testing.assert_allclose(eigvalsh(a.matrix.value), eigvalsh(b.matrix.value.toarray()), atol=1e-10)

    def test_resource_failure_no_label_and_bounds_optional(self):
        backend, model, _ = load_example('D1')
        result = classify_real_space(backend, model, R=1.25, max_dimension=1)
        self.assertEqual(result.status, 'resource_limit')
        self.assertIsNone(result.label)
        result = classify_real_space(backend, replace(model, bounds=None), R=1.25)
        self.assertEqual(result.label['coordinates'], [1])
        with self.assertRaises(TypeError):
            classify_real_space(backend, model, R=1.25, T=2.)

    def test_physical_symmetry_violation_rejected(self):
        backend, model, _ = load_example('D1')
        broken = replace(model, block=lambda x, y: model.block(x, y)+(.1*np.eye(2) if x == y else 0))
        with self.assertRaisesRegex(ValueError, 'physical symmetry'):
            assemble_hemisphere(backend, broken, R=1.25)

    def test_legacy_certifiers_not_imported(self):
        for name in ('scales', 'radial_safe', 'sparse_inertia', 'profile_path', 'radial_cutoff'):
            self.assertNotIn('real_space.'+name, sys.modules)


if __name__ == '__main__':
    unittest.main()
