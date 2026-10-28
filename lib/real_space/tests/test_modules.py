from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import block_diag

from real_space import Backend, Ball, FiniteRepresentation
from real_space.modules import (averaged_intertwiner, decompose_graded_module,
                                site_orbits, restrict_site_representation,
                                _normalized_simple_intertwiner)
from real_space.numerics import identity
from real_space.structured import SiteOperator


DATA = Path(__file__).parent/"data"


def stack(representations):
    return FiniteRepresentation(Ball(block_diag(*[r.reference.value for r in representations])),
                                [Ball(block_diag(*[r.clifford[j].value for r in representations]))
                                 for j in range(len(representations[0].clifford))],
                                [Ball(block_diag(*[r.groups[g].value for r in representations]))
                                 for g in range(len(representations[0].groups))])


def rotate(backend, rep, u):
    return FiniteRepresentation(Ball(u @ rep.reference.value @ u.conj().T, 1e-12),
                                [Ball(u @ c.value @ u.conj().T, 1e-12) for c in rep.clifford],
                                [Ball(u @ g.value @ (u.T if backend.anti[i] else u.conj().T), 1e-12)
                                 for i, g in enumerate(rep.groups)])


class ModuleTests(unittest.TestCase):
    def test_reaveraging_weak_projection_encloses_the_known_isometry(self):
        backend = Backend.load(DATA/"AI0.json")
        source = backend.canonical_representation()
        d = source.reference.shape[0]
        opposite = FiniteRepresentation(source.reference.scale(-1),
                                        source.clifford, source.groups)
        target = stack([source, opposite])
        known = np.vstack([np.eye(d), np.zeros((d, d))])
        seed = np.vstack([1e-4*np.eye(d), np.eye(d)])
        first = _normalized_simple_intertwiner(
            averaged_intertwiner(backend, source, target, Ball(seed)))
        second = _normalized_simple_intertwiner(
            averaged_intertwiner(backend, source, target, Ball(first.value)))
        self.assertLess(second.error, first.error/100)
        self.assertLess(np.linalg.norm(second.value-known, 2), second.error)
        # Reprojection must retain uncertainty in the symmetry data.
        uncertain = FiniteRepresentation(Ball(target.reference.value, 1e-5),
                                         target.clifford, target.groups)
        again = _normalized_simple_intertwiner(
            averaged_intertwiner(backend, source, uncertain, Ball(first.value)))
        self.assertGreater(again.error, 1e-6)

    def test_refinement_preserves_inventory_and_the_option_to_use_old_search(self):
        backend = Backend.load(DATA/"AII0.json")
        source = backend.canonical_representation()
        original = stack([source]*8)
        old = decompose_graded_module(backend, original, refine_intertwiners=False)
        new = decompose_graded_module(backend, original)
        self.assertEqual(old.inventory, new.inventory)
        self.assertTrue(any(s["refined_intertwiner"] for s in new.summands))
        self.assertFalse(any(s["refined_intertwiner"] for s in old.summands))
        for s in new.summands:
            self.assertLessEqual(s["intertwiner_error"], s["initial_intertwiner_error"])
        u = new.basis.value
        self.assertLess(np.linalg.norm(u.conj().T@u-np.eye(len(u)), 2), 3*new.basis.error)

    def test_all_components_including_topologically_trivial_ones(self):
        for name in ("A0", "D0", "AI0", "AII0", "D1", "AIII1", "rotation2", "internal3"):
            backend = Backend.load(DATA/(name+".json"))
            for i in range(len(backend.moduli)):
                rep = backend.canonical_representation(i)
                info = backend.module_multiplicities(rep)
                self.assertEqual([v["total"] for v in info], [int(i == j) for j in range(len(info))])
                opposite = backend.module_multiplicities(rep, rep.reference.scale(-1))
                if backend.moduli[i] == 0:
                    self.assertEqual((info[i]["positive"], info[i]["negative"]), (1, 0))
                    self.assertEqual((opposite[i]["positive"], opposite[i]["negative"]), (0, 1))
                else:
                    self.assertEqual(opposite[i]["total"], 1)

    def test_reynolds_recovers_known_intertwiner_with_antiunitarity_and_clifford(self):
        rng = np.random.default_rng(30)
        for name in ("A0", "AI0", "AII0", "D1", "AIII1", "internal3"):
            backend = Backend.load(DATA/(name+".json"))
            source = backend.canonical_representation()
            n = source.reference.shape[0]
            u, _ = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
            target = rotate(backend, source, u)
            averaged = averaged_intertwiner(backend, source, target, u)
            self.assertLess(np.linalg.norm(averaged.value-u, 2), averaged.error)
            # Averaging the opposite grading must kill nonisomorphic parity
            # modules in an integer component; do not forget the reference.
            if backend.moduli[0] == 0:
                target.reference = target.reference.scale(-1)
                killed = averaged_intertwiner(backend, source, target, u)
                self.assertLess(np.linalg.norm(killed.value, 2), killed.error)

    def test_one_simple_at_a_time_in_arbitrary_complex_basis(self):
        rng = np.random.default_rng(31)
        for name in ("A0", "AI0", "AII0", "D0", "D1", "AIII1", "internal3"):
            backend = Backend.load(DATA/(name+".json"))
            representations = []
            for i in range(len(backend.moduli)):
                source = backend.canonical_representation(i)
                representations.extend([source, source])
                if backend.moduli[i] == 0:
                    representations.append(FiniteRepresentation(source.reference.scale(-1), source.clifford, source.groups))
            original = stack(representations)
            n = original.reference.shape[0]
            u, _ = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
            target = rotate(backend, original, u)
            result = decompose_graded_module(backend, target)
            columns = result.basis.value
            self.assertEqual(len(result.summands), len(representations))
            self.assertLess(np.linalg.norm(columns.conj().T @ columns-np.eye(n), 2), 3*result.basis.error)
            for summand in result.summands:
                source = backend.canonical_representation(summand["component"])
                source.reference = source.reference.scale(summand["parity"])
                v = columns[:, summand["start"]:summand["stop"]]
                allowance = 4*result.basis.error+1e-10
                self.assertLess(np.linalg.norm(target.reference.value @ v-v @ source.reference.value), allowance)
                for a, b in zip(target.clifford, source.clifford):
                    self.assertLess(np.linalg.norm(a.value @ v-v @ b.value), allowance)
                for g in range(backend.order):
                    vc = v.conj() if backend.anti[g] else v
                    self.assertLess(np.linalg.norm(target.groups[g].value @ vc-v @ source.groups[g].value), allowance)

    def test_orbits_preserve_representation_but_need_not_preserve_hamiltonian(self):
        permutations = [[0, 1, 2, 3], [1, 0, 3, 2]]
        self.assertEqual(site_orbits(permutations), [(0, 1), (2, 3)])
        swap = SiteOperator(permutations[1], identity(1))
        h = np.kron(np.array([[0., 1.], [1., 0.]]), np.eye(2))
        np.testing.assert_array_equal(h @ swap.value, swap.value @ h)
        self.assertEqual(np.linalg.norm(h[:2, 2:]), np.sqrt(2))
        rep = FiniteRepresentation(SiteOperator(permutations[0], identity(1)), [],
                                   [SiteOperator(p, identity(1)) for p in permutations])
        small = restrict_site_representation(rep, (0, 1))
        np.testing.assert_array_equal(small.groups[1].value, [[0, 1], [1, 0]])
        with self.assertRaises(ValueError):
            restrict_site_representation(rep, (0, 2))


if __name__ == "__main__":
    unittest.main()
