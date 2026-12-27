import random
import unittest
from fractions import Fraction
from itertools import product

from cspideal.model import (
    EQ, IMP, NAND, OR, XOR, certificate_degree, consistent_int,
    domain_generator, forbidden_generator, graph_edges, graph_solutions,
    hilbert, identity_basis, identity_dim, le_identity, le_points,
    min_identity_degree, monomials, nullspace, padd, pconst, peval, pmul,
    polymorphism_count, psub, pvar, rank_int, reduce_multilinear,
    relation_from_mask, rref, schaefer_classes, solutions, unary_points,
    vanishes_on,
)


class TestExactLinalg(unittest.TestCase):
    def test_rank_matches_fraction_rref(self):
        rng = random.Random(1)
        for _ in range(300):
            rows, cols = rng.randint(1, 8), rng.randint(1, 9)
            m = [[rng.randint(-3, 3) for _ in range(cols)]
                 for _ in range(rows)]
            self.assertEqual(rank_int(m), len(rref(m)[1]))

    def test_consistent(self):
        self.assertTrue(consistent_int([[2, 0], [0, 2]], [1, 1]))
        self.assertFalse(consistent_int([[1, 1], [2, 2]], [1, 3]))
        self.assertTrue(consistent_int([[0, 0]], [0]))
        self.assertFalse(consistent_int([[0, 0]], [1]))

    def test_nullspace(self):
        basis = nullspace([[1, 1, 1], [1, -1, 0]])
        self.assertEqual(len(basis), 1)
        v = basis[0]
        self.assertEqual(v[0] + v[1] + v[2], 0)
        self.assertEqual(v[0] - v[1], 0)


class TestRelations(unittest.TestCase):
    def test_binary_census_all_bijunctive(self):
        # Every binary Boolean relation is bijunctive, hence Schaefer
        # tractable; hardness needs arity >= 3.
        for mask in range(16):
            rel = relation_from_mask(mask, 2)
            self.assertIn("bij", schaefer_classes(rel))

    def test_ternary_census_hard_count(self):
        hard = [m for m in range(256)
                if not schaefer_classes(relation_from_mask(m, 3))]
        self.assertEqual(len(hard), 54)

    def test_named_classes(self):
        self.assertEqual(schaefer_classes(EQ),
                         frozenset({"horn", "dual", "bij", "aff"}))
        self.assertEqual(schaefer_classes(XOR), frozenset({"bij", "aff"}))
        self.assertEqual(schaefer_classes(OR), frozenset({"bij", "dual"}))
        self.assertEqual(schaefer_classes(NAND), frozenset({"bij", "horn"}))
        self.assertEqual(schaefer_classes(IMP),
                         frozenset({"bij", "dual", "horn"}))

    def test_nae_and_one_in_three_hard(self):
        nae = frozenset(t for t in product([0, 1], repeat=3)
                        if t not in [(0, 0, 0), (1, 1, 1)])
        one = frozenset(t for t in product([0, 1], repeat=3) if sum(t) == 1)
        self.assertEqual(schaefer_classes(nae), frozenset())
        self.assertEqual(schaefer_classes(one), frozenset())
        self.assertEqual(min_identity_degree(sorted(one), 3), 1)
        self.assertEqual(min_identity_degree(sorted(nae), 3), 2)

    def test_polymorphism_counts(self):
        self.assertEqual(polymorphism_count(EQ, 2), 16)
        self.assertEqual(polymorphism_count(EQ, 3), 256)
        self.assertEqual(polymorphism_count(XOR, 2), 4)
        self.assertEqual(polymorphism_count(OR, 3), 40)


class TestIdentities(unittest.TestCase):
    def test_binary_min_degree_by_size(self):
        # size 0: constant 1; size 1-2: linear; size 3: quadratic
        # clause polynomial; size 4: only domain identities x^2 - x.
        expect = {0: 0, 1: 1, 2: 1, 3: 2, 4: 2}
        for mask in range(16):
            rel = sorted(relation_from_mask(mask, 2))
            self.assertEqual(min_identity_degree(rel, 2), expect[len(rel)])

    def test_or_identity_basis(self):
        basis = identity_basis(sorted(OR), 2, 2)
        self.assertEqual(len(basis), 3)  # (1-x)(1-y), x^2-x, y^2-y span
        for f in basis:
            self.assertTrue(vanishes_on(f, sorted(OR)))

    def test_full_cube_only_domain_identities(self):
        pts = list(product([0, 1], repeat=3))
        self.assertEqual(identity_dim(pts, 3, 1), 0)
        self.assertEqual(identity_dim(pts, 3, 2, multilinear=True), 0)
        self.assertEqual(identity_dim(pts, 3, 2), 3)  # x_i^2 - x_i

    def test_empty_solution_set(self):
        self.assertEqual(min_identity_degree([], 3), 0)
        self.assertEqual(hilbert([], 3, 2), 0)
        self.assertEqual(identity_dim([], 3, 2), len(monomials(3, 2)))

    def test_hilbert_saturates_at_solution_count(self):
        for kind in ("path", "cycle", "star", "complete"):
            for rel in (EQ, XOR, OR, IMP, NAND):
                sols = graph_solutions(kind, 6, rel)
                if sols:
                    self.assertEqual(hilbert(sols, 6, 6, True), len(sols))

    def test_or_path_fibonacci_and_saturation(self):
        for n, fib in [(4, 8), (5, 13), (6, 21), (7, 34), (8, 55)]:
            sols = graph_solutions("path", n, OR)
            self.assertEqual(len(sols), fib)
            sat = next(d for d in range(n + 1)
                       if hilbert(sols, n, d, True) == len(sols))
            self.assertEqual(sat, (n + 1) // 2)

    def test_imp_path_linear_saturation(self):
        sols = graph_solutions("path", 8, IMP)
        self.assertEqual(len(sols), 9)
        self.assertEqual(hilbert(sols, 8, 1, True), 9)


class TestThresholdFamily(unittest.TestCase):
    def test_le_min_degree_is_m_plus_1(self):
        for m in range(1, 7):
            pts = le_points(m)
            self.assertIn((0, 0), pts)  # all-zero satisfies a <= b
            self.assertEqual(min_identity_degree(pts, 2, m + 2), m + 1)
            self.assertEqual(hilbert(pts, 2, m), len(pts))

    def test_le_identity_vanishes(self):
        for m in range(1, 7):
            f = le_identity(m)
            self.assertTrue(vanishes_on(f, le_points(m)))
            # and it does not vanish just outside: (m, 0) gives m! != 0
            self.assertNotEqual(peval(f, (m, 0)), 0)

    def test_unary_threshold(self):
        for m in range(1, 8):
            self.assertEqual(min_identity_degree(unary_points(m), 1, m + 2),
                             m + 1)


class TestCertificates(unittest.TestCase):
    def gens(self, n, kind, rel):
        return [forbidden_generator(n, e, rel)
                for e in graph_edges(kind, n)]

    def test_forbidden_generator_vanishes_exactly_on_relation(self):
        for rel in (EQ, XOR, OR, IMP, NAND):
            g = forbidden_generator(2, (0, 1), rel)
            for t in product([0, 1], repeat=2):
                self.assertEqual(peval(g, t) == 0, t in rel)

    def test_xor_odd_cycle_certificate_degree_4(self):
        for n in (3, 5, 7):
            self.assertEqual(graph_solutions("cycle", n, XOR), [])
            self.assertEqual(
                certificate_degree(n, self.gens(n, "cycle", XOR),
                                   pconst(n, 1), 6), 4)

    def test_eq_path_certificate_inflation(self):
        for n in range(2, 8):
            f = psub(pvar(n, 0), pvar(n, n - 1))
            self.assertEqual(
                certificate_degree(n, self.gens(n, "path", EQ), f, 6), 3)
            direct = [psub(pvar(n, i), pvar(n, i + 1))
                      for i in range(n - 1)]
            self.assertEqual(certificate_degree(n, direct, f, 6), 1)

    def test_or_path_product_certificate_equals_n(self):
        for n in range(2, 7):
            f = pconst(n, 1)
            for i in range(n):
                f = pmul(f, psub(pconst(n, 1), pvar(n, i)))
            self.assertTrue(vanishes_on(f, graph_solutions("path", n, OR)))
            self.assertEqual(
                certificate_degree(n, self.gens(n, "path", OR), f, 8), n)

    def test_non_identity_has_no_certificate(self):
        # x_0 does not vanish on OR-path solutions, so no certificate.
        n = 4
        self.assertIsNone(
            certificate_degree(n, self.gens(n, "path", OR), pvar(n, 0), 6))

    def test_reduce_multilinear(self):
        x = pvar(2, 0)
        self.assertEqual(reduce_multilinear(pmul(x, x)), x)
        self.assertEqual(
            reduce_multilinear(domain_generator(2, 0)), {})


class TestInstances(unittest.TestCase):
    def test_solutions_match_bruteforce(self):
        cons = [((0, 1), OR), ((1, 2), XOR), ((0, 2), IMP)]
        sols = solutions(3, cons)
        expect = [p for p in product([0, 1], repeat=3)
                  if (p[0], p[1]) in OR and (p[1], p[2]) in XOR
                  and (p[0], p[2]) in IMP]
        self.assertEqual(sols, expect)

    def test_membership_is_vanishing(self):
        sols = graph_solutions("path", 5, OR)
        rng = random.Random(3)
        mons = monomials(5, 2, True)
        for _ in range(50):
            f = {m: Fraction(rng.randint(-2, 2)) for m in mons}
            f = {k: v for k, v in f.items() if v}
            # f in ideal iff f vanishes; a certificate exists iff so.
            cert = certificate_degree(
                5, [forbidden_generator(5, e, OR)
                    for e in graph_edges("path", 5)], f, 7)
            self.assertEqual(vanishes_on(f, sols), cert is not None)


if __name__ == "__main__":
    unittest.main()
