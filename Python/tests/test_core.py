"""Small mathematical regression tests; run with unittest from the repository root."""

from fractions import Fraction
from itertools import permutations, product
import unittest

from copula_verification.criterion import satisfies_criterion
from copula_verification.exact import basis_indices, enumerate_rays, inverse
from copula_verification.orders import PERMS, canonical, order_orbits
from copula_verification.polytope import DataPolytope
from copula_verification.verification import verify_farkas_identity


class ExactMathematicsTests(unittest.TestCase):
    """Check symmetry invariance, independent cone examples, and bad certificates."""

    def test_canonical_group_action(self):
        rows = ((0, 1, 2), (0, 2, 1), (1, 0, 2))
        expected = canonical(rows)
        for p in PERMS:
            relabeled = [tuple(p[v] for v in row) for row in rows]
            for permuted in permutations(relabeled):
                self.assertEqual(canonical(permuted), expected)

    def test_orbit_partition_by_exhaustive_lists(self):
        # Independent enumeration of all 216 trivariate lists checks orbit sizes.
        counts = {}
        for rows in product(PERMS, repeat=3):
            if len(set(rows)) == 3:
                rep = canonical(rows)
                counts[rep] = counts.get(rep, 0) + 1
        self.assertEqual(counts, order_orbits(3))
        self.assertEqual([len(order_orbits(d)) for d in (3, 4, 5, 6)], [4, 4, 1, 1])
        self.assertEqual(order_orbits(7), {})
        self.assertEqual(len(order_orbits(3, distinct=False)), 10)

    def test_exact_rank_and_inverse(self):
        self.assertEqual(basis_indices([]), [])
        self.assertEqual(len(basis_indices([[2, 4], [1, 2], [0, 3]])), 2)
        self.assertEqual(inverse([[2, 1], [1, 1]]), [[1, -1], [-1, 2]])
        self.assertEqual(inverse([[2]]), [[Fraction(1, 2)]])

    def test_double_description_new_boundary_rays(self):
        # Nonnegative octant cut by z <= x+y: four extreme rays are known directly.
        matrix = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, -1]]
        rays, _ = enumerate_rays(matrix)
        self.assertEqual(set(rays), {(1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)})
        # Insert redundant and zero rows to test degenerate active masks.
        repeated, _ = enumerate_rays(matrix + [[2, 2, -2], [0, 0, 0]])
        self.assertEqual(repeated, rays)

    def test_malformed_cone_is_rejected(self):
        with self.assertRaises(ValueError):
            enumerate_rays([[1, 0], [2, 0]])

    def test_cell_vertices(self):
        model = DataPolytope(((0, 1, 2), (0, 2, 1)))
        self.assertEqual(len(model.vertices()), 16)
        self.assertEqual(model.vertices()[0], (1, 0, 0, 1, 0, 0, 1, 1, 1))
        self.assertEqual(model.vertices()[-1], (0,) * 9)

    def test_farkas_certificate_rejects_corruption(self):
        hypotheses = [(1, 0), (0, 1)]
        verify_farkas_identity(hypotheses, {"normal": [1, 1], "combination": [[0, 1, 1], [1, 1, 1]]})
        with self.assertRaises(ArithmeticError):
            verify_farkas_identity(hypotheses, {"normal": [1, 2], "combination": [[0, 1, 1], [1, 1, 1]]})
        with self.assertRaises(ArithmeticError):
            verify_farkas_identity(hypotheses, {"normal": [-1, 0], "combination": [[0, -1, 1]]})

    def test_numerical_criterion_and_exact_input(self):
        coordinates = [[".2", ".5", ".8"], [".3", ".6", ".9"]]
        self.assertTrue(satisfies_criterion(coordinates, [".06", ".30", ".72"]))
        self.assertFalse(satisfies_criterion(coordinates, [".9", ".30", ".72"]))
        with self.assertRaises(TypeError):
            satisfies_criterion([[.2, .5, .8], [.3, .6, .9]], [0, 0, 0])


if __name__ == "__main__":
    unittest.main()
