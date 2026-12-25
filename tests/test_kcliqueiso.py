import os
import sys
import unittest
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from kcliqueiso.core import (adj_from_edges, block_chain, bound, census,
                             complete_multipartite, greedy_pairs,
                             is_isolating, iota, petersen)


class TestIota(unittest.TestCase):
    def test_never_one_and_zero_iff_kfree(self):
        # C5 triangle-free -> 0; K5 -> 2 for k=3
        c5 = adj_from_edges(5, [(i, (i + 1) % 5) for i in range(5)])
        self.assertEqual(iota(c5, 5, 3), 0)
        k5 = adj_from_edges(5, [(i, j) for i in range(5)
                                for j in range(i + 1, 5)])
        self.assertEqual(iota(k5, 5, 3), 2)
        self.assertFalse(is_isolating(k5, 5, 3, 0b00001))  # singleton total
        self.assertTrue(is_isolating(k5, 5, 3, 0b00011))

    def test_census_n5_k3_equality(self):
        r = census(5, 3)
        self.assertEqual(r["connected"], 728)
        self.assertEqual(r["dist"], {0: 207, 2: 521})
        self.assertEqual(r["violations"], 0)
        self.assertEqual(r["equality"], 521)

    def test_census_n6_k4_equality(self):
        r = census(6, 4)
        self.assertEqual(r["dist"], {0: 21958, 2: 4746})
        self.assertEqual(r["equality"], 4746)
        self.assertEqual(r["violations"], 0)

    def test_below_hypothesis_violations(self):
        self.assertEqual(census(4, 3)["violations"], 19)
        self.assertEqual(census(5, 4)["violations"], 61)

    def test_census_n6_k2_only_c6_equality(self):
        r = census(6, 2)
        self.assertEqual(r["dist"], {2: 26644, 3: 60})
        self.assertEqual(r["equality_edge_counts"], {6: 60})

    def test_k1_total_domination_can_exceed_half(self):
        r = census(6, 1)
        self.assertEqual(r["dist"], {2: 21844, 3: 4440, 4: 420})
        self.assertEqual(r["violations"], 420)

    def test_block_chain_equality(self):
        for k in (3, 4, 5):
            for blocks in (1, 2, 3, 4):
                n, e = block_chain(k, blocks, "leaf")
                self.assertEqual(iota(adj_from_edges(n, e), n, k),
                                 bound(n, k))
                self.assertEqual(bound(n, k), 2 * blocks)

    def test_block_touch_point_load_bearing(self):
        for conn, expect in (("clique", [2, 3, 4]), ("attach", [2, 3, 4]),
                             ("leaf-attach", [3, 5, 6])):
            got = []
            for blocks in (2, 3, 4):
                n, e = block_chain(3, blocks, conn)
                got.append(iota(adj_from_edges(n, e), n, 3))
            self.assertEqual(got, expect)

    def test_ring_leaves_equality(self):
        n, e = block_chain(3, 5, "leaf", ring=True)
        self.assertEqual(iota(adj_from_edges(n, e), n, 3), 10)

    def test_nontotal_ablation(self):
        r = census(6, 3, total=False)
        self.assertEqual(r["dist"], {0: 3571, 1: 23133})
        r2 = census(6, 2, total=False)
        self.assertEqual(r2["dist"], {1: 24514, 2: 2190})

    def test_c7_exception_k2(self):
        c7 = adj_from_edges(7, [(i, (i + 1) % 7) for i in range(7)])
        self.assertEqual(iota(c7, 7, 2), 4)
        self.assertGreater(iota(c7, 7, 2), bound(7, 2))

    def test_families(self):
        n, e = complete_multipartite((3, 3, 3))
        adj = adj_from_edges(n, e)
        self.assertEqual([iota(adj, n, k) for k in (2, 3, 4)], [2, 2, 0])
        n, e = petersen()
        adj = adj_from_edges(n, e)
        self.assertEqual([iota(adj, n, k) for k in (2, 3)], [3, 0])

    def test_greedy_fails_on_extremal_chain(self):
        n, e = block_chain(3, 3, "leaf")
        adj = adj_from_edges(n, e)
        self.assertEqual(greedy_pairs(adj, n, 3), 8)
        self.assertEqual(iota(adj, n, 3), 6)

    def test_bound_values(self):
        self.assertEqual(bound(10, 3), Fraction(4))
        self.assertEqual(bound(7, 3), Fraction(14, 5))
        self.assertEqual(bound(7, 2), Fraction(7, 2))


if __name__ == "__main__":
    unittest.main()
