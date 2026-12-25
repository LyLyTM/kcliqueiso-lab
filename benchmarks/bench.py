"""Benchmark tables for kcliqueiso-lab (standard library only)."""
import os
import random
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from kcliqueiso.core import (adj_from_edges, block_chain, bound, census,
                             complete_multipartite, connected, greedy_pairs,
                             iota, petersen, random_graph)


def main():
    print("== 1. Census labelled connected graphs, iota_t distribution ==")
    for n in (4, 5, 6):
        for k in (1, 2, 3, 4):
            r = census(n, k)
            print(f"n={n} k={k} conn={r['connected']} dist={r['dist']} "
                  f"bound={r['bound']} viol={r['violations']} eq={r['equality']}")

    print("\n== 2. Minimal order n=k+2: equality = contains K_k ==")
    for k in (3, 4):
        r = census(k + 2, k)
        print(f"k={k} n={k+2} bound={r['bound']} dist={r['dist']} "
              f"eq={r['equality']} eq_edge_counts={r['equality_edge_counts']}")

    print("\n== 3. Below hypothesis n=k+1: bound fails ==")
    for k in (3, 4):
        r = census(k + 1, k)
        print(f"k={k} n={k+1} bound={r['bound']} dist={r['dist']} "
              f"viol={r['violations']}")

    print("\n== 4. Block chain K_{k+1}+leaf, leaf-to-leaf: equality ==")
    for k in (3, 4, 5):
        for blocks in (1, 2, 3, 4):
            n, e = block_chain(k, blocks, "leaf")
            v = iota(adj_from_edges(n, e), n, k)
            print(f"k={k} blocks={blocks} n={n} iota={v} bound={bound(n, k)}")

    print("\n== 5. Where blocks touch is load-bearing (k=3) ==")
    for conn in ("leaf", "clique", "attach", "leaf-attach"):
        row = []
        for blocks in (2, 3, 4):
            n, e = block_chain(3, blocks, conn)
            row.append(iota(adj_from_edges(n, e), n, 3))
        print(f"connect={conn}: iota blocks2/3/4 = {row} (bounds 4/6/8)")
    for blocks in (3, 4, 5):
        n, e = block_chain(3, blocks, "leaf", ring=True)
        print(f"ring leaves blocks={blocks} n={n} "
              f"iota={iota(adj_from_edges(n, e), n, 3)} bound={bound(n, 3)}")

    print("\n== 6. Ablation: drop totality (G[D] may have isolated vertices) ==")
    for n, k in ((5, 3), (6, 2), (6, 3), (6, 4)):
        a = census(n, k, total=True)
        b = census(n, k, total=False)
        print(f"n={n} k={k} total dist={a['dist']} non-total dist={b['dist']}")

    print("\n== 7. k=2: C6 equality census, C7 exception ==")
    r = census(6, 2)
    print(f"n=6 k=2 dist={r['dist']} eq={r['equality']} "
          f"eq_edge_counts={r['equality_edge_counts']} (= labelled C6 count 60)")
    for n in (5, 6, 7, 10):
        cyc = adj_from_edges(n, [(i, (i + 1) % n) for i in range(n)])
        path = adj_from_edges(n, [(i, i + 1) for i in range(n - 1)])
        print(f"C{n}: iota k=2 {iota(cyc, n, 2)} (bound {bound(n, 2)}); "
              f"P{n}: {iota(path, n, 2)}")

    print("\n== 8. Families ==")
    for name, (n, e) in [("K7", (7, [(i, j) for i in range(7)
                                     for j in range(i + 1, 7)])),
                         ("K3,3,3", complete_multipartite((3, 3, 3))),
                         ("K2,2,2,2", complete_multipartite((2, 2, 2, 2))),
                         ("K5,5", complete_multipartite((5, 5))),
                         ("Petersen", petersen())]:
        adj = adj_from_edges(n, e)
        print(f"{name} n={n} " +
              " ".join(f"k={k}:{iota(adj, n, k)}" for k in (2, 3, 4, 5)))

    print("\n== 9. Greedy adjacent-pair heuristic vs exact ==")
    for n, p, trials in ((15, 0.3, 200), (20, 0.15, 200)):
        rng = random.Random(5)
        gaps = Counter()
        for _ in range(trials):
            adj = random_graph(n, p, rng)
            if connected(adj, n):
                gaps[greedy_pairs(adj, n, 3) - iota(adj, n, 3)] += 1
        print(f"G({n},{p}) k=3 greedy-exact gaps {dict(sorted(gaps.items()))}")
    n, e = block_chain(3, 3, "leaf")
    adj = adj_from_edges(n, e)
    print(f"block chain k=3 blocks=3: greedy={greedy_pairs(adj, n, 3)} "
          f"exact={iota(adj, n, 3)}")

    print("\n== 10. Number of optimal D, census n=6 k=3; random iota ==")
    edges = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    solcnt = Counter()
    for mask in range(1 << len(edges)):
        adj = adj_from_edges(6, [e for t, e in enumerate(edges)
                                 if mask >> t & 1])
        if connected(adj, 6):
            solcnt[len(iota(adj, 6, 3, ret_sols=True)[1])] += 1
    print(f"#optimal D dist {dict(sorted(solcnt.items()))}")
    for n, p in ((15, 0.3), (20, 0.12)):
        rng = random.Random(3)
        c = Counter()
        for _ in range(300):
            adj = random_graph(n, p, rng)
            if connected(adj, n):
                c[iota(adj, n, 3)] += 1
        print(f"G({n},{p}) k=3 iota dist {dict(sorted(c.items()))} "
              f"bound={bound(n, 3)}")


if __name__ == "__main__":
    main()
