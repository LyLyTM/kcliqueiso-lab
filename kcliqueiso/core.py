"""Exact laboratory for the total k-clique isolation number.

Definitions (from the abstract of arXiv:2612.41321, read directly):
D subseteq V(G) is a total k-clique isolating set if G[D] has no isolated
vertices and G - N_G[D] contains no k-clique, N_G[D] the closed
neighbourhood of D.  iota_t(G, k) is the minimum |D|.  The abstract
reports: iota_t(G, 1) is the total domination number (no isolated
vertices in G); iota_t(G, 2) <= n/2 for connected G not C_7, n >= 4
(Boyer-Goddard-Henning); iota_t(G, k) <= 2n/(k+2) for k >= 3, connected
G of order n >= k+2 (Cao-An-Wu); the paper characterises equality.
This lab does not reproduce any proof or the equality list (full text
needed); it computes iota_t exactly by bitmask enumeration.

Two immediate observations the lab verifies everywhere:
  * iota_t is never 1: a singleton D induces an isolated vertex.
  * iota_t = 0 iff G is K_k-free (D empty), so every graph containing a
    k-clique has iota_t >= 2, and iota_t = 2 iff some single edge's
    closed neighbourhood meets every k-clique.
Hence at the minimal order n = k+2 the bound 2n/(k+2) equals 2 and
equality holds exactly for the graphs containing a k-clique; below the
hypothesis (n = k+1) every graph containing a k-clique violates the
bound, so n >= k+2 is load-bearing.

Extremal family found by the lab (equality at every scale): blocks of
K_{k+1} plus one pendant leaf attached to a clique vertex (k+2 vertices
per block), blocks joined leaf-to-leaf in a path or ring.  A pair
inside one block covers only that block; a leaf-leaf pair covers the
two attachment vertices but leaves a K_k in each clique minus its
attachment vertex; so each block needs its own pair and
iota_t = 2 * blocks = 2n/(k+2) exactly (verified k = 3, 4, 5,
blocks <= 4; the counting argument is in the README).  Joining the
blocks clique-to-clique instead collapses iota_t to about half the
bound, so where the blocks touch is load-bearing.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import random


def adj_from_edges(n, edges):
    adj = [0] * n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def connected(adj, n):
    seen = 1
    stack = [0]
    while stack:
        v = stack.pop()
        nb = adj[v] & ~seen
        while nb:
            b = nb & -nb
            seen |= b
            stack.append(b.bit_length() - 1)
            nb ^= b
    return seen == (1 << n) - 1


def k_cliques(adj, n, k):
    out = []
    for c in combinations(range(n), k):
        if all(adj[a] >> b & 1 for a, b in combinations(c, 2)):
            m = 0
            for v in c:
                m |= 1 << v
            out.append(m)
    return out


def is_isolating(adj, n, k, D, total=True):
    if total and any((D >> v & 1) and not (adj[v] & D) for v in range(n)):
        return False
    cov = D
    for v in range(n):
        if D >> v & 1:
            cov |= adj[v]
    return all(cm & ~cov != cm for cm in k_cliques(adj, n, k))


def iota(adj, n, k, total=True, ret_sols=False):
    """Exact iota_t (or the non-total variant) by increasing |D|."""
    cl = k_cliques(adj, n, k)
    closed = [(1 << v) | adj[v] for v in range(n)]
    for sz in range(n + 1):
        sols = []
        for c in combinations(range(n), sz):
            if total and any(not (adj[v] & sum(1 << u for u in c))
                             for v in c):
                continue
            cov = 0
            for v in c:
                cov |= closed[v]
            if any(cm & ~cov == cm for cm in cl):
                continue
            D = 0
            for v in c:
                D |= 1 << v
            sols.append(D)
            if not ret_sols:
                return sz
        if sols:
            return (sz, sols) if ret_sols else sz
    return None


def bound(n, k):
    return Fraction(2 * n, k + 2) if k >= 3 else Fraction(n, 2)


def census(n, k, total=True):
    """All labelled connected graphs on n vertices."""
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    dist = Counter()
    eq = viol = tot = 0
    eq_edge_counts = Counter()
    for mask in range(1 << len(edges)):
        adj = [0] * n
        m = 0
        for e, (i, j) in enumerate(edges):
            if mask >> e & 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
                m += 1
        if not connected(adj, n):
            continue
        tot += 1
        val = iota(adj, n, k, total=total)
        dist[val] += 1
        if val > bound(n, k):
            viol += 1
        if val == bound(n, k):
            eq += 1
            eq_edge_counts[m] += 1
    return {"n": n, "k": k, "connected": tot, "dist": dict(sorted(dist.items())),
            "bound": bound(n, k), "violations": viol, "equality": eq,
            "equality_edge_counts": dict(sorted(eq_edge_counts.items()))}


def block_chain(k, blocks, connect="leaf", ring=False):
    """Blocks K_{k+1} + pendant leaf; joined as specified."""
    sz = k + 2
    n = sz * blocks
    edges = []
    for b in range(blocks):
        o = b * sz
        edges += [(o + i, o + j) for i in range(k + 1)
                  for j in range(i + 1, k + 1)]
        edges.append((o, o + k + 1))
    pairs = [(b, b + 1) for b in range(blocks - 1)]
    if ring and blocks > 2:
        pairs.append((blocks - 1, 0))
    for a, b in pairs:
        oa, ob = a * sz, b * sz
        if connect == "leaf":
            edges.append((oa + k + 1, ob + k + 1))
        elif connect == "clique":
            edges.append((oa + 1, ob + 1))
        elif connect == "attach":
            edges.append((oa, ob))
        elif connect == "leaf-attach":
            edges.append((oa + k + 1, ob))
        else:
            raise ValueError(connect)
    return n, edges


def complete_multipartite(parts):
    n = sum(parts)
    part = []
    for idx, p in enumerate(parts):
        part += [idx] * p
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if part[i] != part[j]]
    return n, edges


def petersen():
    edges = ([(i, (i + 1) % 5) for i in range(5)]
             + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
             + [(i, 5 + i) for i in range(5)])
    return 10, edges


def greedy_pairs(adj, n, k):
    """Repeatedly add the adjacent pair hitting most uncovered k-cliques."""
    cl = k_cliques(adj, n, k)
    D = set()
    covered = 0
    while any(cm & ~covered == cm for cm in cl):
        best = None
        for a in range(n):
            for b in range(a + 1, n):
                if not (adj[a] >> b & 1) or a in D or b in D:
                    continue
                cov = covered | (1 << a) | adj[a] | (1 << b) | adj[b]
                hit = sum(1 for cm in cl if cm & ~cov != cm)
                if best is None or hit > best[0]:
                    best = (hit, a, b, cov)
        if best is None:
            break
        _, a, b, covered = best
        D |= {a, b}
    return len(D)


def random_graph(n, p, rng):
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if rng.random() < p]
    return adj_from_edges(n, edges)
