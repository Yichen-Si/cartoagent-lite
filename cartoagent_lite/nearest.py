#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file, 2026-12-02). A nearest-neighbour search in numpy, so that the scripts that
#   need one (the K report, ksuggest's 6-NN coherence) run without scipy. See PROVENANCE.tsv.
"""nearest — the k nearest points of every point (or of other query points) in the plane, in numpy.

    idx, dist = knn(points, k)                 # each point's k nearest OTHER points, nearest first
    idx, dist = knn(points, k, queries=Q)      # the k nearest points of each row of Q

The points are sorted into square cells; a query looks at its own cell and the eight around it. Every point closer
than one cell width lies in those nine cells, so the answer is exact as soon as the k-th distance found is at most
the cell width; the queries that are not settled yet are searched again with cells twice as wide, and the few that
remain after that are compared with every point. Points at the same distance are taken in the order of their
coordinates (x, then y), so the answer does not depend on the order of the rows.
"""
from __future__ import annotations

import numpy as np

QUERY_CHUNK = 50_000        # queries searched at a time (bounds the memory)
MAX_WIDENINGS = 6           # times the cell width is doubled before the rest is compared with every point


def _start_width(P, k):
    """A cell width that puts about 2 (k + 1) points in a disc of that radius, from the density of the occupied part
    of the bounding box (measured three times, each time with the cells of the last estimate)."""
    n = len(P)
    lo = P.min(0)
    span = max(float((P.max(0) - lo).max()), 1e-12)
    g = span / max(1, int(np.ceil(np.sqrt(n))))
    for _ in range(3):
        c = np.floor((P - lo) / g).astype(np.int64)
        occupied = len(np.unique(c[:, 0] * (int(c[:, 1].max()) + 1) + c[:, 1]))
        rho = n / (occupied * g * g)
        g = float(np.sqrt(2.0 * (k + 1) / (np.pi * rho)))
    return g


def _search(P, Q, own, k, h, lo, rank):
    """(idx (q, k), squared distance (q, k)) of each query among the points of its 3 x 3 block of cells of width h;
    rows with fewer than k candidates end in -1 / inf. own: each query's own index in P (left out), or None. rank:
    each point's place in coordinate order (breaks ties)."""
    c = np.floor((P - lo) / h).astype(np.int64) + 1          # the points fill cells 1..n; 0 and n + 1 are a border
    nx, ny = int(c[:, 0].max()) + 2, int(c[:, 1].max()) + 2
    cid = c[:, 0] * ny + c[:, 1]
    order = np.argsort(cid, kind="stable")
    cid_s = cid[order]
    qc = np.floor((Q - lo) / h).astype(np.int64) + 1
    qi, ci = [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            x, y = qc[:, 0] + dx, qc[:, 1] + dy
            ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
            t = np.where(ok, x * ny + y, -1)
            a = np.searchsorted(cid_s, t, "left")
            n = np.where(ok, np.searchsorted(cid_s, t, "right") - a, 0)
            tot = int(n.sum())
            if not tot:
                continue
            q = np.repeat(np.arange(len(Q)), n)
            first = np.repeat(np.cumsum(n) - n, n)
            qi.append(q)
            ci.append(order[np.repeat(a, n) + (np.arange(tot) - first)])
    idx = np.full((len(Q), k), -1, np.int64)
    d2 = np.full((len(Q), k), np.inf)
    if not qi:
        return idx, d2
    q, cand = np.concatenate(qi), np.concatenate(ci)
    if own is not None:
        keep = cand != own[q]
        q, cand = q[keep], cand[keep]
    d = ((Q[q] - P[cand]) ** 2).sum(1)
    o = np.lexsort((rank[cand], d, q))
    q, cand, d = q[o], cand[o], d[o]
    start = np.searchsorted(q, np.arange(len(Q)), "left")
    rank = np.arange(len(q)) - start[q]
    take = rank < k
    idx[q[take], rank[take]] = cand[take]
    d2[q[take], rank[take]] = d[take]
    return idx, d2


def _all_points(P, Q, own, k, rank):
    """The k nearest of each query among every point (the queries no cell search settled)."""
    idx = np.zeros((len(Q), k), np.int64)
    d2 = np.zeros((len(Q), k))
    by_rank = np.argsort(rank)                 # the points in coordinate order: a stable sort then breaks ties by it
    step = max(1, 20_000_000 // max(len(P), 1))
    for s in range(0, len(Q), step):
        d = ((Q[s:s + step, None, :] - P[None, :, :]) ** 2).sum(2)
        if own is not None:
            d[np.arange(len(d)), own[s:s + step]] = np.inf
        d = d[:, by_rank]
        o = np.argsort(d, axis=1, kind="stable")[:, :k]
        idx[s:s + step] = by_rank[o]
        d2[s:s + step] = np.take_along_axis(d, o, 1)
    return idx, d2


def knn(points, k, queries=None):
    """(idx (Q, k) int64, dist (Q, k) float64): the k nearest points of each query, nearest first. queries None: the
    points themselves, each one's own row left out. Needs at least k points (k + 1 without queries)."""
    P = np.asarray(points, np.float64).reshape(-1, 2)
    own_mode = queries is None
    Q = P if own_mode else np.asarray(queries, np.float64).reshape(-1, 2)
    k = int(k)
    need = k + (1 if own_mode else 0)
    if k < 1 or len(P) < need:
        raise ValueError(f"A search for the {k} nearest points needs at least {need} points, and there are {len(P)}.")
    idx = np.zeros((len(Q), k), np.int64)
    dist = np.zeros((len(Q), k))
    if not len(Q):
        return idx, dist
    lo = P.min(0)
    rank = np.empty(len(P), np.int64)
    rank[np.lexsort((P[:, 1], P[:, 0]))] = np.arange(len(P))
    h = _start_width(P, k)
    todo = np.arange(len(Q))
    for _ in range(MAX_WIDENINGS + 1):
        left = []
        for s in range(0, len(todo), QUERY_CHUNK):
            t = todo[s:s + QUERY_CHUNK]
            i, d2 = _search(P, Q[t], t if own_mode else None, k, h, lo, rank)
            ok = d2[:, -1] <= h * h
            idx[t[ok]], dist[t[ok]] = i[ok], np.sqrt(d2[ok])
            left.append(t[~ok])
        todo = np.concatenate(left) if left else todo[:0]
        if not len(todo):
            return idx, dist
        h *= 2.0
    i, d2 = _all_points(P, Q[todo], todo if own_mode else None, k, rank)
    idx[todo], dist[todo] = i, np.sqrt(d2)
    return idx, dist
