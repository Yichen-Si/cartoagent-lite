# Provenance: ported 2026-10-06 from earlier analysis code by the same author (not distributed).
#   The readers (read_results, read_beta, read_labels, read_hex_index, the K-name header check and the pilot box) and
#   the joins (kit_key_join, co_ordered, kdtree_join, to_master / on_master) of the original drivers. Logic verbatim;
#   dataset paths and asserts tied to one dataset removed. Import record: PROVENANCE.tsv.
"""punkst_io — readers for punkst (FICTURE 2) outputs and the three coordinate joins between them.

Files (punkst 0.1.x):
  results.tsv   `#random_key  x  y  0 .. K-1` — one row per hexagon the fit kept, posteriors per topic; the row order is the
                hex file's (a fit may DROP rows, e.g. single-molecule hexagons, never reorder them)
  model.tsv     `Feature  0 .. K-1` — gene x topic pseudo-counts (beta)
  hex file      `key  x  y  n_features  n_molecules  "g c"  "g c" ...` — col 4 = molecules, col 5+ = gene-index/count tokens

Readers:
  read_results(path)            x, y and the K posteriors as float32, streamed into preallocated arrays (a list-of-lists parse of
                                0.5 M x 192 strings is > 4 GB)
  read_labels(path, k)          key, x, y and the argmax topic only (domain models: K = 24)
  read_beta(path, k)            gene names + the gene x K beta matrix, float64
  read_hex_index(path)          key, x, y, molecules (col 4) per hex row; tokens not split
  co_ordered(hex, results)      one pass over the hex file yielding each row's gene tokens with its results row (two-pointer on
                                coordinates within tol raw units; None where the fit dropped the row)
Joins (kept separate on purpose: each reproduces the outputs of record that used it):
  to_master / on_master         order-preserving subsequence walk (coordinates within tol raw units, keys when given)
  kit_key_join                  dict on (round(x, d), round(y, d)), d = 2 — the thin-tier driver's join onto the kit's domain map
  kdtree_join                   nearest hex row within a tolerance, one row claimed at most once — the census's join of peel rows
                                (they store float32 coordinates, so rounded-key joins drop ~1-2 %)

All coordinates are raw dataset units; a caller converts micrometres with its units_per_um.

Tolerances and decimals scale with the raw pitch (review of cartoagent-lite PR #36, findings 4-5): the outputs of record used 0.01 raw
units and 2 decimals on lattices of 12-36 raw units (pup 18 um x 1, VisiumHD 12 um x 1, E18.5 18 um x 2). join_tol(pitch) =
min(0.01, pitch / 1000) and coord_decimals(pitch) (2 while pitch >= 1 raw unit, more below) keep those values exactly on any lattice
of >= 10 (>= 1) raw units and shrink with the lattice below it (an 18 um pitch in metres is 1.8e-5: a fixed 0.01 matches dozens of
rows). The joins refuse an ambiguous match (a row within tol of two candidate rows; two kit rows on one rounded key with different
domains) instead of taking the first. Every refusal of this module is a ValueError with one sentence.

These are the readers the pipeline runs: kit, peel, thin_tier, home_check and tissue_domains read results / model files and
join rows through this module (scripts/equiv_punkst_io.py is therefore a gate on production code). Two narrow hex-file
passes stay local: home_check.hex_xy (x, y only, no keys: the census's memory) and thin_tier.hex_molecules (molecules
walked against an already-read results table).
"""
import csv
import math

import numpy as np

JOIN_TOL = 0.01                  # raw units: the joins of record (lattices of 12-36 raw units)


def _check_pitch(pitch):
    pitch = float(pitch)
    if not (math.isfinite(pitch) and pitch > 0):
        raise ValueError(f"raw pitch must be a finite number > 0, got {pitch!r}")
    return pitch


def join_tol(pitch):
    """Coordinate tolerance (raw units) of the co-ordered / subsequence joins on a lattice of raw pitch `pitch`:
    min(JOIN_TOL, pitch / 1000) — exactly the 0.01 of record on every lattice of >= 10 raw units."""
    return min(JOIN_TOL, _check_pitch(pitch) / 1000.0)


def coord_decimals(pitch, base=2):
    """Decimals a coordinate writer keeps on a lattice of raw pitch `pitch`: `base` (the writers of record) while pitch >= 1 raw
    unit, one more per decade below it, so the written resolution stays <= pitch / 10**base."""
    pitch = _check_pitch(pitch)
    return int(base) if pitch >= 1 else int(base) + int(math.ceil(-math.log10(pitch) - 1e-12))


def sample_pitch(xy, n=20000, seed=0):
    """Median nearest-neighbour distance (raw units) of the rows xy, on a sample of up to n rows (exact rows deduplicated
    first: a repeated centre is not a lattice step). Used only to pick a join tolerance / decimals, never as a result."""
    from scipy.spatial import cKDTree
    xy = np.unique(np.asarray(xy, np.float64).reshape(-1, 2), axis=0)
    if len(xy) < 2:
        raise ValueError("a pitch needs at least two distinct rows")
    pick = np.random.default_rng(seed).choice(len(xy), n, replace=False) if len(xy) > n else np.arange(len(xy))
    return float(np.median(cKDTree(xy).query(xy[pick], k=2)[0][:, 1]))


def read_results(path, log=None):
    """(xy float64 (N, 2), P float32 (N, K), factor_ids int (K,)) from a punkst results.tsv; two streaming passes."""
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t"); K = len(hdr) - 3
        topics = hdr[3:]
        if not all(t.strip().lstrip("-").isdigit() for t in topics):
            raise ValueError(f"{path}: topic columns are not factor ids: {hdr[:6]}")
        N = sum(1 for _ in fh)
    xy0 = np.empty((N, 2)); P0 = np.empty((N, K), np.float32)
    with open(path) as fh:
        fh.readline()
        for i, line in enumerate(fh):
            p = line.rstrip("\n").split("\t"); xy0[i, 0] = float(p[1]); xy0[i, 1] = float(p[2]); P0[i] = np.array(p[3:3 + K], dtype=np.float32)
            if log and i % 100000 == 0: log(f"  read {i} rows")
    return xy0, P0, np.array([int(t) for t in topics])


def read_labels(path, k, box=None):
    """(keys, x, y, argmax topic int16) of a K-topic results.tsv, streaming. `box` = (xmin, xmax, ymin, ymax): rows outside
    are skipped (a spatial pilot; punkst orders rows by random key, so a first-N-rows pilot is a scattered subsample)."""
    ks, xs, ys, lab = [], [], [], []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if not (len(hdr) == 3 + k and hdr[3:] == [str(i) for i in range(k)]):
            raise ValueError(f"{path}: not a K={k} model ({len(hdr) - 3} topics)")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            hx, hy = float(p[1]), float(p[2])
            if box and not (box[0] <= hx <= box[1] and box[2] <= hy <= box[3]):
                continue
            ks.append(p[0]); xs.append(hx); ys.append(hy)
            lab.append(int(np.asarray(p[3:3 + k], np.float32).argmax()))
    return ks, np.array(xs), np.array(ys), np.array(lab, np.int16)


def read_beta(path, k):
    """(genes, B float64 (G, K)) from a punkst model.tsv. Header 'Feature\\t0\\t1...'; if the integer-named columns are not
    exactly K, columns 1..K are taken in order."""
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t"); h = next(rd)
        cols = [i for i, c in enumerate(h) if c.strip().lstrip("-").isdigit()]
        if len(cols) != k: cols = list(range(1, 1 + k))
        genes, rows = [], []
        for r in rd:
            genes.append(r[0]); rows.append([float(r[i]) for i in cols])
    return genes, np.array(rows, dtype=np.float64)


def read_hex_index(path):
    """(keys, x, y, molecules int64) per hex-file row, one pass; gene tokens are not split."""
    ks, xs, ys, tot = [], [], [], []
    with open(path) as fh:
        for line in fh:
            p = line.split("\t", 5)
            ks.append(p[0]); xs.append(float(p[1])); ys.append(float(p[2])); tot.append(int(p[4]))
    return ks, np.array(xs), np.array(ys), np.array(tot, np.int64)


def _tokens(s):
    """'g c\tg c ...' -> (n, 2) int64 [gene index, count]; a token that is not an integer refuses (ValueError)."""
    if not s:
        return np.zeros((0, 2), np.int64)
    return np.array(s.split(), dtype=np.int64).reshape(-1, 2)


def co_ordered(hex_path, results_path, max_rows=0, tol=JOIN_TOL):
    """Yield (i, tokens (n, 2) int64 [gene index, count], theta) per hex-file row, theta = the co-ordered results row's K
    posterior STRINGS or None when the fit dropped the row. Two-pointer: a results row belongs to the current hex row when
    both coordinates agree within tol raw units (join_tol(pitch); 0.01 = the census of record). A results row that also lies
    within tol of the next hex row is ambiguous and refused (ValueError). A full pass (max_rows 0) refuses results rows left
    over at the end (ValueError)."""
    with open(results_path) as theta_f:
        K = len(theta_f.readline().rstrip("\n").split("\t")) - 3
        tcur = theta_f.readline()
        last = None                                  # (x, y) of the results row matched on the previous hex row
        with open(hex_path) as hex_f:
            for i, hline in enumerate(hex_f):
                if max_rows and i >= max_rows:
                    return
                hf = hline.rstrip("\n").split("\t", 5)
                hx, hy = float(hf[1]), float(hf[2])
                if last is not None and abs(last[0] - hx) <= tol and abs(last[1] - hy) <= tol:
                    raise ValueError(f"hex rows {i - 1} and {i} both lie within {tol} raw units of results row ({last[0]}, "
                                     f"{last[1]}): ambiguous co-ordered match (tolerance too coarse for this lattice)")
                tk = _tokens(hf[5] if len(hf) > 5 else "")
                th = None; last = None
                if tcur:
                    tf = tcur.split("\t", 3)
                    tx, ty = float(tf[1]), float(tf[2])
                    if abs(tx - hx) <= tol and abs(ty - hy) <= tol:
                        th = tcur.rstrip("\n").split("\t")[3:3 + K]
                        tcur = theta_f.readline(); last = (tx, ty)
                yield i, tk, th
        if tcur:
            raise ValueError(f"{results_path}: results rows left over after the hex file ended: the two files are not "
                             "co-ordered")


def to_master(keys, x, y, mkeys, mx, my, tol=JOIN_TOL):
    """Position of each row (x, y[, keys]) in the master (mx, my[, mkeys]): an order-preserving subsequence walk; coordinates
    compared within tol raw units (join_tol(pitch); 0.01 = the joins of record), keys too when given. Without keys, a row within
    tol of two or more master rows is ambiguous and refused (ValueError): the walk would take the first."""
    if keys is None and len(x) and len(mx):
        from scipy.spatial import cKDTree
        q = np.column_stack([np.asarray(x, np.float64), np.asarray(y, np.float64)])
        n = cKDTree(np.column_stack([np.asarray(mx, np.float64), np.asarray(my, np.float64)])).query_ball_point(
            q, r=tol, p=np.inf, return_length=True)
        if (n > 1).any():
            i = int(np.argmax(n > 1))
            raise ValueError(f"row {i} ({x[i]}, {y[i]}) lies within {tol} raw units of {int(n[i])} master rows: ambiguous "
                             f"coordinate match ({int((n > 1).sum())} such rows; tolerance too coarse for this lattice)")
    idx = np.empty(len(x), np.int64)
    j, nm = 0, len(mx)
    for i in range(len(x)):
        while j < nm and (abs(mx[j] - x[i]) > tol or abs(my[j] - y[i]) > tol
                          or (keys is not None and mkeys[j] != keys[i])):
            j += 1
        if j >= nm:
            raise ValueError(f"row {i} ({x[i]}, {y[i]}) not found in the master after its predecessor: "
                             "not an order-preserving subsequence")
        idx[i] = j
        j += 1
    return idx


def on_master(n, idx, arr, fill=-1):
    out = np.full(n, fill, np.int64)
    out[idx] = arr
    return out


def kit_key_join(xy, kx, ky, kdom, missing=-2, decimals=2):
    """Kit domain id per row of xy, matched on (round(x, d), round(y, d)), d = decimals (coord_decimals(pitch); 2 = the driver of
    record); `missing` where the kit map has no such row. Two kit rows on one key with different domains are ambiguous and
    refused (ValueError) — the dict would keep the last."""
    key = {}
    for x, y, d in zip(kx, ky, kdom):
        k = (round(float(x), decimals), round(float(y), decimals))
        if key.get(k, int(d)) != int(d):
            raise ValueError(f"kit rows at {k} (rounded to {decimals} decimals) carry domains {key[k]} and {int(d)}: ambiguous "
                             f"key join (too few decimals for this lattice)")
        key[k] = int(d)
    return np.array([key.get((round(float(x), decimals), round(float(y), decimals)), missing) for x, y in xy],
                    dtype=np.int64)


def kdtree_join(hx, hy, px, py, tol):
    """Nearest hex row (hx, hy) of every row (px, py) within `tol` raw units -> (ii, ok, dd); refuses (ValueError) when two
    rows claim one hex row. The census of record used tol = its config pitch / 4 (pup 4.5, VisiumHD 3.0, E18.5 4.5 raw
    units)."""
    from scipy.spatial import cKDTree
    dd, ii = cKDTree(np.column_stack([hx, hy]).astype(np.float64)).query(np.column_stack([px, py]).astype(np.float64))
    ok = dd <= tol
    if len(np.unique(ii[ok])) != int(ok.sum()):
        raise ValueError(f"two rows claim one hexagon within {tol}: tolerance too coarse or duplicate rows")
    return ii, ok, dd
