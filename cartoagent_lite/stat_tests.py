#!/usr/bin/env python3
# Provenance: bh, bh_from_log10p, perm_ranksum and icc_oneway (with _avg_ranks, _two_groups, ICCResult,
#   _icc_many) are moved from seqscope/cartoagent cartoagent/stats.py, MIT, at 5aa9141; unchanged. Their own
#   sources: bh from carto-ops cartoops/home_check.py bh (ChangHee Lee); bh_from_log10p from cartoagent
#   commands/de.py bh_fdr; perm_ranksum from carto-ops-custom scripts/ms_condition_shift.py ranksum_p; icc_oneway
#   from carto-ops-custom scripts/ms_replicates.py icc. See PROVENANCE.tsv.
"""stat_tests — the statistical tests written in Python that cartoagent-lite and cartoagent both need.

A statistical test comes from punkst when punkst has it. A test written in Python lives in one file: this one
when both packages need it, else cartoagent's own `cartoagent/stats.py` (which calls this file for the tests
below). Every function here needs numpy only, reads no file and no network, and can be checked on its own.

  Many tests at once
    bh               Benjamini-Hochberg q values from p values; refuses a NaN p.
    bh_from_log10p   the same from -log10 p, in log space, so that a p too small to store still gets a q.
  Samples as observations (one value per Sample)
    perm_ranksum     two-sided rank-sum permutation p for the values of two groups.
    icc_oneway       one-way ICC(1) by unit (for example by donor) with a permutation p, also on the residuals of
                     a covariate.

The exact tail of a gene-set overlap is `catalog.hyper_tail` (it stays beside the catalog code that uses it).

Direction, as in punkst: a contrast is A_vs_B, and a fold change above 0 on a log scale means higher in B.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np


# ---------------------------------------------------------------- many tests at once

def bh(p):
    """Benjamini-Hochberg q values over all values of `p` (same shape as `p`; q capped at 1).

    A NaN p raises ValueError: it would make every q NaN, so an item that cannot be tested must enter as p = 1 or
    be left out."""
    arr = np.asarray(p, np.float64)
    flat = arr.ravel()
    if np.isnan(flat).any():
        raise ValueError("bh: a NaN p value (an untestable item must enter as p = 1 or be left out)")
    o = np.argsort(flat)
    q = np.empty_like(flat)
    q[o] = np.minimum.accumulate((flat[o] * len(flat) / np.arange(1, len(flat) + 1))[::-1])[::-1]
    return np.minimum(q, 1).reshape(arr.shape)


def bh_from_log10p(log10p):
    """Benjamini-Hochberg q values from -log10 p, computed in log space (no underflow).

    NaN and -inf are missing (q NaN); +inf (a p that underflowed to 0) counts as the smallest p (q = 0)."""
    lp = np.asarray(log10p, dtype=float)
    out = np.full(len(lp), np.nan)
    ok = ~np.isnan(lp) & (lp != -np.inf)
    m = int(ok.sum())
    if m == 0:
        return out
    v = lp[ok]
    order = np.argsort(-v, kind="mergesort")            # ascending p
    with np.errstate(invalid="ignore"):
        lq = -v[order] + np.log10(m / np.arange(1, m + 1))      # -inf for log10p = inf
    lq = np.minimum.accumulate(lq[::-1])[::-1]
    q = np.empty(m)
    q[order] = 10.0 ** np.minimum(lq, 0.0)
    out[ok] = q
    return out


# ---------------------------------------------------------------- Samples as observations

def _avg_ranks(x):
    """Ranks 1..n with ties averaged."""
    o = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[o] = np.arange(1, len(x) + 1)
    for v in np.unique(x):
        m = x == v
        if m.sum() > 1:
            r[m] = r[m].mean()
    return r


def _two_groups(groups, order):
    g = np.asarray(groups)
    labs = list(dict.fromkeys(g.tolist())) if order is None else list(order)
    if len(labs) != 2:
        raise ValueError(f"need exactly two groups, got {labs}")
    return g, labs


def perm_ranksum(values, groups, n_perm=20000, seed=0, order=None):
    """Two-sided rank-sum permutation p for the values of two groups (one observation per Sample or block).

    groups: one label per value, exactly two distinct labels; `order` (A, B) fixes which is A (default: order of
    first appearance). The statistic is the rank sum of A (ties averaged); the p is
    (1 + #{|perm - mu| >= |obs - mu|}) / (1 + n_perm) over n_perm label shuffles, so the smallest p that can be
    reached is 1 / (n_perm + 1), and one value against one value always gives 1. seed: an int, or a numpy
    Generator to share one random stream across many tests."""
    g, (ga, gb) = _two_groups(groups, order)
    v = np.asarray(values, float)
    if len(v) != len(g):
        raise ValueError(f"perm_ranksum: {len(v)} values, {len(g)} group labels")
    a, b = v[g == ga], v[g == gb]
    if len(a) == 0 or len(b) == 0:
        raise ValueError(f"perm_ranksum: group {ga if len(a) == 0 else gb} has no values")
    rng = seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    x = np.concatenate([a, b])
    r = _avg_ranks(x)
    na = len(a)
    obs = r[:na].sum()
    mu = na * (len(x) + 1) / 2
    perm = np.array([rng.permutation(r)[:na].sum() for _ in range(int(n_perm))])
    return float(((np.abs(perm - mu) >= abs(obs - mu) - 1e-9).sum() + 1) / (int(n_perm) + 1))


class ICCResult(NamedTuple):
    icc: float
    p: float
    r_covariate: float


def _icc_many(y, codes_perm, ns, n0):
    """ICC(1) for each row of codes_perm (n_draws x n unit codes)."""
    n = len(y)
    k = len(ns)
    m = y.mean()
    d = codes_perm.shape[0]
    flat = (codes_perm + k * np.arange(d)[:, None]).ravel()
    sums = np.bincount(flat, weights=np.tile(y, d), minlength=d * k).reshape(d, k)
    means = sums / ns[None, :]
    ssb = (ns[None, :] * (means - m) ** 2).sum(axis=1)
    ssw = ((y[None, :] - np.take_along_axis(means, codes_perm, axis=1)) ** 2).sum(axis=1)
    msb, msw = ssb / (k - 1), ssw / (n - k)
    den = msb + (n0 - 1) * msw
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, (msb - msw) / np.where(den > 0, den, 1.0), 0.0)


def icc_oneway(values, units, n_perm=5000, seed=0, covariate=None):
    """One-way random-effects ICC(1) of `values` grouped by `units` (for example tissue sections grouped by
    donor), with unequal group sizes, and a permutation p.

    ICC = (MSB - MSW) / (MSB + (n0 - 1) MSW), n0 = (n - sum n_u^2 / n) / (k - 1); 0 when the denominator is not
    positive; NaN with fewer than two units or no replicate. With `covariate` (one value per observation, already
    on the scale to adjust for, such as the logit of a share), the values are replaced by the residuals of a
    straight-line fit on it, and r_covariate is their Pearson correlation before the fit.
    p = (1 + #{null >= icc}) / (1 + n_perm), the null permuting unit labels across observations (the same
    permutations for every call with the same seed and n).
    Returns ICCResult(icc, p, r_covariate) (r_covariate NaN without a covariate)."""
    y = np.asarray(values, float)
    u = np.asarray(units)
    if len(y) != len(u):
        raise ValueError(f"icc_oneway: {len(y)} values, {len(u)} unit labels")
    r_cov = float("nan")
    if covariate is not None:
        c = np.asarray(covariate, float)
        if len(c) != len(y):
            raise ValueError(f"icc_oneway: {len(c)} covariate values for {len(y)} values")
        r_cov = float(np.corrcoef(y, c)[0, 1])
        y = y - np.polyval(np.polyfit(c, y, 1), c)
    labs, codes = np.unique(u, return_inverse=True)
    codes = codes.ravel()
    k, n = len(labs), len(y)
    if k < 2 or n - k < 1:
        return ICCResult(float("nan"), float("nan"), r_cov)
    ns = np.bincount(codes, minlength=k).astype(float)
    n0 = (n - np.sum(ns ** 2) / n) / (k - 1)
    obs = float(_icc_many(y, codes[None, :], ns, n0)[0])
    rng = np.random.default_rng(seed)
    perms = np.array([rng.permutation(n) for _ in range(int(n_perm))], dtype=np.int64).reshape(-1, n)
    ge = 0
    for i in range(0, len(perms), 2000):                    # bounded memory
        null = _icc_many(y, codes[perms[i:i + 2000]], ns, n0)
        ge += int((null >= obs - 1e-12 * max(1.0, abs(obs))).sum())
    return ICCResult(obs, (1 + ge) / (1 + int(n_perm)), r_cov)
