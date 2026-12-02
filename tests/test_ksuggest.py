#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-18 with cartoagent_lite/ksuggest.py. OFFLINE: synthetic hexagon lattices, punkst-style
#   results.tsv and model.tsv files generated in code (fixed seeds). SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.ksuggest on synthetic sweeps.

  - agreement: a hexagon inside a block agrees, a lone hexagon of another label does not, a 3 / 3 tie agrees
  - sweep: a 48 x 48 lattice in 4 regions (quadrants), each split into 2 sibling programs that share most of their genes (beta
    cosine ~0.87). Three seeds per K, factor columns permuted per seed, 3 % of rows relabelled at random. K = 2 (region pairs),
    4 (regions), 8 (programs: sibling twins), 16 (the 8 programs + an artefact-gene factor on a coherent patch, a 1-hexagon
    factor and 6 scattered factors whose betas differ per seed). K_low = 4 (K = 8 has 4 twin pairs, 0.5 per factor); K_fine =
    8 (K = 16: 8 noise layers, share 0.5); distinct_max 0.95 moves K_low to 8; at K = 16 the artefact factor is flagged artefact only, the
    scattered ones incoherent only, the 1-hexagon one tiny (and incoherent: one hexagon never wins its neighbours), the real
    programs nothing; without the artefact list the coherent artefact patch is not a noise layer
  - suggest on hand-made tables: the walk stops at the first K past the noise share even when a larger K looks fine; no
    admissible K -> None with every reason; tolerances are applied against the sweep's best
  - share rules (K 12 / 24 / 48 / 96): many near-empty factors at K 96 stop the walk there but K 48 still qualifies; one
    look-alike pair at every K no longer rejects a K, many do; the fine rule ignores twins
  - refusals: one seed per K, one K, a duplicate (k, seed), seeds with different rows, a K on another hex prep than the first
    K (its own seeds agreeing), an artefact gene that is not a feature,
    model factor columns not 0..K-1, a model with another gene list, a manifest without a model and no .results.tsv name
  - CLI: a manifest with relative paths and no model column -> KSUGGEST_DONE k_low=4 k_fine=8, the table, factors and JSON

Run: python3 tests/test_ksuggest.py
"""
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_ksuggest: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import ksuggest as KS
from cartoagent_lite import profiles

PUP = "pup_xenium5k"     # the profile these expectations were written under (the former module defaults, verbatim)
P = 18.0                                                   # pitch, raw units
NX = NY = 48
GENES = [f"g{i:02d}" for i in range(78)] + ["artA", "artB"]


def lattice(nx, ny, p=P):
    j, i = np.divmod(np.arange(nx * ny), nx)
    return np.column_stack([(i + 0.5 * (j % 2)) * p, j * p * np.sqrt(3) / 2]), i, j


def write_results(path, xy, lab, K):
    with open(path, "w") as fh:
        fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(K))) + "\n")
        rest = 0.2 / (K - 1)
        for r, ((x, y), l) in enumerate(zip(xy, lab)):
            p = np.full(K, rest); p[l] = 0.8
            fh.write(f"k{r}\t{x:.3f}\t{y:.3f}\t" + "\t".join(f"{v:.4f}" for v in p) + "\n")


def write_model(path, genes, B):
    with open(path, "w") as fh:
        fh.write("Feature\t" + "\t".join(map(str, range(B.shape[1]))) + "\n")
        for g, row in zip(genes, B):
            fh.write(g + "\t" + "\t".join(f"{v:.5f}" for v in row) + "\n")


def programs(rng):
    """(G, 8) betas of the 8 true programs: 10 region markers shared by the two siblings, 4 own markers each."""
    T = np.full((len(GENES), 8), 0.05)
    for p in range(8):
        reg = p // 2
        T[reg * 10:(reg + 1) * 10, p] = 10 * rng.lognormal(0, 0.1, 10)
        T[40 + p * 4:44 + p * 4, p] = 6
    return T


def make_sweep(d, ks=(2, 4, 8, 16), seeds=(1, 2, 3)):
    """Write the synthetic sweep into d -> {K: [(seed, results, model)]} and the factor role per column of seed 1 at K=16."""
    rng = np.random.default_rng(7)
    xy, i, j = lattice(NX, NY)
    region = (i >= NX // 2).astype(int) + 2 * (j >= NY // 2)
    half = ((i % (NX // 2)) >= NX // 4).astype(int)
    prog = region * 2 + half
    T = programs(rng)
    art_beta = np.full(len(GENES), 0.05); art_beta[-2:] = 20.0
    tiny_beta = rng.gamma(0.5, 1.0, len(GENES))
    patch = (i >= 4) & (i < 10) & (j >= 4) & (j < 10)
    tiny_row = int(np.flatnonzero((i == 30) & (j == 30))[0])
    fits, roles16 = {}, None
    for K in ks:
        if K == 2:
            lab0, B0 = region // 2, np.column_stack([T[:, 0:4].sum(1), T[:, 4:8].sum(1)])
        elif K == 4:
            lab0, B0 = region, np.column_stack([T[:, 2 * r:2 * r + 2].sum(1) for r in range(4)])
        else:
            lab0, B0 = prog.copy(), T.copy()
        for s in seeds:
            lab, B, real = lab0.copy(), B0.copy(), B0.shape[1]
            flip = rng.random(len(lab)) < 0.03
            lab[flip] = rng.integers(0, real, int(flip.sum()))
            roles = ["real"] * real
            if K == 16:                                     # 8 programs + artefact patch + tiny + 6 scattered
                B = np.column_stack([B, art_beta, tiny_beta] + [rng.gamma(0.5, 1.0, len(GENES)) for _ in range(6)])
                lab[patch] = 8
                lab[tiny_row] = 9
                free = np.flatnonzero(~patch & (np.arange(len(lab)) != tiny_row))
                pick = rng.choice(free, 6 * 45, replace=False)
                lab[pick] = 10 + np.arange(len(pick)) % 6
                roles += ["artefact", "tiny"] + ["scattered"] * 6
            perm = rng.permutation(K)                       # column c of this seed = factor perm[c] of the construction
            inv = np.argsort(perm)
            lab = inv[lab]
            B = B[:, perm] * rng.lognormal(0, 0.05, B.shape)
            if K == 16 and s == seeds[0]:
                roles16 = [roles[perm[c]] for c in range(K)]
            pre = os.path.join(d, f"k{K}_s{s}")
            write_results(pre + ".results.tsv", xy, lab, K)
            write_model(pre + ".model.tsv", GENES, B)
            fits.setdefault(K, []).append((s, pre + ".results.tsv", pre + ".model.tsv"))
    return fits, roles16


# ------------------------------------------------------------------ agreement ---------------------------------------
def test_agreement():
    xy, i, j = lattice(9, 9)
    lab = np.zeros(len(xy), int)
    c = 4 * 9 + 4
    lab[c] = 1                                               # a lone hexagon of another label
    nbr = KS.neighbours(xy, profile=PUP)
    ag = KS.agreement(lab, nbr)
    assert not ag[c] and ag[c - 2] and ag[0], (ag[c], ag[c - 2])
    # a 3 / 3 tie among the 6 neighbours counts as agreement
    nbr2 = np.tile(np.arange(1, 7), (7, 1))                  # row 0's neighbours: rows 1-6, labelled 1 1 1 2 2 2
    for own, agrees in ((2, True), (1, True), (0, False)):
        assert KS.agreement(np.array([own, 1, 1, 1, 2, 2, 2]), nbr2)[0] == agrees, own
    return int(ag.sum())


# ------------------------------------------------------------------ sweep -------------------------------------------
def test_sweep(tmp):
    t0 = time.time()
    fits, roles = make_sweep(tmp)
    logs = []
    k_low, k_fine, T = KS.run(fits, f"{tmp}/ks.tsv", artefact=["artA", "artB"], log=logs.append, profile=PUP)
    T = T.set_index("k")
    assert (k_low, k_fine) == (4, 8), (k_low, k_fine, T)
    assert T.loc[2, "low"] == "ok" and T.loc[4, "low"] == "ok", T.low
    assert T.loc[8, "low"].startswith("near-duplicate factor pairs 4 > max(1, 0.1 * K 8)") and T.loc[8, "max_cos"] > 0.8, T.loc[8]
    assert T.loc[[2, 4, 8], "twins"].tolist() == [0, 0, 4], T.twins          # the 4 sibling pairs at K = 8
    assert T.loc[8, "fine"] == "ok" and T.loc[8, "matched_frac"] == 1.0, T.loc[8]
    assert "noise share > 0.25 from K=16" in T.loc[16, "low"] and "noise share > 0.25 from K=16" in T.loc[16, "fine"], T.loc[16]
    assert T.loc[[2, 4, 8], "noise"].tolist() == [0, 0, 0] and T.loc[16, "noise"] == 8, T.noise
    assert T.loc[16, "noise_share"] == 0.5, T.noise_share
    assert T.loc[16, "matched_frac"] < 0.7 and T.loc[16, "coherence"] < T.loc[8, "coherence"], T.loc[16]
    assert T.loc[2, "max_cos"] < 0.3 and T.loc[4, "max_cos"] < 0.3, T.max_cos
    assert all(T.loc[k, "ari_mean"] > 0.85 for k in (2, 4, 8)), T.ari_mean
    # the factor table: each planted noise layer carries exactly its own flag (seed 1, K=16)
    F = pd.read_csv(f"{tmp}/ks_factors.tsv", sep="\t")
    F16 = F[(F.k == 16) & (F.seed == 1)].set_index("factor")
    want = {"real": (False, False, False), "artefact": (False, False, True), "tiny": (True, True, False),
            "scattered": (False, True, False)}
    for f, role in enumerate(roles):
        got = tuple(bool(F16.loc[f, c]) for c in ("tiny", "incoherent", "artefact"))
        assert got == want[role], (f, role, got, F16.loc[f].to_dict())
    assert F16.artefact_share[roles.index("artefact")] > 0.9
    J = json.load(open(f"{tmp}/ks.json"))
    assert J["k_low"] == 4 and J["k_fine"] == 8 and J["suggestion_only"] and len(J["fits"]) == 12, J.keys()
    assert "near-duplicate factor pairs (cosine >= 0.8) <= max(1, 0.1 * K)" in J["rules"]["low"] and "matched_frac >= best - 0.1" in J["rules"]["fine"]
    assert "noise layers exceed max(1, 0.25 * K)" in J["rules"]["fine"] and "near-duplicate" not in J["rules"]["fine"], J["rules"]
    assert J["settings"]["noise_max_share"] == 0.25 and J["settings"]["twin_max_share"] == 0.1, J["settings"]
    assert any(l.startswith("K_low rule:") and l.endswith("-> 4") for l in logs), logs
    # relaxed distinctness: the twins no longer block K_low
    k_low2, _, _ = KS.run(fits, f"{tmp}/ks2.tsv", artefact=["artA", "artB"], distinct_max=0.95, log=lambda m: None,
                          profile=PUP)
    assert k_low2 == 8, k_low2
    # without the artefact list the artefact patch is coherent and large: not a noise layer
    _, _, T3 = KS.run(fits, f"{tmp}/ks3.tsv", log=lambda m: None, profile=PUP)
    assert T3.set_index("k").loc[16, "noise"] == 7 and T3.artefact.sum() == 0, T3
    # fix round 1 item 4: with no artefact genes the check is UNMEASURED, never 0.0 / False; noise = tiny or incoherent
    F3 = pd.read_csv(f"{tmp}/ks3_factors.tsv", sep="\t", dtype=str)
    assert set(F3.artefact) == {"UNMEASURED"} and set(F3.artefact_share) == {"UNMEASURED"}, F3.head()
    assert (F3.noise == ((F3.tiny == "True") | (F3.incoherent == "True")).map(str)).all(), F3.head()
    assert set(pd.read_csv(f"{tmp}/ks3.tsv", sep="\t", dtype=str).artefact) == {"UNMEASURED"}
    assert T3.artefact.isna().all(), T3.artefact
    assert time.time() - t0 < 20
    return fits, T


# ------------------------------------------------------------------ rule ---------------------------------------------
def test_suggest():
    base = dict(ari_mean=0.9, matched_frac=0.9, coherence=0.9, max_cos=0.5, twins=0)
    T = pd.DataFrame([dict(base, k=k, noise=n) for k, n in ((4, 0), (8, 1), (16, 5), (32, 5))])
    k, why = KS.suggest(T, "ari_mean", 0.05, 0.05, noise_max_share=0.25)
    assert k == 8 and why == ["ok", "ok", "noise share > 0.25 from K=16", "noise share > 0.25 from K=16"], why
    # (K=32: 5/32 is under the bar, but the walk already stopped at K=16)
    T2 = T.assign(noise=0, coherence=[0.95, 0.92, 0.80, 0.70], ari_mean=[0.9, 0.7, 0.9, 0.9])
    k, why = KS.suggest(T2, "ari_mean", 0.05, 0.05, profile=PUP)
    assert k == 4 and why[1].startswith("ari_mean 0.700 < 0.850") and why[2].startswith("coherence 0.800 < 0.900"), why
    T3 = T.assign(noise=0, twins=[2, 2, 4, 8])
    k, why = KS.suggest(T3, "ari_mean", 0.05, 0.05, twin_max_share=0.1, profile=PUP)
    assert k is None and all(w.startswith("near-duplicate factor pairs") for w in why), why
    # one noise layer at the smallest K (1/3 > 0.25 as a share) does not end the sweep; two at K=6 (0.33) still do
    T4 = pd.DataFrame([dict(base, k=k, noise=n) for k, n in ((3, 1), (6, 0), (12, 0), (24, 1))])
    k, why = KS.suggest(T4, "ari_mean", 0.05, 0.05, noise_max_share=0.25)
    assert k == 24 and why == ["ok"] * 4, why
    k, why = KS.suggest(T4.assign(noise=[1, 2, 0, 1]), "ari_mean", 0.05, 0.05, noise_max_share=0.25)
    assert k == 3 and why[1:] == ["noise share > 0.25 from K=6"] * 3, why
    # one look-alike pair below K = 10 (0.25, 0.167, 0.125 as a share) rejects no K
    T5 = pd.DataFrame([dict(base, k=k, noise=0, twins=1) for k in (4, 6, 8)])
    k, why = KS.suggest(T5, "ari_mean", 0.05, 0.05, twin_max_share=0.1, profile=PUP)
    assert k == 8 and why == ["ok"] * 3, why
    # exact boundaries: twins == 0.1 * K and noise == 0.25 * K pass (the rules are strict >), just above fails
    T6 = pd.DataFrame([dict(base, k=20, noise=5, twins=2), dict(base, k=40, noise=10, twins=4)])
    k, why = KS.suggest(T6, "ari_mean", 0.05, 0.05, noise_max_share=0.25, twin_max_share=0.1)
    assert k == 40 and why == ["ok", "ok"], why
    k, why = KS.suggest(T6.assign(noise=[5, 10.5], twins=[2.5, 4]), "ari_mean", 0.05, 0.05, noise_max_share=0.25,
                        twin_max_share=0.1)
    assert k is None and why[0].startswith("near-duplicate factor pairs 2.5") and why[1] == "noise share > 0.25 from K=40", why
    # a NaN, infinite, negative or > 1 share setting is refused instead of switching its rule off
    for bad in (float("nan"), float("inf"), -0.1, 1.5):
        _refuses(lambda: KS.suggest(T, "ari_mean", 0.05, 0.05, noise_max_share=bad), ValueError, "noise_max_share")
        _refuses(lambda: KS.suggest(T, "ari_mean", 0.05, 0.05, twin_max_share=bad, profile=PUP), ValueError, "twin_max_share")
        _refuses(lambda: KS.run({}, "unused.tsv", noise_max_share=bad, profile=PUP), ValueError, "noise_max_share")
        _refuses(lambda: KS.run({}, "unused.tsv", twin_max_share=bad, profile=PUP), ValueError, "twin_max_share")
    # rows given out of order are judged in K order
    k, _ = KS.suggest(T.iloc[::-1], "ari_mean", 0.05, 0.05, noise_max_share=0.25)
    assert k == 8


def test_share_rules():
    """The rules judge near-empty factors and look-alike pairs as shares of K (a sweep of K 12 / 24 / 48 / 96)."""
    base = dict(ari_mean=0.9, matched_frac=0.9, coherence=0.9, max_cos=0.97)
    # many near-empty factors at high K: counts 1, 3, 8, 60 (an absolute rise of 5 at K=48 and 52 at K=96), shares
    # 0.08, 0.13, 0.17, 0.63 -> only K=96 is past the bar; K=48 still qualifies for both K_low and K_fine
    T = pd.DataFrame([dict(base, k=k, noise=n, twins=0) for k, n in ((12, 1), (24, 3), (48, 8), (96, 60))])
    k, why = KS.suggest(T, "ari_mean", 0.05, 0.05, noise_max_share=0.25, twin_max_share=0.1)
    assert k == 48 and why == ["ok", "ok", "ok", "noise share > 0.25 from K=96"], why
    k, _ = KS.suggest(T, "matched_frac", 0.1, 0.1, noise_max_share=0.25)
    assert k == 48
    # one look-alike pair at every K (cosine 0.97 >= the bar) no longer rejects a K ...
    T1 = T.assign(noise=0, twins=1)
    k, why = KS.suggest(T1, "ari_mean", 0.05, 0.05, twin_max_share=0.1, profile=PUP)
    assert k == 96 and why == ["ok"] * 4, why
    # ... but many do: 10 pairs at K=48 (0.21 per factor) and 30 at K=96 reject those K
    T2 = T.assign(noise=0, twins=[1, 2, 10, 30])
    k, why = KS.suggest(T2, "ari_mean", 0.05, 0.05, twin_max_share=0.1, profile=PUP)
    assert k == 24 and why[2] == "near-duplicate factor pairs 10 > max(1, 0.1 * K 48)" and why[3].startswith("near-duplicate factor pairs 30"), why
    # the fine rule ignores twins (programs may be near-duplicates)
    assert KS.suggest(T2, "matched_frac", 0.1, 0.1, profile=PUP)[0] == 96


# ------------------------------------------------------------------ refusals -----------------------------------------
def _refuses(fn, exc, msg):
    try:
        fn()
    except exc as e:
        assert msg in str(e), (msg, e)
        return
    raise RuntimeError(f"must refuse ({msg})")


def test_refusals(tmp, fits):
    q = lambda m: None
    _refuses(lambda: KS.sweep_table({2: fits[2][:1], 4: fits[4]}, log=q, profile=PUP), ValueError, "at least 2 fits per K")
    _refuses(lambda: KS.sweep_table({4: fits[4]}, log=q, profile=PUP), ValueError, "at least 2 distinct K")
    _refuses(lambda: KS.sweep_table({2: fits[2] + fits[2][:1], 4: fits[4]}, log=q, profile=PUP), ValueError, "duplicate seed")
    _refuses(lambda: KS.sweep_table(fits, artefact=["artA", "notAGene"], log=q, profile=PUP), ValueError, "notAGene")
    # seeds with different rows: one row dropped; one row moved by a third of a pitch
    xy, _, _ = lattice(NX, NY)
    lab = np.arange(len(xy)) % 2
    write_results(f"{tmp}/drop.results.tsv", xy[1:], lab[1:], 2)
    shutil.copy(fits[2][0][2], f"{tmp}/drop.model.tsv")
    _refuses(lambda: KS.sweep_table({2: [fits[2][0], (9, f"{tmp}/drop.results.tsv", f"{tmp}/drop.model.tsv")], 4: fits[4]},
                                    log=q, profile=PUP), ValueError, "rows differ")
    xy2 = xy.copy(); xy2[5, 0] += P / 3
    write_results(f"{tmp}/move.results.tsv", xy2, lab, 2)
    _refuses(lambda: KS.sweep_table({2: [fits[2][0], (9, f"{tmp}/move.results.tsv", f"{tmp}/drop.model.tsv")], 4: fits[4]},
                                    log=q, profile=PUP), ValueError, "rows differ")
    # a K whose seeds agree with each other but sit on another hex prep (one row fewer) than the first K
    k4 = []
    for s, _, m in fits[4][:2]:
        write_results(f"{tmp}/k4drop_s{s}.results.tsv", xy[1:], (np.arange(len(xy)) % 4)[1:], 4)
        k4.append((s, f"{tmp}/k4drop_s{s}.results.tsv", m))
    _refuses(lambda: KS.sweep_table({2: fits[2], 4: k4}, log=q, profile=PUP), ValueError, "one hex prep per sweep")
    # a model whose factor columns are not 0..K-1; a model with another gene list
    B = np.ones((len(GENES), 2))
    with open(f"{tmp}/badcol.model.tsv", "w") as fh:
        fh.write("Feature\t1\t2\n" + "".join(f"{g}\t1\t1\n" for g in GENES))
    _refuses(lambda: KS.sweep_table({2: [fits[2][0], (9, fits[2][1][1], f"{tmp}/badcol.model.tsv")], 4: fits[4]}, log=q, profile=PUP),
             ValueError, "not 0..1")
    write_model(f"{tmp}/other.model.tsv", GENES[:-1] + ["artC"], B)
    _refuses(lambda: KS.sweep_table({2: [fits[2][0], (9, fits[2][1][1], f"{tmp}/other.model.tsv")], 4: fits[4]}, log=q, profile=PUP),
             ValueError, "gene list differs")
    with open(f"{tmp}/bad_manifest.tsv", "w") as fh:
        fh.write("k\tseed\tresults\n2\t1\tfit.tsv\n")
    _refuses(lambda: KS.read_sweep(f"{tmp}/bad_manifest.tsv"), ValueError, "not <prefix>.results.tsv")


# ------------------------------------------------------------------ CLI ---------------------------------------------
def test_cli(tmp, fits):
    with open(f"{tmp}/sweep.tsv", "w") as fh:
        fh.write("# k seed results (model inferred)\nk\tseed\tresults\n")
        for k, v in fits.items():
            for s, r, _ in v:
                fh.write(f"{k}\t{s}\t{os.path.basename(r)}\n")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = KS.main(["--sweep", f"{tmp}/sweep.tsv", "--out", f"{tmp}/cli_ks.tsv", "--artefact", "artA", "artB",
                      "--profile", PUP])
    out = buf.getvalue()
    assert rc == 0 and "KSUGGEST_DONE k_low=4 k_fine=8" in out and "suggestion only" in out, out
    for f in ("cli_ks.tsv", "cli_ks_factors.tsv", "cli_ks.json"):
        assert os.path.exists(f"{tmp}/{f}"), f
    assert list(pd.read_csv(f"{tmp}/cli_ks.tsv", sep="\t").columns) == KS.K_COLS


def test_no_profile(tmp, fits):
    """No profile: every required setting refuses with ProfileRequired naming ksuggest.<key>, before any fit is read; an
    explicit value still runs; the MOSTA profile declares the same values (inherited)."""
    for fn, key in ((lambda: KS.run(fits, f"{tmp}/np.tsv", log=lambda m: None), "ksuggest.low_stab_tol"),
                    (lambda: KS.suggest(pd.DataFrame([dict(k=4, ari_mean=1, coherence=1, noise=0)]), "ari_mean", 0.05, 0.05),
                     "ksuggest.noise_max_share"),
                    (lambda: KS.neighbours(lattice(4, 4)[0]), "ksuggest.coherence_neighbours"),
                    (lambda: KS.sweep_table(fits, log=lambda m: None), "ksuggest.tiny_share")):
        _refuses(fn, profiles.ProfileRequired, key)
    assert not os.path.exists(f"{tmp}/np.tsv"), "a refused run wrote its table"
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        _refuses(lambda: KS.main(["--sweep", f"{tmp}/sweep.tsv", "--out", f"{tmp}/np.tsv"]), profiles.ProfileRequired,
                 "pass --profile")
    assert KS.neighbours(lattice(4, 4)[0], 6).shape == (16, 6)              # explicit k: no profile needed
    pup, mosta = profiles.load(PUP), profiles.load("mosta_stereoseq")
    assert all(pup.get("ksuggest", k) == mosta.get("ksuggest", k) for k in KS.SETTING_KEYS)


def main():
    t0 = time.time()
    tmp = tempfile.mkdtemp()
    try:
        na = test_agreement()
        fits, T = test_sweep(tmp)
        test_suggest()
        test_share_rules()
        test_refusals(tmp, fits)
        test_cli(tmp, fits)
        test_no_profile(tmp, fits)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_ksuggest ({time.time() - t0:.1f} s): agreement {na}/81 on a lone-hexagon grid, ties agree; sweep K 2/4/8/16 "
          f"-> K_low 4 (K 8: {T.loc[8, 'twins']:g} twin pairs, max_cos {T.loc[8, 'max_cos']:.2f}), K_fine 8 (noise share "
          f"{T.loc[16, 'noise_share']:g} at K 16, matched {T.loc[16, 'matched_frac']:.2f}); distinct_max 0.95 -> K_low 8; "
          f"artefact / tiny / scattered flags exact; noise-share walk, None with reasons; many empty factors at K 96 leave "
          f"K 48; one twin pair passes, many reject; 10 refusals (one hex prep per sweep); CLI manifest")


if __name__ == "__main__":
    main()
