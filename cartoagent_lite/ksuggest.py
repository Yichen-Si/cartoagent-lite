#!/usr/bin/env python3
# Provenance: cartoagent-lite (new file). Authored 2026-10-18 for the spatial annotation loop (step 2: label-free setup QC, the K
#   suggestion from a sweep). No dataset value, K list or gene list: the fits and the artefact genes are always arguments.
#   2026-12-02: the rules also judge one published model per K (seed stability optional: suggest, rule_text, k_rules),
#   the near-duplicate pairs of one model are a function of their own (twin_pairs), and the 6 nearest rows are found in
#   numpy (nearest.knn), so that k_report.py and cartoagent's `models qc` use these rules and keep no copy.
#   See PROVENANCE.tsv.
"""ksuggest — suggest K_low (tissue regions) and K_fine (programs) from a sweep of punkst fits, label-free: no factor name,
region label or home verdict is read. It suggests; the user chooses each K and logs the choice with the rule printed here.

  1 sweep       several fits per K: a punkst results.tsv (posteriors) and model.tsv (beta) per seed, from one hex prep and one
                feature file. A manifest TSV with columns k, seed, results [, model] (paths relative to the manifest; no model
                column = <prefix>.model.tsv beside <prefix>.results.tsv). Refused: a duplicate (k, seed), a K with fewer than
                2 seeds, fewer than 2 distinct K, factor columns that are not 0..K-1 (results or model), any fit whose rows
                differ from the sweep's first fit (count, or a coordinate beyond punkst_io.join_tol of the rows' pitch: argmax
                ARI and the comparison across K need aligned rows), models of one sweep with different gene lists
  2 stability   per K: ari_mean / ari_min = kit.adjusted_rand of the argmax factor over every seed pair (permutation-free);
                matched_frac = qc_checks.program_match's matched / K (beta cosine >= COS_MIN, Hungarian) averaged over every
                seed pair, cos_mean the mean cosine of its assigned pairs
  3 coherence   per seed: a hexagon agrees when its argmax factor is the plurality label of its 6 nearest rows (kit's 6-NN;
                ties count: agree when its label is among the tied most frequent); coherence = the share of agreeing rows,
                averaged over seeds (coherence_min: the lowest seed). A factor's own coherence = the share of its argmax rows
                that agree (NaN with no argmax row)
  4 distinct    max_cos = the largest cosine between two factors of one fit (program_match of the model with itself),
                averaged over seeds: two factors at or above qc_checks.COS_MIN would be one program by its matching bar.
                twins = the number of factor pairs of one fit at cosine >= DISTINCT_MAX (look-alike pairs), averaged over
                seeds; twin_share = twins / K
  5 noise       a factor is a noise layer when tiny (argmax share < TINY_SHARE), spatially incoherent (own coherence < INCOH)
                or artefact-dominated (>= ART_SHARE of its beta mass on the artefact genes; only with --artefact, and every
                name there must be a feature). noise / tiny / incoherent / artefact = counts per seed, averaged over seeds.
                A 1-hexagon-wide ribbon inside one tissue has 2 of its own label among 6 neighbours, so its program reads
                incoherent too: at K_fine read `incoherent` in <stem>_factors.tsv before calling a thin program noise
  6 rule        K sorted ascending; noise_share = noise / K (near-empty factors grow with K, so they are judged as a share
                of K, not as a count); the walk stops at the first K whose noise exceeds max(1, NOISE_MAX_SHARE * K)
                (that K and every larger K are out; one noise layer never stops it, even at the smallest K). K_low:
                ari_mean >= best - LOW_STAB_TOL, coherence >= best - LOW_COH_TOL and twins <= max(1, TWIN_MAX_SHARE * K)
                (regions: stable, coherent, few look-alike pairs; one near-duplicate pair exists at most K and does not
                reject a K by itself, at any K). Both share settings must be finite and in [0, 1]. K_fine: matched_frac >=
                best - FINE_STAB_TOL and coherence >= best - FINE_COH_TOL (programs). "best" = the sweep's maximum of that
                column. Suggestion = the largest admissible K; none admissible = None, with every K's reason in the table
                (never a fallback). The tolerances are starting values, not derived from a slide: coherence and stability
                usually fall as K grows, so a tolerance sets how much of them you trade for resolution; set them before reading
                the table, and log them with the K you choose

One published model per K (k_report.py, and cartoagent's `models qc`): the same functions without seeds. fit_stats and
twin_pairs score one model; k_rules applies both rules to a table with one row per model, and where no stability was
measured (no seeds: the column is absent or NaN) a rule has no stability condition. The reasons call a twin pair a
"near-duplicate factor pair".

Outputs: <out> (one row per K: the columns above, `low` and `fine` = "ok" or the failed conditions), <out stem>_factors.tsv
(one row per factor per seed: share, coherence, artefact_share, the noise flags) and <out stem>.json (fits, settings, rule
text, suggestions, the table).

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"; docs/generalizable_gates.md): the values
named above (LOW_STAB_TOL, LOW_COH_TOL, FINE_STAB_TOL, FINE_COH_TOL, NOISE_MAX_SHARE, DISTINCT_MAX, TWIN_MAX_SHARE, TINY_SHARE,
INCOH, ART_SHARE, the matched_frac cosine bar formerly hard-coded at qc_checks.COS_MIN, and the 6-NN neighbourhood) are no
longer module defaults. They live in the declared profile's ksuggest fragment (data/profiles/<name>/ksuggest.json, keys
low_stab_tol, low_coh_tol, fine_stab_tol, fine_coh_tol, noise_max_share, distinct_max, match_cos_min, twin_max_share,
tiny_share, incoh, art_share, coherence_neighbours; the pup and MOSTA profiles declare the former defaults verbatim). An
explicit argument / flag wins over the profile. With no profile every one of them refuses (ProfileRequired), except
art_share, which is read only when --artefact names genes. The artefact genes stay a run argument: with none given the
artefact check does not run, a stderr line says it is UNMEASURED, and the `artefact` / `artefact_share` columns read
UNMEASURED (noise = tiny or incoherent; the per-K `artefact` count is NaN in the returned table). One GATE line on stderr
names the profile and where each setting came from.

Usage:
  python -m cartoagent_lite.ksuggest --sweep sweep.tsv --out ksuggest.tsv --profile NAME|PATH [--artefact g1 g2 ...] \\
      [--low-stab-tol T] [--low-coh-tol T] [--fine-stab-tol T] [--fine-coh-tol T] [--noise-max-share S] [--distinct-max C] \\
      [--twin-max-share S] [--tiny-share S] [--incoh C] [--art-share S]
"""
import argparse
import os
import sys
from itertools import combinations

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pandas as pd

from cartoagent_lite import profiles  # noqa: E402

# Every former module default (LOW_STAB_TOL 0.05, LOW_COH_TOL 0.05, FINE_STAB_TOL 0.10, FINE_COH_TOL 0.10, NOISE_MAX_SHARE 0.25,
# DISTINCT_MAX = qc_checks.COS_MIN 0.8, TWIN_MAX_SHARE 0.1, TINY_SHARE 0.001, INCOH 0.2, ART_SHARE 0.5, the hard-coded matched_frac
# bar qc_checks.COS_MIN 0.8, the 6-NN neighbourhood) now lives in the dataset profile's ksuggest fragment (module docstring).
MOD = "ksuggest"
# the profile keys run() reads (art_share only with artefact genes)
SETTING_KEYS = ("low_stab_tol", "low_coh_tol", "fine_stab_tol", "fine_coh_tol", "noise_max_share", "distinct_max",
                "match_cos_min", "twin_max_share", "tiny_share", "incoh", "art_share", "coherence_neighbours")


def _setting(explicit, profile, key):
    """An explicit argument wins; else the profile's ksuggest.<key>; neither refuses (ProfileRequired). No built-in default."""
    if explicit is not None:
        return explicit
    return profiles.load(profile).get(MOD, key)


def _source(explicit, profile, key):
    """'explicit', or the provenance class of the profile's ksuggest.<key> (for the GATE line)."""
    if explicit is not None:
        return "explicit"
    return profiles.provenance_class(profiles.load(profile).provenance(MOD, key)) or "declared"


def _gate(msg):
    """GATE / UNMEASURED lines go to stderr (docs/profiles.md: never into an existing output)."""
    print(msg, file=sys.stderr)


K_COLS = ["k", "n_seeds", "n_hex", "ari_mean", "ari_min", "matched_frac", "cos_mean", "coherence", "coherence_min", "max_cos",
          "twins", "twin_share", "noise", "noise_share", "tiny", "incoherent", "artefact", "low", "fine"]
F_COLS = ["k", "seed", "factor", "share", "coherence", "artefact_share", "tiny", "incoherent", "artefact", "noise"]


# ------------------------------------------------------------------ 1 sweep -----------------------------------------
def read_sweep(path):
    """{K: [(seed, results, model)] sorted by seed} from a manifest TSV (module docstring, step 1). Paths are resolved
    against the manifest's directory."""
    M = pd.read_csv(path, sep="\t", dtype=str, comment="#")
    miss = [c for c in ("k", "seed", "results") if c not in M.columns]
    if miss:
        raise ValueError(f"{path}: columns missing: {', '.join(miss)} (k, seed, results [, model])")
    base = os.path.dirname(os.path.abspath(path))
    fits = {}
    for i, r in enumerate(M.itertuples(index=False), start=2):
        try:
            k, seed = int(r.k), int(r.seed)
        except ValueError:
            raise ValueError(f"{path}: line {i}: k {r.k!r} and seed {r.seed!r} must be integers") from None
        res = os.path.join(base, r.results)
        mod = getattr(r, "model", None)
        if not isinstance(mod, str) or not mod.strip():
            if not res.endswith(".results.tsv"):
                raise ValueError(f"{path}: line {i}: no model and {r.results!r} is not <prefix>.results.tsv")
            mod = res[:-len(".results.tsv")] + ".model.tsv"
        else:
            mod = os.path.join(base, mod)
        fits.setdefault(k, []).append((seed, res, mod))
    return {k: sorted(v) for k, v in sorted(fits.items())}


def _check_sweep(fits):
    if len(fits) < 2:
        raise ValueError(f"a sweep needs at least 2 distinct K, got {sorted(fits)}")
    for k, v in fits.items():
        if int(k) < 2:
            raise ValueError(f"K={k}: a fit needs K >= 2")
        seeds = [s for s, _, _ in v]
        if len(set(seeds)) != len(seeds):
            raise ValueError(f"K={k}: duplicate seed(s) {sorted(s for s in set(seeds) if seeds.count(s) > 1)}")
        if len(v) < 2:
            raise ValueError(f"K={k}: {len(v)} seed; seed stability needs at least 2 fits per K")
        for _, res, mod in v:
            for f in (res, mod):
                if not os.path.isfile(f):
                    raise FileNotFoundError(f"K={k}: {f}")


# ------------------------------------------------------------------ 3 coherence -------------------------------------
def neighbours(xy, k=None, profile=None):
    """(N, k) indices of each row's k nearest other rows. k: explicit, else the profile's ksuggest.coherence_neighbours (6 on
    a hexagonal lattice: kit's 6-NN); neither refuses. Found in numpy (nearest.knn): rows at the same distance are taken
    in the order of their coordinates."""
    from cartoagent_lite.nearest import knn
    k = int(_setting(k, profile, "coherence_neighbours"))
    xy = np.asarray(xy, np.float64)
    assert len(xy) > k, f"{len(xy)} rows: a {k}-NN neighbourhood needs more"
    return knn(xy, k)[0]


def agreement(lab, nbr):
    """(N,) bool: the row's label is a plurality label of its neighbours (ties count as agreement)."""
    lab = np.asarray(lab)
    nl = lab[nbr]
    own = (nl == lab[:, None]).sum(1)
    s = np.sort(nl, 1)
    run = np.ones(len(s), np.int64); top = run.copy()
    for j in range(1, s.shape[1]):                       # the longest run of one label in each sorted row
        run = np.where(s[:, j] == s[:, j - 1], run + 1, 1)
        top = np.maximum(top, run)
    return own == top


# ------------------------------------------------------------------ one fit -----------------------------------------
def twin_pairs(B, distinct_max):
    """(max_cos, number of pairs, [(a, b, cos)]) of one model's beta B (G, K): the largest cosine between two of its
    factors (NaN when K = 1) and the factor pairs at cosine >= distinct_max (near-duplicate pairs, a < b). The cosine is
    qc_checks.program_match's, of the model with itself: each column divided by its sum, then L2-normalised."""
    from cartoagent_lite.qc_checks import _unit_cols
    U = _unit_cols(B)
    C = U.T @ U
    np.fill_diagonal(C, -1.0)
    a, b = np.nonzero(np.triu(C >= distinct_max, 1))
    return (float(C.max()) if C.shape[0] > 1 else float("nan"), len(a),
            [(int(i), int(j), float(C[i, j])) for i, j in zip(a, b)])


def fit_stats(lab, nbr, genes, B, art_idx, tiny_share=None, incoh=None, art_share=None, distinct_max=None, profile=None):
    """(factor rows [dict per factor], coherence, max_cos, twins) of one fit: argmax labels lab (N,), neighbours nbr, beta
    B (G, K). art_idx: row indices of the artefact genes in B (empty = no artefact check: each row's artefact_share and
    artefact are profiles.UNMEASURED and noise = tiny or incoherent). twins: factor pairs at cosine >=
    distinct_max (twin_pairs). tiny_share / incoh / distinct_max (and art_share, read only with artefact genes): explicit,
    else the profile's ksuggest keys; neither refuses. genes is not read (kept for the callers that pass it)."""
    tiny_share = _setting(tiny_share, profile, "tiny_share")
    incoh = _setting(incoh, profile, "incoh")
    distinct_max = _setting(distinct_max, profile, "distinct_max")
    if len(art_idx):
        art_share = _setting(art_share, profile, "art_share")
    K = B.shape[1]
    ag = agreement(lab, nbr)
    n = np.bincount(lab, minlength=K).astype(np.float64)
    share = n / len(lab)
    with np.errstate(invalid="ignore", divide="ignore"):
        coh = np.bincount(lab, weights=ag.astype(np.float64), minlength=K) / n     # NaN with no argmax row
    col = B.sum(0)
    measured = bool(len(art_idx))                        # no artefact genes: the check did not run -> UNMEASURED, not 0 / False
    art = B[art_idx].sum(0) / np.where(col > 0, col, 1.0) if measured else None
    max_cos, n_twins, _ = twin_pairs(B, distinct_max)
    rows = []
    for f in range(K):
        t, i = bool(share[f] < tiny_share), bool(coh[f] < incoh)
        a = bool(art[f] >= art_share) if measured else profiles.UNMEASURED
        rows.append(dict(factor=f, share=float(share[f]), coherence=float(coh[f]),
                         artefact_share=float(art[f]) if measured else profiles.UNMEASURED, tiny=t, incoherent=i, artefact=a,
                         noise=t or i or (a if measured else False)))   # noise = tiny or incoherent, + artefact only when measured
    return rows, float(ag.mean()), max_cos, n_twins


def _read_fit(k, seed, res, mod):
    from cartoagent_lite.annotview import read_model_k
    from cartoagent_lite.punkst_io import read_results
    xy, P, fid = read_results(res)
    if list(fid) != list(range(k)):
        raise ValueError(f"{res}: factor columns {list(fid)[:6]}... ({len(fid)}), not 0..{k - 1} (K={k}, seed {seed})")
    genes, B = read_model_k(mod, k)
    return xy, np.asarray(P).argmax(1), genes, B


# ------------------------------------------------------------------ 2 + 5 per K -------------------------------------
def sweep_table(fits, artefact=(), tiny_share=None, incoh=None, art_share=None, log=print, distinct_max=None,
                match_cos_min=None, neighbours_k=None, profile=None):
    """(per-K table without the rule columns, per-factor table) of a sweep {K: [(seed, results, model)]}. Every setting:
    explicit, else the profile's ksuggest key (art_share only with artefact genes); neither refuses. The sweep's inputs are
    checked first, then every setting is read before the first fit."""
    from cartoagent_lite.kit import adjusted_rand
    from cartoagent_lite.punkst_io import join_tol, sample_pitch
    from cartoagent_lite.qc_checks import program_match
    _check_sweep(fits)
    artefact = list(artefact)
    tiny_share = _setting(tiny_share, profile, "tiny_share")
    incoh = _setting(incoh, profile, "incoh")
    distinct_max = _setting(distinct_max, profile, "distinct_max")
    match_cos_min = _setting(match_cos_min, profile, "match_cos_min")
    neighbours_k = int(_setting(neighbours_k, profile, "coherence_neighbours"))
    if artefact:
        art_share = _setting(art_share, profile, "art_share")
    genes0, art_idx, krows, frows = None, np.zeros(0, np.int64), [], []
    xy0 = nbr = ref = None                                # one hex prep per sweep: every fit on the first fit's rows
    for k, v in fits.items():
        labs, models, cohs, mcs, tws, noise = [], [], [], [], [], []
        for seed, res, mod in v:
            xy, lab, genes, B = _read_fit(k, seed, res, mod)
            if genes0 is None:
                genes0 = genes
                if artefact:
                    idx = {g: i for i, g in enumerate(genes)}
                    bad = [g for g in artefact if g not in idx]
                    if bad:
                        raise ValueError(f"artefact gene(s) not among the model's features: {', '.join(bad)}")
                    art_idx = np.array([idx[g] for g in artefact], np.int64)
            elif genes != genes0:
                raise ValueError(f"{mod}: gene list differs from the sweep's first model (one feature file per sweep)")
            if xy0 is None:
                xy0, nbr, ref = xy, neighbours(xy, neighbours_k), f"K={k} seed {seed}"
                tol = join_tol(sample_pitch(xy))
            elif len(xy) != len(xy0) or not np.allclose(xy, xy0, rtol=0, atol=tol):
                raise ValueError(f"{res}: rows differ from {ref} ({len(xy)} vs {len(xy0)} rows, or a coordinate beyond {tol:g} "
                                 f"raw units): one hex prep per sweep (argmax ARI and the K comparison need the same rows)")
            rows, coh, mc, tw = fit_stats(lab, nbr, genes, B, art_idx, tiny_share, incoh, art_share, distinct_max, profile)
            for r in rows:
                frows.append(dict(k=k, seed=seed, **r))
            labs.append(lab); models.append(B); cohs.append(coh); mcs.append(mc); tws.append(tw)
            noise.append([sum(r[c] for r in rows) for c in ("noise", "tiny", "incoherent")]
                         + [sum(r["artefact"] for r in rows) if len(art_idx) else np.nan])   # NaN = not measured (no genes)
        aris, fracs, coss = [], [], []
        for a, b in combinations(range(len(v)), 2):
            aris.append(adjusted_rand(labs[a], labs[b]))
            m = program_match(genes0, models[a], genes0, models[b], match_cos_min)
            fracs.append(m["matched"] / k); coss.append(np.mean([c for _, _, c in m["pairs"]]))
        nz = np.mean(noise, 0)
        krows.append(dict(k=k, n_seeds=len(v), n_hex=len(xy0), ari_mean=float(np.mean(aris)), ari_min=float(np.min(aris)),
                          matched_frac=float(np.mean(fracs)), cos_mean=float(np.mean(coss)), coherence=float(np.mean(cohs)),
                          coherence_min=float(np.min(cohs)), max_cos=float(np.mean(mcs)), twins=float(np.mean(tws)),
                          twin_share=float(np.mean(tws)) / k, noise=float(nz[0]), noise_share=float(nz[0]) / k,
                          tiny=float(nz[1]), incoherent=float(nz[2]), artefact=float(nz[3])))
        log(f"K={k}: {len(v)} seeds, {len(xy0):,} rows, ARI {np.mean(aris):.3f}, matched {np.mean(fracs):.3f}, coherence "
            f"{np.mean(cohs):.3f}, twin pairs {np.mean(tws):g}, noise layers {nz[0]:g}")
    return pd.DataFrame(krows, columns=K_COLS[:-2]), pd.DataFrame(frows, columns=F_COLS)


# ------------------------------------------------------------------ 6 rule ------------------------------------------
def rule_text(stab, stab_tol, coh_tol, noise_max_share, distinct_max=None, twin_max_share=None):
    """The rule in one sentence. stab None: no stability condition (one published model per K, no seeds)."""
    s = ("largest K with "
         + (f"{stab} >= best - {stab_tol:g}, " if stab else "")
         + f"coherence >= best - {coh_tol:g}"
         + (f", near-duplicate factor pairs (cosine >= {distinct_max:g}) <= max(1, {twin_max_share:g} * K)"
            if twin_max_share is not None else "")
         + f", below the first K whose noise layers exceed max(1, {noise_max_share:g} * K)")
    return s


def check_shares(noise_max_share, twin_max_share=None):
    """Refuse a share setting that is NaN, infinite or outside [0, 1]: `x > nan` is always False and would switch its rule
    off without a word."""
    for nm, v in (("noise_max_share", noise_max_share), ("twin_max_share", twin_max_share)):
        if v is not None and not (np.isfinite(v) and 0 <= v <= 1):
            raise ValueError(f"{nm} must be a finite number in [0, 1], got {v!r}")


def suggest(T, stab, stab_tol, coh_tol, noise_max_share=None, twin_max_share=None, profile=None):
    """(suggested K or None, [reason per row of T sorted by k]) under the rule of the module docstring (step 6). A reason is
    "ok" or the failed conditions joined by "; ". T needs k, coherence, noise, the stab column when stab is given and (with
    twin_max_share) twins; the shares are noise / k and twins / k, and a count of at most one (one noise layer, one
    near-duplicate pair) never trips either rule, whatever K. stab None, or a row whose stab value is NaN: no stability
    condition for that row (one published model per K has no seeds; "best" is taken over the measured rows).
    noise_max_share: explicit, else the profile's ksuggest.noise_max_share; neither refuses. twin_max_share None = no
    near-duplicate rule (the K_fine rule), never read from the profile here."""
    noise_max_share = _setting(noise_max_share, profile, "noise_max_share")
    check_shares(noise_max_share, twin_max_share)
    T = T.sort_values("k", kind="mergesort").reset_index(drop=True)
    best_s = None
    if stab:
        vals = pd.to_numeric(T[stab], errors="coerce")
        best_s = float(vals.max()) if vals.notna().any() else None
    best_c = float(T.coherence.max())
    stop_at, out, pick = None, [], None
    for r in T.itertuples(index=False):
        if stop_at is None and r.noise > max(1.0, noise_max_share * r.k):
            stop_at = int(r.k)
        fail = []
        sv = getattr(r, stab) if stab else None
        if best_s is not None and sv is not None and np.isfinite(sv) and sv < best_s - stab_tol:
            fail.append(f"{stab} {sv:.3f} < {best_s - stab_tol:.3f}")
        if r.coherence < best_c - coh_tol:
            fail.append(f"coherence {r.coherence:.3f} < {best_c - coh_tol:.3f}")
        if twin_max_share is not None and r.twins > max(1.0, twin_max_share * r.k):
            fail.append(f"near-duplicate factor pairs {r.twins:g} > max(1, {twin_max_share:g} * K {r.k:g})")
        if stop_at is not None:
            fail.append(f"noise share > {noise_max_share:g} from K={stop_at}")
        out.append("; ".join(fail) or "ok")
        if not fail:
            pick = int(r.k)
    return pick, out


REGION_RULE = "region (K_low) rule"
PROGRAMS_RULE = "programs (K_fine) rule"


def k_rules(T, s, region_stab="seed_ari", programs_stab="seed_matched"):
    """Both rules on a table with one row per model -> {"region": r, "programs": r}, each r = {rule, pick (the largest
    passing model, or None), reasons {model: "ok" | the failed conditions}, text}. T: model, k, coherence, twins, noise
    and, optional, the two stability columns (absent or NaN = not measured). s: low_coh_tol, fine_coh_tol, low_stab_tol
    and fine_stab_tol (needed only with a stability column), noise_max_share, twin_max_share, distinct_max. region = K_low (stability with low_stab_tol, coherence
    with low_coh_tol, the near-duplicate rule); programs = K_fine (stability with fine_stab_tol, coherence with
    fine_coh_tol, no near-duplicate rule). A rule whose stability column holds no value has no stability condition."""
    T = T.sort_values(["k", "model"], kind="mergesort").reset_index(drop=True)
    for c in (region_stab, programs_stab):
        T[c] = pd.to_numeric(T[c], errors="coerce") if c in T else np.nan
    out = {}
    for key, name, col, st, ct, tw in (
            ("region", REGION_RULE, region_stab, s.get("low_stab_tol"), s["low_coh_tol"], s["twin_max_share"]),
            ("programs", PROGRAMS_RULE, programs_stab, s.get("fine_stab_tol"), s["fine_coh_tol"], None)):
        stab = col if T[col].notna().any() else None
        _k, why = suggest(T, stab, st, ct, s["noise_max_share"], tw)
        reasons = dict(zip(T["model"], why))
        ok = [m for m in T["model"] if reasons[m] == "ok"]
        out[key] = {"rule": name, "pick": ok[-1] if ok else None, "reasons": reasons,
                    "text": rule_text(stab, st, ct, s["noise_max_share"], s["distinct_max"] if tw is not None else None,
                                      tw)}
    return out


def run(fits, out, artefact=(), low_stab_tol=None, low_coh_tol=None, fine_stab_tol=None, fine_coh_tol=None,
        noise_max_share=None, distinct_max=None, tiny_share=None, incoh=None, art_share=None, twin_max_share=None, log=print,
        profile=None, match_cos_min=None):
    """Score the sweep, apply both rules, write <out>, <stem>_factors.tsv and <stem>.json. -> (k_low, k_fine, table). Every
    setting: explicit, else the profile's ksuggest key; neither refuses (ProfileRequired) before any fit is read. art_share
    is required only with artefact genes; without them the artefact check is UNMEASURED (stderr line) and the settings
    block records the profile's art_share when it declares one, else "UNMEASURED"."""
    from cartoagent_lite.annotview import _dump
    artefact = list(artefact)
    given = dict(low_stab_tol=low_stab_tol, low_coh_tol=low_coh_tol, fine_stab_tol=fine_stab_tol, fine_coh_tol=fine_coh_tol,
                 noise_max_share=noise_max_share, distinct_max=distinct_max, match_cos_min=match_cos_min,
                 twin_max_share=twin_max_share, tiny_share=tiny_share, incoh=incoh, art_share=art_share,
                 coherence_neighbours=None)
    need = [k for k in SETTING_KEYS if k != "art_share" or artefact]
    S = {k: _setting(given[k], profile, k) for k in need}
    src = {k: _source(given[k], profile, k) for k in need}
    if not artefact:                                     # the check does not run: art_share is only recorded
        S["art_share"] = given["art_share"] if given["art_share"] is not None else \
            profiles.load(profile).get(MOD, "art_share", default=profiles.UNMEASURED)
        if profiles.is_unmeasured(S["art_share"]):
            S["art_share"] = "UNMEASURED"
    check_shares(S["noise_max_share"], S["twin_max_share"])
    _gate(f"GATE ksuggest settings (profile {profiles.load(profile).name}): "
          + ", ".join(f"{k}={S[k]} ({src[k]})" for k in need))
    if not artefact:
        _gate("ksuggest: artefact check UNMEASURED: no --artefact genes given; the `artefact` / `artefact_share` columns read "
              "UNMEASURED (the check did not run) and noise = tiny or incoherent")
    T, F = sweep_table(fits, artefact, S["tiny_share"], S["incoh"], S["art_share"] if artefact else None, log,
                       S["distinct_max"], S["match_cos_min"], S["coherence_neighbours"], profile)
    low_stab_tol, low_coh_tol, fine_stab_tol, fine_coh_tol = (S[k] for k in ("low_stab_tol", "low_coh_tol", "fine_stab_tol",
                                                                             "fine_coh_tol"))
    noise_max_share, distinct_max, twin_max_share = S["noise_max_share"], S["distinct_max"], S["twin_max_share"]
    tiny_share, incoh, art_share = S["tiny_share"], S["incoh"], S["art_share"]
    T = T.sort_values("k", kind="mergesort").reset_index(drop=True)
    k_low, T["low"] = suggest(T, "ari_mean", low_stab_tol, low_coh_tol, noise_max_share, twin_max_share)
    k_fine, T["fine"] = suggest(T, "matched_frac", fine_stab_tol, fine_coh_tol, noise_max_share)
    rules = dict(low=rule_text("ari_mean", low_stab_tol, low_coh_tol, noise_max_share, distinct_max, twin_max_share),
                 fine=rule_text("matched_frac", fine_stab_tol, fine_coh_tol, noise_max_share))
    stem = os.path.splitext(out)[0]
    Tw = T if artefact else T.assign(artefact="UNMEASURED")   # in memory NaN (not measured); in the files the word, never 0
    Tw.to_csv(out, sep="\t", index=False, float_format="%.4g")
    F.to_csv(f"{stem}_factors.tsv", sep="\t", index=False, float_format="%.4g")
    _dump(f"{stem}.json", dict(
        k_low=k_low, k_fine=k_fine, rules=rules, suggestion_only=True,
        settings=dict(low_stab_tol=low_stab_tol, low_coh_tol=low_coh_tol, fine_stab_tol=fine_stab_tol, fine_coh_tol=fine_coh_tol,
                      noise_max_share=noise_max_share, distinct_max=distinct_max, twin_max_share=twin_max_share,
                      tiny_share=tiny_share, incoh=incoh,
                      art_share=art_share, artefact=list(artefact), neighbours=S["coherence_neighbours"]),
        fits=[dict(k=k, seed=s, results=os.path.abspath(r), model=os.path.abspath(m)) for k, v in fits.items() for s, r, m in v],
        table=Tw.to_dict("records")))
    show = T[["k", "ari_mean", "matched_frac", "coherence", "max_cos", "twins", "noise", "noise_share", "low", "fine"]]
    log(show.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    log(f"K_low rule: {rules['low']} -> {k_low}")
    log(f"K_fine rule: {rules['fine']} -> {k_fine}")
    log("suggestion only: choose K_low and K_fine yourself and log the choice with these rules and tolerances")
    return k_low, k_fine, T


# ------------------------------------------------------------------ CLI ---------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(prog="ksuggest", description=__doc__.split("\n\n")[0])
    ap.add_argument("--sweep", required=True, help="manifest TSV: k, seed, results [, model]")
    ap.add_argument("--out", required=True, help="per-K table (TSV); <stem>_factors.tsv and <stem>.json beside it")
    ap.add_argument("--artefact", nargs="*", default=[], help="possible-artefact genes (every one must be a feature); none: "
                                                              "the artefact check is UNMEASURED")
    prof = " (default: the profile's ksuggest.%s; a flag wins over the profile)"
    ap.add_argument("--low-stab-tol", type=float, default=None, help="K_low: ari_mean within this of the best" + prof % "low_stab_tol")
    ap.add_argument("--low-coh-tol", type=float, default=None, help="K_low: coherence within this of the best" + prof % "low_coh_tol")
    ap.add_argument("--fine-stab-tol", type=float, default=None,
                    help="K_fine: matched_frac within this of the best" + prof % "fine_stab_tol")
    ap.add_argument("--fine-coh-tol", type=float, default=None,
                    help="K_fine: coherence within this of the best" + prof % "fine_coh_tol")
    ap.add_argument("--noise-max-share", type=float, default=None,
                    help="the walk stops at the first K whose noise layers / K exceed this" + prof % "noise_max_share")
    ap.add_argument("--distinct-max", type=float, default=None, help="cosine at or above which two factors are a "
                                                                     "look-alike (twin) pair" + prof % "distinct_max")
    ap.add_argument("--twin-max-share", type=float, default=None,
                    help="K_low: at most this many twin pairs per factor (twins / K)" + prof % "twin_max_share")
    ap.add_argument("--tiny-share", type=float, default=None, help="noise: argmax share below this" + prof % "tiny_share")
    ap.add_argument("--incoh", type=float, default=None, help="noise: own coherence below this" + prof % "incoh")
    ap.add_argument("--art-share", type=float, default=None,
                    help="noise: beta share on the artefact genes at or above this" + prof % "art_share")
    profiles.add_cli_arg(ap)
    a = ap.parse_args(argv)
    k_low, k_fine, _ = run(read_sweep(a.sweep), a.out, a.artefact, a.low_stab_tol, a.low_coh_tol, a.fine_stab_tol,
                           a.fine_coh_tol, a.noise_max_share, a.distinct_max, a.tiny_share, a.incoh, a.art_share,
                           a.twin_max_share, profile=a.profile)
    print(f"KSUGGEST_DONE k_low={k_low} k_fine={k_fine}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
