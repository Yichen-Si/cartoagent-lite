# Provenance: ported 2026-10-06 from earlier analysis code by the same author (not distributed).
#   Ported parts: the claim, the census core, the presence pass (artifact A, nomination, rung 2, rung 1, compose: frozen
#   v2 + Amendment 1, copied verbatim) and the home table. Amendment 23 item 1 behind a switch.
"""home_check — does a fine-tier unit (or coarse family) carry its own program's genes? The thin tier's home check
(Amendment 16).

Pipeline, one function per step (the CLI runs them in order):
  beds        a program's kept units (kind not satellite / background), pooled by program, claim the nearest target row
              within pitch / 2; a row claimed by two programs goes to the one with more claiming hexagons (ties: lower id).
              Targets are the peel rows (the registered A16-A22 path; they then join the hex rows at pitch / 4) or the hex
              rows directly. Coarse families (x, y, program) are claimed the same way. Beds T<f> (units) and CF<f> (families).
  census      streams the punkst hex token file (column 6 = "gene count" pairs) with the co-ordered results file (theta,
              matched by coordinate two-pointer at punkst_io.join_tol(pitch) = 0.01 on lattices >= 10 raw units; the topic
              columns must be the model's factor ids 0..K-1 in order) and the model (beta). Per bed: molecule counts per gene, theta x
              molecules mass (residency, enrichment -> theta_mass_beds.tsv), and the attributed mass ACC[bed, gene, factor]
              (each molecule split by theta_k x beta_norm[g, k]) -- computed in a second pass for the SCORED (bed, factor)
              columns only: every pair with factor mass under rule v1 (--attribution all), the nominated ones in the pre-v1
              census (--attribution nominated; the original kept all NB x G x K; e185 alone was 1.7 GB).
  verdicts    artifact A from beta (ownership, near tie, relevance-20 owned cores) -> nomination (residency >= 0.01 or
              enrichment >= 2, every program's own T<f> / CF<f> as "home", controls) -> rung 2 (core-gene comp / raw ratio
              bands at the areal floor 0.05 x (pitch_um / 18)^2 mol / hex) -> rung 1 (owned-mass fractions) -> compose
              (GENUINE / MIDDLE / INCONCLUSIVE / NOTPROG-BORROWED/-TAIL/-UNLOCALIZED / AMBIENT-DECLARED; the NOTPROG codes
              were ECHO-1/2/3 until 2026-10-22, cartoagent_lite.catalog.NOT_PROGRAM). Copied verbatim from the original presence pass.
  presence    (presence rule v1, the default; `presence_rule="v1"`) every (factor, bed) pair with factor mass in the bed is
              scored (nomination becomes the triage column nominated_by): core genes banded at the capped region line
              min(3x, max(1.5x, q95 fold of same-abundance-bin genes in the bed)), the vote, then the null (abundance-matched
              random cores, BH q < 0.05 over the pairs with factor mass in the bed -- Amendment 3; small cores of
              1-2 measurable genes: both must pass, kept only while the admitted pairs' expected chance share is <= 5 %),
              the rare-probe background re-band and the credit check (>= 50 % of
              the evidence genes' molecules attributed to the factor) -> presence_v1: program supported / genes only /
              no qualifying core evidence / unassessable (+ evidence_genes, small_core, v1_* columns). Ported from
              the original analysis (adopted 2026-10-23).
  home table  each program's own pair; kept = presence_v1 "program supported" (rule v1) and not on the caller's
              known-noise list; under `presence_rule="3x"` kept = GENUINE (the pre-v1 record).

The verdict codes above (GENUINE ... AMBIENT-DECLARED) are the pre-v1 record (fixed 3x line; no null, background or credit
check). They are still written in `verdict` beside presence_v1, never overwritten. GENUINE = the v1 vote at the 3x line only,
never "program supported". The 1 % / 2x nomination bars are triage, not a gate, under rule v1. `presence_rule="3x"` (CLI
--presence-rule 3x, with census --attribution nominated) replays the record exactly: nominated pairs only, no presence
columns, kept = GENUINE -- for identity runs against frozen outputs.

Inputs that were dataset constants in the original are files here (never constants): declared (ambient) factors,
known-noise factors, noise candidates, calibration controls, genes dropped from cores (E18.5 rRNA). Without controls the
verdicts are descriptive (STATUS.json says so).

Sections: a slide may carry several sections. The census keeps the gene, molecule and program references PER SECTION;
a bed's reference is its sections' references weighted by the bed's molecules (gene share, enrichment) or hexagons
(density) in each; the section count test (>= 20 molecules) uses the sections the bed touches. Residency stays
slide-wide (a program's mass over the slide). One section reproduces the no-section path exactly.

Amendment 23 item 1 (FROZEN 2026-10-06, user ruling "At least 1"; `specific=True`; off = the Amendment 21 / 22 verdicts, for
identity runs; the tissue_domains orchestrator turns it on by default): GENUINE needs >= spec_min (profile; pup 1) core gene in the rung-2
PASS band (the genes the verdict rests on; testable genes that fail do not support it) that is specific to the program by the
model's own fold change:
fc[g, k] = P(g | k) / P(g | not k) from beta, specific = within the program's top spec_rank (profile; pup 50) by fc. (The top 20 of
this ranking approximate CartoScope's TopGene_fc list on the pup model: the same 20 in the same order for 79 of 192
factors, the same set for 137. The model ranks genes at beta's pseudo-count floor, under one count in the program, that
CartoScope drops (44 of its lists are shorter than 20); on 48 low-mass programs (F123 and up) such genes take 1 to 49
of the 50 specific places, all 50 on the six empty ones (F186-F191). Excluding genes under one count before ranking
leaves the pup's 22 demotions unchanged, but it could matter on another slide; no ruling excludes them yet.
50, not 20: on the pup, 20 demotes programs on near
misses -- endothelial F46's Eng is 21st -- while F97's Polr2f, the case the rule is for, ranks 249th, so every cut from
23 to 248 decides F97 the same way.) Otherwise INCONCLUSIVE ("insufficient specific support"), never removal. No gene lists.
One, not the draft's two: on the pup A21 table one demotes 22 of 894 GENUINE rows (F97 x7, F105 x10, F48 x3, F17 x2), two
demotes 296, mostly beds with fewer than two testable genes at all. The table lists both the specific testable genes
(specific_testable) and the specific passing ones (specific_pass).

Amendment 24a (FROZEN 2026-10-06 before any run with it; `exact=True`, on by default and acting only with item 1; `exact=False`
= the Amendment 23 verdicts, for identity runs): a specific core gene in the NOT_MEASURED band (expected count under 5, or under
20 molecules in the bed's sections) also counts as specific PASS evidence for item 1 when, in the bed, it has at least
exact_nmin (profile; pup 10) molecules, a raw fold (the gene's molecules per hexagon in the bed over its sections' rate, the
rung-2 `xraw`) of at least exact_fold (pup 4) and a one-sided exact Poisson test of the observed count against the section-rate expectation
(the gene's per-hexagon rate in its sections x the bed's hexagons = count / raw fold, the frozen text's simulation; not
rung 2's share-based `exp`, which is smaller in beds with few molecules per hexagon) gives p < exact_alpha (pup 1e-6). Everything
else in rung 2 is unchanged (pass / fail weights, bands, PASS / FAIL / MIDDLE). Why: the A23 run demoted the pup's F48 T48
(preosteoclast), whose specific genes are in the bed and strongly enriched (Spi1 31x, n 67) but too rare for the expected >= 5
rule, so only less specific genes could pass. pair_verdicts.tsv adds specific_poisson (the genes admitted by the exact test,
listed apart from specific_pass; specific_poisson_p their p values in the same order); GENUINE needs len(specific_pass) +
len(specific_poisson) >= spec_min.

Removed from the original (not part of the home check): the pup's frozen 23-bed harness (class masks, lung strips,
grandfathered pairs, mask genes), the embryo kit-class beds and their reproduction asserts, the split-half ACC copy and
sweep_S (cross-bed module similarity), gene_bed_census.tsv.gz, pair_carriers / middle_queue / nomination-context /
calibration tables, the md5 harness gate. Hard-coded row counts, section totals and feature counts became checks
derived from the inputs.

Dataset profile (generalizable-gates sweep 2026-10-27): every number above (the 1 % / 2x bars, the 0.05 floor at 18 um, the
relevance-20 cores, the 3x / 1.4 bands, the v1 line 0.95 / 1.5 / 3, alpha, credit, the A23 / A24a constants, rho 0.90, the
coordinate units) is the pup's value of a key in data/profiles/<dataset>/home_check.json, read with --profile NAME|PATH
(pup_xenium5k reproduces the pre-sweep outputs byte for byte). No profile = refusal naming the missing key. The verdict step
also writes gates_used.json: each value used, its provenance class, and what each gate removed.

Usage:
  python -m cartoagent_lite.home_check beds --profile pup_xenium5k --units thin_units.tsv --assignments thin_assignments.tsv.gz \\
      --rows peel_rows.npz --pitch-um 18 [--units-per-um 1] [--families coarse_family.tsv.gz] --out thin_beds.npz
  python -m cartoagent_lite.home_check census --profile pup_xenium5k --hex hex_18.txt --theta x.results.tsv --beta x.model.tsv \\
      --features f.tsv --pitch-um 18 --thin-beds thin_beds.npz [--peel-rows rows.npz --peel-beds beds.tsv] [--controls c.tsv] --out DIR
  python -m cartoagent_lite.home_check verdicts --profile pup_xenium5k --npz DIR/census.npz --theta-mass DIR/theta_mass_beds.tsv \\
      --beta x.model.tsv --pitch-um 18 [--declared d.tsv --known-noise n.tsv --controls c.tsv] [--units thin_units.tsv] \\
      [--a23-specific [--no-a24-exact]] [--presence-rule v1|3x] --out DIR
  (census --attribution all|nominated: rule v1 needs the attribution of every scored pair, the default "all"; "nominated" is
  the pre-v1 census, for --presence-rule 3x. "all" grows the census's memory and time with the number of pairs: re-pilot it.)
"""
import argparse
import json
import os
import sys
import time

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.special import gammainc

from cartoagent_lite import profiles
from cartoagent_lite.catalog import NOT_PROGRAM
from cartoagent_lite.punkst_io import JOIN_TOL, co_ordered, join_tol, kdtree_join

# ---- Declared dataset profile (generalizable-gates sweep 2026-10-27, user ruling "profile, not default") ----------------------
# Every threshold, floor, bar and rank the home check gates on is a key of the dataset's profile fragment
# data/profiles/<dataset>/home_check.json, with its provenance (docs/profiles.md); the pup's values (pup_xenium5k) are the
# constants this module carried before, verbatim. With no profile every value the step needs refuses (profiles.ProfileRequired,
# naming home_check.<key>); there is no pup default. The home check reads no gene name, gene list or regex (drop genes,
# declared / known-noise factors and controls are input files), so it has no UNMEASURED detector. Keys by step:
GATES_BEDS = ("units_per_um",)                     # only when the caller gives no units_per_um (the CLI flag wins)
GATES_CENSUS = ("res_bar", "enr_bar", "untheta_mass_max")
GATES_ARTIFACT = ("lam", "near_tie", "core_top_n", "shadow_top_n")
GATES_V1 = ("v1_nbin", "v1_q", "v1_lo", "v1_cap", "v1_alpha", "v1_credit", "v1_chance", "v1_rare_rate", "floor_mol_per_hex",
            "record_pass_line", "fail_fold")
GATES_VERDICTS = GATES_CENSUS[:2] + GATES_ARTIFACT + GATES_V1 + (
    "floor_ref_pitch_um", "not_measured_min_section_count", "not_measured_min_expected", "rung2_fail_pass_max",
    "single_gene_core_w", "rung1_c1", "rung1_c5", "rung1_fail_max", "rung1_carriers_max", "spec_rank", "spec_min",
    "exact_nmin", "exact_fold", "exact_alpha", "rho_min", "theta_cover_min", "calibration_pos_min",
    "bg_rare_q", "bg_own", "bg_fold", "bg_min")
GATES_ALL = tuple(dict.fromkeys(GATES_BEDS + GATES_CENSUS + GATES_VERDICTS
                                + ("pool_band", "pool_min_size_mult", "region_composition_enr_min")))
MODULE = "home_check"


class Gates(dict):
    """The home check's declared values, read once from a profile (attribute access; `profile` the Profile they came from)."""

    def __getattr__(self, key):
        try:
            return self[key]
        except KeyError:
            raise AttributeError(key) from None


def gates(profile, keys=GATES_ALL):
    """Read `keys` of home_check from `profile` (a name, a path, a Profile, None = no profile, or a Gates passed through) at
    once: a missing key raises profiles.ProfileRequired before any work (docs/profiles.md rule 3)."""
    if isinstance(profile, Gates):
        missing = [k for k in keys if k not in profile]
        if not missing:
            return profile
        prof = profile["profile"]                      # re-read the union from the same Profile (a missing key refuses)
        g = Gates({k: prof.get(MODULE, k) for k in dict.fromkeys(tuple(k for k in profile if k != "profile") + tuple(keys))})
        g["profile"] = prof
        return g
    prof = profiles.load(profile)
    g = Gates({k: prof.get(MODULE, k) for k in keys})
    g["profile"] = prof
    return g


def gate_log(g, key, what):
    """One stderr line per gate (docs/profiles.md: removal reported in a log, never in an existing output)."""
    prof = g["profile"]
    cls = profiles.provenance_class(prof.provenance(MODULE, key)) if prof.has(MODULE, key) else "?"
    print(f"GATE {MODULE}.{key}={g[key]!r} ({cls}; profile {prof.name}) {what}", file=sys.stderr)


FAILBAND = set(NOT_PROGRAM.values())
TESTABLE = ("pass", "fail", "scatter-fail", "middle")
# A23 item 1 / A24a (spec_*, exact_* profile keys) are not part of presence rule v1 (null + background + credit); whether they stay
# as an extra check on "program supported" awaits a ruling. They act on the record `verdict` only. Do not read an A23-demoted
# INCONCLUSIVE as v1 "unassessable".
SPEC_BANDS = ("pass",)           # Amendment 23 item 1's definition (not a threshold): GENUINE must REST on specific core genes in the pass band
EXACT_BANDS = ("NOT_MEASURED",)  # Amendment 24a's definition: the band whose specific genes the exact test may admit as specific PASS evidence
# The rho integrity check: callers switch it on with rho_min=RHO_MIN (the bar is the profile's home_check.rho_min) or off with
# None (report only, a projected theta). The name is kept for callers written before the sweep; it holds no number.
RHO_MIN = "profile"
# presence rule v1 (adopted 2026-10-23): its bars are profile keys (v1_*). Kept in code: the labels, and the
# null's Monte-Carlo resolution and seeds, which are not gates (they set the p floor 1 / (n + 1) and the draws of the run of record,
# the original analysis) -- a profile does not change them.
PRESENCE_RULES = ("v1", "3x")    # v1 = presence rule v1 (default); 3x = the pre-v1 record replayed exactly (identity runs)
PRESENCE = ("unassessable", "program supported", "genes only", "no qualifying core evidence")   # ONE canonical string per label
V1_N, V1_N2, V1_CH, V1_SEED = 1000, 100_000, 10_000, 20261023   # null draws; redrawn at N2 (in CH chunks) when a pass hits the p floor
V1_NCHANCE, V1_CHANCE_K = 10_000, 7919                      # small-core chance draws and seed stride
V1_BAND = {0: "NOT_MEASURED", 1: "pass", 2: "fail", 3: "scatter-fail", 4: "middle"}
# Majority boundaries stay in code (a mathematical constraint, docs/generalizable_gates.md principle 3): the rung-2 / v1 vote
# PASS = pass weight > 0.5 and > fail weight, rung-2 FAIL needs fail weight > 0.5, rung-1 PASS = every owned fraction >= 0.5.
# Geometry stays in code: a unit claims a row within pitch / 2 (half the lattice), peel rows join hex rows within pitch / 4.


# ------------------------------------------------------------------------------ 1 beds (the original claim)
def claim(uxy, uprog, pxy, pitch):
    """Each (x, y, program) claims its nearest target row within pitch / 2; per row the program with the most claims
    wins (ties: lower id). Returns (program per target row, -1 = none; share of inputs on a row; rows claimed)."""
    d, i = cKDTree(pxy).query(uxy)
    ok = d <= pitch / 2
    c = pd.DataFrame({"row": i[ok], "prog": uprog[ok]}).value_counts().reset_index(name="n")
    c = c.sort_values(["row", "n", "prog"], ascending=[True, False, True]).drop_duplicates("row")
    prog = np.full(len(pxy), -1, np.int64)
    prog[c.row.to_numpy()] = c.prog.to_numpy()
    return prog, float(ok.mean()), int(len(c))


def thin_beds(units, assignments, pxy, pitch, families=None, large=None):
    """units: thin_units.tsv (unit, program, size, kind); assignments: thin_assignments (x, y, unit); families: coarse
    family rows (x, y, program). Returns {"prog": ..., ["cfam": ...]} over the target rows pxy."""
    kept = units[~units.kind.isin(["satellite", "background"])]
    a = assignments[assignments.unit.isin(kept.unit)]
    uprog = a.unit.map(kept.set_index("unit").program).to_numpy(np.int64)
    prog, share, n = claim(a[["x", "y"]].to_numpy(float), uprog, pxy, pitch)
    print(f"kept units {len(kept):,} of {len(units):,} ({kept['size'].sum():,} hex); pitch {pitch:.2f}; "
          f"unit hexagons on a row within pitch/2 {share:.4f}; rows claimed {n:,}; programs {len(np.unique(prog[prog >= 0]))}")
    out = dict(prog=prog)
    if families is not None:
        cfam, fshare, fn = claim(families[["x", "y"]].to_numpy(float), families.program.to_numpy(np.int64), pxy, pitch)
        print(f"coarse families: {len(families):,} hex on a row within pitch/2 {fshare:.4f}; rows claimed {fn:,}; "
              f"programs {len(np.unique(cfam[cfam >= 0]))}")
        out["cfam"] = cfam
    if large is not None:                        # large program domains (x, y, program, rescued): L<f> beds + the rescued flag per row
        lxy = large[["x", "y"]].to_numpy(float)
        lfam, lshare, ln = claim(lxy, large.program.to_numpy(np.int64), pxy, pitch)
        out["lfam"] = lfam
        out["lres"] = claim(lxy, large.rescued.astype(np.int64).to_numpy(), pxy, pitch)[0]
        print(f"large program domains: {len(large):,} hex on a row within pitch/2 {lshare:.4f}; rows claimed {ln:,}; "
              f"programs {len(np.unique(lfam[lfam >= 0]))}")
    return out


# ------------------------------------------------------------------------------ 2 hex rows and bed masks
def hex_xy(path):
    """x, y of every hex-file row (columns 2-3 of the punkst hex file)."""
    xs, ys = [], []
    with open(path) as fh:
        for line in fh:
            a = line.find("\t")
            b_ = line.find("\t", a + 1)
            c_ = line.find("\t", b_ + 1)
            xs.append(float(line[a + 1:b_]))
            ys.append(float(line[b_ + 1:c_]))
    return np.column_stack([np.array(xs), np.array(ys)]) if xs else np.zeros((0, 2))


def join_rows(hxy, rxy, tol):
    """Nearest hex row within tol for every row (cartoagent_lite.punkst_io.kdtree_join: peel rows store float32 coordinates, so rounded-key
    joins drop ~1-2 %). Two rows may not claim one hex row."""
    rxy = np.asarray(rxy, np.float64)
    ii, ok, dd = kdtree_join(hxy[:, 0], hxy[:, 1], rxy[:, 0], rxy[:, 1], tol)
    print(f"rows joined {int(ok.sum()):,}/{len(rxy):,}; max offset {dd[ok].max() if ok.any() else 0:.4f}")
    return ii, ok


def _on_hex(n_hex, ii, ok, lab):
    out = np.full(n_hex, -9, np.int64)
    out[ii[ok]] = lab[ok]
    return out


def bed_masks(n_hex, ii, ok, peel_bed=None, peel_ids=(), names=None, prog=None, cfam=None, lfam=None):
    """Beds as (name, mask over hex rows), in census order: peel beds P<b> (peel_ids order; `names` renames ids), then
    T<f> (thin beds), CF<f> (coarse families) and L<f> (large program domains) in program order. Every row of a peel bed must land on a hex row."""
    names = names or {}
    beds = []
    if peel_bed is not None:
        rowbed = _on_hex(n_hex, ii, ok, peel_bed)
        for b in peel_ids:
            want, got = int((peel_bed == b).sum()), int((rowbed == b).sum())
            assert got == want, f"peel bed {b}: {got} of {want} rows joined"
        beds += [(names.get(b, f"P{b}"), rowbed == b) for b in peel_ids]
    for lab, pre in ((prog, "T"), (cfam, "CF"), (lfam, "L")):
        if lab is None:
            continue
        row = _on_hex(n_hex, ii, ok, lab)
        progs = sorted(int(v) for v in np.unique(lab[lab >= 0]))
        for f in progs:
            assert int((row == f).sum()) == int((lab[ok] == f).sum()), f"bed {pre}{f} join"
        beds += [(f"{pre}{f}", row == f) for f in progs]
    return beds


def stable_peel_beds(beds_tsv):
    """Stable peel bed ids in beds.tsv order (bed >= 0, stable == 1, n_hex > 0)."""
    bt = pd.read_csv(beds_tsv, sep="\t")
    return [int(b) for b in bt.bed[(bt.bed >= 0) & (bt.stable == 1) & (bt.n_hex > 0)]]


# ------------------------------------------------------------------------------ 3 census
def _scatter(acc_b, rows, vals):
    """acc_b[rows] += vals, duplicates in rows summed (O(tokens x K))."""
    u, inv = np.unique(rows, return_inverse=True)
    n = len(rows)
    M = csr_matrix((np.ones(n), (inv, np.arange(n))), shape=(len(u), n))
    acc_b[u] += M @ vals


def _stream(hex_path, theta_path, K, chunk, stats, tol=JOIN_TOL):
    """Chunks (h0, TH [H, K] float64, hl, gg, cc) of the hex file with its theta rows (cartoagent_lite.punkst_io.co_ordered: hex row i
    takes the next results row when both coordinates agree within tol (join_tol(pitch): 0.01 on every lattice >= 10 raw units);
    results files drop a few units: those rows get theta 0; a results row left over, or matching two hex rows, stops). The caller
    has checked theta's topic columns against the model's (_read_model). Fills stats (n_rows, n_nomatch, nomatch_mol, leftover)."""
    n_rows = n_nomatch = 0
    nomatch_mol = 0.0
    th_rows, hl_l, tok_l = [], [], []
    chunk0 = 0

    def emit():
        toks = np.concatenate(tok_l) if tok_l else np.zeros((0, 2), np.int64)
        return (chunk0, np.asarray(th_rows, np.float64), np.concatenate(hl_l), toks[:, 0], toks[:, 1].astype(np.float64))

    for i, tk, th in co_ordered(hex_path, theta_path, tol=tol):
        if th is None:                           # unit dropped by the results file
            th = ["0"] * K
            n_nomatch += 1
            nomatch_mol += float(tk[:, 1].sum())
        else:
            th = th[:K]
        loc = len(th_rows)
        th_rows.append(th)
        hl_l.append(np.full(len(tk), loc, np.int64))
        tok_l.append(tk)
        n_rows += 1
        if len(th_rows) >= chunk:
            yield emit()
            chunk0 = i + 1
            th_rows, hl_l, tok_l = [], [], []
    if th_rows:
        yield emit()
    stats.update(n_rows=n_rows, n_nomatch=n_nomatch, nomatch_mol=nomatch_mol, leftover=False)   # co_ordered refuses a left-over row


def check_factor_columns(model_cols, theta_path=None, n_census=None):
    """Refuse (ValueError) unless the model's program columns are the factor ids 0..K-1 in order and, when given, the theta file's
    topic columns (results.tsv: `#random_key x y` then one column per topic) are the same ids in the same order and the census
    holds K programs. Every step indexes programs by position and reports the position as the factor id, so a reordered,
    truncated or extra column would move mass between factors silently (review of cartoagent-lite PR #36, finding 6)."""
    mc = [str(c).strip() for c in model_cols]
    want = [str(k) for k in range(len(mc))]
    if not mc or mc != want:
        raise ValueError(f"model: program columns must be the factor ids 0..K-1 in order, got {mc[:4]}... ({len(mc)} columns)")
    if theta_path is not None:
        with open(theta_path) as fh:
            tc = [t.strip() for t in fh.readline().rstrip("\n").split("\t")[3:]]
        if tc != mc:
            bad = next((i for i, (a, b) in enumerate(zip(tc, mc)) if a != b), min(len(tc), len(mc)))
            raise ValueError(f"{theta_path}: topic columns {len(tc)} ({tc[:4]}...) are not the model's {len(mc)} factor ids in "
                             f"order (first difference at column {bad}): theta and model are from different fits")
    if n_census is not None and int(n_census) != len(mc):
        raise ValueError(f"census holds {int(n_census)} programs, the model {len(mc)}: census and model are from different fits")


def _read_model(beta_path, feat_path, theta_path=None):
    beta = pd.read_csv(beta_path, sep="\t", index_col=0)
    check_factor_columns(beta.columns, theta_path)
    genes = beta.index.to_numpy()
    B = beta.to_numpy(np.float64)
    featnames = [l.split("\t", 1)[0] for l in open(feat_path) if not l.startswith("#")]
    gidx = {g: i for i, g in enumerate(genes)}
    brow = np.array([gidx.get(n, -1) for n in featnames], np.int64)
    print(f"beta genes {len(genes):,} x {B.shape[1]} programs; hex features {len(featnames):,}; features with a beta row "
          f"{int((brow >= 0).sum()):,}")
    assert (brow >= 0).any(), "no hex feature has a beta row"
    return genes, B, featnames, brow


def census_mass(hex_path, theta_path, beta_path, feat_path, beds, sections=None, chunk=250, tol=JOIN_TOL, profile=None):
    """Pass 1: per-bed gene counts, molecules, theta mass; per-section references. beds = [(name, bool mask over hex
    rows)]; sections = section id 0..S-1 per hex row (None = one section); tol = the hex / theta join tolerance (raw units).
    profile: the dataset profile (home_check.untheta_mass_max, the refusal bar for molecules without a theta row)."""
    g = gates(profile, ("untheta_mass_max",))
    t0 = time.time()
    genes, B, featnames, brow = _read_model(beta_path, feat_path, theta_path)
    G, K = B.shape
    F = len(featnames)
    NB = len(beds)
    MEMB = np.column_stack([m for _, m in beds])
    n_hex = len(MEMB)
    sec = np.zeros(n_hex, np.int64) if sections is None else np.asarray(sections, np.int64)
    assert len(sec) == n_hex and sec.min() >= 0, "sections: one id >= 0 per hex row"
    S = int(sec.max()) + 1
    BEDGENE = np.zeros((NB, F))
    SECT_GENE = np.zeros((S, F))
    BED_MASS = np.zeros((NB, K))
    SECT_MASS = np.zeros((S, K))
    BEDTOT = np.zeros(NB)
    BEDTOT_S = np.zeros((NB, S))
    SECT_TOT = np.zeros(S)
    stats = {}
    for h0, TH, hl, gg, cc in _stream(hex_path, theta_path, K, chunk, stats, tol):
        assert h0 + len(TH) <= n_hex, "more hex rows than bed-mask rows"
        assert not len(gg) or gg.max() < F, "token feature index beyond the features file"
        H = len(TH)
        s = TH.sum(1, keepdims=True)
        TH = np.divide(TH, s, out=np.zeros_like(TH), where=s > 0)
        tot = np.bincount(hl, weights=cc, minlength=H)
        sh = sec[h0:h0 + H]
        st = sh[hl]
        for q in range(S):
            tq = st == q
            SECT_GENE[q] += np.bincount(gg[tq], weights=cc[tq], minlength=F)
            SECT_TOT[q] += cc[tq].sum()
        THm = TH * tot[:, None]
        for q in range(S):
            SECT_MASS[q] += THm[sh == q].sum(0)
        mb = MEMB[h0:h0 + H]
        mbf = mb.astype(np.float64)
        BED_MASS[:] += mbf.T @ THm
        BEDTOT[:] += mbf.T @ tot
        for q in range(S):
            BEDTOT_S[:, q] += mbf.T @ (tot * (sh == q))
        for b in range(NB):                      # gene counts: ALL tokens
            t = mb[hl, b]
            if t.any():
                BEDGENE[b] += np.bincount(gg[t], weights=cc[t], minlength=F)
    n_rows = stats["n_rows"]
    tot_all = float(SECT_TOT.sum())
    print(f"streamed {n_rows:,} hexagons in {time.time()-t0:,.0f}s; slide total {tot_all:,.0f}; hex rows without a "
          f"theta row {stats['n_nomatch']:,} ({stats['nomatch_mol']:,.0f} molecules = "
          f"{100*stats['nomatch_mol']/max(tot_all,1):.4f}%); sections {S}")
    assert n_rows == n_hex, f"hex file has {n_rows:,} rows, bed masks {n_hex:,}"
    assert not stats["leftover"], "theta rows left over: the two files are not co-ordered"
    gate_log(g, "untheta_mass_max", f"refuses above it: {stats['nomatch_mol']:,.0f} of {tot_all:,.0f} molecules have no theta row")
    assert stats["nomatch_mol"] <= g.untheta_mass_max * tot_all, \
        f"more than {100 * g.untheta_mass_max:g}% of mass has no theta (home_check.untheta_mass_max)"
    nhex = np.array([int(m[:n_rows].sum()) for _, m in beds], np.float64)
    nhex_s = np.array([np.bincount(sec[m], minlength=S) for _, m in beds], np.float64).reshape(NB, S)
    return dict(genes=genes, features=np.array(featnames), beds=[n for n, _ in beds], bedgene=BEDGENE,
                sect_gene=SECT_GENE, bed_mass=BED_MASS, sect_mass=SECT_MASS, bedtot=BEDTOT, bedtot_s=BEDTOT_S,
                sect_tot=SECT_TOT, nhex=nhex, nhex_s=nhex_s, n_rows=np.bincount(sec, minlength=S).astype(np.float64),
                n_nomatch=stats["n_nomatch"], nomatch_mol=stats["nomatch_mol"])


def theta_mass_table(c, reference="section"):
    """factor x bed mass, residency (bed mass / slide program mass), enrichment (bed program share over its sections'
    reference share, molecule-weighted). reference "remainder": over its sections MINUS the bed itself (pooled over the
    bed's sections), so a bed that fills most of a small section is not compared mostly with itself."""
    bm, sm, bt, st = c["bed_mass"], c["sect_mass"], c["bedtot"], c["sect_tot"]
    S = len(st)
    smass = sm.sum(0)
    if reference == "remainder":
        inS = c["nhex_s"] > 0                                      # (B, S) the bed's sections
        with np.errstate(divide="ignore", invalid="ignore"):
            kref = (inS @ sm - bm) / (inS @ st - bt)[:, None]
    elif S == 1:
        kref = np.broadcast_to(sm[0] / st[0], bm.shape)
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            kref = (c["bedtot_s"] @ (sm / st[:, None])) / bt[:, None]
    rows = []
    for b, name in enumerate(c["beds"]):
        for k in range(bm.shape[1]):
            m = bm[b, k]
            res = m / smass[k] if smass[k] > 0 else np.nan
            enr = (m / bt[b]) / kref[b, k] if bt[b] > 0 and kref[b, k] > 0 else np.nan
            rows.append((k, name, m, res, enr))
    return pd.DataFrame(rows, columns=["factor", "bed", "mass", "residency", "enrichment"])


def census_attribution(hex_path, theta_path, beta_path, feat_path, beds, pairs, chunk=250, tol=JOIN_TOL):
    """Pass 2: ACC[bed, :, k] for the given (k, bed name) pairs only (census: every scored pair under rule v1, the nominated
    ones under the pre-v1 census) -> {(bed index, k): float32 (G,)}.
    Per molecule: responsibility theta_k x beta_norm[g, k] over all K, normalised, times its count."""
    genes, B, featnames, brow = _read_model(beta_path, feat_path, theta_path)
    G, K = B.shape
    Bn32 = (B / np.maximum(B.sum(0, keepdims=True), 1e-300)).astype(np.float32)
    bi = {n: i for i, (n, _) in enumerate(beds)}
    cols = {}
    for k, bed in pairs:
        cols.setdefault(bi[bed], []).append(int(k))
    cols = {b: sorted(set(ks)) for b, ks in cols.items()}
    acc = {b: np.zeros((G, len(ks))) for b, ks in cols.items()}
    bl = sorted(cols)
    MEMB = np.column_stack([beds[b][1] for b in bl]) if bl else np.zeros((len(beds[0][1]), 0), bool)
    any_bed = MEMB.any(1)
    stats = {}
    for h0, TH, hl, gg, cc in _stream(hex_path, theta_path, K, chunk, stats, tol):
        H = len(TH)
        s = TH.sum(1, keepdims=True)
        TH = np.divide(TH, s, out=np.zeros_like(TH), where=s > 0)
        mb = MEMB[h0:h0 + H]
        br = brow[gg]                            # attribution: beta-mapped, in a nominated bed
        sel = any_bed[h0:h0 + H][hl] & (br >= 0)
        if not sel.any():
            continue
        hl, br, cc = hl[sel], br[sel], cc[sel]
        num = TH[hl].astype(np.float32) * Bn32[br]
        den = num.sum(1)
        ok = den > 0
        resp = np.zeros_like(num)
        resp[ok] = num[ok] * (cc[ok] / den[ok])[:, None].astype(np.float32)
        resp = resp.astype(np.float64)
        for j, b in enumerate(bl):
            t = mb[hl, j]
            if not t.any():
                continue
            _scatter(acc[b], br[t], resp[t][:, cols[b]])
    out = {}
    for b in bl:
        for j, k in enumerate(cols[b]):
            out[(b, k)] = acc[b][:, j].astype(np.float32)
    return out


def write_census(path, c, acc):
    keys = sorted(acc)
    np.savez_compressed(
        path, acc=np.array([acc[p] for p in keys], np.float32).reshape(len(keys), len(c["genes"])),
        acc_pairs=np.array(keys, np.int64).reshape(len(keys), 2),
        bed_mass=c["bed_mass"], sect_mass=c["sect_mass"], bedtot=c["bedtot"], bedtot_s=c["bedtot_s"],
        sect_tot=c["sect_tot"], nhex=c["nhex"], nhex_s=c["nhex_s"], n_rows=c["n_rows"],
        bedgene=c["bedgene"], sect_gene=c["sect_gene"],
        genes=c["genes"].astype("U"), beds=np.array(c["beds"], "U"), features=np.array(c["features"], "U"))


def load_census(path):
    """The port's census.npz, or the original's attribution_full.npz (full ACC (NB, G, K), one section)."""
    z = np.load(path)
    c = {k: z[k] for k in z.files}
    c["beds"] = list(c["beds"])
    c["genes"] = list(c["genes"])
    c["features"] = list(c["features"])
    if c["sect_gene"].ndim == 1:                 # original: one section
        c["sect_gene"] = c["sect_gene"][None, :]
        c["sect_mass"] = c["sect_mass"][None, :]
        c["bedtot_s"] = c["bedtot"][:, None]
        c["nhex_s"] = c["nhex"][:, None]
    if "acc_pairs" in c:
        c["acc"] = {(int(b), int(k)): c["acc"][i] for i, (b, k) in enumerate(c["acc_pairs"])}
    return c


ATTRIBUTIONS = ("all", "nominated")


def scored_pairs(bed_mass, beds, nominated):
    """Presence rule v1's pair set: every (k, bed) with factor mass in the bed, plus the nominated ones (home, controls) ->
    {(k, bed): nominated_by ("" when only scored)}."""
    out = {(k, bed): "" for b, bed in enumerate(beds) for k in np.flatnonzero(np.asarray(bed_mass)[b] > 0).tolist()}
    out.update(nominated)
    return out


def census(hex_path, theta_path, beta_path, feat_path, beds, out_dir, controls=(), sections=None, chunk=250, tol=JOIN_TOL,
           attribution="all", profile=None):
    """Both passes; writes theta_mass_beds.tsv and census.npz. The nomination is read back from the written table
    (%.6g), as the verdict step reads it. attribution "all" (presence rule v1): ACC for every pair with factor mass in the bed
    plus the nominated ones (v1 scores all pairs and its credit check reads ACC); "nominated": the pre-v1 census (nominated
    pairs only, for --presence-rule 3x). profile: the dataset profile (home_check.res_bar / enr_bar / untheta_mass_max)."""
    assert attribution in ATTRIBUTIONS, attribution
    g = gates(profile, GATES_CENSUS)
    os.makedirs(out_dir, exist_ok=True)
    c = census_mass(hex_path, theta_path, beta_path, feat_path, beds, sections, chunk, tol, profile=g)
    tm_path = os.path.join(out_dir, "theta_mass_beds.tsv")
    theta_mass_table(c).to_csv(tm_path, sep="\t", index=False, float_format="%.6g")
    tm = pd.read_csv(tm_path, sep="\t")
    pairs, _, _ = nominate(tm, c["beds"], controls, profile=g)
    if attribution == "all":
        n_nom = len(pairs)
        pairs = scored_pairs(c["bed_mass"], c["beds"], pairs)
        print(f"scored pairs {len(pairs):,} (factor mass in the bed; {n_nom:,} nominated; of {len(tm):,} factor x bed); attribution pass")
    else:
        print(f"nominated pairs {len(pairs):,} (of {len(tm):,} factor x bed); attribution pass")
    acc = census_attribution(hex_path, theta_path, beta_path, feat_path, beds, pairs, chunk, tol)
    write_census(os.path.join(out_dir, "census.npz"), c, acc)
    return c, acc


# ------------------------------------------------------------------------------ 4 verdicts (the original presence pass)
def artifact_a(Bm, genes, drop=(), profile=None):
    """Ownership, near tie, relevance-N owned cores and sibling shadows from beta alone (profile: home_check.lam, near_tie,
    core_top_n, shadow_top_n)."""
    gt = gates(profile, GATES_ARTIFACT)
    G, K = Bm.shape
    Bnm = Bm / np.maximum(Bm.sum(0, keepdims=True), 1e-300)     # recipe share P(g|k)
    Own = Bm / np.maximum(Bm.sum(1, keepdims=True), 1e-300)     # ownership
    Pg = np.maximum(Bm.sum(1) / Bm.sum(), 1e-300)
    relm = gt.lam * np.log(np.maximum(Bnm, 1e-300)) \
        + (1 - gt.lam) * np.log(np.maximum(Bnm, 1e-300) / Pg[:, None])
    order = np.argsort(Own, axis=1)
    owner = order[:, -1]
    rank2 = order[:, -2]
    ar = np.arange(G)
    own_share = Own[ar, owner]
    own2 = Own[ar, rank2]
    near_tie = own_share < gt.near_tie * own2
    # the frozen pass read own_share back from beta_ownership.tsv (%.6g); keep that precision
    own_share = np.array([float(f"{x:.6g}") for x in own_share])
    rel20 = {k: list(np.argsort(relm[:, k])[::-1][:gt.core_top_n]) for k in range(K)}
    drop = set(drop)
    core_of = {k: [genes[g] for g in rel20[k] if owner[g] == k and genes[g] not in drop]
               for k in range(K)}
    owner_cc = Own.argmax(1)                                    # the original core-census form
    shadow = {}
    ns = gt.shadow_top_n
    for k in range(K):
        top10 = np.argsort(Bnm[:, k])[::-1][:ns]
        b10 = owner_cc[top10] != k
        if b10.sum() == ns:
            cred, cnt = np.unique(owner_cc[top10][b10], return_counts=True)
            shadow[k] = int(cred[cnt.argmax()])
    return dict(Bnm=Bnm, Own=Own, owner=owner, rank2=rank2, near_tie=near_tie, own_share=own_share,
                fmass=Bm.sum(0) / Bm.sum(), rel20=rel20, core_of=core_of, shadow=shadow)


def specificity(Bm, rank=None, profile=None):
    """Amendment 23: (G, K) bool, gene within program k's top `rank` by fold change P(g|k) / P(g|not k) from beta. rank None =
    the profile's home_check.spec_rank."""
    if rank is None:
        rank = gates(profile, ("spec_rank",)).spec_rank
    ck, cg, tot = Bm.sum(0), Bm.sum(1), Bm.sum()
    rest = (cg[:, None] - Bm) / np.maximum(tot - ck, 1e-300)[None, :]
    fc = (Bm / np.maximum(ck, 1e-300)[None, :]) / np.maximum(rest, 1e-300)
    o = np.argsort(-fc, axis=0, kind="stable")
    spec = np.zeros(Bm.shape, bool)
    spec[o[:rank], np.arange(Bm.shape[1])[None, :]] = True
    return spec


def poisson_upper(n, mu):
    """P(X >= n) for X ~ Poisson(mu): the regularized lower incomplete gamma P(n, mu) (scipy.special.gammainc), evaluated
    directly (not as 1 - cdf), so tails far below 1e-16 keep their relative accuracy. n <= 0 -> 1."""
    n = int(n)
    if n <= 0:
        return 1.0
    return float(gammainc(n, max(float(mu), 0.0)))


def exact_rare(st, profile=None):
    """Amendment 24a on one gene's rung-2 stats st = (count, mol / hex, comp, raw, expected, section count): (admitted, p).
    Admitted when count >= exact_nmin, raw >= exact_fold and P(X >= count | Poisson(mu)) < exact_alpha (profile keys), mu the
    section-rate expectation count / raw (= the gene's per-hexagon section rate x the bed's hexagons; the frozen 24a text's
    "section-rate expectation", simulated as n / raw fold), not the share-based `expected` in st. The bed count is a sum of
    integer molecule counts."""
    g = gates(profile, ("exact_nmin", "exact_fold", "exact_alpha"))
    if st is None:
        return False, np.nan
    cnt, _, _, raw, _, _ = st
    n = int(round(float(cnt)))
    if n < g.exact_nmin or not raw >= g.exact_fold:
        return False, np.nan
    p = poisson_upper(n, float(cnt) / raw)
    return bool(p < g.exact_alpha), p


def nominate(tm, beds, controls=(), profile=None):
    """(k, bed) -> why: residency >= res_bar or enrichment >= enr_bar (profile keys) over all beds; a program's own T<f> /
    CF<f> as home; controls (factor, bed, role pos|neg). Returns (pairs, positive controls, negative controls)."""
    g = gates(profile, ("res_bar", "enr_bar"))
    known_good = [(int(k), b) for k, b, r in controls if r == "pos"]
    known_bad = [(int(k), b) for k, b, r in controls if r == "neg"]
    known_bad = [pr for pr in known_bad if pr not in known_good]
    for _, b in known_good + known_bad:
        assert b in beds, f"control bed {b} is not a census bed"
    pairs = {}
    sub = tm[tm.bed.isin(list(beds))]
    for (k, bed), r in sub.set_index(["factor", "bed"]).iterrows():
        if r.residency >= g.res_bar or r.enrichment >= g.enr_bar:
            why = []
            if r.residency >= g.res_bar:
                why.append("residency")
            if r.enrichment >= g.enr_bar:
                why.append("enrichment")
            pairs[(k, bed)] = "+".join(why)
    gate_log(g, "res_bar", f"with enr_bar={g.enr_bar!r}: {len(pairs):,} of {len(sub):,} factor x bed pairs reach a triage bar "
                           f"(the pre-v1 record scores only these; rule v1 scores every pair with factor mass)")
    for bed in beds:                               # thin-tier home check: a program's own pooled units are always tested
        if bed.startswith("T") and bed[1:].isdigit():
            pairs.setdefault((int(bed[1:]), bed), "home")
        elif bed.startswith("CF") and bed[2:].isdigit():   # Amendment 18: a coarse family's own program
            pairs.setdefault((int(bed[2:]), bed), "home")
        elif bed.startswith("L") and bed[1:].isdigit():     # a large program domain's own program
            pairs.setdefault((int(bed[1:]), bed), "home")
    for k, bed in known_good + known_bad:
        pairs.setdefault((k, bed), "control")
    return pairs, known_good, known_bad


# ------------------------------------------------------------------------------ 4b presence rule v1 (the original null and scoring)
def abundance_bins(total, nbin=None, profile=None):
    """v1_nbin (profile; the pup's 20) equal-count bins of the panel by slide-wide molecules (rank 'first'): (bin per feature,
    members per bin)."""
    if nbin is None:
        nbin = gates(profile, ("v1_nbin",)).v1_nbin
    rank = pd.Series(np.asarray(total, np.float64)).rank(method="first").to_numpy()
    gbin = np.minimum((rank - 1) * nbin // len(rank), nbin - 1).astype(int)
    return gbin, [np.flatnonzero(gbin == j) for j in range(nbin)]


def region_line(comp, nm, gbin, nbin=None, profile=None):
    """The capped region line (NB, F): per bed and abundance bin, the v1_q (0.95) quantile fold of the bin's measurable genes,
    never below v1_lo (1.5x; no measurable gene -> no region line, so the cap), then capped at v1_cap (3x): min(cap, max(lo, q)).
    Values are the profile's (pup values in brackets)."""
    import warnings
    g = gates(profile, ("v1_nbin", "v1_q", "v1_lo", "v1_cap"))
    nbin = g.v1_nbin if nbin is None else nbin
    thr = np.zeros(comp.shape)
    for j in range(nbin):
        cols = gbin == j
        if not cols.any():
            continue
        v = np.where(nm[:, cols], np.nan, comp[:, cols])
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)          # an all-unmeasured bin in a bed: nan -> no region line
            q = np.nanquantile(v, g.v1_q, axis=1)
        thr[:, cols] = np.maximum(np.nan_to_num(q, nan=np.inf), g.v1_lo)[:, None]
    return np.minimum(thr, g.v1_cap)


def v1_bands(comp, mph, raw, nm, line, floor, fail_fold):
    """Rung-2 bands as int codes (V1_BAND), at a per-gene line (array or scalar): the same precedence as gene_band. fail_fold:
    the profile's home_check.fail_fold (the pup's 1.4)."""
    b = np.full(comp.shape, 4, np.int8)
    with np.errstate(invalid="ignore"):
        b[(raw <= fail_fold) & (mph < floor)] = 3
        b[comp <= fail_fold] = 2
        b[(comp >= line) & (mph >= floor)] = 1
    b[nm] = 0
    return b


def v1_score(band, idx, w):
    """The vote of the core idx (feature indices; any leading draw axes) with recipe weights w, in every bed: (pass weight,
    vote) over the measurable genes. vote = pass weight > 0.5 and > fail weight (= rung 2 PASS)."""
    bd = np.moveaxis(band[:, idx], 0, -2)
    t = bd > 0
    ww = np.where(t, w, 0.0)
    tot = ww.sum(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pw = np.nan_to_num(np.where(bd == 1, ww, 0).sum(-1) / tot)
        fw = np.nan_to_num(np.where((bd == 2) | (bd == 3), ww, 0).sum(-1) / tot)
    return pw, (tot > 0) & (pw > 0.5) & (pw > fw)


def v1_null(band, idx, w, pools, k, n=V1_N, n2=V1_N2, ch=V1_CH, seed=V1_SEED):
    """Null A: each core gene replaced by a random gene of its abundance bin (pools exclude the factor's own core), keeping its
    weight, banded with the same line. p = (1 + #null pass weight >= observed) / (n + 1); redrawn at n2 when a passing bed sits
    at the p floor. Seeds as in the original null. Returns (pass weight, vote, p, draws) per bed; an empty pool -> p nan (no null)."""
    pw_o, pass_o = v1_score(band, idx, w)
    B = band.shape[0]
    if any(len(pl) == 0 for pl in pools):
        return pw_o, pass_o, np.full(B, np.nan), np.zeros(B, int)
    rng = np.random.default_rng(seed + k)
    draws = np.stack([rng.choice(pl, n) for pl in pools], axis=1)
    pw_n, _ = v1_score(band, draws, w)
    p = (1 + (pw_n >= pw_o[None, :]).sum(0)) / (n + 1)
    nd = np.full(B, n)
    if (p[pass_o] <= 1 / (n + 1) + 1e-12).any():
        ge = np.zeros(B)
        for c_ in range(n2 // ch):
            r2 = np.random.default_rng(seed + 1000 * (k + 1) + c_)
            pw_n, _ = v1_score(band, np.stack([r2.choice(pl, ch) for pl in pools], axis=1), w)
            ge += (pw_n >= pw_o[None, :]).sum(0)
        p = (1 + ge) / (n2 + 1)
        nd[:] = n2
    return pw_o, pass_o, p, nd


def bh(p):
    """Benjamini-Hochberg q over all values of p (flattened). A nan p refuses (it would make every q nan)."""
    p = np.asarray(p, np.float64).ravel()
    assert not np.isnan(p).any(), "bh: a nan p value (an undrawable null must enter as p = 1)"
    o = np.argsort(p)
    q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def background_floor(comp, dens, floor, profile=None):
    """The rare-probe background per bed: median fold of the probes whose reference rate is under v1_rare_rate (the pup's 0.005)
    mol / hex at the declared floor floor_mol_per_hex (scaled with the floor), never below 1. No rare probe -> nan (the background
    check then fails closed)."""
    import warnings
    g = gates(profile, ("v1_rare_rate", "floor_mol_per_hex"))
    rare = dens < g.v1_rare_rate * floor / g.floor_mol_per_hex
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        m = np.nanmedian(np.where(rare, comp, np.nan), axis=1)
    return np.maximum(m, 1.0)


def small_core_chance(comp, mph, nm, line, b, k, meas_idx, own, gbin, members, floor):
    """Amendment 2: the chance that random same-bin genes in place of the 1-2 measurable core genes ALL pass in bed b (10,000
    draws; seed as in the original scoring)."""
    rng = np.random.default_rng(V1_SEED + V1_CHANCE_K * k + b)
    pools = [np.array([x for x in members[gbin[x0]] if x not in own]) for x0 in meas_idx]
    if any(len(pl) == 0 for pl in pools):
        return np.nan
    dr = np.stack([rng.choice(pl, V1_NCHANCE) for pl in pools], axis=1)
    with np.errstate(invalid="ignore"):
        ok = (comp[b][dr] >= line[b][dr]) & (mph[b][dr] >= floor) & ~nm[b][dr]
    return float(ok.all(1).mean())


def presence_v1(comp, mph, raw, nm, dens, bedgene, bed_mass, cores, total, floor, acc_of, line="capped", profile=None):
    """Presence rule v1 on one census. comp / mph / raw / nm / dens: (NB, F) composition fold, molecules per hexagon, raw fold,
    not-measured mask and reference rate (the rung-2 references of each bed); bedgene (NB, F); bed_mass (NB, K); cores
    {k: (feature idx, beta gene idx, recipe weights, gene names)} (on-panel owned relevance-20 cores, declared factors left
    out); total (F,) slide molecules per feature (the abundance bins); acc_of(b, k) -> (G,) attributed molecules. line
    "capped" (rule v1) or "3x" (the same checks at the record line, the profile's record_pass_line). Returns ({(k, b): fields},
    summary). profile: the dataset profile (home_check v1_* keys, fail_fold, record_pass_line, floor_mol_per_hex)."""
    assert line in ("capped", "3x"), line
    g = gates(profile, GATES_V1)
    NB = comp.shape[0]
    gbin, members = abundance_bins(total, profile=g)
    L = region_line(comp, nm, gbin, profile=g) if line == "capped" else np.full(comp.shape, float(g.record_pass_line))
    band = v1_bands(comp, mph, raw, nm, L, floor, g.fail_fold)
    bfl = background_floor(comp, dens, floor, profile=g)
    with np.errstate(invalid="ignore", divide="ignore"):
        band_bg = v1_bands(comp / bfl[:, None], mph, raw, nm, L, floor, g.fail_fold)
    ks = sorted(cores)
    P = np.ones((len(ks), NB))
    per = {}
    n_undrawable = 0
    for i, k in enumerate(ks):
        idx, gidx, w, names = cores[k]
        own = set(idx.tolist())
        pools = [np.array([x for x in members[gbin[g]] if x not in own]) for g in idx]
        pw, vote, p, nd = v1_null(band, idx, w, pools, k)
        vote = vote & (bed_mass[:, k] > 0)
        _, vote_bg = v1_score(band_bg, idx, w)
        n_undrawable += int((vote & np.isnan(p)).sum())
        # BH over the (core factor, bed) pairs with factor mass in the bed (Amendment 3; zero-mass pairs are outside
        # rule v1's universe, q = 1), non-passing at p = 1. A null that cannot be drawn (an abundance bin holding only the
        # factor's own core) is p = 1 for BH -- the pair fails the null -- never nan: one nan would make every q nan
        P[i] = np.where(vote & ~np.isnan(p), p, 1.0)
        per[k] = (pw, vote, p, nd, vote_bg)
    pos = (np.asarray(bed_mass)[:, ks] > 0).T if ks else np.zeros(P.shape, bool)
    Q = np.ones_like(P)
    if pos.any():
        Q[pos] = bh(P[pos])
    out = {}
    for i, k in enumerate(ks):
        idx, gidx, w, names = cores[k]
        pw, vote, p, nd, vote_bg = per[k]
        own = set(idx.tolist())
        for b in range(NB):
            if not bed_mass[b, k] > 0:
                continue
            bd, bb = band[b, idx], band_bg[b, idx]
            meas, pas, ev = bd > 0, bd == 1, (bd == 1) & (bb == 1)
            n_meas, n_pass = int(meas.sum()), int(pas.sum())
            credit, pch = np.nan, np.nan
            if vote[b]:
                ne = bedgene[b, idx[ev]].sum()
                a = acc_of(b, k)
                credit = float(a[gidx[ev]].sum() / ne) if ne > 0 else np.nan
                if n_meas in (1, 2):
                    pch = small_core_chance(comp, mph, nm, L, b, k, idx[meas], own, gbin, members, floor)
            out[(k, b)] = dict(
                v1_vote=bool(vote[b]), v1_pass_w=round(float(pw[b]), 4), v1_null_p=float(p[b]), v1_null_q=float(Q[i, b]),
                v1_ndraw=int(nd[b]), v1_bg_floor=float(bfl[b]), v1_bg_pass=bool(vote_bg[b]), v1_credit=credit,
                v1_n_meas=n_meas, v1_n_pass=n_pass, v1_p_chance=pch,
                evidence_genes=",".join(names[j] for j in np.flatnonzero(bb == 1)),
                v1_genes=";".join(f"{names[j]}:{V1_BAND[int(bd[j])]}@{L[b, idx[j]]:.3g}" for j in range(len(idx))))
    # Amendment 2: the small-core exception holds only while the admitted pairs' expected chance share is <= 5 %
    small = {key: 1 <= r["v1_n_meas"] <= 2 for key, r in out.items()}
    base = {key: r["v1_vote"] and r["v1_bg_pass"] and r["v1_credit"] >= g.v1_credit for key, r in out.items()}
    chance_nan = {key for key, r in out.items() if base[key] and small[key] and r["v1_n_pass"] == r["v1_n_meas"] == 2
                  and np.isnan(r["v1_p_chance"])}       # no same-bin genes to draw: the chance is unknown -> not admitted
    sm_ok = {key: r["v1_n_pass"] == r["v1_n_meas"] == 2 and key not in chance_nan for key, r in out.items()}
    adm = [key for key in out if base[key] and small[key] and sm_ok[key]]
    exp_chance = float(sum(out[key]["v1_p_chance"] for key in adm))
    keep = len(adm) == 0 or exp_chance <= g.v1_chance * len(adm)
    for key, r in out.items():
        nullok = (keep and sm_ok[key]) if small[key] else r["v1_null_q"] < g.v1_alpha
        sup = bool(base[key] and nullok)
        r["small_core"] = int(sup and small[key])
        r["presence_v1"] = ("unassessable" if r["v1_n_meas"] == 0 else "program supported" if sup else
                            "genes only" if r["evidence_genes"] else "no qualifying core evidence")
    summary = dict(line=line, small_core_admitted=len(adm), small_core_expected_chance=round(exp_chance, 4),
                   small_core_exception="kept" if keep else "withdrawn",
                   beds_without_rare_probe=int(np.isnan(bfl).sum()),
                   null_undrawable=n_undrawable, small_core_chance_undrawable=len(chance_nan))
    return out, summary


def verdicts(c, tm, Bm, pitch_um, declared=None, known_noise=(), noise_cand=(), controls=(), drop=(), specific=False,
             rho_min=RHO_MIN, exact=True, reference="section", presence_rule="v1", profile=None):
    """The mechanical pass on one census. Returns (pair_verdicts DataFrame, STATUS dict). rho_min: the integrity check of
    the original presence pass (theta from the same fit as beta) -- RHO_MIN = on, at the profile's home_check.rho_min; None = report
    only, for a projected theta such as the pup's. specific: Amendment 23 item 1; exact: Amendment 24a (acts only with specific;
    False = the Amendment 23 verdicts). presence_rule: "v1" (default) scores every pair with factor mass in the bed and adds
    presence_v1 beside the record code; "3x" = the pre-v1 record exactly (nominated pairs only, no presence columns).
    profile: the dataset profile; every home_check value the pass gates on is read from it at the start (none = refusal).
    The STATUS dict carries `_gates` (the values used, their provenance class and what each removed), which run_verdicts
    writes to gates_used.json beside STATUS.json, never into it."""
    assert presence_rule in PRESENCE_RULES, f"presence_rule must be one of {PRESENCE_RULES}, got {presence_rule!r}"
    if rho_min is not None and not (isinstance(rho_min, str) and rho_min == RHO_MIN):
        raise ValueError(f"rho_min must be home_check.RHO_MIN (the profile's home_check.rho_min) or None (report only), got "
                         f"{rho_min!r}: the bar is declared in the dataset profile, not passed as a number")
    gt = gates(profile, GATES_VERDICTS)           # `gt`, not `g`: the nested helpers below loop over genes as `g`
    if rho_min is not None:
        rho_min = gt.rho_min
    v1 = presence_rule == "v1"
    exact = bool(exact and specific)
    declared = declared or {}
    known_noise, noise_cand = set(known_noise), set(noise_cand)
    FLOOR_DECL = gt.floor_mol_per_hex
    FLOOR = FLOOR_DECL * (pitch_um / gt.floor_ref_pitch_um) ** 2   # areal-density port
    print(f"floor {FLOOR:.4f} mol/hex (declared floor {FLOOR_DECL} at {gt.floor_ref_pitch_um:g} um, profile {gt.profile.name})")
    used = {}                                      # what each gate removed / decided (gates_used.json), on the common support
    NM_SC, NM_EXP = gt.not_measured_min_section_count, gt.not_measured_min_expected
    LINE3, FAILF = gt.record_pass_line, gt.fail_fold
    genes, beds, features = c["genes"], c["beds"], c["features"]
    G, K = Bm.shape
    assert len(genes) == G, "gene order drift beta vs census"
    gi = {g: i for i, g in enumerate(genes)}
    bi = {b: i for i, b in enumerate(beds)}
    fi = {g: i for i, g in enumerate(features)}
    bedtot, bedgene, nhex = c["bedtot"], c["bedgene"], c["nhex"]
    A = artifact_a(Bm, genes, drop, profile=gt)
    Bnm, owner, rank2, near_tie, own_share = A["Bnm"], A["owner"], A["rank2"], A["near_tie"], A["own_share"]
    core_of, shadow = A["core_of"], A["shadow"]
    spec = specificity(Bm, profile=gt) if specific else None
    sz = np.array([len(core_of[k]) for k in range(K)])
    print(f"cores: factors with a core {int((sz > 0).sum())}/{K}; size median "
          f"{np.median(sz[sz > 0]):.0f}; strict sibling-shadows {len(shadow)}")
    sect_tot = c["sect_tot"]
    cover = float(c["sect_mass"].sum()) / float(sect_tot.sum())
    rho = pd.Series(c["sect_mass"].sum(0)).corr(pd.Series(Bm.sum(0)), method="spearman")
    print(f"theta-mass / molecules = {cover:.5f}; Spearman(theta-mass, beta column mass) = {rho:.4f}"
          + (" (reported)" if rho_min is None else f" (must be >= {rho_min})"))
    used["rho_min"] = dict(observed=float(rho), checked=rho_min is not None)
    gate_log(gt, "rho_min", f"Spearman {rho:.4f}" + (" (reported only: --no-rho-check)" if rho_min is None else
                                                    f" -> {'passes' if rho >= rho_min else 'REFUSES the run'}"))
    if rho_min is not None and not rho >= rho_min:
        raise SystemExit(f"Spearman(theta mass, beta column mass) {rho:.4f} < {rho_min}: the results and the model look like different "
                         f"fits (seed / K / run); a projected theta that is not the model's own fit opts out with --no-rho-check")
    used["theta_cover_min"] = dict(observed=cover)
    gate_log(gt, "theta_cover_min", f"theta-mass / molecules {cover:.5f}")
    assert cover >= gt.theta_cover_min, \
        f"more than {100 * (1 - gt.theta_cover_min):.1f}% of molecules carry no theta mass (home_check.theta_cover_min)"
    mol_hex = float(sect_tot.sum()) / max(float(c["n_rows"].sum()), 1.0)
    print(f"molecules per hexagon {mol_hex:.1f} (the floor {FLOOR:.4f} mol/hex is the pup's absolute rule, scaled for lattice area "
          f"only: on a much shallower slide core genes fall under it sooner; reported, not adjusted)")

    S = len(sect_tot)
    sg, nr = c["sect_gene"], c["n_rows"]
    if S == 1:
        one = (sg[0] / float(sect_tot[0]), sg[0] / float(nr[0]), sg[0])
    refcache = {}

    def ref(b):
        """gene share, gene density and section count references of bed b (its sections, weighted). reference "remainder":
        its sections pooled MINUS the bed's own molecules / hexagons (no reference left -> share 0 -> NOT_MEASURED).
        "remainder_floor": the remainder only when it holds at least the bed's own molecules, else the section reference
        (a bed filling most of its sections would otherwise be compared with a small leftover of different tissue)."""
        if reference in ("remainder", "remainder_floor"):
            if b not in refcache and reference == "remainder_floor":
                inS = c["nhex_s"][b] > 0
                if float(sect_tot[inS].sum()) - float(c["bedtot"][b]) < float(c["bedtot"][b]):
                    refcache[b] = section_ref(b)
            if b not in refcache:
                inS = c["nhex_s"][b] > 0
                gS, tS, rS = sg[inS].sum(0), float(sect_tot[inS].sum()), float(nr[inS].sum())
                rem_g, rem_t, rem_r = gS - c["bedgene"][b], tS - float(c["bedtot"][b]), rS - float(c["nhex"][b])
                ok = rem_t > 0 and rem_r > 0
                refcache[b] = (rem_g / rem_t if ok else np.zeros_like(gS, float), rem_g / rem_r if ok else np.zeros_like(gS, float),
                               rem_g if ok else np.zeros_like(gS))   # reference count = the remainder's: a gene absent from it is NOT_MEASURED, never p = 0
            return refcache[b]
        if b not in refcache:
            refcache[b] = section_ref(b)
        return refcache[b]

    def section_ref(b):
        if S == 1:
            return one
        w, h = c["bedtot_s"][b], c["nhex_s"][b]
        with np.errstate(divide="ignore", invalid="ignore"):
            gsh = (w @ (sg / sect_tot[:, None])) / w.sum()
            gde = (h @ (sg / nr[:, None])) / h.sum()
        return gsh, gde, sg[h > 0].sum(0)

    def gene_stats(g, bed):
        f = fi.get(g)
        b = bi[bed]
        if f is None:
            return None
        gsh, gde, scv = ref(b)
        cnt = bedgene[b, f]
        sc = scv[f]
        gshare = gsh[f]
        exp = gshare * bedtot[b]
        comp = (cnt / bedtot[b]) / gshare if gshare > 0 else np.nan
        raw = (cnt / nhex[b]) / gde[f] if sc > 0 and nhex[b] > 0 else np.nan
        return cnt, cnt / nhex[b], comp, raw, exp, sc

    def gene_band(g, bed, floor):
        st = gene_stats(g, bed)
        if st is None:
            return "NOT_ON_PANEL", st
        cnt, mph, comp, raw, exp, sc = st
        if sc < NM_SC or exp < NM_EXP:
            return "NOT_MEASURED", st
        if comp >= LINE3 and mph >= floor:
            return "pass", st
        if comp <= FAILF:
            return "fail", st
        if raw <= FAILF and mph < floor:
            return "scatter-fail", st
        return "middle", st

    nm_record = {"NOT_MEASURED": 0, "NOT_ON_PANEL": 0, "testable": 0}   # (pair, core gene) cells of the record's rung 2

    def rung2(k, bed, floor):
        testable, bands = [], {}
        for g in core_of.get(k, []):
            band, st = gene_band(g, bed, floor)
            bands[g] = (band, st)
            if floor == FLOOR:                     # the record pass, not the floor-0.05 sensitivity re-run
                nm_record[band if band in nm_record else "testable"] += 1
            if band in TESTABLE:
                testable.append((g, band))
        n_scat = sum(1 for _, b in testable if b == "scatter-fail")
        flag = ""
        if not testable:
            return "INCONCLUSIVE", bands, n_scat, flag, ""
        w = np.array([Bnm[gi[g], k] for g, _ in testable])
        w = w / max(w.sum(), 1e-300)
        pass_w = float(sum(wi for wi, (_, b) in zip(w, testable) if b == "pass"))
        fail_w = float(sum(wi for wi, (_, b) in zip(w, testable)
                           if b in ("fail", "scatter-fail")))
        if w.max() > gt.single_gene_core_w:
            flag = "single-gene-core"
        if pass_w > 0.5 and pass_w > fail_w:      # majority of the recipe weight (mathematical; stays in code)
            v = "PASS"
        elif fail_w > 0.5 and pass_w < gt.rung2_fail_pass_max:
            v = "FAIL"
        else:
            v = "MIDDLE"
        return v, bands, n_scat, flag, f"pw={pass_w:.2f},fw={fail_w:.2f}"

    def acc_of(bed, k):
        return c["acc"][(bi[bed], int(k))] if isinstance(c["acc"], dict) else c["acc"][bi[bed], :, k]

    def rung1(k, bed):
        v = acc_of(bed, k).astype(np.float64)
        T = v.sum()
        if T <= 0:
            return None
        ok = owner == k
        c1 = v >= gt.rung1_c1 * T
        c5 = v >= gt.rung1_c5 * T

        def fr(sel):
            d = v[sel].sum()
            return float(v[sel & ok].sum() / d) if d > 0 else np.nan

        f_all, f_1, f_5 = fr(np.ones(G, bool)), fr(c1), fr(c5)
        fs = [f for f in (f_all, f_1, f_5) if not np.isnan(f)]
        if min(fs) >= 0.5:                         # at least half owned (majority; stays in code)
            verdict = "PASS"
        elif max(fs) < gt.rung1_fail_max:
            verdict = "FAIL"
        else:
            verdict = "EYES"
        nt = c5 & near_tie & ((owner == k) | (rank2 == k))
        if verdict == "FAIL" and nt.any():
            verdict = "EYES"
        carriers = []
        for g in np.argsort(v)[::-1]:
            if v[g] < gt.rung1_c1 * T or len(carriers) >= gt.rung1_carriers_max:
                break
            carriers.append(dict(gene=genes[g], local_share=v[g] / T,
                                 owned=int(owner[g] == k), owner=int(owner[g]),
                                 owner_share=own_share[g], near_tie=int(near_tie[g])))
        return dict(T=T, f_all=f_all, f_1=f_1, f_5=f_5, verdict=verdict,
                    carriers=carriers, neartie_hit=int(nt.any()),
                    empty_cutoff=int(len(fs) < 3))

    def fail_type(k, bed):
        """The rung-2 FAIL type (renamed from echo_type: 'echo' is reserved for spill-over from an adjacent home and has no
        confirmed case under rule v1 -- report 'boundary-pattern candidate')."""
        v = acc_of(bed, k).astype(np.float64)
        T = v.sum()
        c1 = v >= gt.rung1_c1 * T
        coreset = {gi[g] for g in core_of.get(k, []) if g in gi}
        idx = np.flatnonzero(c1 & (owner == k))
        core_mass = float(sum(v[g] for g in idx if g in coreset))
        tail_mass = float(sum(v[g] for g in idx if g not in coreset))
        if tail_mass > core_mass:
            return "NOTPROG-TAIL", core_mass, tail_mass
        if core_mass > tail_mass:
            return "NOTPROG-UNLOCALIZED", core_mass, tail_mass
        return "EYES", core_mass, tail_mass

    lead = "" if v1 else "not the program: "      # rule v1: a descriptive fail type; the label comes from presence_v1

    def payload(k, bed, r1, verdict, bands):
        if verdict == "NOTPROG-BORROWED":
            tops = [c_ for c_ in r1["carriers"] if not c_["owned"]][:3]
            return lead + "borrowed carriers " + ", ".join(
                f"{c_['gene']}(owner F{c_['owner']} {c_['owner_share']:.2f})" for c_ in tops)
        if verdict == "NOTPROG-TAIL":
            v = acc_of(bed, k)
            coreset = {gi[g] for g in core_of.get(k, []) if g in gi}
            tails = sorted((g for g in np.flatnonzero(owner == k) if g not in coreset),
                           key=lambda g: -v[g])[:3]
            parts = []
            for g in tails:
                st = gene_stats(genes[g], bed)
                parts.append(f"{genes[g]} {st[2]:.1f}x" if st else genes[g])
            return lead + "owned tail " + ", ".join(parts)
        if verdict == "NOTPROG-UNLOCALIZED":
            comps = [b[1][2] for b in bands.values()
                     if b[1] is not None and not np.isnan(b[1][2])]
            lo, hi = (min(comps), max(comps)) if comps else (np.nan, np.nan)
            return (f"{lead}nothing localized (core scatter "
                    f"{lo:.1f}-{hi:.1f}x comp, floor-fail)")
        return ""

    def compose(k, bed, r1, r2v):
        """AMENDMENT 1 / A1: rung 2 decides; rung 1 types the NOTPROG-* fails (not the program), annotates passes."""
        extra = {}
        if r2v == "PASS":
            return "GENUINE", extra
        if r2v == "FAIL":
            if r1["verdict"] == "FAIL":
                return "NOTPROG-BORROWED", extra
            v, cm, tl = fail_type(k, bed)
            extra.update(core_mass=round(cm, 1), tail_mass=round(tl, 1))
            if r1["verdict"] == "EYES":
                extra["eyes_flag"] = 1
            return v, extra
        return ("MIDDLE" if r2v == "MIDDLE" else "INCONCLUSIVE"), extra

    def specific_genes(k, bands, which=TESTABLE):
        """Amendment 23: core genes specific to program k in the rung-2 bands `which` (TESTABLE, or ("pass",))."""
        return [g for g, (b, _) in bands.items() if b in which and spec[gi[g], k]]

    def exact_genes(k, bands):
        """Amendment 24a: [(gene, p)] for the core genes specific to program k in the NOT_MEASURED band that the exact Poisson
        test admits."""
        out = []
        for g, (b, st) in bands.items():
            if b in EXACT_BANDS and spec[gi[g], k]:
                ok, p = exact_rare(st, profile=gt)
                if ok:
                    out.append((g, p))
        return out

    tmix = tm.set_index(["factor", "bed"])
    pairs, known_good, known_bad = nominate(tm, beds, controls, profile=gt)
    n_nom = len(pairs)
    used["res_bar+enr_bar"] = dict(factor_bed_pairs=int(tm.bed.isin(list(beds)).sum()), nominated=int(n_nom),
                                   note="nominated = triage bars, home and controls; rule v1 scores every pair with factor mass")
    if v1:                                         # rule v1 scores every pair with factor mass; nomination is triage
        pairs = scored_pairs(c["bed_mass"], beds, pairs)
    if isinstance(c["acc"], dict):
        miss = [p for p in pairs if (bi[p[1]], int(p[0])) not in c["acc"]]
        if v1 and miss:
            raise SystemExit(f"presence rule v1 scores every pair with factor mass in the bed, but {len(miss)} of {len(pairs)} have no "
                             f"attribution in this census (e.g. {miss[:3]}): rebuild it with `census --attribution all`, or replay "
                             f"the pre-v1 record with `verdicts --presence-rule 3x`")
        assert not miss, f"{len(miss)} nominated pairs have no attribution in the census (same controls?): {miss[:3]}"
    CTL = {**{pr: "pos" for pr in known_good}, **{pr: "neg" for pr in known_bad}}
    print(f"nominated pairs: {n_nom} (controls: {len(known_good)} positive, {len(known_bad)} negative)"
          + (f"; scored pairs (rule v1, factor mass in the bed): {len(pairs)}" if v1 else ""))

    V1, v1sum = {}, {}
    if v1:                                         # presence rule v1 on the same rung-2 references as gene_stats
        F, NB = len(features), len(beds)
        comp, mph, raw, dens = (np.full((NB, F), np.nan) for _ in range(4))
        nm = np.ones((NB, F), bool)
        for b in range(NB):
            gsh, gde, scv = ref(b)
            gsh, gde, scv = np.asarray(gsh, float), np.asarray(gde, float), np.asarray(scv, float)
            cnt = bedgene[b].astype(np.float64)
            with np.errstate(divide="ignore", invalid="ignore"):
                comp[b] = np.where(gsh > 0, (cnt / bedtot[b]) / gsh, np.nan)
                mph[b] = cnt / nhex[b]
                raw[b] = np.where((scv > 0) & (nhex[b] > 0), (cnt / nhex[b]) / gde, np.nan)
                nm[b] = (scv < NM_SC) | (gsh * bedtot[b] < NM_EXP)
            dens[b] = gde
        cores = {}
        for k in range(K):
            on = [g for g in core_of.get(k, []) if g in fi]
            if on and k not in declared:
                gidx = np.array([gi[g] for g in on])
                cores[k] = (np.array([fi[g] for g in on]), gidx, Bnm[gidx, k], on)
        t0 = time.time()
        with np.errstate(invalid="ignore"):         # removal on the common support: every (bed, feature) cell, each rule alone
            nm_sc = int(sum(int((np.asarray(ref(b)[2], float) < NM_SC).sum()) for b in range(NB)))
            nm_ex = int(sum(int((np.asarray(ref(b)[0], float) * bedtot[b] < NM_EXP).sum()) for b in range(NB)))
        used["not_measured (v1)"] = dict(cells=int(NB * F), not_measured=int(nm.sum()), by_section_count=nm_sc,
                                         by_expected=nm_ex)
        gate_log(gt, "not_measured_min_section_count", f"and not_measured_min_expected={NM_EXP!r}: {int(nm.sum()):,} of "
                 f"{NB * F:,} (bed, gene) cells NOT_MEASURED (section count alone {nm_sc:,}, expected count alone {nm_ex:,})")
        V1, v1sum = presence_v1(comp, mph, raw, nm, dens, bedgene, c["bed_mass"], cores, sg.sum(0), FLOOR,
                                lambda b, k: acc_of(beds[b], k), profile=gt)
        print(f"presence rule v1: {len(cores)} factors with an on-panel core, {len(V1):,} pairs in {time.time() - t0:,.0f}s; "
              f"small-core exception {v1sum['small_core_exception']} (admitted {v1sum['small_core_admitted']}, expected by chance "
              f"{v1sum['small_core_expected_chance']})" + (f"; {v1sum['beds_without_rare_probe']} beds without a rare probe "
                                                           "(background check fails closed there)" if v1sum["beds_without_rare_probe"] else "")
              + (f"; {v1sum['null_undrawable']} voting pairs with no drawable null (an abundance bin holding only the core: "
                 "they fail the null)" if v1sum["null_undrawable"] else "")
              + (f"; {v1sum['small_core_chance_undrawable']} small-core pairs with no drawable chance (not admitted)"
                 if v1sum["small_core_chance_undrawable"] else ""))

    vrows = []
    n_a23_demoted = 0
    for (k, bed), nom in sorted(pairs.items()):
        r = tmix.loc[(k, bed)]
        row = dict(factor=k, bed=bed, nominated_by=nom, mass=r.mass,
                   residency=r.residency, enrichment=r.enrichment,
                   shadow_creditor=shadow.get(k, ""), bed_overlap="")
        row["is_control"] = CTL.get((k, bed), "")
        row["noise_candidate"] = int(k in noise_cand)
        if k in declared:
            row.update(verdict="AMBIENT-DECLARED", payload="",
                       declared_reason=declared[k])
            vrows.append(row)
            continue
        r1 = rung1(k, bed)
        if r1 is None:
            row.update(verdict="INCONCLUSIVE", payload="no attributed mass")
            vrows.append(row)
            continue
        r2v, bands, n_scat, r2flag, wsum = rung2(k, bed, FLOOR)
        gsum = ";".join(
            f"{g}:{b}" + (f"({st[2]:.1f}x,{st[3]:.1f}xraw,{st[1]:.3f}/hex,n={st[0]:.0f})"
                          if st else "") for g, (b, st) in bands.items())
        row.update(rung1_all=round(r1["f_all"], 3),
                   rung1_c1=(round(r1["f_1"], 3) if not np.isnan(r1["f_1"]) else "NA"),
                   rung1_c5=(round(r1["f_5"], 3) if not np.isnan(r1["f_5"]) else "NA"),
                   rung1_verdict=r1["verdict"], neartie=r1["neartie_hit"],
                   empty_cutoff=r1["empty_cutoff"],
                   rung2_verdict=r2v, rung2_flag=r2flag, rung2_weights=wsum,
                   n_scatter_fail=n_scat, rung2_genes=gsum)
        arch = "owned-carrier" if r1["verdict"] == "PASS" else "re-mixed-carriers"
        verdict, extra = compose(k, bed, r1, r2v)
        row.update(extra)
        if specific:
            sg_, sp_ = specific_genes(k, bands), specific_genes(k, bands, SPEC_BANDS)
            row["specific_testable"] = ",".join(sg_)
            row["specific_pass"] = ",".join(sp_)
            se_ = exact_genes(k, bands) if exact else []
            if exact:
                row["specific_poisson"] = ",".join(g for g, _ in se_)
                row["specific_poisson_p"] = ",".join(f"{p:.3g}" for _, p in se_)
            if verdict == "GENUINE" and len(sp_) + len(se_) < gt.spec_min:
                verdict = "INCONCLUSIVE"
                n_a23_demoted += 1
                row["payload"] = (f"insufficient specific support ({len(sp_)} specific passing core gene(s)"
                                  + (f", {len(se_)} by the exact test)" if exact else ")"))
        if verdict == "INCONCLUSIVE":
            row.setdefault("payload", "no testable core gene")
        else:
            row["architecture"] = arch
        if verdict == "GENUINE" and arch == "re-mixed-carriers":
            tops = [c_ for c_ in r1["carriers"] if not c_["owned"]][:3]
            row["payload"] = "carriers: " + ", ".join(
                f"{c_['gene']}(F{c_['owner']})" for c_ in tops)
        if verdict in FAILBAND:
            row["payload"] = payload(k, bed, r1, verdict, bands)
        row["mechanical_verdict"] = verdict
        row["verdict"] = verdict
        if FLOOR != FLOOR_DECL:                        # sensitivity at the declared (unscaled) floor, never of record
            r2s, bands_s = rung2(k, bed, FLOOR_DECL)[:2]
            row["rung2_verdict_floor005"] = r2s      # column name kept from the pup's 0.05 (byte identity)
            vs = compose(k, bed, r1, r2s)[0]
            if specific and vs == "GENUINE" and len(specific_genes(k, bands_s, SPEC_BANDS)) \
                    + (len(exact_genes(k, bands_s)) if exact else 0) < gt.spec_min:
                vs = "INCONCLUSIVE"
            row["verdict_floor005"] = vs
        vrows.append(row)

    if v1:                                         # the v1 label beside the record code (never overwriting it)
        for r in vrows:
            k, b = int(r["factor"]), bi[r["bed"]]
            if k in declared:
                r["presence_v1"] = "AMBIENT-DECLARED"      # declared before any test (the ambient set): no presence label
            elif (k, b) in V1:
                r.update(V1[(k, b)])
            else:
                r["presence_v1"] = "unassessable"          # no factor mass in the bed, or no on-panel core
    vd = pd.DataFrame(vrows)
    for col in ("mechanical_verdict", "payload", "architecture"):
        if col not in vd.columns:                 # an all-unscored run must still report
            vd[col] = np.nan
    if v1:
        for col in ("evidence_genes", "small_core"):
            if col not in vd.columns:
                vd[col] = np.nan
        lead_cols = ["factor", "bed", "nominated_by", "verdict", "presence_v1", "evidence_genes", "small_core"]
        vd = vd[lead_cols + [x for x in vd.columns if x not in lead_cols]]
    print("\nverdict counts:")
    print(vd.verdict.value_counts().to_string())
    if v1:
        print("presence (rule v1) counts:")
        print(vd.presence_v1.value_counts().to_string())

    # ---- calibration (rule v1: on presence_v1; record: on MECHANICAL verdicts) ----
    miscal = False
    mv = vd.presence_v1 if v1 else vd.mechanical_verdict.fillna(vd.verdict)
    YES = "program supported" if v1 else "GENUINE"
    BADGOOD = {"no qualifying core evidence"} if v1 else FAILBAND

    def mech(k, bed):
        sel = (vd.factor == k) & (vd.bed == bed)
        return mv[sel].iloc[0] if sel.any() else "MISSING"

    for k, bed in known_good:
        vv = mech(k, bed)
        miscal |= vv in BADGOOD
        print(f"  known-good F{k}@{bed}: {vv}" + ("  ** FAIL-BAND **" if vv in BADGOOD else ""))
    for _, r in vd[(vd.factor.isin(known_noise)) & (mv == YES)].iterrows():
        print(f"  known-noise F{r.factor}@{r.bed}: {YES}  ** VIOLATION **")
        miscal = True
    for k, bed in known_bad:
        vv = mech(k, bed)
        print(f"  known-bad  F{k}@{bed}: {vv}" + (f"  ** {YES} **" if vv == YES else ""))
        miscal |= vv == YES
    n_pos_gen = sum(1 for k, b_ in known_good if mech(k, b_) == YES)
    if miscal:
        status = "MISCALIBRATED"
    elif n_pos_gen < gt.calibration_pos_min:
        status = f"UNDERPOWERED ({n_pos_gen} positive controls {YES}, {gt.calibration_pos_min} needed) -> DESCRIPTIVE"
    else:
        status = (f"controls behave ({n_pos_gen}/{len(known_good)} positive {YES}, 0/{len(known_bad)} negative "
                  f"{YES})")
    print(f"CALIBRATION: {status}")
    doc = dict(calibration=status, floor_mol_per_hex=FLOOR, n_pairs=int(len(vd)), specific=bool(specific),
               spec_rank=gt.spec_rank if specific else None, spec_min=gt.spec_min if specific else None, a24_exact=exact,
               exact_nmin=gt.exact_nmin if exact else None, exact_fold=gt.exact_fold if exact else None,
               exact_alpha=gt.exact_alpha if exact else None,
               n_sections=int(S), cover=cover, spearman_theta_beta=float(rho), rho_min=rho_min, molecules_per_hex=mol_hex,
               verdicts=vd.verdict.value_counts().to_dict())
    if v1:
        doc.update(presence_rule="v1", presence=vd.presence_v1.value_counts().to_dict(), n_nominated=int(n_nom),
                   v1=dict(v1sum, n_draw=V1_N, n_redraw=V1_N2, alpha=gt.v1_alpha, credit=gt.v1_credit, chance=gt.v1_chance,
                           line_q=gt.v1_q, line_floor=gt.v1_lo, line_cap=gt.v1_cap, n_bins=gt.v1_nbin))
        used["presence_v1"] = dict(v1sum, labels=vd.presence_v1.value_counts().to_dict())
    used["not_measured (record rung 2)"] = dict(nm_record, note="(pair, core gene) cells banded by the record's rung 2")
    if specific:
        used["spec_rank+spec_min"] = dict(genuine_demoted_to_inconclusive=n_a23_demoted)
        gate_log(gt, "spec_min", f"with spec_rank={gt.spec_rank!r}: {n_a23_demoted} GENUINE rows demoted to INCONCLUSIVE")
    used["calibration_pos_min"] = dict(positive_controls_supported=int(n_pos_gen), status=status)
    gate_log(gt, "not_measured_min_expected", f"record rung 2: {nm_record['NOT_MEASURED']:,} (pair, core gene) cells NOT_MEASURED, "
             f"{nm_record['testable']:,} testable, {nm_record['NOT_ON_PANEL']:,} not on the panel")
    doc["_gates"] = gates_used(gt, used)
    return vd, doc


def gates_used(g, counts):
    """{profile, values: {key: {value, provenance class, source}}, removed: counts} for gates_used.json (never STATUS.json)."""
    prof = g["profile"]
    vals = {}
    for k in sorted(x for x in g if x != "profile"):
        e = prof.entry(MODULE, k)
        vals[k] = dict(value=e["value"], provenance=profiles.provenance_class(e["provenance"]), source=e["source"])
    return dict(profile=prof.name, profile_path=prof.path, module=MODULE, values=vals, removed=counts)


# ------------------------------------------------------------------------------ 5 home table (the original home table)
HOME_COLS = ["ds", "factor", "bed", "mass", "enrichment", "verdict", "tier", "kept", "hex"]   # home_verdicts.tsv (+ presence, rule v1)


def home_table(v, units, families=None, known_noise=(), ds="", large=None):
    """Each program's own pair (f, T<f>), (f, CF<f>) and (f, L<f>): verdict, enrichment, mass; kept = presence_v1 "program
    supported" (presence rule v1) and f not in known_noise -- on a table without presence_v1 (the pre-v1 record, --presence-rule
    3x) kept = GENUINE; hex = the kept units' size (fine) / the family's hexagons (coarse) / the program's large domains (large).
    A v1 table adds the column `presence` (the label) after HOME_COLS."""
    known_noise = set(known_noise)
    v1 = "presence_v1" in v.columns
    v = v[["factor", "bed", "mass", "enrichment", "verdict"] + (["presence_v1"] if v1 else [])]
    k = units[~units.kind.isin(["satellite", "background"])]
    hex_ = {("fine", int(f)): int(n) for f, n in k.groupby("program")["size"].sum().items()}
    if families is not None:
        hex_.update({("coarse", int(f)): int(n) for f, n in families.program.value_counts().items()})
    if large is not None:
        hex_.update({("large", int(f)): int(n) for f, n in large.program.value_counts().items()})
    rows = []                                    # columns given: zero kept units and no family = an empty table, not a crash
    for tier, pre in (("fine", "T"), ("coarse", "CF"), ("large", "L")):
        own = v[v.bed == pre + v.factor.astype(str)]
        for r in own.itertuples():
            f = int(r.factor)
            ok = (r.presence_v1 == "program supported") if v1 else (r.verdict == "GENUINE")
            row = dict(ds=ds, factor=f, bed=r.bed, mass=r.mass, enrichment=r.enrichment, verdict=r.verdict, tier=tier,
                       kept=bool(ok and f not in known_noise), hex=hex_.get((tier, f), 0))
            if v1:
                row["presence"] = r.presence_v1
            rows.append(row)
    return pd.DataFrame(rows, columns=HOME_COLS + (["presence"] if v1 else []))


def background_flags(Bm, factors, profile=None):
    """Report-only background flag (user ruling 2026-10-08: flag, drop only once a factor is shown to be a catch-all). A factor
    that owns many of the panel's rarest genes collects counts no program explains: absent-tissue probes at background level.
    Pup t18-f192: F105 owns 66 and F97 39 of the 501 rarest genes (bar 10.4); the controls F118 / F24 / F94 own 0, F18 1, F48 2.
    No gene list: rarity and ownership come from the model alone; the bars are the profile's bg_rare_q, bg_own, bg_fold, bg_min.
    Returns (table, bar)."""
    g = gates(profile, ("bg_rare_q", "bg_own", "bg_fold", "bg_min"))
    tot = Bm.sum(1)
    rare = pd.Series(tot).rank(pct=True).to_numpy() <= g.bg_rare_q
    n = ((Bm / np.maximum(tot, 1e-300)[:, None] > g.bg_own) & rare[:, None]).sum(0)
    bar = max(g.bg_min, g.bg_fold * rare.sum() / Bm.shape[1])
    return pd.DataFrame(dict(factor=factors, rare_genes_owned=n, background_flag=n >= bar)), float(bar)


def large_domains(xy, coarse_dom, coarse_lab, factor_ids, families, pitch):
    """Large program domains: every coarse domain (the fine model's argmax domains at the area floor, inside the peel
    regions) as its program's territory. program = the coarse family's program when the domain was rescued as one (a
    program its region's average hides, Amendment 18 section 3), else the domain's label; unlabelled, unrescued domains
    are left out. families: coarse_family.tsv rows (x, y, program) or None. Returns a frame x, y, program, domain, rescued
    (one row per hexagon), the input of the L<f> beds."""
    xy = np.asarray(xy, float); coarse_dom = np.asarray(coarse_dom)
    fam_prog = np.full(len(xy), -1)
    if families is not None and len(families):
        d, i = cKDTree(xy).query(families[["x", "y"]].to_numpy(float))
        hit = d <= pitch / 4
        fam_prog[i[hit]] = families.program.to_numpy()[hit]
    rows = []
    for dom in np.unique(coarse_dom[coarse_dom >= 0]):
        m = coarse_dom == dom
        fp = fam_prog[m][fam_prog[m] >= 0]
        if len(fp):
            prog, res = int(np.bincount(fp).argmax()), 1
        elif coarse_lab[dom] >= 0:
            prog, res = int(factor_ids[coarse_lab[dom]]), 0
        else:
            continue
        rows.append(pd.DataFrame(dict(x=xy[m, 0], y=xy[m, 1], program=prog, domain=int(dom), rescued=res)))
    cols = ["x", "y", "program", "domain", "rescued"]
    return pd.concat(rows, ignore_index=True)[cols] if rows else pd.DataFrame(columns=cols)


def region_composition(tm, top=3, enr_min=None, profile=None):
    """Report-only naming aid for tissue regions (peel beds P<b>): each region's programs of the fine model by share of its
    attributed molecules, keeping those enriched >= enr_min (None = the profile's region_composition_enr_min) over their sections
    (share alone is led by ubiquitous programs everywhere). `suggested` = the top programs with their shares, e.g.
    "2:0.41 9:0.18 70:0.07"; a person gives the tissue name, with the suggestion kept beside it. Regions come from the small-K
    peel; the vocabulary is the fine model's programs. top: how many to show (display only)."""
    if enr_min is None:
        enr_min = gates(profile, ("region_composition_enr_min",)).region_composition_enr_min
    t = tm[tm.bed.astype(str).str.startswith("P")].copy()
    t["share"] = t.mass / t.groupby("bed").mass.transform("sum")
    rows = []
    for bed, g in t.groupby("bed", sort=False):
        g = g[g.enrichment >= enr_min].sort_values("share", ascending=False).head(top)
        rows.append(dict(region=bed, suggested=" ".join(f"{int(f)}:{v:.2f}" for f, v in zip(g.factor, g.share)),
                         top_share=float(g.share.sum()) if len(g) else 0.0))
    return pd.DataFrame(rows, columns=["region", "suggested", "top_share"])


def pool_labels(pools, home, flags, c5_null, min_size, profile=None):
    """Report-only labels for thin-tier fragment pools (fragment_pools.tsv): kind = structure_fragments when the program has a
    kept structure (fine unit or coarse family, home_verdicts kept) on the slide, else dispersed (a scattered cell type or
    state); borderline = the pool's null ratio within pool_band x c5_null or its size under pool_min_size_mult x min_size
    (profile keys; pup [0.5, 1.5) and 1.5: 10 of the 11 pools whose admission changed when the slide was split into quadrants);
    background_flag from background_flags()."""
    g = gates(profile, ("pool_band", "pool_min_size_mult"))
    kept = set(home.factor[home.kept.astype(bool)].astype(int)) if len(home) else set()
    bg = dict(zip(flags.factor.astype(int), flags.background_flag))
    p = pools.copy()
    r = pd.to_numeric(p.null_max_over_observed, errors="coerce")
    p["kind"] = np.where(p.program.astype(int).isin(kept), "structure_fragments", "dispersed")
    p["borderline"] = ((r >= g.pool_band[0] * c5_null) & (r < g.pool_band[1] * c5_null)) | (p.hex < g.pool_min_size_mult * min_size)
    p["background_flag"] = p.program.astype(int).map(bg).fillna(False).astype(bool)
    return p


# ------------------------------------------------------------------------------ 6 CLI
def _factors(path):
    return set() if not path else {int(f) for f in pd.read_csv(path, sep="\t").factor}


def _declared(path):
    if not path:
        return {}
    d = pd.read_csv(path, sep="\t", dtype={"reason": str})
    return {int(f): r for f, r in zip(d.factor, d.reason)}


def _controls(path):
    if not path:
        return []
    d = pd.read_csv(path, sep="\t")
    bad = set(d.role) - {"pos", "neg"}
    assert not bad, f"controls: role must be pos or neg, got {bad}"
    return [(int(k), str(b), str(r)) for k, b, r in zip(d.factor, d.bed, d.role)]


def _genes(path):
    return set() if not path else set(pd.read_csv(path, sep="\t").gene.astype(str))


def _sections(arg, hxy, pitch_um, units_per_um, profile=None):
    """none | auto (cartoagent_lite.sections.hexagon_sections, whose gap / minimum area are the profile's sections.* keys) | npz path."""
    if arg == "none":
        return None
    if arg == "auto":
        from cartoagent_lite.sections import hexagon_sections
        prof = profile["profile"] if isinstance(profile, Gates) else profiles.load(profile)
        return hexagon_sections(hxy / units_per_um, pitch_um, profile=prof)
    return np.load(arg)["section"]


def _units_per_um(units_per_um, profile):
    """The caller's units_per_um (CLI flag / config) wins; else the profile's home_check.units_per_um (none = refusal)."""
    if units_per_um is not None:
        return float(units_per_um)
    g = gates(profile, GATES_BEDS)
    gate_log(g, "units_per_um", "raw coordinate units per um (claim radius pitch / 2, peel join pitch / 4)")
    return float(g.units_per_um)


def run_beds(units, assignments, out, pitch_um, units_per_um=None, rows=None, hex_path=None, families=None, large=None,
             profile=None):
    """The `beds` step: claim kept units (and coarse families) onto target rows (rows npz x, y, or the hex rows) -> out (npz).
    units_per_um None = the profile's home_check.units_per_um."""
    pitch = pitch_um * _units_per_um(units_per_um, profile)
    if rows:
        z = np.load(rows)
        pxy = np.column_stack([z["x"], z["y"]]).astype(float)
    else:
        pxy = hex_xy(hex_path)
    fam = pd.read_csv(families, sep="\t") if families else None
    arrays = thin_beds(pd.read_csv(units, sep="\t"), pd.read_csv(assignments, sep="\t"), pxy, pitch, fam,
                       pd.read_csv(large, sep="\t") if large else None)
    np.savez_compressed(out, **arrays)


def run_census(hex_path, theta, beta, features, thin_beds_npz, out, pitch_um, units_per_um=None, peel_rows=None, peel_beds=None,
               extra_beds=None, controls=None, sections="auto", chunk=250, attribution="all", profile=None):
    """The `census` step: beds (peel P<b>, thin T<f>, families CF<f>) over the hex rows, then census() -> out/. attribution:
    "all" (presence rule v1) or "nominated" (the pre-v1 census). units_per_um None = the profile's; profile: the dataset
    profile (home_check.res_bar / enr_bar / untheta_mass_max, read before the hex file is touched)."""
    gates(profile, GATES_CENSUS)                   # refuse a profile without the census's keys before any work
    units_per_um = _units_per_um(units_per_um, profile)
    hxy = hex_xy(hex_path)
    tz = np.load(thin_beds_npz)
    if peel_rows:
        pz = np.load(peel_rows)
        ii, ok = join_rows(hxy, np.column_stack([pz["x"], pz["y"]]), pitch_um * units_per_um / 4)
        ids = stable_peel_beds(peel_beds) if peel_beds else []
        names = {}
        if extra_beds:
            e = pd.read_csv(extra_beds, sep="\t")
            names = {int(i): str(n) for i, n in zip(e.bed, e.name)}
            ids += sorted(names)
        peel = pz["bed"].astype(np.int64)
    else:
        ii, ok, ids, names, peel = np.arange(len(hxy)), np.ones(len(hxy), bool), [], {}, None
    assert len(tz["prog"]) == len(ok), "--thin-beds is not over the --peel-rows (or hex) rows"
    beds = bed_masks(len(hxy), ii, ok, peel, ids, names, tz["prog"].astype(np.int64),
                     tz["cfam"].astype(np.int64) if "cfam" in tz.files else None,
                     tz["lfam"].astype(np.int64) if "lfam" in tz.files else None)
    print(f"beds {len(beds)}")
    sec = _sections(sections, hxy, pitch_um, units_per_um, profile)
    return census(hex_path, theta, beta, features, beds, out, _controls(controls), sec, chunk, join_tol(pitch_um * units_per_um),
                  attribution, profile=profile)


def run_verdicts(npz, theta_mass, beta, out, pitch_um, declared=None, known_noise=None, noise_candidates=None, controls=None,
                 drop_genes=None, specific=False, units=None, families=None, ds="", rho_min=RHO_MIN, exact=True, large=None,
                 reference="section", presence_rule="v1", profile=None):
    """The `verdicts` step: pair_verdicts.tsv, STATUS.json, background_flags.tsv, gates_used.json (the declared values used, their
    provenance and what each gate removed) and (with units) home_verdicts.tsv in out/. File arguments are paths or None. exact
    (Amendment 24a) acts only with specific. presence_rule "v1" (default) or "3x" (the pre-v1 record). profile: the dataset
    profile (every home_check value is read from it before the census is loaded; none = refusal). Returns the STATUS dict."""
    g = gates(profile, GATES_VERDICTS)             # refuse before any work (docs/profiles.md rule 3)
    os.makedirs(out, exist_ok=True)
    c = load_census(npz)
    assert reference in ("section", "remainder", "remainder_floor"), reference
    tm = pd.read_csv(theta_mass, sep="\t")
    # reference acts on the rung-2 gene references only: the pairs and the program-share enrichment stay the census's (a
    # census built with theta_mass_table(c, "remainder") would also re-nominate; not done here)
    b = pd.read_csv(beta, sep="\t", index_col=0)
    assert list(b.index) == c["genes"], "gene order drift beta vs census npz"
    check_factor_columns(b.columns, n_census=c["bed_mass"].shape[1])
    vd, doc = verdicts(c, tm, b.to_numpy(np.float64), pitch_um, _declared(declared), _factors(known_noise),
                       _factors(noise_candidates), _controls(controls), _genes(drop_genes), specific, rho_min, exact, reference,
                       presence_rule, profile=g)
    used = doc.pop("_gates")
    vd.to_csv(os.path.join(out, "pair_verdicts.tsv"), sep="\t", index=False, float_format="%.5g")
    bf, bar = background_flags(b.to_numpy(np.float64), [int(f) for f in b.columns], profile=g)
    used["removed"]["background_flags"] = dict(factors=int(len(bf)), flagged=int(bf.background_flag.sum()), bar=bar,
                                               note="report only: nothing is dropped")
    with open(os.path.join(out, "gates_used.json"), "w") as fh:
        json.dump(used, fh, indent=1, default=str)
    bf.to_csv(os.path.join(out, "background_flags.tsv"), sep="\t", index=False)
    doc["background_flagged"] = [int(f) for f in bf.factor[bf.background_flag]]
    doc["background_bar"] = bar
    if units:
        fam = pd.read_csv(families, sep="\t") if families else None
        h = home_table(pd.read_csv(os.path.join(out, "pair_verdicts.tsv"), sep="\t"), pd.read_csv(units, sep="\t"),
                       fam, _factors(known_noise), ds, pd.read_csv(large, sep="\t") if large else None)
        h.to_csv(os.path.join(out, "home_verdicts.tsv"), sep="\t", index=False)
        doc["home_kept"] = {t: int(h[h.tier == t].kept.sum()) for t in ("fine", "coarse") + (("large",) if large else ())}
    json.dump(doc, open(os.path.join(out, "STATUS.json"), "w"), indent=1, default=str)
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(prog="home_check", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("beds", help="claim kept units (and coarse families) onto target rows")
    b.add_argument("--units", required=True); b.add_argument("--assignments", required=True)
    g = b.add_mutually_exclusive_group(required=True)
    g.add_argument("--rows", help="npz with x, y: the target rows (the peel rows on the registered path)")
    g.add_argument("--hex", help="punkst hex file: claim onto its rows directly")
    upu = ("raw coordinate units per um (default: the profile's home_check.units_per_um; the flag wins over the profile; "
           "no flag and no profile = refusal)")
    b.add_argument("--families"); b.add_argument("--out", required=True)
    b.add_argument("--pitch-um", type=float, required=True); b.add_argument("--units-per-um", type=float, default=None, help=upu)
    profiles.add_cli_arg(b)
    c = sub.add_parser("census", help="per-bed gene census, theta mass and nominated attribution")
    for f in ("--hex", "--theta", "--beta", "--features", "--thin-beds", "--out"):
        c.add_argument(f, required=True)
    c.add_argument("--pitch-um", type=float, required=True); c.add_argument("--units-per-um", type=float, default=None, help=upu)
    profiles.add_cli_arg(c)
    c.add_argument("--peel-rows", help="npz x, y, bed: the rows --thin-beds is over (else the hex rows)")
    c.add_argument("--peel-beds", help="peel beds.tsv: its stable beds become beds P<b>")
    c.add_argument("--extra-beds", help="TSV bed, name: further peel bed ids (after the stable ones, ascending)")
    c.add_argument("--controls", help="TSV factor, bed, role (pos|neg)")
    c.add_argument("--sections", default="auto", help="auto (cartoagent_lite.sections.hexagon_sections) | none | npz with `section` per hex row")
    c.add_argument("--chunk", type=int, default=250, help="hex rows per accumulation chunk (sums are chunk-grouped; the pup's run of record "
                                                          "used 1000, the embryos' 250)")
    c.add_argument("--attribution", choices=ATTRIBUTIONS, default="all",
                   help="all (default, presence rule v1): attribution for every pair with factor mass in the bed; nominated: the "
                        "pre-v1 census (nominated pairs only), for verdicts --presence-rule 3x. 'all' needs more memory and time: "
                        "re-pilot before a fleet")
    v = sub.add_parser("verdicts", help="artifact A, rung 2, rung 1, compose; home table")
    for f in ("--npz", "--theta-mass", "--beta", "--out"):
        v.add_argument(f, required=True)
    v.add_argument("--pitch-um", type=float, required=True)
    profiles.add_cli_arg(v)
    v.add_argument("--declared", help="TSV factor, reason: AMBIENT-DECLARED factors")
    v.add_argument("--known-noise", help="TSV factor: never kept; a 'program supported' row (GENUINE under --presence-rule 3x) is a "
                                         "calibration violation")
    v.add_argument("--noise-candidates", help="TSV factor: flagged in the table, descriptive")
    v.add_argument("--controls", help="TSV factor, bed, role (pos|neg)")
    v.add_argument("--drop-genes", help="TSV gene: never in a core (e.g. rRNA)")
    v.add_argument("--a23-specific", action="store_true", help="Amendment 23 item 1: GENUINE needs >= spec_min core gene(s) in the "
                                                                "program's top spec_rank by fold change (profile keys; pup 1 and 50) "
                                                                "in the rung-2 PASS band (off = the A21 / A22 verdicts); "
                                                                "with it, Amendment 24a's exact test is on unless --no-a24-exact "
                                                                "(pre-v1 rescue rule; not part of presence rule v1, ruling pending)")
    v.add_argument("--no-a24-exact", action="store_true", help="Amendment 24a off (= the A23 verdicts): a specific NOT_MEASURED core gene "
                   "with >= exact_nmin molecules, raw fold >= exact_fold and exact Poisson p < exact_alpha (profile keys; pup 10, "
                   "4, 1e-6) no longer counts as specific PASS evidence")
    v.add_argument("--units", help="thin_units.tsv: also write home_verdicts.tsv"); v.add_argument("--families")
    v.add_argument("--ds", default="", help="dataset name for home_verdicts.tsv's ds column (pup / vhd / e185 in the runs of record)")
    v.add_argument("--no-rho-check", action="store_true", help="report Spearman(theta mass, beta mass) without requiring >= the profile's "
                                                                "home_check.rho_min (a projected theta, e.g. the pup's)")
    v.add_argument("--presence-rule", choices=PRESENCE_RULES, default="v1",
                   help="v1 (default): presence rule v1 (adopted 2026-10-23) on every pair with factor mass, "
                        "presence_v1 beside the record code, kept = program supported; 3x: the pre-v1 record exactly (nominated "
                        "pairs, fixed 3x line, kept = GENUINE), for identity runs against frozen outputs")
    a = ap.parse_args(argv)

    if a.cmd == "beds":
        run_beds(a.units, a.assignments, a.out, a.pitch_um, a.units_per_um, a.rows, a.hex, a.families, profile=a.profile)
    elif a.cmd == "census":
        run_census(a.hex, a.theta, a.beta, a.features, a.thin_beds, a.out, a.pitch_um, a.units_per_um, a.peel_rows, a.peel_beds,
                   a.extra_beds, a.controls, a.sections, a.chunk, a.attribution, profile=a.profile)
    else:
        run_verdicts(a.npz, a.theta_mass, a.beta, a.out, a.pitch_um, a.declared, a.known_noise, a.noise_candidates, a.controls,
                     a.drop_genes, a.a23_specific, a.units, a.families, a.ds, None if a.no_rho_check else RHO_MIN,
                     not a.no_a24_exact, presence_rule=a.presence_rule, profile=a.profile)


if __name__ == "__main__":
    main()
