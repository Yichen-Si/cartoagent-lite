#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 with cartoagent_lite/tissue_domains.py (tissue-domains port plan item 10). OFFLINE:
#   synthetic slide, mocked residue fits, no punkst. SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.tissue_domains end to end on a synthetic slide written as a punkst prep: a hexagon lattice of 6 x 6 blocks (18 x 18
hexagons at 18 um), 24 tissues (12 covering two blocks, 12 alone), two thin strips of their own programs (2 hexagons wide) inside two
blocks, three K = 24 seed fits (2 % label noise each), a K = 26 program fit and its model.

  - one section: sections "auto" == "none" (the no-section path of every module), output for output
  - two offset copies of the section 600 um apart (the copy carries a per-gene batch effect; its labels and program posteriors are
    the original's): two sections everywhere; the kit's nearest neighbour within each section (Amendment 23 item 6) gives the
    one-section class count, so each tissue is one class and one peel bed across both sections (the slide-wide rule cut between
    the copies: one bed per section); the same coarse domains and fine units in both, up to ids; the section id of every row
    agrees across sections.npz, the coarse rows, the fine units, the fragment assignments and the home check's census; the
    record draw and both draws reproduce
  - Amendment 23 item 1 on by default (spec_min 1); a23.specific false stales the home stage only and moves verdicts only
    GENUINE -> INCONCLUSIVE
  - resume: a second run skips every stage; a changed config marks its stage and every later one stale and refuses
  - --draw: the draws run separately and the draw of record waits for both; --only refuses without its upstream stage
  - NO-CLEAN-CUT (the same rows read as a 12 um lattice: no block reaches the floor): the kit stage completes, the run stops
    before the peel
  - config errors (unknown / missing keys, two seeds, a non-boolean switch, an unknown noise list) and dry-run errors
  - keys: every setting stales the stage that reads it and the stages after; seed models are not inputs; a moved slide keeps
    its keys (relative paths), a fit replaced in place (another size) does not; draws report their own status; an unfinished
    draw directory from another config refuses; an existing kit (config `kit`) replays the same peel; a declared lattice the
    hex rows do not have stops before the kit; an existing kit without `nn_sections` on a two-section slide draws a warning
    (dry-run and kit stage)
  - Amendment 23 switches: dry-run names the run they give (no a23 block = neither run the amendment defines: warned; both
    deciding switches off = the Amendment 22 identity run: warned; both on = the frozen A23 run)
  - resume integrity (Codex review of PR #36): keys carry input content digests (a same-size edit stales) and upstream build
    ids (a rebuilt upstream with other outputs stales its consumers); a stage whose outputs no longer match its manifest is
    DAMAGED and refuses (same bytes with a new mtime stay done); a stale draw is never compared with a current one
  - every Amendment 23 switch on, a controls file and a coarse family: each reaches its output (remainder summary, molecule
    report, specific columns, control rows, CF bed in the home table, ds column)
  - floor descent (in no stage key): every stage key of the finished runs equals the PR #36 key document with the new keys
    absent, default or flipped; the 12 um kit descends to rung 1 and stops before the peel without descended_kit_proceed;
    a kit built under the other floor rule refuses (single-floor NO-CLEAN-CUT under descent, a descended kit under the single
    floor, an existing `kit` too); with descended_kit_proceed the peel takes the kit's integer floor (9 um, rung 2)

Run: python3 tests/test_tissue_domains.py
"""
import contextlib
import gzip
import io
import json
import os
import shutil
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_tissue_domains: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import tissue_domains as TD  # noqa: E402

NB, BS, K, KF, PITCH = 6, 18, 24, 26, 18.0
FT, FS = 60, 16                          # tissue genes, strip genes
F = FT + FS
OFF = NB * BS * PITCH + 600.0            # the copy's x offset (raw units = um): 600 um of glass
QUIET = contextlib.redirect_stdout


def section_design(rng):
    """One section: per row (ii, jj, x, y, block, tissue, seed label, program, strip mask); tissue profiles, strip profiles, jitter."""
    n = NB * BS
    ii, jj = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n)))
    x = (ii + 0.5 * (jj % 2)) * PITCH
    y = jj * 15.588
    blk = (jj // BS) * NB + ii // BS
    lab = (blk % K).astype(np.int16)                            # neighbouring blocks never share a label
    tis = rng.permutation(np.r_[np.repeat(np.arange(12), 2), np.arange(12, 24)])[blk]
    base = np.ones((24, F))
    for t in range(24):
        base[t, rng.choice(FT, 8, replace=False)] += 6.0
    strip_p = np.ones((2, F))
    for s in range(2):
        strip_p[s, FT + 8 * s: FT + 8 * (s + 1)] += 6.0
    base /= base.sum(1, keepdims=True); strip_p /= strip_p.sum(1, keepdims=True)
    jit = np.exp(rng.normal(0, 0.12, (NB * NB, F)))
    strip = np.full(len(x), -1)
    for s, b in enumerate((7, 26)):                             # a 14-hexagon x 2-row strip inside blocks 7 and 26
        bj, bi = divmod(b, NB)
        strip[(jj >= bj * BS + 8) & (jj < bj * BS + 10) & (ii >= bi * BS + 2) & (ii < bi * BS + 16)] = s
    return dict(ii=ii, jj=jj, x=x, y=y, blk=blk, lab=lab, tis=tis, base=base, strip_p=strip_p, jit=jit, strip=strip)


def lam_of(S):
    lam = S["base"][S["tis"]] * S["jit"][S["blk"]] * 50
    st = S["strip"] >= 0
    lam[st] = 0.4 * lam[st] + 0.6 * S["strip_p"][S["strip"][st]] * 50
    return lam


def family_block(S):
    """A block of a two-block tissue whose other block is >= 2 blocks away (separate coarse domains of one bed), no strip."""
    for t in range(12):
        b = sorted(set(S["blk"][S["tis"] == t].tolist()))
        (r0, c0), (r1, c1) = divmod(b[0], NB), divmod(b[1], NB)
        if max(abs(r0 - r1), abs(c0 - c1)) >= 2 and not {7, 26} & set(b):
            return b[0]
    raise AssertionError("no two-block tissue with separate blocks")


def write_slide(d, copies, seed=11, family=False):
    """Write the punkst prep + fits for `copies` offset copies into d; return the config dict and the per-row copy index.
    family: program 25 at 0.25 over one block of a two-block tissue (a coarse family: its domain reaches the C1 floor, the bed
    averaged over both blocks does not)."""
    rng = np.random.default_rng(seed)
    S = section_design(rng)
    n1 = len(S["x"])
    lam1 = lam_of(S)
    lams = [lam1]
    if copies == 2:
        lams.append(lam1 * np.exp(rng.normal(0, 0.35, F)))      # per-gene batch effect on the copy
    cnt = np.concatenate([rng.poisson(l) for l in lams])
    cp = np.repeat(np.arange(copies), n1)
    x = np.concatenate([S["x"] + c * OFF for c in range(copies)])
    y = np.tile(S["y"], copies)
    keys = [f"{i:08x}" for i in range(len(x))]
    os.makedirs(d, exist_ok=True)
    with open(f"{d}/hex.txt", "w") as fh:
        for i in range(len(x)):
            nz = np.flatnonzero(cnt[i])
            fh.write(f"{keys[i]}\t{x[i]:.4f}\t{y[i]:.4f}\t{len(nz)}\t{cnt[i].sum()}\t" + "\t".join(f"{g} {cnt[i, g]}" for g in nz) + "\n")
    json.dump(dict(n_units=len(x), n_features=F, dictionary={f"g{g}": g for g in range(F)}), open(f"{d}/hex.json", "w"))
    with open(f"{d}/features.tsv", "w") as fh:
        fh.write("#feature\tcount\n" + "".join(f"g{g}\t{cnt[:, g].sum()}\n" for g in range(F)))
    lab = np.tile(S["lab"], copies)
    seeds = []
    for s in (1, 2, 3):
        flip = rng.random(n1) < 0.02
        noise = rng.integers(0, K, n1)
        ls = np.tile(np.where(flip, noise, S["lab"]), copies)
        p = f"{d}/k24_s{s}.results.tsv"
        with open(p, "w") as fh:
            fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(K))) + "\n")
            for i in range(len(x)):
                q = np.full(K, 0.01); q[ls[i]] = 0.77
                fh.write(f"{keys[i]}\t{x[i]:.4f}\t{y[i]:.4f}\t" + "\t".join(f"{v:.3f}" for v in q) + "\n")
        seeds.append(p)
    tis, strip = np.tile(S["tis"], copies), np.tile(S["strip"], copies)
    P = np.full((len(x), KF), 0.25 / (KF - 1))
    P[np.arange(len(x)), tis] = 0.75
    st = strip >= 0
    P[st] = 0.1 / (KF - 2); P[st, tis[st]] = 0.3; P[np.flatnonzero(st), 24 + strip[st]] = 0.6
    if family:
        fb = np.tile(S["blk"] == family_block(S), copies)
        P[fb, tis[fb]] = 0.5; P[fb, 25] = 0.25
    with open(f"{d}/fine.results.tsv", "w") as fh:
        fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(KF))) + "\n")
        for i in range(len(x)):
            fh.write(f"{keys[i]}\t{x[i]:.4f}\t{y[i]:.4f}\t" + "\t".join(f"{v:.5f}" for v in P[i]) + "\n")
    mass = ((P / P.sum(1, keepdims=True)) * cnt.sum(1)[:, None]).sum(0)
    B = np.vstack([S["base"], S["strip_p"]]).T * mass[None, :]    # genes x programs; column mass = theta x molecules (rho check)
    with open(f"{d}/fine.model.tsv", "w") as fh:
        fh.write("Feature\t" + "\t".join(map(str, range(KF))) + "\n")
        for g in range(F):
            fh.write(f"g{g}\t" + "\t".join(f"{v:.4f}" for v in B[g]) + "\n")
    kidx = {k: i for i, k in enumerate(keys)}

    def fit(hexr, metar, feat, k, sd, prefix):                  # mocked residue fit: the block label of every row
        rows = [l.split("\t", 3) for l in open(hexr)]
        os.makedirs(os.path.dirname(prefix), exist_ok=True)
        with open(f"{prefix}.results.tsv", "w") as fh:
            fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(k))) + "\n")
            for r in rows:
                q = np.full(k, 0.01); q[lab[kidx[r[0]]] % k] = 0.77
                fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t" + "\t".join(f"{v:.3f}" for v in q) + "\n")
        return f"{prefix}.results.tsv"

    cfg = dict(name="syn", out=f"{d}/out", hex="hex.txt", meta="hex.json", features="features.tsv",
               seeds=[{"results": os.path.basename(p)} for p in seeds],
               fine={"results": "fine.results.tsv", "model": "fine.model.tsv"}, lattice_um=PITCH, units_per_um=1.0,
               sections="auto", thin={"n_null": 2, "seed": 0}, punkst="/nonexistent/punkst",
               profile="pup_xenium5k")      # the assertions below were written for the pup defaults: that profile, named
    return cfg, cp, fit, x, y


def write_cfg(d, cfg, name="config.json"):
    p = os.path.join(d, name)
    json.dump(cfg, open(p, "w"), indent=1)
    return p


def run(cfg_path, fit, **kw):
    with QUIET(io.StringIO()):
        return TD.run(TD.load_config(cfg_path), fit=fit, log=lambda m: None, **kw)


def content(path):
    """Comparable content of an output: npz -> arrays, gz -> text, else bytes."""
    if path.endswith(".npz"):
        z = np.load(path)
        return {k: z[k].tolist() for k in z.files}
    if path.endswith(".gz"):
        return gzip.open(path, "rt").read()
    return open(path, "rb").read()


def outputs(root, skip=("STAGE.json",)):
    out = {}
    for dp, _, fs in os.walk(root):
        for f in fs:
            if f in skip or f.endswith(".lock") or f == "RUN.json":
                continue
            out[os.path.relpath(os.path.join(dp, f), root)] = os.path.join(dp, f)
    return out


def same_partition(a, b):
    """a and b label the same rows the same way up to a renaming (-1 = no label, kept as is)."""
    if not np.array_equal(a < 0, b < 0):
        return False
    pairs = set(zip(a[a >= 0].tolist(), b[b >= 0].tolist()))
    return len(pairs) == len({p[0] for p in pairs}) == len({p[1] for p in pairs})


def test_one_section(tmp):
    d = f"{tmp}/one"
    cfg, _, fit, _, _ = write_slide(d, 1)
    pa = write_cfg(d, dict(cfg, out="out_auto"), "auto.json")
    pn = write_cfg(d, dict(cfg, out="out_none", sections="none"), "none.json")
    with QUIET(io.StringIO()):
        errs, warns, _ = TD.dry_run(pa, log=lambda m: None)
    assert not errs, errs
    assert any("punkst" in w for w in warns), warns
    # no a23 block: the defaults (item 1 on, item 2 off) are neither run Amendment 23 defines, and dry-run says so
    assert any("neither the Amendment 22 identity run" in w and "specific=True, enrichment_remainder=False" in w
               for w in warns), warns
    run(pa, fit)
    run(pn, fit)
    oa, on = outputs(f"{d}/out_auto"), outputs(f"{d}/out_none")
    assert set(oa) == set(on), (set(oa) ^ set(on))
    for k in on:
        a_, n_ = content(oa[k]), content(on[k])
        if k == "coarse/coarse_inputs.npz":            # the one representational difference: ids (all 0) vs none
            assert set(a_.pop("sec")) == {0} and "sec" not in n_
        assert a_ == n_, f"one section: {k} differs between sections auto and none"
    kit = TD.read_marker(f"{d}/out_auto/kit")["info"]
    assert kit["cut"] is not None and kit["n_domains"] == NB * NB and kit["n_sections"] == 1, kit
    st = json.load(open(f"{d}/out_auto/home/STATUS.json"))
    assert st["specific"] is True and st["spec_min"] == 1, "Amendment 23 item 1 is on by default in the orchestrator"
    assert st["a24_exact"] is True and st["exact_alpha"] == 1e-6, "Amendment 24a is on by default with item 1"
    # the identity switch (a23.specific false) stales the home stage only: the other stages are reused as they are, and the
    # verdicts differ from the default run only by GENUINE -> INCONCLUSIVE (insufficient specific support)
    shutil.copytree(f"{d}/out_auto", f"{d}/out_id"); shutil.rmtree(f"{d}/out_id/home")
    pi = write_cfg(d, dict(cfg, out="out_id", a23={"specific": False}), "identity.json")
    msgs = []
    with QUIET(io.StringIO()):
        TD.run(TD.load_config(pi), fit=fit, log=msgs.append)
    assert sum("skipped" in m for m in msgs) == len(TD.STAGES) - 1, msgs
    import pandas as pd
    von, voff = (pd.read_csv(f"{d}/{o}/home/pair_verdicts.tsv", sep="\t") for o in ("out_auto", "out_id"))
    assert "specific_pass" in von.columns and "specific_pass" not in voff.columns
    assert json.load(open(f"{d}/out_id/home/STATUS.json"))["specific"] is False
    m = von.verdict != voff.verdict
    assert (voff.verdict[m] == "GENUINE").all() and (von.verdict[m] == "INCONCLUSIVE").all(), von[m]
    thin = dict(json.load(open(f"{d}/out_auto/thin/summary.json")), kit_classes=sum(1 for _ in open(f"{d}/out_auto/kit/classes.tsv")) - 1)
    assert thin["n_sections"] == 1 and thin["admitted"] >= 2, thin
    units = [l.split("\t") for l in open(f"{d}/out_auto/thin/thin_units.tsv")][1:]
    assert {"24", "25"} <= {u[1] for u in units}, "both strips are fine units"
    return thin


def test_two_sections(tmp, one_kit_classes):
    d = f"{tmp}/two"
    cfg, cp, fit, x, y = write_slide(d, 2)
    p = write_cfg(d, cfg)
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(p, log=lambda m: None)
    assert not errs, errs
    run(p, fit)
    out = f"{d}/out"
    n1 = int((cp == 0).sum())
    ncl = sum(1 for _ in open(f"{out}/kit/classes.tsv")) - 1
    assert ncl == one_kit_classes, (ncl, one_kit_classes)          # the one-section class count: classes span both sections
    # sections: the two copies
    z = np.load(f"{out}/sections/sections.npz")
    sec = z["section"]
    assert np.array_equal(sec, cp), "sections auto: one section per copy"
    km = TD.read_marker(f"{out}/kit")["info"]
    assert km["cut"] is not None and km["n_sections"] == 2, km   # nearest neighbour within each section (Amendment 23 item 6)
    assert "nn_sections\t2" in open(f"{out}/kit/kit_report.txt").read()
    # an existing kit without nn_sections (Amendment 22's slide-wide rule) on this two-section slide: dry-run and the kit
    # stage warn; the kit built here (nn_sections 2) does not draw the warning
    shutil.copytree(f"{out}/kit", f"{d}/kit_a22")
    with open(f"{d}/kit_a22/kit_report.txt", "w") as fh:
        fh.write("".join(l for l in open(f"{out}/kit/kit_report.txt") if not l.startswith("nn_sections")))
    np.savetxt(f"{d}/sec_ids.txt", np.load(f"{out}/sections/sections.npz")["section"], fmt="%d")
    for kdir, ids, want in (("kit_a22", "sec_ids.txt", "the slide holds 2 sections"),
                            ("kit_a22", "auto", "if the slide holds several sections"), ("out/kit", "sec_ids.txt", None)):
        pk = write_cfg(d, dict(cfg, out="out_k22", kit=kdir, sections=ids), "kit22.json")
        with QUIET(io.StringIO()):
            errs_k, warns_k, _ = TD.dry_run(pk, log=lambda m: None)
        hit = [w for w in warns_k if "nn_sections" in w]
        assert not errs_k and (bool(hit) and want in hit[0] if want else not hit), (kdir, ids, errs_k, warns_k)
    msgs = []
    with QUIET(io.StringIO()):
        TD.run(TD.load_config(write_cfg(d, dict(cfg, out="out_k22", kit="kit_a22"), "kit22.json")), fit=fit,
               log=msgs.append, until="kit")
    assert any(m.startswith("WARNING kit: the slide holds 2 sections") for m in msgs), msgs
    for p_ in ("out_k22", "kit_a22", "sec_ids.txt", "kit22.json"):
        (shutil.rmtree if os.path.isdir(f"{d}/{p_}") else os.remove)(f"{d}/{p_}")
    # peel: both draws, the record draw, the same beds per section
    pm = TD.read_marker(f"{out}/peel")["info"]
    assert pm["record_draw"] == "draw1", pm                                   # identical draws (mocked fits): ties go to draw 1
    rows = {n: np.load(f"{out}/peel/draw{n}/peel_syn_rows.npz") for n in (1, 2)}
    assert np.array_equal(rows[1]["bed"], rows[2]["bed"]), "mocked fits: both draws give the same beds"
    bed, intis = rows[1]["bed"].astype(int), rows[1]["intissue"]
    assert np.array_equal(intis[:n1], intis[n1:]), "the per-section in-tissue cut keeps the same rows in both copies"
    assert same_partition(bed[:n1], bed[n1:]), "the same peel beds in both sections"
    assert np.array_equal(bed[:n1], bed[n1:]), "one tissue, one bed across sections (classes slide-wide, NN within sections)"
    # coarse: section ids on the fine rows agree with the hex rows; the same coarse domains per section
    cz = np.load(f"{out}/coarse/coarse_inputs.npz")
    cxy, csec, cdom = cz["xy"], cz["sec"], cz["coarse_dom"]
    assert np.array_equal(csec, (cxy[:, 0] >= OFF - 300).astype(int)), "coarse rows: section ids by position"
    a, b = csec == 0, csec == 1
    assert np.allclose(cxy[b] - [OFF, 0], cxy[a]), "fine rows in copy order"
    assert same_partition(cdom[a], cdom[b]), "the same coarse domains in both sections"
    # thin: two sections; the same fine units per section; unit and fragment rows carry their position's section
    summ = json.load(open(f"{out}/thin/summary.json"))
    assert summ["n_sections"] == 2, summ["n_sections"]
    units = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{out}/thin/thin_units.tsv").readlines()[1:]}
    asg = [l.rstrip("\n").split("\t") for l in gzip.open(f"{out}/thin/thin_assignments.tsv.gz", "rt").readlines()[1:]]
    per = {0: set(), 1: set()}
    by_unit = {}
    for xs, ys, u in asg:
        xv = float(xs); s = int(xv >= OFF - 300)
        by_unit.setdefault(u, set()).add(s)
        per[s].add((units[u], round(xv - s * OFF, 2), ys))
    assert all(len(v) == 1 for v in by_unit.values()), "a fine unit lies in one section"
    assert per[0] and per[0] == per[1], "the same fine units (program, hexagons) in both sections"
    assert {"24", "25"} <= {p_ for p_, _, _ in per[0]}, "both strips are fine units in each section"
    for l in gzip.open(f"{out}/thin/fragment_assignments.tsv.gz", "rt").readlines()[1:]:
        xs, _, _, s = l.rstrip("\n").split("\t")
        assert int(s) == int(float(xs) >= OFF - 300), "fragment rows carry their position's section"
    # home: the census used the same section ids, two sections
    cz_ = np.load(f"{out}/home/census/census.npz")
    assert cz_["n_rows"].tolist() == np.bincount(sec).tolist(), "home check: the census used the slide's section ids"
    st = json.load(open(f"{out}/home/STATUS.json"))
    assert st["n_sections"] == 2 and "home_kept" in st, st
    hv = open(f"{out}/home/home_verdicts.tsv").read().splitlines()
    assert hv[0].split("\t")[:3] == ["ds", "factor", "bed"] and len(hv) > 1, hv[:2]
    assert {"T24", "T25"} <= {r.split("\t")[2] for r in hv[1:]}, "each strip's own pair is in the home table"
    assert os.path.exists(f"{out}/home/region_composition.tsv") and os.path.exists(f"{out}/home/large_domains.tsv.gz")
    assert "large" in st["home_kept"], st
    from cartoagent_lite import td_figures
    figs = td_figures.run(TD.load_config(p), log=lambda *_: None)          # report only: draws from the finished outputs
    assert figs and all(os.path.getsize(f) > 0 for f in figs) and figs[0].endswith("figures/overview.png"), figs
    assert "background_flagged" in st and os.path.exists(f"{out}/home/background_flags.tsv"), st
    pl = pd.read_csv(f"{out}/home/fragment_pools_labelled.tsv", sep="\t")   # report only: kind / borderline / background per pool
    assert len(pl) == len(pd.read_csv(f"{out}/thin/fragment_pools.tsv", sep="\t")) and set(pl.kind) <= {"structure_fragments", "dispersed"}, pl
    # resume: everything skips; a changed config refuses
    msgs = []
    with QUIET(io.StringIO()):
        TD.run(TD.load_config(p), fit=fit, log=msgs.append)
    assert sum("skipped" in m for m in msgs) == len(TD.STAGES), msgs
    assert set(TD.status(TD.load_config(p)).values()) == {"done"}, TD.status(TD.load_config(p))
    p2 = write_cfg(d, dict(cfg, thin={"n_null": 3, "seed": 0}), "changed.json")
    st2 = TD.status(TD.load_config(p2))
    assert st2["thin"] == "stale" and st2["home"] == "stale" and st2["coarse"] == "done", st2
    # every switch / setting marks the stage that reads it stale (and only the stages after it)
    first_stale = {("a23", "molecules_report"): "coarse", ("a23", "enrichment_remainder"): "thin", ("a23", "specific"): "home",
                   ("a24", "exact"): "home",
                   ("home", "chunk"): "home", ("home", "rho_check"): "home", ("sections_gap_um", None): "sections",
                   ("sections_min_mm2", None): "sections", ("k", None): "kit", ("floor_area_um2", None): "peel"}
    for (k, sub), stage in first_stale.items():
        val = {"chunk": 1000, "rho_check": False, "specific": False, "exact": False}.get(sub, True) if sub else {"k": 23, "floor_area_um2": 5e4}.get(k, 50.0)
        c2 = dict(cfg, **{k: {sub: val}}) if sub else dict(cfg, **{k: val})
        st_ = TD.status(TD.load_config(write_cfg(d, c2, "toggle.json")))
        i = TD.STAGES.index(stage)
        before = [s_ for s_ in TD.STAGES[:i] if not (s_ == "sections" and stage == "kit")]
        assert st_[stage] == "stale" and all(st_[s_] == "done" for s_ in before), (k, sub, st_)
        assert all(st_[s_] == "stale" for s_ in TD.STAGES[i:] if TD.UPSTREAM[s_] or s_ == stage), (k, sub, st_)
    # Amendment 24a folds into the home key only while it acts: with item 1 off, a24.exact true or false is one key (a home
    # stage built before Amendment 24 keeps its key under 24a off)
    k_off = [TD.stage_key(TD.load_config(write_cfg(d, dict(cfg, a23={"specific": False}, **({"a24": {"exact": e}} if e is not None else {})),
                                                   "a24.json")), "home") for e in (None, True, False)]
    assert len(set(k_off)) == 1, k_off
    # seed models are read by no stage; a fit replaced in place (another size) is a change; a slide restored elsewhere is not
    c3 = dict(cfg, seeds=[{"results": s_["results"], "model": "nosuch.model.tsv"} for s_ in cfg["seeds"]])
    assert set(TD.status(TD.load_config(write_cfg(d, c3, "models.json"))).values()) == {"done"}
    d2 = f"{tmp}/two_moved"
    shutil.copytree(d, d2)
    assert set(TD.status(TD.load_config(f"{d2}/config.json")).values()) == {"done"}, "relative paths: the moved slide keeps its keys"
    with open(f"{d2}/fine.results.tsv", "a") as fh:
        fh.write("")
    open(f"{d2}/fine.model.tsv", "a").write("\n")
    st_m = TD.status(TD.load_config(f"{d2}/config.json"))
    assert st_m["peel"] == "done" and st_m["coarse"] == "stale" and st_m["home"] == "stale", st_m
    shutil.rmtree(d2)
    try:
        run(p2, fit)
        raise RuntimeError("a stage built from another config must refuse")
    except SystemExit as e:
        assert "different config" in str(e), e
    return summ


def test_draws_and_config(tmp):
    d = f"{tmp}/draws"
    cfg, _, fit, _, _ = write_slide(d, 1, seed=5)
    p = write_cfg(d, cfg)
    c = TD.load_config(p)
    run(p, fit, until="peel", draw=2)
    assert TD.read_marker(f"{c['out']}/peel/draw2") is not None and TD.read_marker(f"{c['out']}/peel") is None, \
        "one draw done: no draw of record yet"
    try:
        run(p, fit, only="coarse")
        raise RuntimeError("--only coarse without the peel stage must refuse")
    except SystemExit as e:
        assert "has not run" in str(e), e
    st_d = TD.status(c)
    assert st_d["peel.draw2"] == "done" and st_d["peel.draw1"] == "pending" and st_d["peel"] == "pending", st_d
    # an unfinished draw directory left by another config is refused, not resumed (its residue fits would be reused)
    os.makedirs(f"{c['out']}/peel/draw1/r1", exist_ok=True)
    json.dump({"key": "0000000000000000"}, open(f"{c['out']}/peel/draw1/.BUILDING.json", "w"))
    try:
        run(p, fit, until="peel", draw=1)
        raise RuntimeError("an unfinished build from another config must refuse")
    except SystemExit as e:
        assert "UNFINISHED" in str(e), e
    shutil.rmtree(f"{c['out']}/peel/draw1")
    run(p, fit, until="peel", draw=1)
    assert TD.read_marker(f"{c['out']}/peel")["info"]["record_draw"] == "draw1", "both draws done -> the draw of record"
    assert not os.path.exists(f"{c['out']}/peel/draw1/.BUILDING.json"), "a finished build drops its .BUILDING.json"
    # an existing kit, used as is: the same peel draw as the kit built from the seeds
    pk = write_cfg(d, dict(cfg, out="out_kit", kit="out/kit"), "kit.json")
    with QUIET(io.StringIO()):
        errs_k, warns_k, _ = TD.dry_run(pk, log=lambda m: None)
    assert not errs_k and any("used as is" in w for w in warns_k), (errs_k, warns_k)
    run(pk, fit, until="peel", draw=1)
    assert TD.read_marker(f"{d}/out_kit/kit")["info"]["source"].endswith("/out/kit")
    assert open(f"{d}/out_kit/kit/seeds.tsv").read() == open(f"{d}/out/kit/seeds.tsv").read(), "a copied kit keeps its seed record"
    ck = TD.load_config(pk); k0 = TD.stage_key(ck, "kit")          # an edited seed record stales the copied kit (Codex, 2b450c0)
    with open(f"{d}/out/kit/seeds.tsv", "a") as fh:
        fh.write("other\t/x\t1\t0\n")
    assert TD.stage_key(TD.load_config(pk), "kit") != k0, "seeds.tsv must be part of an existing kit's stage key"
    za, zb = np.load(f"{c['out']}/peel/draw1/peel_syn_rows.npz"), np.load(f"{d}/out_kit/peel/draw1/peel_syn_rows.npz")
    assert all(np.array_equal(za[k], zb[k]) for k in za.files), "the copied kit gives the same peel"
    # a declared lattice the hex rows do not have (a Stereo-seq slide without units_per_um): refused before the kit
    p9 = write_cfg(d, dict(cfg, out="out9", lattice_um=9.0), "l9.json")
    with QUIET(io.StringIO()):
        errs9, _, _ = TD.dry_run(p9, log=lambda m: None)
    assert any("measured pitch" in e for e in errs9), errs9
    for kw in (dict(only="sections"), dict(until="kit")):
        try:
            run(p9, fit, **kw)
            raise RuntimeError("a wrong lattice must stop")
        except SystemExit as e:
            assert "measured pitch" in str(e), e
    try:                                         # the kit reads the sections stage's ids (Amendment 23 item 6): it needs that stage
        run(p9, fit, only="kit")
        raise RuntimeError("--only kit without the sections stage must refuse")
    except SystemExit as e:
        assert "'sections' has not run" in str(e), e
    # NO-CLEAN-CUT: the same rows read as a 12 um lattice (floor 450 > every 324-hexagon block) under the single floor
    # (floor_descent false) -> the kit completes, the peel stops
    p12 = write_cfg(d, dict(cfg, out="out12", lattice_um=12.0, units_per_um=1.5, floor_descent=False), "l12.json")
    try:
        run(p12, fit)
        raise RuntimeError("a NO-CLEAN-CUT kit must stop the pipeline before the peel")
    except SystemExit as e:
        assert "NO-CLEAN-CUT" in str(e), e
    st12 = TD.status(TD.load_config(p12))
    assert st12["kit"] == "done" and st12["peel"] == "pending" and TD.read_marker(f"{d}/out12/kit")["info"]["cut"] is None, st12
    assert "floor_rung" not in open(f"{d}/out12/kit/kit_report.txt").read()
    # floor descent is in no stage key: the same kit stage under floor_descent true is refused (a single-floor NO-CLEAN-CUT
    # kit, PR #36's quail outcome), in run and in dry-run, with the keys unchanged
    p12d = write_cfg(d, dict(cfg, out="out12", lattice_um=12.0, units_per_um=1.5), "l12d.json")
    assert TD.stage_key(TD.load_config(p12d), "kit") == TD.stage_key(TD.load_config(p12), "kit")
    try:
        run(p12d, fit)
        raise RuntimeError("a single-floor NO-CLEAN-CUT kit must be refused under floor descent")
    except SystemExit as e:
        assert "single-floor rule" in str(e) and "move" in str(e), e
    with QUIET(io.StringIO()):
        _, w12, _ = TD.dry_run(p12d, log=lambda m: None)
    assert any("single-floor rule" in w and "run refuses" in w for w in w12), w12
    pkk = write_cfg(d, dict(cfg, out="out12k", lattice_um=12.0, units_per_um=1.5, kit="out12/kit"), "l12k.json")
    try:                                          # the same rule on an existing kit given as `kit`
        run(pkk, fit, until="kit")
        raise RuntimeError("an existing single-floor NO-CLEAN-CUT kit must be refused under floor descent")
    except SystemExit as e:
        assert "single-floor rule" in str(e) and "rebuild that kit" in str(e), e
    # floor descent on (the default): the 12 um kit steps down to 225 hexagons (rung 1), cuts, and stops before the peel
    # until descended_kit_proceed; the same kit under floor_descent false is refused
    p12e = write_cfg(d, dict(cfg, out="out12e", lattice_um=12.0, units_per_um=1.5), "l12e.json")
    try:
        run(p12e, fit)
        raise RuntimeError("a descended kit must stop before the peel without descended_kit_proceed")
    except SystemExit as e:
        assert "descended to rung 1 (225 hexagons)" in str(e) and "class_sections.tsv" in str(e), e
    ki = TD.read_marker(f"{d}/out12e/kit")["info"]
    assert ki["floor_rung"] == 1 and ki["floor"] == 225 and ki["cut"] is not None, ki
    assert os.path.exists(f"{d}/out12e/kit/class_sections.tsv") and os.path.exists(f"{d}/out12e/kit/class_seed_ari.tsv")
    st12e = TD.status(TD.load_config(p12e))
    assert st12e["kit"] == "done" and st12e["peel.draw1"] == "pending", st12e
    p12f = write_cfg(d, dict(cfg, out="out12e", lattice_um=12.0, units_per_um=1.5, floor_descent=False), "l12f.json")
    try:
        run(p12f, fit)
        raise RuntimeError("a descended kit must be refused under the single floor")
    except SystemExit as e:
        assert "built under floor descent (floor_rung 1)" in str(e), e
    # descended_kit_proceed: the peel runs at the KIT's integer floor (9 um at 2 units/um: 800 / 400 / 200 hexagons, the
    # 324-hexagon blocks first reach rung 2); a second rounding of the area could differ by one (12 um rung 2 sits on 112.5)
    from cartoagent_lite import kit as K_, peel as P_
    assert K_.area_floor(12.0, K_.kit_params("pup_xenium5k")["area_floor_um2"] / 4, profile="pup_xenium5k") == 113
    p9d = write_cfg(d, dict(cfg, out="out9d", lattice_um=9.0, units_per_um=2.0, descended_kit_proceed=True), "l9d.json")
    p9n = write_cfg(d, dict(cfg, out="out9d", lattice_um=9.0, units_per_um=2.0, descended_kit_proceed=False), "l9n.json")
    with QUIET(io.StringIO()):
        _, w9, _ = TD.dry_run(p9d, log=lambda m: None)
    assert any("without a ruling" in w for w in w9), w9
    seen, orig_run = [], P_.run
    def spy(*a, **kw):
        seen.append(kw.get("floor_hex"))
        return orig_run(*a, **kw)
    P_.run = spy
    try:
        run(p9d, fit, until="peel", draw=1)
    finally:
        P_.run = orig_run
    try:                                          # a cached draw must not carry the peel past descended_kit_proceed false
        run(p9n, fit, until="peel", draw=1)
        raise RuntimeError("a cached descended peel draw was reused without descended_kit_proceed")
    except SystemExit as e:
        assert "descended to rung" in str(e), e
    k9 = TD.read_marker(f"{d}/out9d/kit")["info"]
    assert k9["floor_rung"] == 2 and k9["floor"] == 200 and seen == [200], (k9, seen)
    rounds = open(f"{d}/out9d/peel/draw1/peel_syn_rounds.tsv").read()
    assert TD.read_marker(f"{d}/out9d/peel/draw1") is not None and rounds, "the peel ran on the descended kit"
    # config validation and dry-run errors
    for bad, msg in ((dict(cfg, bogus=1), "unknown keys"), (dict(cfg, floor_descent="yes"), "floor_descent is true / false"),
                     (dict(cfg, descended_kit_proceed=1), "descended_kit_proceed is true / false"), ({k: v for k, v in cfg.items() if k != "fine"}, "missing required"),
                     (dict(cfg, seeds=cfg["seeds"][:2]), "three"), (dict(cfg, a23={"specific": "yes"}), "true / false"),
                     (dict(cfg, a24={"exact": 1}), "a24: switches are true / false"), (dict(cfg, a24={"rare": True}), "a24: unknown"),
                     (dict(cfg, noise={"knownnoise": "x.tsv"}), "noise: unknown")):
        try:
            TD.load_config(write_cfg(d, bad, "bad.json"))
            raise RuntimeError(f"config must be refused: {msg}")
        except ValueError as e:
            assert msg in str(e), (msg, e)
    open(f"{d}/noise.tsv", "w").write("fac\n1\n")
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(write_cfg(d, dict(cfg, seeds=[{"results": "fine.results.tsv"}] * 3, noise={"known_noise": "noise.tsv"},
                                                     sections="nosuch.txt"), "bad.json"), log=lambda m: None)
    assert any("not a K = 24" in e for e in errs) and any("noise.known_noise" in e for e in errs) \
        and any("sections: missing" in e for e in errs), errs
    lines = open(f"{d}/fine.results.tsv").read().split("\n", 1)          # program ids that are not 0..K-1
    open(f"{d}/fine_ids.results.tsv", "w").write("#random_key\tx\ty\t" + "\t".join(str(i + 1) for i in range(KF)) + "\n" + lines[1])
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(write_cfg(d, dict(cfg, fine={"results": "fine_ids.results.tsv", "model": "fine.model.tsv"}), "bad.json"),
                                log=lambda m: None)
    assert any("0..K-1" in e for e in errs), errs
    with QUIET(io.StringIO()):
        rc = TD.main(["dry-run", "--config", p])
    assert rc == 0
    with QUIET(io.StringIO()):                    # the single floor is a deliberate, warned choice
        _, wf, _ = TD.dry_run(write_cfg(d, dict(cfg, floor_descent=False), "nofd.json"), log=lambda m: None)
    assert any("frozen single-floor rule (PR #36 behaviour)" in w for w in wf), wf
    notes = []
    with QUIET(io.StringIO()):
        TD.dry_run(p, log=notes.append)
    assert any(n.startswith("kit floor: rung 0 = 200 hexagons") and "smallest section (11664 hexagons)" in n
               and "descends to AREA_FLOOR/2, /4 (100, 50 hexagons)" in n for n in notes), notes


# PR #36 (9948d8b) STAGE_KEYS and stage_key document, frozen here: the floor-descent keys must not move a single stage key
PR36_STAGE_KEYS = {
    "sections": ("hex", "sections", "sections_gap_um", "sections_min_mm2", "lattice_um", "units_per_um"),
    "kit": ("name", "hex", "features", "seeds", "lattice_um", "units_per_um", "k"),
    "peel": ("name", "meta", "fit_features", "seeds", "floor_area_um2", "record", "k"),
    "coarse": ("fine", "a23.molecules_report"),
    "thin": ("fine", "thin", "a23.enrichment_remainder"),
    "home": ("name", "features", "fine", "noise", "a23.specific", "home"),
}


PR36_PROFILE_MODULES = {"sections": ("sections",), "kit": ("kit",), "peel": ("peel", "kit", "sections"),
                        "coarse": ("thin_tier", "kit"), "thin": ("thin_tier", "sections"),
                        "home": ("home_check", "thin_tier", "sections")}


def pr36_stage_key(cfg, stage, draw=None):
    import hashlib
    if stage == "kit" and cfg.get("kit"):
        own = {"kit": {f: TD._fingerprint(cfg, os.path.join(cfg["kit"], f)) for f in TD.KIT_FILES
                       if os.path.exists(os.path.join(cfg["kit"], f))}}
    else:
        own = {k: TD._fingerprint(cfg, TD._get(cfg, k)) for k in PR36_STAGE_KEYS[stage]}
    if stage == "home" and TD.a24_exact(cfg):
        own["a24.exact"] = True
    # fix round 1 item 10 (2026-10-28), the one allowed expected-value change: every key now also folds in the declared values of
    # the profile fragments the stage reads, so the PR #36 document gains own["profile"] (computed here from the fragments)
    pd_ = cfg["profile"].to_dict()
    own["profile"] = {m: {k: e["value"] for k, e in sorted(pd_.get(m, {}).items())} for m in PR36_PROFILE_MODULES[stage]}
    up = [[pr36_stage_key(cfg, u), TD.build_id(cfg, u)] for u in TD.upstream(cfg, stage)]
    doc = dict(stage=stage, own=own, up=up, draw=draw)
    if stage == "peel" and draw is None:
        doc["draws"] = [TD.build_id(cfg, "peel", n) for n in TD.DRAWS]
    return hashlib.sha256(json.dumps(doc, sort_keys=True).encode()).hexdigest()[:16]


def test_stage_keys_unchanged(tmp):
    """Every stage key (and both draws') of the finished one- and two-section runs: the same with the floor-descent keys absent,
    set to their defaults, set off / on, and against the PR #36 key document; and the finished runs still resume (skip)."""
    assert TD.STAGE_KEYS == PR36_STAGE_KEYS
    for d, name in ((f"{tmp}/one", "auto.json"), (f"{tmp}/two", "config.json")):
        raw = json.load(open(f"{d}/{name}"))
        variants = [raw, dict(raw, floor_descent=True, descended_kit_proceed=False),
                    dict(raw, floor_descent=False, descended_kit_proceed=True)]
        keys = []
        for i, v in enumerate(variants):
            c = TD.load_config(write_cfg(d, v, f"keys{i}.json"))
            keys.append([TD.stage_key(c, s) for s in TD.STAGES] + [TD.stage_key(c, "peel", n) for n in TD.DRAWS])
        c0 = TD.load_config(f"{d}/{name}")
        head = [pr36_stage_key(c0, s) for s in TD.STAGES] + [pr36_stage_key(c0, "peel", n) for n in TD.DRAWS]
        assert keys[0] == keys[1] == keys[2] == head, (d, keys, head)
        assert all(TD.build_id(c0, s) for s in TD.STAGES), "keys compared on finished runs (upstream build ids folded in)"
        msgs = []
        with QUIET(io.StringIO()):
            TD.run(TD.load_config(f"{d}/keys1.json"), log=msgs.append)
        assert sum("skipped" in m for m in msgs) == len(TD.STAGES), msgs


def test_profile_in_stage_keys(tmp):
    """Fix round 1 item 10: a profile edit stales exactly the stages that read the edited fragment (and, through the upstream
    keys, everything after them); a provenance-only edit stales nothing; a fully specified config with no profile does not get
    the pup's keys."""
    from cartoagent_lite import profiles
    assert TD.STAGE_PROFILE_MODULES == PR36_PROFILE_MODULES
    d = f"{tmp}/one"
    raw = json.load(open(f"{d}/auto.json"))
    base = TD.load_config(f"{d}/auto.json")
    pup = profiles.load("pup_xenium5k").to_dict()

    def keys_with(module, key, value=None, provenance=None):
        pdir = f"{tmp}/prof_{module}_{key}_{provenance is not None}"
        shutil.copytree(profiles.load("pup_xenium5k").path, pdir, dirs_exist_ok=True)
        frag = json.load(open(f"{pdir}/{module}.json"))
        if value is not None:
            frag[key]["value"] = value
        if provenance is not None:
            frag[key]["provenance"] = provenance
        json.dump(frag, open(f"{pdir}/{module}.json", "w"))
        c = TD.load_config(write_cfg(d, dict(raw, profile=pdir), f"pk_{module}_{key}.json"))
        return {s: TD.stage_key(c, s) for s in TD.STAGES}

    k0 = {s: TD.stage_key(base, s) for s in TD.STAGES}
    for module, key, value, first in (("thin_tier", "c1_abs", pup["thin_tier"]["c1_abs"]["value"] + 0.05, "coarse"),
                                      ("kit", "gap_ratio", pup["kit"]["gap_ratio"]["value"] * 1.5, "kit"),
                                      ("home_check", "rho_min", pup["home_check"]["rho_min"]["value"] + 0.05, "home")):
        k1 = keys_with(module, key, value)
        moved = [s for s in TD.STAGES if k1[s] != k0[s]]
        assert moved == list(TD.STAGES[TD.STAGES.index(first):]), (module, key, moved)
    assert keys_with("kit", "gap_ratio", provenance="DRAFT: reworded only") == k0, "a provenance edit staled a stage"
    full = dict({k: v for k, v in raw.items() if k != "profile"}, k=base["k"], units_per_um=base["units_per_um"],
                floor_area_um2=base["floor_area_um2"], sections_gap_um=base["sections_gap_um"],
                sections_min_mm2=base["sections_min_mm2"], floor_descent=base["floor_descent"],
                descended_kit_proceed=base["descended_kit_proceed"], kit_nn_run_wide=base["kit_nn_run_wide"],
                presence_rule=base["presence_rule"], a23=base["a23"], a24=base["a24"], thin=base["thin"], home=base["home"])
    noprof = TD.load_config(write_cfg(d, full, "noprof.json"))
    assert noprof["profile"].name == "none"
    assert all(TD.stage_key(noprof, s) != k0[s] for s in TD.STAGES), "a no-profile config got the pup's keys"
    assert all(TD.stage_key(dict(noprof, profile=base["profile"]), s) == k0[s] for s in TD.STAGES), "not only the profile differs"


def test_pre_profile_keys(tmp):
    """A run built before PR #58 (markers keyed without own["profile"]) stays current while the profile declares the pre-sweep
    constants (user ruling 2026-10-28): status done and a resume skips every stage; one edited value stales it."""
    d = f"{tmp}/one"
    raw = json.load(open(f"{d}/auto.json"))
    c = TD.load_config(f"{d}/auto.json")
    old = {}
    for s in TD.STAGES:                          # rewrite every marker with its pre-PR #58 key (upstream first: keys fold build ids)
        for n in ((None,) + tuple(TD.DRAWS) if s == "peel" else (None,)):
            md = TD._marker_dir(c, s, n)
            m = TD.read_marker(md)
            old[md] = dict(m)
            m["key"] = TD.stage_key(c, s, n, pre_profile=True)
            assert m["key"] != TD.stage_key(c, s, n)
            TD._write_marker(md, m)
    try:
        assert set(TD.status(c).values()) == {"done"}, TD.status(c)
        msgs = []
        with QUIET(io.StringIO()):
            TD.run(c, log=msgs.append)
        assert sum("skipped" in m for m in msgs) == len(TD.STAGES), msgs
        from cartoagent_lite import profiles
        pdir = f"{tmp}/prof_pre_edit"
        shutil.copytree(profiles.load("pup_xenium5k").path, pdir, dirs_exist_ok=True)
        frag = json.load(open(f"{pdir}/kit.json"))
        frag["gap_ratio"]["value"] *= 1.5
        json.dump(frag, open(f"{pdir}/kit.json", "w"))
        ce = TD.load_config(write_cfg(d, dict(raw, profile=pdir), "pre_edit.json"))
        assert set(TD.status(ce).values()) == {"stale"}, TD.status(ce)
    finally:
        for md, m in old.items():
            TD._write_marker(md, m)


def test_a23_controls_family(tmp):
    """Every Amendment 23 switch on, a controls file and a coarse family: each reaches its stage's output."""
    d = f"{tmp}/a23"
    cfg, _, fit, _, _ = write_slide(d, 1, family=True)
    open(f"{d}/controls.tsv", "w").write("factor\tbed\trole\n24\tT24\tpos\n25\tT25\tpos\n0\tT24\tneg\n")
    p = write_cfg(d, dict(cfg, a23={k: True for k in TD.A23_KEYS}, noise={"controls": "controls.tsv"}))
    msgs = []
    with QUIET(io.StringIO()):
        errs, warns, _ = TD.dry_run(p, log=msgs.append)
    assert not errs and not any("Amendment 23" in w for w in warns), (errs, warns)   # items 1 and 2 on = the frozen A23 run
    assert any(m.startswith("a23:") and "the frozen A23 run" in m for m in msgs), msgs
    run(p, fit)
    out = f"{d}/out"
    assert json.load(open(f"{out}/thin/summary.json"))["enrichment_reference"] == "section-remainder"
    assert os.path.exists(f"{out}/thin/thin_units_extra.tsv"), "molecules_report: the coarse stage passed the hex file"
    fam = gzip.open(f"{out}/thin/coarse_family.tsv.gz", "rt").read().splitlines()
    assert len(fam) > 1 and {r.split("\t")[2] for r in fam[1:]} == {"25"}, fam[:3]
    import pandas as pd
    pv = pd.read_csv(f"{out}/home/pair_verdicts.tsv", sep="\t")
    assert {"specific_testable", "specific_pass", "specific_poisson"} <= set(pv.columns), "specific: the verdict step ran with item 1 + 24a"
    assert any(m.startswith("a24: exact=True") and "acts" in m for m in msgs), msgs
    ctl = {(int(r.factor), r.bed): r.is_control for r in pv.itertuples() if isinstance(r.is_control, str)}
    assert ctl == {(24, "T24"): "pos", (25, "T25"): "pos", (0, "T24"): "neg"}, ctl
    hv = pd.read_csv(f"{out}/home/home_verdicts.tsv", sep="\t")
    assert set(hv.ds) == {"syn"} and "CF25" in set(hv.bed) and (hv[hv.bed == "CF25"].tier == "coarse").all(), hv
    st = json.load(open(f"{out}/home/STATUS.json"))
    assert st["specific"] is True and st["rho_min"] == 0.9, st
    # the identity switch: specific false -> the Amendment 21 / 22 verdicts (no specific columns), and dry-run says so
    pi = write_cfg(d, dict(cfg, out="out_id", a23={"specific": False}, noise={"controls": "controls.tsv"}), "identity.json")
    with QUIET(io.StringIO()):
        errs, warns, _ = TD.dry_run(pi, log=lambda m: None)
    assert not errs and any("specific=False" in w and "Amendment 22 identity run" in w for w in warns), warns
    run(pi, fit)
    pv_id = pd.read_csv(f"{d}/out_id/home/pair_verdicts.tsv", sep="\t")
    assert "specific_testable" not in pv_id.columns and json.load(open(f"{d}/out_id/home/STATUS.json"))["specific"] is False
    # 24a off (a24.exact false, item 1 on): the Amendment 23 verdicts -- specific columns without specific_poisson; 24a can only
    # turn INCONCLUSIVE (insufficient specific support) into GENUINE
    p23 = write_cfg(d, dict(cfg, out="out_a23", a23={k: True for k in TD.A23_KEYS}, a24={"exact": False},
                            noise={"controls": "controls.tsv"}), "a23only.json")
    msgs = []
    with QUIET(io.StringIO()):
        TD.dry_run(p23, log=msgs.append)
    assert any(m.startswith("a24: exact=False") and "Amendment 23 verdicts" in m for m in msgs), msgs
    run(p23, fit)
    p23v = pd.read_csv(f"{d}/out_a23/home/pair_verdicts.tsv", sep="\t")
    assert "specific_pass" in p23v.columns and "specific_poisson" not in p23v.columns
    assert json.load(open(f"{d}/out_a23/home/STATUS.json"))["a24_exact"] is False
    m = p23v.merge(pv, on=["factor", "bed"], suffixes=("_23", "_24"))
    ch = m[m.verdict_23 != m.verdict_24]
    assert ((ch.verdict_23 == "INCONCLUSIVE") & (ch.verdict_24 == "GENUINE")).all(), ch


def test_resume_integrity(tmp):
    """Resume trusts nothing it has not checked (Codex review of PR #36, findings 1, 2, 3, 10): a same-size edit of an input
    stales its stages (content digests); a deleted or truncated output marks its stage DAMAGED and the run refuses, while a
    byte-identical copy with a new mtime stays done; an upstream rebuilt with different outputs stales every consumer; a peel
    draw built under another config is never compared with a current one."""
    d = f"{tmp}/integ"
    cfg, _, fit, _, _ = write_slide(d, 1)                       # the inputs of test_one_section, byte for byte
    shutil.copytree(f"{tmp}/one/out_auto", f"{d}/out")
    p = write_cfg(d, cfg)
    c = TD.load_config(p)
    assert set(TD.status(c).values()) == {"done"}, TD.status(c)
    m = TD.read_marker(f"{d}/out/thin")
    assert m["build"] == TD.manifest_build_id(m["manifest"]) and "thin_units.tsv" in m["manifest"], sorted(m)
    # (2) a same-size edit of an input (one digit of the program model) stales the stages that read it
    raw = open(f"{d}/fine.model.tsv", "rb").read()
    i = raw.index(b"\n") + 1 + raw[raw.index(b"\n") + 1:].index(b".") + 1
    edited = raw[:i] + (b"1" if raw[i:i + 1] != b"1" else b"2") + raw[i + 1:]
    assert len(edited) == len(raw)
    open(f"{d}/fine.model.tsv", "wb").write(edited)
    st = TD.status(TD.load_config(p))
    assert st["peel"] == "done" and st["coarse"] == st["thin"] == st["home"] == "stale", st
    open(f"{d}/fine.model.tsv", "wb").write(raw)
    assert set(TD.status(TD.load_config(p)).values()) == {"done"}
    # (10) a truncated or deleted output: DAMAGED, and the run refuses instead of skipping; the same bytes rewritten (new
    # mtime, e.g. a copy that did not keep it) are still done
    pv = f"{d}/out/home/pair_verdicts.tsv"
    keep = open(pv, "rb").read()
    open(pv, "wb").write(keep[: len(keep) // 2])
    assert TD.status(TD.load_config(p))["home"] == "damaged"
    try:
        run(p, fit)
        raise RuntimeError("a damaged stage must refuse")
    except SystemExit as e:
        assert "DAMAGED" in str(e) and "pair_verdicts.tsv" in str(e), e
    with QUIET(io.StringIO()):
        _, warns, _ = TD.dry_run(p, log=lambda m_: None)
    assert any("home is DAMAGED" in w for w in warns), warns
    open(pv, "wb").write(keep)
    os.utime(pv, ns=(1, 1))
    assert TD.status(TD.load_config(p))["home"] == "done"
    os.remove(f"{d}/out/thin/thin_units.tsv")
    try:
        run(p, fit, only="home")
        raise RuntimeError("--only home on a damaged thin stage must refuse")
    except SystemExit as e:
        assert "'thin' is DAMAGED" in str(e) and "thin_units.tsv missing" in str(e), e
    shutil.copy2(f"{tmp}/one/out_auto/thin/thin_units.tsv", f"{d}/out/thin/thin_units.tsv")
    assert set(TD.status(TD.load_config(p)).values()) == {"done"}
    # (3a) a stage other than the peel lost and rebuilt under the same config with outputs that differ (on a real slide: another
    # CARTOAGENT_LITE_COMMIT): only its build id changes, not its config key, so home is stale through the folded build id alone
    tbody = TD.BODIES["thin"]

    def thin_rebuilt(cfg_, out, log):
        info = tbody(cfg_, out, log)
        open(os.path.join(out, "thin_units.tsv"), "a").write("# rebuilt\n")
        return info
    shutil.rmtree(f"{d}/out/thin")
    TD.BODIES["thin"] = thin_rebuilt
    try:
        run(p, fit, until="thin")
    finally:
        TD.BODIES["thin"] = tbody
    assert TD.read_marker(f"{d}/out/thin")["build"] != TD.read_marker(f"{tmp}/one/out_auto/thin")["build"]
    st = TD.status(TD.load_config(p))
    assert st["coarse"] == st["thin"] == "done" and st["home"] == "stale", st
    try:
        run(p, fit)
        raise RuntimeError("home on a rebuilt thin stage must refuse")
    except SystemExit as e:
        assert "home" in str(e) and "upstream build" in str(e), e
    shutil.rmtree(f"{d}/out/thin"); shutil.copytree(f"{tmp}/one/out_auto/thin", f"{d}/out/thin")
    assert set(TD.status(TD.load_config(p)).values()) == {"done"}
    # (3) the peel lost and rebuilt under the same config with outputs that differ (on a real slide: punkst residue fits run
    # again, e.g. with another thread count; simulated here by a draw body that also writes one more line, since the synthetic
    # peel stops before any residue fit): the consumers' keys carry the peel's build id, so coarse, thin and home are stale and
    # the run refuses instead of skipping on outputs made from the lost peel
    body = TD.stage_peel_draw

    def rebuilt(cfg_, out, log, fit_):
        info = body(cfg_, out, log, fit_)
        open(os.path.join(out, "peel_syn_rounds.tsv"), "a").write("# rebuilt\n")
        return info
    shutil.rmtree(f"{d}/out/peel")
    TD.stage_peel_draw = rebuilt
    try:
        run(p, fit, until="peel")
    finally:
        TD.stage_peel_draw = body
    assert TD.read_marker(f"{d}/out/peel/draw1")["build"] != TD.read_marker(f"{tmp}/one/out_auto/peel/draw1")["build"]
    st = TD.status(TD.load_config(p))
    assert st["peel"] == "done" and st["coarse"] == st["thin"] == st["home"] == "stale", st
    try:
        run(p, fit)
        raise RuntimeError("consumers of a rebuilt upstream must refuse")
    except SystemExit as e:
        assert "coarse" in str(e) and "upstream build" in str(e), e
    # (1) draw 1 built under one config, the floor then changed and draw 2 run: draw 1 is stale and the draw of record is not
    # chosen (no peel marker), whatever --draw says
    po = write_cfg(d, dict(cfg, out="out_d"), "d_a.json")
    run(po, fit, until="peel", draw=1)
    pb = write_cfg(d, dict(cfg, out="out_d", floor_area_um2=5e4), "d_b.json")
    try:
        run(pb, fit, until="peel", draw=2)
        raise RuntimeError("a stale draw 1 must not be compared with the current draw 2")
    except SystemExit as e:
        assert "draw1" in str(e) and "STALE" in str(e), e
    assert TD.read_marker(f"{d}/out_d/peel") is None, "no draw of record from a stale draw"
    st = TD.status(TD.load_config(pb))
    assert st["peel.draw1"] == "stale" and st["peel.draw2"] == "done" and st["peel"] == "pending", st
    try:
        run(pb, fit, only="coarse")
        raise RuntimeError("--only coarse without a current peel must refuse")
    except SystemExit as e:
        assert "has not run" in str(e), e


def test_presence_rule_key(tmp):
    """presence_rule: absent == "3x" (the pre-v1 record, the orchestrator default) on every stage key; "v1" changes the home key
    only (its outputs change: kept = program supported); any other value refuses."""
    d = f"{tmp}/one"
    raw = json.load(open(f"{d}/auto.json"))
    c0 = TD.load_config(f"{d}/auto.json")
    c3 = TD.load_config(write_cfg(d, dict(raw, presence_rule="3x"), "pr3.json"))
    cv = TD.load_config(write_cfg(d, dict(raw, presence_rule="v1"), "prv1.json"))
    from cartoagent_lite import profiles
    assert c0["presence_rule"] == "3x" == profiles.load("pup_xenium5k").get("tissue_domains", "presence_rule") \
        and cv["presence_rule"] == "v1"
    for s in TD.STAGES:
        same = TD.stage_key(c0, s) == TD.stage_key(c3, s)
        assert same, s
        assert (TD.stage_key(c0, s) == TD.stage_key(cv, s)) == (s != "home"), s
    try:
        TD.load_config(dict(raw, presence_rule="relcap"))
        raise AssertionError("an unknown presence_rule was accepted")
    except ValueError as e:
        assert "presence_rule" in str(e), e


def test_td_figures_units():
    """Fix round 2 item 4: td_figures.run_files has no 1.0 units default: None = the profile's thin_tier.units_per_um
    (MOSTA 2.0), neither refuses (ProfileRequired) before any file is read."""
    from cartoagent_lite import profiles
    from cartoagent_lite import td_figures as F
    try:
        F.run_files("no_rows.npz", "no_beds.tsv", "no_home", "no_out", "x", 18.0)
    except profiles.ProfileRequired as e:
        assert "thin_tier.units_per_um" in str(e), e
    else:
        raise AssertionError("run_files with no units and no profile must refuse")

    class Stop(Exception):
        pass
    seen, keep = {}, (F.load, F.names, F.hex_raster)
    z = np.zeros(3)
    F.load = lambda *a: dict(x=z, y=z, region=z, large=z, small=z, tissue=z, rescued=z)
    F.names = lambda *a: {}

    def raster(x, y, arrs, pitch, upu, orient):
        seen.update(pitch=pitch, upu=upu)
        raise Stop
    F.hex_raster = raster
    tmp = tempfile.mkdtemp()
    try:
        F.run_files("r", "b", "h", tmp, "x", 18.0, profile="mosta_stereoseq")
    except Stop:
        pass
    finally:
        F.load, F.names, F.hex_raster = keep
        shutil.rmtree(tmp)
    assert seen == dict(pitch=36.0, upu=2.0), seen


def main():
    test_td_figures_units()
    tmp = tempfile.mkdtemp()
    try:
        s1 = test_one_section(tmp)
        s2 = test_two_sections(tmp, s1["kit_classes"])
        test_stage_keys_unchanged(tmp)
        test_profile_in_stage_keys(tmp)
        test_pre_profile_keys(tmp)
        test_presence_rule_key(tmp)
        test_draws_and_config(tmp)
        test_resume_integrity(tmp)
        test_a23_controls_family(tmp)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_tissue_domains: one section auto == none on every output ({s1['admitted']} fine units); two offset copies -> "
          f"two sections with the same peel beds, coarse domains and fine units ({s2['admitted']} = 2 x {s2['admitted'] // 2}) and "
          f"consistent section ids through census; resume skips, a changed config refuses, every setting stales its stage; "
          f"relative keys survive a move; draws run apart and an unfinished foreign draw refuses; an existing kit replays; a "
          f"wrong lattice stops; NO-CLEAN-CUT stops before the peel; floor descent: a descended kit stops before the peel unless "
          f"descended_kit_proceed (then the peel takes the kit's floor), a kit built under the other floor rule refuses, every "
          f"stage key unchanged (PR #36 document); config and dry-run errors; A23 switches, controls and a "
          f"coarse family reach their outputs; resume: a same-size input edit stales, a damaged output refuses, a rebuilt "
          f"upstream stales its consumers, a stale draw is never compared")


if __name__ == "__main__":
    main()
