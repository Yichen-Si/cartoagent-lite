#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite with cartoagent_lite/tree_route.py and the `regions` hook of cartoagent_lite/tissue_domains.py. OFFLINE:
#   the synthetic slide of tests/test_tissue_domains.py, mocked residue fits, no punkst. SKIPS (exit 0) when numpy/scipy/pandas
#   are absent.
"""Config `regions` (tissue regions in place of the peel) and the tree arm (cartoagent_lite.tree_route) on the synthetic slide of
test_tissue_domains (home.chunk 4000).

  - identity: a regions config pointing at arm A's own draw-of-record files gives arm A's coarse_inputs.npz, thin_units.tsv and
    home_verdicts.tsv, with no peel directory; status shows the peel as replaced
  - regions from the tissue map (two offset copies, bed = tissue id): every class has coarse domains in both sections, a census
    bed P<b> and a region_composition row
  - keys: STAGE_KEYS and every key without `regions` are PR #36's; with `regions` the sections / kit keys are unchanged and the
    coarse / thin / home keys move; a same-size edit of the beds file stales coarse
  - refusals: an in-tissue-only rows file (names the missing count), a bed missing from the beds file, --only peel / --draw,
    `regions` with one key
  - end to end (cartoagent_lite.tree_regions): seed results relabelled by TISSUE and K = 24 seed models (factor t = tissue t's
    profile) -> tree_route.run writes TREE_ARM.json, tree/STAGE.json and a finished home stage; a second call skips every stage

Run: python3 tests/test_tree_route.py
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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

try:
    import numpy as np
    import pandas as pd
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_tree_route: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import tissue_domains as TD  # noqa: E402
import test_tissue_domains as TT  # noqa: E402

QUIET = contextlib.redirect_stdout
HOME = {"chunk": 4000}
PUP = "pup_xenium5k"        # the tree arm's assertions were written for the pup defaults: that profile, named explicitly


def quiet_run(cfg, **kw):
    with QUIET(io.StringIO()):
        return TD.run(cfg, log=lambda m: None, **kw)


def refuses(fn, *want):
    try:
        with QUIET(io.StringIO()):
            fn()
    except (SystemExit, ValueError) as e:
        assert all(w in str(e) for w in want), (want, str(e))
        return str(e)
    raise AssertionError(f"expected a refusal naming {want}")


def tissue_regions(d, copies, out_prefix):
    """Region files from the fixture's tissue map: section_design(default_rng(11)) is the first draw of write_slide(seed=11)."""
    S = TT.section_design(np.random.default_rng(11))
    x = np.concatenate([S["x"] + c * TT.OFF for c in range(copies)])
    y = np.tile(S["y"], copies)
    hx = np.array([float(l.split("\t", 3)[1]) for l in open(f"{d}/hex.txt")])
    assert np.allclose(hx, x, atol=1e-3), "the tissue map is in hex-file order"
    bed = np.tile(S["tis"], copies).astype(np.int32)
    np.savez_compressed(f"{out_prefix}_rows.npz", x=x.astype(np.float32), y=y.astype(np.float32), bed=bed,
                        intissue=np.ones(len(x), bool), round=np.zeros(len(x), np.int8))
    with open(f"{out_prefix}_beds.tsv", "w") as fh:
        fh.write("bed\tstable\tn_hex\tn_rows\tn_sections\ttop_factors\ttop_genes\n")
        for b in range(24):
            n = int((bed == b).sum())
            fh.write(f"{b}\t1\t{n}\t{n}\t{copies}\t\t\n")
    return f"{out_prefix}_rows.npz", f"{out_prefix}_beds.tsv", S


def copy_upstream(src_out, dst_out):
    os.makedirs(dst_out, exist_ok=True)
    for s in ("sections", "kit"):
        shutil.copytree(os.path.join(src_out, s), os.path.join(dst_out, s))


def arm_a(tmp):
    """Arm A on the one-section slide, once: sections -> kit -> peel -> coarse -> thin -> home (mocked residue fits)."""
    d = f"{tmp}/one"
    cfg, _, fit, _, _ = TT.write_slide(d, 1)
    cfg = dict(cfg, home=HOME)
    p = TT.write_cfg(d, cfg, "armA.json")
    with QUIET(io.StringIO()):
        TD.run(TD.load_config(p), fit=fit, log=lambda m: None)
    return d, cfg, p


def test_regions_identity(d, cfg, pa):
    ca = TD.load_config(pa)
    rec = TD.read_marker(TD.stage_dir(ca, "peel"))["info"]["record_draw"]
    rows, beds = (f"out/peel/{rec}/peel_syn_{s}" for s in ("rows.npz", "beds.tsv"))
    copy_upstream(ca["out"], f"{d}/out_reg")
    pb = TT.write_cfg(d, dict(cfg, out="out_reg", regions={"rows": rows, "beds": beds}), "regions.json")
    cb = TD.load_config(pb)
    with QUIET(io.StringIO()):
        errs, warns, _ = TD.dry_run(pb, log=lambda m: None)
    assert not errs, errs
    assert any("regions replace the peel" in w and "kit floor" in w for w in warns), warns
    msgs = []
    with QUIET(io.StringIO()):
        res = TD.run(cb, log=msgs.append)
    assert sorted(res) == ["coarse", "home", "kit", "sections", "thin"], sorted(res)
    assert sum("skipped" in m for m in msgs) == 2, msgs                      # sections + kit copied: same keys
    assert not os.path.exists(f"{d}/out_reg/peel"), "regions: no peel directory"
    for rel in ("coarse/coarse_inputs.npz", "thin/thin_units.tsv", "home/home_verdicts.tsv"):
        assert TT.content(f"{ca['out']}/{rel}") == TT.content(f"{d}/out_reg/{rel}"), f"identity: {rel} differs from arm A"
    st = TD.status(cb)
    assert st["peel"].startswith("replaced by regions") and "peel.draw1" not in st, st
    assert all(st[s] == "done" for s in TD.STAGES if s != "peel"), st
    return pb


def two_copies(tmp):
    """The two-copy slide, once: write_slide(d, 2) with seed results relabelled by tissue (tissue_seeds), K = 24 seed models
    and arm A's sections and kit stages."""
    d = f"{tmp}/two"
    cfg, _, _, _, _ = TT.write_slide(d, 2)
    S = TT.section_design(np.random.default_rng(11))
    models = tissue_seeds(d, 2, S)
    pa = TT.write_cfg(d, dict(cfg, home=HOME), "armA.json")
    quiet_run(TD.load_config(pa), until="kit")
    return d, cfg, pa, models


def test_regions_from_tissues(d, cfg, pa):
    tissue_regions(d, 2, f"{d}/tis")
    copy_upstream(TD.load_config(pa)["out"], f"{d}/out_tis")
    p = TT.write_cfg(d, dict(cfg, out="out_tis", home=HOME, regions={"rows": "tis_rows.npz", "beds": "tis_beds.tsv"}),
                     "tissues.json")
    c = TD.load_config(p)
    quiet_run(c)
    out = c["out"]
    assert not os.path.exists(f"{out}/peel")
    cd = pd.read_csv(f"{out}/coarse/coarse_domains.tsv", sep="\t")
    per = {s: set(cd.bed[cd.section == s]) for s in (0, 1)}
    assert per[0] == per[1] == set(range(24)), per                           # every class: coarse domains in both sections
    tm = pd.read_csv(f"{out}/home/census/theta_mass_beds.tsv", sep="\t")
    assert {f"P{b}" for b in range(24)} <= set(tm.bed.astype(str)), sorted(set(tm.bed.astype(str)))
    rc = pd.read_csv(f"{out}/home/region_composition.tsv", sep="\t")
    assert sorted(rc.region) == sorted(f"P{b}" for b in range(24)), rc
    assert os.path.exists(f"{out}/home/home_verdicts.tsv") and TD.read_marker(f"{out}/home") is not None
    return int(len(cd))


def test_keys_unchanged(d, pa, pb):
    assert TD.STAGE_KEYS == TT.PR36_STAGE_KEYS
    assert TD.UPSTREAM == {"sections": (), "kit": ("sections",), "peel": ("sections", "kit"), "coarse": ("peel",),
                           "thin": ("coarse",), "home": ("thin",)}
    ca, cb = TD.load_config(pa), TD.load_config(pb)
    assert ca["regions"] is None
    ka = [TD.stage_key(ca, s) for s in TD.STAGES] + [TD.stage_key(ca, "peel", n) for n in TD.DRAWS]
    assert ka == [TT.pr36_stage_key(ca, s) for s in TD.STAGES] + [TT.pr36_stage_key(ca, "peel", n) for n in TD.DRAWS]
    for s in ("sections", "kit"):
        assert TD.stage_key(cb, s) == TD.stage_key(ca, s), s
    for s in ("coarse", "thin", "home"):
        assert TD.stage_key(cb, s) != TD.stage_key(ca, s), s
    assert TD.upstream(cb, "coarse") == ("sections", "kit") and TD.upstream(ca, "coarse") == ("peel",)
    # a same-size edit of the beds file (one digit of an n_rows cell; the rows npz is compressed) stales coarse and after
    bp = cb["regions"]["beds"]
    raw = open(bp, "rb").read()
    lines = raw.split(b"\n")
    col = lines[0].split(b"\t").index(b"n_rows")
    i = next(j for j in range(1, len(lines)) if lines[j] and lines[j].split(b"\t")[col][-1:].isdigit())
    cells = lines[i].split(b"\t")
    cells[col] = cells[col][:-1] + (b"1" if cells[col][-1:] != b"1" else b"2")
    lines[i] = b"\t".join(cells)
    edited = b"\n".join(lines)
    assert len(edited) == len(raw) and edited != raw
    try:
        open(bp, "wb").write(edited)
        st = TD.status(TD.load_config(pb))
        assert st["sections"] == st["kit"] == "done" and st["coarse"] == st["thin"] == st["home"] == "stale", st
    finally:
        open(bp, "wb").write(raw)
    assert TD.status(TD.load_config(pb))["coarse"] == "done"
    assert TD.status(TD.load_config(pa))["peel"] == "done", "arm A's peel intact after the edit was undone"


def test_regions_refusals(d, cfg, pa):
    ca = TD.load_config(pa)
    rec = TD.read_marker(TD.stage_dir(ca, "peel"))["info"]["record_draw"]
    z = np.load(f"{ca['out']}/peel/{rec}/peel_syn_rows.npz")
    beds = f"out/peel/{rec}/peel_syn_beds.tsv"
    keep = z["intissue"].astype(bool) & (z["y"] > z["y"].min())          # the fixture is all tissue: drop its first lattice row too
    assert 0 < keep.sum() < len(keep)
    np.savez(f"{d}/intissue_rows.npz", **{k: z[k][keep] for k in z.files})
    copy_upstream(ca["out"], f"{d}/out_bad")
    p1 = TT.write_cfg(d, dict(cfg, out="out_bad", regions={"rows": "intissue_rows.npz", "beds": beds}), "bad1.json")
    miss = f"({len(keep) - int(keep.sum())} missing)"
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(p1, log=lambda m: None)
    assert any(miss in e for e in errs), errs
    refuses(lambda: TD.run(TD.load_config(p1), only="coarse", log=lambda m: None), miss)
    assert TD.read_marker(f"{d}/out_bad/coarse") is None
    # a bed in the rows that the beds file does not list
    bt = pd.read_csv(f"{ca['out']}/peel/{rec}/peel_syn_beds.tsv", sep="\t")
    drop = int(bt.bed[(bt.stable == 1) & (bt.n_hex > 0)].iloc[0])
    bt[bt.bed != drop].to_csv(f"{d}/beds_missing.tsv", sep="\t", index=False)
    p2 = TT.write_cfg(d, dict(cfg, out="out_bad", regions={"rows": f"out/peel/{rec}/peel_syn_rows.npz", "beds": "beds_missing.tsv"}),
                      "bad2.json")
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(p2, log=lambda m: None)
    assert any("not rows of" in e and f"[{drop}]" in e for e in errs), errs
    refuses(lambda: TD.run(TD.load_config(p2), only="coarse", log=lambda m: None), "not rows of", f"[{drop}]")
    # a stable bed without rows
    with open(f"{d}/beds_extra.tsv", "w") as fh:
        fh.write(open(f"{ca['out']}/peel/{rec}/peel_syn_beds.tsv").read().rstrip("\n") + "\n"
                 + "\t".join(["999"] + ["1" if c == "stable" else "5" if c == "n_hex" else "" for c in bt.columns[1:]]) + "\n")
    p3 = TT.write_cfg(d, dict(cfg, out="out_bad", regions={"rows": f"out/peel/{rec}/peel_syn_rows.npz", "beds": "beds_extra.tsv"}),
                      "bad3.json")
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(p3, log=lambda m: None)
    assert any("stable bed 999 has no row" in e for e in errs), errs
    # every hex row, but not in hex-file order
    pm = np.random.default_rng(0).permutation(len(z["x"]))
    np.savez(f"{d}/permuted_rows.npz", **{k: z[k][pm] for k in z.files})
    p6 = TT.write_cfg(d, dict(cfg, out="out_bad", regions={"rows": "permuted_rows.npz", "beds": beds}), "bad6.json")
    with QUIET(io.StringIO()):
        errs, _, _ = TD.dry_run(p6, log=lambda m: None)
    assert any("in another order" in e for e in errs), errs
    # the peel cannot run beside regions
    pr = TT.write_cfg(d, dict(cfg, out="out_bad", regions={"rows": f"out/peel/{rec}/peel_syn_rows.npz", "beds": beds}), "bad4.json")
    refuses(lambda: TD.run(TD.load_config(pr), only="peel", log=lambda m: None), "regions replace the peel")
    refuses(lambda: TD.run(TD.load_config(pr), until="peel", draw=1, log=lambda m: None), "regions replace the peel")
    refuses(lambda: TD.run(TD.load_config(pr), until="peel", log=lambda m: None), "regions replace the peel")
    # regions needs both keys
    for bad in ({"rows": "intissue_rows.npz"}, {"rows": "a.npz", "beds": "b.tsv", "x": 1}, "a.npz"):
        refuses(lambda b=bad: TD.load_config(TT.write_cfg(d, dict(cfg, regions=b), "bad5.json")), "regions:", "both keys")
    shutil.rmtree(f"{d}/out_bad")


def tissue_seeds(d, copies, S):
    """Seed results whose posteriors encode the TISSUE (write_slide labels blk % K, which splits a two-block tissue and leaves
    the gap rule no cross-section twins): theta = 1 + 6 on the tissue's factor, a per-block jitter of its own in each copy
    (twins at cosine ~0.99), 5 % row noise, 2 % per seed; seeds 2 and 3 column-permuted. Three K = 24 seed models: factor t's
    gene weights = tissue t's profile (permuted with the seed's columns)."""
    rng = np.random.default_rng(3)
    blk = np.tile(S["blk"], copies)
    tis = np.tile(S["tis"], copies)
    cp = np.repeat(np.arange(copies), len(S["x"]))
    x = np.concatenate([S["x"] + c * TT.OFF for c in range(copies)])
    y = np.tile(S["y"], copies)
    keys = [l.split("\t", 1)[0] for l in open(f"{d}/hex.txt")]
    theta = np.ones((24, TT.K)) + 6 * np.eye(24, TT.K)
    jit = np.exp(rng.normal(0, 0.12, (copies, TT.NB * TT.NB, TT.K)))
    post = theta[tis] * jit[cp, blk] * np.exp(rng.normal(0, 0.05, (len(x), TT.K)))
    post /= post.sum(1, keepdims=True)
    models = []
    for s in (1, 2, 3):
        pm = np.arange(TT.K) if s == 1 else rng.permutation(TT.K)           # seed-s column pm[j] holds seed-1 factor j
        Ps = np.zeros_like(post)
        Ps[:, pm] = post * np.exp(rng.normal(0, 0.02, post.shape))
        Ps /= Ps.sum(1, keepdims=True)
        with open(f"{d}/k24_s{s}.results.tsv", "w") as fh:
            fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(TT.K))) + "\n")
            for i in range(len(x)):
                fh.write(f"{keys[i]}\t{x[i]:.4f}\t{y[i]:.4f}\t" + "\t".join(f"{v:.5f}" for v in Ps[i]) + "\n")
        B = np.zeros((TT.F, TT.K))
        B[:, pm] = S["base"].T * 1000.0 * np.exp(rng.normal(0, 0.02, (TT.F, TT.K)))
        p = f"{d}/k24_s{s}.model.tsv"
        with open(p, "w") as fh:
            fh.write("Feature\t" + "\t".join(map(str, range(TT.K))) + "\n")
            for g in range(TT.F):
                fh.write(f"g{g}\t" + "\t".join(f"{v:.4f}" for v in B[g]) + "\n")
        models.append(p)
    return models


def test_tree_route_end_to_end(d, pa, models):
    from cartoagent_lite import tree_route
    with QUIET(io.StringIO()):
        res = tree_route.run(pa, models, min_classes=20, log=lambda m: None, profile=PUP)
    out = f"{d}/out_tree"
    assert sorted(res) == ["coarse", "home", "kit", "sections", "thin"], sorted(res)
    doc = json.load(open(f"{out}/TREE_ARM.json"))
    assert doc["arm_a_config"] == os.path.abspath(pa) and doc["kit"] == f"{d}/out/kit", doc
    assert doc["classes"] is not None and int(doc["classes"]) >= 20, doc
    assert os.path.isfile(doc["regions"]["rows"]) and doc["regions"]["rows"].startswith(f"{out}/tree/"), doc
    assert TD.read_marker(f"{out}/tree") is not None and TD.read_marker(f"{out}/home") is not None
    assert not os.path.exists(f"{out}/peel")
    buf = io.StringIO()                                                     # the CLI, second call: every stage skips
    with QUIET(buf):
        rc = tree_route.main(["run", "--config", pa, "--models", *models, "--min-classes", "20", "--profile", PUP])
    msgs = buf.getvalue().splitlines()
    assert rc == 0 and msgs[-1].startswith(f"TREE_ROUTE_DONE out={out} lam="), msgs[-3:]
    assert not any("building" in m for m in msgs), [m for m in msgs if "building" in m]
    assert any("tree: done" in m and "skipped" in m for m in msgs), msgs
    # an arm built before PR #58 (every marker keyed without profile values) still skips under the pre-sweep constants
    cfg_t = TD.load_config(f"{out}/config.json")
    opts, gates = tree_route._opts(dict(min_classes=20), PUP), tree_route.profile_values(PUP)
    pre = {f"{out}/tree": tree_route.pre_profile_tree_key(cfg_t, models, opts, gates)}
    pre.update({TD.stage_dir(cfg_t, s): TD.pre_profile_key(cfg_t, s) for s in res})
    assert all(pre.values()) and pre[f"{out}/tree"] != tree_route.tree_key(cfg_t, models, opts, gates), pre
    for md, k in pre.items():
        m = TD.read_marker(md); m["key"] = k; TD._write_marker(md, m)
    buf = io.StringIO()
    with QUIET(buf):
        rc = tree_route.main(["run", "--config", pa, "--models", *models, "--min-classes", "20", "--profile", PUP])
    msgs = buf.getvalue().splitlines()
    assert rc == 0 and not any("building" in m for m in msgs), [m for m in msgs if "building" in m or "STALE" in m]
    # another fine model into the same directory refuses
    refuses(lambda: _refuse_other_fine(tree_route, pa, models, out), "tree arm of")
    # target_classes: absent or None leaves the tree key as before the option; with a numeric lam it refuses
    assert "target_classes" not in tree_route._opts({}, PUP) and \
        tree_route._opts({}, PUP) == tree_route._opts(dict(target_classes=None), PUP)
    assert tree_route._opts(dict(target_classes="30"), PUP)["target_classes"] == 30
    refuses(lambda: tree_route._opts(dict(lam=100, target_classes=30), PUP), "needs lam 'auto'")
    return doc


def test_no_profile(pa, models):
    """No profile: _opts refuses min_classes when lam auto has no target (ProfileRequired names the key) and leaves the
    technical gene names None (UNMEASURED downstream); run and the CLI refuse before any stage runs. Under the pup profile
    _opts gives the options of runs made before the profiles (the same tree key)."""
    from cartoagent_lite import profiles
    from cartoagent_lite import tree_route
    for bad in (lambda: tree_route._opts({}, None),
                lambda: tree_route.run(pa, models, out=f"{os.path.dirname(pa)}/out_noprof", log=lambda m: None),
                lambda: tree_route.run(pa, models, out=f"{os.path.dirname(pa)}/out_noprof", target_classes=20,
                                       log=lambda m: None)):
        try:
            with QUIET(io.StringIO()):
                bad()
        except profiles.ProfileRequired as e:
            assert "tree_regions." in str(e) and "--profile" in str(e), e
        else:
            raise AssertionError("no profile must refuse")
    assert not os.path.exists(f"{os.path.dirname(pa)}/out_noprof"), "a refused tree arm wrote its directory"
    o = tree_route._opts(dict(target_classes=20), None)
    assert o["min_classes"] is None and o["tech_regex"] is None and o["tech_extra"] is None, o
    assert tree_route._opts({}, PUP) == dict(lam="auto", min_classes=40, exclude_technical=True,
                                             tech_regex="^(Rp[ls]|RP[LS]|mt-|MT-)", tech_extra=["Gm42418"])
    assert tree_route._opts({}, "mosta_stereoseq") == tree_route._opts({}, PUP)
    # fix round 2 item 2: an explicit tech_extra=None is "no extra genes" ([], the pre-profile key), not the profile's list
    assert tree_route._opts(dict(tech_extra=None), PUP)["tech_extra"] == [], tree_route._opts(dict(tech_extra=None), PUP)
    assert tree_route._opts(dict(tech_extra=tree_route.TR.NOT_GIVEN), PUP)["tech_extra"] == ["Gm42418"]


def test_legacy_config_profile(pa):
    """Fix round 1 item 6: a legacy arm A config (no "profile") with the CLI's profile loads under that profile (it refused with
    a missing peel / kit key before the profile was applied); arm A's kit, built under the same values, is shared."""
    from cartoagent_lite import tree_route
    raw = json.load(open(pa))
    raw.pop("profile")
    legacy = TT.write_cfg(os.path.dirname(pa), raw, "armA_legacy.json")
    try:
        TD.load_config(legacy)
        raise AssertionError("a legacy config without a profile must refuse on its own")
    except LookupError:
        pass
    arm = tree_route.arm_config(legacy, out=f"{os.path.dirname(pa)}/out_legacy_tree", profile=PUP)
    assert arm["kit"] == TD.stage_dir(TD.load_config(pa), "kit"), arm.get("kit")


def _refuse_other_fine(tree_route, pa, models, out):
    """TREE_ARM.json names another fine model: the call into that directory refuses."""
    tp = f"{out}/TREE_ARM.json"
    doc = json.load(open(tp))
    try:
        json.dump(dict(doc, fine={"results": "/elsewhere/r.tsv", "model": "/elsewhere/m.tsv"}), open(tp, "w"))
        tree_route.run(pa, models, min_classes=20, log=lambda m: None, profile=PUP)
    finally:
        json.dump(doc, open(tp, "w"), indent=1)


def main():
    tmp = tempfile.mkdtemp()
    try:
        t = time.time()
        d, cfg, pa = arm_a(tmp)
        print(f"  arm A {time.time() - t:.1f}s")
        t = time.time(); pb = test_regions_identity(d, cfg, pa); print(f"  test_regions_identity {time.time() - t:.1f}s")
        t = time.time(); test_keys_unchanged(d, pa, pb); print(f"  test_keys_unchanged {time.time() - t:.1f}s")
        t = time.time(); test_regions_refusals(d, cfg, pa); print(f"  test_regions_refusals {time.time() - t:.1f}s")
        t = time.time()
        d2, cfg2, pa2, models = two_copies(tmp)
        print(f"  two-copy slide + arm A kit {time.time() - t:.1f}s")
        t = time.time(); n_dom = test_regions_from_tissues(d2, cfg2, pa2); print(f"  test_regions_from_tissues {time.time() - t:.1f}s")
        t = time.time(); e2e = test_tree_route_end_to_end(d2, pa2, models); print(f"  test_tree_route_end_to_end {time.time() - t:.1f}s")
        t = time.time(); test_no_profile(pa2, models); print(f"  test_no_profile {time.time() - t:.1f}s")
        test_legacy_config_profile(pa2)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_tree_route: regions = arm A's draw of record reproduce its coarse / thin / home outputs with no peel; tissue "
          f"regions on two sections give coarse domains for every class in both ({n_dom} domains), census beds and region rows; "
          f"keys without regions are PR #36's, with regions only coarse / thin / home move and a same-size beds edit stales "
          f"coarse; in-tissue-only rows, unlisted beds, empty stable beds, the peel beside regions and a one-key regions refuse"
          + f"; tree arm end to end: lambda {e2e['chosen_lam']:g}, {e2e['classes']} classes, resume skips, another fine refuses"
          + "; no profile refuses before any stage, its tech names stay unmeasured")


if __name__ == "__main__":
    main()
