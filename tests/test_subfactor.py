#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-18 with cartoagent_lite/subfactor.py. OFFLINE and synthetic: a hexagon grid, genes
#   (g<i>), a punkst-style hex file and a hand-written annotview build document generated here; every fit is a mock (no
#   punkst). SKIPS (exit 0) when numpy/scipy/pandas are absent.
"""cartoagent_lite.subfactor on synthetic data.

  - a 30 x 12 grid in three fine programs (columns 0-9, 10-19, 20-29; column 19 off tissue); program 1 hides two halves (rows
    0-5, 6-11) that the mock child fit recovers at K_child 2, columns permuted in seed 2, one row dropped by seed 3
  - sub-factorize program 1: the subset is exactly its 108 in-tissue hexagons in hex-file order (meta n_units 108); children
    S1.0 / S1.1 with share 0.5, ARI 1.0 over every seed pair, partners matched across the permutation in all 3 seeds;
    dependents: program 1, its fine domains, regions listing it or holding one of its domains (two layers) keep their label
    text with confidence `stale` (history appended, no prev) and their previous evidence in front of the stale reason (the
    cited genes and declared term still parse); unlabelled dependents are listed in the op, not invented; every other label
    is untouched; --min-share drops a region listing the program below it; a later labelling pass clears a stale label
  - combine programs 0 and 2 under one parent label: both relabelled with prev kept, their dependents stale, the program
    already sub-factorized untouched; a program combined twice, a single program, an empty label and a '|' in the note refuse
  - refusals write no label and no lineage: an unknown program, K_child 1, one seed, too few hexagons, a hex file with a row
    less or a moved coordinate, a meta of another row count (before the fit directory exists), a lineage of another build,
    labels of another build, the same fit twice (also with its seeds in another order), a fitter that fails, drops 5 % of
    the rows or writes no model; a dry run writes nothing
  - CLI: subfactorize replayed into a new --out with every fit REUSED by peel.punkst_fit (punkst never called), combine
    --dry-run, stale --fail-if-stale

Run: python3 tests/test_subfactor.py
"""
import base64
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
    import pandas as pd  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_subfactor: numpy/scipy/pandas not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import annotview as AV  # noqa: E402
from cartoagent_lite import subfactor as SF  # noqa: E402
from cartoagent_lite.anatomy_gate import _decl_term  # noqa: E402
from cartoagent_lite.factor_catalog import cited_genes  # noqa: E402

QUIET = contextlib.redirect_stdout
NX, NY, G = 30, 12, 12
GENES = [f"g{i}" for i in range(G)]
LABELS = {"program": {"0": "P zero", "1": "P one", "2": "P two"}, "domain": {"0": "D zero", "2": "D two"},
          "region_tree": {"0": "R zero"},
          "region_alt": {"5": "R five", "6": {"label": "R six", "evidence": "genes: g1 | term: term_x | round 1"}, "7": "R seven"},
          "factor": {"0": "F zero"}}


def refuses(fn, *want, exc=ValueError):
    try:
        with QUIET(io.StringIO()):
            fn()
    except exc as e:
        assert all(w in str(e) for w in want), (want, str(e))
        return str(e)
    raise AssertionError(f"expected a {exc.__name__} naming {want}")


def b64(a, t):
    return base64.b64encode(np.ascontiguousarray(a, dtype=t).tobytes()).decode()


class World:
    """The grid as a punkst prep (hex file, meta, features) and an annotview build over it (view/syn.json + labels)."""

    def __init__(self, tmp):
        self.tmp = tmp
        j, i = np.divmod(np.arange(NX * NY), NX)
        self.i, self.j = i, j
        self.keys = [f"{r:08x}" for r in range(len(i))]
        self.kidx = {k: r for r, k in enumerate(self.keys)}
        x, y = i + 0.5 * (j % 2), j * 0.8660254
        rng = np.random.default_rng(3)
        self.lines = []
        for r in range(len(i)):
            c = rng.integers(1, 6, G)
            self.lines.append(f"{self.keys[r]}\t{x[r]:.4f}\t{y[r]:.4f}\t{G}\t{c.sum()}\t" +
                              "\t".join(f"{g} {c[g]}" for g in range(G)) + "\n")
        self.hex = self.write_hex(f"{tmp}/hex.txt", self.lines)
        self.meta = f"{tmp}/hex.json"
        json.dump(dict(n_units=len(i), n_features=G, dictionary={g: n for n, g in enumerate(GENES)}), open(self.meta, "w"))
        self.features = f"{tmp}/features.tsv"
        open(self.features, "w").write("".join(f"{g}\t100\n" for g in GENES))
        self.x = np.array([float(l.split("\t")[1]) for l in self.lines])
        self.y = np.array([float(l.split("\t")[2]) for l in self.lines])
        self.top = np.where(i < 10, 0, np.where(i < 20, 1, 2))
        self.inn = i != 19
        self.half = (j >= NY // 2).astype(int)                 # program 1's hidden halves

    @staticmethod
    def write_hex(path, lines):
        with open(path, "w") as fh:
            fh.writelines(lines)
        return path

    def view(self, d, build="b0001"):
        """Write the annotview build + labels (pass 1) into d -> d."""
        fd = np.full(len(self.i), -1)
        doms = [dict(id=0, kind="small", unit="u0", program=1, hex=4), dict(id=1, kind="rescued", unit="L1.0", program=1, hex=4),
                dict(id=2, kind="small", unit="u2", program=0, hex=4), dict(id=3, kind="small", unit="u3", program=2, hex=4)]
        reg = lambda p, f: dict(hex=10, sections=[0], comp=[], genes=[], programs=p, fine_domains=f)   # noqa: E731
        regions = {"tree": {"0": reg([[0, 0.67], [1, 0.33]], [0, 2]), "1": reg([[2, 0.67], [1, 0.33]], [1, 3])},
                   "alt": {"5": reg([[0, 0.9], [1, 0.1]], [2]), "6": reg([[1, 1.0]], [0, 1]), "7": reg([[2, 1.0]], [3])}}
        tbl = lambda g: dict(top=[[g, 0.5]], specific=[[g, 2.0]])                               # noqa: E731
        lay = np.where(self.i < 15, 0, 1)
        doc = dict(name="syn", build=build, n=len(self.i), pitch=1.0, x=b64(self.x, "<f4"), y=b64(self.y, "<f4"),
                   sec=b64(np.zeros(len(self.i)), "<i4"), inn=b64(self.inn, "u1"), top=b64(self.top, "<i4"), fd=b64(fd, "<i4"),
                   layers={"tree": b64(lay, "<i4"), "alt": b64(lay + 5, "<i4")}, regions=regions,
                   factors={"0": tbl("g0"), "1": tbl("g1")}, programs={str(p): tbl(f"g{p}") for p in range(4)},
                   fine_domains=doms, settings={})
        os.makedirs(d, exist_ok=True)
        json.dump(doc, open(f"{d}/syn.json", "w"))
        with QUIET(io.StringIO()):
            AV.merge_labels(d, "syn", {"name": "syn", "labels": LABELS}, 1)
        return d

    def mock(self, drop=0, fail=False, model=True):
        """fit(hex, meta, features, K, seed, prefix): child label = the row's half, columns reversed in seed 2; seed 3 drops
        one row (plus `drop` more in every seed); beta = 3 marker genes per half."""
        def fit(hexr, metar, feat, K, seed, prefix):
            if fail:
                raise RuntimeError("mock fit failed")
            rows = [l.split("\t", 3) for l in open(hexr)]
            perm = np.arange(K)[::-1] if seed == 2 else np.arange(K)
            lab = perm[self.half[[self.kidx[p[0]] for p in rows]]]
            gone = set(range(drop)) | ({len(rows) - 1} if seed == 3 else set())
            with open(f"{prefix}.results.tsv", "w") as fh:
                fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(K))) + "\n")
                for r, (p, l) in enumerate(zip(rows, lab)):
                    if r in gone:
                        continue
                    q = np.full(K, 0.1 / (K - 1)); q[l] = 0.9
                    fh.write(f"{p[0]}\t{p[1]}\t{p[2]}\t" + "\t".join(f"{v:.4f}" for v in q) + "\n")
            if model:
                B = np.full((G, K), 0.1)
                for h in range(2):
                    B[h * 3:h * 3 + 3, perm[h]] = 10.0
                with open(f"{prefix}.model.tsv", "w") as fh:
                    fh.write("Feature\t" + "\t".join(map(str, range(K))) + "\n")
                    fh.writelines(g + "\t" + "\t".join(f"{v:.3f}" for v in B[n]) + "\n" for n, g in enumerate(GENES))
            return f"{prefix}.results.tsv"
        return fit


def labels(view):
    return json.load(open(f"{view}/labels_syn.json"))["labels"]


def snap(view, out):
    lp = f"{out}/lineage_syn.json"
    return open(f"{view}/labels_syn.json", "rb").read(), open(lp, "rb").read() if os.path.exists(lp) else None


def split(W, view, out, fit=None, **kw):
    kw.setdefault("seeds", (1, 2, 3))
    kw.setdefault("profile", "pup_xenium5k")                 # the profile these expectations were written under
    args = dict(programs=[1], k=2, hex_file=W.hex, meta=W.meta, features=W.features, pass_no=2)
    args.update({k: kw.pop(k) for k in list(kw) if k in args})
    return SF.subfactorize(view, "syn", args["programs"], args["k"], args["hex_file"], args["meta"], args["features"], out,
                           fit or W.mock(), args["pass_no"], log=lambda m: None, **kw)


# ---------------------------------------------------------------------------------------------------- sub-factorize -----
def test_subfactorize(W, view, out):
    before = labels(view)
    rec = split(W, view, out)
    sub = W.inn & (W.top == 1)
    assert rec["n_hex"] == int(sub.sum()) == 108, rec["n_hex"]
    lines = open(f"{rec['dir']}/hex_sub.txt").readlines()
    assert lines == [W.lines[r] for r in np.flatnonzero(sub)], "subset rows / order"
    assert json.load(open(f"{rec['dir']}/hex_sub.json"))["n_units"] == 108
    assert [c["id"] for c in rec["children"]] == ["S1.0", "S1.1"] and rec["op"] == "S1", rec["children"]
    assert all(c["share"] == 0.5 and c["n_seeds"] == 3 and c["stable"] for c in rec["children"]), rec["children"]
    assert rec["children"][0]["partners"]["2"]["partner"] == 1 and rec["children"][0]["partners"]["3"]["partner"] == 0
    assert rec["children"][0]["partners"]["2"]["cos"] > 0.99 and rec["children"][0]["top"][0][0] in ("g0", "g1", "g2")
    assert rec["ari_mean"] == rec["ari_min"] == 1.0 and len(rec["ari_pairs"]) == 3, rec["ari_pairs"]
    assert [f["dropped"] for f in rec["fits"]] == [0, 0, 1], rec["fits"]
    assert rec["unlabelled"] == {"domain": ["1"], "region_tree": ["1"]}, rec["unlabelled"]
    stale = {(k, i) for k, v in rec["stale"].items() for i in v}
    assert stale == {("program", "1"), ("domain", "0"), ("domain", "1"), ("region_tree", "0"), ("region_tree", "1"),
                     ("region_alt", "5"), ("region_alt", "6")}, stale
    assert "holds fine domain 0 (program 1)" in rec["stale"]["region_alt"]["6"], rec["stale"]["region_alt"]
    after = labels(view)
    for kind, i in [("program", "1"), ("domain", "0"), ("region_tree", "0"), ("region_alt", "5"), ("region_alt", "6")]:
        e = after[kind][i]
        assert e["label"] == before[kind][i]["label"] and e["confidence"] == SF.STALE and e["pass"] == 2, (kind, i, e)
        assert "prev" not in e and len(e["history"]) == 2 and "stale: subfactor S1: " in e["evidence"], e
    # the previous evidence is kept in front: its cited genes and declared term stay readable to the gate and the catalog
    e6 = after["region_alt"]["6"]["evidence"]
    assert e6.startswith("genes: g1 | term: term_x | round 1 | stale: subfactor S1: ") and e6.endswith("; re-tag"), e6
    assert _decl_term(e6) == "term_x" and cited_genes(e6) == ["g1"], e6
    assert after["region_alt"]["5"]["evidence"].startswith("stale: subfactor S1: "), after["region_alt"]["5"]
    assert rec["reference_seed"] == 1, rec
    for kind, i in [("program", "0"), ("program", "2"), ("domain", "2"), ("region_alt", "7"), ("factor", "0")]:
        assert after[kind][i] == before[kind][i], (kind, i)
    assert "1" not in after.get("region_tree", {}) and "1" not in after["domain"], "an unlabelled dependent got an entry"
    lin = json.load(open(f"{out}/lineage_syn.json"))
    assert lin["build"] == "b0001" and [o["op"] for o in lin["ops"]] == ["S1"] and lin["ops"][0]["fit_id"] == rec["fit_id"]
    assert lin["ops"][0]["previous"] == {"1": "P one"} and lin["ops"][0]["k"] == 2 and lin["ops"][0]["seeds"] == [1, 2, 3]
    rep = SF.stale_report(view, "syn", out)
    assert set(rep["labels"]) == {"program", "domain", "region_tree", "region_alt"}, rep
    assert rep["unlabelled"] == {"domain": ["1"], "region_tree": ["1"]}, rep
    # --min-share: a region listing the program below it (and holding none of its domains) is no longer a dependent
    doc = AV._read_doc(view, "syn")
    d02 = SF.dependents(doc, [1], True, min_share=0.2)
    assert "5" not in d02["region_alt"] and "0" in d02["region_tree"], d02
    # a later pass that labels a stale item clears it
    with QUIET(io.StringIO()):
        AV.merge_labels(view, "syn", {"name": "syn", "labels": {"region_tree": {"0": "R zero, re-tagged"}}}, 3)
    assert "region_tree" not in SF.stale_items(AV._load_labels(f"{view}/labels_syn.json", "syn", "b0001")), "not cleared"
    return rec


# ---------------------------------------------------------------------------------------------------- combine -----------
def test_combine(view, out):
    before = labels(view)
    with QUIET(io.StringIO()):
        rec = SF.combine(view, "syn", [2, 0], "P combined", 4, out, note="one tissue")
    after = labels(view)
    for p, old in (("0", "P zero"), ("2", "P two")):
        e = after["program"][p]
        assert e["label"] == "P combined" and e["prev"] == old and e["confidence"] == SF.COMBINED, e
        assert "programs [0, 2]" in e["evidence"] and "note: one tissue" in e["evidence"], e
    assert after["program"]["1"] == before["program"]["1"], "the sub-factorized program changed"
    stale = {(k, i) for k, v in rec["stale"].items() for i in v}
    assert stale == {("domain", "2"), ("domain", "3"), ("region_tree", "0"), ("region_tree", "1"), ("region_alt", "5"),
                     ("region_alt", "7")}, stale
    assert rec["unlabelled"] == {"domain": ["3"], "region_tree": ["1"]}, rec["unlabelled"]
    assert after["region_tree"]["0"]["label"] == "R zero, re-tagged" and after["region_tree"]["0"]["confidence"] == SF.STALE
    assert after["region_alt"]["6"] == before["region_alt"]["6"], "region 6 holds no domain of 0 / 2"
    assert [o["op"] for o in json.load(open(f"{out}/lineage_syn.json"))["ops"]] == ["S1", "C1"]
    s0 = snap(view, out)
    refuses(lambda: SF.combine(view, "syn", [0, 1], "x", 5, out), "already combined in ['C1']")
    refuses(lambda: SF.combine(view, "syn", [1], "x", 5, out), "at least 2")
    refuses(lambda: SF.combine(view, "syn", [1, 3], " ", 5, out), "non-empty parent label")
    refuses(lambda: SF.combine(view, "syn", [1, 3], "x", 5, out, note="y | term: term_x"), "'|' separates")
    assert snap(view, out) == s0, "a refused combine wrote"
    return rec


# ---------------------------------------------------------------------------------------------------- refusals ----------
def test_refusals(W, view, out, tmp):
    s0 = snap(view, out)
    refuses(lambda: split(W, view, out, programs=[1, 9]), "program(s) [9] are not programs")
    refuses(lambda: split(W, view, out, k=1), "K_child must be")
    refuses(lambda: split(W, view, out, seeds=(1,)), "at least 2 distinct")
    refuses(lambda: split(W, view, out, min_rows=500), "too few to refit")
    short = W.write_hex(f"{tmp}/short.txt", W.lines[:-1])
    refuses(lambda: split(W, view, out, hex_file=short), "not the build's hex file")
    moved = list(W.lines)
    p = moved[40].split("\t"); p[1] = f"{float(p[1]) + 0.3:.4f}"; moved[40] = "\t".join(p)
    refuses(lambda: split(W, view, out, hex_file=W.write_hex(f"{tmp}/moved.txt", moved)), "differ from the build's coordinates")
    json.dump(dict(json.load(open(W.meta)), n_units=7), open(f"{tmp}/bad_meta.json", "w"))
    refuses(lambda: split(W, view, f"{tmp}/f0", meta=f"{tmp}/bad_meta.json"), "not this hex file's meta")
    assert not os.path.exists(f"{tmp}/f0"), "a refused meta wrote the fit directory"
    refuses(lambda: split(W, view, out), "is already recorded as S1")
    refuses(lambda: split(W, view, out, seeds=(3, 2, 1)), "is already recorded as S1")     # the same seeds, another order
    os.makedirs(f"{tmp}/other_out", exist_ok=True)
    json.dump(dict(name="syn", build="zzz", ops=[]), open(f"{tmp}/other_out/lineage_syn.json", "w"))
    refuses(lambda: split(W, view, f"{tmp}/other_out"), "lineage of 'syn' build 'zzz'")
    refuses(lambda: split(W, view, f"{tmp}/f1", fit=W.mock(fail=True)), "mock fit failed", exc=RuntimeError)
    refuses(lambda: split(W, view, f"{tmp}/f2", fit=W.mock(drop=6)), "have no result")
    refuses(lambda: split(W, view, f"{tmp}/f3", fit=W.mock(model=False)), "model.tsv")
    assert snap(view, out) == s0, "a refusal wrote labels or lineage"
    for d in ("f1", "f2", "f3"):
        assert not os.path.exists(f"{tmp}/{d}/lineage_syn.json"), d
    with QUIET(io.StringIO()):
        dry = split(W, view, f"{tmp}/dry", programs=[0], dry_run=True)
    assert not os.path.exists(f"{tmp}/dry") and dry["n_hex"] == 120 and snap(view, out) == s0, dry
    v2 = W.view(f"{tmp}/view_other")                        # labels of another build
    L = json.load(open(f"{v2}/labels_syn.json")); L["build"] = "other"
    json.dump(L, open(f"{v2}/labels_syn.json", "w"))
    refuses(lambda: split(W, v2, f"{tmp}/f4"), "holds labels of build 'other'")
    refuses(lambda: SF.combine(v2, "syn", [0, 2], "x", 2, f"{tmp}/f4"), "holds labels of build 'other'")
    return 15


# ---------------------------------------------------------------------------------------------------- CLI ---------------
def test_cli(W, rec, tmp):
    view = W.view(f"{tmp}/view_cli")
    out = f"{tmp}/sf_cli"
    os.makedirs(f"{out}/{rec['fit_id']}")
    for f in rec["fits"]:                                     # punkst_fit reuses an existing results.tsv: no punkst call
        for p in (f["results"], f["model"]):
            shutil.copy(p, f"{out}/{rec['fit_id']}/{os.path.basename(p)}")
    buf = io.StringIO()
    with QUIET(buf):
        rc = SF.main(["subfactorize", "--view", view, "--name", "syn", "--programs", "1", "--k", "2", "--hex", W.hex,
                      "--meta", W.meta, "--features", W.features, "--pass", "2", "--out", out, "--punkst", f"{tmp}/no_punkst",
                      "--profile", "pup_xenium5k"])
    o = buf.getvalue()
    assert rc == 0 and "SUBFACTOR_SPLIT" in o and f"fit={rec['fit_id']}" in o and o.count("reuse ") == 3, o
    assert json.load(open(f"{out}/lineage_syn.json"))["ops"][0]["children"] == rec["children"]
    s0 = snap(view, out)
    buf = io.StringIO()
    with QUIET(buf):
        rc = SF.main(["combine", "--view", view, "--name", "syn", "--programs", "0", "2", "--label", "P combined", "--pass", "3",
                      "--out", out, "--dry-run"])
    assert rc == 0 and "DRY-RUN C1" in buf.getvalue() and snap(view, out) == s0, buf.getvalue()
    buf = io.StringIO()
    with QUIET(buf):
        rc = SF.main(["stale", "--view", view, "--name", "syn", "--out", out, "--fail-if-stale"])
    o = buf.getvalue()
    assert rc == 1 and sum(ln.startswith("STALE ") for ln in o.splitlines()) == 5, o
    assert "UNLABELLED domain 1" in o and "SUBFACTOR_STALE" in o, o


def test_cli_uncached_fit(W, tmp):
    """Fix round 1 item 1: the CLI's punkst_fit partial carries the --profile's peel.fit_* settings, so the first uncached fit
    runs punkst (here a stand-in that records its argv and fails) instead of refusing with ProfileRequired."""
    from cartoagent_lite import profiles
    view, out, fake, argv = W.view(f"{tmp}/view_unc"), f"{tmp}/sf_unc", f"{tmp}/fake_punkst.sh", f"{tmp}/fake_argv.txt"
    with open(fake, "w") as fh:
        fh.write(f"#!/bin/sh\necho \"$@\" >> {argv}\nexit 1\n")
    os.chmod(fake, 0o755)
    args = ["subfactorize", "--view", view, "--name", "syn", "--programs", "1", "--k", "2", "--hex", W.hex, "--meta", W.meta,
            "--features", W.features, "--pass", "2", "--out", out, "--punkst", fake, "--threads", "1", "--profile", "pup_xenium5k"]
    refuses(lambda: SF.main(args), "punkst failed rc=1", exc=AssertionError)
    mct = profiles.load("pup_xenium5k").get("peel", "fit_min_count_train")
    got = open(argv).read().split("\n")[0].split()
    assert got[got.index("--min-count-train") + 1] == str(mct), got


def test_no_profile(W, tmp):
    """No profile: sub-factorize refuses (ProfileRequired, subfactor.min_rows) before the lineage or a fit directory exists,
    even with --min-rows given the next key refuses; combine needs no profile."""
    from cartoagent_lite import profiles
    view = W.view(f"{tmp}/view_np")
    refuses(lambda: split(W, view, f"{tmp}/np", profile=None), "subfactor.min_rows", exc=profiles.ProfileRequired)
    refuses(lambda: split(W, view, f"{tmp}/np", profile=None, min_rows=50), "subfactor.missing_max",
            exc=profiles.ProfileRequired)
    assert not os.path.exists(f"{tmp}/np"), "a refused sub-factorize wrote"
    for key in ("min_rows", "missing_max", "child_top_genes"):
        assert profiles.load("mosta_stereoseq").get("subfactor", key) == profiles.load("pup_xenium5k").get("subfactor", key)


def main():
    t0 = time.time()
    tmp = tempfile.mkdtemp()
    try:
        W = World(tmp)
        view, out = W.view(f"{tmp}/view"), f"{tmp}/sf"
        test_no_profile(W, tmp)
        test_cli_uncached_fit(W, tmp)
        rec = test_subfactorize(W, view, out)
        rev = split(W, W.view(f"{tmp}/view_rev"), f"{tmp}/sf_rev", seeds=(3, 1, 2))   # seed order given never changes the children
        assert rev["reference_seed"] == 1 and rev["fit_id"] == rec["fit_id"], (rev["reference_seed"], rev["fit_id"])
        assert [(c["id"], c["partners"]) for c in rev["children"]] == [(c["id"], c["partners"]) for c in rec["children"]]
        test_combine(view, out)
        nref = test_refusals(W, view, out, tmp)
        test_cli(W, rec, tmp)
    finally:
        shutil.rmtree(tmp)
    print(f"PASS test_subfactor ({time.time() - t0:.1f} s): program 1 -> {rec['n_hex']} hexagons, K_child 2 x 3 seeds, children "
          f"share 0.5, ARI {rec['ari_mean']}, partners across a permuted seed; 5 labels stale with their text kept, 2 unlabelled "
          f"dependents listed, 5 others untouched; min-share, re-tag clears; combine 0 + 2 with prev and 4 stale; {nref} "
          f"refusals write nothing; dry run; CLI replay with reused fits, combine --dry-run, stale --fail-if-stale")


if __name__ == "__main__":
    main()
