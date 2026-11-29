#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-10-06 with cartoagent_lite/peel.py; the synthetic slide and the asserts are ported from
#   the peel loop's demo() in earlier analysis code by the same author (not distributed) (A9), minus the dropped options (consolidate, distinct,
#   leaders, proportional K). OFFLINE — mocked fits, no punkst. SKIPS (exit 0) when numpy/scipy are absent.
"""cartoagent_lite.peel on a synthetic hex lattice: 4 organs + a thin strip + background. Seed 2 has no strip topic in round 0, so the
strip fails round 0 and must be recovered by the residue fit (mocked: the strip is its own topic in every seed). Covers the dump
returns, rim (own-tissue strip keeps its bed; same-topic fragment extends the background bed), merge, classveto, gate, the stop
rule, one RESIDUE bed, the Amendment 9 defaults, per-section in-tissue cuts, sections (one section = no-section path; two offset
copies = the same beds on both), units_per_um = 2, the kit record classes, the draw of record, and the peel -> coarse adapter.

Run: python3 tests/test_peel.py
"""
import gzip
import json
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(TESTS_DIR))

try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print("SKIP test_peel: numpy/scipy not available in this interpreter")
    sys.exit(0)

from cartoagent_lite import peel as P  # noqa: E402

PUP = "pup_xenium5k"                 # the assertions below were written for the pup's Amendment 9 values: that profile, named
PP = P.peel_params(PUP)

N_SIDE = 90
OFF = dict(rim=False, merge=False, gate=False, classveto=False, empty=1, maxr=6)   # the frozen primary (the demo's base run)


def slide(rng):
    ii, jj = np.meshgrid(np.arange(N_SIDE), np.arange(N_SIDE)); ii, jj = ii.ravel(), jj.ravel()
    x = ii + 0.5 * (jj % 2); y = jj * 0.8660254
    truth = np.full(len(x), 5, np.int16)                                   # 5 = background
    for k, (x0, y0) in enumerate([(8, 8), (52, 8), (8, 48), (52, 48)]):    # organs 0-3 (30 x 30 blocks)
        truth[(ii >= x0) & (ii < x0 + 30) & (jj >= y0) & (jj < y0 + 30)] = k
    truth[(jj >= 42) & (jj < 45)] = 4                                      # strip 4 (3 rows wide)
    F = 40; prof_t = np.ones((6, F)) * 0.2
    for t in range(6):
        prof_t[t, t * 6:(t + 1) * 6] = 5.0
    counts = rng.poisson(prof_t[truth] * 6)
    return ii, jj, x, y, truth, prof_t, counts


class World:
    """One synthetic slide (optionally `copies` copies offset in x, coordinates x `scale`) written as a punkst prep + seeds."""

    def __init__(self, tmp, rng, copies=1, scale=1.0, gap=500.0, counts=None):
        ii, jj, x, y, truth, self.prof_t, c = slide(rng)
        x, y = np.round(x, 4), np.round(y, 4)      # as written (%.4f), so that x 2 scales the parsed coordinates exactly
        self.counts1 = c if counts is None else counts
        n1 = len(x)
        self.ii = np.tile(ii, copies); self.truth = np.tile(truth, copies)
        self.sec = np.repeat(np.arange(copies), n1)
        self.x = (np.concatenate([x + s * (N_SIDE + gap) for s in range(copies)])) * scale
        self.y = np.tile(y, copies) * scale
        self.counts = np.tile(self.counts1, (copies, 1))
        self.N = len(self.x); self.F = self.counts.shape[1]
        self.keys = [f"{i:08x}" for i in range(self.N)]
        self.kidx = {k: i for i, k in enumerate(self.keys)}
        self.tmp = tmp
        os.makedirs(tmp, exist_ok=True)
        self.hex = self.write_hex(f"{tmp}/hex.txt", self.counts)
        self.meta = f"{tmp}/hex.json"
        json.dump(dict(n_units=self.N, n_features=self.F, dictionary={f"g{g}": g for g in range(self.F)}), open(self.meta, "w"))
        ii_, t_ = self.ii, self.truth
        s1 = t_.copy(); s1[t_ == 5] = 5 + (ii_[t_ == 5] * 3 // N_SIDE)    # seed 1: everything, background = 3 bands
        s2 = t_.copy(); s2[t_ == 4] = 5                                  # seed 2: strip lost into background
        s3 = t_.copy(); flip = rng.random(n1) < 0.02                     # seed 3: 2 % noise (same rows in every copy)
        noise = rng.integers(0, 8, flip.sum()); fl = np.tile(flip, copies); s3[fl] = np.tile(noise, copies)
        self.seeds = []
        for s, lab in enumerate([s1, s2, s3], 1):
            p = f"{tmp}/k_s{s}.results.tsv"; self.write_results(p, self.keys, self.x, self.y, lab, 8); self.seeds.append(p)

    def write_hex(self, path, cnt):
        with open(path, "w") as fh:
            for i in range(len(cnt)):
                nz = np.where(cnt[i] > 0)[0]
                fh.write(f"{self.keys[i]}\t{self.x[i]:.4f}\t{self.y[i]:.4f}\t{len(nz)}\t{cnt[i].sum()}\t"
                         + "\t".join(f"{g} {cnt[i, g]}" for g in nz) + "\n")
        return path

    @staticmethod
    def write_results(path, ks, xs, ys, lab, K):
        with open(path, "w") as fh:
            fh.write("#random_key\tx\ty\t" + "\t".join(map(str, range(K))) + "\n")
            for i in range(len(lab)):
                p = np.full(K, 0.01); p[lab[i]] = 1 - 0.01 * (K - 1)   # a posterior: sums to 1
                fh.write(f"{ks[i]}\t{xs[i]:.4f}\t{ys[i]:.4f}\t" + "\t".join(f"{v:.3f}" for v in p) + "\n")

    def mock(self, ext=False):
        def fit(hexr, metar, feat, K, seed, prefix):
            rows = [l.split("\t", 3) for l in open(hexr)]
            rk = [p[0] for p in rows]; rx = np.array([float(p[1]) for p in rows]); ry = np.array([float(p[2]) for p in rows])
            gi = np.array([self.kidx[k] for k in rk])
            t, ii = self.truth[gi], self.ii[gi]
            if ext:                                          # a strip fragment shares the background's topic
                lab = np.where(((t == 4) & (ii < 10)) | (t == 5), 0, 1 + (ii * (K - 1) // N_SIDE))
            else:                                            # strip = topic 0 everywhere
                lab = np.where(t == 4, 0, 1 + (ii * (K - 1) // N_SIDE))
            os.makedirs(os.path.dirname(prefix), exist_ok=True)
            self.write_results(f"{prefix}.results.tsv", rk, rx, ry, lab.astype(np.int16), K)
            return f"{prefix}.results.tsv"
        return fit

    def run(self, tag, ext=False, hexfile=None, **kw):
        kw.setdefault("pitch_um", 1.0); kw.setdefault("min_area_um2", 30 * P.HEX_UM2)
        kw.setdefault("bar", 0.8); kw.setdefault("k", 8); kw.setdefault("sections", None); kw.setdefault("dataset_profile", PUP)
        return P.run(hexfile or self.hex, self.meta, "", self.seeds, 0.9, self.truth.astype(np.int64), f"{self.tmp}/{tag}",
                     self.mock(ext), name="demo", **kw)


def files(d):
    return {f: open(f"{d}/{f}", "rb").read() for f in sorted(os.listdir(d)) if f.startswith("peel_") and f.endswith(".tsv")}


def npz(d):
    z = np.load(f"{d}/peel_demo_rows.npz")
    return {k: z[k] for k in z.files}


def same_npz(a, b):
    return a.keys() == b.keys() and all(np.array_equal(a[k], b[k]) for k in a)


def main():
    tmp = tempfile.mkdtemp(); rng = np.random.default_rng(0)
    try:
        W = World(f"{tmp}/w1", rng)
        prof_t, truth, ii = W.prof_t, W.truth, W.ii
        FL = PP["floor_um2"]
        assert P.floor_hexagons(FL, 18.0) == 200 and P.floor_hexagons(FL, 12.0) == 450 \
            and P.floor_hexagons(FL, 18.0) == P.floor_hexagons(FL * 4, 36.0), "floor = 200 hexagons at 18 um, area-matched"

        # ---- base run (the frozen primary's switches, K = 8 in every round) + dump returns ----
        bed, beds, rounds = W.run("base", dump=True, **OFF)
        for f in sorted(os.listdir(f"{W.tmp}/base")):          # the dump's matched maps reproduce every logged return
            if f.startswith("dump_r"):
                z = np.load(f"{W.tmp}/base/{f}")
                for c in range(len(z["stable"])):
                    for s, col in ((0, "cls2"), (1, "cls3")):
                        a, b = z["cls1"] == c, z[col] == c
                        assert abs((a & b).sum() / max((a | b).sum(), 1) - z["rets"][c, s]) < 1e-6, (f, c, s)
        assert all(int(rr["K"]) == 8 for rr in rounds), "every round fits at K = 8"
        r0 = [b for b in beds if b["round"] == 0 and b["bed"] >= 0]
        r1 = [b for b in beds if b["round"] == 1 and b["bed"] >= 0]
        assert len(r0) == 5, f"round 0 should peel 4 organs + background, got {len(r0)}"
        assert all(int(l.split("\t")[10]) in (0, 1, 2, 3, 5) for l in open(f"{W.tmp}/base/peel_demo_beds.tsv").readlines()[1:]
                   if l.split("\t")[1] == "0" and l.split("\t")[0] != "-1"), "round-0 beds do not match the organs"
        assert len(r1) == 1 and (truth[bed == r1[0]["bed"]] == 4).mean() > 0.9, "round 1 should peel the strip"
        assert rounds[-1]["stop"].startswith("residue"), rounds[-1]
        rec = {int(l.split("\t")[0]): l.split("\t")[4].strip() for l in open(f"{W.tmp}/base/peel_demo_record.tsv").readlines()[1:]}
        assert rec[4] == "1" and all(rec[k] == "0" for k in (0, 1, 2, 3)), rec
        assert sum(b["top_genes"] == "RESIDUE" for b in beds) == 1 and beds[-1]["top_genes"] == "RESIDUE", "one RESIDUE bed, last"
        zb = npz(f"{W.tmp}/base")
        assert (zb["bed"][zb["intissue"]] >= 0).all() and (zb["bed"][~zb["intissue"]] == -1).all(), "every in-tissue row in one bed"
        base_files = files(f"{W.tmp}/base")

        # ---- CLI: the same run from the command line, every residue fit REUSED from the base run (punkst never called) ----
        shutil.copytree(f"{W.tmp}/base", f"{W.tmp}/cli", ignore=shutil.ignore_patterns("peel_*", "dump_*"))
        np.savez(f"{W.tmp}/rec.npz", cls=truth.astype(np.int16))
        kd0 = f"{W.tmp}/kit0"; os.makedirs(kd0); open(f"{kd0}/kit_report.txt", "w").write("cut\t0.9\n")
        import contextlib, io  # noqa: E401
        with contextlib.redirect_stdout(io.StringIO()):
            P.main(["run", "--hex", W.hex, "--meta", W.meta, "--features", W.meta, "--seeds", *W.seeds, "--kit", kd0,
                    "--record", f"{W.tmp}/rec.npz", "--out", f"{W.tmp}/cli", "--name", "demo", "--pitch-um", "1",
                    "--min-area-um2", str(30 * P.HEX_UM2), "--bar", "0.8", "--k", "8", "--empty", "1", "--maxr", "6",
                    "--no-rim", "--no-merge", "--no-gate", "--no-classveto", "--punkst", "/nonexistent/punkst", "--profile", PUP])
        assert files(f"{W.tmp}/cli") == base_files and same_npz(npz(f"{W.tmp}/cli"), zb), "CLI (sections auto, npz record) = the base run"
        # a descended kit (floor_rung > 0): refused without --descended-kit-proceed, refused with a disagreeing
        # --min-area-um2, and with the flag the peel runs at the kit's integer floor (here 30, = the base run)
        open(f"{kd0}/kit_report.txt", "w").write("cut\t0.9\nfloor\t30\nfloor_rung\t1\n")
        cli_d = ["run", "--hex", W.hex, "--meta", W.meta, "--features", W.meta, "--seeds", *W.seeds, "--kit", kd0,
                 "--record", f"{W.tmp}/rec.npz", "--out", f"{W.tmp}/cli3", "--name", "demo", "--pitch-um", "1",
                 "--bar", "0.8", "--k", "8", "--empty", "1", "--maxr", "6",
                 "--no-rim", "--no-merge", "--no-gate", "--no-classveto", "--punkst", "/nonexistent/punkst", "--profile", PUP]
        for extra, msg in (([], "descended-kit-proceed"),
                           (["--descended-kit-proceed", "--min-area-um2", str(60 * P.HEX_UM2)], "would disagree")):
            try:
                P.main(cli_d + extra)
                raise RuntimeError(f"a descended kit must stop the CLI peel ({extra})")
            except SystemExit as e:
                assert msg in str(e), e
        shutil.copytree(f"{W.tmp}/base", f"{W.tmp}/cli3", ignore=shutil.ignore_patterns("peel_*", "dump_*"))
        with contextlib.redirect_stdout(io.StringIO()):
            P.main(cli_d + ["--descended-kit-proceed"])        # default --min-area-um2 (200 hex at 18 um) is overridden
        assert files(f"{W.tmp}/cli3") == base_files and same_npz(npz(f"{W.tmp}/cli3"), zb), \
            "CLI on a descended kit runs at the kit's floor (= the base run)"
        open(f"{kd0}/kit_report.txt", "w").write("cut\tNone\n")
        try:
            P.main(["run", "--hex", W.hex, "--meta", W.meta, "--features", W.meta, "--seeds", *W.seeds, "--kit", kd0,
                    "--record", "kit", "--out", f"{W.tmp}/cli2", "--pitch-um", "1", "--profile", PUP])
            raise RuntimeError("a kit without a clean cut must stop the peel")
        except SystemExit as e:
            assert "NO-CLEAN-CUT" in str(e), e

        # ---- same-tissue metric ----
        a = prof_t[0] * 1000
        assert P.sqrt_cos(a, a * 3.7) > 0.999 and P.sqrt_cos(a, prof_t[1] * 1000) < 0.9 and P.sqrt_cos(a, a + rng.poisson(a * 0.05)) >= 0.9

        # ---- rim (Amendment 5) ----
        bed4, _, rounds4 = W.run("rim", **dict(OFF, rim=True))
        assert np.array_equal(bed, bed4) and int(rounds4[1]["rim_rows"]) > 0, "rim: an own-tissue strip must still open its own bed"
        fr = (truth == 4) & (ii < 10)
        bed6, _, rounds6 = W.run("rimneg", ext=True, **dict(OFF, rim=True))
        bg6 = int(np.bincount(bed6[truth == 5][bed6[truth == 5] >= 0]).argmax())
        assert (bed6[fr] != bg6).all() and int(rounds6[1]["extended"]) == 0, "rim: strip tissue sharing a topic with its rim must NOT extend"
        c5 = W.counts.copy(); c5[fr] = rng.poisson(prof_t[5] * 6, size=(fr.sum(), W.F))   # 30 strip rows that are background tissue
        hex5 = W.write_hex(f"{W.tmp}/hex5.txt", c5)
        bed5, beds5, rounds5 = W.run("rimext", ext=True, hexfile=hex5, **dict(OFF, rim=True))
        bg = int(np.bincount(bed5[truth == 5][bed5[truth == 5] >= 0]).argmax())
        assert (bed5[fr] == bg).mean() > 0.9 and int(rounds5[1]["extended"]) >= 1, "rim: the fragment must extend the background bed"
        assert any(str(bb.get("extends", "")).startswith(f"{bg}:") for bb in beds5), "rim: the extension must be logged against its bed"

        # ---- merge (Amendment 6) + classveto (Amendment 9), unit level ----
        tb_ = np.array([0, 0, 0, 1, 1, 2, 2, 2, 2, -1]); bd_ = [dict(n_hex=3), dict(n_hex=2), dict(n_hex=4)]
        bp_ = {0: prof_t[5] * 30, 1: prof_t[5] * 20, 2: prof_t[0] * 40}
        sv, mg = P.merge_same_tissue(tb_, bd_, bp_, [0, 1, 2], 0.9)
        assert sv == 2 and mg == [], "survivor = largest candidate; a different tissue never merges"
        sv, mg = P.merge_same_tissue(tb_, bd_, bp_, [0, 1], 0.9)
        assert sv == 0 and mg == [1] and (tb_ == 1).sum() == 0 and bd_[0]["n_hex"] == 5 and bd_[1]["merged_into"] == 0 and 1 not in bp_
        assert np.allclose(bp_[0], prof_t[5] * 50), "the survivor's profile absorbs the merged bed's"
        tbA = np.array([0, 0, 0, 1, 1]); bdA = [dict(n_hex=3), dict(n_hex=2)]; bpA = {0: prof_t[5] * 30, 1: prof_t[5] * 20}
        sv, mg = P.merge_same_tissue(tbA, bdA, bpA, [0, 1], 0.9, klass=lambda b: {0: 7, 1: 8}[b])
        assert mg == [] and (tbA == 1).sum() == 2, "classveto: different classes must not merge"
        sv, mg = P.merge_same_tissue(tbA, bdA, bpA, [0, 1], 0.9, klass=lambda b: 7)
        assert mg == [1], "classveto: same class merges as before"
        sv, mg = P.merge_same_tissue(np.array([0, 1]), [dict(n_hex=1), dict(n_hex=1)], {0: prof_t[5] * 3, 1: prof_t[5] * 3}, [0, 1], 0.9,
                                     klass=lambda b: -1)
        assert mg == [], "classveto: unknown class never merges"
        bed7, _, _ = W.run("rimmerge", ext=True, hexfile=hex5, **dict(OFF, rim=True, merge=True))
        assert np.array_equal(bed7, bed5), "merge: with one candidate per domain the map equals the rim-only run"
        bed7v, _, _ = W.run("rimmergeveto", ext=True, hexfile=hex5, **dict(OFF, rim=True, merge=True, classveto=True))
        assert np.array_equal(bed7v, bed5), "classveto: nothing to merge in the demo -> the rim/merge map is unchanged"

        # ---- gate: residue rounds have < 20 domains -> no certified cut -> no new bed; extensions still move rows ----
        bedg, bedsg, roundsg = W.run("gate", **dict(OFF, gate=True))
        assert int(roundsg[1]["gated"]) >= 1 and roundsg[1]["gap_cut"] == "none", roundsg[1]
        assert not any(b["round"] >= 1 and b["bed"] >= 0 and b["top_genes"] != "RESIDUE" for b in bedsg), "gate: no bed opens after round 0"
        res_g = bedsg[-1]["bed"]
        assert (bedg[truth == 4] == res_g).mean() > 0.9, "gate: the strip stays in the residue"
        assert roundsg[-1]["stop"] == "no class peeled", roundsg[-1]
        bedge, _, roundsge = W.run("gate_ext", ext=True, hexfile=hex5, **dict(OFF, rim=True, gate=True))
        assert int(roundsge[1]["extended"]) >= 1 and (bedge[fr] == bg).mean() > 0.9, "gate: an extension still happens"

        # ---- stop rule: EMPTY consecutive empty rounds, MAXR ----
        _, _, rs3 = W.run("empty3", **dict(OFF, gate=True, empty=3))
        assert rs3[-1]["stop"] == "3 consecutive empty rounds" and [int(r["empty_streak"]) for r in rs3][-3:] == [1, 2, 3], rs3
        _, _, rsm = W.run("maxr1", ext=True, hexfile=hex5, **dict(OFF, rim=True, gate=True, empty=3, maxr=1))
        assert rsm[-1]["stop"] == "MAXR 1" and len(rsm) == 2, rsm

        # ---- Amendment 9 defaults (BAR 0.70, K 24 -> 8 here, empty 3, maxr 12, rim/merge/gate/classveto on) ----
        bedA9, bedsA9, rA9 = P.run(W.hex, W.meta, "", W.seeds, 0.9, truth.astype(np.int64), f"{W.tmp}/a9", W.mock(), name="demo",
                                   pitch_um=1.0, min_area_um2=30 * P.HEX_UM2, k=8, sections=None, dataset_profile=PUP)
        assert rA9[-1]["stop"] == "3 consecutive empty rounds" and sum(b["top_genes"] == "RESIDUE" for b in bedsA9) == 1
        norm = lambda b, bs: np.where(b == bs[-1]["bed"], -9, b)  # noqa: E731  (the RESIDUE id counts the bed records)
        assert np.array_equal(norm(bedA9, bedsA9), norm(bedg, bedsg)), "A9 on the demo = the gated run (no rim fragment, nothing to merge)"

        # ---- sections: None == all-zero ids == auto (one section); per-section in-tissue cut ----
        W.run("sec0", sections=np.zeros(W.N, np.int64), **OFF)
        assert files(f"{W.tmp}/sec0") == base_files and same_npz(npz(f"{W.tmp}/sec0"), zb), "one section must reproduce sections=None"
        W.run("secauto", sections="auto", **OFF)
        assert files(f"{W.tmp}/secauto") == base_files and same_npz(npz(f"{W.tmp}/secauto"), zb), "auto on one section = sections=None"
        tot = np.r_[np.full(10, 100), np.full(10, 1000), 50, 50]; sec = np.r_[np.zeros(10, int), np.ones(10, int), 0, 1]
        DF = PP["dense_frac"]
        it, dense = P.in_tissue(tot, sec, profile=PUP)
        assert it[-2] and not it[-1] and np.allclose(dense, [DF * tot[sec == 0].mean(), DF * tot[sec == 1].mean()])
        assert tot[-1] >= DF * tot.mean(), "the slide-wide cut would have taken the sparse row of the deep section"
        rnd = np.random.default_rng(3).integers(0, 500, 1000)
        assert np.array_equal(P.in_tissue(rnd, np.zeros(1000, int), profile=PUP)[0], rnd >= DF * rnd.mean()), "one section = the slide mean"

        # ---- two offset copies (two sections; the second at 4x depth): the same beds on both ----
        W2 = World(f"{tmp}/w2", np.random.default_rng(0), copies=2)
        n1 = W2.N // 2
        deep = W2.counts.copy(); deep[n1:] *= 4
        W2.counts = deep; W2.hex = W2.write_hex(f"{W2.tmp}/hex.txt", deep)
        bed2, beds2, _ = W2.run("two", sections=W2.sec, **OFF)
        assert np.array_equal(bed2[:n1], bed2[n1:]), "two sections: the same bed on every copied row"
        z2 = npz(f"{W2.tmp}/two")
        assert np.array_equal(z2["intissue"][:n1], z2["intissue"][n1:]), "per-section cut: the deeper copy has the same tissue"
        sa = P.section_ids("auto", W2.x, W2.y, 1.0, 1.0, profile=PUP)
        assert np.array_equal(sa, W2.sec), "auto: two copies 500 um apart are two sections"

        # ---- units_per_um = 2: coordinates x 2, pitch in um unchanged -> the same map ----
        W3 = World(f"{tmp}/w3", np.random.default_rng(0), scale=2.0, counts=W.counts1)
        bed3, _, rounds3 = W3.run("u2", units_per_um=2.0, **OFF)
        assert np.array_equal(bed3, bed), "units_per_um = 2 must reproduce the map"
        assert files(f"{W3.tmp}/u2") == base_files

        # ---- record classes from a kit directory ----
        kd = f"{tmp}/kit"; os.makedirs(kd)
        kdom = np.where(truth < 4, truth, -1).astype(np.int64)            # kit domains 0-3 = the organs; domain 3's twin = 7
        kdom[(truth == 3) & (ii >= 67)] = 7
        np.savez_compressed(f"{kd}/domain_map.npz", dom=kdom, x=W.x, y=W.y)
        prof_k = {d: W.counts[kdom == d].sum(0) for d in (0, 1, 2, 3, 7)}
        with gzip.open(f"{kd}/prof_genes_x_domains.tsv.gz", "wt") as fh:
            fh.write("gene\t" + "\t".join(f"DOM{d}" for d in prof_k) + "\n")
            for g in range(W.F):
                fh.write(f"g{g}\t" + "\t".join(str(prof_k[d][g]) for d in prof_k) + "\n")
        open(f"{kd}/kit_report.txt", "w").write("dataset\tdemo\ncut\t0.9\n")
        open(f"{kd}/classes.tsv", "w").write("class\tn_domains\tn_hex\ttop_genes\n" + "".join(f"{c}\t1\t1\tx\n" for c in range(4)))
        rc = P.record_classes("kit", W.keys, W.x, W.y, kit_dir=kd)
        org = [int(np.unique(rc[kdom == d])[0]) for d in (0, 1, 2, 3, 7)]
        assert len(set(org[:4])) == 4 and org[3] == org[4] and min(org) >= 1 and (rc[kdom < 0] == -1).all(), org
        assert np.array_equal(P.record_classes(f"{W.tmp}/rec.npz", W.keys, W.x, W.y), truth), "npz record source"

        # ---- two draws: draw of record + draw-dependent beds ----
        bA = np.array([0, 0, 0, 0, 1, 1, 1, 2, 2, 9, -1]); bB = np.array([5, 5, 6, 6, 7, 7, 7, 7, 9, 9, -1])
        it2 = bA >= 0
        assert P.ret_split(bA, 9, bB, 9, it2) == {0: 1.0, 1: 1.0, 2: 0.5}, "a split bed returns; a B bed half outside does not count"
        pt = P.partners(bA, 9, bB, 9, it2)
        assert pt[0][0] in (5, 6) and abs(pt[0][1] - 0.5) < 1e-9 and pt[1] == (7, 0.75, 3), pt
        dA, dB = f"{tmp}/drawA", f"{tmp}/drawB"
        for d, bb, att in ((dA, bA, {0: 1, 1: 2, 2: 1}), (dB, bB, {5: 1, 6: 1, 7: 1})):
            os.makedirs(d)
            np.savez(f"{d}/peel_t_rows.npz", x=np.arange(11.0), intissue=it2, bed=bb)
            with open(f"{d}/peel_t_beds.tsv", "w") as fh:
                fh.write("bed\tround\tattempts\ttop_genes\n")
                for b_, a_ in att.items():
                    fh.write(f"{b_}\t0\t{a_}\tG{b_}:1\n")
                fh.write("-1\t0\t1\tX\n9\t1\t\tRESIDUE\n")
        rec_i, rows, summ = P.draw_of_record(dA, dB, "t", bar=0.7)
        assert rec_i == 0 and summ["stable_share"] == [0.9, 0.8], summ        # A: 9 stable of 10 in-tissue rows; B: 8
        assert [r_[0] for r_ in rows] == [0, 1, 2] and [r_[5] for r_ in rows] == [0, 1, 1], rows   # bed 1: attempts 2 and return 0
        assert summ["draw_dependent_rows"] == 5 and summ["draw_dependent_share"] == 0.5 and summ["needed_more_attempts"] == 1
        P.write_beds_of_record(f"{tmp}/bor.tsv", rows)
        assert open(f"{tmp}/bor.tsv").read().splitlines()[1] == "0\t0\t1\t4\t1.0000\t0\tG0:1"

        rec_s, _, summ_s = P.draw_of_record(dB, dA, "t", bar=0.7)              # the second draw has the larger stable share
        assert rec_s == 1 and summ_s["record"] == dA and summ_s["stable_share"] == [0.8, 0.9], summ_s

        # ---- peel -> coarse adapter (cartoagent_lite.thin_tier.peel_coarse, the one the coarse stage runs) ----
        from cartoagent_lite import thin_tier as TT
        xy = np.column_stack([W.x, W.y]); lab0 = truth.astype(np.int64) * 10
        stable = sorted({b["bed"] for b in beds if b["bed"] >= 0 and b["stable"] == 1 and b["n_hex"] > 0})
        unst = max(stable, key=lambda b_: int((bed == b_).sum()))           # mark the largest stable bed unstable: it keeps its rows
        st_ok = [b_ for b_ in stable if b_ != unst]
        pr, pb_ = f"{tmp}/coarse_rows.npz", f"{tmp}/coarse_beds.tsv"
        np.savez(pr, x=W.x.astype(np.float32), y=W.y.astype(np.float32), bed=bed.astype(np.int32))
        with open(pb_, "w") as fh:
            fh.write("bed\tstable\tn_hex\n")
            for b_ in sorted(set(bed[bed >= 0].tolist())):
                fh.write(f"{b_}\t{int(b_ in st_ok)}\t{int((bed == b_).sum())}\n")
        jit = np.random.default_rng(1).normal(0, 0.05, xy.shape)
        quiet = lambda m: None
        cd, cl_, hb = TT.peel_coarse(xy + jit, lab0, 1.0, 30, pr, pb_, quiet, profile="pup_xenium5k")   # the pup's peel_map_min / peel_link
        on = np.isin(bed, st_ok)
        assert (bed == unst).sum() > 0 and (hb[~on] == -1).all() and (hb[on] == bed[on]).all(), "unstable / residue rows: no bed"
        for d in range(cd.max() + 1):
            m = cd == d
            assert len(np.unique(hb[m])) == 1 and m.sum() >= 30 and cl_[d] == np.bincount(lab0[m]).argmax()
        assert len(np.unique(cd[cd >= 0])) == cd.max() + 1 and (cd[hb < 0] == -1).all()
        want = {int(np.bincount(lab0[bed == b_]).argmax()) for b_ in st_ok if (bed == b_).sum() >= 30}
        assert set(cl_.tolist()) == want and cd.max() + 1 == len(want), (cl_, want)
        try:
            TT.peel_coarse(xy + 10.0, lab0, 1.0, 30, pr, pb_, quiet, profile="pup_xenium5k")
            raise RuntimeError("a mapping share under 90 % must stop")
        except SystemExit:
            pass
        # link radius: one stable bed in two 10 x 10 blocks two pitches apart = two domains at 1.5 pitch (one at 3)
        gx, gy = np.meshgrid(np.arange(22.0), np.arange(10.0)); gx, gy = gx.ravel(), gy.ravel()
        keep = (gx < 10) | (gx >= 12); gx, gy = gx[keep], gy[keep]
        np.savez(pr, x=gx.astype(np.float32), y=gy.astype(np.float32), bed=np.zeros(len(gx), np.int32))
        open(pb_, "w").write("bed\tstable\tn_hex\n0\t1\t200\n")
        cd2, cl2, _ = TT.peel_coarse(np.column_stack([gx, gy]), np.where(gx < 10, 3, 4), 1.0, 50, pr, pb_, quiet, profile="pup_xenium5k")
        assert cd2.max() + 1 == 2 and sorted(cl2.tolist()) == [3, 4], (cd2.max(), cl2)
    finally:
        shutil.rmtree(tmp)
    print("PASS test_peel: organs + background peeled in round 0, strip recovered in round 1, stop on residue < 2 %; rim keeps an "
          "own-tissue strip and extends a same-topic fragment; merge/classveto fold same-tissue same-class beds only; gate; stop "
          "rules; A9 defaults; sections and units_per_um invariant; kit record classes; draw of record; peel -> coarse")


def test_composition_profile():
    """A composition peel (kit profile composition): within-round classes on the mean seed-1 posterior, cross-round tests on gene
    profiles at cut_gene. On the demo seed 1 splits the background into three topic bands of one gene profile: the gene peel
    classes them as one tissue (6 classes in round 0), the composition peel as three (8); the organs peel to the same beds
    either way, and the residue rounds run the cross-round tests (A9 defaults: rim, merge, gate, classveto). A composition peel
    without cut_gene, and a cosine between profiles of different spaces (K factors vs F genes), are refused."""
    tmp = tempfile.mkdtemp()
    try:
        W = World(f"{tmp}/w", np.random.default_rng(0))
        _, bsg, rg = W.run("gene")
        _, bsc, rc = W.run("comp", profile="composition", cut_gene=0.9)
        assert (rg[0]["n_classes"], rc[0]["n_classes"]) == (6, 8), (rg[0], rc[0])   # switch off -> 6: the background bands merge
        organs = lambda bs: sorted(b["n_hex"] for b in bs if b["round"] == 0 and b["bed"] >= 0 and b["n_hex"] == 898)  # noqa: E731
        assert organs(bsg) == organs(bsc) == [898] * 4, (organs(bsg), organs(bsc))
        assert len(rc) > 1 and any(b.get("cos_to_bed") for b in bsc if b["round"] > 0), "the cross-round tests did not run"
        for bad in (lambda: W.run("nocut", profile="composition"), lambda: P.sqrt_cos(np.ones(8), np.ones(W.F))):
            try:
                bad(); raise RuntimeError("accepted")
            except AssertionError:
                pass
    finally:
        shutil.rmtree(tmp)
    print("PASS test_composition_profile: composition classes split the background's topic bands (8 vs 6), organs peel alike, "
          "cross-round tests on gene profiles; no cut_gene and mixed spaces refused")


def test_seed_workers_fit_the_cores():
    import functools
    from cartoagent_lite.peel import seed_workers, punkst_fit
    f8 = functools.partial(punkst_fit, threads=8)
    assert seed_workers(f8, cores=32) == 3 and seed_workers(f8, cores=16) == 2 and seed_workers(f8, cores=4) == 1
    assert seed_workers(lambda *a: None, cores=2) == 2                     # a stub has no threads: one each
    assert seed_workers(punkst_fit, cores=4) == 1 and seed_workers(punkst_fit, cores=12) == 3   # bare punkst_fit: its default 4 threads
    print("PASS test_seed_workers: min(3, cores // threads), at least 1")


if __name__ == "__main__":
    test_seed_workers_fit_the_cores()
    test_composition_profile()
    main()
