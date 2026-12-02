#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-02 (k_report.py, nearest.py and the rules of ksuggest.py for one
#   published model per K). Transform: author. Offline: made-up models on a lattice of hexagons, and a toy Catalog
#   folder with hexagon files written by tests/pmtiles_toy.py.
"""cartoagent_lite.k_report, nearest and the general forms of ksuggest's rules.

  - nearest.knn: against every distance, for the points themselves and for other queries, on an even and a very
    uneven set of points
  - ksuggest for one published model per K: twin_pairs (K = 1 too), suggest and k_rules without a stability
    column and with missing values, the wording of a near-duplicate reason
  - common_hexagons: another order and an extra hexagon do not matter; another hexagon grid stops
  - report: planted near-empty, scattered and near-duplicate factors are counted, and the rules read them
  - the script on a toy Catalog: the files, the table, the figure with no caption text in it, the settings file, a
    box, a list of models, and every stop with its one sentence
  - no scipy is imported on the way

Run: python3 tests/test_k_report.py   (needs numpy, pandas and matplotlib; prints SKIP without them)
"""

import contextlib
import importlib.util
import io
import os
import shutil
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)
os.environ["CARTOAGENT_LITE_INDEX"] = os.path.join(TESTS_DIR, "fixtures", "cartostore", "index")

if any(importlib.util.find_spec(p) is None for p in ("numpy", "pandas", "matplotlib")):
    print("SKIP tests/test_k_report.py (numpy, pandas or matplotlib not importable)")
    sys.exit(0)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import pmtiles_toy as tiles  # noqa: E402
from cartoagent_lite import k_report as kr  # noqa: E402
from cartoagent_lite import ksuggest as ks  # noqa: E402
from cartoagent_lite import nearest  # noqa: E402

TMP = tempfile.mkdtemp(prefix="k-report-test-")
ADDR = "s3://example-bucket/toy-k/catalog.yaml"
Z, TX, TY = 18, 131072, 131071       # the tile that covers x 0..152.9 µm, y 0..152.9 µm
NX = NY = 36
PITCH = 4.0
GENES = [f"G{i:02d}" for i in range(40)]


def lattice(nx=NX, ny=NY, p=PITCH):
    j, i = np.divmod(np.arange(nx * ny), nx)
    return np.column_stack([(i + 0.5 * (j % 2)) * p + 3.0, j * p * np.sqrt(3) / 2 + 3.0])


def stops(fn, words):
    try:
        fn()
    except kr.KReportError as e:
        assert words in str(e) and "\n" not in str(e), (words, str(e))
        return
    raise AssertionError(f"no stop ({words})")


# ---------------------------------------------------------------- nearest

def check_nearest():
    rng = np.random.default_rng(1)
    even = rng.random((700, 2)) * 100
    uneven = np.vstack([rng.normal(0, 0.5, (300, 2)), rng.normal(50, 5, (300, 2)), [[900.0, -900.0]]])
    for P in (even, uneven, rng.random((7, 2))):
        D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
        np.fill_diagonal(D, np.inf)
        for k in (1, 6):
            idx, dist = nearest.knn(P, k)
            assert idx.shape == dist.shape == (len(P), k)
            assert np.allclose(dist, np.sort(D, 1)[:, :k]), "the k smallest distances"
            assert np.allclose(dist, np.take_along_axis(D, idx, 1)) and (idx != np.arange(len(P))[:, None]).all()
        Q = rng.random((50, 2)) * 300 - 100
        idx, dist = nearest.knn(P, 2, Q)
        DQ = np.sqrt(((Q[:, None] - P[None]) ** 2).sum(2))
        assert np.allclose(dist, np.sort(DQ, 1)[:, :2]) and np.allclose(dist, np.take_along_axis(DQ, idx, 1))
    # the same distance: the order of the coordinates decides, so the order of the rows does not matter
    xy = lattice(12, 12)
    order = rng.permutation(len(xy))
    a, b = nearest.knn(xy, 6)[0], nearest.knn(xy[order], 6)[0]
    back = np.empty(len(xy), np.int64)
    back[order] = np.arange(len(xy))
    assert (order[b[back]] == a).all(), "the same neighbours whatever the order of the rows"
    assert (ks.neighbours(xy, 6) == nearest.knn(xy, 6)[0]).all(), "ksuggest's neighbours are these"
    for bad in (lambda: nearest.knn(xy[:6], 6), lambda: nearest.knn(xy, 0), lambda: nearest.knn(xy[:2], 3, xy)):
        try:
            bad()
        except ValueError as e:
            assert "\n" not in str(e)
        else:
            raise AssertionError("too few points must stop")


# ---------------------------------------------------------------- the rules for one model per K

def check_rules_without_seeds():
    B = np.array([[9, 9, 0], [1, 1.2, 0], [0, 0, 5.0]])
    mx, n, pairs = ks.twin_pairs(B, 0.8)
    assert n == 1 and pairs[0][:2] == (0, 1) and abs(mx - pairs[0][2]) < 1e-12 and mx > 0.99
    assert ks.twin_pairs(B, 0.9999)[1] == 0
    mx1, n1, p1 = ks.twin_pairs(B[:, :1], 0.8)
    assert np.isnan(mx1) and n1 == 0 and p1 == [], "one factor has no pair"
    T = pd.DataFrame({"model": ["a", "b", "c", "d"], "k": [4, 8, 16, 32], "coherence": [0.9, 0.86, 0.82, 0.6],
                      "twins": [0, 1, 4, 5], "noise": [0, 0, 2, 20]})
    assert ks.suggest(T, None, None, 0.05, 0.25) == (8, ["ok", "ok", "coherence 0.820 < 0.850",
                                                         "coherence 0.600 < 0.850; noise share > 0.25 from K=32"])
    k, why = ks.suggest(T, None, None, 0.1, 0.25, twin_max_share=0.1)
    assert k == 8 and why[2] == "near-duplicate factor pairs 4 > max(1, 0.1 * K 16)", why
    s = {"low_coh_tol": 0.05, "fine_coh_tol": 0.1, "noise_max_share": 0.25, "twin_max_share": 0.1,
         "distinct_max": 0.8}
    r = ks.k_rules(T, s)
    assert r["region"]["pick"] == "b" and r["programs"]["pick"] == "c", r
    assert r["region"]["rule"] == ks.REGION_RULE and r["programs"]["rule"] == ks.PROGRAMS_RULE
    assert "near-duplicate factor pairs (cosine >= 0.8) <= max(1, 0.1 * K)" in r["region"]["text"]
    assert ">= best -" in r["region"]["text"] and "seed" not in r["region"]["text"], "no stability without seeds"
    assert "near-duplicate" not in r["programs"]["text"]
    assert r["programs"]["reasons"] == {"a": "ok", "b": "ok", "c": "ok", "d": "coherence 0.600 < 0.800; noise "
                                        "share > 0.25 from K=32"}
    # a stability column with values joins the rule; a missing value sets no condition for that row
    s2 = dict(s, low_stab_tol=0.05, fine_stab_tol=0.1)
    r2 = ks.k_rules(T.assign(seed_ari=[0.9, 0.7, np.nan, 0.9]), s2)
    assert r2["region"]["reasons"]["b"] == "seed_ari 0.700 < 0.850" and "seed_ari >= best - 0.05" in \
        r2["region"]["text"], r2["region"]
    assert r2["programs"]["text"] == r["programs"]["text"], "the other rule has no stability column"
    # with a stability column on every row the rule is what a sweep of repeated fits gets
    k3, why3 = ks.suggest(T.assign(ari_mean=[0.9, 0.9, 0.7, 0.9]), "ari_mean", 0.05, 0.05, 0.25)
    assert k3 == 8 and why3[2] == "ari_mean 0.700 < 0.850; coherence 0.820 < 0.850", why3


# ---------------------------------------------------------------- made-up models on one lattice

def planted():
    """Three models on one lattice. m4: four quadrants. m8: each quadrant in two halves; factors 6 and 7 have
    nearly the same genes (a near-duplicate pair). m12: m8's labels, with factor 8 on one hexagon (near-empty),
    factor 9 on every 11th hexagon of the lower half (scattered), and factors 10 and 11 on no hexagon."""
    rng = np.random.default_rng(3)
    xy = lattice()
    j, i = np.divmod(np.arange(NX * NY), NX)
    quad = (i >= NX // 2).astype(int) + 2 * (j >= NY // 2)
    half = ((i % (NX // 2)) >= NX // 4).astype(int)
    lab8 = quad * 2 + half
    lab12 = lab8.copy()
    low = np.flatnonzero(j < NY // 2)
    lab12[low[::11]] = 9
    lab12[len(xy) - 1] = 8

    def beta(K, twin=None):
        B = rng.random((len(GENES), K)) * 0.05
        for k in range(K):
            B[(3 * k) % len(GENES):(3 * k) % len(GENES) + 3, k] += 5.0
        if twin:
            B[:, twin[1]] = B[:, twin[0]] * rng.normal(1.0, 0.02, len(GENES)).clip(0.5)
        return B
    return xy, [{"model": "t12-f12", "B": beta(12, (6, 7)), "lab": lab12, "names": {9: "Speckle"}},
                {"model": "t12-f4", "B": beta(4), "lab": quad},
                {"model": "t12-f8", "B": beta(8, (6, 7)), "lab": lab8}]


def check_report():
    xy, models = planted()
    T, F, rules, s = kr.report(models, xy)
    assert list(T.columns) == kr.TABLE_COLS and list(F.columns) == kr.FACTOR_COLS
    assert T["model"].tolist() == ["t12-f4", "t12-f8", "t12-f12"] and T["k"].tolist() == [4, 8, 12]
    assert T["hexagons"].tolist() == [NX * NY] * 3
    assert T["near_empty"].tolist() == [0, 0, 3] and T["in_use"].tolist() == [4, 8, 9], T
    assert T["scattered"].tolist() == [0, 0, 2], T          # the speckle, and the one-hexagon factor
    assert T["noise_layers"].tolist() == [0, 0, 4], T       # near-empty or scattered, each factor once
    assert T["near_duplicate_pairs"].tolist() == [0, 1, 1] and T["max_similarity"].iloc[1] > 0.95, T
    assert T["coherence"].is_monotonic_decreasing and T["coherence"].iloc[0] > 0.95
    f12 = F[F.model == "t12-f12"].set_index("factor")
    assert f12.loc[[8, 10, 11], "near_empty"].all() and not f12.loc[9, "near_empty"]
    assert f12.loc[9, "scattered"] and f12.loc[9, "name"] == "Speckle" and f12.loc[0, "name"] == "0"
    assert f12.loc[6, "near_duplicate_of"] == "7" and f12.loc[7, "near_duplicate_of"] == "6"
    assert np.isnan(f12.loc[10, "coherence"]) and f12.loc[10, "hexagon_share"] == 0
    # K = 12 has 4 noise layers of 12: above max(1, 0.25 x 12), so both rules stop there
    assert rules["region"]["pick"] == "t12-f8" and rules["programs"]["pick"] == "t12-f8", rules
    assert "noise share > 0.25 from K=12" in T["region_rule"].iloc[2]
    assert "t12-f12: 3 of its 12 factors are near-empty and 9 are in use" in kr.thumb_line(T)
    # the values are options: a lower bar for near-empty, and no factor is near-empty but the empty ones
    T2 = kr.report(models, xy, {"near_empty_share": 0.0005, "incoh": 0.0})[0]
    assert T2["near_empty"].tolist() == [0, 0, 2] and T2["scattered"].tolist() == [0, 0, 0], T2
    assert kr.report(models, xy, {"noise_max_share": 0.5})[2]["programs"]["pick"] == "t12-f12"
    stops(lambda: kr.report(models, xy, {"near_empty_share": 2}), "--near-empty-share must be a number from 0 to 1")
    stops(lambda: kr.report(models, xy[:5]), "too few")
    stops(lambda: kr.report([dict(models[1], lab=models[0]["lab"])], xy), "outside 0 to 3")
    return xy, models


def check_common_hexagons(xy):
    order = np.random.default_rng(5).permutation(len(xy))
    other = np.vstack([xy[order] + 0.01, [[999.0, 999.0]]])
    got, idx = kr.common_hexagons({"a": xy, "b": other})
    assert len(got) == len(xy) and (other[idx["b"]] - xy).max() < 0.02 and (idx["a"] == np.arange(len(xy))).all()
    got, idx = kr.common_hexagons({"a": xy, "b": xy[: len(xy) * 3 // 4]})
    assert len(got) == len(xy) * 3 // 4, "only the hexagons both have"
    stops(lambda: kr.common_hexagons({"a": xy, "b": xy + PITCH / 2}), "not fitted on the same hexagons")
    stops(lambda: kr.common_hexagons({"a": xy[:1], "b": xy}), "too few to compare")


# ---------------------------------------------------------------- the script on a toy Catalog

def hexagon_archive(path, xy, lab, K):
    feats = []
    for n, ((x, y), k) in enumerate(zip(xy, lab)):
        u, v = int(x / 152.9 * 4096), int(4096 - y / 152.9 * 4096)
        feats.append({"id": n + 1, "attrs": {"lon": float(x), "lat": float(y), "topK": int(k), "topP": 0.9,
                                             str(int(k)): 0.9},
                      "rings": [[(u - 12, v - 12), (u + 12, v - 12), (u + 12, v + 12), (u - 12, v + 12)]]})
    fields = {f: "Number" for f in ["lon", "lat", "topK", "topP"] + [str(k) for k in range(K)]}
    tiles.write_archive(path, {(Z, TX, TY): tiles.vector_tile([{"name": "hex", "features": feats}])},
                        metadata={"vector_layers": [{"id": "hex", "fields": fields}]})


def catalog_folder(xy, models):
    d = os.path.join(TMP, "catalog")
    os.makedirs(d)
    lines = ["id: toy-k", "title: toy-k", "assets:", "  sge:", "    all: genes_all.pmtiles", "  factors:"]
    extra = [dict(models[1], model="t18-f4", xy=xy + PITCH / 2), dict(models[1], model="t12-f5", nohex=True)]
    for m in models + extra:
        mid, K = m["model"], m["B"].shape[1]
        pd.DataFrame(m["B"], index=GENES, columns=range(K)).rename_axis("Feature").to_csv(
            os.path.join(d, f"{mid}-model.tsv"), sep="\t", float_format="%.4f")
        lines += [f"  - id: {mid}", f"    name: {mid}", f"    model: {mid}-model.tsv"]
        if m.get("names"):
            with open(os.path.join(d, f"{mid}-alias-ai.tsv"), "w") as fh:
                fh.write("index\talias\n" + "".join(f"{k}\t{v}\n" for k, v in m["names"].items()))
            lines.append(f"    alias_ai: {mid}-alias-ai.tsv")
        if not m.get("nohex"):
            hexagon_archive(os.path.join(d, f"{mid}.pmtiles"), m.get("xy", xy), m["lab"], K)
            lines += ["    pmtiles:", f"      hex: {mid}.pmtiles"]
    with open(os.path.join(d, "catalog.yaml"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return d


def run(catalog, *extra, name="k"):
    out = tempfile.mkdtemp(dir=TMP)
    so, se = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
        code = kr.main(["--dataset", ADDR, "--catalog-dir", catalog, "--out-dir", out, "--name", name, *extra])
    return code, so.getvalue(), se.getvalue(), out


def script_stops(r, words):
    code, so, se, _out = r
    err = [ln for ln in se.splitlines() if ln.startswith("error: ")]
    assert code == 2 and len(err) == 1 and words in err[0], (code, se)


def check_script(xy, models):
    cat = catalog_folder(xy, models)
    want = kr.report(models, xy)[0]
    code, so, se, out = run(cat, "--models", "t12-f4,t12-f12,t12-f8")
    assert code == 0, se
    files = sorted(os.listdir(out))
    assert files == ["k.caption.md", "k.factors.tsv", "k.pdf", "k.png", "k.settings.txt", "k.tsv"], files
    T = pd.read_csv(os.path.join(out, "k.tsv"), sep="\t")
    assert list(T.columns) == kr.TABLE_COLS and T["model"].tolist() == ["t12-f4", "t12-f8", "t12-f12"]
    for c in ("k", "hexagons", "near_empty", "in_use", "scattered", "noise_layers", "near_duplicate_pairs"):
        assert T[c].tolist() == want[c].tolist(), c
    assert np.allclose(T["coherence"], want["coherence"], atol=1e-5)
    assert T["region_rule"].tolist() == want["region_rule"].tolist()
    F = pd.read_csv(os.path.join(out, "k.factors.tsv"), sep="\t")
    assert len(F) == 24 and F[(F.model == "t12-f12") & (F.factor == 9)]["name"].item() == "Speckle"
    lines = so.splitlines()
    thumb = next(i for i, ln in enumerate(lines) if ln.startswith("Rule of thumb:"))
    rule = next(i for i, ln in enumerate(lines) if ln.startswith(ks.REGION_RULE))
    assert thumb < rule, "the rule of thumb is printed before the rules"
    assert "3 of its 12 factors are near-empty" in so and "The rules suggest; you choose K." in so
    assert all(os.path.isfile(ln) for ln in lines[-6:]), lines[-6:]
    cap = open(os.path.join(out, "k.caption.md"), encoding="utf-8").read()
    st = open(os.path.join(out, "k.settings.txt"), encoding="utf-8").read()
    assert "near-empty" in cap and "Rule of thumb" in cap and "the choice of K is yours" in cap
    for words in ("near-empty share", "0.001", "noise max share", "0.25", "seed stability: not measured",
                  "set on one or two other studies", "No punkst was run", "t12-f8 (K=8)"):
        assert words in st, words
    from PIL import Image
    w, h = Image.open(os.path.join(out, "k.png")).size
    assert w > 1.5 * h, "two plain panels side by side; the caption is in its own file"
    # auto: the models of several hexagon widths stop; one width goes through
    script_stops(run(cat), "several widths")
    script_stops(run(cat, "--models", "t12-f4,t18-f4"), "not fitted on the same hexagons")
    script_stops(run(cat, "--models", "t12-f4,t12-f5"), "no hexagon file for model t12-f5")
    script_stops(run(cat, "--models", "t12-f4,t99-f4"), "no model t99-f4")
    script_stops(run(cat, "--models", "t12-f4", "--box", "5,5,1"), "--box must be")
    script_stops(run(cat, "--models", "t12-f4", "--box", "900,900,950,950"), "no hexagons in the box")
    script_stops(run(cat, "--models", "t12-f4", "--incoh", "7"), "--incoh must be a number from 0 to 1")
    # a box: the hexagons whose centre is inside; one model alone is reported with a note
    code, so, se, out = run(cat, "--models", "t12-f8", "--box", "0,0,80,80", "--no-plot", name="box")
    assert code == 0 and sorted(os.listdir(out)) == ["box.factors.tsv", "box.settings.txt", "box.tsv"], se
    n = int(((xy[:, 0] <= 80) & (xy[:, 1] <= 80)).sum())
    assert pd.read_csv(os.path.join(out, "box.tsv"), sep="\t")["hexagons"].tolist() == [n]
    assert "One model only" in so and "(box 0,0,80,80)" in open(os.path.join(out, "box.settings.txt")).read()


CHECKS = [check_nearest, check_rules_without_seeds]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
        xy, models = check_report()
        print("  ok: report")
        check_common_hexagons(xy)
        print("  ok: common_hexagons")
        check_script(xy, models)
        print("  ok: script")
        assert "scipy" not in sys.modules, "the K report must run without scipy"
        print("  ok: no scipy")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print("PASS tests/test_k_report.py (6 checks)")


if __name__ == "__main__":
    main()
