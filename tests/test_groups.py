#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-12-01 (label groups); the checks of the file, the rules and the
#   remapping follow cartoagent's tests/test_groups.py (seqscope/cartoagent, MIT). Transform: author. Offline: made-up
#   tables, and the toy Dataset with a stand-in for punkst of tests/test_crosstab.py.
"""cartoagent_lite.groups: the groups table (its blocks, colours, order, background), the rules (layer and label, the
most specific wins), labels no rule takes, the remapping of a molecule table's label slots, the group columns of
composition and crosstab tables, the check script, and --groups on composition.py and crosstab.py (a group's mass is
the sum of its members' masses).

Run: python3 tests/test_groups.py   (needs numpy, pandas and matplotlib)
"""

import os
import shutil
import sys

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)
sys.path.insert(0, TESTS_DIR)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import test_crosstab as XT  # noqa: E402  (the toy Dataset with cells; its TMP folder is used and removed here)
from cartoagent_lite import composition as C  # noqa: E402
from cartoagent_lite import crosstab as X  # noqa: E402
from cartoagent_lite import groups as G  # noqa: E402
from cartoagent_lite import regions as R  # noqa: E402

TMP = XT.TMP

GROUPS = """# test groups
group\tcolor\torder\tbackground
Podocyte\t#00e5ff\t1\tfalse
Endothelial\t#f80\t2\t
Mesangial\t\t3\tno
All_Other\t\t9\ttrue

layer\tlabel\tgroup\tname
t12_f48\t27\tPodocyte\tignored
t12-f48\t25\tEndothelial
t12-f48\t1\tEndothelial
xeniumranger\tPodocyte*\tPodocyte
xeniumranger\tEndothelium*\tEndothelial
topact\tpod\tPodocyte
topact\tOther\tMix
*\t*\tAll_Other
"""


def gfile(text=GROUPS, name="t.groups.tsv"):
    p = os.path.join(TMP, name)
    with open(p, "w") as fh:
        fh.write(text)
    return p


def stops(fn, *args, words=""):
    try:
        fn(*args)
    except G.GroupsError as e:
        assert words in str(e) and str(e).endswith(".") and "\n" not in str(e), e
        return
    raise AssertionError(f"{fn.__name__} must stop")


def check_table():
    g = G.load_groups(gfile())
    assert g.names == ["Podocyte", "Endothelial", "Mesangial", "All_Other", "Mix"], g.names   # Mix: map only
    assert g.index("Podocyte") == 0 and g.index("Mix") == 4 and g.index(G.UNGROUPED) == 5
    assert g.is_background("All_Other") and not g.is_background("Endothelial")
    assert g.color("Endothelial") == "#ff8800" and g.color("All_Other") == G.BACKGROUND_HEX
    assert g.color("Mesangial").startswith("#") and g.color(G.UNGROUPED) == G.UNGROUPED_HEX
    stops(g.index, "nope", words="not in the groups table")


def check_rules():
    notes = []
    g = G.load_groups(gfile(), note=lambda f, *a: notes.append(f % a))
    assert g.group_of("t12-f48", 27) == "Podocyte"
    assert g.group_of("t12_f48_pixel", 25) == "Endothelial"          # any spelling of the layer id
    assert g.group_of("t12-f48", 3) == "All_Other"                    # '*' row
    assert g.group_of("xeniumranger-cell", 4, "Podocyte_1") == "Podocyte"   # a model's rule holds for its -cell layer
    assert g.group_of("topact", 0, "POD") == "Podocyte"                # an exact name, any case
    assert g.group_of("topact", 9, "Other") == "Mix"
    assert G.layer_key("xr_cell") == "xr-cell" and G.layer_key("t12_f48_pixel") == "t12-f48"
    only = G.load_groups(gfile("layer\tlabel\tgroup\nA\t0\tX\n", "only.tsv"), note=lambda f, *a: notes.append(f % a))
    mp = only.resolve("A", {0: "a", 1: "b"})
    assert mp == {0: "X", 1: G.UNGROUPED} and only.uses_ungrouped(mp) and "match no rule" in notes[-1]


def check_bad_files():
    stops(G.load_groups, gfile("group\tcolor\nA\t#000000\n", "nomap.tsv"), words="has no map")
    stops(G.load_groups, os.path.join(TMP, "missing.tsv"), words="was not found")
    stops(G.load_groups, gfile("layer\tlabel\tgroup\nA\t0\n", "short.tsv"), words="needs a layer, a label")
    stops(G.load_groups, gfile("group\tcolor\nA\tred-ish\n\nlayer\tlabel\tgroup\nA\t0\tA\n", "col.tsv"),
          words="not a hex colour")
    stops(G.load_groups, gfile("group\tcolor\nA\t\nA\t\n\nlayer\tlabel\tgroup\nA\t0\tA\n", "dup.tsv"),
          words="twice")
    g = G.load_groups(gfile())
    out = G.write_groups(os.path.join(TMP, "w.tsv"), g.table, [{"layer": "A", "label": 0, "group": "Podocyte"}],
                         comment="hello")
    g2 = G.load_groups(out)
    assert g2.names == g.names and g2.group_of("A", 0) == "Podocyte" and open(out).readline() == "# hello\n"
    stops(G.write_groups, os.path.join(TMP, "e.tsv"), g.table, [], words="empty map")


def check_remap():
    lut = np.array([0, 0, 1])
    K, P = G.remap_slots([[0, 1, 2], [2, -1, 5]], [[0.5, 0.3, 0.2], [0.9, 0.0, 0.1]], lut)
    assert K[0].tolist() == [0, 1, -1] and np.allclose(P[0], [0.8, 0.2, 0.0])
    assert K[1].tolist() == [1, -1, -1] and np.allclose(P[1], [0.9, 0, 0])   # K 5 beyond lut: missing
    g = G.load_groups(gfile())
    t = XT.table()
    lm = C.Layer("m", 3, {0: "zero", 1: "one", 2: "two"}, {})
    lc = C.Layer("c", 2, {0: "cellA", 1: "cellB"}, {})
    rules = gfile("group\tcolor\nP\t#ff0000\nQ\t#0000ff\n\nlayer\tlabel\tgroup\nm\t0\tP\nm\t1\tP\nm\t2\tQ\n"
                  "c\t*\tQ\n", "pq.tsv")
    gq = G.load_groups(rules)
    out, (gm, gc), maps = G.remap(t, [lm, lc], gq)
    assert gm.names == {0: "P", 1: "Q"} and gm.colors == {0: "#ff0000", 1: "#0000ff"} and gm.n_labels == 2
    assert maps == {"m": {0: "P", 1: "P", 2: "Q"}, "c": {0: "Q", 1: "Q"}}
    assert out["m_K1"].tolist() == [0, 0, 0, 0, 1, -1] and np.allclose(out["m_P1"], [1.0, 1.0, 1.0, 1.0, 1.0, 0.0])
    assert out["c_K1"].tolist() == [1, 1, 1, -1, -1, 1] and "cell_id" in out.columns and t["m_K1"].iloc[0] == 0
    # a group's mass is the sum of its members' masses
    base = C.composition(t, [lm, lc])
    grp = G.annotate_composition(C.composition(out, [gm, gc]), gq, maps)
    for lay, k, members in (("m", 0, [0, 1]), ("m", 1, [2]), ("c", 1, [0, 1])):
        b = base[(base.layer == lay) & base.K.isin(members)]["mass"].sum()
        assert np.isclose(grp[(grp.layer == lay) & (grp.K == k)]["mass"].iloc[0], b)
    assert grp.loc[(grp.layer == "m") & (grp.K == 0), "members"].iloc[0] == "0,1"
    assert list(grp.columns[-3:]) == ["groups", "members", "background"]
    # the crosstab on groups: joint of groups = summed joints of members; the no-cell rows keep their colour
    ct, _ = X.with_outside(out, gc, gm, ("a",))
    ct = G.annotate_crosstab(X.add_colors(ct, gc.colors, gm.colors), gq, {"c": maps["c"], "m": maps["m"]})
    ct0, _ = X.with_outside(t, lc, lm, ("a",))
    assert np.isclose(ct[(ct.K_a == 1) & (ct.K_b == 0)]["joint"].iloc[0],
                      ct0[(ct0.K_a >= 0) & ct0.K_b.isin([0, 1])]["joint"].sum())
    assert (ct.loc[ct.K_a == -1, "color_a"] == X.OUTSIDE[-1][1]).all()
    assert (ct.loc[ct.K_a == 1, "color_a"] == "#0000ff").all() and ct.loc[ct.K_a == 1, "members_a"].iloc[0] == "0,1"
    assert {"background_a", "background_b", "groups"} <= set(ct.columns)


def check_resolve():
    g = G.load_groups(gfile())
    t = G.resolve_table(g, {"topact": {0: "POD", 1: "x"}, "t12-f48": {1: "a", 27: "b", 3: "c"}})
    assert list(t.columns) == G.RESOLVED_COLS
    assert t[["layer", "K", "group"]].values.tolist() == [
        ["topact", 0, "Podocyte"], ["t12-f48", 27, "Podocyte"], ["t12-f48", 1, "Endothelial"],
        ["topact", 1, "All_Other"], ["t12-f48", 3, "All_Other"]]
    assert G.explicit_members(g, "t12-f48") == {"Podocyte": [27], "Endothelial": [1, 25]}
    assert G.members_by_group(g, "t12-f48", {1: "a", 3: "c"}) == {"Endothelial": [1], "All_Other": []}
    lines = G.settings_lines(g, {"t12-f48": {1: "Endothelial", 3: "All_Other", 25: "Endothelial"}})
    assert lines[1] == "groups of t12-f48: Endothelial <- 1,25; All_Other <- 3", lines


def check_scripts():
    folder, mol, ctab = XT.toy_dataset()
    punkst = XT.toy.stand_in(TMP)
    os.environ["FAKE_PUNKST_SOURCE"], os.environ["FAKE_PUNKST_CELLS"] = mol, ctab
    roi = R.write_roi(os.path.join(TMP, "patch.geojson"),
                      [np.array([[10, 60], [160, 60], [160, 160], [10, 160], [10, 60]], float)], "patch",
                      catalog_id="toy-layers")
    out_dir, work = os.path.join(TMP, "results"), os.path.join(TMP, "work")
    gf = gfile("group\tcolor\torder\tbackground\nimmune\t#d62728\t1\tfalse\nother\t#bdbdbd\t2\ttrue\n\n"
               "layer\tlabel\tgroup\ntoyR\t*Cell\timmune\ntoyC-cell\t1\timmune\n*\t*\tother\n", "toy.groups.tsv")
    # the check script: the file alone, then against the Dataset's layers
    code, out, err = XT.run(G.main, [gf])
    assert code == 0 and "immune" in out and "3 rules" in out, err
    code, out, err = XT.run(G.main, [gf, "--dataset", XT.ADDR, "--catalog-dir", folder, "--models", "toyR,toyC-cell",
                                     "--out-dir", out_dir])
    assert code == 0, err
    res = pd.read_csv(os.path.join(out_dir, "toy.groups.resolved.tsv"), sep="\t")
    assert res[res.group == "immune"][["layer", "K"]].values.tolist() == [["toyR", 1], ["toyR", 3], ["toyC-cell", 1]]
    code, out, err = XT.run(G.main, [gf, "--models", "toyR"])
    assert code == 2 and "needs --dataset" in err and err.count("\n") == 1, err
    code, out, err = XT.run(G.main, [os.path.join(TMP, "none.tsv")])
    assert code == 2 and err.startswith("error: ") and err.count("\n") == 1, err
    # composition.py and crosstab.py with --groups: a group holds the sum of its members
    common = ["--dataset", XT.ADDR, "--catalog-dir", folder, "--rois", str(roi), "--box", "control=200,20,300,120",
              "--out-dir", out_dir, "--work", work, "--punkst", punkst]
    code, out, err = XT.run(C.main, ["--models", "toyR,toyC-cell", "--name", "plain", "--no-plot"] + common)
    assert code == 0, err
    code, out, err = XT.run(C.main, ["--models", "toyR,toyC-cell", "--groups", gf] + common)
    assert code == 0, err
    stem = "toyR_toyC-cell_groups"
    names = os.listdir(out_dir)
    assert all(f"{stem}.composition.{e}" in names for e in ("tsv", "summary.tsv", "png", "pdf", "caption.md",
                                                             "settings.txt")), names
    plain = pd.read_csv(os.path.join(out_dir, "plain.composition.tsv"), sep="\t")
    grp = pd.read_csv(os.path.join(out_dir, f"{stem}.composition.tsv"), sep="\t", keep_default_na=False)
    for roi_name in ("patch", "control"):
        p = plain[(plain.roi == roi_name) & (plain.layer == "toyR")]
        q = grp[(grp.roi == roi_name) & (grp.layer == "toyR")].set_index("name")
        assert np.isclose(q.at["immune", "mass"], p[p.K.isin([1, 3])]["mass"].sum())
        assert np.isclose(q.at["other", "fraction"], p[p.K.isin([0, 2])]["fraction"].sum())
        assert q.at["immune", "members"] == "1,3" and str(q.at["other", "background"]) == "True"
    settings = open(os.path.join(out_dir, f"{stem}.composition.settings.txt")).read()
    assert "groups of toyR: immune <- 1,3; other <- 0,2" in settings, settings
    assert "merged into the groups of toy.groups.tsv" in open(os.path.join(out_dir,
                                                                           f"{stem}.composition.caption.md")).read()
    code, out, err = XT.run(X.main, ["--a", "toyC-cell", "--b", "toyR", "--name", "xplain", "--no-plot"] + common)
    assert code == 0, err
    code, out, err = XT.run(X.main, ["--a", "toyC-cell", "--b", "toyR", "--groups", gf] + common)
    assert code == 0, err
    xp = pd.read_csv(os.path.join(out_dir, "xplain.crosstab.tsv"), sep="\t")
    xg = pd.read_csv(os.path.join(out_dir, "toyC-cell_x_toyR_groups.crosstab.tsv"), sep="\t", keep_default_na=False)
    p = xp[xp.roi == "patch"]
    q = xg[xg.roi == "patch"]
    assert np.isclose(q[(q.name_a == "immune") & (q.name_b == "immune")]["joint"].iloc[0],
                      p[(p.K_a == 1) & p.K_b.isin([1, 3])]["joint"].sum())
    assert np.isclose(q[(q.K_a == -1) & (q.name_b == "other")]["joint"].iloc[0],
                      p[(p.K_a == -1) & p.K_b.isin([0, 2])]["joint"].sum())
    assert {"members_a", "members_b", "background_a", "background_b", "groups"} <= set(xg.columns)
    assert os.path.exists(os.path.join(out_dir, "toyC-cell_x_toyR_groups.patch.crosstab.png"))
    code, out, err = XT.run(X.main, ["--a", "toyC-cell", "--b", "toyR", "--groups", os.path.join(TMP, "x.tsv")]
                            + common)
    assert code == 2 and "was not found" in err and err.count("\n") == 1, err


CHECKS = [check_table, check_rules, check_bad_files, check_remap, check_resolve, check_scripts]


def main():
    try:
        for fn in CHECKS:
            fn()
            print(f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_groups.py ({len(CHECKS)} checks)")


if __name__ == "__main__":
    main()
