#!/usr/bin/env python3
# Provenance: authored 2026-10-27 for the generalizable-gates sweep (user ruling
#   "profile, not default"; docs/profiles.md). Transform: author. OFFLINE: no
#   inputs are read -- every refusal fires before any file is opened.
"""Profile wiring of the factor-vetting scripts: the pup profile carries the
values the code used to hard-wire (unchanged), a run with no profile refuses
(ProfileRequired) before touching any input, and MOSTA declares only what it
has. Run: python3 tests/test_factor_vet_profiles.py"""

import os
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts"))

from cartoagent_lite import profiles  # noqa: E402
from cartoagent_lite.profiles import ProfileRequired  # noqa: E402

PUP = profiles.load("pup_xenium5k")
MOSTA = profiles.load("mosta_stereoseq")


def expect_required(fn, key):
    try:
        fn()
    except ProfileRequired as e:
        assert key in str(e), (key, str(e))
        return
    raise AssertionError(f"expected ProfileRequired naming {key}")


def test_pup_values_unchanged():
    """The pup profile holds exactly the literals the code carried before the sweep."""
    want = {
        ("factor_evidence", "hotspot_min_hex"): 50,
        ("factor_evidence", "global_hotspot_divisor"): 100,
        ("factor_evidence", "focus_hotspot_frac"): 0.05,
        ("factor_evidence", "neighbour_list_len"): 8,
        ("factor_evidence", "class_share_floor"): 0.005,
        ("factor_evidence", "class_share_top"): 5,
        ("factor_evidence", "top_genes"): 20,
        ("factor_evidence", "attractor_top_k"): 6,
        ("factor_evidence", "default_model"): "t18-f48",
        ("factor_evidence", "focus_registry"): "data/factor_vetting/arms.json",
        ("class_evidence", "min_join_coverage"): 0.99,
        ("class_evidence", "top_factors"): 8,
        ("class_evidence", "genes_per_factor"): 8,
        ("class_evidence", "gene_factors"): 4,
        ("class_evidence", "max_genes"): 24,
        ("anchor_concordance", "min_cover"): 0.05,
        ("subfloor_sweep", "floor"): 200,
        ("factor_probe", "fallback_catalog"): "t18",
        ("factor_xk", "catalog"): "t18",
        ("factor_xk", "xk_stable_min"): 0.60,
        ("factor_xk", "xk_low_max"): 0.30,
        ("factor_xk", "empty_slot_frac"): 0.9,
        ("factor_xk", "eff_genes_drift_tol"): 1.5,
        ("factor_xk", "canonical_model"): "t18-f192",
        ("factor_xk", "canonical_others"): ["t18-f48", "t18-f96"],
        ("factor_vet_driver", "attractor_top_k"): 6,
        ("factor_vet_driver", "anchor_mass_frac_min"): 0.005,
        ("factor_vet_driver", "arms"): ["f48", "f96", "f192val"],
    }
    for (m, k), v in want.items():
        assert PUP.get(m, k) == v, (m, k, PUP.get(m, k), v)
    # display forms the prompts and awk selectors print
    assert f"{PUP.get('factor_xk', 'xk_stable_min'):.2f}" == "0.60"
    assert f"{PUP.get('factor_xk', 'xk_low_max'):.2f}" == "0.30"
    assert f"{PUP.get('factor_vet_driver', 'anchor_mass_frac_min'):g}" == "0.005"


def test_mosta_declares_only_what_it_has():
    """MOSTA has no vetting partition, catalog or prior verdicts: those keys are
    absent (a MOSTA run passes them explicitly or refuses); the generic sizes are
    present as inherited."""
    for m, k in (("factor_evidence", "default_model"), ("factor_evidence", "focus_registry"),
                 ("factor_xk", "catalog"), ("factor_probe", "fallback_catalog"),
                 ("factor_vet_driver", "arms")):
        assert not MOSTA.has(m, k), (m, k)
    for m, k in (("factor_evidence", "hotspot_min_hex"), ("anchor_concordance", "min_cover"),
                 ("subfloor_sweep", "floor"), ("factor_xk", "empty_slot_frac"),
                 ("class_evidence", "min_join_coverage")):
        assert MOSTA.provenance(m, k).startswith("INHERITED"), (m, k)


def test_factor_evidence_refuses_without_profile():
    import factor_evidence as fe
    expect_required(lambda: fe.main(["--profile", "none"]), "factor_evidence.default_model")
    explicit = ["--model", "x", "--assignments", "a.tsv.gz", "--geojson", "g.json",
                "--focus-classes", "C", "--xk", "xk.tsv", "--out", os.devnull]
    expect_required(lambda: fe.main(explicit), "factor_evidence.hotspot_min_hex")
    expect_required(lambda: fe.focus_default(None), "factor_evidence.focus_registry")
    # MOSTA: every size is declared, so it gets past the profile and fails only on
    # the (absent) input file
    try:
        fe.main(explicit + ["--profile", "mosta_stereoseq"])
        raise AssertionError("ran on absent inputs")
    except ProfileRequired as e:
        raise AssertionError(f"MOSTA refused on a profile key: {e}")
    except (OSError, SystemExit):
        pass


def test_class_evidence_refuses_without_profile():
    import class_evidence as ce
    args = ["--assignments", "a", "--hex-tsv", "h", "--info", "i", "--alias", "x",
            "--out", os.devnull]
    expect_required(lambda: ce.main(args), "class_evidence.top_factors")
    expect_required(lambda: ce.main(args + ["--top-factors", "8", "--genes-per-factor", "8"]),
                    "class_evidence.gene_factors")


def test_anchor_concordance_refuses_without_profile():
    import anchor_concordance as ac
    args = ["--assignments", "a", "--anchors", "b", "--out", os.devnull]
    expect_required(lambda: ac.main(args), "anchor_concordance.min_cover")


def test_subfloor_sweep_refuses_without_profile():
    import subfloor_sweep as ss
    args = ["--masks", "m.npz", "--hexdom", "h", "--theta", "t", "--out",
            os.path.join(tempfile.gettempdir(), "x")]
    expect_required(lambda: ss.main(args), "subfloor_sweep.floor")


def test_factor_xk_refuses_without_profile():
    try:
        import numpy  # noqa: F401
    except ImportError:
        print("SKIP factor_xk: numpy not available")
        return
    import factor_xk as fx
    expect_required(lambda: fx.main(["--model", "t18-f48", "--workdir", tempfile.mkdtemp()]),
                    "factor_xk.catalog")
    # --validate is a pup instrument: MOSTA declares no canonical pins
    expect_required(lambda: fx.main(["--model", "m", "--catalog", "t18", "--validate",
                                     "--profile", "mosta_stereoseq",
                                     "--workdir", tempfile.mkdtemp()]),
                    "factor_xk.eff_genes_drift_tol")


def test_factor_probe_fallback_catalog():
    import factor_probe as fp
    expect_required(lambda: fp.resolve_catalog(None, None, None), "factor_probe.fallback_catalog")
    expect_required(lambda: fp.resolve_catalog(None, None, "mosta_stereoseq"),
                    "factor_probe.fallback_catalog")
    cfg = fp.resolve_catalog(None, None, "pup_xenium5k")
    assert cfg["catalog_id"] == "xenium-prime-mouse-pup-ffpe-v2-20251221", cfg


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print(f"ok {name}")
    print("PASS test_factor_vet_profiles")
