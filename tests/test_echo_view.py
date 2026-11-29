"""echo_view: band strings and carriers parse; screen counts by figure word; pair finds the row; bad input refuses."""
import csv
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite import echo_view as E
from cartoagent_lite import profiles

PROFILE = "pup_xenium5k"        # the counts below were written for the former default --enrich 2.0

COLS = ["factor", "bed", "enrichment", "verdict", "rung1_all", "rung2_genes", "payload"]
ROWS = [
    ["120", "T103", "29.388", "ECHO-1", "0.008",
     "Foxj1:fail(0.3x,0.5xraw,0.006/hex,n=2);Kiss1r:NOT_MEASURED(0.4x,0.6xraw,0.003/hex,n=1);Pifo:NOT_MEASURED",
     "echo-of: borrowed carriers Pltp(owner F13 0.15), Rnaset2a(owner F89 0.08), Rbp1(owner F55 0.19)"],
    ["103", "T103", "117.2", "GENUINE", "0.81", "Dct:pass(80.1x,95.0xraw,0.912/hex,n=812)", ""],
    ["5", "T103", "3.1", "MIDDLE", "0.4", "", ""],
    ["6", "T103", "2.5", "INCONCLUSIVE", "", "", "no testable core gene"],
    ["7", "T103", "1.5", "GENUINE", "", "", ""],            # not enriched: outside the screen
    ["8", "T103", "4.0", "AMBIENT-DECLARED", "", "", ""],
]


def main():
    d = tempfile.mkdtemp()
    p = os.path.join(d, "pv.tsv")
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(COLS); w.writerows(ROWS)
    rows = E.read(p)
    s = E.screen(rows, legacy=True, profile=PROFILE)             # a pre-v1 table, read with the pre-v1 words explicitly
    assert (s["confirmed"], s["not the program"], s["unclear"], s["unclear (untestable)"], s["other"], s["total"]) == (1, 1, 1, 1, 1, 5), s
    q = E.pair(rows, "F120", "T103", legacy=True)
    assert q["word"] == "not the program" and abs(q["owned"] - 0.008) < 1e-9
    for bad in (lambda: E.screen(rows, profile=PROFILE), lambda: E.pair(rows, "F120", "T103")):   # pre-v1 codes are never mapped to v1 words
        try:
            bad(); raise AssertionError("a pre-v1 table must refuse the v1 labels")
        except ValueError as e:
            assert "presence_v1" in str(e), e
    # presence rule v1: labels from presence_v1, 'genes only' names its evidence genes from the table, lines from v1_genes
    pv1 = os.path.join(d, "pv1.tsv")
    with open(pv1, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLS + ["presence_v1", "evidence_genes", "v1_genes"])
        w.writerows([ROWS[0] + ["no qualifying core evidence", "", "Foxj1:fail@1.62;Kiss1r:NOT_MEASURED@3;Pifo:NOT_MEASURED@3"],
                     ROWS[1] + ["program supported", "Dct", "Dct:pass@2.1"],
                     ROWS[2] + ["genes only", "Tnfsf11,Ccl19", ""], ROWS[3] + ["unassessable", "", ""],
                     ROWS[4] + ["program supported", "", ""], ROWS[5] + ["AMBIENT-DECLARED", "", ""]])
    r1 = E.read(pv1)
    s1 = E.screen(r1, profile=PROFILE)
    assert [s1[k] for k in E.LABELS + ("other", "total")] == [1, 1, 1, 1, 1, 5], s1
    assert E.pair(r1, 120, "T103")["word"] == "no qualifying core evidence" and E.pair(r1, 5, "T103")["word"] == "genes only: Tnfsf11, Ccl19"
    assert E.pair(r1, 103, "T103")["lines"] == {"Dct": 2.1} and E.pair(r1, 120, "T103")["lines"]["Foxj1"] == 1.62
    assert E.label({"presence_v1": "genes only", "evidence_genes": "Tnfsf11"}, genes=False) == "genes only"
    assert q["genes"][0][:3] == ("Foxj1", "fail", 0.3) and q["genes"][2][:2] == ("Pifo", "NOT_MEASURED")
    assert q["carriers"] == [("Pltp", 13, 0.15), ("Rnaset2a", 89, 0.08), ("Rbp1", 55, 0.19)]
    assert E.pair(rows, 103, "T103", legacy=True)["genes"][0][2] == 80.1
    assert E.carriers("echo-of: nothing localized (core scatter 0.2-1.0x comp, floor-fail)") == []
    for bad in (lambda: E.pair(rows, 999, "T103"), lambda: E.genes("Foxj1:fail(0.3x)")):
        try:
            bad(); raise AssertionError("should refuse")
        except ValueError:
            pass
    assert E.word("ECHO-3") == "not the program" and E.word("EYES") == "other"   # legacy code (tables before 2026-10-22)
    assert [E.word(v) for v in ("NOTPROG-BORROWED", "NOTPROG-TAIL", "NOTPROG-UNLOCALIZED")] == ["not the program"] * 3
    assert E.carriers("not the program: borrowed carriers Pltp(owner F13 0.15)") == [("Pltp", 13, 0.15)]
    # generalizable-gates sweep (2026-10-27): no --enrich and no profile refuses (no 2.0 default), the CLI included; an
    # explicit value needs no profile; the MOSTA profile declares the same inherited baseline
    for bad in (lambda: E.screen(r1), lambda: E.main(["screen", "--verdicts", pv1])):
        try:
            bad(); raise AssertionError("the screen ran with no baseline and no profile")
        except profiles.ProfileRequired as e:
            assert "echo_view.enrich_min" in str(e), e
    assert E.screen(r1, enrich_min=2.0) == s1 and E.screen(r1, profile="mosta_stereoseq") == s1
    assert profiles.is_unmeasured(E._prof_value(None, "record_pass_line", optional=True))   # the png draws no reference line
    print("PASS test_echo_view: band strings and ECHO-1 carriers parse, the screen counts by figure word, pair finds "
          "the row, malformed input refuses")


if __name__ == "__main__":
    main()
