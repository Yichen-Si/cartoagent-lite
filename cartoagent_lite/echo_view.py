# Provenance: authored for cartoagent-lite 2026-10-19 (CartoScope paper Fig S8a). Reads the home check's pair_verdicts.tsv
#   (cartoagent_lite.home_check verdicts); stdlib only, matplotlib optional for --png.
"""Enriched pairs by presence label (rule v1: program supported / genes only / no qualifying core evidence / unassessable), read back from a home check: what a plain enrichment screen would accept, and one pair's core genes.

  python -m cartoagent_lite.echo_view screen --verdicts pair_verdicts.tsv --profile NAME|PATH [--enrich X] [--pre-v1-words]
      pairs at enrichment >= X (the plain-screen baseline, not a gate; default the profile's echo_view.enrich_min, 2 on
      the pup), split by presence label (program supported / genes only / no qualifying core evidence / unassessable /
      other). No --enrich and no profile: refused (no default)
  python -m cartoagent_lite.echo_view pair --verdicts pair_verdicts.tsv --bed T103 --factor 120 [--vs 103] [--png out.png]
      [--profile NAME|PATH]   (the png's dotted reference line is the profile's echo_view.record_pass_line; none: not drawn)
      each core gene's band and fold in the bed (rung 2) and its pass line, and, for a pair that is not 'program supported',
      the genes that carry its mass

Figure words are the rule-v1 labels from the presence_v1 column (runbooks/tissue_domains.md rule 4; codes stay out of
figures): program supported, genes only: <its evidence genes, from the table, never hand-typed>, no qualifying core
evidence, unassessable. Pre-v1 codes are not mapped to v1 words: a table without presence_v1 refuses, unless --pre-v1-words
(legacy=True) renders the pre-v1 figure words (GENUINE -> confirmed, MIDDLE -> unclear, INCONCLUSIVE -> unclear
(untestable), NOTPROG-* / ECHO-n -> not the program) to reproduce a frozen pre-v1 figure.
"""
import argparse
import csv
import re
import sys

from cartoagent_lite.catalog import PRESENCE_LIGHTS, canonical

WORD = {"GENUINE": "confirmed", "MIDDLE": "unclear", "INCONCLUSIVE": "unclear (untestable)", "NOTPROG-": "not the program"}  # pre-v1 only
LABELS = tuple(PRESENCE_LIGHTS)    # program supported, genes only, no qualifying core evidence, unassessable
_LINE = re.compile(r"^(?P<gene>[^:]+):(?P<band>[A-Za-z_-]+)@(?P<line>[-\d.einf]+)$")
_GENE = re.compile(r"^(?P<gene>[^:]+):(?P<band>[A-Za-z_-]+)(?:\((?P<comp>[-\d.na]+)x,(?P<raw>[-\d.na]+)xraw,"
                   r"(?P<hex>[-\d.na]+)/hex,n=(?P<n>[-\d.na]+)\))?$")
_CARRIER = re.compile(r"([^\s,()]+)\(owner F(\d+) ([\d.]+)\)")


def label(row, genes=True):
    """The rule-v1 figure word of a pair_verdicts row: its presence_v1 label; 'genes only' carries its evidence genes from the
    table ('genes only: Tnfsf11, ...') when genes; AMBIENT-DECLARED -> 'other'. A row without presence_v1 (a pre-v1 table)
    refuses: pre-v1 codes are not mapped to v1 words."""
    p = (row.get("presence_v1") or "").strip()
    if not p:
        raise ValueError(f"pair F{row.get('factor')} x {row.get('bed')}: no presence_v1 (a pre-v1 table): re-score with "
                         f"home_check --presence-rule v1, or give --pre-v1-words to render the pre-v1 words")
    if p not in LABELS:
        return "other"
    ev = ", ".join(g for g in (row.get("evidence_genes") or "").split(",") if g)
    return f"genes only: {ev}" if p == "genes only" and genes and ev else p


def lines(field):
    """v1_genes ('gene:band@line;...') -> {gene: pass line} (the capped line each core gene was banded at)."""
    out = {}
    for tok in filter(None, (field or "").split(";")):
        m = _LINE.match(tok.strip())
        if not m:
            raise ValueError(f"v1_genes token {tok!r} is not 'gene:band@line'")
        out[m["gene"]] = _num(m["line"])
    return out


def word(verdict):
    """The PRE-V1 figure word for a record verdict code ('other' for AMBIENT-DECLARED, EYES and blanks); legacy only
    (--pre-v1-words): figures under rule v1 use label()."""
    v = canonical(verdict or "")
    for k, w in WORD.items():
        if v.startswith(k):
            return w
    return "other"


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def genes(field):
    """rung2_genes -> [(gene, band, composition fold, raw fold, molecules per hexagon, count)]."""
    out = []
    for tok in filter(None, (field or "").split(";")):
        m = _GENE.match(tok.strip())
        if not m:
            raise ValueError(f"rung2_genes token {tok!r} is not 'gene:band(comp x,raw xraw,d/hex,n=c)'")
        out.append((m["gene"], m["band"], _num(m["comp"]), _num(m["raw"]), _num(m["hex"]), _num(m["n"])))
    return out


def carriers(payload):
    """A NOTPROG-BORROWED (legacy ECHO-1) payload -> [(gene, owner program, owner share)]; [] for anything else."""
    return [(g, int(o), float(s)) for g, o, s in _CARRIER.findall(payload or "")] if "borrowed carriers" in (payload or "") else []


def read(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = {"factor", "bed", "enrichment", "verdict"}
    if rows and not need <= set(rows[0]):
        raise ValueError(f"{path}: needs columns {sorted(need)} (a home_check pair_verdicts.tsv)")
    return rows


PROFILE_MODULE = "echo_view"


def _prof_value(profile, key, optional=False):
    from cartoagent_lite import profiles
    p = profiles.load(profile)
    return p.get(PROFILE_MODULE, key, default=profiles.UNMEASURED) if optional else p.get(PROFILE_MODULE, key)


def screen(rows, enrich_min=None, legacy=False, profile=None):
    """Pairs a plain enrichment screen calls enriched (the baseline, not a gate), counted by presence label (rule v1); legacy:
    by the pre-v1 figure word. enrich_min: explicit, else the profile's echo_view.enrich_min; neither refuses
    (profiles.ProfileRequired: the baseline has no default)."""
    if enrich_min is None:
        enrich_min = _prof_value(profile, "enrich_min")
    out = {w: 0 for w in (list(WORD.values()) if legacy else list(LABELS)) + ["other"]}
    for r in rows:
        if _num(r["enrichment"]) >= enrich_min:
            out[word(r["verdict"]) if legacy else label(r, genes=False)] += 1
    out["total"] = sum(v for k, v in out.items())
    return out


def pair(rows, factor, bed, legacy=False):
    f = str(factor).lstrip("F")
    hit = [r for r in rows if r["factor"].lstrip("F") == f and r["bed"] == bed]
    if not hit:
        raise ValueError(f"no pair F{f} x {bed} in the table")
    r = hit[0]
    return dict(factor=f, bed=bed, enrichment=_num(r["enrichment"]), verdict=r["verdict"],
                word=word(r["verdict"]) if legacy else label(r), owned=_num(r.get("rung1_all")), genes=genes(r.get("rung2_genes")),
                lines={} if legacy else lines(r.get("v1_genes")), carriers=carriers(r.get("payload")))


def plot(pairs, png, profile=None):
    """One panel per pair. The dotted reference line is the profile's echo_view.record_pass_line (the pre-v1 record line);
    with no profile it is UNMEASURED and not drawn (the per-gene rule-v1 ticks come from the table and are always drawn)."""
    from cartoagent_lite.profiles import is_unmeasured
    ref = _prof_value(profile, "record_pass_line", optional=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"pass": "#009E73", "fail": "#D55E00", "middle": "#F0E442"}
    fig, axs = plt.subplots(1, len(pairs), figsize=(3.2 * len(pairs), 2.8), squeeze=False)
    for ax, p in zip(axs[0], pairs):
        g = p["genes"][:8]
        ax.barh(range(len(g)), [max(x[2], 0.02) if x[2] == x[2] else 0.02 for x in g],
                color=[col.get(x[1], "#8C8C8C") for x in g])
        if not is_unmeasured(ref):
            ax.axvline(ref, ls=":", color="k", lw=0.6)               # the profile's reference (the pre-v1 record line)
        ln = p.get("lines") or {}
        for i, x in enumerate(g):                                    # rule v1: each gene's own pass line, a tick per bar
            if x[0] in ln and ln[x[0]] == ln[x[0]]:
                ax.plot([ln[x[0]]] * 2, [i - 0.4, i + 0.4], color="k", lw=1.2)
        ax.set_xscale("log"); ax.set_yticks(range(len(g))); ax.set_yticklabels([x[0] for x in g]); ax.invert_yaxis()
        ax.set_title(f"F{p['factor']} in {p['bed']}: {p['enrichment']:.0f}x, {p['word']}", fontsize=8)
        if is_unmeasured(ref):
            ax.set_xlabel("fold in the bed (pass line per gene; no reference line: UNMEASURED, no profile)" if ln else
                          "fold in the bed (pass line UNMEASURED: no profile)")
        else:
            ax.set_xlabel(f"fold in the bed (pass line = min({ref:g}x, region line))" if ln else f"fold in the bed ({ref:g}x = pass)")
    fig.tight_layout(); fig.savefig(png, dpi=200)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("screen"); s.add_argument("--verdicts", required=True)
    s.add_argument("--enrich", type=float, default=None, help="the plain-screen baseline (default: the profile's "
                                                              "echo_view.enrich_min; none -> refused)")
    p = sub.add_parser("pair"); p.add_argument("--verdicts", required=True); p.add_argument("--bed", required=True)
    p.add_argument("--factor", required=True); p.add_argument("--vs", help="a second program in the same bed")
    p.add_argument("--png")
    from cartoagent_lite import profiles
    for x in (s, p):
        x.add_argument("--pre-v1-words", action="store_true", help="render the pre-v1 figure words from the record codes "
                                                                 "(reproduces a frozen pre-v1 figure; not the rule-v1 labels)")
        profiles.add_cli_arg(x)
    a = ap.parse_args(argv)
    if a.cmd == "screen" and a.enrich is None:
        a.enrich = _prof_value(a.profile, "enrich_min")          # before reading the table: a missing key refuses at once
    rows = read(a.verdicts)
    if a.cmd == "screen":
        c = screen(rows, a.enrich, a.pre_v1_words)
        print("\t".join(c)); print("\t".join(str(v) for v in c.values()))
        return 0
    ps = [pair(rows, f, a.bed, a.pre_v1_words) for f in [a.factor] + ([a.vs] if a.vs else [])]
    for q in ps:
        print(f"F{q['factor']} in {q['bed']}: {q['enrichment']:.1f}x, {q['verdict']} ({q['word']}); "
              f"owned share {q['owned']:.3f}")
        for g in q["genes"]:
            print(f"  {g[0]:<12}{g[1]:<14}{g[2]:>7.2f}x")
        for g, o, sh in q["carriers"]:
            print(f"  carried by {g} (owned by F{o}, share {sh:.2f})")
    if a.png:
        plot(ps, a.png, a.profile)
    return 0


if __name__ == "__main__":
    sys.exit(main())
