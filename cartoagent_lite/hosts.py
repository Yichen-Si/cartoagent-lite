#!/usr/bin/env python3
# Provenance: the functions (factor_columns .. gene_hosts) are moved 2026-12-02 from seqscope/cartoagent
#   cartoagent/hosts.py (MIT) at 4659b1c, which adapted carto-ops-custom scripts/ms_hosts.py,
#   ms_hex_compartments.py and ms_gene_hosts.py. Transform: adapt (errors are HostsError). cartoagent now takes this
#   code from here through cartoagent/lite.py. The reading of a deployed Dataset (hexagon_posteriors,
#   published_counts), the settings file and the script are new. See PROVENANCE.tsv.
"""hosts — where a factor's signal sits, and which factors carry a gene, from a Dataset's hexagons and count table.

    python3 cartoagent_lite/hosts.py --dataset ADDRESS --model MODEL [--labels K,K] [--genes G1,G2]
        [--group NAME=K,K ..] [--box xmin,ymin,xmax,ymax] [--out-dir DIR]

No punkst: the script reads the model's hexagon file (pmtiles_read.hexagons: one row per hexagon with the
probability of every factor) and, for --genes, the gene-by-factor count table the Dataset publishes.

Whole-signal hosts (`signal_hosts`, --labels; table <name>.hosts.tsv): for factor k, every hexagon's lead factor
is taken EXCLUDING k itself (the larger of the top two when k leads), and k's probability is summed by that lead.
`fraction` is the share of k's signal each lead carries; `hex_fraction` is the share of hexagons that lead leads
(its base rate) and `enrichment` = fraction / hex_fraction (1 = k sits on that lead no more than the lead's own
frequency). A hot spot describes a factor's peak, not where most of it lives; this table describes the latter.

Compartment means (`compartments`, --group; table <name>.hosts.groups.tsv): hexagons are grouped by their lead
factor (k excluded again) into named groups of factors (the first group listing a lead wins) and 'other'; per group
the mean probability of k, its enrichment over the 'other' mean, the number of hexagons with probability >= `high`,
and the share of k's signal the group's leads carry. A low share in the whole Sample can hide a program that is
weak but spread over one compartment.

Gene hosts (`gene_hosts`, --genes; table <name>.gene_hosts.tsv): a gene's level (per 10,000 counts of the count
table) and the factors that carry its counts, ranked.

Hexagons hold neighbouring cells, so a host is co-location within a hexagon, not the same cell. The numbers
describe; none is a test. Also written: <name>.hosts.settings.txt (the values used). Exit 0 done; 2 wrong usage or
a stop (one sentence on stderr after `error: `).
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

OTHER = "other"
HIGH = 0.3                  # a hexagon counts in n_hex_high from this probability (the value of the earlier reports)
HEX_DECIMALS = 6            # probabilities are kept with six decimals, as cartoagent keeps them
HOST_COLS = ["factor", "name", "roi", "n_hex", "share", "lead", "lead_name", "fraction", "hex_fraction",
             "enrichment", "lead_hexes", "rank"]
GROUP_COLS = ["factor", "name", "roi", "compartment", "leads", "n_hex", "mean_posterior", "enrichment_vs_other",
              "n_hex_high", "signal_share"]
GENE_COLS = ["gene", "per10k", "gene_count", "factor", "name", "count", "fraction", "rank"]


class HostsError(ValueError):
    """An input or option is unusable; str(e) is one sentence."""


def factor_columns(hexes):
    """Integer factor columns 0..K-1 of a hexagon table (x y topK topP 0..K-1), in order."""
    ks = sorted(c for c in hexes.columns if isinstance(c, (int, np.integer)))
    if not ks or ks != list(range(len(ks))):
        raise HostsError("hexagon table has no Factor columns 0..K-1")
    return ks


def posterior_matrix(hexes):
    """(n_hex, K) float array of the factor probabilities of a hexagon table (NA -> 0)."""
    ks = factor_columns(hexes)
    return np.nan_to_num(hexes[ks].to_numpy(dtype=float))


def lead_excluding(P, k):
    """Lead factor of every hexagon with factor k left out (argmax over the other columns)."""
    Q = np.array(P, dtype=float, copy=True)
    Q[:, k] = -np.inf
    return Q.argmax(axis=1)


def parse_groups(specs, n_factors):
    """['NAME=K,K', ..] -> [(name, [K, ..])], in order. Names must be unique and not 'other'; K within 0..n-1."""
    out, seen = [], set()
    for s in specs or []:
        name, sep, ks = str(s).partition("=")
        name = name.strip()
        if not sep or not name or not ks.strip():
            raise HostsError(f"--group {s!r}: write NAME=K,K (e.g. crypt=6)")
        if name == OTHER or name in seen:
            raise HostsError(f"--group {s!r}: the name must be unique and not '{OTHER}'")
        try:
            members = [int(v) for v in ks.split(",") if v.strip()]
        except ValueError:
            raise HostsError(f"--group {s!r}: Factors must be integers") from None
        bad = [v for v in members if not 0 <= v < n_factors]
        if bad:
            raise HostsError(f"--group {s!r}: Factor(s) {bad} outside 0..{n_factors - 1}")
        seen.add(name)
        out.append((name, members))
    return out


def signal_hosts(P, k):
    """Whole-signal hosts of factor k on a (n_hex, K) probability matrix.

    Returns (summary, table): summary {n_hex, share (k's share of all mass), mass (k's sum)}; table one row per
    lead j != k with lead_hexes > 0 or fraction > 0: lead, fraction, hex_fraction, enrichment, lead_hexes, sorted
    by fraction descending (rank 1 = the main host)."""
    P = np.asarray(P, dtype=float)
    n, K = P.shape
    if not 0 <= k < K:
        raise HostsError(f"Factor {k} outside 0..{K - 1}")
    if n == 0:
        return {"n_hex": 0, "share": float("nan"), "mass": 0.0}, pd.DataFrame(
            columns=["lead", "fraction", "hex_fraction", "enrichment", "lead_hexes", "rank"])
    lead = lead_excluding(P, k)
    w = P[:, k]
    mass = float(w.sum())
    by_lead = np.bincount(lead, weights=w, minlength=K) / max(mass, 1e-12)
    n_lead = np.bincount(lead, minlength=K)
    freq = n_lead / n
    rows = []
    for j in range(K):
        if j == k or (n_lead[j] == 0 and by_lead[j] == 0):
            continue
        rows.append({"lead": j, "fraction": float(by_lead[j]), "hex_fraction": float(freq[j]),
                     "enrichment": float(by_lead[j] / freq[j]) if freq[j] > 0 else float("nan"),
                     "lead_hexes": int(n_lead[j])})
    t = pd.DataFrame(rows, columns=["lead", "fraction", "hex_fraction", "enrichment", "lead_hexes"])
    t = t.sort_values(["fraction", "lead"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
    t["rank"] = np.arange(1, len(t) + 1)
    total = float(P.sum())
    return {"n_hex": int(n), "share": mass / total if total > 0 else float("nan"), "mass": mass}, t


def compartment_of(lead, groups):
    """Compartment index per hexagon from its lead: the first group listing the lead, else len(groups) (other)."""
    comp = np.full(len(lead), len(groups), dtype=int)
    for i in reversed(range(len(groups))):          # the first group listing a lead wins
        comp[np.isin(lead, groups[i][1])] = i
    return comp


def compartments(P, k, groups, high=HIGH):
    """Compartment means of factor k: one row per group in order, then 'other'.

    Columns: compartment, leads (the group's factors), n_hex, mean_posterior, enrichment_vs_other (mean / the
    'other' mean; NaN when the group is empty or the 'other' mean is 0), n_hex_high (hexagons with probability >=
    high), signal_share (share of k's signal on hexagons the group's leads lead)."""
    P = np.asarray(P, dtype=float)
    lead = lead_excluding(P, k) if len(P) else np.zeros(0, dtype=int)
    comp = compartment_of(lead, groups)
    v = P[:, k] if len(P) else np.zeros(0)
    mass = float(v.sum())
    names = [g for g, _ in groups] + [OTHER]
    leads = [",".join(map(str, ks)) for _, ks in groups] + [""]
    means, ns = [], []
    for i in range(len(names)):
        m = comp == i
        ns.append(int(m.sum()))
        means.append(float(v[m].mean()) if m.any() else float("nan"))
    base = means[-1]
    rows = []
    for i, nm in enumerate(names):
        m = comp == i
        ok = ns[i] > 0 and np.isfinite(base) and base > 0
        rows.append({"compartment": nm, "leads": leads[i], "n_hex": ns[i], "mean_posterior": means[i],
                     "enrichment_vs_other": means[i] / base if ok else float("nan"),
                     "n_hex_high": int((v[m] >= high).sum()),
                     "signal_share": float(v[m].sum()) / mass if mass > 0 else float("nan")})
    return pd.DataFrame(rows)


def read_pseudobulk(path):
    """Gene x factor counts of a count table (`Feature 0..K-1`, optionally gzipped) -> DataFrame indexed by gene
    with int factor columns."""
    from cartoagent_lite.tables import read_tsv
    df = read_tsv(path)
    df = df.set_index(df.columns[0])
    df.index = df.index.astype(str)
    df.index.name = "gene"
    keep = [c for c in df.columns if str(c).lstrip("-").isdigit()]
    df = df[keep]
    df.columns = [int(c) for c in keep]
    return df.astype(float)


def gene_hosts(pb, genes):
    """Gene hosts on one count table (genes x factors, counts).

    Returns one row per (gene, factor with count > 0): gene, per10k (the gene's total per 10,000 counts of the
    table), gene_count, factor, count, fraction (count / gene_count), rank (1 = the factor carrying most). Genes
    missing from the table are skipped by the caller; a gene with no counts gets one row with factor -1."""
    total = float(pb.to_numpy().sum())
    rows = []
    for g in genes:
        v = pb.loc[g].to_numpy(dtype=float)
        s = float(v.sum())
        per10k = 1e4 * s / total if total > 0 else float("nan")
        order = np.argsort(-v, kind="mergesort")
        order = [j for j in order if v[j] > 0]
        if not order:
            rows.append({"gene": g, "per10k": per10k, "gene_count": s, "factor": -1, "count": 0.0,
                         "fraction": float("nan"), "rank": 0})
            continue
        for r, j in enumerate(order, 1):
            rows.append({"gene": g, "per10k": per10k, "gene_count": s, "factor": int(pb.columns[j]),
                         "count": float(v[j]), "fraction": float(v[j]) / s, "rank": r})
    return pd.DataFrame(rows, columns=["gene", "per10k", "gene_count", "factor", "count", "fraction", "rank"])


# ---------------------------------------------------------------- a deployed Dataset

def hexagon_posteriors(catalog, model, n_factors, box=None, catalog_dir=None, say=None):
    """((n_hex, K) probabilities, the file read) of a model's hexagon file: every hexagon once, or, with a box
    (xmin, ymin, xmax, ymax in µm), the hexagons whose centre is inside. Probabilities are rounded to HEX_DECIMALS
    decimals, as cartoagent keeps them."""
    from cartoagent_lite import datasets as D
    from cartoagent_lite import pmtiles_read as T
    entry = catalog.factor(model)
    _key, value = D.hexagon_file(entry)
    if value is None:
        raise HostsError(D.hexagon_stop(entry, model) or f"The Catalog lists no hexagon file for model {model}.")
    local = Path(catalog_dir) / str(value) if catalog_dir else None
    src = str(local) if local is not None and local.exists() else catalog.link(value)
    if say:
        say(f"read {src}")
    h = T.hexagons(T.open_archive(src), box)
    P = np.zeros((len(h["x"]), int(n_factors)), dtype=np.float64)
    for j, f in enumerate(h["factors"]):
        if int(f) < n_factors:
            P[:, int(f)] = np.round(h["P"][:, j].astype(np.float64), HEX_DECIMALS)
    if box is not None:
        x, y = h["x"], h["y"]
        P = P[(x >= box[0]) & (x <= box[2]) & (y >= box[1]) & (y <= box[3])]
    return P, src


def published_counts(catalog, model):
    """(gene x factor counts, the Catalog key read, its link): the published pixel count table (`post`) when the
    Dataset has one, as cartoagent's `hosts --genes` reads it, else the model's own table (`model`)."""
    from cartoagent_lite import dotplot as dp
    entry = catalog.factor(model)
    key = next((k for k in ("post", "model") if entry.get(k)), None)
    if key is None:
        raise HostsError(f"Model {model} publishes no gene-by-factor count table, so gene hosts cannot be made.")
    pub = dp.published_tables(catalog, model, table=key)
    return pub.counts, key, pub.counts_from


def match_genes(genes, panel):
    """({asked: name in the table}, [missing]) with an exact match first, then one that ignores case."""
    have = {str(g): str(g) for g in panel}
    low = {}
    for g in have:
        low.setdefault(g.lower(), g)
    found, missing = {}, []
    for g in genes:
        hit = have.get(g) or low.get(g.lower())
        if hit:
            found[g] = hit
        else:
            missing.append(g)
    return found, missing


def host_tables(P, labels, names, groups=(), high=HIGH, roi="all"):
    """(hosts rows, group rows) of the factors `labels` on a probability matrix, as DataFrames (HOST_COLS,
    GROUP_COLS)."""
    host_rows, group_rows = [], []
    for k in labels:
        s, t = signal_hosts(P, k)
        base = {"factor": k, "name": names.get(k, str(k)), "roi": roi, "n_hex": s["n_hex"], "share": s["share"]}
        for r in t.itertuples(index=False):
            host_rows.append({**base, "lead": int(r.lead), "lead_name": names.get(int(r.lead), str(r.lead)),
                              "fraction": r.fraction, "hex_fraction": r.hex_fraction, "enrichment": r.enrichment,
                              "lead_hexes": int(r.lead_hexes), "rank": int(r.rank)})
        if groups:
            for r in compartments(P, k, list(groups), high=high).to_dict("records"):
                group_rows.append({"factor": k, "name": base["name"], "roi": roi, **r})
    return pd.DataFrame(host_rows, columns=HOST_COLS), pd.DataFrame(group_rows, columns=GROUP_COLS)


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="hosts.py",
        description="Where a factor's signal sits (which factors lead the hexagons that hold it) and which factors "
                    "carry a gene's counts, from the hexagon file and the count table a Dataset publishes. No "
                    "punkst. Hexagons hold neighbouring cells: a host is co-location, not the same cell.")
    p.add_argument("--dataset", required=True, metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's files from a local copy")
    p.add_argument("--model", required=True, metavar="MODEL", help="a factor model of the Dataset")
    p.add_argument("--labels", metavar="K,K", help="the factors whose hosts to report (hexagons)")
    p.add_argument("--genes", metavar="G1,G2", help="the genes whose host factors to report (the count table)")
    p.add_argument("--group", action="append", default=[], metavar="NAME=K,K",
                   help="a compartment: the hexagons whose lead factor is one of these (repeatable; the first "
                        "group listing a lead wins; every other hexagon is 'other')")
    p.add_argument("--high", type=float, default=HIGH,
                   help=f"a hexagon counts in n_hex_high from this probability (default {HIGH:g}, the value of the "
                        "earlier reports; cartoagent's default)")
    p.add_argument("--box", metavar="xmin,ymin,xmax,ymax", help="only the hexagons whose centre is in this box (µm)")
    p.add_argument("--top", type=int, default=5, help="hosts printed per factor or gene (default 5); the tables "
                                                      "hold all")
    p.add_argument("--out-dir", default="results/hosts", metavar="DIR", help="the results folder (default "
                                                                             "results/hosts)")
    p.add_argument("--name", help="first part of the file names (default: the model)")
    return p


def _ints(spec, what):
    try:
        return list(dict.fromkeys(int(v) for v in str(spec or "").split(",") if v.strip()))
    except ValueError:
        raise HostsError(f"{what} takes whole numbers separated by commas, for example 3,7.") from None


def _run(args):
    from cartoagent_lite import composition as C
    from cartoagent_lite.tables import write_tsv
    labels = _ints(args.labels, "--labels")
    genes = list(dict.fromkeys(g.strip() for g in str(args.genes or "").split(",") if g.strip()))
    if not labels and not genes:
        raise HostsError("Give --labels K,K (hosts of factors) or --genes G1,G2 (factors that carry a gene), or both.")
    if args.group and not labels:
        raise HostsError("--group goes with --labels.")
    if args.top < 1 or not 0 <= args.high <= 1:
        raise HostsError("--top must be 1 or more and --high between 0 and 1.")
    box = None
    if args.box:
        box = C.parse_box(args.box)[1]
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    layer = C.layer_of(catalog, args.model)
    K, names = layer.n_labels, {int(k): str(v) for k, v in (layer.names or {}).items()}
    bad = [k for k in labels if not 0 <= k < K]
    if bad:
        raise HostsError(f"--labels: {', '.join(map(str, bad))} is outside 0 to {K - 1} of {args.model}.")
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / (args.name or C._safe(args.model))
    paths = []
    lines = [f"dataset: {dataset}", f"model: {args.model} ({K} factors)"]
    if labels:
        groups = parse_groups(args.group, K)
        P, src = hexagon_posteriors(catalog, args.model, K, box, args.catalog_dir, say=print)
        if not len(P):
            raise HostsError("No hexagon of this model has its centre in the box given; check its coordinates (µm).")
        hosts, grp = host_tables(P, labels, names, groups, args.high, roi="box" if box else "all")
        paths.append(str(write_tsv(hosts, f"{stem}.hosts.tsv")))
        if groups:
            paths.append(str(write_tsv(grp, f"{stem}.hosts.groups.tsv")))
        lines += [f"hexagons: {src}; {len(P):,} hexagons"
                  + (f" with their centre in the box {','.join(f'{v:g}' for v in box)}" if box else ""),
                  "factors: " + ",".join(map(str, labels)),
                  "groups: " + ("; ".join(f"{n}={','.join(map(str, ks))}" for n, ks in groups) or "none"),
                  f"high: {args.high:g} (--high)"]
        for k, g in hosts.groupby("factor", sort=False):
            share = float(g["share"].iloc[0])
            print(f"{args.model} {k} {names.get(k, k)}: {share:.2%} of the signal of {len(P):,} hexagons; hosts "
                  + ", ".join(f"{r.lead} {r.lead_name} {r.fraction:.0%} (x{r.enrichment:.1f})"
                              for r in g.head(args.top).itertuples()))
    if genes:
        pb, key, link = published_counts(catalog, args.model)
        found, missing = match_genes(genes, pb.index)
        if not found:
            raise HostsError(f"None of the genes {', '.join(genes)} is in the count table of {args.model}.")
        if missing:
            print(f"note: not in the count table of {args.model} (left out): {', '.join(missing)}", file=sys.stderr)
        t = gene_hosts(pb, list(found.values()))
        t.insert(t.columns.get_loc("factor") + 1, "name",
                 [names.get(int(f), str(f)) if f >= 0 else "" for f in t["factor"]])
        paths.append(str(write_tsv(t[GENE_COLS], f"{stem}.gene_hosts.tsv")))
        lines += [f"count table: {link} (Catalog key `{key}`"
                  + ("; overlapping pixels count a molecule more than once, so read shares, not counts)"
                     if key == "post" else ")"),
                  "genes: " + ",".join(found.values()) + (f"; not in the table: {','.join(missing)}" if missing
                                                          else "")]
        for g, sub in t.groupby("gene", sort=False):
            print(f"{g}: {float(sub['per10k'].iloc[0]):.2f} per 10,000 counts; carried by "
                  + ", ".join(f"{r.factor} {r.name} {r.fraction:.0%}"
                              for r in sub[sub["rank"] > 0].head(args.top).itertuples()))
    lines += ["", "Hexagons hold neighbouring cells: a host is co-location within a hexagon, not the same cell. "
              "The numbers describe; none is a test."]
    st = Path(f"{stem}.hosts.settings.txt")
    st.write_text("\n".join(lines) + "\n", encoding="utf-8")
    paths.append(str(st))
    for p_ in paths:
        print(p_)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: hosts.py needs the Python packages {', '.join(_MISSING)}; install them with "
              f"pip install {' '.join(_MISSING)}", file=sys.stderr)
        return 2
    from cartoagent_lite import bookmark_file as bf
    from cartoagent_lite import cartostore
    from cartoagent_lite import composition as C
    from cartoagent_lite import dotplot as dp
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except cartostore.StoreError as e:
        msg = str(e)
    except bf.FetchError as e:
        msg = dp._fetch_sentence(e)
    except bf.SeveralSamples:
        msg = "This Catalog holds several Samples; give the address of one Sample's catalog.yaml."
    except (HostsError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    except (ValueError, RuntimeError) as e:      # TilesError: one sentence
        if type(e).__name__ not in ("TilesError", "DatasetsError"):
            raise
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
