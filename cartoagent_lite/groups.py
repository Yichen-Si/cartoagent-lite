#!/usr/bin/env python3
# Provenance: the groups table (its reading, writing and rules), the mapping of a layer's labels to groups, the
#   remapping of a molecule table's label slots and the group columns of composition and crosstab tables are moved
#   from seqscope/cartoagent cartoagent/groups.py (Rule, Groups, load_groups, write_groups, remap_slots,
#   remap_table, group_layer, annotate_composition, annotate_crosstab, members_by_group, explicit_members) and
#   cartoagent/commands/groups.py (resolve_table), MIT, at 5aa9141. Transform: adapt (errors are GroupsError, notes
#   go to a `note` callback, a layer is composition.Layer; annotate_crosstab also writes the background columns and
#   leaves the rows of molecules with no cell cluster their own colour). The script is new. See PROVENANCE.tsv.
"""groups — label groups: many labels of a layer merged into a few named groups, so that layers can be compared.

    python3 cartoagent_lite/groups.py GROUPS.tsv [--dataset ADDRESS --models LAYER[,LAYER]] [--out-dir DIR]

A groups table is one tab-separated file with two blocks, each starting with its own header line (blank lines and
lines starting with '#' are skipped; columns are read by name):

    group     color    order  background
    immune    #d62728  1      false
    tubule    #1f77b4  2      false
    other     #bdbdbd  9      true

    layer     label    group     name
    t12-f48   10       immune    Macrophage
    t12-f48   0        tubule
    cells-cell  *Tubul*  tubule
    *         *        other

- The group block (header `group`) is optional: `group`, `color` (hex; made up when empty), `order` (a number;
  default the file order) and `background` (true or false: a group that stands for "everything else", drawn in its
  table colour, best a grey). Groups named only in the map follow, with made-up colours.
- The map (header `layer`): `layer label group`, and any other column (such as `name`), which is not read. `layer`
  is a layer id in any spelling (t12_f48 = t12-f48) or `*` (every layer); a rule of a model also holds for its
  `-cell` layer unless that layer has a rule of its own. `label` is a label number K, a label name (any case), a
  pattern on the name (`*Tubul*`, `PT?`) or `*` (every label).
- For each label the most specific rule wins: the layer itself before its model before `*`, then K before an exact
  name before a pattern before `*`; between equal rules the first row of the file wins.
- A label that no rule takes goes to the group `(ungrouped)` (grey), with a note. A molecule with no label stays
  without one: groups never turn missing labels into a label.

Group numbers: the groups are numbered 0, 1, .. in table order (`(ungrouped)`, when used, comes last). A grouped
table (composition.py and crosstab.py with --groups) uses these numbers as K and the group as name and colour, and
adds the columns `groups` (the file), `members` (the layer's own K in the group; crosstab: `members_a`,
`members_b`) and `background` (crosstab: `background_a`, `background_b`).

The script checks a groups table: without --dataset it reads the file and prints its groups and rules; with
--dataset and --models it gives every label of those layers its group, prints one line per group with its members,
names the labels no rule takes and the groups no label reached, and writes <name>.groups.resolved.tsv (layer K name
group group_K color background) into --out-dir. Exit 0 done; 2 wrong usage or a stop (one sentence on stderr
after `error: `).
"""

from __future__ import annotations

import argparse
import copy
import fnmatch
import importlib.util
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

if __package__ in (None, ""):         # run as a script: make `cartoagent_lite` importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

PACKAGES = ("numpy", "pandas")
_MISSING = [p for p in PACKAGES if importlib.util.find_spec(p) is None]
if not _MISSING:
    import numpy as np
    import pandas as pd

UNGROUPED = "(ungrouped)"
UNGROUPED_HEX = "#a6a6a6"
BACKGROUND_HEX = "#bdbdbd"        # a background group without a colour of its own
TRUE = {"true", "t", "yes", "y", "1"}
RESOLVED_COLS = ["layer", "K", "name", "group", "group_K", "color", "background"]


class GroupsError(ValueError):
    """A stop with one sentence for the user."""


def _quiet(fmt, *args):
    pass


def _note(fmt, *args):
    sys.stdout.flush()
    print("note: " + (fmt % args if args else fmt), file=sys.stderr)


def layer_key(layer):
    """A layer id in one spelling: '_' as '-', a '-pixel' suffix dropped, a '-cell' suffix kept ('*' stays '*')."""
    s = str(layer).strip()
    if s == "*":
        return s
    s = s.replace("_", "-")
    cell = s.endswith("-cell")
    s = s[:-len("-cell")] if cell else s
    s = s[:-len("-pixel")] if s.endswith("-pixel") else s
    return s + ("-cell" if cell else "")


# ---------------------------------------------------------------- the rules and the table

@dataclass
class Rule:
    layer: str          # layer_key or '*'
    label: str          # as written
    group: str
    line: int

    @property
    def k(self):
        return int(self.label) if re.fullmatch(r"-?\d+", self.label.strip()) else None

    def label_score(self, k, name):
        """3 K, 2 exact name, 1 pattern, 0 '*', None = no match."""
        lab = self.label.strip()
        if lab == "*":
            return 0
        if self.k is not None:
            return 3 if self.k == int(k) else None
        nm = str(name if name is not None else k)
        if lab.lower() == nm.lower():
            return 2
        if any(c in lab for c in "*?[") and fnmatch.fnmatchcase(nm.lower(), lab.lower()):
            return 1
        return None

    def layer_score(self, layer):
        lid = layer_key(layer)
        if self.layer == lid:
            return 2
        if lid.endswith("-cell") and self.layer == lid[:-len("-cell")]:
            return 1
        if self.layer == "*":
            return 0
        return None


@dataclass
class Groups:
    table: "pd.DataFrame"                   # group color order background (in group order)
    rules: list = field(default_factory=list)
    source: str = None
    note: object = _quiet                   # note(fmt, *args): where the notes of resolve go

    @property
    def names(self):
        return self.table["group"].tolist()

    def index(self, group):
        """Group number (0.. in table order; UNGROUPED -> the number after the last group)."""
        if group == UNGROUPED:
            return len(self.table)
        try:
            return self.names.index(group)
        except ValueError:
            raise GroupsError(f"The group '{group}' is not in the groups table.") from None

    def color(self, group):
        if group == UNGROUPED:
            return UNGROUPED_HEX
        return self.table.set_index("group").at[group, "color"]

    def is_background(self, group):
        if group == UNGROUPED:
            return False
        return bool(self.table.set_index("group").at[group, "background"])

    def group_of(self, layer, k, name=None):
        """The group of a label (layer, K, name), or None when no rule takes it."""
        best, best_score = None, None
        for r in self.rules:
            ls = r.layer_score(layer)
            if ls is None:
                continue
            lb = r.label_score(k, name)
            if lb is None:
                continue
            score = (ls, lb)
            if best_score is None or score > best_score:   # strict: ties keep the first row
                best, best_score = r, score
        return best.group if best else None

    def resolve(self, layer, names):
        """{K: group} for every K of `names` ({K: name}); a label no rule takes goes to UNGROUPED (with a note)."""
        out, miss = {}, []
        for k, nm in sorted(names.items()):
            g = self.group_of(layer, k, nm)
            if g is None:
                g = UNGROUPED
                miss.append(f"{k}:{nm}")
            out[int(k)] = g
        if miss:
            self.note("groups %s: %d label(s) of %s match no rule -> '%s': %s (add a '%s * <group>' fallback row)",
                      self.source, len(miss), layer, UNGROUPED,
                      ", ".join(miss[:12]) + (" ..." if len(miss) > 12 else ""), layer)
        return out

    def lookup(self, layer, names):
        """(int array lut: K -> group number, {K: group}) for remapping label columns; lut[K] = -1 beyond names."""
        mp = self.resolve(layer, names)
        n = max(mp) + 1 if mp else 0
        lut = np.full(max(n, 1), -1, dtype=np.int64)
        for k, g in mp.items():
            lut[k] = self.index(g)
        return lut, mp

    def layer_table(self, layer, names):
        """DataFrame layer K name group group_K color background, one row per label."""
        mp = self.resolve(layer, names)
        return pd.DataFrame([{"layer": layer, "K": k, "name": names[k], "group": g, "group_K": self.index(g),
                              "color": self.color(g), "background": self.is_background(g)}
                             for k, g in mp.items()], columns=RESOLVED_COLS)

    def uses_ungrouped(self, mapping):
        return any(g == UNGROUPED for g in mapping.values())


def _bool(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return False
    return str(v).strip().lower() in TRUE


def _hex(color, where):
    from cartoagent_lite import match_colors as mc
    try:
        return mc.rgb_to_hex(mc.hex_to_rgb(color))
    except ValueError:
        raise GroupsError(f"{where}: '{color}' is not a hex colour such as #d62728.") from None


def load_groups(path, note=_quiet):
    """Read a groups table (module doc). Returns Groups; a file that cannot be read stops with one sentence."""
    from cartoagent_lite import match_colors as mc
    p = Path(path)
    if not p.is_file():
        raise GroupsError(f"The groups file {path} was not found.")
    blocks, cur, hdr = {"group": [], "layer": []}, None, None
    for i, raw in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.rstrip("\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        cells = [c.strip() for c in line.split("\t")]
        head = cells[0].lower()
        if head in ("group", "layer") and (cur is None or head != cur or cells == hdr):
            cur, hdr = head, [c.lower() for c in cells]
            continue
        if cur is None:
            raise GroupsError(f"{path}:{i}: expected a header line that starts with 'group' or 'layer'.")
        rec = dict(zip(hdr, cells + [""] * (len(hdr) - len(cells))))
        rec["_line"] = i
        blocks[cur].append(rec)
    if not blocks["layer"]:
        raise GroupsError(f"{path} has no map: give a block with the header 'layer<TAB>label<TAB>group'.")
    rules = []
    for r in blocks["layer"]:
        if not r.get("label") or not r.get("group"):
            raise GroupsError(f"{path}:{r['_line']}: a row of the map needs a layer, a label and a group.")
        rules.append(Rule(layer_key(r["layer"] or "*"), r["label"], r["group"], r["_line"]))
    rows = []
    for j, r in enumerate(blocks["group"]):
        if not r.get("group"):
            raise GroupsError(f"{path}:{r['_line']}: a row of the group block needs a group name.")
        try:
            order = float(r["order"]) if r.get("order") else float(j)
        except ValueError:
            raise GroupsError(f"{path}:{r['_line']}: order must be a number, not '{r['order']}'.") from None
        color = _hex(r["color"], f"{path}:{r['_line']}") if r.get("color") else None
        rows.append({"group": r["group"], "color": color, "order": order, "background": _bool(r.get("background")),
                     "_pos": j})
    table = pd.DataFrame(rows, columns=["group", "color", "order", "background", "_pos"])
    if table["group"].duplicated().any():
        raise GroupsError(f"{path} lists the group '{table.group[table.group.duplicated()].iloc[0]}' twice.")
    extra = [g for g in dict.fromkeys(r.group for r in rules) if g not in set(table["group"])]
    if extra:
        if len(table):
            note("groups %s: group(s) %s are not in the group block; they get made-up colours", path, extra)
        base = (table["order"].max() + 1) if len(table) else 0
        table = pd.concat([table, pd.DataFrame({"group": extra, "color": None, "order": base + np.arange(len(extra)),
                                                "background": False, "_pos": len(table) + np.arange(len(extra))})],
                          ignore_index=True)
    table = table.sort_values(["order", "_pos"], kind="stable").reset_index(drop=True)
    if table["color"].isna().any():
        fg = [i for i in table.index if pd.isna(table.at[i, "color"])]
        pal = mc.palette(len(fg))
        for i, c in zip(fg, pal):
            table.at[i, "color"] = BACKGROUND_HEX if table.at[i, "background"] else c
    table = table.drop(columns="_pos")
    table["background"] = table["background"].astype(bool)
    return Groups(table=table, rules=rules, source=str(path), note=note)


def write_groups(path, table, mapping, comment=None):
    """Write a groups table: `table` (group color order background) and the map rows (layer label group [name ..])."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    if comment:
        lines += [f"# {c}" for c in str(comment).splitlines()]
    t = table.copy()
    t["background"] = t["background"].map(lambda b: "true" if b else "false")
    t["order"] = t["order"].map(lambda v: f"{float(v):g}")
    lines.append("\t".join(["group", "color", "order", "background"]))
    lines += ["\t".join(map(str, r)) for r in t[["group", "color", "order", "background"]].itertuples(index=False)]
    lines.append("")
    m = pd.DataFrame(mapping)
    if m.empty:
        raise GroupsError("The groups table would have an empty map: no label was given a group.")
    cols = ["layer", "label", "group"] + [c for c in m.columns if c not in ("layer", "label", "group")]
    lines.append("\t".join(cols))
    lines += ["\t".join("" if pd.isna(v) else str(v) for v in r) for r in m[cols].itertuples(index=False)]
    p.write_text("\n".join(lines) + "\n")
    return p


def resolve_table(groups, names):
    """Every label of several layers with its group: layer K name group group_K color background, sorted by group,
    then layer (in the order of `names`, {layer: {K: name}}), then K."""
    t = pd.concat([groups.layer_table(lid, nm) for lid, nm in names.items()], ignore_index=True)
    order = list(names)
    return t.sort_values(["group_K", "layer", "K"], key=lambda s: s.map(order.index) if s.name == "layer" else s,
                         kind="stable").reset_index(drop=True)


def explicit_members(groups, layer):
    """{group: [K]} from the rules of `layer` that name a K (no label names needed). Rules by name or pattern, and
    `*` rows, are not expanded."""
    lid = layer_key(layer)
    out = {}
    for r in groups.rules:
        if r.k is None or r.layer_score(lid) is None:
            continue
        if groups.group_of(layer, r.k, None) == r.group:   # the most specific rule for that K wins
            out.setdefault(r.group, [])
            if r.k not in out[r.group]:
                out[r.group].append(r.k)
    return {g: sorted(v) for g, v in out.items()}


def members_by_group(groups, layer, names, background=False):
    """{group: [K]} of one layer's labels ({K: name}), in group order. Background groups (and UNGROUPED) get an
    empty list unless `background`: a key shows 'other' without its members."""
    out = {}
    for k, g in sorted(groups.resolve(layer, names).items()):
        out.setdefault(g, [])
        if background or not (g == UNGROUPED or groups.is_background(g)):
            out[g].append(int(k))
    return dict(sorted(out.items(), key=lambda kv: groups.index(kv[0])))


# ---------------------------------------------------------------- applying groups to a molecule table

def remap_slots(K, P, lut):
    """Map the label slots K (n, k) through lut (K -> group number), merge the slots of one molecule that land in
    the same group (P summed) and sort the slots by P, largest first. A missing label (K < 0 or beyond lut) stays K
    -1, P 0."""
    K = np.asarray(K, dtype=np.int64)
    P = np.asarray(P, dtype=float).copy()
    ok = (K >= 0) & (K < len(lut))
    G = np.where(ok, lut[np.clip(K, 0, len(lut) - 1)], -1)
    P = np.where(G >= 0, P, 0.0)
    n, k = G.shape
    for i in range(k):
        for j in range(i + 1, k):
            same = (G[:, j] == G[:, i]) & (G[:, i] >= 0)
            P[same, i] += P[same, j]
            P[same, j] = 0.0
            G[same, j] = -1
    order = np.argsort(-np.where(G >= 0, P, -1.0), axis=1, kind="stable")
    G = np.take_along_axis(G, order, axis=1)
    P = np.take_along_axis(P, order, axis=1)
    return G, P


def all_names(n_labels, names):
    """{K: name} for every label 0..n-1 (str(K) where there is no name)."""
    names = {int(k): v for k, v in (names or {}).items()}
    n = n_labels or (max(names) + 1 if names else 0)
    return {k: names.get(k, str(k)) for k in range(n)}


def remap_columns(table, lid, lut, slots=3):
    """Put group numbers into the label columns <lid>_K1 .. (and their _P) of a molecule table, in place, through
    lut (Groups.lookup). `slots`: how many slots to look at (those the table has)."""
    cols_k = [c for c in (f"{lid}_K{i}" for i in range(1, slots + 1)) if c in table.columns]
    if not cols_k:
        raise GroupsError(f"The molecule table has no columns for the layer {lid}.")
    cols_p = [c.replace("_K", "_P") for c in cols_k]
    K, P = remap_slots(table[cols_k].to_numpy(), table[cols_p].to_numpy(), lut)
    for i, (ck, cp) in enumerate(zip(cols_k, cols_p)):
        table[ck] = K[:, i]
        table[cp] = P[:, i]


def group_layer(layer, groups):
    """(the Layer of the groups, lut, {K: group}) of a composition.Layer: id kept, labels = the groups."""
    from cartoagent_lite import composition as C
    lut, mp = groups.lookup(layer.id, all_names(layer.n_labels, layer.names))
    names = groups.names + ([UNGROUPED] if groups.uses_ungrouped(mp) else [])
    return (C.Layer(layer.id, len(names), dict(enumerate(names)), {i: groups.color(g) for i, g in enumerate(names)}),
            lut, mp)


def remap(table, layers, groups):
    """A copy of a molecule table whose label columns of `layers` (composition.Layer) hold group numbers. Returns
    (table, [the Layers of the groups], {layer: {K: group}}). A cell layer keeps its one slot; cell ids and every
    other column are kept."""
    out = table.copy()
    out.attrs = copy.deepcopy(dict(table.attrs))
    glays, maps = [], {}
    for ly in layers:
        gl, lut, mp = group_layer(ly, groups)
        remap_columns(out, ly.id, lut)
        glays.append(gl)
        maps[ly.id] = mp
    return out, glays, maps


# ---------------------------------------------------------------- group columns of the tables

def members_of(groups, mapping):
    """{group number: 'K,K'} from {K: group}."""
    by = {}
    for k, g in sorted(mapping.items()):
        by.setdefault(groups.index(g), []).append(str(k))
    return {gk: ",".join(v) for gk, v in by.items()}


def annotate_composition(comp, groups, maps):
    """Add the columns `groups` (the file), `members` (the layer's K in the group) and `background` to a composition
    table made on a remapped molecule table."""
    comp = comp.copy()
    comp["groups"] = groups.source
    comp["members"] = ""
    for lid, mp in maps.items():
        mem = members_of(groups, mp)
        sel = comp["layer"] == lid
        comp.loc[sel, "members"] = comp.loc[sel, "K"].map(lambda k: mem.get(int(k), ""))
    comp["background"] = comp["name"].map(lambda g: groups.is_background(g) if g in groups.names else False)
    return comp


def annotate_crosstab(ct, groups, maps=None):
    """Add `groups`, the group colours, `members_a` / `members_b` (the layer's own K in each group, 'K,K'; with maps =
    {layer: {K: group}}) and `background_a` / `background_b` to a crosstab made on a remapped molecule table. Rows of
    molecules with no cell cluster (K < 0) keep their colour."""
    ct = ct.copy()
    ct["groups"] = groups.source
    for side in ("a", "b"):
        k = ct[f"K_{side}"].astype(int)
        grp = ct[f"name_{side}"].map(lambda g: groups.color(g) if g in groups.names or g == UNGROUPED else None)
        ct[f"color_{side}"] = grp.where(k >= 0, ct[f"color_{side}"] if f"color_{side}" in ct.columns else None)
    if maps:
        mem = {lid: members_of(groups, mp) for lid, mp in maps.items()}
        for side in ("a", "b"):
            ct[f"members_{side}"] = [mem.get(lid, {}).get(int(k), "") for lid, k in
                                     zip(ct[f"layer_{side}"], ct[f"K_{side}"])]
    for side in ("a", "b"):
        ct[f"background_{side}"] = ct[f"name_{side}"].map(
            lambda g: g != UNGROUPED and g in groups.names and groups.is_background(g))
    return ct


def settings_lines(groups, maps, names=None):
    """The lines a settings file gives for a grouped run: the file, and per layer which labels went to which
    group. names: {layer: {K: name}} adds the names."""
    lines = [f"groups: {groups.source} ({len(groups.names)} groups: {', '.join(groups.names)})"]
    for lid, mp in maps.items():
        by = {}
        for k, g in sorted(mp.items()):
            by.setdefault(g, []).append(str(k))
        lines.append(f"groups of {lid}: " + "; ".join(f"{g} <- {','.join(v)}"
                                                       for g, v in sorted(by.items(), key=lambda x: groups.index(x[0]))))
    return lines


# ---------------------------------------------------------------- the script

def _parser():
    p = argparse.ArgumentParser(
        prog="groups.py",
        description="Check a groups table (label groups): read it and print its groups and rules; with --dataset "
                    "and --models give every label of those layers its group, print the members of each group and "
                    "write the table of every label with its group.")
    p.add_argument("groups", metavar="GROUPS.tsv", help="the groups table")
    p.add_argument("--dataset", metavar="ADDRESS",
                   help="the Dataset: the address of its catalog.yaml (s3://bucket/path/catalog.yaml) or a "
                        "CartoStore id")
    p.add_argument("--catalog-dir", metavar="DIR", help="read the Dataset's small files from a local copy")
    p.add_argument("--models", metavar="LAYER[,LAYER]",
                   help="the layers whose labels get a group: factor models, and CELLMODEL-cell for the clusters of "
                        "segmented cells")
    p.add_argument("--out-dir", default="results/groups", metavar="DIR",
                   help="the results folder (default results/groups)")
    p.add_argument("--name", help="first part of the file name (default: the groups file's name)")
    return p


def _run(args):
    groups = load_groups(args.groups, note=_note)
    print(f"groups {args.groups}")
    for r in groups.table.itertuples():
        print(f"  {r.group:<20} {r.color}" + ("  background" if r.background else ""))
    print(f"  {len(groups.rules)} rules")
    if not args.dataset:
        if args.models:
            raise GroupsError("--models needs --dataset, which gives the names of the labels.")
        return 0
    if not args.models:
        raise GroupsError("Give the layers to check with --models.")
    from cartoagent_lite import composition as C
    catalog, dataset = C._open(args.dataset, args.catalog_dir)
    names = {}
    for m in [x.strip() for x in args.models.split(",") if x.strip()]:
        ly = C.layer_of(catalog, m)
        names[ly.id] = all_names(ly.n_labels, ly.names)
    t = resolve_table(groups, names)
    print(f"on {dataset}")
    for grp, g in t.groupby("group", sort=False):
        print(f"  {grp:<20} " + " | ".join(f"{lid}: " + ", ".join(f"{r.K}:{r.name}" for r in h.itertuples())
                                          for lid, h in g.groupby("layer", sort=False)))
    unused = [g for g in groups.names if g not in set(t["group"])]
    if unused:
        _note("groups with no label in these layers: %s", ", ".join(unused))
    from cartoagent_lite.tables import write_tsv
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    name = args.name or re.sub(r"(\.groups)?\.tsv$", "", Path(args.groups).name)
    path = write_tsv(t, out / f"{name}.groups.resolved.tsv")
    print(path)
    return 0


def main(argv=None):
    """The script: exit 0 done, 2 wrong usage or a stop (one sentence on stderr after 'error: ')."""
    if _MISSING:
        print(f"error: groups.py needs the Python packages {', '.join(_MISSING)}; install them with "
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
    except (GroupsError, C.CompositionError, dp.DotplotError, bf.BookmarkFileError) as e:
        msg = str(e)
    sys.stdout.flush()
    print(f"error: {msg}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
