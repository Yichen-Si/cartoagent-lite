"""Axis options: trace candidate centre lines through a point mask (e.g. cartilage hexagons for a spine) and show
every one of them, so a person picks the axis by eye instead of trusting a single "longest path".

A link distance joins mask points closer than it into pieces; each piece with >= min_points gets its own chain (the
longest shortest path inside it, found by iterated double sweep: a lower bound, exact on tree-like pieces). Several pieces are normal: vertebrae, skull base and ribs are separate cartilages,
and a short link leaves a column in several bits. Nothing is merged or dropped silently: every chain is a numbered
option in the table and the figure, and a chosen set of chains can be written out as the axis.

    python -m cartoagent_lite.axis_options show POINTS.tsv OUT_PREFIX --profile NAME|PATH [--links L1,L2,...] [--um-per-unit U]
        [--min-points N] [--bg BG.tsv] [--x x --y y]
        -> OUT_PREFIX_options.tsv (link, chain, n_points, length_um, x0, y0, x1, y1) and OUT_PREFIX_options.png
    python -m cartoagent_lite.axis_options pick POINTS.tsv OUT_PREFIX --link 600 --chains 1,3 [same options]
        -> OUT_PREFIX_axis.npz: chain id, x, y, arc_um per point (each chain keeps its own arc from 0; points every
           --step um), and OUT_PREFIX_axis.png

Distances (link, step, lengths) are in micrometres; --um-per-unit converts the coordinate unit.

Several sections on one slide: --sections none (default: one section, the whole slide) | auto (detected on the --bg
points with the pipeline's own detector, `cartoagent_lite.sections.hexagon_sections`, the tissue_domains `sections` stage) |
PATH to a sections.npz from `cartoagent_lite.sections detect` or the tissue_domains sections stage (see section_ids).
Chains are traced inside each section only and numbered per section; the table and npz carry `section`, and `pick`
takes --section. --frame (a per-section rigid transform from `cartoagent_lite.orient`, so each section's axes point the
same way) is reserved and not implemented: axes are traced in each section's own coordinates.

Dataset profile (docs/profiles.md; user ruling 2026-10-27 "profile, not default"; docs/generalizable_gates.md): the former
defaults min_points 30, --links 200,400,600,800, um_per_unit 1 (1 unit = 1 um), lattice_um 18, gap_um 100 and min_mm2 1 are
no longer in code. They are the profile's axis_options.min_points / links_um / um_per_unit, _meta.lattice_um and
sections.hexagon_gap_um / hexagon_min_mm2 (the glass rule `cartoagent_lite.sections.hexagon_sections` itself reads). An explicit
argument / flag wins. With no profile each value a step needs refuses (ProfileRequired): tracing needs um_per_unit and
min_points, `show` the links, --sections auto the lattice and the glass rule, a sections npz the lattice (its distance
tolerance). Pieces below min_points are logged on stderr (`GATE axis_options.min_points ... dropped N pieces (M points)`), never
silently; the tables and figures are unchanged. Kept in code: the far-point tolerance (one lattice pitch, or a quarter of it
for a hex-row npz: a formula on the declared lattice), the densifying step and the chains drawn per panel (display).
"""
import argparse
import sys
try:
    import numpy as np, scipy.sparse as sp
    from scipy.spatial import Delaunay, cKDTree
    from scipy.sparse.csgraph import connected_components, dijkstra
    HAVE_DEPS = True
except ImportError:             # stdlib-only interpreters can still import the module (the test loop skips)
    HAVE_DEPS = False

FIELDS = ["section", "link_um", "chain", "n_points", "length_um", "x0", "y0", "x1", "y1"]
MOD = "axis_options"


def _setting(explicit, profile, module, key):
    """An explicit argument wins; else the profile's <module>.<key>; neither refuses (ProfileRequired). No built-in default."""
    if explicit is not None:
        return explicit
    from cartoagent_lite import profiles
    return profiles.load(profile).get(module, key)


def chains(xy, link_um, um_per_unit=None, min_points=None, step_um=20.0, profile=None, log=None):
    """All chains at one link distance, longest first. Each: dict(n_points, length_um, path (k x 2, coordinate unit,
    densified every step_um)). um_per_unit / min_points: explicit, else the profile's axis_options.um_per_unit / min_points;
    neither refuses. log: when given, one GATE line with the pieces min_points dropped (count and points). step_um is the
    densifying step of the drawn path (a sampling step, not a gate). A link distance that is not > 0 refuses (ValueError)."""
    um_per_unit = float(_setting(um_per_unit, profile, MOD, "um_per_unit"))
    min_points = int(_setting(min_points, profile, MOD, "min_points"))
    xy = np.asarray(xy, float).reshape(-1, 2); link = float(link_um) / um_per_unit
    if not link > 0:
        raise ValueError(f"link distance must be > 0, got {link_um}")
    if len(xy) == 0:
        return []
    # bound the radius graph: snap points to cells of link / 16 and work on the occupied cells' centroids, so a node has
    # at most ~pi * 16^2 = 800 neighbours whatever the point density (a full radius graph on 10^5 hexagons at an 800 um
    # link is tens of millions of pairs). Cell size <= link / 16 moves a gap by < link / 11, and paths are densified anyway.
    cell = np.floor(xy / (link / 16)).astype(np.int64)
    _, inv, cnt = np.unique(cell, axis=0, return_inverse=True, return_counts=True); inv = inv.ravel()
    C = np.zeros((len(cnt), 2)); np.add.at(C, inv, xy); C /= cnt[:, None]
    # pieces are decided on the RAW points, exactly: two points within `link` are joined, and the single-linkage
    # components at `link` are those of the Euclidean MST edges <= link, which lie in the Delaunay triangulation
    # (~3n edges, no radius blow-up). Points in one cell are < link apart, so each cell has one piece.
    rcomp, raw_e = _raw_pieces(xy, link)
    ccomp = np.zeros(len(C), int); ccomp[inv] = rcomp
    pr = cKDTree(C).query_pairs(link, output_type="ndarray")
    pr = pr[ccomp[pr[:, 0]] == ccomp[pr[:, 1]]]                 # never join cells of different pieces
    br = np.unique(np.sort(inv[raw_e], axis=1), axis=0).reshape(-1, 2)   # raw links -> cell links, so a piece stays
    br = br[br[:, 0] != br[:, 1]]                                         # connected (no link: an empty (0, 2) array)
    pr = np.unique(np.r_[pr.reshape(-1, 2), br], axis=0)
    w = np.hypot(*(C[pr[:, 0]] - C[pr[:, 1]]).T) if len(pr) else np.zeros(0)
    G = sp.coo_matrix((w, (pr[:, 0], pr[:, 1])), shape=(len(C),) * 2).tocsr(); G = G + G.T
    comp = ccomp
    npts = np.bincount(comp, weights=cnt).astype(int)           # original points per piece
    if log is not None:
        small = npts[(npts > 0) & (npts < min_points)]
        log(f"GATE axis_options.min_points={min_points} at link {link_um:g} um: dropped {len(small)} of "
            f"{int((npts > 0).sum())} pieces ({int(small.sum())} of {int(npts.sum())} points)")
    xy = C; out = []
    for k in np.flatnonzero(npts >= min_points):
        idx = np.flatnonzero(comp == k); g = G[idx][:, idx]
        # ponytail: iterated double sweep, a lower bound on the diameter (exact on trees, usually exact on these
        # thin chains); start = the point farthest from the piece's centroid, so the result does not depend on row
        # order. Exact all-pairs is O(n^2) memory on 10^4-10^5 points; switch if a chain is visibly cut short.
        start = int(np.argmax(np.hypot(*(xy[idx] - xy[idx].mean(0)).T))); best = -1.0
        while True:
            a = dijkstra(g, indices=start); e1 = int(np.argmax(np.where(np.isfinite(a), a, -1)))
            b, pred = dijkstra(g, indices=e1, return_predecessors=True)
            e2 = int(np.argmax(np.where(np.isfinite(b), b, -1)))
            if b[e2] <= best + 1e-9:
                break
            best, keep, start = b[e2], (e1, e2, pred), e2
        e1, e2, pred = keep; path = [e2]
        while path[-1] != e1:
            path.append(pred[path[-1]])
        P = densify(xy[idx[np.array(path[::-1])]], step_um / um_per_unit)
        out.append(dict(n_points=int(npts[k]), length_um=float(arc(P)[-1] * um_per_unit), path=P))
    return sorted(out, key=lambda c: -c["length_um"])


def _raw_pieces(xy, link):
    """Single-linkage pieces of the raw points at `link` and the raw edges <= link used (from the Delaunay graph)."""
    # duplicates first: Qhull can drop a repeated vertex, and duplicates are one place anyway
    U, first, uinv = np.unique(xy, axis=0, return_index=True, return_inverse=True); uinv = uinv.ravel(); n = len(U)
    if n < 4:                                                     # Qhull needs >= 4 points: all pairs instead
        e = np.array([(i, j) for i in range(n) for j in range(i + 1, n)], int).reshape(-1, 2)
    else:
        S = Delaunay(U, qhull_options="QJ").simplices            # QJ: collinear points still triangulate
        e = np.unique(np.sort(np.r_[S[:, [0, 1]], S[:, [1, 2]], S[:, [0, 2]]], axis=1), axis=0)
    e = e[np.hypot(*(U[e[:, 0]] - U[e[:, 1]]).T) <= link] if len(e) else e
    g = sp.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n))
    return connected_components(g, directed=False)[1][uinv], first[e].reshape(-1, 2)


def densify(P, step):
    """Points every `step` along the polyline, so nearest-point positions along it are continuous."""
    P = np.asarray(P, float)
    Q = [P[0]]
    for a, b in zip(P[:-1], P[1:]):
        n = max(int(np.ceil(np.hypot(*(b - a)) / step)), 1)
        Q += [a + (b - a) * t for t in np.arange(1, n + 1) / n]
    return np.array(Q)


def arc(P):
    """Cumulative arc length along a polyline (0 at the first vertex)."""
    P = np.asarray(P, float)
    return np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]


def section_ids(xy, bg, sections, um_per_unit=None, lattice_um=None, gap_um=None, min_mm2=None, small_slide_share=None,
                profile=None):
    """Section id per mask point. um_per_unit / lattice_um / gap_um / min_mm2: explicit, else the profile's
    axis_options.um_per_unit, _meta.lattice_um, sections.hexagon_gap_um / hexagon_min_mm2, each read only on the path that
    needs it ('none' reads nothing); an undeclared one refuses (ProfileRequired). small_slide_share: explicit, else the
    profile's sections.hexagon_small_slide_share, needed only when no piece reaches min_mm2 (hexagon_sections).
    'none' or None -> all 0.
    'auto'  -> detected on the bg points (the whole tissue, not the mask) with cartoagent_lite.sections: the pipeline's
               hexagon_sections when present, else identify() on a hexagon-count raster at the lattice pitch (min
               count 1, no opening, closing across gaps < gap_um: hexagon_sections' recipe); mask points take the
               section of their position.
    PATH    -> a sections.npz from either section step: `cartoagent_lite.sections detect` (raster `sections` + `um_per_bin`,
               coordinates in its frame, read with assign_points) or the tissue_domains sections stage (x, y,
               section per hex row; mask points must sit on its rows)."""
    xy = np.asarray(xy, float).reshape(-1, 2)
    if sections in (None, "none") or not len(xy):
        return np.zeros(len(xy), int)
    from cartoagent_lite import sections as secmod
    um_per_unit = float(_setting(um_per_unit, profile, MOD, "um_per_unit"))
    xy_um = xy * um_per_unit
    if sections == "auto":
        if bg is None or not len(bg):
            raise ValueError("--sections auto needs --bg (sections are detected on the whole tissue, not the mask)")
        lattice_um = float(_setting(lattice_um, profile, "_meta", "lattice_um"))
        bg_um = np.asarray(bg, float).reshape(-1, 2) * um_per_unit
        # gap_um / min_mm2 / small_slide_share: hexagon_sections reads them (an argument, else the profile; neither
        # refuses with MissingParam, a ProfileRequired naming sections.<key>)
        ref, ids = bg_um, secmod.hexagon_sections(bg_um, lattice_um, gap_um=gap_um, min_mm2=min_mm2,
                                                  small_slide_share=small_slide_share, profile=profile)
        tol = lattice_um
    else:
        try:
            z = np.load(sections)
        except (OSError, ValueError) as e:
            raise ValueError(f"--sections {sections}: not a readable npz ({e})") from None
        if "sections" in z.files and "um_per_bin" in z.files:     # `cartoagent_lite.sections detect` fixture
            return secmod.assign_points(z["sections"], xy_um[:, 0], xy_um[:, 1], float(z["um_per_bin"])).astype(int) - 1
        if not {"x", "y", "section"} <= set(z.files):
            raise ValueError(f"{sections}: neither a `sections detect` fixture (sections, um_per_bin) nor a "
                             f"tissue_domains sections stage file (x, y, section); keys {z.files}")
        lattice_um = float(_setting(lattice_um, profile, "_meta", "lattice_um"))
        # tolerance: a quarter pitch (mask points sit on the map's hex rows) or one pitch (auto, raster): a formula on the
        # declared lattice, kept in code
        ref, ids, tol = np.c_[z["x"], z["y"]] * um_per_unit, z["section"], lattice_um / 4
    d, j = cKDTree(ref).query(xy_um)
    far = d > tol
    if far.any():
        raise ValueError(f"{int(far.sum())} mask points are > {tol:g} um from any row of the section map")
    return np.asarray(ids)[j].astype(int)


def _plot(ax, xy, bg, cs, title, label=True):
    if bg is not None:
        ax.scatter(bg[:, 0], bg[:, 1], s=0.2, c="0.88", lw=0, rasterized=True)
    ax.scatter(xy[:, 0], xy[:, 1], s=0.6, c="0.5", lw=0, rasterized=True)
    cmap = __import__("matplotlib").colormaps["tab10"]
    for i, c in enumerate(cs, 1):
        P = c["path"]; col = cmap((i - 1) % 10)
        ax.plot(P[:, 0], P[:, 1], "-", color=col, lw=2)
        ax.plot(*P[0], "o", mfc="white", mec=col, ms=4)
        if label:
            m = P[len(P) // 2]
            ax.annotate(f"{i}", m, color=col, fontsize=9, weight="bold", xytext=(4, 4), textcoords="offset points")
    ax.set_aspect("equal"); ax.set_title(title, fontsize=9)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("mode", choices=["show", "pick"]); p.add_argument("points"); p.add_argument("out")
    p.add_argument("--links", default=None, help="link distances in um, comma-separated (default: the profile's "
                                                  "axis_options.links_um)"); p.add_argument("--link", type=float)
    p.add_argument("--chains", default="1")
    p.add_argument("--um-per-unit", type=float, default=None, help="um per coordinate unit (default: the profile's "
                                                                    "axis_options.um_per_unit)")
    p.add_argument("--min-points", type=int, default=None, help="pieces with fewer points get no chain (default: the "
                                                                 "profile's axis_options.min_points)")
    p.add_argument("--step", type=float, default=20.0)
    p.add_argument("--max-chains", type=int, default=10, help="chains drawn per panel (all are listed in the table)")
    p.add_argument("--bg"); p.add_argument("--x", help="x column (default: X, else x)"); p.add_argument("--y", help="y column (default: Y, else y)")
    p.add_argument("--sections", default="none", help="none | auto | PATH to sections/sections.npz")
    p.add_argument("--section", type=int, help="pick: the section the chains belong to (needed with several)")
    p.add_argument("--lattice-um", type=float, default=None, help="hexagon pitch, um (default: the profile's _meta.lattice_um)")
    p.add_argument("--sections-gap-um", type=float, default=None,
                   help="--sections auto: glass gap, um (default: the profile's sections.hexagon_gap_um)")
    p.add_argument("--sections-min-mm2", type=float, default=None,
                   help="--sections auto: smallest section, mm2 (default: the profile's sections.hexagon_min_mm2)")
    p.add_argument("--frame", help="reserved: per-section orientation (cartoagent_lite.orient transforms); not implemented")
    from cartoagent_lite import profiles
    profiles.add_cli_arg(p)
    a = p.parse_args(argv)
    if a.frame:
        p.error("--frame is not implemented yet: axes are traced in each section's own coordinates")
    prof = profiles.load(a.profile)                    # every value the run needs, before any work (docs/profiles.md rule 3)
    a.um_per_unit = float(_setting(a.um_per_unit, prof, MOD, "um_per_unit"))
    a.min_points = int(_setting(a.min_points, prof, MOD, "min_points"))
    if a.mode == "show":
        a.links = a.links if a.links is not None else ",".join(str(v) for v in prof.get(MOD, "links_um"))
    gate = lambda m: print(m, file=sys.stderr)          # noqa: E731
    try:
        import matplotlib
    except ImportError:
        matplotlib = None
    if not HAVE_DEPS or matplotlib is None:
        p.error("needs numpy, scipy and matplotlib")
    import csv; matplotlib.use("Agg"); import matplotlib.pyplot as plt

    def read_xy(path):
        with open(path) as f:
            rd = csv.DictReader(f, delimiter="\t")
            cx = a.x or ("X" if "X" in rd.fieldnames else "x"); cy = a.y or ("Y" if "Y" in rd.fieldnames else "y")
            return np.array([(float(r[cx]), float(r[cy])) for r in rd]).reshape(-1, 2)   # header-only -> (0, 2)
    xy = read_xy(a.points); bg = read_xy(a.bg) if a.bg else None
    try:
        sec = section_ids(xy, bg, a.sections, a.um_per_unit, a.lattice_um, a.sections_gap_um, a.sections_min_mm2, profile=prof)
    except ValueError as ex:
        p.error(str(ex))
    S = sorted(set(sec.tolist())) or [0]
    kw = dict(um_per_unit=a.um_per_unit, min_points=a.min_points, step_um=a.step, log=gate)
    if a.mode == "show":
        links = [float(v) for v in a.links.split(",")]; rows = []
        fig, ax = plt.subplots(len(S), len(links), figsize=(6 * len(links), 6.5 * len(S)), squeeze=False)
        for r, s_ in enumerate(S):
            m = sec == s_
            for axi, L in zip(ax[r], links):
                cs = chains(xy[m], L, **kw)
                for i, c in enumerate(cs, 1):
                    P = c["path"]; rows.append(dict(section=s_, link_um=L, chain=i, n_points=c["n_points"],
                                                    length_um=round(c["length_um"]), x0=P[0, 0], y0=P[0, 1], x1=P[-1, 0], y1=P[-1, 1]))
                shown = cs[:a.max_chains]; hidden = len(cs) - len(shown)
                _plot(axi, xy[m], bg, shown, (f"section {s_}, " if len(S) > 1 else "") + f"link {L:.0f} µm: {len(cs)} chains"
                      + (f" ({hidden} more in table)" if hidden else "") + "\n"
                      + ", ".join(f"{i}: {c['length_um'] / 1000:.1f} mm" for i, c in enumerate(shown[:6], 1)))
        with open(f"{a.out}_options.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        fig.savefig(f"{a.out}_options.png", dpi=100, bbox_inches="tight")
        print(f"{a.out}_options.tsv\n{a.out}_options.png")
    else:
        if a.link is None:
            p.error("pick needs --link")
        if a.section is None and len(S) > 1:
            p.error(f"pick needs --section with several sections ({S})")
        s_ = S[0] if a.section is None else a.section
        if s_ not in S:
            p.error(f"section {s_} not among {S}")
        cs = chains(xy[sec == s_], a.link, **kw); want = [int(v) for v in a.chains.split(",")]
        bad = [i for i in want if not 1 <= i <= len(cs)]
        if bad:
            p.error(f"chains {bad} not among 1..{len(cs)} at link {a.link:.0f}")
        sel = [cs[i - 1] for i in want]
        np.savez_compressed(f"{a.out}_axis.npz", chain=np.concatenate([[i] * len(c["path"]) for i, c in zip(want, sel)]),
                            x=np.concatenate([c["path"][:, 0] for c in sel]), y=np.concatenate([c["path"][:, 1] for c in sel]),
                            arc_um=np.concatenate([arc(c["path"]) * a.um_per_unit for c in sel]), link_um=a.link, section=s_)
        fig, ax = plt.subplots(figsize=(9, 8))
        _plot(ax, xy[sec == s_], bg, sel, (f"section {s_}, " if len(S) > 1 else "") + f"axis: link {a.link:.0f} µm, chains {a.chains} "
              f"({sum(c['length_um'] for c in sel) / 1000:.1f} mm in {len(sel)} pieces)", label=False)
        fig.savefig(f"{a.out}_axis.png", dpi=110, bbox_inches="tight")
        print(f"{a.out}_axis.npz\n{a.out}_axis.png")


if __name__ == "__main__":
    main()
