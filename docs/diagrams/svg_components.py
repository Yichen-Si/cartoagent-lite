#!/usr/bin/env python3
"""Shared SVG drawing components for diagram generation.

Provides reusable drawing primitives (boxes, arrows, flows) and
light/dark color palettes. Import into diagram-specific generate_*.py scripts.

Usage:
    from svg_components import (LIGHT_PALETTE, draw_box, draw_circle, draw_ellipse,
                               draw_diamond, draw_arrow, draw_arrowhead, connect,
                               connect_ortho, tree_connect, self_loop, draw_flow,
                               create_dark_mode)
"""
import math
import re
import svgwrite


# --- Color palettes ---

LIGHT_PALETTE = {
    "primary_text": "#2C3E50",
    "secondary_text": "#5D6D7E",
    "stroke": "#2C3E50",
    "container_fill": "#ecf0f1",
    "container_stroke": "#7f8c8d",
}

DARK_PALETTE = {
    "primary_text": "#FFFFFF",
    "secondary_text": "#B8C5D0",
    "stroke": "#FFFFFF",
    "container_fill": "#3a4a5a",
    "container_stroke": "#8899aa",
}

# Light -> dark color replacements (case-insensitive pairs)
_DARK_MODE_REPLACEMENTS = [
    ('fill="#2C3E50"', 'fill="#FFFFFF"'),
    ('fill="#2c3e50"', 'fill="#FFFFFF"'),
    ('fill="#5D6D7E"', 'fill="#B8C5D0"'),
    ('fill="#5d6d7e"', 'fill="#B8C5D0"'),
    ('stroke="#2c3e50"', 'stroke="#FFFFFF"'),
    ('stroke="#2C3E50"', 'stroke="#FFFFFF"'),
    ('fill="#ecf0f1"', 'fill="#3a4a5a"'),
    ('stroke="#7f8c8d"', 'stroke="#8899aa"'),
]


# --- Drawing primitives ---

def draw_box(dwg, x, y, w, h, label, fill="#ecf0f1", stroke="#7f8c8d",
             text_color="#2C3E50", font_size=14, rx=6):
    """Draw a rounded rectangle with centered text label.

    Returns the group element so callers can position or transform it. The group
    also carries a `.rect = (x, y, w, h)` attribute so `connect()` can anchor arrows
    to this box's edges without the caller re-passing the geometry.
    """
    g = dwg.g()
    g.add(dwg.rect(insert=(x, y), size=(w, h), fill=fill, stroke=stroke,
                    stroke_width=1.5, rx=rx))
    g.add(dwg.text(label, insert=(x + w / 2, y + h / 2 + font_size * 0.35),
                   font_size=font_size, fill=text_color,
                   text_anchor="middle", font_family="sans-serif"))
    g.rect = (x, y, w, h)  # remembered geometry for connect()/self_loop()
    return g


def draw_circle(dwg, cx, cy, r, label="", fill="#ecf0f1", stroke="#7f8c8d",
                text_color="#2C3E50", font_size=14):
    """Draw a circular node with a centered label.

    Returns the group, which carries a `.circle = (cx, cy, r)` attribute so
    connect()/self_loop() can anchor to its circumference -- the circle analog of
    draw_box()'s `.rect`.
    """
    g = dwg.g()
    g.add(dwg.circle(center=(cx, cy), r=r, fill=fill, stroke=stroke,
                     stroke_width=1.5))
    if label:
        g.add(dwg.text(label, insert=(cx, cy + font_size * 0.35),
                       font_size=font_size, fill=text_color,
                       text_anchor="middle", font_family="sans-serif"))
    g.circle = (cx, cy, r)  # remembered geometry for connect()/self_loop()
    return g


def draw_ellipse(dwg, cx, cy, rx, ry, label="", fill="#ecf0f1", stroke="#7f8c8d",
                 text_color="#2C3E50", font_size=14):
    """Draw an elliptical node with a centered label.

    This is the faithful primitive for Graphviz's DEFAULT node shape -- a wide ellipse
    sized to its label. Returns the group, which carries `.ellipse = (cx, cy, rx, ry)`
    so connect()/self_loop() can anchor to its boundary. A circle is the special case
    rx == ry; prefer draw_circle() when you know the node is round.
    """
    g = dwg.g()
    g.add(dwg.ellipse(center=(cx, cy), r=(rx, ry), fill=fill, stroke=stroke,
                      stroke_width=1.5))
    if label:
        g.add(dwg.text(label, insert=(cx, cy + font_size * 0.35),
                       font_size=font_size, fill=text_color,
                       text_anchor="middle", font_family="sans-serif"))
    g.ellipse = (cx, cy, rx, ry)  # remembered geometry for connect()/self_loop()
    return g


def draw_diamond(dwg, cx, cy, w, h, label="", fill="#ecf0f1", stroke="#7f8c8d",
                 text_color="#2C3E50", font_size=14):
    """Draw a diamond (rhombus) decision node centered at (cx, cy), width w, height h.

    Returns the group, which carries `.diamond = (cx, cy, w, h)` so connectors anchor
    to its edges -- and to its VERTICES via compass ports (n/s/e/w = top/bottom/right/
    left points), the natural attach points for a flowchart decision branching out.
    """
    hw, hh = w / 2.0, h / 2.0
    pts = [(cx, cy - hh), (cx + hw, cy), (cx, cy + hh), (cx - hw, cy)]  # top,right,bottom,left
    g = dwg.g()
    g.add(dwg.polygon(points=pts, fill=fill, stroke=stroke, stroke_width=1.5))
    if label:
        g.add(dwg.text(label, insert=(cx, cy + font_size * 0.35), font_size=font_size,
                       fill=text_color, text_anchor="middle", font_family="sans-serif"))
    g.diamond = (cx, cy, w, h)  # remembered geometry for connect()/connect_ortho()
    return g


def draw_arrowhead(dwg, tip, tangent, color, size=9):
    """Draw a filled triangular arrowhead with its TIP exactly at `tip`, pointing
    along `tangent` = (dx, dy). Drawing the head explicitly -- rather than via an SVG
    marker with orient="auto" + markerUnits="strokeWidth" -- guarantees the tip lands
    on the node boundary and the head aims along the path's true end-tangent, so it is
    correct and touching on straight, curved, and self-loop connectors alike, with a
    predictable size independent of stroke width and renderer marker quirks."""
    tx, ty = tangent
    L = (tx * tx + ty * ty) ** 0.5 or 1.0
    ux, uy = tx / L, ty / L                            # unit vector along travel
    bx, by = tip[0] - ux * size, tip[1] - uy * size    # base center, behind the tip
    hx, hy = -uy * size * 0.55, ux * size * 0.55       # half-width, perpendicular
    d = (f"M {tip[0]:.2f},{tip[1]:.2f} L {bx + hx:.2f},{by + hy:.2f} "
         f"L {bx - hx:.2f},{by - hy:.2f} Z")
    dwg.add(dwg.path(d=d, fill=color, stroke="none"))


def draw_arrow(dwg, start, end, color="#2C3E50", stroke_width=1.5, marker_size=9):
    """Draw a straight line with an arrowhead between two raw points.

    Use this for free-floating endpoints (an annotation tick, a legend mark). When
    both endpoints are nodes, prefer connect() -- it anchors to the node boundary
    instead of making you hand-compute where the line should meet each shape.

    Args:
        start: (x, y) tuple
        end: (x, y) tuple

    Returns the shaft line element. The arrowhead is drawn as a separate path (NOT
    part of the returned handle), so transforming the returned line moves only the
    shaft -- redraw the arrow rather than reposition the handle.
    """
    line = dwg.line(start=start, end=end, stroke=color, stroke_width=stroke_width)
    dwg.add(line)
    draw_arrowhead(dwg, end, (end[0] - start[0], end[1] - start[1]), color, size=marker_size)
    return line


# --- Node geometry: anchoring connectors to box / circle boundaries ---

# Compass ports as (sign_x, sign_y) of a node's half-extent. On a rect these land on
# the edge midpoints (n/s/e/w) and corners (ne/nw/se/sw); on a circle/ellipse the same
# directions are normalized to the boundary.
_SIDE_VEC = {"n": (0, -1), "s": (0, 1), "e": (1, 0), "w": (-1, 0),
             "ne": (1, -1), "nw": (-1, -1), "se": (1, 1), "sw": (-1, 1),
             "c": (0, 0), "center": (0, 0)}


def _as_node(node):
    """Normalize a node into ('rect', (x,y,w,h)), ('circle', (cx,cy,r)),
    ('ellipse', (cx,cy,rx,ry)), or ('diamond', (cx,cy,w,h)). Accepts
    draw_box/draw_circle/draw_ellipse/draw_diamond handles (via
    `.rect`/`.circle`/`.ellipse`/`.diamond`) or raw tuples (4-tuple -> rect,
    3-tuple -> circle; a raw ellipse or diamond is not auto-detected -- pass its
    draw_*() handle)."""
    d = getattr(node, "diamond", None)
    if d is not None:
        return ("diamond", tuple(d))
    el = getattr(node, "ellipse", None)
    if el is not None:
        return ("ellipse", tuple(el))
    c = getattr(node, "circle", None)
    if c is not None:
        return ("circle", tuple(c))
    r = getattr(node, "rect", None)
    if r is not None:
        return ("rect", tuple(r))
    node = tuple(node)
    if len(node) == 4:
        return ("rect", node)
    if len(node) == 3:
        return ("circle", node)
    raise ValueError("node must be a draw_box/draw_circle handle, a 4-tuple rect, "
                     "or a 3-tuple circle")


def node_center(node):
    """(cx, cy) center of a box, circle, ellipse, or diamond node."""
    kind, g = _as_node(node)
    if kind in ("circle", "ellipse", "diamond"):
        return (g[0], g[1])
    return (g[0] + g[2] / 2.0, g[1] + g[3] / 2.0)


def node_anchor(node, toward, side=None):
    """Boundary point where a connector should attach to `node`.

    `side` is a compass port -- "n","s","e","w","ne","nw","se","sw" -- to pin the
    attachment to a specific edge/corner (e.g. join two boxes top-to-top). When
    `side` is None the anchor is chosen automatically: the boundary point along the
    ray from this node's center toward `toward`, so the arrow faces the other node.
    """
    kind, g = _as_node(node)
    if kind == "circle":
        cx, cy, r = g
        if side in _SIDE_VEC and side not in (None, "c", "center"):
            sx, sy = _SIDE_VEC[side]
        else:
            sx, sy = toward[0] - cx, toward[1] - cy
        L = (sx * sx + sy * sy) ** 0.5 or 1.0
        return (cx + r * sx / L, cy + r * sy / L)
    if kind == "ellipse":
        cx, cy, rx, ry = g
        if side in _SIDE_VEC and side not in (None, "c", "center"):
            sx, sy = _SIDE_VEC[side]
        else:
            sx, sy = toward[0] - cx, toward[1] - cy
        # Scale (sx,sy) onto the ellipse: (sx*t/rx)^2 + (sy*t/ry)^2 = 1.
        L = ((sx / rx) ** 2 + (sy / ry) ** 2) ** 0.5 or 1.0
        return (cx + sx / L, cy + sy / L)
    if kind == "diamond":
        cx, cy, w, h = g
        hw, hh = w / 2.0, h / 2.0
        if side in _SIDE_VEC and side not in (None, "c", "center"):
            dx, dy = _SIDE_VEC[side]
        else:
            dx, dy = toward[0] - cx, toward[1] - cy
        if dx == 0 and dy == 0:
            return (cx, cy)
        # Ray-rhombus intersection |t*dx|/hw + |t*dy|/hh = 1: cardinal ports land on
        # the vertices (n/s/e/w); diagonal ports and auto land on the facing edge.
        t = 1.0 / (abs(dx) / hw + abs(dy) / hh)
        return (cx + dx * t, cy + dy * t)
    # rectangle
    x, y, w, h = g
    cx, cy, hw, hh = x + w / 2.0, y + h / 2.0, w / 2.0, h / 2.0
    if side in _SIDE_VEC and side not in (None, "c", "center"):
        sx, sy = _SIDE_VEC[side]
        return (cx + sx * hw, cy + sy * hh)
    dx, dy = toward[0] - cx, toward[1] - cy
    if dx == 0 and dy == 0:
        return (cx, cy)
    # Scale the center->toward ray until it first hits a vertical or horizontal edge.
    s = min((hw / abs(dx)) if dx else float("inf"),
            (hh / abs(dy)) if dy else float("inf"))
    return (cx + dx * s, cy + dy * s)


def connect(dwg, src, dst, rad=0.0, src_side=None, dst_side=None,
            color="#2C3E50", stroke_width=2.0, head_size=9):
    """Arrow between two nodes (boxes or circles), anchored on each node's boundary.

    `src`/`dst` are draw_box()/draw_circle() handles, or raw rect/circle tuples.

    Anchoring:
      - default (src_side/dst_side = None): each end attaches on the boundary point
        *facing* the other node -- no off-node starts, no center-plunging.
      - compass PORTS: pass src_side/dst_side in {"n","s","e","w","ne","nw","se","sw"}
        to pin an end to a specific edge. Two arrows between the same pair should not
        fight on one edge -- route one top-to-top (src_side="n", dst_side="n") and the
        return bottom-to-bottom ("s"/"s") for a clean there-and-back.

    `rad` curves the path, mirroring matplotlib's `connectionstyle="arc3,rad="`:
    rad == 0 is straight; the SIGN of rad picks which side it bows toward; the
    magnitude sets curvature. Endpoints stay on the boundary regardless of `rad`.

    Returns the drawn path element (the arrowhead is a separate sibling path).
    """
    p0 = node_anchor(src, node_center(dst), side=src_side)
    p1 = node_anchor(dst, node_center(src), side=dst_side)
    if rad == 0:
        d = f"M {p0[0]:.2f},{p0[1]:.2f} L {p1[0]:.2f},{p1[1]:.2f}"
        tangent = (p1[0] - p0[0], p1[1] - p0[1])
    else:
        vx, vy = p1[0] - p0[0], p1[1] - p0[1]
        dist = (vx * vx + vy * vy) ** 0.5 or 1.0
        px, py = -vy / dist, vx / dist  # unit perpendicular; sign of rad picks the side
        mx, my = (p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0
        cx, cy = mx + px * rad * dist, my + py * rad * dist
        d = f"M {p0[0]:.2f},{p0[1]:.2f} Q {cx:.2f},{cy:.2f} {p1[0]:.2f},{p1[1]:.2f}"
        tangent = (p1[0] - cx, p1[1] - cy)  # end-tangent of the quadratic Bezier
    path = dwg.path(d=d, fill="none", stroke=color, stroke_width=stroke_width)
    dwg.add(path)
    draw_arrowhead(dwg, p1, tangent, color, size=head_size)
    return path


_DIAG = {"ne": ("n", "e"), "nw": ("n", "w"), "se": ("s", "e"), "sw": ("s", "w")}


def _node_bbox(node):
    """(left, top, w, h) axis-aligned bounding box of any node kind."""
    kind, g = _as_node(node)
    if kind == "circle":
        cx, cy, r = g
        return (cx - r, cy - r, 2 * r, 2 * r)
    if kind == "ellipse":
        cx, cy, rx, ry = g
        return (cx - rx, cy - ry, 2 * rx, 2 * ry)
    if kind == "diamond":
        cx, cy, w, h = g
        return (cx - w / 2.0, cy - h / 2.0, w, h)
    return tuple(g)  # rect is already (x, y, w, h)


def _cardinal_toward(side, dx, dy):
    """Resolve a connect_ortho port to a cardinal n/s/e/w. A cardinal is honored as-is
    (so the caller's port choice controls the route's shape). `None` auto-picks the side
    facing the other node along the dominant axis. A diagonal (ne/nw/se/sw) resolves to
    whichever of its two cardinals faces the other node, falling back to auto if it
    points away. (dx, dy) is the direction from this node toward the other."""
    if side in ("n", "s", "e", "w"):
        return side
    if side in _DIAG:
        v, h = _DIAG[side]
        v_ok = (v == "s" and dy > 0) or (v == "n" and dy < 0)
        h_ok = (h == "e" and dx > 0) or (h == "w" and dx < 0)
        if h_ok and (abs(dx) >= abs(dy) or not v_ok):
            return h
        if v_ok:
            return v
    return ("s" if dy > 0 else "n") if abs(dy) >= abs(dx) else ("e" if dx > 0 else "w")


def _seg_hits(p, q, bb, pad=1.0):
    """Does axis-aligned segment p-q pass through the interior of bbox `bb`? `pad`
    shrinks the box so a segment running along an edge (e.g. a node's own stub) is OK."""
    x, y, w, h = bb
    L, R, T, B = x + pad, x + w - pad, y + pad, y + h - pad
    if R <= L or B <= T:
        return False
    if abs(p[0] - q[0]) < 1e-6:                       # vertical segment
        lo, hi = sorted((p[1], q[1]))
        return L < p[0] < R and not (hi <= T or lo >= B)
    lo, hi = sorted((p[0], q[0]))                     # horizontal segment
    return T < p[1] < B and not (hi <= L or lo >= R)


def _clean(pts, sb, tb):
    """True if no segment of `pts` crosses either node body."""
    return not any(_seg_hits(pts[i], pts[i + 1], bb)
                   for i in range(len(pts) - 1) for bb in (sb, tb))


def _native_mid(a1, da, b1, db, sb, tb, c):
    """The route shape the chosen ports imply (the aesthetic): facing ports split the
    gap, same-side ports run out beyond both nodes and back, a mixed pair makes one
    elbow. Returned as the middle points between the stubs `a1`/`b1`."""
    va, vb = da[0] == 0, db[0] == 0
    if va and vb:                                    # vertical / vertical
        if da[1] == db[1]:                           # same side -> beyond both, then back
            yleg = (max(sb[1] + sb[3], tb[1] + tb[3]) + c) if da[1] > 0 else (min(sb[1], tb[1]) - c)
            return [(a1[0], yleg), (b1[0], yleg)]
        if (da[1] > 0) == (a1[1] <= b1[1]):          # facing -> split the gap
            yleg = (a1[1] + b1[1]) / 2.0
            return [(a1[0], yleg), (b1[0], yleg)]
        xleg = (max(sb[0] + sb[2], tb[0] + tb[2]) + c) if b1[0] >= a1[0] else (min(sb[0], tb[0]) - c)
        return [(xleg, a1[1]), (xleg, b1[1])]        # pointing apart -> wrap a side
    if not va and not vb:                            # horizontal / horizontal
        if da[0] == db[0]:                           # same side -> beyond both, then back
            xleg = (max(sb[0] + sb[2], tb[0] + tb[2]) + c) if da[0] > 0 else (min(sb[0], tb[0]) - c)
            return [(xleg, a1[1]), (xleg, b1[1])]
        if (da[0] > 0) == (a1[0] <= b1[0]):          # facing -> split the gap
            xleg = (a1[0] + b1[0]) / 2.0
            return [(xleg, a1[1]), (xleg, b1[1])]
        yleg = (max(sb[1] + sb[3], tb[1] + tb[3]) + c) if b1[1] >= a1[1] else (min(sb[1], tb[1]) - c)
        return [(a1[0], yleg), (b1[0], yleg)]        # pointing apart -> wrap top/bottom
    # mixed pair (one vertical port, one horizontal) -> a single right-angle elbow. The
    # corner must CONTINUE the source's outgoing axis, else the stub turns immediately and
    # the route staircases (V-H-V-H) instead of making one clean turn (V-..-H).
    if va:                                           # vertical out, horizontal in
        return [(a1[0], b1[1])]                       # keep descending to the dst row, then turn in
    return [(b1[0], a1[1])]                           # horizontal out, vertical in: run across, then turn in


def _ring_mids(a1, b1, sb, tb, c):
    """Detour candidates that route a1->b1 around one side of the two nodes' combined
    bounding box -- the fallbacks when the native route would cross a body."""
    L = min(sb[0], tb[0]) - c
    R = max(sb[0] + sb[2], tb[0] + tb[2]) + c
    T = min(sb[1], tb[1]) - c
    B = max(sb[1] + sb[3], tb[1] + tb[3]) + c
    return [[(R, a1[1]), (R, b1[1])],                # around the right
            [(a1[0], B), (b1[0], B)],                # under the bottom
            [(L, a1[1]), (L, b1[1])],                # around the left
            [(a1[0], T), (b1[0], T)]]                # over the top


def _ortho_path(a, da, sb, b, db, tb, c):
    """Orthogonal polyline from anchor `a` (leaving along outward dir `da`) to anchor
    `b` (entering along outward dir `db`), stepping out by clearance `c`. Tries the
    port-implied (aesthetic) route first and keeps it when it clears both node bodies;
    otherwise falls back to the first around-the-box detour that does. Returns the full
    point list, anchor `a` .. anchor `b` inclusive."""
    # Clamp clearance per stub-axis: a stub heading toward the other node must not
    # overshoot a tight gap on that axis. (Taking the largest separation would miss a
    # tight gap on the port axis while the nodes are far apart on the other axis -- the
    # stub would then land inside the other body.)
    scx, scy = sb[0] + sb[2] / 2.0, sb[1] + sb[3] / 2.0
    dcx, dcy = tb[0] + tb[2] / 2.0, tb[1] + tb[3] / 2.0
    hgap = max(tb[0] - (sb[0] + sb[2]), sb[0] - (tb[0] + tb[2]))   # clear horizontal gap
    vgap = max(tb[1] - (sb[1] + sb[3]), sb[1] - (tb[1] + tb[3]))   # clear vertical gap
    lim = c   # clamp only on an axis the nodes are actually separated on (gap > 0); on an
    if hgap > 0 and da[0] and (dcx - scx) * da[0] > 0: lim = min(lim, hgap / 2.0)  # overlap
    if vgap > 0 and da[1] and (dcy - scy) * da[1] > 0: lim = min(lim, vgap / 2.0)  # axis the
    if hgap > 0 and db[0] and (scx - dcx) * db[0] > 0: lim = min(lim, hgap / 2.0)  # stub heads
    if vgap > 0 and db[1] and (scy - dcy) * db[1] > 0: lim = min(lim, vgap / 2.0)  # into open space
    c = max(4.0, min(c, lim))
    a1 = (a[0] + da[0] * c, a[1] + da[1] * c)        # stub just outside src
    b1 = (b[0] + db[0] * c, b[1] + db[1] * c)        # stub just outside dst
    native = _native_mid(a1, da, b1, db, sb, tb, c)
    for mid in [native] + _ring_mids(a1, b1, sb, tb, c):
        full = [a, a1] + mid + [b1, b]
        if _clean(full, sb, tb):
            return full
    return [a, a1] + native + [b1, b]                # overlapping nodes: no clean route exists


def connect_ortho(dwg, src, dst, src_side=None, dst_side=None, label=None,
                  color="#2C3E50", stroke_width=2.0, head_size=9,
                  label_color="#5D6D7E", clearance=22.0):
    """Right-angle (Manhattan) connector -- orthogonal segments only, the flowchart
    idiom. Each end leaves/enters through a cardinal compass port (n/s vertically, e/w
    horizontally), and the port you pick IS the route's aesthetic -- it is honored:

      - facing ports (src "e" -> dst "w") give a clean L / H-V-H between the nodes;
      - same-side ports route out beyond both nodes and back: "s"/"s" dips down,
        across, and back up; "n"/"n" goes up and over; "e"/"e" or "w"/"w" likewise;
      - a mixed pair (one vertical, one horizontal) gives a single right-angle elbow.

    With no port, the dominant axis between the centers is used (each end faces the
    other). A diagonal port (ne/nw/se/sw) resolves to the cardinal facing the other
    node. The route steps out by `clearance` before turning and, if the port-implied
    route would cross a node, detours around the two nodes' combined bounds instead --
    so for well-separated nodes no segment crosses a body. (Nodes packed closer than
    the clearance, or a port that enters a node's far side across a tight gap, can
    leave no clean orthogonal route; the route then falls back to its best-effort
    form.) Diamond nodes anchor at their vertices. Pass `label` to caption a branch
    ("yes"/"no").

    Returns the list of route points (anchor .. anchor, inclusive).
    """
    sc, dc = node_center(src), node_center(dst)
    dx, dy = dc[0] - sc[0], dc[1] - sc[1]
    src_side = _cardinal_toward(src_side, dx, dy)
    dst_side = _cardinal_toward(dst_side, -dx, -dy)
    p0 = node_anchor(src, dc, side=src_side)
    p1 = node_anchor(dst, sc, side=dst_side)
    pts = _ortho_path(p0, _SIDE_VEC[src_side], _node_bbox(src),
                      p1, _SIDE_VEC[dst_side], _node_bbox(dst), clearance)
    d = "M " + " L ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
    dwg.add(dwg.path(d=d, fill="none", stroke=color, stroke_width=stroke_width))
    prev = pts[-2]
    draw_arrowhead(dwg, p1, (p1[0] - prev[0], p1[1] - prev[1]), color, size=head_size)
    if label:
        a, b = pts[0], pts[1]
        seg = ((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2) ** 0.5 or 1.0
        px, py = -(b[1] - a[1]) / seg, (b[0] - a[0]) / seg   # unit perpendicular to seg
        dwg.add(dwg.text(label, insert=((a[0] + b[0]) / 2 + px * 12,
                                        (a[1] + b[1]) / 2 + py * 12 + 4),
                         font_size=11, fill=label_color, text_anchor="middle",
                         font_family="sans-serif"))
    return pts


def tree_connect(dwg, parent, children, drop=None, color="#2C3E50", stroke_width=2.0,
                 head=False, head_size=9):
    """Org-chart / hierarchy connector: one stem leaves the parent's bottom-center,
    drops to a shared horizontal "shoulder" bus, and the bus branches straight down
    into each child's top-center -- all right angles, a single trunk fanning to the
    layer below. This is the org-chart elbow, NOT diagonal arrows: use it instead of
    one connect() per child when drawing a reporting tree.

    `children` is a node or list of nodes, assumed to sit below the parent. `drop`
    sets the bus depth below the parent (default: midway to the nearest child).
    `head=False` (default) draws plain lines -- an org chart implies direction by
    vertical position; pass `head=True` for arrowheads into each child.

    Returns the shoulder-bus y coordinate (useful for stacking a further layer).
    """
    if not isinstance(children, (list, tuple)):
        children = [children]
    pcx, pby = node_anchor(parent, node_center(parent), side="s")        # parent bottom-center
    tops = [node_anchor(c, node_center(c), side="n") for c in children]  # child top-centers
    shoulder = (pby + drop) if drop is not None else (pby + min(t[1] for t in tops)) / 2.0
    xs = [t[0] for t in tops] + [pcx]
    dwg.add(dwg.line(start=(pcx, pby), end=(pcx, shoulder),
                     stroke=color, stroke_width=stroke_width))           # parent stem
    if max(xs) - min(xs) > 0.5:
        dwg.add(dwg.line(start=(min(xs), shoulder), end=(max(xs), shoulder),
                         stroke=color, stroke_width=stroke_width))       # shoulder bus
    for cx, cy in tops:
        dwg.add(dwg.line(start=(cx, shoulder), end=(cx, cy),
                         stroke=color, stroke_width=stroke_width))       # drop into child
        if head:
            draw_arrowhead(dwg, (cx, cy), (0, 1), color, size=head_size)
    return shoulder


# side -> (outward-normal, tangent) unit vectors, for self_loop()
_SIDE_FRAME = {"n": ((0, -1), (1, 0)), "s": ((0, 1), (1, 0)),
               "e": ((1, 0), (0, 1)), "w": ((-1, 0), (0, 1))}


def self_loop(dwg, node, side="n", size=None, color="#2C3E50", stroke_width=2.0,
              head_size=9):
    """A connector that leaves `node` and returns to it -- the canonical self-loop
    for recurrence / self-transition (a state that loops to itself; "the model
    re-reads its own output"; a retry). `side` ("n","s","e","w") picks the edge it
    bulges from; `size` overrides how far it bulges out (defaults to ~the node's
    extent). Works on boxes, circles, and ellipses.

    Returns the drawn path element.
    """
    kind, g = _as_node(node)
    (nx, ny), (tx, ty) = _SIDE_FRAME.get(side, _SIDE_FRAME["n"])
    if kind in ("circle", "ellipse"):
        # Feet sit ON the boundary, flanking the chosen side by +-d_ang; the control
        # points push straight out along each foot's radius. Anchoring to the radius
        # (not a tangential offset) keeps both ends touching the curve. A circle is the
        # rx == ry special case of an ellipse.
        if kind == "circle":
            cx, cy, r = g
            rx = ry = r
        else:
            cx, cy, rx, ry = g
        base_ang = math.atan2(ny, nx)               # outward direction of `side`
        d_ang = math.radians(26)
        bulge = size if size is not None else 1.5 * max(rx, ry)
        a1, a2 = base_ang - d_ang, base_ang + d_ang
        start = (cx + rx * math.cos(a1), cy + ry * math.sin(a1))
        end = (cx + rx * math.cos(a2), cy + ry * math.sin(a2))
        c1 = (start[0] + math.cos(a1) * bulge, start[1] + math.sin(a1) * bulge)
        c2 = (end[0] + math.cos(a2) * bulge, end[1] + math.sin(a2) * bulge)
    else:
        # Feet sit on the flat edge midpoint +- a tangential span; controls push out
        # along the outward normal.
        cx0, cy0 = node_center(node)
        base = node_anchor(node, (cx0 + nx, cy0 + ny), side=side)
        extent = g[2] if side in ("n", "s") else g[3]
        bulge = size if size is not None else 1.1 * (g[3] if side in ("n", "s") else g[2])
        span = 0.22 * extent
        start = (base[0] - tx * span, base[1] - ty * span)
        end = (base[0] + tx * span, base[1] + ty * span)
        c1 = (start[0] + nx * bulge - tx * span * 0.8, start[1] + ny * bulge - ty * span * 0.8)
        c2 = (end[0] + nx * bulge + tx * span * 0.8, end[1] + ny * bulge + ty * span * 0.8)
    d = (f"M {start[0]:.2f},{start[1]:.2f} C {c1[0]:.2f},{c1[1]:.2f} "
         f"{c2[0]:.2f},{c2[1]:.2f} {end[0]:.2f},{end[1]:.2f}")
    path = dwg.path(d=d, fill="none", stroke=color, stroke_width=stroke_width)
    dwg.add(path)
    draw_arrowhead(dwg, end, (end[0] - c2[0], end[1] - c2[1]), color, size=head_size)
    return path


def draw_flow(dwg, labels, x_start, y, box_w=120, box_h=40, spacing=60,
              fill="#ecf0f1", stroke="#7f8c8d", text_color="#2C3E50",
              arrow_color="#2C3E50", font_size=14):
    """Draw a horizontal sequence of labeled boxes connected by arrows.

    Args:
        labels: list of strings for each box
        x_start: x coordinate of the first box
        y: y coordinate (top of boxes)

    Returns:
        Total width consumed.
    """
    for i, label in enumerate(labels):
        x = x_start + i * (box_w + spacing)
        dwg.add(draw_box(dwg, x, y, box_w, box_h, label,
                         fill=fill, stroke=stroke, text_color=text_color,
                         font_size=font_size))
        if i < len(labels) - 1:
            arrow_start = (x + box_w, y + box_h / 2)
            arrow_end = (x + box_w + spacing - 5, y + box_h / 2)
            draw_arrow(dwg, arrow_start, arrow_end, color=arrow_color)

    return len(labels) * box_w + (len(labels) - 1) * spacing


# --- Dark mode conversion ---

def create_dark_mode(light_svg_path, dark_svg_path, bg_color="none"):
    """Create a dark mode SVG from a light mode SVG via color replacement.

    Args:
        light_svg_path: path to the light mode SVG
        dark_svg_path: output path for the dark mode SVG
        bg_color: background fill for dark mode ("none" for transparent,
                  or a hex color like "#1a1a2e")
    """
    with open(light_svg_path) as f:
        content = f.read()

    for old, new in _DARK_MODE_REPLACEMENTS:
        content = content.replace(old, new)

    # Recolor the background rect's fill, regardless of attribute order. svgwrite
    # emits attributes alphabetically (so `fill` comes before `id`); a single
    # id-then-fill regex silently misses, leaving the background light -- which makes
    # white (converted) strokes/heads vanish on a light field. Match the whole
    # id="background" rect, then swap its fill.
    def _recolor_bg(m):
        return re.sub(r'fill="[^"]*"', f'fill="{bg_color}"', m.group(0), count=1)
    content = re.sub(r'<rect\b[^>]*\bid="background"[^>]*?/>', _recolor_bg, content)

    with open(dark_svg_path, 'w') as f:
        f.write(content)
