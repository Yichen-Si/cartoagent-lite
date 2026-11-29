#!/usr/bin/env python3
"""Generate the two README schematics (light + dark SVG each).

    python3 docs/diagrams/generate_readme_diagrams.py

Outputs land beside this script: cartoagent_lite_system[_dark].svg,
cartoagent_lite_factor_workflow[_dark].svg. Stdlib + svgwrite only.
svg_components.py is vendored unmodified from the Claude Code diagram skill
(core-skills 1.1.264) so the figures rebuild without any skill installed.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import svgwrite
from svg_components import (connect, connect_ortho, create_dark_mode, draw_box,
                            self_loop)

OUT = os.path.dirname(os.path.abspath(__file__))

TEXT = "#2C3E50"
SUBTLE = "#5D6D7E"
HEADLESS = "#2980b9"  # blue = headless everywhere in this repo's figures
BROWSER = "#e67e22"   # orange = browser boundary


def multibox(dwg, x, y, w, h, lines, stroke="#7f8c8d"):
    """Box with centered stacked lines: [(text, font_size, color), ...]."""
    g = draw_box(dwg, x, y, w, h, "", stroke=stroke)
    total = sum(size * 1.45 for _, size, _ in lines)
    ty = y + (h - total) / 2
    for text, size, color in lines:
        ty += size * 1.45
        g.add(dwg.text(text, insert=(x + w / 2, ty - size * 0.25), font_size=size,
                       fill=color, text_anchor="middle", font_family="sans-serif"))
    return g


def zone_lines(dwg, x, y, lines, lh=24, size=13):
    for i, text in enumerate(lines):
        dwg.add(dwg.text(text, insert=(x, y + i * lh), font_size=size,
                         fill=SUBTLE, font_family="sans-serif"))


def system_map(path):
    dwg = svgwrite.Drawing(path, size=(940, 500))
    dwg.add(dwg.text("cartoagent-lite — tool family and the browser boundary",
                     insert=(470, 36), font_size=21, fill=TEXT,
                     text_anchor="middle", font_family="sans-serif",
                     font_weight="bold"))

    # Pipeline row
    y, h = 64, 48
    b1 = draw_box(dwg, 40, y, 150, h, "FICTURE output")
    b2 = draw_box(dwg, 234, y, 130, h, "punkst (fit)")
    b3 = draw_box(dwg, 408, y, 130, h, "cartloader")
    b4 = multibox(dwg, 582, y, 210, h, [("CartoScope", 14, TEXT),
                                        ("deployment", 14, TEXT)])
    for b in (b1, b2, b3, b4):
        dwg.add(b)
    connect(dwg, b1, b2)
    connect(dwg, b2, b3)
    connect(dwg, b3, b4)

    s3 = multibox(dwg, 587, 156, 200, 52,
                  [("CartoStore / S3", 14, TEXT),
                   ("pmtiles · summaries · pseudobulk · DE", 11, SUBTLE)])
    dwg.add(s3)
    connect_ortho(dwg, b4, s3, src_side="s", dst_side="n", label="artifacts")

    # Zones
    zy, zh = 252, 212
    hz = draw_box(dwg, 40, zy, 510, zh, "", stroke=HEADLESS)
    bz = draw_box(dwg, 600, zy, 300, zh, "", stroke=BROWSER)
    dwg.add(hz)
    dwg.add(bz)
    dwg.add(dwg.text("HEADLESS — everything else", insert=(58, zy + 32),
                     font_size=15, fill=HEADLESS, font_family="sans-serif",
                     font_weight="bold"))
    dwg.add(dwg.text("BROWSER — irreducible", insert=(618, zy + 32),
                     font_size=15, fill=BROWSER, font_family="sans-serif",
                     font_weight="bold"))
    zone_lines(dwg, 58, zy + 68, [
        "curl reads — published S3 / CartoStore artifacts",
        "pmpoint CLI over pmtiles   (≡ Factor View)",
        "cartoagent_lite/   dataset registry · headless Conditional ·",
        "      AppSync bookmark read · ROI convert · XR boundaries",
        "scripts/   parity driver · fit harness",
    ])
    zone_lines(dwg, 618, zy + 68, [
        "freehand drawing",
        "bookmark save / restore",
        "live-session state reads",
        "persistence writes  (for now)",
        "",
        "via js/ modules + skills/",
    ])

    # The rule, on the divider between the zones
    dwg.add(dwg.line(start=(575, zy), end=(575, zy + zh), stroke=SUBTLE,
                     stroke_width=1.5, stroke_dasharray="6,5"))
    rule = dwg.text("the one architectural rule", insert=(571, zy + zh / 2),
                    font_size=12, fill=SUBTLE, text_anchor="middle",
                    font_family="sans-serif")
    rule["transform"] = f"rotate(-90, 571, {zy + zh / 2})"
    dwg.add(rule)

    connect_ortho(dwg, s3, hz, src_side="w", dst_side="n", color=HEADLESS)
    dwg.add(dwg.text("curl / pmpoint", insert=(400, 174), font_size=12,
                     fill=HEADLESS, font_family="sans-serif"))
    connect_ortho(dwg, bz, b4, src_side="e", dst_side="e", color=BROWSER)
    rl = dwg.text("drive the live session", insert=(912, 210), font_size=12,
                  fill=BROWSER, text_anchor="middle", font_family="sans-serif")
    rl["transform"] = "rotate(-90, 912, 210)"
    dwg.add(rl)
    dwg.save()


def factor_workflow(path):
    dwg = svgwrite.Drawing(path, size=(760, 620))
    dwg.add(dwg.text("Factor-analysis plane — the agentic curation loop",
                     insert=(380, 36), font_size=21, fill=TEXT,
                     text_anchor="middle", font_family="sans-serif",
                     font_weight="bold"))

    b1 = multibox(dwg, 210, 66, 340, 76, [
        ("punkst fit sweeps", 14, TEXT),
        ("self-adjudicating — verdict per fit", 12, SUBTLE),
        ("local node · SLURM · any scheduler", 12, SUBTLE)])
    b2 = draw_box(dwg, 210, 200, 340, 46, "deploy — cartloader → CartoScope")
    b3 = multibox(dwg, 210, 304, 340, 70, [
        ("Stage 0–7 factor annotation", 14, TEXT),
        ("agent + per-factor curation table", 12, SUBTLE)])
    b4 = draw_box(dwg, 210, 432, 340, 46, "causal validation — LOTO + matched null")
    b5 = draw_box(dwg, 210, 536, 340, 46,
                  "collaborator export — coordinate-frame manifest")
    ev = multibox(dwg, 20, 307, 170, 64, [("headless evidence", 13, HEADLESS),
                                          ("pmpoint · pseudobulk", 11, SUBTLE),
                                          ("bulk DE", 11, SUBTLE)],
                  stroke=HEADLESS)
    br = multibox(dwg, 570, 307, 170, 64, [("browser ops — skills/", 13, BROWSER),
                                           ("ROI · bookmarks", 11, SUBTLE),
                                           ("burst draw", 11, SUBTLE)],
                  stroke=BROWSER)
    for b in (b1, b2, b3, b4, b5, ev, br):
        dwg.add(b)

    connect_ortho(dwg, b1, b2, src_side="s", dst_side="n")
    connect_ortho(dwg, b2, b3, src_side="s", dst_side="n")
    connect_ortho(dwg, b3, b4, src_side="s", dst_side="n")
    connect_ortho(dwg, b4, b5, src_side="s", dst_side="n")
    for text, y in (("chosen K", 174), ("curated factors", 406)):
        dwg.add(dwg.text(text, insert=(392, y), font_size=12, fill=SUBTLE,
                         font_family="sans-serif"))
    self_loop(dwg, b1, side="e", size=48)
    dwg.add(dwg.text("verdict → next fit", insert=(612, 62), font_size=12,
                     fill=SUBTLE, font_family="sans-serif"))
    connect(dwg, ev, b3, color=HEADLESS)
    connect(dwg, br, b3, color=BROWSER)
    dwg.save()


def main():
    for fn, name in ((system_map, "cartoagent_lite_system"),
                     (factor_workflow, "cartoagent_lite_factor_workflow")):
        light = os.path.join(OUT, f"{name}.svg")
        fn(light)
        create_dark_mode(light, os.path.join(OUT, f"{name}_dark.svg"))
        print(f"wrote {name}[_dark].svg")


if __name__ == "__main__":
    main()
