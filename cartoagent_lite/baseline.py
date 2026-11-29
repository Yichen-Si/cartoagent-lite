#!/usr/bin/env python3
# Provenance: adapted 2026-08-16 from earlier analysis code by the same author (not distributed).
#   Only the pattern is adapted (rebuild the committed table before extending it);
#   the code is authored fresh, stdlib-only, and carries no data or examples.
#   The review doctrine around it is adapted separately in
#   docs/review_charters.md. Transform: adapt.
"""Reproduce-before-write gate for committed TSV artifacts.

A script that regenerates a committed artifact silently replaces the values
every downstream consumer was judged from. The lift_top20 column is the
worked case: its computation was wrong from birth, the fix landed in code,
and the three committed bundles kept the pre-fix values — code and committed
baseline diverged, and nothing said so until a review round went looking
(docs/factor_vetting.md § Known issues). This gate makes that divergence
loud at the moment it matters: the rerun.

Before overwriting, rebuild what the committed file holds and compare
cell-for-cell. A match means the baseline is reproduced and the write is
safe. Unexplained drift aborts, naming the first differing cells. Intended
drift passes an accept reason (CLI convention: `--accept-drift REASON`),
which prints the same diff and proceeds — the change happens, but it happens
*named*.

Cells are compared as the exact strings the writer would emit: no tolerance,
no float parsing. A formatting change is drift too, because consumers read
the strings. This guards a different failure from a written-file self-check
(internal consistency of one build); the gate guards the *baseline* — what
earlier work already consumed.

The gate preserves; it does not endorse. A baseline that reproduces exactly
can still be a fossilized shortcut, and the exit from that state is a named
--accept-drift rebuild — never "but it reproduces" (DESIGN s8 block C).

The baseline is the COMMITTED content, not merely the on-disk file: a
deleted tracked file is gated against HEAD (delete-before-regenerate does
not bypass the gate), an on-disk file that differs from HEAD is gated with a
printed note (an uncommitted rebuild is the normal state between an accepted
drift and its commit), and a tracked file found EMPTY on disk is refused
outright as an interrupted write, with the restore command named. Outside a
git checkout (or for a never-committed path) the on-disk file is the only
baseline there is, and "absent" keeps its plain meaning.
"""
import os
import subprocess


def _git_head(path):
    """HEAD content of `path`, or None (untracked / no repo / no git)."""
    d, base = os.path.split(os.path.abspath(path))
    try:
        r = subprocess.run(["git", "-C", d, "show", f"HEAD:./{base}"],
                           capture_output=True)
    except FileNotFoundError:
        return None
    return r.stdout.decode("utf-8") if r.returncode == 0 else None


def _parse(lines):
    """header list, {first-column key: {col: cell}}, [duplicate keys]."""
    hdr = lines[0].split("\t") if lines else []
    rows, dups = {}, []
    for ln in lines[1:]:
        p = ln.split("\t")
        if p[0] in rows:
            dups.append(p[0])
        rows[p[0]] = dict(zip(hdr, p))
    return hdr, rows, dups


def gate_tsv(path, header, rows, accept=None, limit=8):
    """Gate an about-to-be-written TSV against the committed file at `path`.

    `header` is a list of column names; `rows` a list of row sequences, cells
    converted with str() exactly as the caller's writer does. Returns
    "absent" (never committed AND not on disk — free to write), "reproduced"
    (identical content), or "drift-accepted" (differences printed under the
    given accept reason). Raises SystemExit on unexplained drift, on a
    tracked baseline found empty on disk (interrupted write — restore it,
    the gate refuses to treat a truncation wound as a baseline), and on a
    cell that could not survive a TSV round-trip (embedded tab or newline) —
    that is a writer bug, not drift, and comparing around it would guard
    nothing.
    """
    new = ["\t".join(header)]
    for r in rows:
        cells = [str(v) for v in r]
        for c in cells:
            if "\t" in c or "\n" in c:
                raise SystemExit(
                    f"gate: cell {c!r} contains a tab or newline — the TSV "
                    "writer would corrupt the file; fix the producer, the "
                    "gate cannot compare around it")
        new.append("\t".join(cells))
    head = _git_head(path)
    if not os.path.exists(path):
        if head is None:
            return "absent"
        print(f"gate: {path} is deleted on disk but committed in git — "
              "gating against HEAD (deleting the file does not bypass the "
              "gate)")
        text = head
    else:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        if not text.strip():
            if head is not None and head.strip():
                raise SystemExit(
                    f"gate: {path} is EMPTY on disk but committed with "
                    f"content — a previous write was interrupted "
                    f"mid-truncate. Restore it (git restore -- {path}) "
                    "before rerunning; the gate refuses to treat a "
                    "truncation wound as a baseline.")
            return "absent"   # empty and never committed: nothing consumed it
        if head is not None and head != text:
            print(f"gate: NOTE {path} on disk differs from HEAD — an "
                  "uncommitted rebuild or edit; gating against the on-disk "
                  "file (the last accepted state). Commit or `git restore` "
                  "it to silence this.")
    old = text.split("\n")
    if old and old[-1] == "":
        old.pop()   # the one canonical final newline; EXTRA blank lines stay
    if old == new:
        print(f"gate: committed {path} reproduced ({len(rows)} rows)")
        return "reproduced"

    # Not identical: explain it. The keyed cell diff names the most useful
    # differences, but it is a lossy projection (it drops row order and any
    # cell beyond the header width), so it is backed by shape checks and a
    # positional fallback — the gate must NEVER say "0 differences".
    oh, orows, odups = _parse(old)
    nh, nrows, ndups = _parse(new)
    diffs = []
    if oh != nh:
        gone = [c for c in oh if c not in nh]
        added = [c for c in nh if c not in oh]
        diffs.append(f"header: -{gone or '[]'} +{added or '[]'}"
                     if gone or added else f"header reordered: {oh} -> {nh}")
    for i, ln in enumerate(old[1:], 2):
        nc = len(ln.split("\t"))
        if nc != len(oh):
            diffs.append(f"committed line {i}: {nc} cells under a "
                         f"{len(oh)}-column header")
    for i, r in enumerate(rows):
        if len(r) != len(header):
            diffs.append(f"new row {i}: {len(r)} cells under a "
                         f"{len(header)}-column header")
    for d in odups + ndups:
        diffs.append(f"duplicate key {d!r} — keyed diff kept the last row")
    for k in orows:
        if k not in nrows:
            diffs.append(f"row {k!r} removed")
    for k in nrows:
        if k not in orows:
            diffs.append(f"row {k!r} added")
    shared_cols = [c for c in oh if c in nh]
    for k in orows:
        if k in nrows:
            for c in shared_cols:
                a, b = orows[k].get(c), nrows[k].get(c)
                if a != b:
                    diffs.append(f"row {k!r} col {c}: {a!r} -> {b!r}")
    if not diffs:
        # identical keyed view — the change is in row order or line shape
        n = min(len(old), len(new))
        i = next((j for j in range(n) if old[j] != new[j]), n)
        a = old[i] if i < len(old) else "<end of file>"
        b = new[i] if i < len(new) else "<end of write>"
        diffs.append(f"line {i + 1}: committed {a!r} vs new {b!r} "
                     "(keyed cells identical — row order or line count "
                     "changed)")
    shown = "\n  ".join(diffs[:limit])
    more = f"\n  … and {len(diffs) - limit} more" if len(diffs) > limit else ""
    if accept:
        print(f"gate: DRIFT ACCEPTED on {path} ({accept}): "
              f"{len(diffs)} differences\n  {shown}{more}")
        return "drift-accepted"
    raise SystemExit(
        f"gate: {path} is committed and this run does NOT reproduce it "
        f"({len(diffs)} differences):\n  {shown}{more}\n"
        "Unexplained drift — the inputs or the code changed since the "
        "baseline downstream work consumed. If the change is intended, "
        "rerun with --accept-drift \"<reason>\" to overwrite it named.")
