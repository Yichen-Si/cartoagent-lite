<!-- provenance: authored 2026-08-10 (transform: author) from earlier analysis code by the same author (not distributed).
     The original is a concrete package (skeletal ROIs for a collaborator's re-processing
     offer); this distills its discipline into a general runbook. Dataset specifics and
     the drafted messages are not imported. -->

# Exporting ROIs / geometry to a collaborator

The point of an export package is that the person on the other end can compute on it
**without a clarifying round-trip** — and without silently getting the coordinate frame
wrong. Ship three things: the geometry files, a `MANIFEST.json`, and (separately, under
the user's name) a message. The discipline:

## 1. The MANIFEST declares the coordinate frame explicitly

The frame is the thing most likely to go wrong on the other end, so state it rather
than assume it — and make it checkable at a glance:

- `coordinate_frame`: units, the model/file the frame matches, and what it is **NOT**
  (e.g. "micrometre frame of the factor model; NOT EPSG:3857 — the viewer *displays*
  in 3857, but these files are not in it").
- Per-file **bboxes**, computed from the actual geometry at export time, so a frame
  mismatch is visible in one glance instead of discovered mid-analysis.
- Per file: feature count, what it is (one line), and how it was derived
  (hand-drawn vs data-driven, with the deriving parameters).
- Dataset / specimen / model identifiers, so the package is interpretable standalone.

## 2. Limitations stated up front, not buried

Everything you know that could mislead the recipient goes in a `known_limitations`
list in the MANIFEST (and repeated in the message), e.g.:

- classes that **merge** things the recipient may want separated, with measured
  composition — and which file to use instead for the narrow question;
- lists that are a **lower bound** by construction (say why);
- what the section/plane does **not** contain;
- resolution floors (structures below the segmentation's minimum size are invisible).

## 3. Rank what you want back, so a partial answer still helps

Number the asks in priority order and say what each one completes. A collaborator who
does only item 1 has still advanced the project; an unranked wish-list gets either
everything or nothing.

## 4. Name the failure modes you already paid for

Pass on your own failed attempts *with the mechanism*, so the recipient does not
re-fail them. The two from the original analysis, both general to tissue-subset LDA
re-fits:

1. **Tissue-only fits at full K are degenerate.** Too few documents → most topics go
   empty; empty slots are flat columns, so best-match cosine saturates at exactly
   1.0000 and the run *looks* perfect (effective K collapsed to 5–10 of 192 in all 8
   seeds). A tissue-only arm needs K reduced to the tissue's own complexity, or a
   readout that detects the degeneracy — otherwise it silently returns a meaningless
   perfect score.
2. **Tissue removal confounds mass with composition.** Removing a tissue changes both
   at once; without a **depth-matched random-subset control arm** of identical size the
   two cannot be separated. That control is what makes a leave-one-tissue-out result
   readable at all.

## 5. Build the package with a script that verifies, not asserts

Make the export regenerable by one stdlib-only script, and have it *check* its inputs
rather than trust them:

- assert every expected feature is actually found (a missing ROI title aborts the
  build, it does not ship a silently smaller package);
- assert derived maps are non-empty ("the log format changed" is an abort, not an
  empty list);
- compute bboxes and counts from the geometry being shipped, never copy them in;
- print a one-screen summary (counts, bboxes) for eyeball verification.

## 6. Sending is the user's act

Prepare the package and draft the message, but a collaboration opener goes out under
the user's name after their review. Mark drafts loudly as unsent, and keep a status
checklist (exported / verified / reviewed / sent) in the package README.
