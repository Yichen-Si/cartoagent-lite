# Review-surface prose — rules for pages a human decides from

Scope: every surface the factor-verification loop puts in front of a person —
`scripts/factor_review_site.py` output (queue + cards), the served index, and
the prose of `data/factor_vetting/REPORT_*.md`. The goal is mechanical: a
reviewer meeting a term, a number, or a section should never have to leave the
page to understand it, and the page order should match the decision being made.

**Provenance.** Adapted 2026-08-15 from earlier analysis code by the same author (not distributed); the
rules were re-scoped for review pages, not copied, and the glossary pattern comes
from the same place. Import record: PROVENANCE.tsv.

## The two rules that outrank the rest (verbatim from the original)

1. **Keep the uncertainty.** A hedge, a stated confidence, a verifier's issue
   note, and a class disagreement are load-bearing content. Never drop one to
   make a page cleaner. A claim resting on unverified evidence says so in the
   same sentence.
2. **Never soften a verdict.** A NOISE call must still read NOISE after every
   redesign pass. Softening a negative verdict is the worst outcome of a
   revision — worse than clutter, worse than jargon.

## Page order carries the decision

The original rule is "order carries the report"; for a review card the reader is
making a decision, so the order is fixed by what the decision needs:

1. **The decision object first.** What is being ratified (the proposed alias
   and verdict), who last touched it (annotator vs verifier), and any recorded
   human decision — all visible without scrolling.
2. **Discriminating evidence second**, ranked by discriminative power. For
   factor vetting that ranking is doctrine (docs/factor_vetting.md):
   neighbourhood coherence first, container stability second, the
   territory-vs-lift contradiction test third.
3. **Context last, and labelled as context.** Mass and organ/class profile
   are empirically NOT verdict discriminators in this workflow. They may
   inform a rename; they must never sit in the lead position where a reader
   would treat them as evidence for real-vs-noise. This is the review-page
   analog of the original's "do not read a trend across a variable the report
   calls confounded".
4. A caveat sits before the conclusion it undercuts, not after.

## Define before first value

The original's D1, unchanged in spirit: every metric, gate, threshold and badge
is explained **where it first appears** — inline caption or adjacent sentence,
not a glossary page the reader must find. Two corollaries:

- Figures and tables get read first, so a code that appears in a figure
  (`RP` in an atlas panel title) is decoded in the caption next to it.
- An internal metric name is given once, in parentheses after its plain-language
  name — "cross-K stability (`xk_min`)" — and the plain name is used everywhere
  after that. The internal name stays discoverable because the TSVs use it.

A shared cheat-sheet block (the queue's verdict box) is allowed as
*reinforcement*, never as the only definition site.

## Sentence rules that apply to page text

Page text means captions, headings, explanation lines, and report prose — the
words this repo writes, not the words it quotes.

- **No invented terms.** If a phrase needs a definition and is not already
  said at the bench or in the workflow doc, delete it and say the thing.
- **Spell out every abbreviation at first use**; drop any used once. Dataset
  and model identifiers (`t18-f48`, factor numbers) are the reader's own
  vocabulary and cost nothing.
- **Put the action in a verb.** "Cross-replicate composition concordance is
  weak" → "the two runs did not produce the same cell types".
- **Every sentence has a subject the reader can point at** — never open on
  bare *this*, *that*, *it*, or *there is*.
- **Every recommendation names an action and an owner** ("flag it and ping
  the probe loop" beats "needs investigation").

The countable slice of these rules is machine-checked: `python3
scripts/prose_sweep.py <file.md>` counts bare openers (per sentence) and the
throat-clearing tokens from the cut-on-sight table, over running prose only —
fences, table rows and blockquotes are excluded as verbatim zones, and a file
where nothing was measured is refused rather than attested clean. A
`**Field:**` line is exempt as one line, so keep a field's value on its line;
a wrapped value is counted as prose. Run the sweep before asking for review
and record its ✓/✗ beside the page's provenance, never as a tally; it is
deliberately not wired as a hard gate, because a hard gate on a prose
heuristic teaches people to route around it. The original's report-scoped
numeric rules (sentence caps, quantity and contrastive budgets) are not in
this doc's adopted set; if a REPORT_f*.md revision adopts them alongside the
figure rules deferred below, extend the sweep then.

## The verbatim zone

Agent output shown on a page — the annotator/verifier evidence sentence, a
verifier's issue note, probe notes typed by the reviewer — is **evidence, not
prose**. Label it as quoted, attribute it (annotator / verifier / probe), and
never rewrite it to satisfy a rule above. The caption around it is yours; the
words inside are not.

## Cut on sight (the subset that recurs here)

| Pattern | Do instead |
|---|---|
| "Importantly", "Notably", "It is worth noting" | Delete; if it matters it earns its place |
| Analyst shorthand hiding a claim ("driven by", "conditioned on") | Name the cause |
| A heading that is a noun pile | Make the heading say what the section answers |
| Stacked hedges in one sentence | One claim, then one limit, separate sentences |
| An unexplained internal script/column name in page text | Say what it means; keep the internal name in parentheses once |

## Close corrected surfaces with a seam pass

Human review of the verdict TSVs and the errata loop both push corrections
into pages that were written as one piece. After the last content-moving
correction and before anyone decides from the page again, re-read ONLY the
sections a correction touched, as a single construction pass, and remove the
residue that local patches leave: a corrected value beside a stale
neighbour, a sentence still arguing the pre-correction claim, both the old
and the new paragraph, a cross-reference describing the old state.

Freeze the evidence while doing it. Against the pre-pass page, a
numeric-token diff must show zero GAINED numeric tokens; a numeric token may
disappear only when the same value survives in an adjacent table or in
evidence the page names. Keep every uncertainty, and — rule 2 above — never
soften a verdict while smoothing a seam. The pass repairs seams; it does not
license a rough first draft, and it never touches the verbatim zone.

## Deliberately not adopted (so the next sync does not re-litigate)

- The original's figure rules (F1–F4), reference-distribution rule (D2),
  upstream-QC citation rule (D3) and the ten-item conformance sweep are
  **report-scoped**. Adopt them when `REPORT_f*.md` is next revised, not for
  static card pages whose figures are single-purpose spatial maps.
- The five-abbreviation cap the original already rejected stays rejected.
- The glossary is a pattern, not a page: card captions satisfy define-first
  inline, so a standalone glossary page would duplicate them. Revisit only if
  a third surface (beyond queue + cards) starts repeating definitions.
