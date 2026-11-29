# Review charters — who verifies what, and with which model

A second opinion is not one undifferentiated pass. State the review charter
first — what job this reviewer is being asked to do — then pick the reviewer
and model for that job. A review that skips this step defaults to one generalist
pass, which does the construction-adjacent parts well and the recounting badly.

**Provenance.** Adapted 2026-08-16 from earlier analysis code by the same author (not distributed).
Two pieces are this repo's additions: rule 1 (reproduce before critiquing) and the
same-family fallback — both formalize review practice validated in the original
analysis. Examples re-grounded on this repo's own history; no dataset content of
the original analysis carried. Import record: PROVENANCE.tsv.

## The four charters

| charter | the job | assignment |
|---|---|---|
| construction | write or consolidate the surfaces a person decides from | the strongest construction tier available |
| mechanical verification | recount denominators and closures, recompute published numbers at their published rounding, walk links, structure, and every consumer of a changed value | a mid tier pinned for reliable bookkeeping (Opus today) — the job is care, not brilliance |
| adversarial refutation | overturn a plausible published claim | the strongest reasoning tier available; this is the hardest review job |
| family-independent audit | catch what every model of one family misses the same way | at least one reviewer from a different model family (the codex review path here) |

Tier and family solve different problems. A stronger same-family fan-out does
not substitute for the independent family, and a cross-family review does not
substitute for the mechanical recount.

Two of the charters are already live in this repo, unnamed until now. The
factor-vetting verifier (docs/factor_vetting.md — instructed to REFUTE, its
corrections final) is the adversarial-refutation charter. The mechanical
charter is why "quote those, not memory" exists: hand-typed band counts in
factor_vetting.md were wrong until recomputed from the committed TSVs, because
recounting is its own job and never happens as a side effect of reading.

## Four rules that bind every charter

1. **Reviewers reproduce before they critique.** A reviewer of work that
   extends or regenerates a committed artifact first rebuilds that artifact
   from its inputs and confirms the match (the same move
   `cartoagent_lite.baseline.gate_tsv` mechanizes for writers). A finding from a
   reviewer who could not reproduce the baseline is a finding about their
   setup, and a reviewer who has reproduced it critiques the real object
   instead of a guess about it.
2. **A verifier's finding is itself a claim.** Recompute it from the committed
   artifact before changing anything it touches. A plausible correction that
   is itself wrong is how a review round makes a document worse — the
   factor-vetting pipeline encodes the same rule as "verifier values final,
   disagreements escalate to a human, never silently resolved."
3. **Verify the runtime model, not the requested one.** A harness may fall
   back mid-run, and a reviewer's self-report is not evidence of the model
   that actually ran. Check transcript or usage metadata where the harness
   exposes it; where it does not, record that limit instead of claiming the
   pin.
4. **Verify against a reference pinned at production time, never against
   the current state of a file that intervening steps could have
   rewritten.** The original analysis shipped an artifact whose caption and
   embedded figure disagreed: the figure had been regenerated correctly,
   a later bulk restore silently reverted it (`aws s3 sync` copies on any
   size difference, regardless of which side is newer), and the pre-ship
   check compared the artifact against the current file on disk — the
   same stale copy — so two stale objects agreed and the check printed
   green under a "verified fresh" label it had not earned. Three
   consequences. A freshness claim compares against a hash captured at
   generation time (a producer-written sidecar, a log line, a value
   pinned in the same command). Any bulk restore into a working
   directory voids every freshness assumption there — rerun producers or
   re-verify stamps before consuming anything from it. And a check
   prints exactly what it compared, paths and hashes, so its output
   cannot claim more than it did.

## When the independent family is unavailable

Quota and access blocks happen. The fallback: replace the one cross-family
reviewer with at least three independent same-family reviewers, each bound by
rule 1 (reproduce the committed baselines before critiquing), their findings
pooled, deduplicated, and each verified under rule 2 before any edit. Record
the substitution wherever the review is reported: the fallback restores depth
and independence of attention, not family-independence, so blind spots the
whole family shares stay uncovered until a cross-family pass runs.
