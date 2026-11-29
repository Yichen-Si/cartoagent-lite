---
name: tissue-domains
description: >
  Build the three-layer tissue-domain map of a punkst (FICTURE 2) slide headlessly: peel-and-refit
  beds as the coarse layer, thin-tier fine units below it, coarse families beside it, each fine unit
  and family kept only when its own pair is 'program supported' under presence rule v1 (the home check). One config per
  slide drives cartoagent_lite/tissue_domains.py through sections -> domain kit (three K=24 seed fits) ->
  peel (two draws, draw of record) -> coarse -> thin tier -> home check, with resume and SLURM
  templates. Multi-section slides are fitted slide-wide and judged per section. Trigger phrases:
  "tissue domains", "domain map", "peel and refit", "run the peel", "draw of record", "domain kit",
  "K=24 seed fits", "thin tier", "fine units", "fragment pools", "coarse families", "home check",
  "presence census", "run the tissue-domain pipeline on a new dataset", "port the domain map to
  this slide", "multi-section domains".
---

<!-- provenance: authored 2026-10-06 with cartoagent_lite/tissue_domains.py (tissue-domains port plan items 7-9); the rules are
     cartoagent_lite/kit.py, peel.py, thin_tier.py and home_check.py, ported from
     earlier analysis code by the same author (not distributed). Import record: PROVENANCE.tsv. Procedure and failure catalogue: runbooks/tissue_domains.md. -->

# Tissue domains

> **Paths.** `cartoagent_lite/`, `js/`, `scripts/`, `docs/`, `runbooks/` and `skills/` below are relative to the
> cartoagent-lite root: `${CLAUDE_PLUGIN_ROOT}` when this skill is loaded from the installed plugin, the
> repository root in a checkout. Run modules as `python3 "${CLAUDE_PLUGIN_ROOT}/cartoagent_lite/<module>.py"`;
> in a checkout, first `export CLAUDE_PLUGIN_ROOT="$(git rev-parse --show-toplevel)"`.

The procedure, the stage outputs, the sizing and every known failure are in `runbooks/tissue_domains.md`.
Read it before the first run on a new slide. This skill gives the contract, the order of operations and
the points where you stop for the user.

## Where this sits: names are built, not given

A fine factorization arrives with provisional program names only, guessed from top genes. This pipeline
is the localization and confirmation step of an iterative loop: guess a name from the genes, localize the
program (tissue region, large or small program domain, fragments or dispersed cells), confirm it with its
own specific genes and check it is not a background catch-all, revise the name in the project's alias
table, and repeat on the next section or dataset. Treat every alias you read as the current state of that
loop, not as ground truth, and report which names are still provisional.

**Two models.** Tissue regions come from the small-K peel (K=24 refits); they are mixtures, named by tissue
from their composition in the fine programs (`home/region_composition.tsv`). Large and small program
domains come from the fine model (high K, the annotated one); each is one program's territory, at or above
the area floor or below it. Regions and large program domains are not nested, and no domain is 100 % one program.

**Dataset profile.** Every gate number below (K = 24, Jaccard 0.70, the C1–C5 bars, the area floor 56,120 µm² /
≥ 20 hexagons, the gap-rule band [0.50, 0.999] with ≥ 20 domains, the descent rungs 1/2 and 1/4, A23 item 1's top 50,
the 100 µm / 1 mm² section split, the `presence_rule` default "3x", the A23 / A24 switch defaults) is the **pup's**
value of a key of the declared dataset profile the config names (`"profile": "pup_xenium5k"`; `data/profiles/<name>/`
`kit.json`, `peel.json`, `thin_tier.json`, `home_check.json`, `sections.json`, `tissue_domains.json`; key map and
provenance classes in `runbooks/tissue_domains.md` and `docs/profiles.md`). `mosta_stereoseq` declares the same values
as INHERITED (not validated on MOSTA) except `units_per_um` 2.0. A config with **no profile** refuses
(`ProfileRequired` naming `module.key`) for every value it does not state; a new dataset declares its own profile.

## The contract (what the map claims)

| Layer | What | Kept by |
|---|---|---|
| **Tissue regions** (peel beds `P<b>`; small-K peel) | Tissue classes stable across three K=24 seed fits (union Jaccard ≥ 0.70), peeled round by round with residue refits (Amendment 9: rim, merge, gate, kit-class veto); every in-tissue row ends in one bed, the last one RESIDUE | Seed stability, and two draws: the draw with the larger stable share is the draw of record; a bed that needed more than one attempt or returns < 0.70 in the other draw is draw-dependent |
| **Small program domains** (fine units `T<f>`; fine model) | Thin coherent structures under the coarse floor (sheaths, epithelia, vessel walls, fronts): per-program membership components passing C1–C4, ownership and both nulls | The home check: the unit's own pair (program f, bed T<f>) is 'program supported' (presence rule v1; config `presence_rule: "v1"`, GENUINE under the default pre-v1 `"3x"`) and f is not on the known-noise list |
| **Large program domains** (coarse domains as beds `L<f>`; fine model) | Every coarse domain at the area floor as its program's territory; **rescued** = a coarse family `CF<f>`, a program its peel bed's average hides (Amendment 18 §3) | The home check: own pair (f, L<f>) 'program supported' (rule v1; GENUINE under the pre-v1 `"3x"`), f not known noise |

The census scores every peel bed (P<b>), fine bed and family bed in one pass; the keep rule applies to
the two layers that have an own program. A fine unit or family that is not kept stays in the tables
with its verdict: never drop rows silently and never report a not-kept unit as a structure.

**Fragment pools are PROPOSALS only.** A program's sub-minimum fragments pooled over the slide
(`thin/fragment_pools.tsv`, `fragment_assignments.tsv.gz`) are reported apart, are never units, never
enter the home check and never count as a layer. Cross-section recurrence (`sections_with`,
`n_sections`) has no admission rule yet, and serial sections need registration before "the same place"
means anything.

**Sections: slide-wide fits, per-section judgements.** The seed fits, the kit's domains, cut value and
classes, the peel's fits, classes and stop rule are slide-wide. The kit's nearest-neighbour search for the
gap rule (Amendment 23 item 6), the peel's in-tissue cut, the thin tier's program means, permutation
strata, shift null and satellites, and the census references are per section. One section is the no-section path of every module, output for output.

**Amendment 23 switches** (config `a23`; FROZEN 2026-10-06). `specific` (item 1) is **on by default** for
new runs: GENUINE needs ≥ 1 core gene in the program's top 50 by β fold change in the rung-2 PASS band,
otherwise INCONCLUSIVE ("insufficient specific support"), never removal (pre-v1 rescue rule; not part of presence
rule v1, ruling pending). Set `"a23": {"specific": false}`
only for an identity run against Amendment 21 / 22 outputs (all three false = Amendment 22's thin tier and
verdicts). `enrichment_remainder` (item 2: enrichment and membership against the section minus the
candidate) and `molecules_report` (item 3, report-only `thin_units_extra.tsv` / `fragment_pools_extra.tsv`)
default off; turn them on only when the user asks. The defaults (item 1 on, item 2 off) are neither run the
amendment defines (switches off = Amendment 22; the frozen "A23 run" = items 1 and 2 on); dry-run warns, and
the defaults await the user's ruling. Say in every report which switches were on. Item 6 (the
kit's nearest neighbour within each section) is always on and is the old rule on one section.

## 0 · Before running

- Inputs per slide: the punkst prep (hex file, its `.json`, the hex build's own `feature.stats.tsv`), the
  fine program fit (`results.tsv` + `model.tsv`), the lattice pitch in µm and the coordinate units per µm.
  Known-noise / declared / controls lists are TSV files from the user's project, never constants.
- Write the config from `scripts/tissue_domains/example_config.json` and name the dataset's profile in it
  (`"profile": "pup_xenium5k"` for the P1 pup, `"mosta_stereoseq"` for MOSTA; a new dataset needs its own
  `data/profiles/<name>/` first: never borrow the pup's silently), then validate it:

```bash
python3 "${CLAUDE_PLUGIN_ROOT}"/cartoagent_lite/tissue_domains.py dry-run --config slide.json
```

  `DRY_RUN OK` is required. Read every WARNING to the user (a features count that differs from the meta, a
  floor area that differs from the kit's, Amendment 23 switches off their defaults).
- Run on compute nodes only (never on an HPC login node); raw data stays where the user's project keeps it.

## 1 · Seed fits

```bash
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="${CLAUDE_PLUGIN_ROOT}" scripts/tissue_domains/k24_fit.sbatch
```

Three array tasks write the config's seed results. Existing results are reused.

## 2 · Sections, kit and peel

```bash
for d in 1 2; do sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="${CLAUDE_PLUGIN_ROOT}",DRAW=$d scripts/tissue_domains/peel.sbatch; done
```

**Gate: sections.** Read `out/sections/sections.tsv` (count, area and µm extent per section) with the user.
If the grouping is wrong, stop. Build a section file with the `section-identification` skill and set
`sections` to it. Never tune `auto` to one slide.

**Gate: the kit cut.** `out/kit/kit_report.txt` `cut None` is NO-CLEAN-CUT, a frozen outcome. The run
stops before the peel. Report it with the gap lines from the log. When fewer than 20 domains reach the gap rule's
band, the kit first descends to 1/2, then 1/4 of the area floor (`floor_rung` in `kit_report.txt`); a descended kit
also stops before the peel: show the user `kit/class_sections.tsv` and `kit/class_seed_ari.tsv` and set
`descended_kit_proceed` only on their ruling (runbook, "Descended kits and batch-split classes"). Do not set a cut by hand or borrow
another dataset's. On a slide of several sections the kit searches each domain's nearest neighbour within its
own section (Amendment 23 item 6) and clusters the classes slide-wide; `kit_report.txt` `nn_sections` gives the
section count it used; an existing kit (config `kit`) without that line used the slide-wide rule, and dry-run
warns on a slide of several sections. If the cut still fails or the classes split by section, report it: that needs a ruling
from the user, not a workaround (runbook, "Sections and multi-section slides").

## 3 · Thin tier, then the home check

```bash
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="${CLAUDE_PLUGIN_ROOT}" scripts/tissue_domains/thin.sbatch
sbatch --export=ALL,CONFIG=slide.json,CARTOAGENT_LITE="${CLAUDE_PLUGIN_ROOT}" scripts/tissue_domains/census.sbatch
```

Each template sits at its measured size for the pup. Pass the per-dataset values the template header
lists on the `sbatch` line. Read `sacct` MaxRSS, Elapsed and TotalCPU after the first run of a new
dataset, and fold the values back into the submit lines of the user's project.

## 4b · Figures

After the home stage, draw the run: `python -m cartoagent_lite.tissue_domains figures --config cfg.json`. It writes
`figures/overview.png` (A tissue regions, B large program domains with rescued ones outlined red, C small
program domains, D composite; ids R / L / S numbered by area, legends with molecule shares) and
`figures/zooms.png` (up to four windows where the most distinct programs meet, picked automatically). Set
`figures.orient` so the section reads in its usual orientation, `figures.alias` for program names and
`figures.model_label` for the fine model. Open both images and look before reporting: check the
orientation, that the unassigned tissue (solid plum) is not most of the section, and that the zooms land on
real anatomy. Runbook, "Figures".

## 4 · Resume and changes

Finished stages skip only when their key is current and their outputs still match the manifest in
`STAGE.json`. A stage built from a different config, from an input whose content changed (even at the
same size) or on an upstream stage rebuilt since refuses to run (`stale`); one whose outputs were deleted,
truncated or rewritten refuses as `DAMAGED` (`damaged`); so does an UNFINISHED stage directory left by a
job that died under another config, and a peel draw of another config is never compared with a current
one. Do not delete any directory on your own: tell the user which stage is stale or damaged (`dry-run`
prints it, each peel draw separately). Remove it and everything after it only once they agree. `punkst`
and `threads` never rebuild anything, and moving the whole slide directory (config plus inputs, relative
paths) keeps every key.

## Report back

Use the plain names in anything a person reads (tissue region, tissue class, large and small program
domains, program supported, structure fragments, dispersed cells). The table and the naming rules
are in the runbook, "Names: how to call each layer in reports and figures". Say whether each program
name you quote is provisional (named from its gene list) or supported (localized; own pair 'program
supported' under rule v1). Report pair labels with the v1 words; echo = 'boundary-pattern candidate'.

State: sections (count, source); kit cut, floor, domains and classes; per draw the stable share; the
draw of record and the draw-dependent share; coarse domains; fine units admitted and kept by the home
check; coarse families kept; fragment pools reported and admitted, labelled as proposals, with their
kind (structure fragments / dispersed cells) and how many are borderline; the background-flagged programs
(`home/background_flags.tsv`, report only); the suggested composition of each tissue region
(`home/region_composition.tsv`) for the naming step; the figures (`figures/overview.png`, `figures/zooms.png`); the Amendment 23 switches; and the cartoagent-lite commit (`STAGE.json` `cartoagent_lite`). For a dataset with outputs
of record, also give the result of its identity gate (`scripts/equiv_*.py`, runbook "Identity gates"). Without that
gate the run is a port run, not a reproduction.
