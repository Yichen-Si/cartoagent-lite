<!-- provenance: authored 2026-10-27 for the generalizable-gates sweep (branch sweep/generalizable-gates).
     Governing documents: docs/generalizable_gates.md (the principle), docs/gate_audit_1027.tsv (the audited gates).
     User ruling for the sweep: "profile, not default". -->

# Declared dataset profiles

Every threshold, floor, fixed K, gene name / regex / list and dataset-specific constant that acts as a gate lives in a
**declared dataset profile**, with its provenance, not in module code. A profile describes one dataset (platform, panel,
lattice, condition); it is never a default for another. The mechanism is `cartoagent_lite/profiles.py` (stdlib only).

## Layout and fragment format

```
data/profiles/<name>/
  README.md            what dataset this is
  _meta.json           dataset, platform, panel, lattice_um
  <module>.json        one fragment per cartoagent-lite module (kit.json, peel.json, qc_checks.json, ...)
```

The module name is the fragment's file stem (a Python identifier), so each module group adds its own file without
editing a shared one. Files that do not end in `.json` are ignored. The merged profile is
`{module: {key: {"value", "provenance", "source"[, "note"]}}}`.

A fragment maps each key to one entry:

```json
{
  "_comment": "keys starting with _ are comments and are not loaded",
  "band_min": {
    "value": 20,
    "provenance": "INHERITED: original domain_kit default, set on the P1 pup at 18 um",
    "source": "cartoagent_lite/kit.py:176",
    "note": "optional free text"
  }
}
```

- `value`: any JSON value (number, string, list of genes, regex string, object).
- `provenance`: starts with one class word, case-insensitive, then optional free text. The classes are the "value
  source" vocabulary of `docs/generalizable_gates.md` plus PHYSICAL:
  `TUNED` (tuned on named data) / `NULL` (a data-internal null) / `DECLARED` (a dataset input) / `INHERITED` (a repo or
  original-analysis default, not calibrated) / `DRAFT` (set by an author, never tuned) / `RULING` (a user decision) /
  `CONVENTION` / `PHYSICAL` (a physical or engineering constraint). Say what it was tuned on or who ruled, where known.
- `source`: the file:line the value came from, or the document that states it.
- `note`: optional.

The loader refuses: a duplicate JSON key, a missing `value` / `provenance` / `source`, an empty provenance or source, a
provenance that does not start with a class word, any other entry field (a typo such as `vlaue` must not pass), a
fragment that is not a JSON object, and a fragment file name that is not an identifier.

## Reading a profile in a module

```python
from cartoagent_lite import profiles

prof = profiles.load(args.profile)                 # a name, a path, or None (the empty profile)
band_min = prof.get("kit", "band_min")             # required: raises ProfileRequired if not declared
tech = prof.get("qc_checks", "tech_genes", default=profiles.UNMEASURED)   # optional detector
if profiles.is_unmeasured(tech):
    status = "UNMEASURED"                          # the detector cannot run on this dataset: say so
else:
    ...
```

API (`cartoagent_lite/profiles.py`):

| call | returns |
|---|---|
| `load(name_or_path, base_dir=None)` | `Profile`. `None` or `"none"` -> `Profile.none()`; a `Profile` passes through |
| `load_dir(path, name=None)` | `Profile` from a directory |
| `from_config(cfg, config_path=None)` | the profile a config dict names under `"profile"`; absent -> `Profile.none()` |
| `add_cli_arg(parser)` | adds `--profile NAME|PATH` (default `None`) to an argparse parser |
| `available()` | profile names under `data/profiles/` |
| `Profile.get(module, key)` | the value (a deep copy); absent -> `ProfileRequired` |
| `Profile.get(module, key, default=UNMEASURED)` | the value, or `UNMEASURED` when absent. No other default is accepted (`TypeError`) |
| `Profile.provenance(module, key)` / `Profile.source(module, key)` | the strings; absent -> `ProfileRequired` |
| `Profile.entry(module, key)` | a copy of the full entry |
| `Profile.has(module, key)`, `.modules()`, `.keys(module)`, `.to_dict()`, `.name`, `.path` | introspection |
| `Profile.none()` | the empty profile |
| `UNMEASURED`, `is_unmeasured(x)` | the sentinel and its only test |
| `provenance_class(s)` | the class word of a provenance string, or `None` |
| `ProfileRequired` (a `LookupError`), `ProfileError` (a `ValueError`) | refusal / malformed profile |

Rules for module code:

1. **No literal default.** `get()` accepts `UNMEASURED` as its only default. Writing `prof.get("kit", "band_min", 20)` is
   refused, because it would put the pup's value back into the code with no provenance. A module that wants a fallback
   writes it explicitly after `is_unmeasured()`, where a reviewer sees it, and only when the fallback is not a dataset
   constant (for example "no extra mask" = an empty list is a statement the profile should make; prefer declaring it).
2. **Never catch `ProfileRequired` to fall back.** Let it reach the user: it names `module.key`, the profile, and the
   fragment file where the dataset would declare it.
3. **Read once, near the top of the run.** Read every key a run needs before any work, so a missing key refuses at
   once rather than after hours on the cluster.
4. **Values are copies.** Mutating a returned list does not change the profile.

## Exposing the profile

- **CLI:** `profiles.add_cli_arg(parser)` gives every command the same `--profile NAME|PATH`. A NAME is a directory under
  this repo's `data/profiles/`, resolved relative to the module file, never the current directory. A string containing
  a path separator, or starting with `.` or `~`, is a PATH (relative to the current directory on the command line).
  There is no environment-variable fallback: an environment variable that quietly selects a profile is a silent default.
- **Config JSON:** a run config names `"profile": "pup_xenium5k"` (a name) or `"profile": "./profiles/mine"` (a path).
  `profiles.from_config(cfg, config_path)` resolves a relative path against the **config file's directory**, so a config
  means the same thing from any working directory. A config without `"profile"` runs under `Profile.none()`.
- When both are given, the CLI flag wins; a module states this in its `--help`. Exception: `tree_route` refuses a
  `--profile` that differs from arm A's config `"profile"` (one run, one profile).

## Datasets without a profile: refusal and UNMEASURED

A dataset with no profile runs under `Profile.none()` and gets:

- **no gene lists**: every gene name, gene regex and panel assumption comes from the profile only;
- **UNMEASURED** wherever a detector needs genes or platform terms the profile does not declare. The output says
  `UNMEASURED` (in the column, the log line, the verdict), never "found none", "0" or "no specks". `UNMEASURED` raises on
  truth-testing, so `if not hits:` cannot turn it into a negative by accident;
- **an explicit refusal** (`ProfileRequired`) wherever a value is genuinely required to run (a floor, a band, K, a bar).

Unmeasured is not negative (`docs/generalizable_gates.md` rule 5): absent genes, measured zeros, insufficient counts,
empty null pools and non-significant results stay distinct in the output.

## Reporting what a gate removes

Where it is cheap, a gate reports its removal on the common original support (`docs/generalizable_gates.md` rule 7): a
count column or a log line naming the gate, the profile key it read, the value, and the provenance class, e.g.
`GATE kit.band_min=20 (INHERITED) removed 3 of 41 domains`. Log lines go to stderr and count columns go to a new file
(or a new log), never into an existing output file, so the byte-identity rule below holds.

## The byte-identity rule

The pup (`pup_xenium5k`, Xenium Prime 5K P1 pup) and MOSTA (`mosta_stereoseq`, Stereo-seq) profiles must reproduce
today's outputs **byte for byte**. Moving a value into a profile changes where it is stored, never what it is.

- Every value moved out of code goes into the profile of the dataset it was set on, verbatim, with provenance and the
  file:line it came from.
- Existing tests still pass when run under the profile that matches what they test. **Existing tests change only to
  name that profile explicitly, never to change an expected value.** A test whose expected value would have to change
  is a behaviour change and is reported, not edited.
- A gate is removed only when the code shows that another step already does exactly its job (rule 8: redundancy is
  shown, not assumed). No new threshold is introduced by this mechanism.

## Profiles in this repo

| name | dataset | platform | lattice |
|---|---|---|---|
| `pup_xenium5k` | 10x Xenium Prime FFPE Neonatal Mouse, P1 pup sagittal | Xenium Prime 5K, panel `xenium-prime-mouse-pup-ffpe-v2-20251221` | 18 um |
| `mosta_stereoseq` | MOSTA Stereo-seq mouse embryo sections (CNP0001543) | Stereo-seq, whole transcriptome, 0.5 um coordinate units | 18 um (36 units) |

`lattice_um` is the hexagon centre-to-centre pitch in um (punkst `--hex-grid-dist` converted to um).

Each profile holds one fragment per module (`ls data/profiles/<name>/`; the sweep of 2026-10-27/28 moved every gate of
`cartoagent_lite/` and `scripts/` into them). MOSTA declares the pup's values as INHERITED (not validated on MOSTA) except its
coordinate units (`thin_tier` / `home_check` / `stepview.units_per_um` 2.0, `axis_options.um_per_unit` 0.5), the
Stereo-seq section detector (`sections.detect_*`, TUNED there), the artefact reference gene and bars (`qc_checks`), and
the fit-harness exclude regex. It declares **no** `junction_call`, `factor_vet_driver` or `factor_probe` fragment and no
vetting catalog / partition paths (pup-only instruments): those runs refuse on MOSTA unless the values are passed.

**Orchestrators.** `cartoagent_lite.tissue_domains` reads `"profile"` from its config (`profiles.load`, relative to the config's
directory), takes every default the config leaves out from it (`k` = `kit.k_dom`, `floor_area_um2` = `peel.floor_hex18`
as an area, `sections_gap_um` / `sections_min_mm2` = `sections.hexagon_*`, `floor_descent` = `kit.floor_descent`,
`units_per_um` = `thin_tier.units_per_um`, the switches = `tissue_domains.json`) and passes it to every stage (sections,
kit, peel, coarse, thin, home). Each tissue_domains stage key folds in the profile **values** (not provenance) of the
fragments that stage reads (`tissue_domains.STAGE_PROFILE_MODULES`, `profile_values`): editing such a fragment stales those
stages on resume, and a config with no profile never shares the pup's keys. This moved every PR #36 key once (fix round 1,
2026-10-28). A stage (or tree) built before it stays current while the config's profile declares exactly the
pre-sweep constants (`data/pre_profile_values.json`, frozen from `pup_xenium5k` at 047898f; `units_per_um` aside, it reaches
the stages through the config): `tissue_domains.pre_profile_key`, `tree_route.pre_profile_tree_key` (user ruling 2026-10-28,
so finished MOSTA runs resume under `mosta_stereoseq`). Any other profile value rebuilds it, as before. `tree_route` takes `--profile`, applies it to a legacy arm A
config that names no profile, and refuses one that differs from arm A's config `"profile"`; its tree key folds in the
profile values the tree reads (`tree_route.profile_values`).

**Coordinate units.** `profiles.units_per_um(explicit, profile)` is the one resolver for kit, peel, sections, qc_checks and
tree_regions: a flag / argument wins, else the profile's `thin_tier.units_per_um` (the key tissue_domains already reads);
neither refuses. There is no 1.0 default (on MOSTA's 0.5 um coordinates it would double every length in um).

Tests: `tests/test_profiles.py` (`python3 tests/test_profiles.py`).
