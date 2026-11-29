# Profile `pup_xenium5k`

The declared dataset profile for the **10x Xenium Prime FFPE Neonatal Mouse** dataset: a P1 pup sagittal section, Xenium
Prime 5K, panel `xenium-prime-mouse-pup-ffpe-v2-20251221` (a targeted panel), modelled on an 18 um hexagon lattice
(t18-f192). It is the dataset on which most of cartoagent-lite's former in-code defaults were set.

Every value in this directory carries its provenance (`TUNED` / `NULL` / `DECLARED` / `INHERITED` / `DRAFT` / `RULING` /
`CONVENTION` / `PHYSICAL`, then free text) and a `source` (file:line or document). A value here is a statement about this
dataset, not a default for any other: a dataset without its own profile gets refusals and UNMEASURED, never these values.

Layout: `_meta.json` (dataset, platform, panel, lattice_um) plus one `<module>.json` fragment per cartoagent-lite module, added
by that module's owner. Format and conventions: `docs/profiles.md`.

Byte-identity rule: a pup run under `--profile pup_xenium5k` must reproduce the outputs cartoagent-lite produced before the
values moved here, byte for byte. The tests that exercise pup behaviour name this profile explicitly; their expected
values do not change.
