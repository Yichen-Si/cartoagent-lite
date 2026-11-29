# Profile `mosta_stereoseq`

The declared dataset profile for **MOSTA Stereo-seq** mouse embryo sections (CNP0001543 / STDS0000058), bin1 GEM, whole
transcriptome, coordinates in 0.5 um units (500 nm DNB pitch), modelled on an 18 um hexagon lattice (36 coordinate
units) matched to the pup's.

The profile covers several MOSTA sections (E16.5_E1S3 and the other sections the cross-section studies use). Values that
differ per section (input paths, expected hexagon counts, section names) live in each run's config, not here.

Every value in this directory carries its provenance (`TUNED` / `NULL` / `DECLARED` / `INHERITED` / `DRAFT` / `RULING` /
`CONVENTION` / `PHYSICAL`, then free text) and a `source` (file:line or document). A value here is a statement about this
platform and these sections, not a default for any other dataset.

Layout: `_meta.json` (dataset, platform, panel, lattice_um) plus one `<module>.json` fragment per cartoagent-lite module, added
by that module's owner (for example `units_per_um` = 2.0 belongs in the fragment of the module that converts
coordinates). Format and conventions: `docs/profiles.md`.

Byte-identity rule: a MOSTA run under `--profile mosta_stereoseq` must reproduce the outputs cartoagent-lite produced before the
values moved here, byte for byte. The tests that exercise MOSTA behaviour name this profile explicitly; their expected
values do not change.
