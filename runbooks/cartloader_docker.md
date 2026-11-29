<!-- provenance: adapted 2026-08-10 from earlier analysis code by the same author (not distributed).
     Full content kept, ALL caveats preserved; dataset-specific invocation values (section id,
     t18_f192 model, test.cartoscope.app instance note) moved to the "Worked example (Xenium P1
     pup)" appendix and the general invocation template parameterized; companion-doc links
     re-pointed to runbooks/punkst_deploy_cartoscope.md; one [importer's note] cross-reference
     added (the --skip images caveat, which lives in the multispecies runbook). -->

# Cartloader Docker pipeline (`hyunminkang/cartloader:20260620a`)

**Source**: Docker Hub `hyunminkang/cartloader`; upstream code `seqscope/cartloader`;
punkst by Yichen Si.
**Status**: Image existence + tag list verified against Docker Hub (2026-07). Flag /
feature presence in `20260620a` is **expected from the build date but not yet
run-verified here** — confirm with the checks below before relying on it. Treat the
upstream repo and canonical docs as authoritative for exact flag names.

## What this is

The Docker-packaged Cartloader pipeline turns raw spatial output (SGE transcripts +
FICTURE2 factor models) into a CartoScope-servable catalog (`catalog.yaml` + pmtiles).

It is the **full-build companion** to
[`punkst_deploy_cartoscope.md`](punkst_deploy_cartoscope.md):

| | `punkst deploy-cartoscope` | Cartloader docker (this doc) |
|---|---|---|
| Packages | punkst-generated data only | full bundle |
| Histology (`dapi.pmtiles`) | **no** (defers to Cartloader) | **yes**, if you supply an image |
| Iteration speed | fast, lightweight | heavier |
| Reproducibility | env-dependent | docker-tag-pinned |

Use `deploy-cartoscope` for quick punkst-only inspection; use this runbook when you
need histology or a tag-pinned reproducible build. The image is Hyun Min Kang's
(`hyunminkang`) — the same upstream the original analysis already coordinates with — so
pinning the docker tag is what makes a run reproducible.

## The image

```bash
docker pull hyunminkang/cartloader:20260620a    # also tagged :latest, built 2026-06-20
```

Docker Hub tags (2026-07): `20260320a`, `20260326b`, `20260620a` (= `latest`). The
original analysis's existing notes reference **`20260326b`**; `20260620a` is the newer
build to move to.

The image entrypoint is `cartloader`, not a shell. To run any other tool (spatula,
python, make) inside it, override the entrypoint:

```bash
docker run --rm --entrypoint bash -v $OUTDIR:/out hyunminkang/cartloader:20260620a -c '...'
```

Files the container writes into a bind mount are owned by `root` — host-side cleanup
needs `sudo`.

## What changed since `20260326b` (the tag the original analysis references)

`20260620a` was built 2026-06-20, after both upstream fix cutoffs, so it is **expected**
to carry the first two rows below and to retain the "Single-cell projection" feature the
original analysis is tracking. You cannot tell from the tag alone — **verify before relying**:

| Change | What it gives you | How to verify |
|---|---|---|
| `--use-ficture2-direct-pmtiles` (upstream PR #37, merged 2026-03-30) | Emits `genes_all.pmtiles` / `genes_bin*.pmtiles` / `genes_bin_counts.json` directly via pmpoint/MLT, skipping the per-model tippecanoe UMAP step that dominates wall time. | `docker run --rm --entrypoint cartloader hyunminkang/cartloader:20260620a run_cartload2 --help \| grep -- --use-ficture2-direct-pmtiles` |
| `split_molecule_counts` chunked reading (upstream PR #33) | Large sections no longer load the whole molecules file into RAM → removes the OOM on the gene-bin step. | Watch RSS on a full-section gene-bin step, or diff the packaged script against upstream `seqscope/cartloader`. |
| "Single-cell projection" / `init_model_from_pseudobulk` | Seed factors from external scRNA pseudobulk. Present in `20260326b`. | `docker run --rm --entrypoint cartloader hyunminkang/cartloader:20260620a --help` for the seeded-init subcommand; coordinate with Kang/Yichen on whether behavior changed. |

> A `20260327a` tag is referenced loosely in some planning notes as "the fix image" — it
> was **never published**. The only newer tag on Docker Hub is `20260620a`.

## Pipeline shape

```
SGE transcripts ──► sge_convert ──► tiled TSV
                                     │
                    FICTURE2 LDA ────┤  (train, or seed via init_model_from_pseudobulk)
                                     │
                 per-model decode ───┤  (pixel / feature_pixel / single_molecule)
                                     │
                         run_cartload2 ──► catalog.yaml + ~60 pmtiles
                                     │      (+ histology layers if an image is provided)
                                     ▼
                          serve over HTTP ──► CartoScope
```

FICTURE2 training/decoding can be done with punkst directly (the original analysis's usual
path) or inside the image; `run_cartload2` is the packaging step that produces the
CartoScope catalog.

## Invocation

Template — fill in paths; run on a cluster, or locally on a cropped region. Flag names
may have shifted in `20260620a`; confirm with `run_cartload2 --help` before a real run.

```bash
IMAGE=hyunminkang/cartloader:20260620a
OUTDIR=/path/to/outputs/<project>           # bind-mounted at /out
SECTION=<your-section-id>                   # your --id

docker run --rm -v "$OUTDIR":/out "$IMAGE" \
  run_cartload2 \
    --out-dir /out/cartl/$SECTION \
    --fic-dir /out/cartl/$SECTION \
    --in-fic-params fic_params.json \
    --id $SECTION \
    --n-jobs N --threads T \
    --out-catalog catalog.yaml \
    --out-fic-assets ficture_assets.json \
    --makefn run_cartload2.mk
```

- `--n-jobs` feeds the generated makefile's `make -j`; `--threads` feeds the per-tool
  steps. Keep `n-jobs × threads × outer-parallelism ≤ cores`.
- Never invoke the generated makefile with `make -t` — that marks targets done *without
  building them*.
- `fic_params.json` lists the trained model(s), their `model.tsv` / `cmap.tsv` / decode
  outputs, and the SGE inputs. See the upstream cartloader docs for the schema.
- pmtiles format is image-default (MLT/pmpoint, with tippecanoe for some layers unless
  `--use-ficture2-direct-pmtiles` is used). `deploy-cartoscope` uses MVT; CartoScope
  consumes both.

> [importer's note] A further cartloader caveat imported alongside this doc lives in
> [`multispecies_ficture.md`](multispecies_ficture.md) §7: **`--skip images` may be
> mandatory** — the image stage defaults to a `geotiff2pmtiles` binary that is not a
> declared submodule and has no public repository; the basemap is built separately with
> the gdal method, lifting the exact invocation from the generated Makefile. That
> caveat was recorded against a non-docker cartloader install; whether the docker image
> bundles `geotiff2pmtiles` has not been checked here.

## Output-completeness checklist

Before publishing a catalog from a `20260620a` run:

- **Every file `catalog.yaml` references exists and is non-empty.** Older builds could
  list `hex:` / `de:` / `info:` per model in the catalog while `run_cartload2` skipped
  building the per-model factor hex layer (it moved to a separate
  `run_hex2pmtiles_compact` step). Confirm `20260620a` builds them; if not, run that step
  and re-check. A bare pmtiles *count* will not catch a referenced-but-absent file.
- **`genes_bin_counts.json` is present** — CartoScope's Gene drawer reads it; if it is
  missing the drawer is empty even though the gene tiles render.
- **Per-model DE / factor-info TSVs exist** — the heatmap recipe bundles DE and
  factor-report generation, so a skipped heatmap (e.g. a many-cluster model tripping the
  R heatmap recycling crash) can silently drop them.
- **Histology** (`dapi.pmtiles`, etc.) is present if you supplied an image — this is the
  layer `deploy-cartoscope` cannot produce.

## Serving into CartoScope

```bash
cd "$OUTDIR"/cartl/$SECTION
npx http-server --cors          # or your own CORS server
```

Load `http://127.0.0.1:8080/catalog.yaml` in CartoScope (the port may vary).

## Sources of truth

- Upstream code — `seqscope/cartloader` (confirm PR #33 / #37 and current flag names).
- Image — Docker Hub `hyunminkang/cartloader` (Hyun Min Kang).
- punkst + `deploy-cartoscope` — <https://yichen-si.github.io/punkst/> (the lighter,
  punkst-only packaging path).
- Companion doc — [`punkst_deploy_cartoscope.md`](punkst_deploy_cartoscope.md).

---

## Worked example (Xenium P1 pup)

Dataset-specific values from the original analysis's invocation (P1 pup Xenium Prime
growth plate). Everything above this heading is dataset-free.

- Section id: `SECTION=p1-pup-growthplate`; `OUTDIR=/path/to/outputs/growth_plate`.
  Run on a SLURM cluster, or locally on a cropped region.
- `fic_params.json` lists `t18_f192` plus any other trained models.
- CartoScope instance: `test.cartoscope.app`.
