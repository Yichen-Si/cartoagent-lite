# Define regions: the cartoagent-lite script

No install is needed: detection is one script run with `python3`. It needs the Python packages numpy, pandas and
matplotlib (when one is missing it stops and says so; install them with
`python3 -m pip install numpy pandas matplotlib`) and the program punkst, which reads the molecules (below). It
writes plain files into one results folder and keeps no record of how a result was made.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/regions.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/regions.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/regions.py" detect --help` lists every option.

## punkst

The script looks for punkst in this order:

1. `--punkst PATH`;
2. the variable `CARTOAGENT_PUNKST`;
3. an earlier download in the working folder (`<work>/punkst/bin/punkst`);
4. `punkst` on `PATH`;
5. when there is none, it downloads the punkst release build for this machine from github.com into
   `<work>/punkst/`, checks it against the release's `SHA256SUMS` and uses it only when it matches (the output
   says so);
6. when the release has no build for this machine, it stops with one sentence: install punkst and set
   `CARTOAGENT_PUNKST` to it.

The release of today has builds for Linux x86_64 with glibc 2.28 or newer only, so on a Mac or on Windows punkst
must be installed. For now that release is punkst v0.1.3-https1, punkst v0.1.3 with a fix for reading files over
https behind a proxy, until the punkst authors publish one with that fix; `CARTOAGENT_LITE_PUNKST_RELEASE` set to
the download address of another release's files uses that one instead. A punkst that lacks a sub-command the
script needs is refused with one sentence ("too old").

punkst reads the Dataset over https with the session's own settings: the certificate bundle in `SSL_CERT_FILE` (or
`CURL_CA_BUNDLE`) and the proxy in `HTTPS_PROXY`. Leave them as they are. When a read fails, the error shows
punkst's own lines, which name the cause (a certificate problem, a refused connection, a missing file).

## 1 · Choose the factors

```bash
python3 "$LITE/cartoagent_lite/regions.py" detect --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --factors-list
```

It prints one line per factor: the number, the name (and whether the names are drafts) and its top genes. Nothing
is read but the small tables.

## 2 · Detect

```bash
python3 "$LITE/cartoagent_lite/regions.py" detect --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --factors <K,K,K> --shape blob --name <name> --out-dir results/<what> --work work
```

It prints the `read <link>` lines of the small tables, the factors with their names, the punkst it uses, then
reads every molecule of the Sample once with punkst (the whole file is streamed: hundreds of MB, about a minute),
and prints how many candidates each filter dropped, every value used (naming those that are starting values), one
line per region and the files written.

The first run on a Dataset is rarely the last (step 3): give `--keep-molecules` so that the next run does not read
the molecules again, and delete `<work>/molecules` when the regions are settled (it is as large as the Sample).

| Option | Default | Meaning |
|---|---|---|
| `--dataset ADDRESS` | | the Catalog address: `s3://<bucket>/<path>[/catalog.yaml]` or its `https://<bucket>.s3.amazonaws.com/...` form |
| `--model ID` | | the model (layer) id as the Catalog writes it |
| `--factors K,K` | none: give it | the target factors (or `--marker-genes G,G`, with `--pick-min-share`) |
| `--shape blob\|circle` | `blob` | blob: irregular structures; circle: compact, round ones |
| `--sigma`, `--min-frac`, `--min-mass`, `--min-radius`, `--max-radius`, `--pad` | the shape's starting values | see `regions.md` |
| `--grid`, `--min-density` | 4, 0.05 | grid step (µm) and smoothed molecules per µm² |
| `--box XMIN,YMIN,XMAX,YMAX` | the whole Sample | look in this part only (µm); the box plus a margin is read; regions whose centre lies outside are dropped |
| `--name NAME` | `roi` | first part of the file names and of the region ids |
| `--out-dir DIR` | `results/regions` | the results folder |
| `--work DIR` | `work` | punkst, the molecule table and the count grid; keep it out of the results |
| `--punkst PATH` | see above | the punkst program |
| `--color HEX` | `#00FFAA` | outline colour written into the ROI files |
| `--keep-molecules` | off | keep the whole-Sample molecule table in `--work` so the next run does not read it again (it is large) |
| `--bookmark` | off | also write `<name>.bookmark.yaml`, the settings of a Bookmark file (step 4) |

`--catalog-dir DIR` reads the Dataset's small files from a local copy of its folder instead of the network (punkst
still reads the molecules over https).

## 3 · Look, tune, run again

Open `<out-dir>/<name>.overview.png`. Change one value at a time (`regions.md`, "Tune by looking") and run the
same command again; without `--keep-molecules` every run reads the molecules again. A run writes over the files of
an earlier run with the same `--name` and `--out-dir`, and removes the one-region files that run left over (the
region ids are numbered anew); give another `--name` to keep both.

## 4 · Explore them in CartoScope

With `--bookmark` the run writes `<name>.bookmark.yaml` beside the ROI files: the Catalog's default background, the
model's factor map, the ROI file and a view that fits the regions; its description says how the regions were
chosen. Write and check the Bookmark file with the skill `cartoscope-bookmark`:

```bash
python3 "$LITE/cartoagent_lite/bookmark_file.py" write results/<what>/<name>.bookmark.yaml
python3 "$LITE/cartoagent_lite/bookmark_file.py" check results/<what>/<name>.bookmark.json \
    --settings results/<what>/<name>.bookmark.yaml
```

The marker dot plot inside the regions: the skill `marker-dotplot`, with `--rois results/<what>/<name>.rois.geojson`.

## Files written

In `--out-dir`:

| File | What |
|---|---|
| `<name>.rois.geojson` | every region, one feature each (CartoScope GeoJSON, µm); to punkst this file is their union |
| `<name>.<name>_NN.geojson` | one CartoScope ROI file per region (the form an ROI upload takes; Catalog id and zoom written) |
| `<name>.rois.tsv` | one row per region: `roi_id kind cx cy radius area score n_molecules factors genes target_mass min_frac sigma` (`regions.md`) |
| `<name>.overview.png` | the review figure: the target factors in their colours over the dimmed factor map, the outlines and ids |
| `<name>.detect.txt` | the choices in words: factors, values (and which are starting values), what each filter dropped |
| `<name>.factors.tsv` | with `--marker-genes`: the vote of the genes |
| `<name>.bookmark.yaml` | with `--bookmark`: the Bookmark settings |

In `--work`: `punkst/` (a downloaded punkst), `molecules/` (the molecule table, deleted after the run unless
`--keep-molecules`), `<name>.grid.npz` (the count grid, small), `figure/` (the pictures under the outlines).

## When it stops

Exit 2 and one sentence after `error: `:

- **"Give the factors that make up the regions with --factors ..."**: choose them (step 1) and give them.
- **"Reading the molecules of a Dataset needs punkst, and none was found; ..."**: the sentence says why (no build
  for this machine, or the download did not answer) and what to do. Tell the user; do not work around it.
- **"The Dataset could not be read: ... did not answer (...)."**: check the address; if it is right, the session
  has no network access to the bucket's host (the sentence names it).
- **"Most molecules read from ... have no label of the model ..."**: punkst lost the label column on export for
  these tiles; try a box elsewhere and tell the user.
- **"punkst failed (exit N): ..."**: the command and punkst's last lines follow; run it once more, then report it.
- Any other sentence names the option to change.

## Limits

Detection only: boxes, circles, polygons, rings around a structure, ROIs drawn in CartoScope and fixed-size windows
are not made by this script (an ROI file drawn in CartoScope is used as it is). One Sample per Catalog. The blob
outline is traced on the grid with numpy; it can differ from cartoagent's by a few per cent of the area.
