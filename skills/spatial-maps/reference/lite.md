# Spatial maps: the cartoagent-lite script

No install is needed: a map is one script run with `python3`. It needs the Python packages numpy, pandas and
matplotlib (when one is missing it stops and says so; install them with
`python3 -m pip install numpy pandas matplotlib`) and the program punkst, which reads the molecules and draws
them (below). It writes plain files into one results folder and keeps no record of how a result was made.

`maps.py` draws two kinds of map: the factor map of one model, and a map of up to 4 genes, each for an ROI or a
box. `overlay.py` stacks several layers in one picture: images (DAPI, H&E), factors, genes, cell boundaries and ROI
outlines (section 4). What is not drawn yet is listed under *Not drawn yet*.

## Where the script is

Set `LITE` once to the cartoagent-lite folder, the one that holds `cartoagent_lite/maps.py`:

- cartoagent-lite as an installed plugin, or a checkout of it: two folders above this skill's folder
  (`<this skill's folder>/../..`);
- inside a cartoagent checkout: its `lite/` folder (`<this skill's folder>/../../lite`, or `$CARTOAGENT_HOME/lite`
  when the skill was copied into a Workspace). Use the checkout's `.venv/bin/python` in place of `python3`.

```bash
LITE=<that folder>
test -f "$LITE/cartoagent_lite/maps.py" || echo "LITE is not the cartoagent-lite folder"
```

`python3 "$LITE/cartoagent_lite/maps.py" factors --help` and `... genes --help` list every option.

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

The release of today, punkst v0.1.5, has builds for Linux x86_64 (glibc 2.17 or newer) and for macOS (arm64 and
x86_64); on Windows punkst must be installed. `CARTOAGENT_LITE_PUNKST_RELEASE` set to the download address of
another release's files uses
that one instead. A punkst that lacks a sub-command the script needs is refused with one sentence ("too old").

punkst reads the Dataset over https with the session's own settings: the certificate bundle in `SSL_CERT_FILE` (or
`CURL_CA_BUNDLE`) and the proxy in `HTTPS_PROXY`. Leave them as they are.

## 1 · Choose the factors

The factor table of a model (number, name, whether the names are drafts, top genes) is printed by the script of
the skill `define-regions`:

```bash
python3 "$LITE/cartoagent_lite/regions.py" detect --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --factors-list
```

## 2 · A factor map

```bash
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --roi <rois>.geojson --name <name> --out-dir results/maps --work work
python3 "$LITE/cartoagent_lite/maps.py" factors --dataset s3://<bucket>/<path>/catalog.yaml --model <model> \
    --box <X0,Y0,X1,Y1> --factors <K> --others '#404040' --name <name> --out-dir results/maps --work work
```

The first draws every factor in the Catalog's colours, one map per region of the ROI file. The second answers
"where is this factor": the chosen factor in its colour, every other factor in dark grey, black where there is no
molecule.

## 3 · A gene map

```bash
python3 "$LITE/cartoagent_lite/maps.py" genes --dataset s3://<bucket>/<path>/catalog.yaml --genes <G1,G2> \
    --roi <rois>.geojson --scale 2 --density-background --name <name> --out-dir results/maps --work work
```

Each gene has one colour (a fixed colour-blind-safe list, or `--colors`); `--density-background` draws every
molecule of the box in grey under them.

## 4 · Several layers in one picture

```bash
python3 "$LITE/cartoagent_lite/overlay.py" --dataset s3://<bucket>/<path>/catalog.yaml --box <X0,Y0,X1,Y1> \
    --layer dapi --layer factors:<model> --name <name> --out-dir results/maps --work work
```

`--layer` is given once per layer, the bottom layer first. The same command with other layers:

| Wanted | Layers |
|---|---|
| DAPI with factors | `--layer dapi --layer factors:<model>` |
| DAPI with a few factors in focus | `--layer dapi --layer factors:<model>,only=<K>+<K>` |
| DAPI with transcripts | `--layer dapi --layer genes:<GENE1>+<GENE2>` |
| DAPI with cell boundaries | `--layer dapi --layer cells` |
| cell boundaries with factors | `--layer factors:<model> --layer cells` |
| cell boundaries with transcripts | `--layer cells --layer genes:<GENE1>+<GENE2>` |
| three layers | `--layer dapi --layer cells --layer genes:<GENE1>+<GENE2>` |
| H&E with cell boundaries | `--layer hne --layer cells` |
| DAPI with hexagons | `--layer dapi --layer hexagons:<model>` |
| a few factors as hexagons, with cell boundaries | `--layer hexagons:<model>,only=<K>+<K> --layer cells` |
| cells filled by cluster | `--layer cells,fill=cluster` |
| cells filled by cluster, DAPI and transcripts | `--layer cells,fill=cluster --layer dapi --layer genes:<GENE1>+<GENE2>` |

A layer is a word, then settings after commas (no spaces). Quote a layer that holds `#` or `&`.

| Layer | What is drawn | Settings |
|---|---|---|
| an image name of the Catalog (`dapi`, `hne`, ...) | the image in the colours of its tiles; a stain is see-through, H&E is solid and must come first | `opacity=`, `brightness=`, `contrast=`, `hue=` (degrees), `variant=dark` or `light` (an image with two forms) |
| `factors:<model>` | the factors, drawn by punkst from the molecules | `only=<K>+<K>` (these keep their colours, all others get one muted colour), `colors=` (of the factors of `only=`, in order), `mute=`, `opacity=`, `pixel=` (µm of one factor pixel), `source=ready` (the Catalog's ready-made factor picture), `hide=<K>+<K>` (not drawn) |
| `hexagons:<model>` | the model's hexagons, each filled with the colour of its top factor; read in Python | `only=`, `colors=`, `mute=`, `opacity=`, `hide=` as for factors; `edge=on` or a colour draws a thin edge |
| `genes:<GENE1>+<GENE2>` | one dot per pixel that holds the gene, drawn from punkst's picture of each gene; any number of genes | `colors=`, `size=` (µm across), `opacity=` |
| `cells` | cell boundaries (`cells:<entry>` takes those of one entry of the Catalog) | `color=`, `width=` (pixels), `opacity=` |
| `cells,fill=cluster` | each cell filled with the colour of its cluster (the Catalog's cluster of each cell and its colour table) | `fill=cluster`, `only=<K>+<K>` (cluster numbers; all others get one muted colour), `colors=`, `mute=`, `opacity=`, `outline=on` or a colour (the boundaries on top), `width=` |
| `roi` | the outlines of the ROI file (`roi:<file>.geojson` of another file); added on top when an ROI file is given | `color=`, `width=`, `opacity=` |

A colour is a name (`white`, `yellow`) or a hex code; several are joined by `+`.

- **Auto mode** (`--auto on`, the default) chooses every value that was not set: opacity, line colour and width,
  dot size, the brightness of a dim stain, gene colours, and another colour for a factor whose colour is too close
  to a stain. `--auto off` uses fixed values, keeps the Catalog's colours and only writes a clash into the caption
  file. A setting given in a layer always wins.
- **Scale.** One pixel grid for the stack: the finest of 0.25, 0.5, 1, 2 ... µm per pixel that keeps the longer
  side at most 1600 pixels. punkst draws the factors at the Sample's own scale (1 µm for a typical Xenium Sample),
  and finer when the region is small. A pixel with molecules of two factors shows a mix of their colours.
- **punkst** is needed only for `factors` and `genes`. Images, hexagons, cells and `source=ready` are read in
  Python, so a stack of those runs where punkst cannot be had.
- punkst v0.1.5 or newer is needed. The Catalog's ready-made factor picture is drawn only with `source=ready`.

**The view of a Bookmark.** `--from` takes a Bookmark file (the JSON that CartoScope downloads or that
`bookmark_file.py write` makes) or a Bookmark settings file (YAML), and draws what CartoScope would show:

```bash
python3 "$LITE/cartoagent_lite/overlay.py" --from <name>.bookmark.json --name <name> --out-dir results/maps --work work
```

- The Dataset, the layers in CartoScope's order (bottom first, ROIs on top), their opacity, the factor names and
  colours, hidden factors, gene colours and the ROIs come from the file. A factor layer in HEX mode is drawn as
  hexagons, in a cell mode as filled cells or boundaries, otherwise by punkst from the molecules.
- The area is the view. A Bookmark holds a centre and a zoom, not the size of the window, so `--width` and `--height` give it
  (default 1600 by 1000 screen pixels). One screen pixel is 2π·6378137 / (512·2^zoom) µm. A settings file with a
  fitted view is fitted to that window.
- The picture has y up, as CartoScope shows it (other overlay pictures have y down).
- `--layer` adds layers on top; `--box` draws another area with the same layers.
- The caption file names the window that was taken and lists what the Bookmark holds and the picture does not
  show: rotation, flip, a gene group, a layer that is switched off.
- A wide view (more than 2 µm per screen pixel) uses the Catalog's ready-made factor picture and leaves gene
  layers out, since their molecules would be read for the whole area; the caption file says so. A smaller
  `--box` or `--layer genes:<gene>` draws the gene.

Files written in `--out-dir`:

| File | What |
|---|---|
| `<name>.overlay.figure.png` | the picture with its legend and a scale bar; no caption text. The picture to show |
| `<name>.overlay.caption.md` | the caption: the layers bottom to top, the scale, and what could mislead. Read it and give it with the figure |
| `<name>.overlay.png` | the stack alone, one pixel per grid cell, no marks |
| `<png>.json` | where it sits (as for a map) and every value that was chosen for each layer |
| `<name>.overlay.legend.tsv` | one row per legend entry: `image layer mark key name color` |

After drawing, open the figure, read the caption file, change one setting, and draw again.

## Options

These are the options of `maps.py`. `overlay.py` takes `--dataset`, `--roi`, `--box`, `--pad`, `--scale`,
`--scalebar`, `--no-scalebar`, `--name`, `--out-dir`, `--work`, `--punkst` and `--catalog-dir` with the same
meaning, and `--layer`, `--auto`, `--from`, `--width` and `--height` (section 4).

| Option | Default | Meaning |
|---|---|---|
| `--dataset ADDRESS` | | the Catalog address: `s3://<bucket>/<path>[/catalog.yaml]` or its `https://<bucket>.s3.amazonaws.com/...` form; a CartoStore Dataset id is looked up first |
| `--model ID` (factors) | | the model (layer) id as the Catalog writes it |
| `--genes G,G` (genes) | | the genes, at most 4 |
| `--roi FILE.geojson` | | an ROI file: one map per region (its box plus `--pad`), with the outline. May be given more than once |
| `--box X0,Y0,X1,Y1` | | a box in µm: one map; regions of `--roi` are then only outlined |
| `--pad UM` | 40 for `--roi`, 0 for `--box` | µm added around the region or the box |
| `--scale UM_PER_PX` | from the Sample's molecule density (1 for a typical Xenium Sample) | µm per pixel |
| `--factors K,K` (factors) | every factor | draw only these, each in its own colour |
| `--others COLOR` (factors) | black | with `--factors`: every other factor in this one colour |
| `--colors HEX,HEX` | the Catalog's colours (factors), a fixed list (genes) | colours of `--factors` or `--genes`, in order |
| `--color-table TSV` (factors) | the Catalog's colours | the factors' colours from a table (K and hex), for example one that gives a model the colours of the factors it matches in another model (skill `compare-models`) |
| `--top-only` (factors) | off | each molecule in the colour of its most probable factor only |
| `--density-background` (genes) | off | every molecule in grey under the genes |
| `--outline COLOR` | white | outline colour; `roi` takes each ROI's own colour. `--no-outline` leaves it out; `--outline-width PX` (2) |
| `--scalebar UM` | a round length of about a quarter of the image width | scale-bar length in µm; `--no-scalebar` leaves it out |
| `--name NAME` | `map` | first part of the file names |
| `--out-dir DIR` | `results/maps` | the results folder |
| `--work DIR` | `work` | punkst, the molecule tables and colour tables; keep it out of the results |
| `--punkst PATH` | see above | the punkst program |

`--catalog-dir DIR` reads the Dataset's small files from a local copy of its folder instead of the network (punkst
still reads the molecules over https).

## Files written

In `--out-dir`:

| File | What |
|---|---|
| `<name>.<model>.png`, `<name>.genes.png` | the map, with outline and scale bar (`<name>.<region>.<model>.png` when an ROI file holds several regions) |
| `<png>.json` | where the map sits: µm per pixel, bounds, size, and the map from µm to pixel |
| `<name>.factors.legend.tsv`, `<name>.genes.legend.tsv` | one row per label or gene: `image layer K name color` |
| `<name>.<model>.figure.png`, `<name>.genes.figure.png` | the map with µm axes, a title and the legend beside it: the picture to show |

In `--work`: `punkst/` (a downloaded punkst), `molecules/<Dataset>/box_.../` (the molecule table of each box; a
second map of the same box does not read it again), `maps/` (colour tables). Delete `<work>/molecules` when the
maps are settled.

On the figure of a whole factor map the legend lists the factors with the most molecules in the map first; the
legend table has every factor.

## The same map as cartoagent

The pixel grid, the outline, the scale bar and the punkst commands are the ones `cartoagent draw factors` and
`cartoagent draw genes` use. The same Dataset, box, `--pad` and `--scale` give the same image in both.

## When it stops

Exit 2 and one sentence after `error: `:

- **"Give the region to draw: --roi ... or --box ..."**: this script does not draw a whole Sample.
- **"... is a solid picture (its tiles have no transparency), so it can only be the first --layer."**: list H&E
  first.
- **"This Dataset has no image '...'; its images are: ..."**, **"This Dataset has no cell boundaries ..."**: say
  so to the user and offer the layers the Dataset has.
- **"... genes were given; a gene map shows at most 4 ..."**: draw several maps.
- **"Gene ... is not on the panel of this Dataset (did you mean ...?)"**: check the name with the user.
- **"Reading the molecules of a Dataset needs punkst, and none was found; ..."**: the sentence says why and what
  to do. Tell the user; do not work around it.
- **"The punkst at ... is too old: it has no ..."**: set `CARTOAGENT_PUNKST` to a newer punkst.
- **"The Dataset could not be read: ... did not answer (...)."**: check the address; if it is right, the session
  has no network access to the bucket's host.
- **"punkst failed (exit N): ..."**: the command and punkst's last lines follow; run it once more, then report it.
- Any other sentence names the option to change.

## Not drawn yet

These need the installed `cartoagent` command today. They are planned for this script in this order:

1. a whole Sample, the most frequent label of each pixel, and a map cut out by a polygon;
2. a map turned to match CartoScope (y up) or by an angle;
3. single molecules as points;
4. several maps as one panel;
5. hexagons, and cells filled by cluster.

Images of the tissue (DAPI, H&E) and cell boundaries are drawn as layers of one picture (section 4).

The live map with pan and zoom is for JupyterLab and stays with the installed command. One Sample per Catalog.
For an expansion assay the scale bar is in the Catalog's units, not corrected for the expansion.

## Punkst input and export recipes

Use the existing analysis command for a one-off molecule ROI. When planning
several supported scans with matching regions and models, or when the user
asks to save the ROI, run `python -m cartoagent_lite.cache_roi` first. Start
with three expected scans if local timings are unavailable. Use generic vector
export for embedding points or polygon geometry. See the
[Punkst recipes in the repository README](../../../README.md#punkst-input-and-export-recipes).
