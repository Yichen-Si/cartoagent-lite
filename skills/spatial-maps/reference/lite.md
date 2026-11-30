# Spatial maps: the cartoagent-lite script

No install is needed: a map is one script run with `python3`. It needs the Python packages numpy, pandas and
matplotlib (when one is missing it stops and says so; install them with
`python3 -m pip install numpy pandas matplotlib`) and the program punkst, which reads the molecules and draws
them (below). It writes plain files into one results folder and keeps no record of how a result was made.

The script draws two kinds of map today: the factor map of one model, and a map of up to 4 genes, each for an ROI
or a box. What it does not draw yet is listed under *Not drawn yet*.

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

The release of today has builds for Linux x86_64 with glibc 2.28 or newer only, so on a Mac or on Windows punkst
must be installed. For now that release is punkst v0.1.3-https1, punkst v0.1.3 with a fix for reading files over
https behind a proxy; `CARTOAGENT_LITE_PUNKST_RELEASE` set to the download address of another release's files uses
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

## Options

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
4. images of the tissue (DAPI, H&E);
5. several maps as one panel;
6. hexagons, cell outlines and cell clusters.

The live map with pan and zoom is for JupyterLab and stays with the installed command. One Sample per Catalog.
For an expansion assay the scale bar is in the Catalog's units, not corrected for the expansion.
