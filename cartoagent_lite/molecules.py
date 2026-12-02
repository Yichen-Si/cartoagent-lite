# Provenance: authored for cartoagent-lite 2026-12-02 (a Python reader for machines on which punkst cannot run).
#   Transform: author. See PROVENANCE.tsv.
"""molecules — read the molecules of a region with punkst, or with Python when no working punkst can be had.

The scripts that only need the molecules of a small region (roi_annotate, conditional, composition, crosstab,
marker_shares, coloc, axis_profile, region_names) call two functions:

    binary = reader(work, given)             # the punkst to use, or None: read with Python
    export(binary, src, out_prefix, roi_file=... | box=...)      # writes <out_prefix>.tsv

`reader` looks for punkst as cartoagent_lite.punkst_run says (the path given, $CARTOAGENT_PUNKST, an earlier
download, PATH, a download of the release build) and checks it. It gives None, with one line that says why, when
none is found and none can be downloaded for this machine, or when the one found cannot be used (it does not run,
or it is older than the oldest release the scripts accept). A path given with --punkst that is not a program is a
stop, not a reason to read with Python. Inside cartoagent (punkst_run.ALLOW_DOWNLOAD is False) there is no Python
reading: the stop is the one cartoagent has always had.

With None, `export` writes the same table with cartoagent_lite.pmtiles_read.molecule_table: the same columns (in
another order) and the same molecules, cut by punkst's own rule for a region's outline. It is slower (about
25,000 molecules a second), so it is for regions, not for a whole Dataset. Scripts that need
punkst to draw a map or to run a test (maps, overlay, regions, region_de, sample_de, dotplot --rois) stop without
punkst, as before.
"""

from pathlib import Path

from cartoagent_lite import punkst_run as pr

SLOWER = "Reading the molecules with Python, which is slower than punkst"


class MoleculesError(pr.PunkstError):
    """The Python reader could not read or write; str(e) is the sentence."""


def _print(msg):
    print(msg, flush=True)


def reader(work, given=None, subcommands=("export-pmtiles",), note=_print):
    """The punkst to read the molecules with (a path), or None when they are read with Python. One line through
    `note` says that Python is used and why. PunkstError: the path given (or a variable) is not a program; or,
    inside cartoagent, the stop that punkst is missing."""
    found = pr.find(given, work)                 # a wrong path given is a stop that names the fix
    try:
        return pr.require(found or pr.ensure(work, given, note=note), tuple(subcommands))
    except pr.PunkstError as e:
        if not pr.ALLOW_DOWNLOAD:
            raise
        note(f"{SLOWER}: {why(e)}")
        return None


def why(error):
    """The reason of the one line: punkst_run's stop sentence, without its first words when it starts with them."""
    text = " ".join(str(error).split())
    start = pr._NEEDS + "; "
    if text.startswith(start):
        text = "no punkst was found, and " + text[len(start):]
    return text if text.endswith(".") else text + "."


def export(binary, src, out_prefix, roi_file=None, box=None, log=None, zoom=None, coord_digits=None,
           prob_digits=None):
    """Write the molecules of the point PMTiles `src` inside an ROI file (regions without holes; several are
    their union) or a box (xmin, ymin, xmax, ymax in µm) to <out_prefix>.tsv. binary: the punkst to run
    (punkst_run.export_pmtiles), or None to read with Python. Returns str(out_prefix)."""
    if binary:
        return pr.export_pmtiles(binary, src, out_prefix, roi_file=roi_file, box=box, log=log, zoom=zoom,
                                 coord_digits=coord_digits, prob_digits=prob_digits)
    if roi_file is not None and box is not None:
        raise ValueError("export: give an ROI file or a box, not both")
    try:
        from cartoagent_lite import pmtiles_read
    except ImportError as e:
        raise MoleculesError(f"Reading the molecules with Python needs the package numpy ({e}).") from None
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    try:
        res = pmtiles_read.molecule_table(src, f"{out_prefix}.tsv", roi_file=roi_file, zoom=zoom,
                                          boxes=None if box is None else [box])
    except pmtiles_read.TilesError as e:
        raise MoleculesError(str(e)) from None
    if log:
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a", encoding="utf-8") as fh:
            fh.write(f"# Python reader: {res['rows']} molecules of {src} from {res['tiles']} tiles at zoom "
                     f"{res['zoom']} -> {out_prefix}.tsv\n")
    return str(out_prefix)
