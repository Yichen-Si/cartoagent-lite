# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). `run`, `export_pmtiles_args` and
#   `de_chisq_args` are moved from cartoagent/tools.py `run`, cartoagent/molecules.py `export_pmtiles` and
#   cartoagent/commands/markers.py `run_dechisq` (seqscope/cartoagent, Apache-2.0) at
#   c6a0d46de81908530b2244cc23dc1ce94d5c6cb2; the finder and the release download are new. See PROVENANCE.tsv.
"""punkst_run — find punkst, or download the punkst v0.1.3 Linux x86_64 release, and run it.

punkst reads the molecules of a deployed Dataset (`punkst export-pmtiles` over https, only the tiles a region
needs) and runs the marker test (`punkst de-chisq`). Standard library only.

Where the program comes from (`find`, in this order):
  1. the path given (an option of the script);
  2. $CARTOAGENT_LITE_PUNKST;
  3. <work>/punkst/bin/punkst, left by an earlier download into the working folder;
  4. `punkst` on PATH.
When none is there and the machine is Linux x86_64, `download` fetches the release's SHA256SUMS and the tarball of
this machine's CPU tier (`release_asset`) from github.com, checks the tarball against SHA256SUMS, unpacks it into
<work>/punkst/ and runs it once. Anywhere else the script stops with one sentence (`ensure`, PunkstError).

A failed punkst run raises PunkstError with the last lines punkst printed.
"""

import hashlib
import io
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request
from pathlib import Path

VERSION = "0.1.3"
RELEASE_URL = f"https://github.com/Yichen-Si/punkst/releases/download/v{VERSION}"
SUMS = "SHA256SUMS"
ENV = "CARTOAGENT_LITE_PUNKST"
TILE_SIZE = 500                    # --tile-size of every export (cartoagent's value)
# the x86-64 levels as the release's env-check script tests them (flags of /proc/cpuinfo)
V3_FLAGS = ("avx", "avx2", "bmi1", "bmi2", "f16c", "fma", "movbe")
V4_FLAGS = V3_FLAGS + ("avx512f", "avx512bw", "avx512cd", "avx512dq", "avx512vl")
SIGILL_CODES = (-4, 132)           # killed by SIGILL (returncode -4), or a shell's 128 + 4
DECHISQ = dict(min_fc=1.5, max_pval=1e-3, min_count=10, min_gene_total=100, neighbors=0)


class PunkstError(ValueError):
    """punkst cannot be had, or a punkst run failed; str(e) is the sentence."""


def _note(msg):
    print(msg, flush=True)


# ---------------------------------------------------------------- finding

def bundled(work):
    """<work>/punkst/bin/punkst (where `download` puts it)."""
    return Path(work) / "punkst" / "bin" / "punkst"


def _usable(path):
    return path is not None and os.path.isfile(path) and os.access(path, os.X_OK)


def find(given=None, work=None, env=None):
    """The punkst to use as a path string: `given`, then $CARTOAGENT_LITE_PUNKST, then <work>/punkst/bin/punkst,
    then `punkst` on PATH; None when there is none. A given path or $CARTOAGENT_LITE_PUNKST that is not an
    executable file is a PunkstError (it names the fix), not a reason to look further."""
    env = os.environ if env is None else env
    for value, what in ((given, "The punkst given"), (env.get(ENV), f"${ENV}")):
        if value:
            if not _usable(value):
                raise PunkstError(f"{what} ({value}) is not an executable file; give the path of the punkst "
                                  "program itself.")
            return str(value)
    if work is not None and _usable(bundled(work)):
        return str(bundled(work))
    return shutil.which("punkst")


def cpu_tier(cpuinfo_text):
    """'x86_64-v4', 'x86_64-v3' or 'x86_64' from the text of /proc/cpuinfo (the flags of its first `flags` line,
    tested as the release's env-check does); any doubt gives 'x86_64'."""
    flags = None
    for line in (cpuinfo_text or "").splitlines():
        key, sep, val = line.partition(":")
        if sep and key.strip() == "flags":
            flags = set(val.split())
            break
    if not flags or not ({"lzcnt", "abm"} & flags):
        return "x86_64"
    if all(f in flags for f in V4_FLAGS):
        return "x86_64-v4"
    if all(f in flags for f in V3_FLAGS):
        return "x86_64-v3"
    return "x86_64"


def asset_name(tier):
    """The release tarball of a tier (always a glibc 2.17 build: it runs on any newer glibc)."""
    suffix = {"x86_64": "", "x86_64-v3": "-v3", "x86_64-v4": "-v4"}[tier]
    return f"punkst-{VERSION}-linux-x86_64{suffix}-glibc2.17.tar.gz"


def system_words(system=None, machine=None):
    return f"{system or platform.system()} {machine or platform.machine()}".strip()


def is_linux_x86_64(system=None, machine=None):
    return (system or platform.system()) == "Linux" and (machine or platform.machine()).lower() in ("x86_64",
                                                                                                    "amd64")


def release_asset(system=None, machine=None, cpuinfo=None):
    """The tarball name for this machine, or None when the release has no build for it (only Linux x86_64 has
    one). The CPU tier comes from /proc/cpuinfo (`cpuinfo` text for tests)."""
    if not is_linux_x86_64(system, machine):
        return None
    if cpuinfo is None:
        try:
            cpuinfo = Path("/proc/cpuinfo").read_text(errors="replace")
        except OSError:
            cpuinfo = ""
    return asset_name(cpu_tier(cpuinfo))


# ---------------------------------------------------------------- downloading

def _get(url, opener=None, timeout=120):
    """Bytes of an anonymous GET (redirects followed); PunkstError naming the reason on failure."""
    req = urllib.request.Request(url, headers={"User-Agent": "cartoagent-lite"})
    try:
        r = (opener or urllib.request.urlopen)(req, timeout=timeout)
        try:
            return r.read()
        finally:
            if hasattr(r, "close"):
                r.close()
    except urllib.error.HTTPError as e:
        raise _DownloadFailed(f"HTTP {e.code} for {url}") from None
    except (urllib.error.URLError, OSError, ValueError) as e:
        raise _DownloadFailed(f"{getattr(e, 'reason', None) or e}") from None


class _DownloadFailed(Exception):
    pass


def parse_sums(text):
    """{file name: sha256} of a SHA256SUMS text (`<hex>  <name>` lines; a leading '*' on the name is dropped)."""
    out = {}
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) >= 2 and len(parts[0]) == 64:
            out[parts[-1].lstrip("*")] = parts[0].lower()
    return out


def check_sum(data, name, sums_text):
    """Raise PunkstError unless sha256(data) is what SHA256SUMS gives for `name`; returns the sum."""
    want = parse_sums(sums_text).get(name)
    got = hashlib.sha256(data).hexdigest()
    if want is None:
        raise PunkstError(f"The punkst release's {SUMS} names no {name}, so the download was not used.")
    if got != want:
        raise PunkstError(f"The downloaded {name} does not match the release's {SUMS} (sha256 {got[:12]}..., "
                          f"expected {want[:12]}...), so it was not used.")
    return got


def unpack(data, dest):
    """Unpack a release tarball (one top folder) into dest, without that top folder: dest/bin/punkst,
    dest/lib/... Refuses members that would land outside dest. Replaces an earlier dest."""
    dest = Path(dest)
    tmp = dest.with_name(dest.name + ".unpacking")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
        members = tf.getmembers()
        tops = {m.name.split("/", 1)[0] for m in members}
        if len(tops) != 1:
            raise PunkstError("The punkst tarball does not hold one folder, so it was not used.")
        top = tops.pop()
        for m in members:
            rel = m.name[len(top):].lstrip("/")
            if not rel:
                continue
            if rel.startswith("/") or ".." in Path(rel).parts or not (m.isfile() or m.isdir()):
                raise PunkstError(f"The punkst tarball holds an entry that is not a plain file ({m.name}), so it "
                                  "was not used.")
            target = tmp / rel
            if m.isdir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with tf.extractfile(m) as src, open(target, "wb") as out:
                shutil.copyfileobj(src, out)
            os.chmod(target, m.mode & 0o755 | 0o600)
    shutil.rmtree(dest, ignore_errors=True)
    tmp.rename(dest)
    return dest


def probe(binary):
    """(ok, returncode, text) of `punkst export-pmtiles --help`: the subcommand the scripts need."""
    try:
        r = subprocess.run([str(binary), "export-pmtiles", "--help"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError) as e:
        return False, None, str(e)
    return r.returncode == 0, r.returncode, (r.stdout or "") + (r.stderr or "")


def download(work, asset=None, opener=None, note=_note, runner=probe):
    """Fetch, check and unpack the punkst release into <work>/punkst/ and return the path of its punkst. When the
    unpacked program dies with an illegal instruction (a CPU tier this machine lacks), the plain build is fetched
    once instead. PunkstError when the download or the check fails."""
    asset = asset or release_asset()
    if asset is None:
        raise PunkstError(no_build_sentence())
    tried = []
    while True:
        note(f"downloading punkst v{VERSION} from github.com ({asset}); it is used only if it matches the "
             f"release's {SUMS}")
        try:
            sums = _get(f"{RELEASE_URL}/{SUMS}", opener).decode("utf-8", "replace")
            data = _get(f"{RELEASE_URL}/{asset}", opener)
        except _DownloadFailed as e:
            raise PunkstError(download_sentence(str(e))) from None
        sha = check_sum(data, asset, sums)
        dest = unpack(data, Path(work) / "punkst")
        binary = bundled(work)
        ok, code, text = runner(binary)
        tried.append(asset)
        if ok:
            note(f"punkst v{VERSION} ready: {binary} (sha256 {sha[:16]}... matches {SUMS})")
            return str(binary)
        plain = asset_name("x86_64")
        if code in SIGILL_CODES and plain not in tried:
            note(f"{asset} needs CPU instructions this machine lacks; taking the plain build")
            asset = plain
            continue
        shutil.rmtree(dest, ignore_errors=True)
        tail = " ".join(text.strip().splitlines()[-3:])[:300]
        raise PunkstError(f"The downloaded punkst ({asset}) does not run on this machine (exit {code}: {tail}). "
                          f"Install punkst and set {ENV} to it.")


def no_build_sentence(system=None, machine=None):
    return (f"Reading the molecules of a Dataset needs punkst, and none was found; this machine is "
            f"{system_words(system, machine)}, for which punkst v{VERSION} has no build. Install punkst and set "
            f"{ENV} to it, or run this in a Linux x86_64 session.")


def download_sentence(reason):
    return (f"Reading the molecules of a Dataset needs punkst, and none was found; the download from github.com "
            f"did not answer ({reason}); allow that host or set {ENV}.")


def ensure(work, given=None, note=_note, system=None, machine=None, downloader=None):
    """The punkst to use: `find`, else (Linux x86_64 only) `download` into <work>/punkst/, else PunkstError with
    the one sentence of the stop."""
    found = find(given, work)
    if found:
        return found
    if not is_linux_x86_64(system, machine):
        raise PunkstError(no_build_sentence(system, machine))
    return (downloader or download)(work, note=note)


# ---------------------------------------------------------------- running

def run(binary, args, log=None):
    """Run punkst with a list of arguments. Returns the CompletedProcess when it exits 0; otherwise PunkstError
    with the command and the last 15 lines punkst printed on stderr. log: a path that receives stdout and stderr."""
    cmd = [str(binary)] + [str(a) for a in args]
    try:
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except OSError as e:
        raise PunkstError(f"punkst could not be started ({cmd[0]}: {e}).") from None
    if log:
        Path(log).parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a", encoding="utf-8") as fh:
            fh.write("$ " + " ".join(cmd) + "\n" + (res.stdout or "") + (res.stderr or ""))
    if res.returncode != 0:
        tail = "\n".join((res.stderr or res.stdout or "").strip().splitlines()[-15:])
        raise PunkstError(f"punkst failed (exit {res.returncode}): {' '.join(cmd)}\n{tail}")
    return res


def export_pmtiles_args(src, out_prefix, roi_file=None, box=None):
    """The arguments of `punkst export-pmtiles` (no program name): the whole archive, the molecules inside an ROI
    file (--extract-region-geojson; a file with several ROIs is their union) or inside box = (xmin, ymin, xmax,
    ymax) µm. punkst writes <out_prefix>.tsv and <out_prefix>.index."""
    if roi_file is not None and box is not None:
        raise ValueError("export_pmtiles: give an ROI file or a box, not both")
    args = ["export-pmtiles", "--in", str(src), "--tile-size", TILE_SIZE, "--out", str(out_prefix)]
    if roi_file is not None:
        args += ["--extract-region-geojson", str(roi_file)]
    if box is not None:
        args += ["--xmin", box[0], "--ymin", box[1], "--xmax", box[2], "--ymax", box[3]]
    return args


def export_pmtiles(binary, src, out_prefix, roi_file=None, box=None, log=None):
    """`punkst export-pmtiles` of a point PMTiles (`src`: its https://<bucket>.s3.amazonaws.com/... link, an
    s3:// address or a local path) -> out_prefix (<out_prefix>.tsv, .index)."""
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    run(binary, export_pmtiles_args(src, out_prefix, roi_file, box), log=log)
    return str(out_prefix)


def de_chisq_args(counts, out_tsv, min_fc=1.5, max_pval=1e-3, min_count=10, min_gene_total=100, neighbors=0):
    """The arguments of `punkst de-chisq` one-against-the-rest on one count table (`Feature 0 .. n-1`)."""
    return ["de-chisq", "--input", str(counts), "--out", str(out_tsv), "--min-fc", min_fc, "--max-pval", max_pval,
            "--min-count", min_count, "--min-count-per-feature", min_gene_total, "--neighbor-k", neighbors]


def de_chisq(binary, counts, out_prefix, log=None):
    """`punkst de-chisq` on a count table with cartoagent's settings (DECHISQ) -> <out_prefix>.tsv (an empty file
    when no gene passed)."""
    out = f"{out_prefix}.tsv"
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    run(binary, de_chisq_args(counts, out, **DECHISQ), log=log)
    return out


def main(argv=None):
    """`python3 punkst_run.py [--work DIR] [--punkst PATH]`: print the punkst that would be used (downloading it
    on Linux x86_64 when there is none). Exit 0, or 2 with the one sentence."""
    import argparse
    p = argparse.ArgumentParser(prog="punkst_run.py", description="Find punkst, or download the punkst "
                                f"v{VERSION} Linux x86_64 release into the working folder, and print its path.")
    p.add_argument("--work", default="work", help="the working folder (default work)")
    p.add_argument("--punkst", help=f"the punkst program to use (default: ${ENV}, an earlier download, PATH)")
    args = p.parse_args(argv)
    try:
        print(ensure(args.work, args.punkst))
    except PunkstError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
