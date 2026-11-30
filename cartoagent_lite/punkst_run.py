# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). `run`, `export_pmtiles_args` and
#   `de_chisq_args` are moved from cartoagent/tools.py `run`, cartoagent/molecules.py `export_pmtiles` and
#   cartoagent/commands/markers.py `run_dechisq` (seqscope/cartoagent, Apache-2.0) at
#   c6a0d46de81908530b2244cc23dc1ce94d5c6cb2; the finder and the release download are new. See PROVENANCE.tsv.
"""punkst_run — find punkst, or download a punkst Linux x86_64 release (RELEASE_URL), and run it.

punkst reads the molecules of a deployed Dataset (`punkst export-pmtiles` over https, only the tiles a region
needs) and runs the marker test (`punkst de-chisq`). Standard library only.

Where the program comes from (`find`, in this order):
  1. the path given (an option of the script);
  2. $CARTOAGENT_LITE_PUNKST;
  3. <work>/punkst/bin/punkst, left by an earlier download into the working folder;
  4. `punkst` on PATH.
When none is there and the machine is Linux x86_64 with glibc, `download` fetches the release's SHA256SUMS, picks the
build of this machine's CPU tier (`release_tier`) and glibc (`pick_asset`), fetches it, checks it against SHA256SUMS,
unpacks it into <work>/punkst/ and runs it once. Anywhere else the script stops with one sentence (`ensure`,
PunkstError).

punkst runs with this process's environment unchanged, so the certificate bundle (SSL_CERT_FILE, CURL_CA_BUNDLE)
and the proxy (HTTPS_PROXY, NO_PROXY) of the session reach its own https reads. A failed punkst run raises
PunkstError with the last lines punkst printed.
"""

import hashlib
import io
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# The punkst release downloaded when no punkst is found: the web folder that holds its files.
# INTERIM: punkst v0.1.3 rebuilt from a fork with the https fix (punkst reads SSL_CERT_FILE / CURL_CA_BUNDLE and
# says why a remote read failed), until the punkst authors publish a release with that fix
# (https://github.com/Yichen-Si/punkst/releases). Switching back is a change of this one line, and
# $CARTOAGENT_LITE_PUNKST_RELEASE (RELEASE_ENV) overrides it without a code change. The version and the oldest
# glibc of each build come from the file names in the release's SHA256SUMS
# (punkst-<version>-linux-<tier>-glibc<min>.tar.gz, as punkst's script/package_linux_release.sh names them), so
# they need no setting of their own.
RELEASE_URL = "https://github.com/hyunminkang/punkst/releases/download/v0.1.3-https1"
RELEASE_ENV = "CARTOAGENT_LITE_PUNKST_RELEASE"
SUMS = "SHA256SUMS"
ENV = "CARTOAGENT_LITE_PUNKST"
TILE_SIZE = 500                    # --tile-size of every export (cartoagent's value)
TIERS = ("x86_64", "x86_64-v3", "x86_64-v4")
ASSET = re.compile(r"punkst-(?P<version>.+)-linux-(?P<tier>x86_64(?:-v[34])?)-glibc(?P<glibc>\d+(?:\.\d+)+)"
                   r"\.tar\.gz")
# the x86-64 levels as the release's env-check script tests them (flags of /proc/cpuinfo)
V3_FLAGS = ("avx", "avx2", "bmi1", "bmi2", "f16c", "fma", "movbe")
V4_FLAGS = V3_FLAGS + ("avx512f", "avx512bw", "avx512cd", "avx512dq", "avx512vl")
SIGILL_CODES = (-4, 132)           # killed by SIGILL (returncode -4), or a shell's 128 + 4
REMOTE = ("http://", "https://", "s3://")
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


def system_words(system=None, machine=None):
    return f"{system or platform.system()} {machine or platform.machine()}".strip()


def is_linux_x86_64(system=None, machine=None):
    return (system or platform.system()) == "Linux" and (machine or platform.machine()).lower() in ("x86_64",
                                                                                                    "amd64")


def release_tier(system=None, machine=None, cpuinfo=None):
    """The CPU tier of the build to download for this machine, or None when the release has no build for it (only
    Linux x86_64 has one). The tier comes from /proc/cpuinfo (`cpuinfo` text for tests)."""
    if not is_linux_x86_64(system, machine):
        return None
    if cpuinfo is None:
        try:
            cpuinfo = Path("/proc/cpuinfo").read_text(errors="replace")
        except OSError:
            cpuinfo = ""
    return cpu_tier(cpuinfo)


def _version(text):
    """(2, 28) of '2.28' (a tuple is returned as it is)."""
    if isinstance(text, tuple):
        return text
    return tuple(int(p) for p in str(text).split("."))


def _dotted(version):
    return ".".join(str(p) for p in version)


def parse_glibc(text):
    """(major, minor) of a glibc version text ('glibc 2.35'), or None when the text names no glibc."""
    m = re.search(r"glibc[\s-]*(\d+)\.(\d+)", text or "", re.IGNORECASE)
    return (int(m.group(1)), int(m.group(2))) if m else None


def glibc_version():
    """This machine's glibc as (major, minor), or None when it has none (macOS, Alpine's musl) or it cannot be
    read."""
    try:
        text = os.confstr("CS_GNU_LIBC_VERSION")          # 'glibc 2.35'
    except (AttributeError, ValueError, OSError):
        text = None
    if not text:
        try:
            lib, ver = platform.libc_ver()
        except OSError:
            lib, ver = "", ""
        text = f"{lib} {ver}" if lib == "glibc" else ""
    return parse_glibc(text)


# ---------------------------------------------------------------- the release

def release_url(env=None):
    """The web folder of the release: $CARTOAGENT_LITE_PUNKST_RELEASE, else RELEASE_URL."""
    env = os.environ if env is None else env
    return (env.get(RELEASE_ENV) or RELEASE_URL).strip().rstrip("/")


def release_tag(url=None):
    """The last part of the release folder (its tag, such as v0.1.3-https1), for messages."""
    return (url or release_url()).rsplit("/", 1)[-1]


def _host(url):
    return urllib.parse.urlsplit(url).hostname or url


def release_builds(sums_text):
    """[(tier, glibc as a tuple, version, file name)] of the Linux tarballs a SHA256SUMS text lists."""
    out = []
    for name in parse_sums(sums_text):
        m = ASSET.fullmatch(name)
        if m:
            out.append((m.group("tier"), _version(m.group("glibc")), m.group("version"), name))
    return out


def pick_asset(sums_text, tier, glibc, tag=None):
    """The tarball to download: the build of `tier` for the newest glibc not newer than this machine's (`glibc`,
    a tuple or '2.35'). PunkstError when the release lists no build of that tier, or only builds for a newer
    glibc."""
    tag = tag or release_tag()
    have = _version(glibc)
    builds = [b for b in release_builds(sums_text) if b[0] == tier]
    if not builds:
        raise PunkstError(f"The punkst release {tag} lists no Linux {tier} build in its {SUMS}, so nothing was "
                          f"downloaded; install punkst and set {ENV} to it.")
    versions = sorted({b[2] for b in builds})
    if len(versions) > 1:
        raise PunkstError(f"The {SUMS} of the punkst release {tag} lists builds of several versions "
                          f"({', '.join(versions)}), so nothing was downloaded; set {RELEASE_ENV} to the folder of "
                          f"one release.")
    fit = [b for b in builds if b[1] <= have]
    if not fit:
        raise PunkstError(glibc_sentence(min(b[1] for b in builds), have, tag))
    return max(fit, key=lambda b: b[1])[3]


# ---------------------------------------------------------------- downloading

class _DownloadFailed(Exception):
    def __init__(self, reason, kind):
        super().__init__(reason)
        self.kind = kind            # 'http' (the server answered with an error), 'certificate' or 'network'


def _get(url, opener=None, timeout=120):
    """Bytes of an anonymous GET (redirects followed); _DownloadFailed naming the reason on failure.

    urlopen takes the proxy from the environment (HTTPS_PROXY, NO_PROXY) and checks certificates against the
    bundle named by SSL_CERT_FILE (OpenSSL reads it) with nothing set here; CURL_CA_BUNDLE is for punkst only."""
    req = urllib.request.Request(url, headers={"User-Agent": "cartoagent-lite"})
    try:
        r = (opener or urllib.request.urlopen)(req, timeout=timeout)
        try:
            return r.read()
        finally:
            if hasattr(r, "close"):
                r.close()
    except urllib.error.HTTPError as e:
        raise _DownloadFailed(f"HTTP {e.code} for {url}", "http") from None
    except (urllib.error.URLError, OSError, ValueError) as e:
        reason = f"{getattr(e, 'reason', None) or e}"
        kind = "certificate" if "CERTIFICATE" in reason.upper() else "network"
        raise _DownloadFailed(reason, kind) from None


def parse_sums(text):
    """{file name: sha256} of a SHA256SUMS text (`<hex>  <name>` lines; a leading '*' and any folder in front of
    the name are dropped)."""
    out = {}
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) >= 2 and len(parts[0]) == 64:
            out[parts[-1].lstrip("*").rsplit("/", 1)[-1]] = parts[0].lower()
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


def _member_path(name):
    """A tar member name without leading './' parts."""
    while name.startswith("./"):
        name = name[2:]
    return "" if name == "." else name


def unpack(data, dest):
    """Unpack a release tarball into dest so that dest/bin/punkst is the program: the tarball holds one top folder
    with bin/punkst (the release layout; that folder is dropped) or bin/punkst at its root. What else it holds
    (lib/ with the bundled libraries, or none for a static build, bin/env-check, docs) is copied as it is. Refuses
    entries that are not plain files or folders, or would land outside dest. Replaces an earlier dest."""
    dest = Path(dest)
    tmp = dest.with_name(dest.name + ".unpacking")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    try:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
            members = tf.getmembers()
            names = [_member_path(m.name) for m in members]
            if "bin/punkst" in names:
                top = ""
            else:
                tops = {n.split("/", 1)[0] for n in names if n}
                top = tops.pop() if len(tops) == 1 else None
                if top is None or f"{top}/bin/punkst" not in names:
                    raise PunkstError("The punkst tarball holds no bin/punkst inside one folder, so it was not "
                                      "used.")
            for m, name in zip(members, names):
                rel = name[len(top):].lstrip("/") if top else name
                if not rel:
                    continue
                if name.startswith("/") or ".." in Path(rel).parts or not (m.isfile() or m.isdir()):
                    raise PunkstError(f"The punkst tarball holds an entry that is not a plain file ({m.name}), "
                                      "so it was not used.")
                target = tmp / rel
                if m.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with tf.extractfile(m) as src, open(target, "wb") as out:
                    shutil.copyfileobj(src, out)
                os.chmod(target, m.mode & 0o755 | 0o600)
        if not (tmp / "bin" / "punkst").is_file():
            raise PunkstError("The punkst tarball holds no bin/punkst file, so it was not used.")
    except (tarfile.TarError, EOFError, OSError) as e:
        shutil.rmtree(tmp, ignore_errors=True)
        raise PunkstError(f"The punkst tarball could not be unpacked ({e}), so it was not used.") from None
    except PunkstError:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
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


def download(work, tier=None, opener=None, note=_note, runner=probe, glibc=None, url=None):
    """Fetch, check and unpack the punkst release (`url`, default `release_url()`) into <work>/punkst/ and return
    the path of its punkst. The build is the one of this machine's CPU tier (`tier`, default `release_tier()`) and
    glibc (`glibc`, default `glibc_version()`). When the unpacked program dies with an illegal instruction (a CPU
    tier this machine lacks), the plain build is fetched once instead. PunkstError when this machine has no glibc
    or too old a one, or when the download or the check fails."""
    url = url or release_url()
    tag = release_tag(url)
    tier = tier or release_tier()
    if tier is None:
        raise PunkstError(no_build_sentence())
    have = glibc_version() if glibc is None else _version(glibc)
    if have is None:
        raise PunkstError(no_glibc_sentence(tag))
    try:
        sums = _get(f"{url}/{SUMS}", opener).decode("utf-8", "replace")
    except _DownloadFailed as e:
        raise PunkstError(download_sentence(e, url)) from None
    tried = []
    while True:
        asset = pick_asset(sums, tier, have, tag)
        note(f"downloading punkst {tag} from {_host(url)} ({asset}); it is used only if it matches the "
             f"release's {SUMS}")
        try:
            data = _get(f"{url}/{asset}", opener)
        except _DownloadFailed as e:
            raise PunkstError(download_sentence(e, url)) from None
        sha = check_sum(data, asset, sums)
        dest = unpack(data, Path(work) / "punkst")
        binary = bundled(work)
        ok, code, text = runner(binary)
        tried.append(tier)
        if ok:
            note(f"punkst {tag} ready: {binary} (sha256 {sha[:16]}... matches {SUMS})")
            return str(binary)
        if code in SIGILL_CODES and "x86_64" not in tried:
            note(f"{asset} needs CPU instructions this machine lacks; taking the plain build")
            tier = "x86_64"
            continue
        shutil.rmtree(dest, ignore_errors=True)
        tail = " ".join(text.strip().splitlines()[-3:])[:300]
        raise PunkstError(f"The downloaded punkst ({asset}) does not run on this machine (exit {code}: {tail}). "
                          f"Install punkst and set {ENV} to it.")


_NEEDS = "Reading the molecules of a Dataset needs punkst, and none was found"


def no_build_sentence(system=None, machine=None):
    return (f"{_NEEDS}; this machine is {system_words(system, machine)}, for which the punkst release "
            f"{release_tag()} has no build. Install punkst and set {ENV} to it, or run this in a Linux x86_64 "
            f"session.")


def no_glibc_sentence(tag=None):
    return (f"{_NEEDS}; the punkst release {tag or release_tag()} is built for Linux with glibc, and this machine's "
            f"glibc version could not be read (a Linux with another C library, such as Alpine, cannot run it). "
            f"Install punkst and set {ENV} to it.")


def glibc_sentence(need, have, tag=None):
    return (f"{_NEEDS}; the punkst release {tag or release_tag()} needs glibc {_dotted(need)} or newer, and this "
            f"machine has glibc {_dotted(have)}. Install punkst built for this machine and set {ENV} to it, or run "
            f"this in a session with a newer Linux.")


def download_sentence(failure, url=None):
    """The stop sentence of a failed download (`failure`: a _DownloadFailed, or a reason text)."""
    host = _host(url or release_url())
    kind = getattr(failure, "kind", "network")
    if kind == "certificate":
        return (f"{_NEEDS}; the download from {host} failed the certificate check ({failure}). Set SSL_CERT_FILE "
                f"to the certificate bundle this network uses, or set {ENV}.")
    if kind == "http":
        return (f"{_NEEDS}; the download from {host} failed ({failure}). Check ${RELEASE_ENV} if it is set, or "
                f"set {ENV}.")
    return (f"{_NEEDS}; the download from {host} did not answer ({failure}); allow that host or set {ENV}.")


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
    with the command and the last 15 lines punkst printed on stderr (on stdout when stderr is empty), followed,
    when punkst read a remote file, by what to check. log: a path that receives stdout and stderr.

    punkst gets this process's environment unchanged: the certificate bundle (SSL_CERT_FILE, CURL_CA_BUNDLE) and
    the proxy (HTTPS_PROXY, NO_PROXY) of the session are its own settings for https reads."""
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
        said = (res.stderr or "").strip() or (res.stdout or "").strip()
        tail = "\n".join(said.splitlines()[-15:])
        msg = f"punkst failed (exit {res.returncode}): {' '.join(cmd)}\n{tail}"
        if any(a.startswith(REMOTE) for a in cmd[1:]):
            msg += ("\nThe lines above are punkst's own message about reading the remote file. punkst reads it "
                    "over https with this session's settings: behind a proxy that uses its own certificate, set "
                    "SSL_CERT_FILE (or CURL_CA_BUNDLE) to that certificate bundle and HTTPS_PROXY to the proxy.")
            if "cannot open PMTiles source" in tail:
                msg += (" A punkst older than the release this script downloads says only \"cannot open PMTiles "
                        "source\", without the cause.")
        raise PunkstError(msg)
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
    p = argparse.ArgumentParser(prog="punkst_run.py", description="Find punkst, or download the punkst Linux "
                                f"x86_64 release ({release_url()}; ${RELEASE_ENV} sets another) into the working "
                                "folder, and print its path.")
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
