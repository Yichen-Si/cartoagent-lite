# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). `run`, `export_pmtiles_args` and
#   `de_chisq_args` are moved from cartoagent/tools.py `run`, cartoagent/molecules.py `export_pmtiles` and
#   cartoagent/commands/markers.py `run_dechisq` (seqscope/cartoagent, Apache-2.0) at
#   c6a0d46de81908530b2244cc23dc1ce94d5c6cb2; the finder and the release download are new. See PROVENANCE.tsv.
"""punkst_run — find punkst, or download the punkst release build for this machine (RELEASE_URL), and run it.

punkst reads the molecules of a deployed Dataset (`punkst export-pmtiles` over https, only the tiles a region
needs), draws maps (`draw-pixel-factors`, `draw-pixel-features`) and runs the marker test (`punkst de-chisq`) and the
test of two regions within each factor (`punkst conditional-de-region-pixel`).
Standard library only.

Where the program comes from (`find`, in this order):
  1. the path given (an option of the script);
  2. $CARTOAGENT_PUNKST (the name cartoagent reads too); then the older name $CARTOAGENT_LITE_PUNKST;
  3. <work>/punkst/bin/punkst, left by an earlier download into the working folder (not one of another release:
     the release of today is then downloaded over it);
  4. `punkst` on PATH.
When none is there, `download` fetches the release's SHA256SUMS, picks the build it lists for this machine (system
and CPU from `machine_key`, on Linux also the CPU tier and glibc; `pick_asset`), fetches it, checks it against
SHA256SUMS, unpacks it into <work>/punkst/, runs it once and writes <work>/punkst/RELEASE.txt. A release that lists
no build for this machine stops the script with one sentence (PunkstError). The release of today (v0.1.5) has
builds for Linux x86_64 and for macOS (arm64 and x86_64); a release that gains Windows files
(punkst-<version>-windows-x86_64.zip) needs no change here.

ALLOW_DOWNLOAD: cartoagent sets it to False when it imports this module (cartoagent/lite.py), so no cartoagent
command ever downloads punkst, also when it calls a function of this package.

`require(binary, subcommands)` is the version check: punkst has no --version, so a script asks for the
sub-commands it needs, and reads a three-molecule file of its own with the punkst it found (`keeps_labels`): a punkst
older than v0.1.5 writes that file's label column empty, and the script stops with one sentence.

punkst runs with this process's environment unchanged, so the certificate bundle (SSL_CERT_FILE, CURL_CA_BUNDLE)
and the proxy (HTTPS_PROXY, NO_PROXY) of the session reach its own https reads. A failed punkst run raises
PunkstError with the last lines punkst printed.
"""

import base64
import hashlib
import io
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

# The punkst release downloaded when no punkst is found: the web folder that holds its files.
# punkst v0.1.5 (https://github.com/Yichen-Si/punkst/releases, 2026-12-02) is the oldest punkst the scripts accept
# (`require`, `keeps_labels`). v0.1.4 was the first
# release with the https fix (punkst reads SSL_CERT_FILE / CURL_CA_BUNDLE and says why a remote read failed) and with
# macOS builds. A newer release is a change of this one line, and $CARTOAGENT_LITE_PUNKST_RELEASE (RELEASE_ENV)
# overrides it without a code change.
# The version and the oldest
# glibc of each build come from the file names in the release's SHA256SUMS
# (punkst-<version>-linux-<tier>-glibc<min>.tar.gz, as punkst's script/package_linux_release.sh names them), so
# they need no setting of their own.
RELEASE_URL = "https://github.com/Yichen-Si/punkst/releases/download/v0.1.5"
RELEASE_ENV = "CARTOAGENT_LITE_PUNKST_RELEASE"
SUMS = "SHA256SUMS"
RELEASE_FILE = "RELEASE.txt"       # <work>/punkst/RELEASE.txt: which release, file and sha256 a download was
ENV = "CARTOAGENT_PUNKST"              # the one name both packages read
OLD_ENV = "CARTOAGENT_LITE_PUNKST"     # still read after ENV; no longer advertised
ALLOW_DOWNLOAD = True                  # cartoagent sets this to False (cartoagent/lite.py)
NO_DOWNLOAD = "cartoagent does not download punkst: run scripts/build-tools.sh punkst or set CARTOAGENT_PUNKST."
TILE_SIZE = 500                    # --tile-size of every export (cartoagent's value)
TIERS = ("x86_64", "x86_64-v3", "x86_64-v4")
OS_NAMES = ("linux", "macos", "windows")
SYSTEM_WORDS = {"linux": "Linux", "macos": "macOS", "windows": "Windows"}
# punkst-<version>-<os>-<cpu>[-glibc<min>].tar.gz or .zip (cpu: x86_64, x86_64-v3, x86_64-v4, arm64)
ASSET = re.compile(r"punkst-(?P<version>.+)-(?P<os>linux|macos|windows)-(?P<tier>x86_64(?:-v[34])?|arm64)"
                   r"(?:-glibc(?P<glibc>\d+(?:\.\d+)+))?\.(?:tar\.gz|zip)")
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

def bundled(work, windows=None):
    """<work>/punkst/bin/punkst (where `download` puts it); punkst.exe on Windows."""
    windows = (os.name == "nt") if windows is None else windows
    return Path(work) / "punkst" / "bin" / ("punkst.exe" if windows else "punkst")


def _usable(path):
    return path is not None and os.path.isfile(path) and os.access(path, os.X_OK)


def find(given=None, work=None, env=None):
    """The punkst to use as a path string: `given`, then $CARTOAGENT_PUNKST, then the older $CARTOAGENT_LITE_PUNKST,
    then <work>/punkst/bin/punkst (unless its RELEASE.txt names another release than release_tag()), then `punkst`
    on PATH; None when there is none. A given path or a variable that is not an executable file is a PunkstError (it
    names the fix), not a reason to look further."""
    env = os.environ if env is None else env
    for value, what in ((given, "The punkst given"), (env.get(ENV), f"${ENV}"), (env.get(OLD_ENV), f"${OLD_ENV}")):
        if value:
            if not _usable(value):
                raise PunkstError(f"{what} ({value}) is not an executable file; give the path of the punkst "
                                  "program itself.")
            return str(value)
    if work is not None and _usable(bundled(work)) and _downloaded_release(work) in (None, release_tag()):
        return str(bundled(work))
    return shutil.which("punkst")


def _downloaded_release(work):
    """The release that <work>/punkst/RELEASE.txt names (such as v0.1.4), or None when there is no such line."""
    try:
        with open(Path(work) / "punkst" / RELEASE_FILE, encoding="utf-8") as fh:
            for line in fh:
                key, _, value = line.rstrip("\n").partition("\t")
                if key == "release":
                    return value or None
    except OSError:
        pass
    return None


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


def machine_key(system=None, machine=None):
    """(system, CPU) of this machine as the release's file names write them: system 'linux', 'macos' or 'windows'
    (any other system: its name in lower case), CPU 'x86_64' or 'arm64' (any other: its name in lower case)."""
    s = (system or platform.system()).strip().lower()
    s = {"darwin": "macos", "linux": "linux", "windows": "windows"}.get(s, "windows" if s.startswith(
        ("cygwin", "msys", "mingw")) else s)
    m = (machine or platform.machine()).strip().lower()
    m = {"amd64": "x86_64", "x86_64": "x86_64", "aarch64": "arm64", "arm64": "arm64"}.get(m, m)
    return s, m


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
    """The last part of the release folder (its tag, such as v0.1.5), for messages."""
    return (url or release_url()).rsplit("/", 1)[-1]


def _host(url):
    return urllib.parse.urlsplit(url).hostname or url


def release_builds(sums_text, system="linux"):
    """[(tier, glibc as a tuple or None, version, file name)] of the builds a SHA256SUMS text lists for `system`
    ('linux', 'macos' or 'windows'; a build named without -glibc<min> has glibc None)."""
    out = []
    for name in parse_sums(sums_text):
        m = ASSET.fullmatch(name)
        if m and m.group("os") == system:
            g = m.group("glibc")
            out.append((m.group("tier"), _version(g) if g else None, m.group("version"), name))
    return out


def pick_asset(sums_text, tier, glibc, tag=None, system="linux"):
    """The file to download: the build of `system` and `tier`; among builds that name a glibc, the one for the
    newest glibc not newer than this machine's (`glibc`, a tuple or '2.35'; None when the machine has none).
    PunkstError when the release lists no build for that system and CPU, or only builds for a newer glibc."""
    tag = tag or release_tag()
    have = None if glibc is None else _version(glibc)
    builds = [b for b in release_builds(sums_text, system) if b[0] == tier]
    if not builds:
        if system == "linux" and tier in TIERS:
            raise PunkstError(f"The punkst release {tag} lists no Linux {tier} build in its {SUMS}, so nothing was "
                              f"downloaded; install punkst and set {ENV} to it.")
        raise PunkstError(no_build_sentence(tag=tag, key=(system, tier)))
    versions = sorted({b[2] for b in builds})
    if len(versions) > 1:
        raise PunkstError(f"The {SUMS} of the punkst release {tag} lists builds of several versions "
                          f"({', '.join(versions)}), so nothing was downloaded; set {RELEASE_ENV} to the folder of "
                          f"one release.")
    plain = [b for b in builds if b[1] is None]           # no glibc in the name: runs on any machine of the system
    dated = [b for b in builds if b[1] is not None]
    if have is None:
        if plain:
            return plain[0][3]
        raise PunkstError(no_glibc_sentence(tag))
    fit = [b for b in dated if b[1] <= have]
    if fit:
        return max(fit, key=lambda b: b[1])[3]
    if plain:
        return plain[0][3]
    raise PunkstError(glibc_sentence(min(b[1] for b in dated), have, tag))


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


def _top_folder(names, program):
    """'' when bin/<program> is at the root of the archive, else its one top folder; PunkstError otherwise."""
    if program in names:
        return ""
    tops = {n.split("/", 1)[0] for n in names if n}
    top = tops.pop() if len(tops) == 1 else None
    if top is None or f"{top}/{program}" not in names:
        raise PunkstError(f"The punkst tarball holds no {program} inside one folder, so it was not used.")
    return top


def _unpack_zip(data, tmp, program):
    """The zip form of a release (Windows builds): the same layout and the same refusals as the tarball."""
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        infos = zf.infolist()
        names = [_member_path(i.filename.replace("\\", "/")).rstrip("/") for i in infos]
        top = _top_folder(names, program)
        for i, name in zip(infos, names):
            rel = name[len(top):].lstrip("/") if top else name
            if not rel:
                continue
            kind = (i.external_attr >> 16) & 0o170000
            if name.startswith("/") or ".." in Path(rel).parts or kind not in (0, 0o100000, 0o040000):
                raise PunkstError(f"The punkst tarball holds an entry that is not a plain file ({i.filename}), "
                                  "so it was not used.")
            target = tmp / rel
            if i.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(i) as src, open(target, "wb") as out:
                shutil.copyfileobj(src, out)
            mode = (i.external_attr >> 16) & 0o777
            os.chmod(target, (mode & 0o755 | 0o600) if mode else (0o755 if "/bin/" in f"/{rel}" else 0o644))


def unpack(data, dest, windows=None):
    """Unpack a release tarball (or zip) into dest so that dest/bin/punkst is the program (bin/punkst.exe for a
    Windows build): the archive holds one top folder with bin/punkst (the release layout; that folder is dropped)
    or bin/punkst at its root. What else it holds (lib/ with the bundled libraries, or none for a static build,
    bin/env-check, docs) is copied as it is. Refuses entries that are not plain files or folders, or would land
    outside dest. Replaces an earlier dest."""
    dest = Path(dest)
    windows = (os.name == "nt") if windows is None else windows
    program = "bin/punkst.exe" if windows else "bin/punkst"
    tmp = dest.with_name(dest.name + ".unpacking")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    try:
        if data[:2] == b"PK":
            _unpack_zip(data, tmp, program)
        else:
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tf:
                members = tf.getmembers()
                names = [_member_path(m.name) for m in members]
                top = _top_folder(names, program)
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
        if not (tmp / program).is_file():
            raise PunkstError(f"The punkst tarball holds no {program} file, so it was not used.")
    except (tarfile.TarError, zipfile.BadZipFile, EOFError, OSError) as e:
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


_REQUIRED = {}     # {(program path, sub-command): True | the PunkstError sentence}, per process


def require(binary, subcommands, runner=None):
    """Check that the punkst at `binary` has every sub-command of `subcommands` and is v0.1.5 or newer (punkst has no
    --version, so this is the version check): runs `<binary> <sub-command> --help` once per program and sub-command
    in this process, and `keeps_labels` once per program. Returns `binary`; PunkstError naming the first
    sub-command it lacks, or saying that it is older than v0.1.5. missing_subcommands lists them all."""
    lacking = missing_subcommands(binary, subcommands, runner)
    if lacking:
        raise PunkstError(too_old_sentence(binary, lacking[0]))
    if not keeps_labels(binary):
        raise PunkstError(old_labels_sentence(binary))
    return binary


# A molecule file of one tile with three molecules (written by tests/pmtiles_toy.py; tests/test_punkst_run.py reads
# it back). Its column probe_K1 holds 3, the text NA and 7. punkst v0.1.5 or newer exports 3, -1, 7; an older punkst
# exports the column empty for the two numbers, as it does for whole tiles of real Datasets.
LABEL_PROBE = base64.b64decode(
    "UE1UaWxlcwN/AAAAAAAAAB8AAAAAAAAAngAAAAAAAABzAAAAAAAAABEBAAAAAAAAAAAAAAAAAAARAQAAAAAAAJMAAAAAAAAAAQAA"
    "AAAAAAABAAAAAAAAAAEAAAAAAAAAAQICARISAAAAAAAAAADoXgEA6F4BABJ0rwAAdK8AAB+LCAAAAAAAAhNjXHpt1dVVTIyTGRkB"
    "X0GhqwsAAAAfiwgAAAAAAAITq1YqS00uyS+Kz0msTC0qVrJSiK5WykwB0kq5+TlKOgpKaZmpOSkgiWql9NS8VJBMcElRZl46SDI5"
    "vzSvBCTkV5qblFoEEiooyk9Kjfc2BIn6ZlakpiAEAwyRlNbWxtYCAMX+tQp+AAAAH4sIAAAAAAACE5OazljBxMWcm58jJCzEwcDA"
    "yMjExMwswajEynmB/wK/kKAQGwMLUJAVLLRAfoE8WB0bUIidmQMs+EHvg54US3pqXqoUa3J+aV6JFEdBUX5Sary3IYwVYKjEzMXo"
    "qMSkwAjEzEqsogwMDPYgMSclFi4mP0cQ0xkoxQ6WarDTaFAAAH9eA5yaAAAA")
LABEL_PROBE_NAME = "punkst-label-probe.pmtiles"
MIN_VERSION = "v0.1.5"
_KEEPS = {}        # {program path: False when it is older than MIN_VERSION}, per process


def keeps_labels(binary):
    """False when the punkst at `binary` is older than v0.1.5: it exports LABEL_PROBE (a local file, no network,
    about 0.03 s, once per program in this process) with the label of its first molecule empty. True otherwise,
    also when punkst wrote no table (the sub-command check and the run itself then say what is wrong)."""
    key = str(binary)
    if key not in _KEEPS:
        ok = True
        tmp = tempfile.mkdtemp(prefix="cartoagent_lite_punkst_")
        try:
            src = os.path.join(tmp, LABEL_PROBE_NAME)
            with open(src, "wb") as fh:
                fh.write(LABEL_PROBE)
            subprocess.run([key, "export-pmtiles", "--in", src, "--tile-size", str(TILE_SIZE), "--out",
                            os.path.join(tmp, "probe")], capture_output=True, text=True, timeout=60)
            with open(os.path.join(tmp, "probe.tsv"), encoding="utf-8") as fh:
                rows = [ln.rstrip("\n").split("\t") for ln in fh.read().splitlines()[:2]]
            if len(rows) == 2 and "probe_K1" in rows[0]:
                at = rows[0].index("probe_K1")
                ok = not (at < len(rows[1]) and rows[1][at] == "")
        except (OSError, subprocess.SubprocessError, UnicodeDecodeError):
            ok = True
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        _KEEPS[key] = ok
    return _KEEPS[key]


def old_labels_sentence(binary):
    return (f"The punkst at {binary} is older than {MIN_VERSION} and loses the labels of molecules and cells in "
            f"many Datasets; update punkst to {MIN_VERSION} or newer.")


def too_old_sentence(binary, subcommand):
    return (f"The punkst at {binary} is too old: it has no {subcommand}. Set {ENV} to a newer one.")


def missing_subcommands(binary, subcommands, runner=None):
    """The sub-commands of `subcommands` that `<binary> <sub-command> --help` does not exit 0 for."""
    out = []
    for sub in subcommands:
        key = (str(binary), sub)
        if key not in _REQUIRED or runner is not None:
            if runner is not None:
                ok = bool(runner(binary, sub))
            else:
                try:
                    r = subprocess.run([str(binary), sub, "--help"], capture_output=True, text=True, timeout=60)
                    ok = r.returncode == 0
                except (OSError, subprocess.SubprocessError):
                    ok = False
            _REQUIRED[key] = ok
        if not _REQUIRED[key]:
            out.append(sub)
    return out


def download(work, tier=None, opener=None, note=_note, runner=probe, glibc=None, url=None, system=None,
             machine=None):
    """Fetch, check and unpack the punkst release (`url`, default `release_url()`) into <work>/punkst/ and return
    the path of its punkst. The build is the one of this machine's CPU tier (`tier`, default `release_tier()`) and
    glibc (`glibc`, default `glibc_version()`). When the unpacked program dies with an illegal instruction (a CPU
    tier this machine lacks), the plain build is fetched once instead. PunkstError when this machine has no glibc
    or too old a one, or when the download or the check fails.

    On another system (`system`, `machine`: for tests) the build is the one the release's SHA256SUMS lists for
    `machine_key()`; a release that lists none is the stop sentence `no_build_sentence` (the SHA256SUMS is read
    first, so a release that gains macOS or Windows files needs no change here). Refused when ALLOW_DOWNLOAD is
    False (cartoagent)."""
    if not ALLOW_DOWNLOAD:
        raise PunkstError(NO_DOWNLOAD)
    url = url or release_url()
    tag = release_tag(url)
    key = machine_key(system, machine)
    linux = tier is not None or key == ("linux", "x86_64")
    if linux:
        tier = tier or release_tier(system, machine) or "x86_64"
        have = glibc_version() if glibc is None else _version(glibc)
        if have is None:
            raise PunkstError(no_glibc_sentence(tag))
        osname = "linux"
    else:
        osname, tier = key
        have = (glibc_version() if glibc is None else _version(glibc)) if osname == "linux" else None
    windows = osname == "windows"
    try:
        sums = _get(f"{url}/{SUMS}", opener).decode("utf-8", "replace")
    except _DownloadFailed as e:
        raise PunkstError(download_sentence(e, url)) from None
    tried = []
    while True:
        asset = pick_asset(sums, tier, have, tag, system=osname)
        note(f"downloading punkst {tag} from {_host(url)} ({asset}); it is used only if it matches the "
             f"release's {SUMS}")
        try:
            data = _get(f"{url}/{asset}", opener)
        except _DownloadFailed as e:
            raise PunkstError(download_sentence(e, url)) from None
        sha = check_sum(data, asset, sums)
        dest = unpack(data, Path(work) / "punkst", windows=windows)
        binary = bundled(work, windows=windows)
        ok, code, text = runner(binary)
        tried.append(tier)
        if ok:
            (dest / RELEASE_FILE).write_text(f"release\t{tag}\nfolder\t{url}\nfile\t{asset}\nsha256\t{sha}\n",
                                             encoding="utf-8")
            note(f"punkst {tag} ready: {binary} (sha256 {sha[:16]}... matches {SUMS})")
            return str(binary)
        if code in SIGILL_CODES and linux and "x86_64" not in tried:
            note(f"{asset} needs CPU instructions this machine lacks; taking the plain build")
            tier = "x86_64"
            continue
        shutil.rmtree(dest, ignore_errors=True)
        tail = " ".join(text.strip().splitlines()[-3:])[:300]
        raise PunkstError(f"The downloaded punkst ({asset}) does not run on this machine (exit {code}: {tail}). "
                          f"Install punkst and set {ENV} to it.")


_NEEDS = "Reading the molecules of a Dataset needs punkst, and none was found"


def no_build_sentence(system=None, machine=None, tag=None, key=None):
    """The stop sentence of a machine the release lists no build for (`key`: its machine_key, else from `system`
    and `machine`)."""
    s, m = key or machine_key(system, machine)
    words = f"{SYSTEM_WORDS.get(s, s)} {m}".strip()
    return (f"{_NEEDS}; the punkst release {tag or release_tag()} has no build for {words}. Install punkst and "
            f"set {ENV} to it.")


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
    """The punkst to use: `find`, else `download` of the release build for this machine into <work>/punkst/, else
    PunkstError with the one sentence of the stop (the release lists no build for this machine; or ALLOW_DOWNLOAD
    is False, as it is inside cartoagent). `system`, `machine`: for tests."""
    found = find(given, work)
    if found:
        return found
    if not ALLOW_DOWNLOAD:
        raise PunkstError(NO_DOWNLOAD)
    if downloader is not None:
        return downloader(work, note=note)
    return download(work, note=note, system=system, machine=machine)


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


def export_pmtiles_args(src, out_prefix, roi_file=None, box=None, zoom=None, coord_digits=None, prob_digits=None):
    """The arguments of `punkst export-pmtiles` (no program name): the whole archive, the molecules inside an ROI
    file (--extract-region-geojson; a file with several ROIs is their union) or inside box = (xmin, ymin, xmax,
    ymax) µm. punkst writes <out_prefix>.tsv and <out_prefix>.index. `zoom` (default: punkst reads the deepest
    level), `coord_digits` and `prob_digits` (the decimals of x, y and of the posteriors; punkst's own are 2 and
    4) are added only when given."""
    if roi_file is not None and box is not None:
        raise ValueError("export_pmtiles: give an ROI file or a box, not both")
    args = ["export-pmtiles", "--in", str(src), "--tile-size", TILE_SIZE, "--out", str(out_prefix)]
    if roi_file is not None:
        args += ["--extract-region-geojson", str(roi_file)]
    if box is not None:
        args += ["--xmin", box[0], "--ymin", box[1], "--xmax", box[2], "--ymax", box[3]]
    if zoom is not None:
        args += ["--zoom", int(zoom)]
    if coord_digits is not None:
        args += ["--coord-digits", int(coord_digits)]
    if prob_digits is not None:
        args += ["--prob-digits", int(prob_digits)]
    return args


def export_pmtiles(binary, src, out_prefix, roi_file=None, box=None, log=None, zoom=None, coord_digits=None,
                   prob_digits=None):
    """`punkst export-pmtiles` of a point PMTiles (`src`: its https://<bucket>.s3.amazonaws.com/... link, an
    s3:// address or a local path) -> out_prefix (<out_prefix>.tsv, .index)."""
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    run(binary, export_pmtiles_args(src, out_prefix, roi_file, box, zoom, coord_digits, prob_digits), log=log)
    return str(out_prefix)


_OPTIONS = {}      # {(program path, sub-command): the option names its --help lists}, per process


def options(binary, subcommand):
    """The option names (`--zoom`, ...) that `punkst <subcommand> --help` lists; an empty set when it cannot be
    asked. A script uses it before it adds an option an older punkst may lack."""
    key = (str(binary), subcommand)
    if key not in _OPTIONS:
        try:
            r = subprocess.run([str(binary), subcommand, "--help"], capture_output=True, text=True, timeout=60)
            text = (r.stdout or "") + (r.stderr or "")
        except (OSError, subprocess.SubprocessError):
            text = ""
        _OPTIONS[key] = set(re.findall(r"(?<![\w-])--[a-z][a-z0-9-]*", text))
    return _OPTIONS[key]


def de_chisq_args(counts, out_tsv, min_fc=1.5, max_pval=1e-3, min_count=10, min_gene_total=100, neighbors=0):
    """The arguments of `punkst de-chisq` one-against-the-rest on one count table (`Feature 0 .. n-1`)."""
    return ["de-chisq", "--input", str(counts), "--out", str(out_tsv), "--min-fc", min_fc, "--max-pval", max_pval,
            "--min-count", min_count, "--min-count-per-feature", min_gene_total, "--neighbor-k", neighbors]


def de_chisq_pair_args(counts_a, counts_b, out_tsv, min_fc=1.5, max_pval=1e-3, min_count=10, min_gene_total=100):
    """The arguments of `punkst de-chisq` with two count tables (`Feature 0 .. n-1`, the same genes and labels):
    within each label, the genes of table A against table B (FoldChange > 1: higher in A)."""
    return ["de-chisq", "--input", str(counts_a), str(counts_b), "--out", str(out_tsv), "--min-fc", min_fc,
            "--max-pval", max_pval, "--min-count", min_count, "--min-count-per-feature", min_gene_total]


def pixel_source_args(pmtiles, decode_id, n_factors, features):
    """How punkst's pixel tests read a model's labels from a Dataset's molecule file: `--pmtiles` with the names of
    its gene and count fields, the prefix of the model's label columns (its decode id), K and the gene list file."""
    return ["--pmtiles", str(pmtiles), "--pmtiles-feature-field", "gene", "--pmtiles-count-field", "count",
            "--pmtiles-factor-prefix", str(decode_id), "--K", int(n_factors), "--features", str(features)]


CDE_REGION = dict(grid_size=20, min_count=10, min_gene_total=30)   # cartoagent's `de region` values


def conditional_de_region_args(source, region_a, region_b, label_a, label_b, out_prefix, grid_size=20, min_count=10,
                               min_gene_total=30, threads=1, min_prob=None, perm=0, seed=1):
    """The arguments of `punkst conditional-de-region-pixel` (no program name): within each factor, the genes of
    region A (punkst's negative side) against region B (the positive side: Beta > 0 means higher in B). source:
    the arguments that name the input (pixel_source_args). region_a, region_b: one GeoJSON file each. Molecules are
    binned into grid_size µm units per factor; min_count: the least count of a factor in a unit; min_gene_total:
    the least count of a gene in a factor over both regions. --max-pval is never passed: punkst would drop rows
    before the false discovery rate is computed over all of them. punkst writes <out_prefix>.<A>_vs_<B>.tsv,
    .da.tsv, <out_prefix>.nobs.tsv and .sums.tsv."""
    args = ["conditional-de-region-pixel", *source,
            "--region-neg", str(region_a), "--region-pos", str(region_b),
            "--region-label-neg", str(label_a), "--region-label-pos", str(label_b),
            "--grid-size", grid_size, "--min-count", min_count, "--min-count-per-feature", min_gene_total,
            "--threads", threads]
    if min_prob is not None:
        args += ["--min-prob", min_prob]
    if perm:
        args += ["--perm", perm, "--seed", seed]
    return args + ["--out", str(out_prefix)]


def multi_conditional_de_args(inputs, source_flags, out_prefix, grid_size=20, min_count=10, min_gene_total=30,
                              threads=1, min_prob=None, perm=0, seed=1):
    """The arguments of `punkst multi-conditional-de-pixel` (no program name): within each factor, the genes of
    one group of inputs against another. inputs: the arguments that name them, `--contrast FILE` (a contrast file,
    one row per input with its region and -1 / 0 / 1 per contrast column: -1 is side A, 1 side B, Beta > 0 means
    higher in B) or `--pmtiles A B --labels a b` (whole inputs, every pair). source_flags: how each input is
    read (pixel_source_args without its first two items). The units, thresholds and output tables are those of
    conditional_de_region_args; --max-pval is never passed."""
    args = ["multi-conditional-de-pixel", *inputs, *source_flags,
            "--grid-size", grid_size, "--min-count", min_count, "--min-count-per-feature", min_gene_total,
            "--threads", threads]
    if min_prob is not None:
        args += ["--min-prob", min_prob]
    if perm:
        args += ["--perm", perm, "--seed", seed]
    return args + ["--out", str(out_prefix)]


def de_chisq(binary, counts, out_prefix, log=None):
    """`punkst de-chisq` on a count table with cartoagent's settings (DECHISQ) -> <out_prefix>.tsv (an empty file
    when no gene passed)."""
    out = f"{out_prefix}.tsv"
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    run(binary, de_chisq_args(counts, out, **DECHISQ), log=log)
    return out


def main(argv=None):
    """`python3 punkst_run.py [--work DIR] [--punkst PATH]`: print the punkst that would be used (downloading the
    release build for this machine when there is none). Exit 0, or 2 with the one sentence."""
    import argparse
    p = argparse.ArgumentParser(prog="punkst_run.py", description="Find punkst, or download the punkst release "
                                f"build for this machine ({release_url()}; ${RELEASE_ENV} sets another) into the "
                                "working folder, and print its path.")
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
