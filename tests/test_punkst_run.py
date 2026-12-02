#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). Transform: author. Offline, standard
#   library only; one check reads the network and runs only on Linux x86_64 when asked (see check_release).
"""cartoagent_lite.punkst_run: the finder order, the CPU tier from /proc/cpuinfo texts, the build picked from a
release's SHA256SUMS by tier and glibc, the release folder and its override, the release download with its checksum
(a made-up release served by a stand-in opener), the plain build after an illegal instruction, the tarball layouts
unpack takes, the stop sentences (no build, no glibc, too old a glibc, no answer, certificate, HTTP error), the
two names of the variable and their order, the system and CPU of a machine, a made-up SHA256SUMS with macOS and
Windows files (a zip is unpacked too), the check for sub-commands (`require`), the switch that forbids a download
(ALLOW_DOWNLOAD), RELEASE.txt, the proxy taken from the environment by the download (a stand-in proxy on 127.0.0.1), the environment and the error
text of a failed punkst run, and the command lists for a box and for an ROI file.

Run: python3 tests/test_punkst_run.py
With CARTOAGENT_LITE_NETWORK_TESTS=1 on Linux x86_64 it also downloads the real release and exports a 200 µm box of
a public Dataset (33,677 molecules).
"""

import hashlib
import io
import os
import platform
import shutil
import socket
import stat
import sys
import tarfile
import tempfile
import threading
import urllib.error
import zipfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import punkst_run as pr  # noqa: E402

TMP = tempfile.mkdtemp(prefix="punkst-run-test-")
V3 = "processor\t: 0\nflags\t\t: fpu sse sse2 avx avx2 bmi1 bmi2 f16c fma movbe abm\n"
V4 = V3.replace("abm", "abm avx512f avx512bw avx512cd avx512dq avx512vl")
PLAIN = "processor\t: 0\nflags\t\t: fpu sse sse2 avx lzcnt\n"
NO_LZCNT = "flags\t\t: avx avx2 bmi1 bmi2 f16c fma movbe avx512f avx512bw avx512cd avx512dq avx512vl\n"
# the release lite downloads from (see RELEASE_URL); the name FORK is from the time it was a fork's interim release
FORK = "https://github.com/Yichen-Si/punkst/releases/download/v0.1.5"
FORK_PLAIN = "punkst-0.1.5-linux-x86_64-glibc2.28.tar.gz"
FORK_V3 = "punkst-0.1.5-linux-x86_64-v3-glibc2.28.tar.gz"
FORK_V4 = "punkst-0.1.5-linux-x86_64-v4-glibc2.28.tar.gz"
ENV_KEYS = (pr.ENV, pr.OLD_ENV, pr.RELEASE_ENV, "SSL_CERT_FILE", "CURL_CA_BUNDLE", "http_proxy", "https_proxy", "HTTP_PROXY",
            "HTTPS_PROXY", "no_proxy", "NO_PROXY", "all_proxy", "ALL_PROXY")


def executable(path, text="#!/bin/sh\nexit 0\n"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
    return path


def raises(fn, words):
    try:
        fn()
    except pr.PunkstError as e:
        assert words in str(e), (words, str(e))
        return str(e)
    raise AssertionError(f"no PunkstError ({words})")


class environ:
    """Set (value) or remove (None) environment variables for a block; every key of ENV_KEYS is restored after."""

    def __init__(self, **values):
        self.values = values

    def __enter__(self):
        self.saved = {k: os.environ.get(k) for k in set(ENV_KEYS) | set(self.values)}
        for k in ENV_KEYS:
            os.environ.pop(k, None)
        for k, v in self.values.items():
            if v is not None:
                os.environ[k] = v
        return self

    def __exit__(self, *exc):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


def sums_of(files):
    return "".join(f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items()).encode()


def check_finder_order():
    given = executable(os.path.join(TMP, "given", "punkst"))
    envp = executable(os.path.join(TMP, "env", "punkst"))
    work = os.path.join(TMP, "work")
    bundled = executable(str(pr.bundled(work)))
    onpath = executable(os.path.join(TMP, "path", "punkst"))
    old = os.environ.get("PATH", "")
    os.environ["PATH"] = os.path.dirname(onpath)
    try:
        assert pr.find(given, work, env={pr.ENV: envp}) == given
        assert pr.find(None, work, env={pr.ENV: envp}) == envp
        # the common name first, then the older lite name, then the working folder
        assert (pr.ENV, pr.OLD_ENV) == ("CARTOAGENT_PUNKST", "CARTOAGENT_LITE_PUNKST")
        oldp = executable(os.path.join(TMP, "oldenv", "punkst"))
        assert pr.find(None, work, env={pr.ENV: envp, pr.OLD_ENV: oldp}) == envp
        assert pr.find(None, work, env={pr.OLD_ENV: oldp}) == oldp
        assert pr.find(None, work, env={}) == bundled
        assert pr.find(None, os.path.join(TMP, "nowork"), env={}) == onpath
        os.environ["PATH"] = os.path.join(TMP, "empty")
        assert pr.find(None, os.path.join(TMP, "nowork"), env={}) is None
    finally:
        os.environ["PATH"] = old
    plain_file = os.path.join(TMP, "notexec")
    open(plain_file, "w").close()
    raises(lambda: pr.find(plain_file, work, env={}), "is not an executable file")
    raises(lambda: pr.find(None, work, env={pr.ENV: plain_file}), f"${pr.ENV}")
    raises(lambda: pr.find(None, work, env={pr.OLD_ENV: plain_file}), f"${pr.OLD_ENV}")


def check_tier():
    assert pr.cpu_tier(V4) == "x86_64-v4"
    assert pr.cpu_tier(V3) == "x86_64-v3"
    assert pr.cpu_tier(PLAIN) == "x86_64"
    assert pr.cpu_tier(NO_LZCNT) == "x86_64", "no lzcnt / abm: the plain build"
    assert pr.cpu_tier("") == "x86_64" and pr.cpu_tier(None) == "x86_64"
    assert pr.release_tier("Linux", "x86_64", V3) == "x86_64-v3"
    assert pr.release_tier("Linux", "amd64", V4) == "x86_64-v4"
    assert pr.release_tier("Linux", "x86_64", "") == "x86_64"
    assert pr.release_tier("Darwin", "arm64", V4) is None
    assert pr.release_tier("Linux", "aarch64", V4) is None


def check_release_folder():
    # the interim release is the default; $CARTOAGENT_LITE_PUNKST_RELEASE replaces it without a code change
    assert pr.RELEASE_URL == FORK, pr.RELEASE_URL
    assert pr.RELEASE_ENV == "CARTOAGENT_LITE_PUNKST_RELEASE"
    assert pr.release_url({}) == FORK
    assert pr.release_url({pr.RELEASE_ENV: ""}) == FORK, "an empty value is no override"
    up = "https://github.com/Yichen-Si/punkst/releases/download/v0.1.6"
    assert pr.release_url({pr.RELEASE_ENV: up + "/"}) == up
    assert pr.release_tag(FORK) == "v0.1.5" and pr.release_tag(up) == "v0.1.6"


def check_pick_asset():
    fork = sums_of({FORK_PLAIN: b"a", FORK_V3: b"b", FORK_V4: b"c"}).decode()
    assert pr.pick_asset(fork, "x86_64", (2, 35), "t") == FORK_PLAIN
    assert pr.pick_asset(fork, "x86_64-v3", "2.28", "t") == FORK_V3
    assert pr.pick_asset(fork, "x86_64-v4", "2.39", "t") == FORK_V4
    # too old a glibc: one sentence naming both versions, no download
    msg = raises(lambda: pr.pick_asset(fork, "x86_64-v3", (2, 17), "v0.1.5"), "needs glibc 2.28 or newer")
    assert msg == ("Reading the molecules of a Dataset needs punkst, and none was found; the punkst release "
                   "v0.1.5 needs glibc 2.28 or newer, and this machine has glibc 2.17. Install punkst built for "
                   "this machine and set CARTOAGENT_PUNKST to it, or run this in a session with a newer "
                   "Linux."), msg
    # a release with builds for two glibc versions (as upstream v0.1.3 has): the newest one this machine runs
    up = "".join(f"{'0' * 64}  punkst-0.1.3-linux-x86_64{t}-glibc{g}.tar.gz\n"
                 for t in ("", "-v3", "-v4") for g in ("2.17", "2.28"))
    assert pr.pick_asset(up, "x86_64-v3", (2, 31), "t") == "punkst-0.1.3-linux-x86_64-v3-glibc2.28.tar.gz"
    assert pr.pick_asset(up, "x86_64-v3", (2, 27), "t") == "punkst-0.1.3-linux-x86_64-v3-glibc2.17.tar.gz"
    assert pr.pick_asset(up, "x86_64", (2, 17), "t") == "punkst-0.1.3-linux-x86_64-glibc2.17.tar.gz"
    raises(lambda: pr.pick_asset(fork.replace(FORK_V4, "other.tar.gz"), "x86_64-v4", (2, 35), "t"),
           "lists no Linux x86_64-v4 build")
    two = fork + f"{'1' * 64}  punkst-v0.1.5-linux-x86_64-glibc2.28.tar.gz\n"
    raises(lambda: pr.pick_asset(two, "x86_64", (2, 35), "t"), "several versions")
    # SHA256SUMS lines with '*' or a folder in front of the name
    assert pr.parse_sums(f"{'a' * 64} *dist/{FORK_V3}\n") == {FORK_V3: "a" * 64}


def check_glibc():
    assert pr.parse_glibc("glibc 2.35") == (2, 35)
    assert pr.parse_glibc("glibc 2.28.9000") == (2, 28)
    assert pr.parse_glibc("") is None and pr.parse_glibc(None) is None and pr.parse_glibc("musl 1.2") is None
    have = pr.glibc_version()
    if platform.system() == "Linux":
        assert have is None or (isinstance(have, tuple) and have >= (2, 0)), have
    else:
        assert have is None, have
    return f"  ok: glibc (this machine: {'none' if have is None else '.'.join(map(str, have))})"


def tarball(top="punkst-0.1.5-linux-x86_64-glibc2.28", extra=None, lib=True, dirs=False):
    """A made-up release tarball: <top>/bin/punkst, <top>/bin/env-check, <top>/lib/libz.so.1 (lib=False: none),
    <top>/README.md; top '' puts them at the root. dirs=True adds folder entries, as tar -czf writes them."""
    pre = f"{top}/" if top else ""
    files = [(f"{pre}bin/punkst", b"#!/bin/sh\nexit 0\n", 0o755), (f"{pre}bin/env-check", b"#!/bin/sh\n", 0o755),
             (f"{pre}README.md", b"r", 0o644)]
    if lib:
        files.append((f"{pre}lib/libz.so.1", b"lib", 0o755))
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        if dirs:
            for d in ([top] if top else []) + [f"{pre}bin", f"{pre}lib"]:
                ti = tarfile.TarInfo(d)
                ti.type, ti.mode = tarfile.DIRTYPE, 0o755
                tf.addfile(ti)
        for name, data, mode in files + (extra or []):
            ti = tarfile.TarInfo(name)
            ti.size, ti.mode = len(data), mode
            tf.addfile(ti, io.BytesIO(data))
    return buf.getvalue()


class _Resp:
    def __init__(self, data):
        self.data = data

    def read(self):
        return self.data

    def close(self):
        pass


def opener_for(files, seen, urls=None):
    def opener(req, timeout=None):
        url = req.full_url
        name = url.rsplit("/", 1)[-1]
        seen.append(name)
        if urls is not None:
            urls.append(url)
        if name not in files:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        return _Resp(files[name])
    return opener


def check_download_and_checksum():
    data_plain = tarball()
    data_v3 = tarball("punkst-0.1.5-linux-x86_64-v3-glibc2.28")
    sums = sums_of({FORK_PLAIN: data_plain, FORK_V3: data_v3})
    files = {pr.SUMS: sums, FORK_PLAIN: data_plain, FORK_V3: data_v3}
    notes = []
    ok = lambda b: (True, 0, "")  # noqa: E731
    with environ():
        # a good download from the interim release: unpacked without the top folder, run once
        work = os.path.join(TMP, "dl1")
        seen, urls = [], []
        path = pr.download(work, tier="x86_64", opener=opener_for(files, seen, urls), note=notes.append,
                           runner=ok, glibc="2.35")
        assert path == str(pr.bundled(work)) and os.path.isfile(path) and os.access(path, os.X_OK)
        assert os.path.isfile(os.path.join(work, "punkst", "lib", "libz.so.1"))
        assert os.path.isfile(os.path.join(work, "punkst", "bin", "env-check"))
        assert urls == [f"{FORK}/{pr.SUMS}", f"{FORK}/{FORK_PLAIN}"], urls
        assert any("v0.1.5" in n and "github.com" in n for n in notes), notes
        assert any("matches" in n for n in notes), notes
        rel = open(os.path.join(work, "punkst", pr.RELEASE_FILE)).read()
        assert "release\tv0.1.5\n" in rel and f"file\t{FORK_PLAIN}\n" in rel, rel
    # $CARTOAGENT_LITE_PUNKST_RELEASE: the files come from that folder
    other = "https://example.org/releases/v9"
    with environ(**{pr.RELEASE_ENV: other + "/"}):
        urls = []
        pr.download(os.path.join(TMP, "dl1b"), tier="x86_64", opener=opener_for(files, [], urls), note=notes.append,
                    runner=ok, glibc="2.35")
        assert urls == [f"{other}/{pr.SUMS}", f"{other}/{FORK_PLAIN}"], urls
    # too old a glibc: only SHA256SUMS is read, nothing is unpacked
    work = os.path.join(TMP, "dl1c")
    seen = []
    raises(lambda: pr.download(work, tier="x86_64", opener=opener_for(files, seen), note=notes.append, runner=ok,
                               glibc="2.17", url=FORK), "needs glibc 2.28 or newer")
    assert seen == [pr.SUMS] and not os.path.exists(os.path.join(work, "punkst")), seen
    # a machine whose glibc cannot be read (no glibc): a stop before any download
    seen = []
    saved = pr.glibc_version
    pr.glibc_version = lambda: None
    try:
        msg = raises(lambda: pr.download(work, tier="x86_64", opener=opener_for(files, seen), note=notes.append,
                                         runner=ok, url=FORK), "glibc version could not be read")
    finally:
        pr.glibc_version = saved
    assert seen == [] and "v0.1.5" in msg, (seen, msg)
    # a tarball that does not match SHA256SUMS is refused and not unpacked
    work = os.path.join(TMP, "dl2")
    bad = (f"{'0' * 64}  {FORK_PLAIN}\n").encode()
    raises(lambda: pr.download(work, tier="x86_64", opener=opener_for({pr.SUMS: bad, FORK_PLAIN: data_plain}, []),
                               note=notes.append, runner=ok, glibc="2.35", url=FORK), "does not match")
    assert not os.path.exists(os.path.join(work, "punkst"))
    raises(lambda: pr.check_sum(b"x", "other.tar.gz", sums.decode()), "names no other.tar.gz")
    # an illegal instruction on the v3 build: the plain build is fetched once (SHA256SUMS is read once)
    work = os.path.join(TMP, "dl3")
    seen, runs = [], []

    def runner(b):
        runs.append(open(b).read())
        return (False, -4, "Illegal instruction") if len(runs) == 1 else (True, 0, "")
    pr.download(work, tier="x86_64-v3", opener=opener_for(files, seen), note=notes.append, runner=runner,
                glibc="2.35", url=FORK)
    assert seen == [pr.SUMS, FORK_V3, FORK_PLAIN], seen
    # a build that fails otherwise is a stop, and its folder is removed
    work = os.path.join(TMP, "dl4")
    raises(lambda: pr.download(work, tier="x86_64", opener=opener_for(files, []), note=notes.append,
                               runner=lambda b: (False, 127, "not found"), glibc="2.35", url=FORK),
           "does not run on this machine")
    assert not os.path.exists(os.path.join(work, "punkst"))


def check_unpack_layouts():
    def unpacked(data, name):
        dest = pr.unpack(data, os.path.join(TMP, "up", name, "punkst"))
        return sorted(p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file())
    full = ["README.md", "bin/env-check", "bin/punkst", "lib/libz.so.1"]
    assert unpacked(tarball(), "release") == full
    assert unpacked(tarball(dirs=True), "with-folders") == full
    # a static build: an empty lib/ folder, or none
    assert unpacked(tarball(lib=False, dirs=True), "empty-lib") == ["README.md", "bin/env-check", "bin/punkst"]
    assert unpacked(tarball(lib=False), "no-lib") == ["README.md", "bin/env-check", "bin/punkst"]
    # made with `tar -C dist -czf x.tar.gz ./<top>`, or with the files at the root
    assert unpacked(tarball("./punkst-x-linux-x86_64-glibc2.28", dirs=True), "dot") == full
    assert unpacked(tarball(""), "root") == full
    # an earlier folder is replaced
    assert unpacked(tarball(lib=False), "release") == ["README.md", "bin/env-check", "bin/punkst"]
    # refused: no bin/punkst, two top folders, an entry outside the folder, a link, a broken file
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        ti = tarfile.TarInfo("top/lib/libz.so.1")
        ti.size = 1
        tf.addfile(ti, io.BytesIO(b"x"))
    raises(lambda: pr.unpack(buf.getvalue(), os.path.join(TMP, "up", "nobin", "punkst")), "holds no bin/punkst")
    assert not os.path.exists(os.path.join(TMP, "up", "nobin", "punkst.unpacking"))
    two = tarball(extra=[("second/bin/punkst", b"x", 0o755)])
    raises(lambda: pr.unpack(two, os.path.join(TMP, "up", "two", "punkst")), "holds no bin/punkst")
    evil = tarball(extra=[("punkst-0.1.5-linux-x86_64-glibc2.28/../../evil", b"x", 0o644)])
    raises(lambda: pr.unpack(evil, os.path.join(TMP, "up", "evil", "punkst")), "not a plain file")
    assert not os.path.exists(os.path.join(TMP, "evil"))
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        tf.addfile(tarfile.TarInfo("t/bin/punkst"), io.BytesIO(b""))
        ti = tarfile.TarInfo("t/lib/link")
        ti.type, ti.linkname = tarfile.SYMTYPE, "/etc/passwd"
        tf.addfile(ti)
    raises(lambda: pr.unpack(buf.getvalue(), os.path.join(TMP, "up", "link", "punkst")), "not a plain file")
    raises(lambda: pr.unpack(b"not a tarball", os.path.join(TMP, "up", "junk", "punkst")), "could not be unpacked")


def check_stops():
    old = os.environ.get("PATH", "")
    os.environ["PATH"] = os.path.join(TMP, "empty")
    try:
        with environ():
            work = os.path.join(TMP, "stop")
            # a Mac: the release's SHA256SUMS is read, and it lists Linux builds only
            linux_only = {pr.SUMS: sums_of({FORK_PLAIN: b"a", FORK_V3: b"b"})}
            seen = []
            msg = raises(lambda: pr.download(work, opener=opener_for(linux_only, seen), note=lambda m: None,
                                             system="Darwin", machine="arm64"), "has no build")
            assert msg == ("Reading the molecules of a Dataset needs punkst, and none was found; the punkst release "
                           "v0.1.5 has no build for macOS arm64. Install punkst and set CARTOAGENT_PUNKST to "
                           "it."), msg
            assert seen == [pr.SUMS] and not os.path.exists(os.path.join(work, "punkst")), seen
            msg = raises(lambda: pr.download(work, opener=opener_for(linux_only, []), note=lambda m: None,
                                             system="Windows", machine="AMD64"), "has no build for Windows x86_64")
            msg = raises(lambda: pr.download(work, opener=opener_for(linux_only, []), note=lambda m: None,
                                             system="Linux", machine="aarch64", glibc="2.35"),
                         "has no build for Linux arm64")

            def failing(error):
                def opener(url_req, timeout=None):
                    raise error
                return lambda w, note: pr.download(w, tier="x86_64", opener=opener, note=note, glibc="2.35")
            msg = raises(lambda: pr.ensure(work, None, note=lambda m: None, system="Linux", machine="x86_64",
                                           downloader=failing(urllib.error.URLError("Name or service not known"))),
                         "did not answer")
            assert msg.endswith("the download from github.com did not answer (Name or service not known); allow "
                                "that host or set CARTOAGENT_PUNKST."), msg
            cert = urllib.error.URLError("[SSL: CERTIFICATE_VERIFY_FAILED] certificate verify failed: self-signed "
                                         "certificate in certificate chain (_ssl.c:1000)")
            msg = raises(lambda: pr.ensure(work, None, note=lambda m: None, system="Linux", machine="x86_64",
                                           downloader=failing(cert)), "failed the certificate check")
            assert "Set SSL_CERT_FILE to the certificate bundle this network uses" in msg, msg
            missing = urllib.error.HTTPError(f"{FORK}/{pr.SUMS}", 404, "Not Found", {}, None)
            msg = raises(lambda: pr.ensure(work, None, note=lambda m: None, system="Linux", machine="x86_64",
                                           downloader=failing(missing)), "HTTP 404")
            assert "$CARTOAGENT_LITE_PUNKST_RELEASE" in msg, msg
    finally:
        os.environ["PATH"] = old


def zipball(top="punkst-0.2.0-windows-x86_64", program="punkst.exe", extra=None):
    """A made-up Windows release: <top>/bin/punkst.exe and <top>/README.md in a zip."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr(f"{top}/bin/{program}", b"MZ")
        zf.writestr(f"{top}/README.md", b"r")
        for name, data in extra or []:
            zf.writestr(name, data)
    return buf.getvalue()


def check_other_systems():
    """A release that lists macOS and Windows files: the build of this system and CPU is taken, with no change of
    the code; the zip of a Windows build is unpacked; RELEASE.txt says what was downloaded."""
    assert pr.machine_key("Darwin", "arm64") == ("macos", "arm64")
    assert pr.machine_key("Darwin", "x86_64") == ("macos", "x86_64")
    assert pr.machine_key("Linux", "x86_64") == ("linux", "x86_64")
    assert pr.machine_key("Linux", "aarch64") == ("linux", "arm64")
    assert pr.machine_key("Windows", "AMD64") == ("windows", "x86_64")
    assert pr.machine_key("FreeBSD", "riscv64") == ("freebsd", "riscv64")
    mac = "punkst-0.2.0-macos-arm64.tar.gz"
    win = "punkst-0.2.0-windows-x86_64.zip"
    lin = "punkst-0.2.0-linux-x86_64-glibc2.28.tar.gz"
    static = "punkst-0.2.0-linux-arm64.tar.gz"
    data = {mac: tarball("punkst-0.2.0-macos-arm64", lib=False), win: zipball(), lin: tarball(), static: tarball()}
    sums = sums_of(data).decode()
    assert pr.release_builds(sums, "macos") == [("arm64", None, "0.2.0", mac)]
    assert pr.release_builds(sums, "windows") == [("x86_64", None, "0.2.0", win)]
    assert sorted(b[3] for b in pr.release_builds(sums)) == sorted([lin, static])
    assert pr.pick_asset(sums, "arm64", None, "t", system="macos") == mac
    assert pr.pick_asset(sums, "x86_64", None, "t", system="windows") == win
    assert pr.pick_asset(sums, "x86_64", (2, 35), "t") == lin
    assert pr.pick_asset(sums, "arm64", (2, 35), "t") == static, "a build that names no glibc runs on any"
    raises(lambda: pr.pick_asset(sums, "x86_64", None, "v9", system="macos"), "has no build for macOS x86_64")
    files = dict({k: v for k, v in data.items()}, **{pr.SUMS: sums.encode()})
    ok = lambda b: (True, 0, "")  # noqa: E731
    url = "https://example.org/releases/v0.2.0"
    with environ():
        work = os.path.join(TMP, "mac")
        seen = []
        path = pr.download(work, opener=opener_for(files, seen), note=lambda m: None, runner=ok, url=url,
                           system="Darwin", machine="arm64")
        assert seen == [pr.SUMS, mac] and path == os.path.join(work, "punkst", "bin", "punkst"), (seen, path)
        assert os.access(path, os.X_OK)
        rel = dict(line.split("\t") for line in open(os.path.join(work, "punkst", pr.RELEASE_FILE)).read().splitlines())
        assert rel == {"release": "v0.2.0", "folder": url, "file": mac,
                       "sha256": hashlib.sha256(data[mac]).hexdigest()}, rel
        work = os.path.join(TMP, "win")
        path = pr.download(work, opener=opener_for(files, []), note=lambda m: None, runner=ok, url=url,
                           system="Windows", machine="AMD64")
        assert path == os.path.join(work, "punkst", "bin", "punkst.exe") and os.path.isfile(path), path
        assert pr.bundled(work, windows=True).name == "punkst.exe" and pr.bundled(work, windows=False).name == "punkst"
        # ensure takes the same road when nothing is found
        old = os.environ.get("PATH", "")
        os.environ["PATH"] = os.path.join(TMP, "empty")
        try:
            saved = pr.download
            calls = []
            pr.download = lambda w, **kw: calls.append(kw) or "got"
            try:
                assert pr.ensure(os.path.join(TMP, "mac2"), None, system="Darwin", machine="arm64") == "got"
            finally:
                pr.download = saved
            assert calls and calls[0]["system"] == "Darwin" and calls[0]["machine"] == "arm64", calls
        finally:
            os.environ["PATH"] = old
    # zip refusals: no program, an entry outside the folder
    raises(lambda: pr.unpack(zipball(program="other.exe"), os.path.join(TMP, "up", "zipnobin", "punkst"),
                             windows=True), "holds no bin/punkst.exe")
    evil = zipball(extra=[("punkst-0.2.0-windows-x86_64/../../evil.txt", b"x")])
    raises(lambda: pr.unpack(evil, os.path.join(TMP, "up", "zipevil", "punkst"), windows=True), "not a plain file")
    raises(lambda: pr.unpack(b"PK not a zip", os.path.join(TMP, "up", "zipjunk", "punkst"), windows=True),
           "could not be unpacked")


def check_require():
    """The version check: a punkst that lacks a sub-command a script needs is named too old."""
    new = executable(os.path.join(TMP, "new", "punkst"), "#!/bin/sh\nexit 0\n")
    old = executable(os.path.join(TMP, "old", "punkst"),
                     "#!/bin/sh\ncase \"$1\" in export-pmtiles|de-chisq) exit 0;; esac\n"
                     "echo \"Unknown command: $1\" >&2\nexit 1\n")
    needs = ["export-pmtiles", "draw-pixel-factors", "draw-pixel-features"]
    assert pr.require(new, needs) == new
    assert pr.missing_subcommands(old, needs) == ["draw-pixel-factors", "draw-pixel-features"]
    msg = raises(lambda: pr.require(old, needs), "is too old")
    assert msg == f"The punkst at {old} is too old: it has no draw-pixel-factors. Set CARTOAGENT_PUNKST to a newer one.", msg
    assert pr.require(old, ["export-pmtiles", "de-chisq"]) == old
    # asked once per program and sub-command in a process
    calls = []
    counting = lambda b, s: calls.append(s) or True  # noqa: E731
    assert pr.missing_subcommands("/nowhere/punkst", ["a"], counting) == [] and calls == ["a"]
    assert pr.missing_subcommands("/nowhere/punkst", ["a"]) == [], "the answer is kept"
    assert pr.missing_subcommands(os.path.join(TMP, "nothing-here"), ["export-pmtiles"]) == ["export-pmtiles"]


def check_version():
    """The check for punkst v0.1.5 or newer: the three-molecule file is the one tests/pmtiles_toy.py writes; a
    punkst that exports it with the first label empty is refused with one sentence; a stand-in that writes no
    table passes; a download of another release left in the working folder is not used."""
    import pmtiles_toy as toy

    def point(u, v, **attrs):
        return {"type": 1, "close": False, "rings": [[(u, v)]], "attrs": attrs}

    feats = [point(1000, 1000, gene="A", count=1, probe_K1=3, probe_P1=("float", 0.5)),
             point(2000, 2000, gene="B", count=1, probe_K1="NA"),
             point(3000, 3000, gene="C", count=1, probe_K1=7, probe_P1=("float", 0.25))]
    fields = {"gene": "String", "count": "Number", "probe_K1": "Mixed", "probe_P1": "Number"}
    path = os.path.join(TMP, "probe.pmtiles")
    toy.write_archive(path, {(18, 131080, 131060): toy.vector_tile([{"name": "mol", "features": feats}])},
                      metadata={"vector_layers": [{"id": "mol", "fields": fields}]})
    # compared by content, not by bytes: the same tile packed by another zlib build has other bytes
    from cartoagent_lite import pmtiles_read as tr
    kept = os.path.join(TMP, "probe-kept.pmtiles")
    with open(kept, "wb") as fh:
        fh.write(pr.LABEL_PROBE)

    def content(file):
        a = tr.open_archive(file)
        rows = a.tiles()
        return a.metadata(), [(tuple(r)[:1], tr.decode_tile(d)) for r, d in zip(rows, a.read(rows))]
    assert content(path) == content(kept), "LABEL_PROBE is not the file this test writes"

    def stand_in(name, first_label):
        return executable(os.path.join(TMP, name, "punkst"),
                          "#!/bin/sh\ncase \"$*\" in *--help*) exit 0;; esac\nout=\"\"\n"
                          "while [ $# -gt 0 ]; do if [ \"$1\" = \"--out\" ]; then out=\"$2\"; fi; shift; done\n"
                          "printf '#x\\ty\\tgene\\tcount\\tprobe_K1\\tprobe_P1\\n1\\t1\\tA\\t1\\t"
                          + first_label + "\\t0.5\\n' > \"$out.tsv\"\n")

    new, old = stand_in("v015", "3"), stand_in("v014", "")
    assert pr.keeps_labels(new) and pr.require(new, ["export-pmtiles"]) == new
    assert not pr.keeps_labels(old)
    msg = raises(lambda: pr.require(old, ["export-pmtiles"]), "older than v0.1.5")
    assert msg == (f"The punkst at {old} is older than v0.1.5 and loses the labels of molecules and cells in many "
                   "Datasets; update punkst to v0.1.5 or newer."), msg
    silent = executable(os.path.join(TMP, "silent", "punkst"), "#!/bin/sh\nexit 0\n")
    assert pr.keeps_labels(silent) and pr.keeps_labels(os.path.join(TMP, "no-punkst-here"))
    # a download of another release is passed over; one of this release, or one without RELEASE.txt, is used
    work = os.path.join(TMP, "work-release")
    bundled = executable(str(pr.bundled(work)))
    rel = os.path.join(work, "punkst", pr.RELEASE_FILE)
    assert pr.find(None, work, env={}) == bundled
    old_path = os.environ.get("PATH", "")
    os.environ["PATH"] = os.path.join(TMP, "empty")
    try:
        with open(rel, "w") as fh:
            fh.write("release\tv0.1.4\nfile\tx.tar.gz\n")
        assert pr.find(None, work, env={}) is None
        with open(rel, "w") as fh:
            fh.write(f"release\t{pr.release_tag()}\n")
        assert pr.find(None, work, env={}) == bundled
    finally:
        os.environ["PATH"] = old_path


def check_no_download_switch():
    """With ALLOW_DOWNLOAD False (cartoagent sets it) nothing is fetched: one sentence, no request."""
    old = os.environ.get("PATH", "")
    os.environ["PATH"] = os.path.join(TMP, "empty")
    pr.ALLOW_DOWNLOAD = False
    try:
        with environ():
            seen = []
            want = "cartoagent does not download punkst: run scripts/build-tools.sh punkst or set CARTOAGENT_PUNKST."
            for system, machine in (("Linux", "x86_64"), ("Darwin", "arm64")):
                msg = raises(lambda: pr.ensure(os.path.join(TMP, "never"), None, system=system, machine=machine),
                             "does not download punkst")
                assert msg == want, msg
            msg = raises(lambda: pr.download(os.path.join(TMP, "never"), tier="x86_64", glibc="2.35",
                                             opener=opener_for({}, seen)), "does not download punkst")
            assert msg == want and seen == [] and not os.path.exists(os.path.join(TMP, "never")), (msg, seen)
            # a punkst that is found is still used
            given = executable(os.path.join(TMP, "given2", "punkst"))
            assert pr.ensure(os.path.join(TMP, "never"), given) == given
    finally:
        pr.ALLOW_DOWNLOAD = True
        os.environ["PATH"] = old


class _Proxy:
    """A stand-in proxy on 127.0.0.1: records the first line of each request; answers a GET with 200 'via proxy'
    and a CONNECT (an https request) with 502."""

    def __init__(self):
        self.sock = socket.socket()
        self.sock.bind(("127.0.0.1", 0))
        self.sock.listen(4)
        self.lines = []
        self.thread = threading.Thread(target=self._serve, daemon=True)
        self.thread.start()

    @property
    def url(self):
        return f"http://127.0.0.1:{self.sock.getsockname()[1]}"

    def _serve(self):
        while True:
            try:
                conn, _ = self.sock.accept()
            except OSError:
                return
            with conn:
                data = b""
                while b"\r\n\r\n" not in data:
                    chunk = conn.recv(4096)
                    if not chunk:
                        break
                    data += chunk
                line = data.split(b"\r\n", 1)[0].decode("latin-1")
                self.lines.append(line)
                if line.startswith("CONNECT"):
                    conn.sendall(b"HTTP/1.1 502 Bad Gateway\r\nContent-Length: 0\r\n\r\n")
                else:
                    conn.sendall(b"HTTP/1.1 200 OK\r\nContent-Length: 9\r\nConnection: close\r\n\r\nvia proxy")

    def close(self):
        self.sock.close()


def check_download_proxy():
    """The download (urllib) goes through the proxy the environment names, as punkst does; NO_PROXY is honoured."""
    proxy = _Proxy()
    try:
        with environ(http_proxy=proxy.url, https_proxy=proxy.url, HTTP_PROXY=proxy.url, HTTPS_PROXY=proxy.url):
            assert pr._get("http://release.example.invalid/SHA256SUMS", timeout=10) == b"via proxy"
            try:
                pr._get("https://release.example.invalid/SHA256SUMS", timeout=10)
                raise AssertionError("the stand-in proxy refuses https")
            except pr._DownloadFailed:
                pass
        # without the HTTP version: Python 3.11 sends CONNECT as HTTP/1.0, later versions as HTTP/1.1
        assert [line.rsplit(" ", 1)[0] for line in proxy.lines[:2]] == [
            "GET http://release.example.invalid/SHA256SUMS", "CONNECT release.example.invalid:443"], proxy.lines
        n = len(proxy.lines)
        with environ(http_proxy=proxy.url, HTTP_PROXY=proxy.url, no_proxy="release.example.invalid",
                     NO_PROXY="release.example.invalid"):
            try:
                pr._get("http://release.example.invalid/SHA256SUMS", timeout=10)
            except pr._DownloadFailed:
                pass
        assert len(proxy.lines) == n, ("NO_PROXY ignored", proxy.lines)
    finally:
        proxy.close()


def check_command_lists():
    src = "https://example-bucket.s3.amazonaws.com/x/genes_all.pmtiles"
    assert pr.export_pmtiles_args(src, "out/p", box=(1, 2, 3.5, 4)) == [
        "export-pmtiles", "--in", src, "--tile-size", 500, "--out", "out/p",
        "--xmin", 1, "--ymin", 2, "--xmax", 3.5, "--ymax", 4]
    assert pr.export_pmtiles_args(src, "out/p", roi_file="r.geojson") == [
        "export-pmtiles", "--in", src, "--tile-size", 500, "--out", "out/p", "--extract-region-geojson", "r.geojson"]
    assert pr.export_pmtiles_args(src, "out/p") == ["export-pmtiles", "--in", src, "--tile-size", 500, "--out",
                                                    "out/p"]
    # zoom and the decimals are added only when asked for (roi_annotate.py asks)
    assert pr.export_pmtiles_args(src, "out/p", roi_file="r.geojson", zoom=17, coord_digits=3, prob_digits=6) == [
        "export-pmtiles", "--in", src, "--tile-size", 500, "--out", "out/p", "--extract-region-geojson", "r.geojson",
        "--zoom", 17, "--coord-digits", 3, "--prob-digits", 6]
    lists = executable(os.path.join(TMP, "lists", "punkst"),
                       "#!/bin/sh\necho 'Options:'\necho '  --coord-digits : digits'\necho '  --in [a-b], --zoom [-1]'\n")
    assert pr.options(lists, "export-pmtiles") == {"--coord-digits", "--in", "--zoom"}, pr.options(lists, "x")
    assert pr.options(os.path.join(TMP, "nothing"), "export-pmtiles") == set()
    assert pr.de_chisq_args("pb.tsv", "o.tsv", **pr.DECHISQ) == [
        "de-chisq", "--input", "pb.tsv", "--out", "o.tsv", "--min-fc", 1.5, "--max-pval", 1e-3, "--min-count", 10,
        "--min-count-per-feature", 100, "--neighbor-k", 0]
    # run: a failure names the command and the program's last lines
    fail = executable(os.path.join(TMP, "fail", "punkst"), "#!/bin/sh\necho 'No valid Polygon' >&2\nexit 3\n")
    msg = raises(lambda: pr.run(fail, ["export-pmtiles"]), "No valid Polygon")
    assert "remote file" not in msg, msg
    raises(lambda: pr.run(os.path.join(TMP, "nothing"), ["x"]), "could not be started")
    # stdout is shown when punkst wrote nothing on stderr
    quiet = executable(os.path.join(TMP, "quiet", "punkst"), "#!/bin/sh\necho 'said on stdout'\nexit 1\n")
    raises(lambda: pr.run(quiet, ["de-chisq"]), "said on stdout")


def check_remote_failure():
    """A failed remote read: punkst gets the session's certificate and proxy settings unchanged, and its own
    error lines reach the message, followed by what to check."""
    script = ("#!/bin/sh\necho \"progress line\"\n"
              "echo \"cert=$SSL_CERT_FILE bundle=$CURL_CA_BUNDLE proxy=$HTTPS_PROXY\" >&2\n"
              "echo \"error: open_source: cannot open PMTiles source $3: SSL certificate problem: unable to get local "
              "issuer certificate (curl error 60)\" >&2\nexit 1\n")
    fake = executable(os.path.join(TMP, "remote", "punkst"), script)
    src = "https://example-bucket.s3.amazonaws.com/x/genes_all.pmtiles"
    with environ(SSL_CERT_FILE="/certs/proxy-ca.pem", CURL_CA_BUNDLE="/certs/bundle.pem",
                 HTTPS_PROXY="http://proxy.invalid:3128"):
        msg = raises(lambda: pr.export_pmtiles(fake, src, os.path.join(TMP, "remote", "out"), box=(0, 0, 1, 1)),
                     "SSL certificate problem: unable to get local issuer certificate (curl error 60)")
    assert "cert=/certs/proxy-ca.pem bundle=/certs/bundle.pem proxy=http://proxy.invalid:3128" in msg, msg
    assert "punkst's own message about reading the remote file" in msg and "SSL_CERT_FILE" in msg, msg
    assert "older than the release" in msg, msg
    assert "progress line" not in msg, "stderr is shown, not stdout"


def check_release():
    """Needs network and Linux x86_64: the real release, and a 200 µm box of a public Dataset."""
    if not (os.environ.get("CARTOAGENT_LITE_NETWORK_TESTS") == "1" and pr.is_linux_x86_64()):
        return "  not run: release (needs Linux x86_64 and CARTOAGENT_LITE_NETWORK_TESTS=1)"
    work = os.path.join(TMP, "real")
    binary = pr.download(work)
    out = os.path.join(TMP, "real", "box")
    src = ("https://cartostore.s3.amazonaws.com/data/batch=2026_05/xenium-geo-public-dataset-collection/"
           "xenium-human-kidney-igan-bull2024-20260615-sc/genes_all.pmtiles")
    pr.export_pmtiles(binary, src, out, box=(800, 4300, 1000, 4500))
    with open(out + ".tsv") as fh:
        n = sum(1 for _ in fh) - 1
    assert n == 33677, n


CHECKS = [check_version, check_finder_order, check_tier, check_release_folder, check_pick_asset, check_glibc,
          check_download_and_checksum, check_unpack_layouts, check_stops, check_other_systems, check_require,
          check_no_download_switch, check_download_proxy, check_command_lists,
          check_remote_failure, check_release]


def main():
    try:
        for fn in CHECKS:
            said = fn()
            print(said or f"  ok: {fn.__name__[len('check_'):]}")
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    print(f"PASS tests/test_punkst_run.py ({len(CHECKS)} checks; {platform.system()})")


if __name__ == "__main__":
    main()
