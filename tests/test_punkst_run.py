#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-29 (regions in lite). Transform: author. Offline, standard
#   library only; one check reads the network and runs only on Linux x86_64 when asked (see check_release).
"""cartoagent_lite.punkst_run: the finder order, the CPU tier from /proc/cpuinfo texts, the release download with
its checksum (a made-up release served by a stand-in opener), the plain build after an illegal instruction, the stop
sentences, and the command lists for a box and for an ROI file.

Run: python3 tests/test_punkst_run.py
With CARTOAGENT_LITE_NETWORK_TESTS=1 on Linux x86_64 it also downloads the real release and exports a 200 µm box of
a public Dataset (33,677 molecules).
"""

import hashlib
import io
import os
import platform
import shutil
import stat
import sys
import tarfile
import tempfile
import urllib.error

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
sys.path.insert(0, REPO_ROOT)

from cartoagent_lite import punkst_run as pr  # noqa: E402

TMP = tempfile.mkdtemp(prefix="punkst-run-test-")
V3 = "processor\t: 0\nflags\t\t: fpu sse sse2 avx avx2 bmi1 bmi2 f16c fma movbe abm\n"
V4 = V3.replace("abm", "abm avx512f avx512bw avx512cd avx512dq avx512vl")
PLAIN = "processor\t: 0\nflags\t\t: fpu sse sse2 avx lzcnt\n"
NO_LZCNT = "flags\t\t: avx avx2 bmi1 bmi2 f16c fma movbe avx512f avx512bw avx512cd avx512dq avx512vl\n"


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


def check_tier():
    assert pr.cpu_tier(V4) == "x86_64-v4"
    assert pr.cpu_tier(V3) == "x86_64-v3"
    assert pr.cpu_tier(PLAIN) == "x86_64"
    assert pr.cpu_tier(NO_LZCNT) == "x86_64", "no lzcnt / abm: the plain build"
    assert pr.cpu_tier("") == "x86_64" and pr.cpu_tier(None) == "x86_64"
    assert pr.release_asset("Linux", "x86_64", V3) == "punkst-0.1.3-linux-x86_64-v3-glibc2.17.tar.gz"
    assert pr.release_asset("Linux", "x86_64", V4) == "punkst-0.1.3-linux-x86_64-v4-glibc2.17.tar.gz"
    assert pr.release_asset("Linux", "x86_64", "") == "punkst-0.1.3-linux-x86_64-glibc2.17.tar.gz"
    assert pr.release_asset("Darwin", "arm64", V4) is None
    assert pr.release_asset("Linux", "aarch64", V4) is None


def tarball(top="punkst-0.1.3-linux-x86_64-glibc2.17", extra=None):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        for name, data, mode in [(f"{top}/bin/punkst", b"#!/bin/sh\nexit 0\n", 0o755),
                                 (f"{top}/lib/libz.so.1", b"lib", 0o755), (f"{top}/README.txt", b"r", 0o644)] + \
                                (extra or []):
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


def opener_for(files, seen):
    def opener(req, timeout=None):
        url = req.full_url
        seen.append(url.rsplit("/", 1)[-1])
        name = url.rsplit("/", 1)[-1]
        if name not in files:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        return _Resp(files[name])
    return opener


def check_download_and_checksum():
    plain = pr.asset_name("x86_64")
    v3 = pr.asset_name("x86_64-v3")
    data_plain, data_v3 = tarball(), tarball("punkst-0.1.3-linux-x86_64-v3-glibc2.17")
    sums = (f"{hashlib.sha256(data_plain).hexdigest()}  {plain}\n"
            f"{hashlib.sha256(data_v3).hexdigest()}  {v3}\n").encode()
    notes = []
    # a good download: unpacked without the top folder, run once
    work = os.path.join(TMP, "dl1")
    seen = []
    path = pr.download(work, asset=plain, opener=opener_for({pr.SUMS: sums, plain: data_plain}, seen),
                       note=notes.append, runner=lambda b: (True, 0, ""))
    assert path == str(pr.bundled(work)) and os.path.isfile(path) and os.access(path, os.X_OK)
    assert os.path.isfile(os.path.join(work, "punkst", "lib", "libz.so.1"))
    assert seen == [pr.SUMS, plain], seen
    assert any("matches" in n for n in notes), notes
    # a tarball that does not match SHA256SUMS is refused and not unpacked
    work = os.path.join(TMP, "dl2")
    bad = (f"{'0' * 64}  {plain}\n").encode()
    raises(lambda: pr.download(work, asset=plain, opener=opener_for({pr.SUMS: bad, plain: data_plain}, []),
                               note=notes.append, runner=lambda b: (True, 0, "")), "does not match")
    assert not os.path.exists(os.path.join(work, "punkst"))
    raises(lambda: pr.check_sum(b"x", "other.tar.gz", sums.decode()), "names no other.tar.gz")
    # an illegal instruction on the v3 build: the plain build is fetched once
    work = os.path.join(TMP, "dl3")
    seen, runs = [], []

    def runner(b):
        runs.append(open(b).read())
        return (False, -4, "Illegal instruction") if len(runs) == 1 else (True, 0, "")
    pr.download(work, asset=v3, opener=opener_for({pr.SUMS: sums, v3: data_v3, plain: data_plain}, seen),
                note=notes.append, runner=runner)
    assert seen == [pr.SUMS, v3, pr.SUMS, plain], seen
    # a build that fails otherwise is a stop, and its folder is removed
    work = os.path.join(TMP, "dl4")
    raises(lambda: pr.download(work, asset=plain, opener=opener_for({pr.SUMS: sums, plain: data_plain}, []),
                               note=notes.append, runner=lambda b: (False, 127, "not found")),
           "does not run on this machine")
    assert not os.path.exists(os.path.join(work, "punkst"))
    # a tarball with an entry outside its folder is refused
    evil = tarball(extra=[("punkst-0.1.3-linux-x86_64-glibc2.17/../../evil", b"x", 0o644)])
    raises(lambda: pr.unpack(evil, os.path.join(TMP, "dl5", "punkst")), "not a plain file")
    assert not os.path.exists(os.path.join(TMP, "evil"))


def check_stops():
    old = os.environ.get("PATH", "")
    os.environ["PATH"] = os.path.join(TMP, "empty")
    saved = os.environ.pop(pr.ENV, None)
    try:
        work = os.path.join(TMP, "stop")
        msg = raises(lambda: pr.ensure(work, None, note=lambda m: None, system="Darwin", machine="arm64"),
                     "has no build")
        assert msg == ("Reading the molecules of a Dataset needs punkst, and none was found; this machine is Darwin "
                       "arm64, for which punkst v0.1.3 has no build. Install punkst and set CARTOAGENT_LITE_PUNKST to "
                       "it, or run this in a Linux x86_64 session."), msg

        def offline(url_req, timeout=None):
            raise urllib.error.URLError("Name or service not known")
        msg = raises(lambda: pr.ensure(work, None, note=lambda m: None, system="Linux", machine="x86_64",
                                       downloader=lambda w, note: pr.download(
                                           w, asset=pr.asset_name("x86_64"), opener=offline, note=note)),
                     "did not answer")
        assert msg.endswith("the download from github.com did not answer (Name or service not known); allow that "
                            "host or set CARTOAGENT_LITE_PUNKST."), msg
    finally:
        os.environ["PATH"] = old
        if saved is not None:
            os.environ[pr.ENV] = saved


def check_command_lists():
    src = "https://example-bucket.s3.amazonaws.com/x/genes_all.pmtiles"
    assert pr.export_pmtiles_args(src, "out/p", box=(1, 2, 3.5, 4)) == [
        "export-pmtiles", "--in", src, "--tile-size", 500, "--out", "out/p",
        "--xmin", 1, "--ymin", 2, "--xmax", 3.5, "--ymax", 4]
    assert pr.export_pmtiles_args(src, "out/p", roi_file="r.geojson") == [
        "export-pmtiles", "--in", src, "--tile-size", 500, "--out", "out/p", "--extract-region-geojson", "r.geojson"]
    assert pr.export_pmtiles_args(src, "out/p") == ["export-pmtiles", "--in", src, "--tile-size", 500, "--out",
                                                    "out/p"]
    assert pr.de_chisq_args("pb.tsv", "o.tsv", **pr.DECHISQ) == [
        "de-chisq", "--input", "pb.tsv", "--out", "o.tsv", "--min-fc", 1.5, "--max-pval", 1e-3, "--min-count", 10,
        "--min-count-per-feature", 100, "--neighbor-k", 0]
    # run: a failure names the command and the program's last lines
    fail = executable(os.path.join(TMP, "fail", "punkst"), "#!/bin/sh\necho 'No valid Polygon' >&2\nexit 3\n")
    raises(lambda: pr.run(fail, ["export-pmtiles"]), "No valid Polygon")
    raises(lambda: pr.run(os.path.join(TMP, "nothing"), ["x"]), "could not be started")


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


CHECKS = [check_finder_order, check_tier, check_download_and_checksum, check_stops, check_command_lists,
          check_release]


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
