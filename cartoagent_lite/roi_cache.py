"""Store weighted Punkst ROI exports as complete, versioned file pairs."""

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import shutil
import ssl
import tempfile
from urllib.parse import quote, urlsplit
from urllib.request import Request, urlopen


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _geometry(obj):
    kind = obj.get("type")
    if kind == "FeatureCollection":
        return sorted((g for feature in obj["features"] for g in _geometry(feature)), key=_digest)
    if kind == "Feature" or (kind is None and "geometry" in obj):
        return _geometry(obj["geometry"])
    if kind == "MultiPolygon":
        return sorted(({"type": "Polygon", "coordinates": polygon} for polygon in obj["coordinates"]),
                      key=_digest)
    return [obj]


@lru_cache(maxsize=8)
def _build_digest(path, size, mtime_ns):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=1)
def _tls_context():
    context = ssl.create_default_context()
    # Python built against a private OpenSSL can lack the operating system's trust store.
    defaults = ssl.get_default_verify_paths()
    system_cas = Path("/etc/ssl/certs/ca-certificates.crt")
    if defaults.cafile is None and system_cas.is_file():
        context.load_verify_locations(cafile=system_cas)
    return context


def _source_version(src):
    if urlsplit(src).scheme not in {"s3", "http", "https"}:
        try:
            st = Path(src).stat()
            return [st.st_size, st.st_mtime_ns]
        except OSError:
            return None
    url = src
    if src.startswith("s3://"):
        parts = urlsplit(src)
        url = f"https://{parts.netloc}.s3.amazonaws.com{quote(parts.path, safe='/%=')}"
        if parts.query:
            url += "?" + parts.query
    try:
        with urlopen(Request(url, method="HEAD"), timeout=8, context=_tls_context()) as response:
            etag = response.headers.get("ETag")
            modified = response.headers.get("Last-Modified")
            length = response.headers.get("Content-Length")
            if etag or (modified and length):
                return [etag, modified, length]
    except (OSError, ValueError):
        pass
    return None


def request(source, geojson, models, binary, *, zoom=None, feature_field=None, count_field=None):
    binary = Path(shutil.which(str(binary)) or str(binary)).resolve()
    st = binary.stat()
    src = str(source)
    if urlsplit(src).scheme not in {"s3", "http", "https"}:
        src = str(Path(src).resolve())
    return {
        "schema": 1, "source": src, "geometry": _digest(_geometry(json.loads(Path(geojson).read_text()))),
        "models": [[str(name), int(k)] for name, k in models], "zoom": zoom,
        "feature_field": feature_field, "count_field": count_field,
        "build": _build_digest(str(binary), st.st_size, st.st_mtime_ns),
    }


def pmtiles_fields(spec):
    return [arg for field in ("feature", "count") if spec.get(f"{field}_field")
            for arg in (f"--pmtiles-{field}-field", spec[f"{field}_field"])]


def lookup(root, spec):
    folder = Path(root) / _digest(spec)
    try:
        manifest = json.loads((folder / "ready.json").read_text())
        generation = manifest["generation"]
        if Path(generation).name != generation or not generation.startswith("export-"):
            return None
        prefix = folder / generation / "molecules"
        if not all(prefix.with_suffix(s).is_file() for s in (".bin", ".index")):
            return None
        version = _source_version(spec["source"])
        if version is not None and manifest["archive_version"] == version:
            return prefix
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def create(root, spec, geojson, run, *, refresh=False, dry_run=False):
    if not dry_run and not refresh:
        cached = lookup(root, spec)
        if cached:
            return cached, True
    folder = Path(root) / _digest(spec)
    if dry_run:
        generation = folder / "export-DRY-RUN"
    else:
        folder.mkdir(parents=True, exist_ok=True)
        generation = Path(tempfile.mkdtemp(prefix="export-", dir=folder))
    prefix = generation / "molecules"
    cmd = ["export-pmtiles", "--binary", "--in", spec["source"], "--out", prefix,
           "--extract-region-geojson", geojson, "--pmtiles-factor-prefix",
           *(name for name, _ in spec["models"]), "--K", *(k for _, k in spec["models"]), *pmtiles_fields(spec)]
    if spec["zoom"] is not None:
        cmd += ["--zoom", spec["zoom"]]
    if dry_run:
        run(cmd)
        return prefix, False
    try:
        version = _source_version(spec["source"])
        run(cmd)
        if not all(prefix.with_suffix(s).is_file() for s in (".bin", ".index")):
            raise ValueError("Punkst did not produce both files of the weighted ROI")
        final_version = _source_version(spec["source"])
        if version is not None and final_version is not None and version != final_version:
            raise ValueError("The PMTiles archive changed during the ROI export")
        manifest = generation / "manifest.json"
        manifest.write_text(json.dumps({**spec, "archive_version": version if version == final_version else None,
                                        "generation": generation.name}, indent=2) + "\n")
        # The generation is immutable. Only the small ready file is replaced.
        ready = generation / "publish.json"
        ready.write_bytes(manifest.read_bytes())
        ready.replace(folder / "ready.json")
    except BaseException:
        shutil.rmtree(generation, ignore_errors=True)
        raise
    return prefix, False


def catalog_fields(config):
    return {name: config.get(f"pmtiles_{name}") for name in ("feature_field", "count_field")}


def cached_roi(binary, source, geo, models, work, *, fields=None, zoom=None):
    from . import punkst_run as pr

    root = Path(work) / "weighted-rois"
    if not root.is_dir() or not {"--in-bin", "--factor-model"} <= pr.options(binary, "tiles2rois"):
        return None
    try:
        return lookup(root, request(source, geo, models, binary, zoom=zoom, **(fields or {})))
    except (OSError, ValueError):
        return None
