# Provenance: extracted 2026-08-10 from earlier analysis code by the same author (not distributed).
#   Replaces the DATASETS / ZOOM / PMPOINT_BIN module globals of the original; the
#   registry VALUES moved verbatim into data/catalogs.json. Transform: author (loader
#   implements the DESIGN.md §3 registry contract).
"""Dataset catalog registry loader — the ONLY dataset registry in cartoagent-lite.

Resolution order (DESIGN.md §3), first hit wins:
  1. explicit ``path`` argument (CLI ``--catalogs``)
  2. ``CARTOAGENT_LITE_CATALOGS`` environment variable
  3. repo-default ``data/catalogs.json``, resolved relative to this module
     file — never the current working directory

Each catalog entry must define: ``catalog_id``, ``s3_base`` and/or
``http_base``, ``zoom``, ``decode_ids`` (``model_id -> {decode_id, n_factors}``,
where ``decode_id`` is a non-empty string and ``n_factors`` is the model's
factor count as a positive int — booleans are refused). A
``coordinate_frame`` note travels alongside (informational — not validated).
No credentials in the registry, ever.

Users overlay their own catalogs file (arg or env); they never
edit this repo's default.
"""

import json
import os

ENV_VAR = "CARTOAGENT_LITE_CATALOGS"

#: Fields every catalog entry must define (plus at least one of s3_base/http_base).
REQUIRED_FIELDS = ("catalog_id", "zoom", "decode_ids")

_REPO_DEFAULT = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "catalogs.json",
)


def resolve_catalogs_path(path=None):
    """Resolve which catalogs.json to read: explicit arg > env > repo default."""
    if path:
        return path
    env_path = os.environ.get(ENV_VAR)
    if env_path:
        return env_path
    return _REPO_DEFAULT


def _reject_duplicate_keys(pairs):
    """``json`` object_pairs_hook that errors on duplicate keys instead of
    silently keeping the last one (rejects duplicate catalog names)."""
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Duplicate key '{key}' in catalogs JSON")
        obj[key] = value
    return obj


def validate_catalog(name, cfg):
    """Validate one catalog entry against the DESIGN.md §3 registry contract."""
    if not isinstance(cfg, dict):
        raise ValueError(
            f"Catalog '{name}': entry must be an object, got {type(cfg).__name__}"
        )
    missing = [field for field in REQUIRED_FIELDS if field not in cfg]
    if "s3_base" not in cfg and "http_base" not in cfg:
        missing.append("s3_base|http_base")
    if missing:
        raise ValueError(
            f"Catalog '{name}' missing required field(s): {', '.join(missing)}"
        )
    if not isinstance(cfg["zoom"], int):
        raise ValueError(
            f"Catalog '{name}': zoom must be an integer, got {cfg['zoom']!r}"
        )
    if not isinstance(cfg["decode_ids"], dict):
        raise ValueError(
            f"Catalog '{name}': decode_ids must be an object mapping "
            "model_id -> {decode_id, n_factors}"
        )
    for model_id, entry in cfg["decode_ids"].items():
        decode_id = entry.get("decode_id") if isinstance(entry, dict) else None
        if not isinstance(decode_id, str) or not decode_id:
            raise ValueError(
                f"Catalog '{name}' decode entry '{model_id}': decode_id must be a "
                f"non-empty string, got {decode_id!r}"
            )
        n_factors = entry.get("n_factors")
        # `type(...) is int` on purpose: bool is a subclass of int, so an
        # isinstance check accepts `true` as the factor count 1.
        if type(n_factors) is not int or n_factors <= 0:
            raise ValueError(
                f"Catalog '{name}' decode entry '{model_id}': n_factors must be a "
                f"positive integer, got {n_factors!r}"
            )


def load_catalogs(path=None):
    """Load and validate the catalog registry.

    Returns {catalog_name: catalog_dict}. Raises ValueError on schema
    violations, duplicate catalog names, or duplicate catalog_id values.
    """
    resolved = resolve_catalogs_path(path)
    with open(resolved) as f:
        catalogs = json.load(f, object_pairs_hook=_reject_duplicate_keys)
    if not isinstance(catalogs, dict) or not catalogs:
        raise ValueError(f"{resolved}: expected a non-empty JSON object of catalogs")
    seen_ids = {}
    for name, cfg in catalogs.items():
        validate_catalog(name, cfg)
        cid = cfg["catalog_id"]
        if cid in seen_ids:
            raise ValueError(
                f"Duplicate catalog_id '{cid}' "
                f"(catalogs '{seen_ids[cid]}' and '{name}')"
            )
        seen_ids[cid] = name
    return catalogs


def get_catalog(name, path=None):
    """Return one catalog entry by name (same resolution order as load_catalogs)."""
    catalogs = load_catalogs(path)
    if name not in catalogs:
        raise KeyError(
            f"Catalog '{name}' not found in {resolve_catalogs_path(path)}; "
            f"available: {', '.join(sorted(catalogs))}"
        )
    return catalogs[name]
