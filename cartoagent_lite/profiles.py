# Provenance: authored for cartoagent-lite 2026-10-27 (generalizable-gates sweep, user ruling "profile, not default";
#   docs/generalizable_gates.md, docs/gate_audit_1027.tsv). Transform: author. Pure stdlib.
"""Declared dataset profiles: every dataset-specific gate value with its provenance.

A profile is a directory of per-module JSON fragments::

    data/profiles/<name>/_meta.json      dataset, platform, panel, lattice_um
    data/profiles/<name>/<module>.json   one file per cartoagent-lite module (kit.json, peel.json, ...)

Each fragment maps a key to one entry::

    {"band_min": {"value": 20,
                  "provenance": "INHERITED: original domain_kit default, set on the P1 pup at 18 um",
                  "source": "cartoagent_lite/kit.py:176"}}

``provenance`` starts with one class word (case-insensitive) from the vocabulary of docs/generalizable_gates.md plus
PHYSICAL: TUNED, NULL, DECLARED, INHERITED, DRAFT, RULING, CONVENTION, PHYSICAL; free text may follow. ``source`` is a
file:line or a document. ``note`` is optional. Any other field is refused. Top-level fragment keys that start with "_"
are comments and are not loaded.

The merged profile is ``{module: {key: {"value", "provenance", "source"[, "note"]}}}``; the module name is the fragment's
file stem, so module groups add their own files without editing a shared one.

Conventions (docs/profiles.md):
  - ``Profile.get(module, key)`` returns the value or raises ``ProfileRequired`` naming ``module.key``: a value the run
    genuinely needs is never defaulted to the pup's.
  - ``Profile.get(module, key, default=UNMEASURED)`` is for optional detectors (gene lists, platform quirks). It returns
    the ``UNMEASURED`` sentinel, which the caller must report as UNMEASURED, never as "found none". ``UNMEASURED`` is the
    only default accepted: a literal default would reinstate a dataset constant with no provenance.
  - ``Profile.none()`` is the empty profile: a dataset with no profile gets no gene lists and refusals.

Resolution of ``load(name_or_path)`` never reads the current working directory for a NAME: a string with a path
separator, or starting with "." or "~", is a path; anything else is a profile name under this repo's data/profiles/.
There is no environment-variable fallback (it would be a silent default).
"""

import copy
import json
import math
import os
import re

PROFILES_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "profiles")

#: Provenance classes: docs/generalizable_gates.md "Value source" vocabulary, plus PHYSICAL (the sweep ruling).
PROVENANCE_CLASSES = ("TUNED", "NULL", "DECLARED", "INHERITED", "DRAFT", "RULING", "CONVENTION", "PHYSICAL")

ENTRY_REQUIRED = ("value", "provenance", "source")
ENTRY_OPTIONAL = ("note",)

_IDENT = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_REQUIRED = object()


class ProfileError(ValueError):
    """A profile directory or fragment is malformed, or a profile name does not exist."""


class ProfileRequired(LookupError):
    """A run needs a value the dataset's profile does not declare. Never caught to fall back to a default."""

    def __init__(self, profile_name, profile_path, module, key):
        self.profile_name, self.profile_path, self.module, self.key = profile_name, profile_path, module, key
        where = (os.path.join(profile_path, f"{module}.json") if profile_path
                 else f"data/profiles/<dataset>/{module}.json")
        msg = (f"profile '{profile_name}' does not declare required key '{module}.{key}': the dataset must declare it "
               f"(value, provenance, source) in {where}; cartoagent-lite uses no default for it (docs/profiles.md)")
        if profile_name == "none":
            msg += "; no profile was given -- pass --profile NAME|PATH or name \"profile\" in the config"
        super().__init__(msg)

    def __str__(self):
        return self.args[0]

    def __reduce__(self):                              # survives pickling out of a multiprocessing worker
        return (ProfileRequired, (self.profile_name, self.profile_path, self.module, self.key))


class _Unmeasured:
    """Sentinel for a detector whose inputs the dataset does not declare. Not falsy, not equal to None/0/False/[]:
    truth-testing it raises, so it cannot be read as 'found none'. Identity survives copy, deepcopy and pickle."""

    _instance = None

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __repr__(self):
        return "UNMEASURED"

    __str__ = __repr__

    def __bool__(self):
        raise TypeError("UNMEASURED has no truth value: test it with profiles.is_unmeasured() and report UNMEASURED, "
                        "never 'found none'")

    def __eq__(self, other):
        return other is self

    def __hash__(self):
        return hash("cartoagent_lite.profiles.UNMEASURED")

    def __reduce__(self):
        return "UNMEASURED"

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self


UNMEASURED = _Unmeasured()


def is_unmeasured(x):
    """True only for the UNMEASURED sentinel."""
    return x is UNMEASURED


def _no_dup_pairs(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ProfileError(f"duplicate key '{k}'")
        obj[k] = v
    return obj


def provenance_class(provenance):
    """The leading class word of a provenance string (upper-case), or None if it is not in PROVENANCE_CLASSES."""
    m = re.match(r"\s*([A-Za-z]+)", provenance or "")
    word = m.group(1).upper() if m else None
    return word if word in PROVENANCE_CLASSES else None


def _validate_entry(where, key, entry):
    if not isinstance(entry, dict):
        raise ProfileError(f"{where}: key '{key}' must be an object with {', '.join(ENTRY_REQUIRED)}; "
                           f"got {type(entry).__name__}")
    missing = [f for f in ENTRY_REQUIRED if f not in entry]
    if missing:
        raise ProfileError(f"{where}: key '{key}' is missing {', '.join(missing)}")
    unknown = sorted(set(entry) - set(ENTRY_REQUIRED) - set(ENTRY_OPTIONAL))
    if unknown:
        raise ProfileError(f"{where}: key '{key}' has unknown field(s) {', '.join(unknown)} "
                           f"(allowed: {', '.join(ENTRY_REQUIRED + ENTRY_OPTIONAL)})")
    def finite(v):                                     # json reads NaN / Infinity; a NaN bar compares False and opens its gate
        return all(map(finite, v.values() if isinstance(v, dict) else v)) if isinstance(v, (list, dict)) else \
            not (isinstance(v, float) and not math.isfinite(v))
    if not finite(entry["value"]):
        raise ProfileError(f"{where}: key '{key}' value {entry['value']!r} is not finite (null removes a gate; NaN / Infinity never)")
    for f in ("provenance", "source"):
        if not isinstance(entry[f], str) or not entry[f].strip():
            raise ProfileError(f"{where}: key '{key}' needs a non-empty {f} string")
    if provenance_class(entry["provenance"]) is None:
        raise ProfileError(f"{where}: key '{key}' provenance {entry['provenance']!r} must start with one of "
                           f"{', '.join(PROVENANCE_CLASSES)}")
    if "note" in entry and not isinstance(entry["note"], str):
        raise ProfileError(f"{where}: key '{key}' note must be a string")


def _read_fragment(path):
    try:
        with open(path) as fh:
            frag = json.load(fh, object_pairs_hook=_no_dup_pairs)
    except ProfileError as e:
        raise ProfileError(f"{path}: {e}") from None
    except json.JSONDecodeError as e:
        raise ProfileError(f"{path}: not valid JSON ({e})") from None
    if not isinstance(frag, dict):
        raise ProfileError(f"{path}: a fragment must be a JSON object of key -> entry")
    out = {}
    for key, entry in frag.items():
        if key.startswith("_"):
            continue                                   # comment key
        _validate_entry(path, key, entry)
        out[key] = entry
    return out


def _is_path(s):
    return os.sep in s or "/" in s or (os.altsep is not None and os.altsep in s) or s.startswith((".", "~"))


def available():
    """Names of the profiles under this repo's data/profiles/ (directories only)."""
    if not os.path.isdir(PROFILES_DIR):
        return []
    return sorted(d for d in os.listdir(PROFILES_DIR)
                  if os.path.isdir(os.path.join(PROFILES_DIR, d)) and not d.startswith("."))


class Profile:
    """A loaded profile. Construct with load(), load_dir() or Profile.none(); never mutate ``_data``."""

    def __init__(self, name, path, data):
        self.name = name
        self.path = path
        self._data = data

    @classmethod
    def none(cls):
        """The empty profile: every required key refuses, every optional detector is UNMEASURED."""
        return cls("none", None, {})

    def __repr__(self):
        return f"Profile({self.name!r}, path={self.path!r}, modules={self.modules()})"

    def modules(self):
        return sorted(self._data)

    def keys(self, module):
        return sorted(self._data.get(module, {}))

    def has(self, module, key):
        return key in self._data.get(module, {})

    def entry(self, module, key):
        """A copy of the full entry {value, provenance, source[, note]}; raises ProfileRequired if absent."""
        if not self.has(module, key):
            raise ProfileRequired(self.name, self.path, module, key)
        return copy.deepcopy(self._data[module][key])

    def get(self, module, key, default=_REQUIRED):
        """The declared value (a copy). Absent: raise ProfileRequired, or return UNMEASURED when default=UNMEASURED.
        No other default is accepted."""
        if default is not _REQUIRED and default is not UNMEASURED:
            raise TypeError(f"Profile.get('{module}', '{key}'): the only accepted default is profiles.UNMEASURED; "
                            f"a literal default ({default!r}) is an undeclared dataset constant -- declare it in the "
                            f"profile instead")
        if self.has(module, key):
            return copy.deepcopy(self._data[module][key]["value"])
        if default is UNMEASURED:
            return UNMEASURED
        raise ProfileRequired(self.name, self.path, module, key)

    def provenance(self, module, key):
        """The provenance string of a declared key; raises ProfileRequired if absent."""
        return self.entry(module, key)["provenance"]

    def source(self, module, key):
        """The source (file:line or document) of a declared key; raises ProfileRequired if absent."""
        return self.entry(module, key)["source"]

    def to_dict(self):
        """A deep copy of the merged {module: {key: entry}} mapping (for run manifests and logs)."""
        return copy.deepcopy(self._data)


def load_dir(path, name=None):
    """Load a profile directory: every <module>.json in it (README.md and other files ignored), merged by module."""
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isdir(path):
        raise ProfileError(f"profile directory not found: {path}")
    data = {}
    for fn in sorted(os.listdir(path)):
        full = os.path.join(path, fn)
        if not fn.endswith(".json") or not os.path.isfile(full):
            continue
        module = fn[:-len(".json")]
        if not _IDENT.match(module):
            raise ProfileError(f"{full}: fragment name '{module}' is not a module identifier")
        data[module] = _read_fragment(full)
    return Profile(name or os.path.basename(path.rstrip(os.sep)), path, data)


def load(name_or_path, base_dir=None):
    """Load a profile by NAME (data/profiles/<name>/ in this repo) or by PATH (a directory).

    None -> Profile.none(). A string with a path separator, or starting with '.' or '~', is a path; a relative path
    resolves against ``base_dir`` when given (a config file's directory), else the current directory. Anything else is a
    name; an unknown name raises ProfileError listing the profiles that exist. A Profile passes through unchanged."""
    if name_or_path is None:
        return Profile.none()
    if isinstance(name_or_path, Profile):
        return name_or_path
    if not isinstance(name_or_path, str) or not name_or_path.strip():
        raise ProfileError(f"profile must be a name or a path, got {name_or_path!r}")
    s = name_or_path
    if _is_path(s):
        p = os.path.expanduser(s)
        if not os.path.isabs(p) and base_dir is not None:
            p = os.path.join(base_dir, p)
        return load_dir(p)
    if s == "none":
        return Profile.none()
    d = os.path.join(PROFILES_DIR, s)
    if not os.path.isdir(d):
        raise ProfileError(f"no profile named '{s}' in {PROFILES_DIR}; available: {', '.join(available()) or '(none)'}"
                           f"; pass a directory path to load one from elsewhere")
    return load_dir(d, name=s)


#: The profile key holding a dataset's raw coordinate units per micrometre for the domain pipeline: the key
#: tissue_domains.load_config already resolves its units_per_um from. kit, peel, sections, qc_checks and tree_regions read the
#: same key through units_per_um() (home_check and stepview keep their own fragments' copies of the same value).
UNITS_PER_UM_KEY = ("thin_tier", "units_per_um")


def units_per_um(explicit, profile):
    """Coordinate units per micrometre: ``explicit`` (a flag / argument) wins; else the profile's thin_tier.units_per_um;
    neither -> ProfileRequired (no 1.0 default: on half-micrometre coordinates it would double every length). ``profile``: a
    name, path, Profile, None (the empty profile) or a module params dict carrying '_profile'. -> a finite float > 0."""
    if explicit is None:
        prof = profile["_profile"] if isinstance(profile, dict) and "_profile" in profile else load(profile)
        explicit = prof.get(*UNITS_PER_UM_KEY)
    if isinstance(explicit, bool) or not isinstance(explicit, (int, float)) or not math.isfinite(explicit) or not explicit > 0:
        raise ValueError(f"units_per_um must be a finite number > 0, got {explicit!r}")   # inf / nan refused (flag or profile)
    return float(explicit)


def from_config(cfg, config_path=None):
    """The profile a run config names under "profile" (a name or a path; a relative path resolves against the config
    file's directory). A config without "profile" gets Profile.none()."""
    base = os.path.dirname(os.path.abspath(config_path)) if config_path else None
    return load(cfg.get("profile"), base_dir=base)


def add_cli_arg(parser):
    """Add the standard --profile NAME|PATH option to an argparse parser (default: none = the empty profile)."""
    parser.add_argument("--profile", default=None, metavar="NAME|PATH",
                        help="declared dataset profile: a name under data/profiles/ or a profile directory "
                             "(default: none -- required values refuse, gene-dependent detectors report UNMEASURED)")
    return parser
