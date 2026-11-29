# Provenance: authored for cartoagent-lite 2026-11-28 (Bookmark files).
#   Source: (new file, no source counterpart). Transform: author. Standard library only.
"""A small YAML reader and writer for the part of YAML that settings files and cartloader's catalog.yaml use.

cartoagent-lite has no dependency, so it does not use PyYAML. This module reads:

- block maps (`key: value`) and block lists (`- item`, `- key: value`), indented with spaces;
- plain scalars, typed the way PyYAML types them (null, true/false/yes/no/on/off, integers, floats with a dot),
  and quoted scalars ('single' and "double");
- `#` comments, `[]`, `{}`, a one-line list of scalars `[a, "b, c", 3]` and a one-line map of scalars
  `{kind: gene, id: PTPRC}` (no nesting).

Anything else (anchors and aliases, tags, `|` and `>` texts over several lines, lists or maps over several lines in
brackets, tabs used for indentation) raises `YamlError` naming the line, e.g. "line 12: this YAML form is not read
here (a multi-line text); write it on one line in quotes". A date is read as text (PyYAML would make it a date).

`dump(obj)` writes block style with two spaces, keys in the order of the dict and lists of scalars on one line;
`load(dump(x)) == x`, and PyYAML reads `dump(x)` to the same object.
"""

import json
import math
import re

__all__ = ["YamlError", "load", "dump", "loads_file"]


class YamlError(ValueError):
    """A YAML text this reader does not read; the message names the line."""


_NULL = {"", "~", "null", "Null", "NULL"}
_TRUE = {"true", "True", "TRUE", "yes", "Yes", "YES", "on", "On", "ON"}
_FALSE = {"false", "False", "FALSE", "no", "No", "NO", "off", "Off", "OFF"}
_INT = re.compile(r"[-+]?(?:0|[1-9][0-9_]*)")
_FLOAT = re.compile(r"[-+]?(?:[0-9][0-9_]*)\.[0-9_]*(?:[eE][-+][0-9]+)?|[-+]?\.[0-9][0-9_]*(?:[eE][-+][0-9]+)?")
_INF = re.compile(r"[-+]?\.(?:inf|Inf|INF)")
_NAN = re.compile(r"\.(?:nan|NaN|NAN)")
# forms PyYAML reads as numbers or dates that this reader does not type: refused when read, quoted when written
_OTHER_NUMBER = re.compile(r"[-+]?0b[0-1_]+|[-+]?0[0-7_]+|[-+]?0x[0-9a-fA-F_]+|[-+]?[0-9][0-9_]*(?::[0-5]?[0-9])+"
                           r"(?:\.[0-9_]*)?|=|<<")
_DATE = re.compile(r"[0-9]{4}-[0-9]{1,2}-[0-9]{1,2}(?:(?:[Tt]|[ \t]+)[0-9]{1,2}:[0-9]{2}:[0-9]{2}.*)?")
_KEY = re.compile(r"""^("(?:[^"\\]|\\.)*"|'(?:[^']|'')*'|[^"'#\[\]{},][^:]*?|[^"'#\[\]{},]):(?: +(.*)|$)""")


def _err(n, what):
    return YamlError(f"line {n}: {what}")


def _form(n, what):
    return _err(n, f"this YAML form is not read here ({what}); write it on one line in quotes")


def _plain(s, n):
    """A plain scalar typed as PyYAML would."""
    if s in _NULL:
        return None
    if s in _TRUE:
        return True
    if s in _FALSE:
        return False
    if _INT.fullmatch(s):
        return int(s.replace("_", ""))
    if _FLOAT.fullmatch(s):
        return float(s.replace("_", ""))
    if _INF.fullmatch(s):
        return -math.inf if s.startswith("-") else math.inf
    if _NAN.fullmatch(s):
        return math.nan
    if _OTHER_NUMBER.fullmatch(s):
        raise _err(n, f"the value {s} would be read as a number in another base or as a time; write it in quotes")
    return s


def _quoted(s, n):
    """(value, rest) for a scalar that starts with a quote."""
    q = s[0]
    i = 1
    while i < len(s):
        if q == '"' and s[i] == "\\":
            i += 2
            continue
        if s[i] == q:
            if q == "'" and i + 1 < len(s) and s[i + 1] == "'":
                i += 2
                continue
            break
        i += 1
    if i >= len(s):
        raise _err(n, "a quoted text is not closed on its line; write it on one line")
    body = s[:i + 1]
    if q == '"':
        try:
            val = json.loads(body)
        except ValueError:
            raise _err(n, f"the quoted text {body} uses an escape this reader does not know") from None
    else:
        val = body[1:-1].replace("''", "'")
    return val, s[i + 1:].strip()


def _split_flow(inner, n):
    """Items of a one-line flow list or map body, split on commas outside quotes."""
    items, buf, q, i = [], [], None, 0
    while i < len(inner):
        c = inner[i]
        if q:
            buf.append(c)
            if q == '"' and c == "\\" and i + 1 < len(inner):
                buf.append(inner[i + 1])
                i += 2
                continue
            if c == q:
                q = None
        elif c in "\"'" and not "".join(buf).strip():
            q = c
            buf.append(c)
        elif c == ",":
            items.append("".join(buf).strip())
            buf = []
        elif c in "[]{}":
            raise _form(n, "a list or map inside another")
        else:
            buf.append(c)
        i += 1
    if q:
        raise _err(n, "a quoted text is not closed on its line; write it on one line")
    last = "".join(buf).strip()
    if last or items:
        items.append(last)
    if items and items[-1] == "":
        items.pop()                                   # [a, b, ] as YAML allows
    if any(it == "" for it in items):
        raise _err(n, "a list or map in brackets has an empty item")
    return items


def _scalar(s, n):
    """A value written on one line: quoted, plain, [] / {} or a one-line flow list or map of scalars."""
    s = s.strip()
    if not s:
        return None
    c = s[0]
    if c in "\"'":
        val, rest = _quoted(s, n)
        if rest:
            raise _err(n, f"text after a quoted value: {rest}")
        return val
    if c == "[":
        if not s.endswith("]"):
            raise _form(n, "a list in brackets over several lines")
        return [_scalar(it, n) for it in _split_flow(s[1:-1], n)]
    if c == "{":
        if not s.endswith("}"):
            raise _form(n, "a map in braces over several lines")
        out = {}
        for it in _split_flow(s[1:-1], n):
            m = _KEY.match(it)
            if not m:
                raise _err(n, f"'{it}' in braces is not of the form key: value")
            k = _scalar(m.group(1), n)
            if k in out:
                raise _err(n, f"the key '{k}' is given twice")
            out[k] = _scalar(m.group(2) or "", n)
        return out
    if c in "&*":
        raise _form(n, "an anchor or alias")
    if c == "!":
        raise _form(n, "a tag")
    if c in "|>":
        raise _form(n, "a multi-line text")
    if c in "@`%":
        raise _err(n, f"a value cannot start with {c}; write it in quotes")
    if c == "-" and (len(s) == 1 or s[1] == " "):
        raise _form(n, "a list on the line of its key")
    return _plain(s, n)


def _strip_comment(line):
    """The line without a # comment (a # at the start or after a space, outside quotes)."""
    out, q = [], None
    for i, c in enumerate(line):
        if q:
            if c == q:
                q = None
        elif c in "\"'" and (i == 0 or line[i - 1] in " :-[{,"):
            q = c
        elif c == "#" and (i == 0 or line[i - 1] in " \t"):
            break
        out.append(c)
    return "".join(out).rstrip()


def _is_item(text):
    return text == "-" or text.startswith("- ")


def load(text):
    """The object a YAML text holds (dict, list, scalar or None for an empty text). Raises YamlError."""
    if text.startswith("﻿"):
        text = text[1:]
    lines = []
    for n, raw in enumerate(text.splitlines(), 1):
        body = _strip_comment(raw)
        if not body.strip():
            continue
        lead = body[:len(body) - len(body.lstrip())]
        if "\t" in lead:
            raise _err(n, "a tab is used for indentation; indent with spaces")
        if body in ("---", "...") or body.startswith("--- ") or body.startswith("%"):
            if body.startswith("%"):
                raise _form(n, "a directive")
            if body.startswith("--- "):
                raise _form(n, "a value on the document start line")
            if lines and body == "---":
                raise _form(n, "several documents in one file")
            continue
        lines.append([n, len(lead), body.strip()])
    pos = 0

    def block(ind):
        nonlocal pos
        if _is_item(lines[pos][2]):
            out = []
            while pos < len(lines) and lines[pos][1] == ind and _is_item(lines[pos][2]):
                n, _, t = lines[pos]
                rest = t[1:].strip()
                if not rest:
                    pos += 1
                    if pos < len(lines) and lines[pos][1] > ind:
                        out.append(block(lines[pos][1]))
                    else:
                        out.append(None)
                elif rest[0] not in "\"'[{" and _KEY.match(rest) and not _is_item(rest):
                    lines[pos] = [n, ind + 2 + (len(t) - 1 - len(t[1:].lstrip())) - 1, rest]
                    out.append(block(lines[pos][1]))
                elif _is_item(rest):
                    raise _form(n, "a list item that starts another list on its line")
                else:
                    out.append(_scalar(rest, n))
                    pos += 1
            return out
        out = {}
        while pos < len(lines) and lines[pos][1] == ind and not _is_item(lines[pos][2]):
            n, _, t = lines[pos]
            m = _KEY.match(t)
            if not m:
                if t[0] in "&*!|>":
                    raise _form(n, {"&": "an anchor or alias", "*": "an anchor or alias", "!": "a tag"}.get(
                        t[0], "a multi-line text"))
                if t.startswith("? "):
                    raise _form(n, "a complex key")
                raise _err(n, f"this line is not of the form key: value: {t}")
            k = _scalar(m.group(1), n)
            if isinstance(k, (list, dict)):
                raise _form(n, "a key that is a list or map")
            if k in out:
                raise _err(n, f"the key '{k}' is given twice")
            v = (m.group(2) or "").strip()
            pos += 1
            if v:
                out[k] = _scalar(v, n)
            elif pos < len(lines) and (lines[pos][1] > ind or (lines[pos][1] == ind and _is_item(lines[pos][2]))):
                out[k] = block(lines[pos][1])
            else:
                out[k] = None
        return out

    if not lines:
        return None
    if len(lines) == 1 and not _is_item(lines[0][2]) and not _KEY.match(lines[0][2]):
        return _scalar(lines[0][2], lines[0][0])
    result = block(lines[0][1])
    if pos != len(lines):
        n, ind, t = lines[pos]
        raise _err(n, "the indentation of this line does not fit the lines above it (a text over several lines "
                      "must be written on one line in quotes)")
    return result


def loads_file(path):
    """The object of a YAML file; a file whose name ends in .json is read with json."""
    with open(path, encoding="utf-8") as f:
        text = f.read()
    if str(path).lower().endswith(".json"):
        try:
            return json.loads(text)
        except ValueError as e:
            raise YamlError(f"line {e.lineno}: this JSON is not valid: {e.msg}") from None
    return load(text)


# ---------------------------------------------------------------- writing

_START = set("-?:,[]{}#&*!|>'\"%@`")


def _needs_quotes(s):
    if s == "" or s != s.strip() or s[0] in _START:
        return True
    if ": " in s or " #" in s or s.endswith(":") or "\n" in s or "\t" in s or "\r" in s:
        return True
    if any(c in s for c in ",[]{}"):
        return True                                   # safe in a one-line list and in block style alike
    if s in _NULL or s in _TRUE or s in _FALSE:
        return True
    if (_INT.fullmatch(s) or _FLOAT.fullmatch(s) or _INF.fullmatch(s) or _NAN.fullmatch(s)
            or _OTHER_NUMBER.fullmatch(s) or _DATE.fullmatch(s)):
        return True
    if any(ord(c) < 32 or 0x7F <= ord(c) <= 0x9F or c in "  ﻿" for c in s):
        return True
    return False


def _dump_scalar(v):
    if v is None:
        return "null"
    if v is True:
        return "true"
    if v is False:
        return "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return ".nan"
        if math.isinf(v):
            return ".inf" if v > 0 else "-.inf"
        r = repr(v)
        if "e" in r and "." not in r.split("e")[0]:
            a, b = r.split("e")
            r = f"{a}.0e{b}"
        if "e" in r and r.split("e")[1][0] not in "+-":
            a, b = r.split("e")
            r = f"{a}e+{b}"
        return r
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False) if _needs_quotes(v) else v
    raise TypeError(f"cannot write {type(v).__name__} as YAML")


def _is_scalar(v):
    return v is None or isinstance(v, (bool, int, float, str))


def _lines(obj, ind):
    pad = " " * ind
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if not isinstance(k, str):
                k = str(k) if isinstance(k, (int, float, bool)) and k is not None else k
            key = _dump_scalar(k)
            if _is_scalar(v):
                out.append(f"{pad}{key}: {_dump_scalar(v)}")
            elif isinstance(v, list) and all(_is_scalar(x) for x in v):
                out.append(f"{pad}{key}: [{', '.join(_dump_scalar(x) for x in v)}]")
            elif isinstance(v, (dict, list)) and not v:
                out.append(f"{pad}{key}: {'{}' if isinstance(v, dict) else '[]'}")
            elif isinstance(v, dict):
                out.append(f"{pad}{key}:")
                out += _lines(v, ind + 2)
            else:
                out.append(f"{pad}{key}:")
                out += _lines(v, ind + 2)
        return out
    if isinstance(obj, list):
        for v in obj:
            if _is_scalar(v):
                out.append(f"{pad}- {_dump_scalar(v)}")
            elif isinstance(v, (dict, list)) and not v:
                out.append(f"{pad}- {'{}' if isinstance(v, dict) else '[]'}")
            elif isinstance(v, list) and all(_is_scalar(x) for x in v):
                out.append(f"{pad}- [{', '.join(_dump_scalar(x) for x in v)}]")
            elif isinstance(v, dict):
                sub = _lines(v, ind + 2)
                sub[0] = f"{pad}- " + sub[0][ind + 2:]
                out += sub
            else:
                out.append(f"{pad}-")
                out += _lines(v, ind + 2)
        return out
    raise TypeError(f"cannot write {type(obj).__name__} as a YAML block")


def dump(obj):
    """YAML text for obj (dicts, lists, str, int, float, bool, None): block style, two spaces, keys in dict order,
    lists of scalars on one line. Ends with a newline."""
    if _is_scalar(obj):
        return _dump_scalar(obj) + "\n"
    if not obj:
        return ("{}" if isinstance(obj, dict) else "[]") + "\n"
    return "\n".join(_lines(obj, 0)) + "\n"
