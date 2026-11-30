#!/usr/bin/env python3
# Provenance: authored for cartoagent-lite 2026-11-30 (punkst is the only outside program cartoagent-lite may
#   need; ADR 0022 of cartoagent). Transform: author. See PROVENANCE.tsv.
"""punkst is the only outside program cartoagent-lite runs. This test reads the code and the skills; it runs nothing.

It fails when
  - a Python file under cartoagent_lite/ or scripts/ starts a program other than punkst or Python itself
    (subprocess.run and its relatives, os.system, os.popen, os.exec*, os.spawn*), or starts one this test cannot
    name;
  - a command in a skill (a `bash` block of skills/**/*.md) starts with a program other than python3 or punkst;
  - a skill names pmpoint, the program lite used until 2026-11-30 (the ignored option --pmpoint-bin may be named).

The exceptions are listed here, each with its reason. A new one needs a line here, so it is a decision.

Run: python3 tests/test_only_punkst.py
"""

import ast
import glob
import os
import re
import sys
import tempfile

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)

STARTERS = {("subprocess", f) for f in ("run", "Popen", "call", "check_call", "check_output", "getoutput",
                                         "getstatusoutput")}
OS_STARTERS = ("system", "popen", "startfile")           # and every os.exec* and os.spawn*

# A program given as a variable: the variable names that hold punkst, and those that hold the Python that runs.
PUNKST_NAMES = {"binary", "punkst"}
PYTHON_NAMES = {"sys.executable", "a.python"}

# (file, program): why it may run although it is neither punkst nor Python.
PYTHON_EXCEPTIONS = {
    ("cartoagent_lite/baseline.py", "git"):
        "reads the committed copy of a table before a script overwrites it; without git the file on disk is used",
    ("scripts/equiv_home_check.py", "bash"):
        "a developer's comparison with an earlier script, not part of any skill",
}

# First words of a skill's command lines that are the shell's own, not programs.
SHELL_WORDS = {"for", "do", "done", "if", "then", "else", "fi", "test", "printf", "echo", "export", "cd", "[", "{", "}"}
SKILL_PROGRAMS = {"python3", "python", "punkst"}
# (skill, program): why a skill's command may start with it.
SKILL_EXCEPTIONS = {
    ("tissue-domains", "sbatch"):
        "the queue command of a SLURM server; the jobs it queues run punkst and Python (a server-only skill)",
}


def dotted(node):
    """`a.b.c` of a Name or Attribute node, else None."""
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        return ".".join([node.id] + parts[::-1])
    return None


def program_of(node, scope):
    """What a call's first argument starts: ('name', text) for a program named in the code, ('var', dotted name) for
    one held in a variable, ('unknown', source) otherwise. `scope`: the function the call is in."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return "name", node.value.split()[0] if node.value.split() else ""
    if isinstance(node, (ast.List, ast.Tuple)) and node.elts:
        return program_of(node.elts[0], scope)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):          # [program, ...] + more
        return program_of(node.left, scope)
    if isinstance(node, ast.Call) and dotted(node.func) == "str" and node.args:
        return program_of(node.args[0], scope)
    if isinstance(node, ast.JoinedStr):
        return "unknown", ast.unparse(node)
    name = dotted(node)
    if name is None:
        return "unknown", ast.unparse(node)
    if name in PUNKST_NAMES | PYTHON_NAMES:
        return "var", name
    # a local list such as `cmd = [program, ...]`: follow it once
    for sub in ast.walk(scope):
        if isinstance(sub, ast.Assign) and any(dotted(t) == name for t in sub.targets):
            return program_of(sub.value, sub)
    return "var", name


def started_programs(path):
    """[(line, kind, text)] of every program start in one Python file."""
    with open(path, encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), path)
    scopes = {}
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            for sub in ast.walk(fn):
                scopes[sub] = fn                       # the innermost function wins (walk order: outer first)
    out = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = dotted(node.func) or ""
        head, _, last = name.rpartition(".")
        is_start = (head.split(".")[-1], last) in STARTERS or (
            head.split(".")[-1] == "os" and (last in OS_STARTERS or last.startswith(("exec", "spawn"))))
        if not is_start:
            continue
        if not node.args:
            out.append((node.lineno, "unknown", ast.unparse(node)[:80]))
            continue
        kind, text = program_of(node.args[0], scopes.get(node, tree))
        out.append((node.lineno, kind, text))
    return out


def check_python():
    bad, seen = [], set()
    files = sorted(glob.glob(os.path.join(REPO_ROOT, "cartoagent_lite", "**", "*.py"), recursive=True)
                   + glob.glob(os.path.join(REPO_ROOT, "scripts", "**", "*.py"), recursive=True))
    assert len(files) > 40, "the Python files were not found"
    starts = 0
    for path in files:
        rel = os.path.relpath(path, REPO_ROOT).replace(os.sep, "/")
        for line, kind, text in started_programs(path):
            starts += 1
            if kind == "var" and text in PUNKST_NAMES | PYTHON_NAMES:
                continue
            if kind == "name" and os.path.basename(text) == "punkst":
                continue
            if kind == "name" and (rel, os.path.basename(text)) in PYTHON_EXCEPTIONS:
                seen.add((rel, os.path.basename(text)))
                continue
            if rel == "scripts/compare_roi_annotation.py" and (kind, text) == ("var", "pmpoint"):
                seen.add("compare")        # the comparison with pmpoint: runs only where a pmpoint is given
                continue
            bad.append(f"{rel}:{line} starts {text!r}")
    assert not bad, "a program other than punkst is started:\n  " + "\n  ".join(bad)
    unused = sorted(set(PYTHON_EXCEPTIONS) - {s for s in seen if s != "compare"})
    assert not unused, f"exceptions that no longer apply (remove them): {unused}"
    assert starts >= 6, f"only {starts} program starts were found; the scan is broken"
    # the scan sees what it should: a made-up file
    sample = ("import os, subprocess\n\ndef f(binary, tool):\n    subprocess.run([str(binary), 'x'])\n"
              "    cmd = ['curl', '-s', 'u']\n    subprocess.run(cmd)\n    os.system('pmpoint export')\n"
              "    subprocess.check_output([tool])\n")
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as fh:
        fh.write(sample)
    try:
        got = [(k, t) for _, k, t in started_programs(fh.name)]
    finally:
        os.unlink(fh.name)
    assert sorted(got) == sorted([("var", "binary"), ("name", "curl"), ("name", "pmpoint"), ("var", "tool")]), got


def commands_of(text):
    """The first word of every command in the bash blocks of a Markdown text."""
    words, block, pending = [], None, ""          # block: the language of the open code block, None outside one
    for line in text.splitlines():
        fence = re.match(r"\s*```(\S*)", line)
        if fence:
            block = fence.group(1) if block is None else None
            pending = ""
            continue
        if block not in ("bash", "sh", "shell", "console", ""):
            continue
        line = pending + line.strip()
        if re.match(r"^[A-Za-z_][A-Za-z0-9_]*=<[^>]*>$", line):     # VAR=<a placeholder with spaces>
            continue
        if line.endswith("\\"):
            pending = line[:-1] + " "
            continue
        pending = ""
        line = re.sub(r"\$\([^)]*\)", "X", line)           # $(...) is checked as its own command below
        for part in re.split(r"&&|\|\||[;|]|\bdo\b|\bthen\b", line):
            toks = part.split()
            while toks and re.match(r"^[A-Za-z_][A-Za-z0-9_]*=", toks[0]):
                toks = toks[1:]                             # VAR=value in front of a command
            if toks and not toks[0].startswith("#"):
                words.append(toks[0].strip('"'))
    return words


def check_skills():
    bad, seen = [], set()
    files = sorted(glob.glob(os.path.join(REPO_ROOT, "skills", "**", "*.md"), recursive=True))
    assert len(files) >= 12, "the skills were not found"
    n = 0
    for path in files:
        rel = os.path.relpath(path, REPO_ROOT).replace(os.sep, "/")
        skill = rel.split("/")[1]
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        if re.search(r"(?<!--)pmpoint(?!-bin)", text):
            bad.append(f"{rel} names pmpoint")
        for word in commands_of(text):
            n += 1
            base = os.path.basename(word)
            if base in SKILL_PROGRAMS or base in SHELL_WORDS or word.startswith(("<", "$", "-")):
                continue
            if (skill, base) in SKILL_EXCEPTIONS:
                seen.add((skill, base))
                continue
            bad.append(f"{rel}: a command starts with {word!r}")
    assert not bad, "a skill runs a program other than punkst:\n  " + "\n  ".join(bad)
    assert n >= 20, f"only {n} commands were found in the skills; the scan is broken"
    unused = sorted(set(SKILL_EXCEPTIONS) - seen)
    assert not unused, f"exceptions that no longer apply (remove them): {unused}"
    sample = "```bash\nLITE=x python3 a.py --x \\\n  --y && curl -s u | pmtiles show f\nfor d in 1 2; do sbatch j; done\n```\n"
    assert commands_of(sample) == ["python3", "curl", "pmtiles", "for", "sbatch", "done"], commands_of(sample)


def check_no_old_names():
    """The settings of the pmpoint days are gone: its variable everywhere, its finder, runner and module in the
    code."""
    hits = []
    variable = "CARTOAGENT_LITE_" + "PMPOINT"
    for pattern in ("cartoagent_lite/*.py", "scripts/**/*.py", "tests/*.py", "skills/**/*.md", "docs/*.md",
                    "README.md"):
        for path in sorted(glob.glob(os.path.join(REPO_ROOT, pattern), recursive=True)):
            with open(path, encoding="utf-8") as fh:
                text = fh.read()
            words = [variable]
            if pattern == "cartoagent_lite/*.py":
                words += ["resolve_pmpoint_bin", "def run_pmpoint", "cartoagent_lite.pmpoint",
                          "cartoagent_lite import pmpoint"]
            hits += [f"{os.path.relpath(path, REPO_ROOT)}: {w}" for w in words if w in text]
    assert not hits, hits
    assert not os.path.exists(os.path.join(REPO_ROOT, "cartoagent_lite", "pmpoint.py"))


def main():
    checks = (check_python, check_skills, check_no_old_names)
    for check in checks:
        check()
        print(f"  ok: {check.__name__[6:]}")
    print(f"PASS tests/test_only_punkst.py ({len(checks)} checks)")


if __name__ == "__main__":
    sys.exit(main())
