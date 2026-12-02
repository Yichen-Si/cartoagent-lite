#!/usr/bin/env bash
# Link each skills/<name>/ into .agents/skills/, the folder where Codex (and other coding agents that follow the
# same layout) look for the skills of a repository. Claude Code needs no links: it loads skills/ through the plugin
# (.claude-plugin/). The links are relative and tracked, so a fresh clone has them already. Run this after adding,
# renaming or removing a skill; tests/test_agent_files.py fails when a skill has no link. Links whose skill is gone
# are removed; a real file or folder in .agents/skills/ is left alone.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="$ROOT/.agents/skills"
mkdir -p "$DEST"
made=0
kept=0

for d in "$ROOT"/skills/*/; do
  [[ -f "$d/SKILL.md" ]] || continue
  name="$(basename "$d")"
  target="../../skills/$name"
  if [[ -L "$DEST/$name" && "$(readlink "$DEST/$name")" == "$target" ]]; then
    kept=$((kept + 1))
    continue
  fi
  if [[ -e "$DEST/$name" && ! -L "$DEST/$name" ]]; then
    echo "[skills] .agents/skills/$name is a real file or folder, not a link; left as it is"
    continue
  fi
  ln -sfn "$target" "$DEST/$name"
  echo "[skills] linked .agents/skills/$name"
  made=$((made + 1))
done

for l in "$DEST"/*; do
  [[ -L "$l" ]] || continue
  if [[ ! -e "$l" ]]; then
    rm -- "$l"
    echo "[skills] removed dangling link .agents/skills/$(basename "$l")"
  fi
done

echo "[skills] .agents/skills: $((made + kept)) links ($made new or changed)"
