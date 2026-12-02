# cartoagent-lite: instructions for the agent

cartoagent-lite analyses spatial-omics Datasets that are deployed in CartoStore and shown in CartoScope. It is a
set of skills and the Python scripts they run. There is nothing to install and no command of its own. You are the
agent: the coding agent the user talks to (Codex, Claude Code or another one).

`<root>` below is the folder that holds this file. It also holds `skills/`, `cartoagent_lite/`, `js/`, `docs/`,
`runbooks/` and `data/`. When you were started in another folder, write these paths with the root in front.

## Skills

- A skill is the file `<root>/skills/<name>/SKILL.md`; its longer pages are in `skills/<name>/reference/`. The
  commands of a skill are in its `reference/lite.md`.
- The same folders are linked into `.agents/skills/`, where Codex looks. When your tool did not load a skill by
  itself, read the file yourself before you start.
- The skills: `find-datasets`, `define-regions`, `spatial-maps`, `marker-dotplot`, `compare-models`,
  `compare-conditions`, `compare-annotations`, `characterize-programs`, `gradient-profiles`, `annotate-factors`,
  `spatial-annotation`, `tissue-domains`, `section-identification`, `visium-hd`, `cartoscope-bookmark`,
  `cartoscope-roi-geojson`, `cartoscope-annotate-roi`, `cartoscope-burst-draw`, `cartoscope-xr-segmentation`.
  Start with `find-datasets` when the user names a Dataset.

## How to run a script

- `python3 <root>/cartoagent_lite/<script>.py --help` lists the options of a script. Run it the same way, with
  Python 3.11 or newer. Most scripts need numpy, scipy, pandas and matplotlib; a script says which package is
  missing and how to install it.
- A Dataset is given by its full catalog address, such as `s3://<bucket>/<path>/catalog.yaml`. The scripts read it
  over https without an account.
- The scripts need network access to `cartostore.s3.amazonaws.com` (the data) and, for punkst, to `github.com` and
  `release-assets.githubusercontent.com`. When a read fails because your tool blocks the network, stop and tell the
  user which host to allow. Do not work around it.

## Rules

- **Public data only.** Read public buckets anonymously. Never use AWS credentials, and never ask for any key.
- **Results stay local.** Never upload or publish anything: no S3 writes, no hosted pages, shared documents, gists
  or pastes, unless the user asks for that one item.
- **Never sign in for the user.** Work in CartoScope only in the user's own browser session; never type or read
  credentials. Before you upload, rename or delete ROIs, or save a Bookmark online, list what will change and wait
  for the user's yes (skill `cartoscope-roi-geojson`, *Rules for the user's browser*).
- **Names are drafts.** A name you give a factor, a cluster or a region is a draft until the user approves it in
  their own words. Say so wherever you show it.
- **Where files go.** Results go to one folder per request in the user's project (`--out-dir results/<what>`),
  working files to `--work work`. When you were started inside this repository, use `local/results/<what>` and
  `local/work`: git ignores `local/`. Never write into `skills/`, `cartoagent_lite/` or `data/` for an analysis.
- **punkst is found or downloaded by the scripts.** They look at `--punkst`, the variable `CARTOAGENT_PUNKST`,
  `<work>/punkst/` and `PATH`, and otherwise download the release build into `<work>/punkst/`. Do not install it
  another way. Where no punkst can run, the scripts that count molecules in regions read them with Python and say
  so in one line; the scripts that draw maps or run tests stop with one sentence: tell the user.
- **Use the script that makes the figure or table.** Write code of your own only for work no script does.
- **Look at every figure you make** before you report it. If you cannot view images, say so and give the path.
- **Report honestly.** Say what is a draft, a hypothesis or unverified, and check numbers against the tables.
- **Ask** when a choice is scientific or unclear (which Dataset, model, region or name): give the evidence and a
  recommendation, then wait.
- **git:** never commit, push, fetch or pull unless the user asks.

## When this folder is `lite/` inside a cartoagent checkout

cartoagent's own `AGENTS.md` (one folder up) comes first: use the `cartoagent` command and its rules there.

## Development

- Tests are standalone scripts: `python3 tests/test_<name>.py`. Each must pass on Python 3.11 with numpy, scipy,
  pandas, matplotlib and pyyaml, without network and without punkst.
- After adding, renaming or removing a skill run `scripts/link-skills.sh`. A skill's front matter holds `name`
  (the folder name) and `description`. `tests/test_agent_files.py` checks the links, this file and the plugin
  files of Claude Code (`.claude-plugin/`) and Codex (`.codex-plugin/`, `.agents/plugins/`).
