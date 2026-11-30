---
name: find-datasets
description: >
  Find and open spatial-omics Datasets in CartoStore: search by text, tissue, platform, organism or disease; open
  one by id, address or CartoScope link; list Samples, models (K) and layers; check genes on the panel; choose
  Sample, model and layer. Use for "which datasets have X", "find a kidney / Xenium dataset", "open this
  catalog", "what is in this dataset", "is gene X on the panel", "which model / K".
---

<!-- This file is kept in cartoagent-lite (skills/find-datasets/; lite/skills/find-datasets/ in a cartoagent
     checkout). A copy elsewhere is made by a build step: do not edit a copy. -->

# Find and open Datasets

CartoStore is the public store of spatial-omics Datasets that CartoScope shows. This skill finds a Dataset there,
says what it holds (its Samples, models, layers and genes), and helps the user choose the Sample, the model and the
layer that the next step will read. Nothing is written into CartoStore, and everything is read without an account.

**Commands.** If `reference/cartoagent.md` is in this folder, follow it. Otherwise follow `reference/lite.md`.
Each step below names what to do; the commands page gives the command for it.

**Where it runs.** Anywhere that can read CartoStore over https. A search reads two small index files (about
125 KB together); describing a Dataset reads its Catalog file and, when asked, its table of gene counts. No
program is needed besides Python.

## The words

- A **Dataset** is one tissue section (or one run) with its molecules, models and images. It has an id and an
  address: the `s3://` address of its **Catalog**, the file `catalog.yaml` that names every other file.
- A **Multi-sample dataset** is several **Samples** fitted together, so they share models and factor numbers. Its
  Catalog is a `multi-catalog.yaml`; each Sample is a Dataset of its own, with its own id and Catalog.
- A **Collection** is a list of separate Datasets (a platform's public data, a paper's data). Its Datasets share
  nothing: no model, no factor numbers. A Collection has no Catalog, so it cannot be opened; one of its members can.
- A **model** is one way the molecules were labelled; **K** is its number of labels (factors or clusters). A
  Dataset usually has several models. Each model belongs to a **family**:

  | Family | What the labels are | Read them as |
  |---|---|---|
  | `lda` (ids of the form `t<w>-f<K>`) | programs learned from the molecules on small hexagons, with no cell segmentation | transcriptional programs: often a cell type, sometimes a state, a part of a cell or a disease program |
  | `cell` | clusters of segmented cells | cell types as the segmentation reports them; mixed clusters are common |
  | `square` | clusters of square bins of a fixed size | cell types, mixed at the edges of the bins |
  | `external` | labels brought from elsewhere, for example clusters of a single-cell reference | cell types or programs, depending on the source: ask the user what it is |

- A **layer** is one model read per molecule. A model of segmented cells can have two layers, see step 4.

## 1 · Search

- Search by words and by tissue, platform, organism or disease. Parts of words count and case does not; every
  word given must be found.
- A row with a parent is a Sample of that Multi-sample dataset.
- Narrow the search to one Collection by its id or its display name. A name that fits several Collections, or
  only a near-duplicate such as a "(v0)" copy, is not guessed: show the ids and ask which.
- **Ask the user when several Datasets fit** (dates, versions, the same tissue from different labs). Show the id,
  the platform, the disease and the name of each, recommend one and say why, then wait.

## 2 · Links from CartoScope

- A **dataset link** (`https://<site>/dataset?uri=...`) names one Dataset: open it like an id.
- A **gallery link** (`.../datasets?collections=<name>` or `?platform=<p>`) names a Collection or a platform:
  search with it.
- A **Bookmark link** (`?bookmark=<id>`) names a saved view, not a Dataset. Ask for the dataset link or the id.

## 3 · Describe the Dataset

Show the Dataset before using it (commands page): its row of the index, its Catalog address, and its models with
family, K, layers and hexagon file. For a Multi-sample dataset the list of Samples comes first: stop there and ask
which Sample.

- **The hexagon file of a model** is the one the Catalog lists as `hex`. Older Catalogs list two instead:
  `hex_coarse` (hexagons that do not overlap) and `hex_fine` (hexagons that overlap). Then `hex_coarse` is used;
  `hex_fine` never is. `show` names the file with its key.

- Give the user the Catalog address with the id. The address is what later steps and other people need; an id
  alone can be reused for a new copy.
- **Factor names in a Catalog were written by an AI and reviewed by nobody.** Present them as draft names, and
  check them against the top genes before relying on one.
- **Check the genes before promising a result.** Ask whether each marker gene is on the panel. A gene that is not
  on the panel has no molecules: never assume a marker was measured. A panel of a few hundred genes often lacks
  the textbook marker of a cell type.
- A Catalog that lists no image of a kind (no H&E, no DAPI) has none: do not imply one.

## 4 · Choose the Sample, the model and the layer (ask the user)

- **Which Sample** of a Multi-sample dataset. For a comparison between conditions, confirm with the user which
  Sample is which condition; do not read it off the Sample's name alone.
- **Which model (K).** Several `lda` models of one Dataset are separate fits of the same molecules with a
  different K. Offer a small K for regions and overviews and a larger K for finer structure, and say with every
  result which K it used. The user chooses K.
- **Which layer.** "Cell types" with nothing added means the layer of the segmented cells. When the Dataset has
  several cell models or external models and the user has not said which one to use, ask.

| You want | Layer | Molecules covered | Notes |
|---|---|---|---|
| transcriptional programs | `<model>` (family `lda`) | nearly all | each molecule carries its three most likely factors |
| cell types as the segmentation reports them | `<cell model>-cell` | only molecules inside a clustered cell | each molecule takes the cluster of its cell |
| the same cell-type profiles, without the segmentation | `<cell model>` | nearly all | shows what segmentation alone changes, next to `<cell model>-cell` |
| clusters of square bins | `<square model>-cell` (family `square`) | nearly all, inside the tissue | cell types mix at the edges of the bins |
| labels brought from elsewhere | an `external` model | depends on the source | its top genes may not be on the panel; ask what the source is |

- Say how many of the molecules a layer covers whenever you report shares from it. A molecule with no label is
  missing; it is never a label of its own.
- Between Samples, prefer layers that cover nearly all molecules: the share of molecules inside cells differs
  from Sample to Sample and shifts every other share.

## Pitfalls

- The Samples of one Multi-sample dataset share factor numbers only for the models fitted on all of them together.
  A model fitted on one Sample alone (often the platform's own cell clustering) does not carry over.
- Two separate Datasets never share factor numbers, even with the same K: match their models first, then compare.
- A model can exist in only one copy of a tissue (for example external labels only in the Multi-sample fit).
  Describe each candidate Dataset before saying a model is missing.
- An id may be dated, and an older copy of the same tissue may still be listed. Say which copy you opened.
