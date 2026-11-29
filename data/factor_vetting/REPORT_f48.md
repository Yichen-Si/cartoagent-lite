# Factor vetting report — arm f48 (model t18-f48)

**Run**: 2026-08-14, cartoagent-lite port of the t18-f192 agentic vetting workflow (annotate → adversarial verify; verifier values final; single round, no auto-iteration).
**Sources**: `data/factor_vetting/verdicts_f48.tsv` (merged verifier-final verdicts), `local/factor_vetting/results/anchor_f48.md` (anchor map), `docs/factor_vetting.md` (workflow spec and caveats).
**Scope**: all territory evidence is the MODEL's view of composition, not measured in-situ counts (§7). Nothing here is upload-ready without human review.

## 1. Headline counts

| verdict | n | factors |
|---|---|---|
| RELIABLE-PROGRAM | 46 | F0–F45 |
| REAL-BUT-UNSTABLE | 0 | — |
| UNCERTAIN | 0 | — |
| NOISE | 2 | F46, F47 |

- **Verifier pass**: 48/48 rows upheld, **0 annotator–verifier class disagreements**. Two evidence-string nits were flagged (§6); neither changes a verdict or alias.
- **Alias changes surviving verification: 24 material renames** among the 46 reliable programs, plus 2 noise relabels (F46/F47 → NoiseResidualSlot). **22 current aliases stand as-is.**
  - 6 outright contradictions of the current alias: F8, F16, F17, F20, F21, F34.
  - 18 re-levelings/re-scopings, incl. 4 numbered placeholders given real names (F2, F5, F33, F44).
- **Confidence**: 39 high, 9 medium (F4, F12, F24, F29, F34, F35, F37, F40, F43), 0 low.
- **Stability is bimodal at this K**: lowest reliable xk_min 0.743 (F45) vs highest noise xk_min 0.137 (F47) — the rescue class is empty (§3).
- Five factors fall below the anchor mass gate yet vetted RELIABLE: F41 mesothelium, F42 mast cell, F43 kidney tubule, F44 sebaceous gland, F45 hypertrophic chondrocyte.

## 2. Alias changes (verifier-upheld material changes, sorted by mass descending)

All 24 rows are verdict RELIABLE-PROGRAM. Evidence leads with model mass fraction; "(medium)" marks capped confidence. The F46/F47 → NoiseResidualSlot relabels are in §4, not here. "—" = no credible competing identity.

| F | current | best alias | second-best | evidence (one line) |
|---|---|---|---|---|
| 0 | ExcitatoryNeuron | CNSNeuron | ExcitatoryNeuron | 7.7%; BRAIN 88.4%; pan-neuronal neuropil territory (Mapt:156, Stmn2:131, Tubb3:131) with no glutamatergic transporter in top-20; excitatory lift (Neurod2 12x; Foxg1 out of rebuilt lift top-20) unconfirmed by territory |
| 2 | Fibroblast_1 | TendonFasciaFibroblast | — | 6.6%; TENDON-FASCIA top class 32.4%; dense-CT territory (Col1a2:1262, Postn:218, Col14a1:132) + Scx/Thbs4/Col12a1 lift — placeholder under-names a localized program |
| 3 | ImprintedMesenchymalCell | ImprintedLocusProgram (H19/Igf2) | ImprintedMesenchymalCell | 5.1%; H19:2660 + Igf2:2167 (near half the composition) + Cdkn1c/Mest/Ndn/Plagl1, overlaying muscle CT — a pan-mesenchymal program, not a cell type |
| 4 | Pericyte | PerivascularInterstitialMesenchyme | Pericyte | 5.1%; diffuse container (eff_genes 1561, top gene Fstl1:106); mural support real but weak-valued (Pdgfrb:48, Col4a2:48) — reads broader than pericyte (medium) |
| 5 | Fibroblast_2 | DermalFibroblast | — | 4.8%; DERMIS 41.7% dominant; dermal CT territory (Col1a2:538, Lum:158) with concordant lift (Twist1 13x, Col7a1 12x, Lum 8x) |
| 7 | SkeletalMyocyte | ImmatureMyofiber | DifferentiatingMyocyte (Mymk/Myog fusion) | 4.1%; IMMATURE-MYOFIBER 33.5% + MUSCLE 32.5%; perinatal fiber territory (Myh8:505, Actc1:360) + fusion lift (Mymk 20x, Myog 18x) — the immature counterpart to F1/F39 |
| 8 | Spermatogonium | CyclingCells | — | 4.0%; pure cell-cycle territory (Hist2h2bb:360, Mki67:130, Top2a:79), zero germline genes; germline lift is artifact and P1 has no spermatogenesis; global attractor because proliferation is everywhere |
| 10 | AlveolarTypeICell | DistalLungParenchyma (AT1-led) | AlveolarTypeICell | 3.8%; LUNG 89.3%; AT1-led (Ager:72, Hopx:42) but lift spans AT2 (Lamp3 25x) + lung mesenchyme (Tbx4 22x; Wnt2 out of rebuilt lift top-20) — a tissue program, not one cell type |
| 16 | Oligodendrocyte | SchwannCell/PeripheralNerve | — | 2.0%; PNS not CNS: Schwann lift (Cldn19 45x, Gldn 35x, Dhh 32x, Sox10 38x), endoneurial-ECM territory, PERIPHERAL-NERVE top class, zero BRAIN share, no brain neighbours |
| 17 | Melanocyte | HairFollicleBulb (matrix/IRS + melanocyte) | Melanocyte | 1.7%; follicular keratinocytes lead territory (Krt28:138 top) with pigment secondary (Dct:53, Tyrp1:36); melanocyte genes top the lift only; skin-appendage clique 4.7–11.2x |
| 18 | AstrocyteProgenitor | RadialGlia/GlialProgenitor (VZ) | AstrocyteProgenitor | 1.6%; radial-glia/VZ territory (Fabp7:499, Ptprz1:157, Slc1a3:136); BRAIN-VENTRICULAR 35.3%; lift is pan-glial progenitor (Olig1 55x, Olig2 53x), broader than astrocyte lineage |
| 20 | Megakaryocyte | CyclingHematopoieticProgenitor | Megakaryocyte/MEP | 1.4%; S-phase progenitor territory (Mcm2, Pcna, Uhrf1, Dnmt1 + histones), NO Pf4/Vwf; MK genes lift-only (Mpl 52x, Itga2b 37x); LIVER 50.7%, F19 erythroblast 11.5x |
| 21 | LymphaticEndothelialCell | LargeVesselWall (arterial elastic + lymphatic) | LymphaticEndothelialCell | 1.4%; elastic wall first: Eln:667 (2.7x next gene, Fstl1:245) + Fbn1/Vwf; arterial lift Gja5/Gja4/Hey2 contradicts pure LEC; lymphatic program real but secondary (Ccl21a/b, Prox1, Flt4) — two non-capillary vessel types merged at K=48 |
| 23 | GabaergicInterneuron | PeptidergicNeurons (CNS + enteric) | GabaergicInterneuron | 1.2%; BRAIN 61.2% plus a real enteric wing (VISCERAL-SMOOTH-MUSCLE 5.6%, INTESTINE 3.2%, F38 SMC 2.3x); Vip 79x/Sst 76x + Slc17a7 41x contradict a purely GABAergic reading |
| 24 | PhotoreceptorPrecursor | RetinalProgenitor/ONBL (incl. photoreceptor precursors) | PhotoreceptorPrecursor | 1.18%; progenitor territory (Ccnd1:51, Msi1:45, Lmnb1:38) with ZERO photoreceptor genes in top-20; Crx/Nrl/Nr2e3 lift-only; RETINA-OUTER 41.3% (medium) |
| 29 | SalivaryGlandEpithelialCell | SecretoryExocrineEpithelium (incl. salivary) | SalivaryGlandEpithelialCell | 1.03%; salivary genes modest in territory (Wfdc18:47, Smgc:41) atop generic epithelium; classes span INTESTINE 19.6% + AERODIGESTIVE 17.4% + LUNG 9.7% — pan-exocrine (medium) |
| 33 | Keratinocyte_1 | SuprabasalKeratinocyte | — | 0.89%; suprabasal/cornification territory (Dsp:217, Dsg1b:84, Dsc1:70) + lift (Alox12b 97x); EPIDERMIS 33.9%; layer-specific name also disambiguates from F44 |
| 34 | ChoroidPlexusEpithelialCell | InnerEar/OticCapsule (periotic mesenchyme + head barrier epithelia) | ChoroidPlexus/RPE transport epithelium (merged minority component) | 0.88%; INNER-EAR 20.8% with NO brain-ventricular share and no Ttr; periotic/chondrogenic territory (Col9a2/3, Rbp1:127, Mdk:86); choroid-plexus/RPE genes lift-only — merged head container, otic-dominant (medium) |
| 35 | RetinalGanglionCell | InnerRetina (RGC + amacrine) | RetinalGanglionCell | 0.84%; inner-retina neurogenic territory (Sox4:88, Meis2:84, Pax6:53), no RGC-specific gene in top-20; lift carries RGC TFs AND an amacrine set (Tfap2d, Calb2, Th) (medium) |
| 36 | Osteoclast | ErosionFront (osteoclast-led resorptive niche) | Osteoclast | 0.83%; resorption enzymes embedded in front stroma (Mmp13:331, Serpine2:294, Tnc:169, Ctsk:131, Acp5:63; RANKL Tnfsf11 43x in lift); ENDOCHONDRAL-FRONT top class — niche program, osteoclast stays second |
| 39 | SkeletalMuscleCell | SlowTwitchMyofiber (type I) | NMJ/EndplateMyofiberDomain | 0.71%; slow-fiber territory (Myl2:378, Myh7:154, Tnnc1:110) + complete NMJ lift set (Chrnd/Chrna1/Musk/Colq; Chrna1:99, Ache:60 also in territory); rename also removes the collision with F1 |
| 40 | MesenchymalStromalCell | Cxcl12HighVisceralStroma (lamina propria/portal) | — | 0.67%; Cxcl12:505 (3.7x next gene) + lamina-propria Adamdec1:72; visceral class spread; junk lift ignored wholesale; global attractor, lowest reliable xk 0.769 (medium) |
| 43 | DistalConvolutedTubuleCell | KidneyTubule (distal-enriched) | DistalConvolutedTubuleCell | 0.33%; KIDNEY top 18.9%; pan-nephron TF lift (Pax8 302x, Lhx1 279x, Hnf1b 138x); distal-specific genes lift-side with small territory values — DCT alone over-specific at K=48 (medium) |
| 44 | Keratinocyte_2 | SebaceousGland | — | 0.23%; Krt79:581 + de-novo lipogenesis (Fasn:84, Far2:118, Elovl4:127, Msmo1:106); skin-appendage clique (F11 12.3x); placeholder is the wrong level |

Kept as-is (22): F1, F6, F9, F11, F12, F13, F14, F15, F19, F22, F25, F26, F27, F28, F30, F31, F32, F37, F38, F41, F42, F45.

## 3. Real-but-unstable factors — none

The rescue class is empty in this arm, and so is UNCERTAIN. Stability separated cleanly: every coherent factor sits well inside the stable band (lowest reliable xk_min: F45 0.743, F40 0.769, F37 0.823, F43 0.832), and both unstable containers (F46 0.135, F47 0.137) also fail neighbourhood coherence, which makes them NOISE, not rescues. This is consistent with coarse K: 48 large containers leave little room for real-but-unstable fragments.

## 4. Noise — F46 and F47 (residual attractor slots)

Both meet **both** noise criteria required by the rubric: (a) unstable container AND (b) incoherent/attractor-only company. Relabel both **NoiseResidualSlot**; never anchor to them; discount their appearances in every other factor's neighbour list (they are the #1 and #2 global attractors).

- **F46 (current "Macrophage" — contradicted; F22 is the real resident macrophage).** (a) xk_min 0.135, mass 0.0097%, eff_genes 32. (b) Top global attractor (28/48 top-8 lists); its own company is co-attractor F47 (6.6x, mutual) plus the diffuse visceral wing — attractor company does not count as coherence. Territory is a biologically impossible P1 mixture: germline Dazl:588/Adad2:193/Cyct:316, gastrulation Cer1:391/Sp5:521, cortical Tbr1:338/Neurod6:200, V(D)J Rag2:568, Mmp12:851 — no tissue co-expresses these. Class profile flat (LIVER 18.6% / INTESTINE 18.4%), near-identical to F47. (The TSV evidence string also lists Mesp1 in territory; that is a transcription slip — Mesp1 is lift-only, see §6.)
- **F47 (current "PurkinjeCell" — rests on Pcp2 alone amid junk).** (a) xk_min 0.137, mass 0.0097%, eff_genes 23. (b) #2 global attractor (26/48 lists), mutual citation with F46, remaining company is the same diffuse visceral wing. Territory impossible at P1: placental Plac9a:1239/Prl8a6:599, pluripotency Nanog:355, Purkinje Pcp2:340, parathyroid Pth:259, raphe Tph2:193, NK receptor Klra8:466 — mutually exclusive lineages in one list. Class flat (INTESTINE 17.5% / LIVER 16.6%), mirroring F46.

## 5. Focus region — factors with a skeletal / growth-plate role

Focus classes: CARTILAGE, HYPERTROPHIC-CARTILAGE, BONE, ENDOCHONDRAL-FRONT. The endochondral chain **F26 → F45 → F36 → F27** is recovered intact, with the strongest biological neighbour enrichments in the arm (F36–F45 19.6x; F45–F26 and F45–F36 14.2x; F36–F27 10.6x) in a model where reliable factors otherwise compress to roughly 1–3x.

**Core cartilage**
- **F26 Chondrocyte** (kept; high; mass 1.18%) — THE cartilage anchor: CARTILAGE 85.1%, focus_enrich 227.6; textbook resting/proliferative territory (Col9a3:591, Matn1:590, Acan:210, Hapln1:149, Fgfr3:78, Sox9:66). Igf2:461/H19:445 in its territory is the shared imprinted overlay (F3), not a contradiction.
- **F45 HypertrophicChondrocyte** (kept; high; mass 0.15%, sub-anchor by mass only) — Col10a1:1077 with prehypertrophic content in lift (Ihh 483x, Pth1r 48x, Frzb 72x); HYPERTROPHIC-CARTILAGE 13.0% + ENDOCHONDRAL-FRONT 9.5% + CARTILAGE 18.3%; conc_top1 0.907; xk_min 0.743, inside the stable band.

**Bone / resorption**
- **F36 → ErosionFront (osteoclast-led resorptive niche)** (renamed; high; mass 0.83%) — resorption battery (Mmp13:331, Mmp9:165, Ctsk:131, Mmp14:88, Acp5:63) embedded in front stroma (Serpine2:294, Tnc:169 at territory ranks 2–3), RANKL (Tnfsf11 43x) in lift; ENDOCHONDRAL-FRONT 9.6% + SKULL-BASE-OSSIFICATION 4.5%; focus_enrich 7.5. Osteoclast is the second-best (cell-type) reading.
- **F27 Osteoblast** (kept; high; mass 1.18%; second-best Osteocyte) — bone matrix + mineralization (Ibsp:274, Dmp1:130, Alpl:128, Bglap2:122, Runx2:39); lift extends into osteocyte markers (Dmp1 79x, Mepe 57x, Sost 37x), so the program spans osteoblast → osteocyte; BONE top class 17.7%; focus_enrich 9.2; the bone-forming terminus of the chain (F36 8.0x).

**Niche / signalling**
- No standalone growth-plate niche/signalling factor exists at K=48. The niche signal is folded into F36's front stroma (Serpine2/Tnc + RANKL) and into the perichondrial border:
- **F6 CraniofacialMesenchyme** (kept; high; mass 4.4%; second-best PerichondrialSkeletogenicMesenchyme) — skeletogenic patterning TFs in lift (Barx1 19x, Pax1 13x, Pax9 11x, Gsc 14x, Lhx8 15x); PERICHONDRIUM-CRANIOFACIAL 16.3% + CRANIOFACIAL-MESENCHYME 9.5%; borders the chain (F36 2.6x, F34 2.2x, F27 1.8x). Emphasis is craniofacial/skull-base rather than long-bone growth plate, and TENDON-FASCIA 12.5% argues some spread beyond it.

**Cross-tissue programs projecting in**
- **F8 CyclingCells** (ex-"Spermatogonium") — pan-tissue proliferation, legitimately present wherever cells divide, including proliferative cartilage; never read it as a skeletal identity.
- **F3 ImprintedLocusProgram (H19/Igf2)** — the imprinted overlay is visible inside cartilage territories (F26 Igf2:461/H19:445; F45 Cdkn1c:240).
- **Marrow contents = focus-region attractors, discount in focus_neighbour lists**: F9/F13 (vessels), F22 (macrophage), F28 (neutrophil), F30 (B cell) are genuine marrow/vascular residents inside the skeletal space, not growth-plate programs. The anchor map lists them — together with F36 itself, which sits at the centre of the focus region — as the attractors that contaminate focus company lists.
- **F34 InnerEar/OticCapsule** — its focus_enrich 2.66 comes from otic-capsule CARTILAGE (head cartilage), not the growth plate; cartilage class share alone does not make it growth-plate biology.
- F24 is **not** a focus player: the anchor map's "focus-region attractor" label on it is corrected by the verifier (§6) — it is a global attractor with only 6 focus appearances.

## 6. Flagged for human review

**Annotator–verifier class disagreements**: none. All 48 rows upheld; `class_disagreement = 0` throughout.

**Verifier nits (verbatim)**:
1. F24 was mislabeled a "focus-region attractor" in one evidence string — it is a GLOBAL attractor (16/48 global lists, only 6 focus appearances).
2. F46's evidence string lists Mesp1 as a territory gene when it is lift-only.

**Synthesis note** (found while cross-reading inputs): the anchor map quotes F21's Eln as "10x next gene" while the verdict TSV says 2.7x (Eln:667 vs Fstl1:245); the TSV is arithmetically consistent and, being verifier-final, governs.

**Medium-confidence calls (9)** — where the evidence is thin, and why:
- **F4** PerivascularInterstitialMesenchyme — diffuse container; mural identity rests on small per-10k values; Pericyte remains credible.
- **F12** SkeletalMyoblast (kept) — identity entirely lift-borne (Pax7 35x, Myf5 23x, Myod1 16x); territory is ambient muscle + imprinted; the diffuse-background reading is the genuine competitor.
- **F24** RetinalProgenitor/ONBL — cell-type genes lift-only; identity rests on class + neighbours rather than territory genes.
- **F29** SecretoryExocrineEpithelium — salivary support small in territory; program spans several visceral classes.
- **F34** InnerEar/OticCapsule — merged container; choroid-plexus/RPE components lift-only.
- **F35** InnerRetina — RGC/amacrine genes lift-side with small territory values.
- **F37** IntestinalEpithelialCell (kept) — weakest reliable container (xk_min 0.823, eff_genes 2287, conc_top1 0.241); mixed with pancreatic acinar and kidney tubule; its 126x lift list is junk-heavy — never quote it.
- **F40** Cxcl12HighVisceralStroma — lowest reliable xk (0.769); global attractor (13 lists); diffuse (conc_top1 0.179); junk lift ignored wholesale.
- **F43** KidneyTubule (distal-enriched) — distal specificity is lift-side only.

**Open identities / naming decisions for the human pass**:
- **F0**: pan-CNS vs Excitatory — the telencephalic reading rested on Foxg1, now out of the rebuilt lift top-20; excitatory-lineage lift remains (Neurod2/Neurod6/Fezf2) but the territory cannot confirm it at this K.
- **F10**: name level — AT1 cell vs distal-lung tissue program.
- **F21, F34**: merged containers with real minority components (lymphatic EC; choroid-plexus/RPE) — candidates to split at higher K; decide whether merged names are acceptable for upload.
- **F39**: SlowTwitchMyofiber vs NMJ/endplate domain — the complete NMJ set is in lift with Chrna1:99/Ache:60 in territory.
- **F41** (kept, MesothelialCell): the ciliated-airway lift block (Dnah5 149x, Foxj1 129x) has zero territory representation — a merged rare component to watch.
- **Naming convention**: several best aliases are PROGRAM names rather than cell types (F3, F8, F10, F36, F40); confirm house style before any alias upload, and confirm the F39 rename resolves the F1/F39 near-collision as intended.

## 7. Caveats

Stated plainly; every verdict above inherits all of these.

1. **Model-view territory — no measured in-situ counts.** `model_territory_top20` is the model's own expected composition, not measured transcripts; the original run's measured-count check is unavailable in this port, so every lift-vs-territory contradiction test is within-model only.
2. **xk is a validated proxy, not recovery.** No independent same-K refits exist here; xk is the cross-K best-match cos-sqrt-P against the catalog's own f96/f192 models. Validation on 186 prior-labeled f192 factors: spearman 0.907 against true recovery, RELIABLE-vs-NOISE AUC 1.000. It remains a proxy: near-uniform factors can fake-match across K (read xk with eff_genes), and the RBU-vs-NOISE line rests on neighbourhood coherence, not xk.
3. **31.4% of exported hex rows are unassigned to classes.** The 45-class partition covers 68.6% of all 745,745 exported hex rows (69.8% of distinct hexagons — the export duplicates many hexes at few-µm offsets; see docs/domain_partition.md). Class shares are fractions of the factor's TOTAL hexagon mass — UNASSIGNED is one of the buckets, NOT excluded; to read a share as a fraction of classified mass, divide by (1 − UNASSIGNED). UNASSIGNED-heavy profiles were treated as weak evidence only. [Corrected 2026-08-16: an earlier revision of this caveat said shares were computed "over that partial map", which inverts what `factor_evidence.py` computes.]
4. **Aliases are pending human review before any upload.** Verifier-final closes the automated round only; the lifecycle is proposed → accepted → uploaded, and nothing goes to CartoScope without human review. A second automated round is deliberately absent — it would rationalize round-1 labels; iterate only with human input.
5. **K=48 compression.** A factor at this K dominates its own hotspot, so neighbour enrichments compress and the f192 fixed-threshold company rules do not transfer; coherence was judged on the biological identity of the company at the observed scale. Where the evidence is thin — the nine medium-confidence factors, the merged containers, and anything resting on lift-side genes — this report says so rather than averaging it away.

## Erratum (2026-08-16 review round — corrections to this report's numbers; verdicts unchanged pending human review)

- **`lift_top20` used the wrong background** in `factor_evidence.py` (unweighted per-factor mean, not the count-weighted dataset composition; verified against pmpoint's own `TopGene_fc`). **Resolved — see the next section**; the lift numbers in this report are now re-derived from the rebuilt bundle.
- §5's baseline "reliable factors otherwise compress to roughly 1–3×" is wrong: the 46 reliable factors' top-neighbour enrichment has median 4.65× (mean 6.22×; 30/46 above 3×; 15 at ≥9.2×, F36's 19.6× included). F36→F45 19.6× is genuinely the arm maximum, but not against a 1–3× floor.
- §2/§6 call F40 the "lowest reliable xk (0.769)": that superlative is batch-scoped (the source TSV says so); arm-wide F45 0.743 is lower (§1/§3 have it right). §6's "F37 weakest reliable container" is territory-wise (eff_genes 2287, arm max), not xk-wise.
- F16 "zero BRAIN share" and F34 "NO brain-ventricular share": `class_shares` truncates to the top-5 classes above 0.5%, so the committed evidence only bounds BRAIN ≤ 1.8% (F16) and BRAIN-VENTRICULAR ≤ 2.9% (F34). The renames rest on the territory/neighbour evidence either way.
- Neighbour enrichment is directional: §5's "F36–F45 19.6x; F45–F26 and F45–F36 14.2x; F36–F27 10.6x" reads left→right (F36→F45 is 19.6×, F45→F36 is 14.2× — each figure belongs to the factor on the left).

## Erratum resolution (2026-08-16 — rebuild + re-derivation)

Closes the `lift_top20` background flag above. `evidence_t18-f48.tsv` was rebuilt with the count-weighted dataset composition as background and now carries `bundle_rev` (= 2 on all 48 rows; the flagged build left the column empty). **Every lift multiplier quoted in this report has been re-derived from the rebuilt bundle.** Territory, class-share and xk columns are unaffected by the fix and were not touched. The neighbour columns are **not** in that set: the same rebuild also carried the round-0/1.5 fixes in `factor_evidence.py`, which moved `neighbours` on 2 of 48 rows and `focus_neighbours` on 20, and shifted the counts in `attractors_t18-f48.tsv` with them. **The neighbour/company and attractor numbers quoted here have now been re-derived from the rebuilt files too: 35 values checked, 3 updated** — F24's focus appearances 4 → 6 (§5 and §6) and F40's global-attractor count 14 → 13 lists (§6). Every per-neighbour enrichment quoted in §2, §4, §5 and the errata is unchanged, no quoted neighbour left a list it is claimed to sit in, and the two rows whose company did move (F31, F32) are quoted nowhere. The other errata bullets above stand as written.

Two things to know when reading the new numbers. First, the old background was an unweighted mean over the 48 factors, so no multiplier could exceed 48x — which is why the junk-heavy lists sat pegged at exactly 48x; the count-weighted background removes that ceiling, so rare-gene factors rise (F46 Mesp1 48x → 10288x, F43 Pax8 48x → 302x) while factors built from common genes fall (F0 Neurod2 36x → 12x). Cross-factor comparison of multipliers was never meaningful and is less so now. Second, the gene sets themselves barely moved: **old-vs-new top-20 overlap has median 16/20, min 12/20, max 19/20 — no factor below 12.** The rebuild re-scaled multipliers far more than it replaced lift lists.

**Re-check of the lift-led and lift-only calls** — this records whether the evidence each call rested on still exists, and re-adjudicates nothing:

- **F0** CNSNeuron — **WEAKENED**. Foxg1 left the top-20, so the telencephalic leg of the §6 open identity is gone; excitatory content survives (Neurod2 12x, with Neurod6 13x and Fezf2 12x newly entering) but the whole list is now flat at 11–13x and discriminates less. If anything this favours the pan-CNS rename that was chosen.
- **F12** SkeletalMyoblast — **SURVIVES**. Pax7 35x is still rank 1, Myf5 23x and Myod1 16x still present; the six departures (Myog, Mstn, Vgll2, Casq1, Dlk1, Trdn) are not what the call rested on.
- **F24** RetinalProgenitor/ONBL — **SURVIVES**. Crx 85x / Nrl 85x / Nr2e3 81x still lead, with the progenitor TFs beside them (Vsx2 73x, Foxn4 68x, Rax 67x); only Ascl1 and Gnb3 dropped out. Still lift-only, as §6 says.
- **F34** InnerEar/OticCapsule — **SURVIVES**. Both legs intact: otic (Pou3f4 54x, Fbxo2 54x, Tbx18 43x, Zic1–4) and the minority choroid-plexus/RPE block (Mfrp 102x, Slc13a4 99x, Slc16a8 93x, Rgr 85x, Clic6 35x newly in). Rbp1 left the lift but remains a territory gene (Rbp1:127).
- **F35** InnerRetina — **SURVIVES**. Amacrine set (Th 118x, Calb2 79x, Tfap2d 64x) and RGC TFs (Barhl2 92x, Pou4f2 89x, Eomes 68x, Pou4f1 53x) both present; the four departures (Isl1, Scrt1, Crabp1, Syt6) are replaced by Lhx9/Six3/Chrnb3/Chat — the dual RGC + amacrine reading is unchanged.
- **F37** IntestinalEpithelialCell — **SURVIVES** as a never-quote list. 19/20 genes unchanged and the junk character is identical (Oc90, Nppa, Atp4b, D1Pas1); only the ceiling moved, 48x → 126x.
- **F39** SlowTwitchMyofiber / NMJ — **SURVIVES**. The complete NMJ set is still there and more prominent (Chrnd 68x, Colq 67x, Chrna1 59x, Musk 36x, plus Chrng 42x and Ache 61x), with Chrna1:99 / Ache:60 still in territory.
- **F40** Cxcl12HighVisceralStroma — **SURVIVES**, and the call was to ignore the lift wholesale. The list is still junk (Amelx, Tnp1, Prl8a2, Cyp19a1) at a 150x plateau; the identity rests on territory Cxcl12:505 + Adamdec1:72, untouched. Its 14/20 overlap is among the arm's lowest, which costs nothing to a call that quotes none of it.
- **F41** MesothelialCell — **SURVIVES**. The ciliated-airway block is intact and larger (Dnah5 149x, Foxj1 129x, plus Cfap65/Cfap44/Dnah12/Lrrc6/Pifo) and still has zero territory representation — the "merged rare component to watch" flag stands unchanged.
- **F43** KidneyTubule (distal-enriched) — **SURVIVES**, strengthened. Pan-nephron TFs (Pax8 302x, Lhx1 279x, Hnf1b 138x) plus distal-specific Kl 225x, Clcnkb 222x, Calb1 116x and Cldn16 118x newly entering; distal specificity is still lift-side only, as §6 says.
- **F46** NoiseResidualSlot (verifier nit 2) — **SURVIVES**. Mesp1 is still lift-only (10288x) and still absent from `model_territory_top20`, so the nit stands as written.

**Left for the human pass.** **F0 is the one WEAKENED call**: its §2 evidence line and its §6 open-identity note now rest on a different gene set than when they were written, which makes it the candidate for a targeted annotation re-run through the driver fan-out. Nothing is CONTRADICTED — no factor lost the genes its call was built on. Verdicts, aliases and confidences are untouched by this re-derivation and remain pending human review (§7.4).
