# FICTURE2 t18-f192 — Final Factor Annotation (post-adversarial verification)

**Dataset:** P1 neonatal mouse pup, sagittal FFPE, Xenium Prime 5K (5010 genes); FICTURE2 LDA, K=192, 18 µm hexagons. Whole-pup section.
**Evidence base:** `evidence_bundle.tsv` (192 rows), `organ_minor_factors.tsv` (14 organ ROIs), 12 independent FICTURE2 re-fits for `recovery`.
**Process:** every factor annotated once, then adversarially re-verified against the raw columns. Verdicts and aliases below are the **verifier's** corrected values, not the annotator's proposals.

---

## 1. HEADLINE COUNTS

### Verdict classes (n = 192)

| Verdict | n | % | Meaning |
|---|---|---|---|
| **RELIABLE-PROGRAM** | 121 | 63.0% | Reproducible container + coherent territory + coherent neighbourhood |
| **REAL-BUT-UNSTABLE** | 18 | 9.4% | Low `recovery`, but coherent territory *and* coherent neighbourhood — real biology in an unstable container |
| **UNCERTAIN** | 14 | 7.3% | Not demonstrably noise, not resolvable from these columns |
| **NOISE** | 39 | 20.3% | Low recovery **and** incoherent/attractor-only neighbourhood (incl. 6 empty slots) |

**139/192 (72%) of factors carry usable biology** (RELIABLE + REAL-BUT-UNSTABLE).

### Verification outcome

| | n | % |
|---|---|---|
| Annotation upheld as written | 143 | 74.5% |
| Material defect found by verifier | **49** | **25.5%** |
| — of which the **verdict class** changed | 4 | F64 (UNC→RP), F120 (RBU→UNC), F169 (↑RBU), F180 (RBU→UNC) |
| — of which only the alias and/or supporting evidence was corrected | 45 | |

Recurring annotator failure modes caught by verification, in order of frequency: **(e)** encoding a lift-only gene into the alias after correctly flagging it as lift-only (≈19 cases: F10, F13, F38, F52, F54, F66, F72, F74, F79, F83, F85, F89, F93, F96, F111, F112, F164 …); **false or fabricated supporting statistics** (≈10: F5, F22, F84, F110, F126, F150, F162, F168, F170, F181); **noise-tier factors cited as biological company** (F12, F74, F75, F84, F111, F112, F164, F180); **growth-plate role over-read (d)** (F30, F70, F84, F121, F135, F152); **selectively-quoted neighbour lists** (F11, F46, F52, F59, F131, F164, F169).

### Alias changes

- **11 aliases stand verbatim**: F30, F47, F50, F57, F62, F73, F77, F88, F94, F95, F113.
- **181 aliases change.** 39 of these are NOISE / empty-slot placeholders (§4); **142 are substantive biological alias updates** (§2).
- **≈45 currently-shipped aliases name the wrong cell type outright** (not merely imprecise) — e.g. F31 TuftCell→basal keratinocyte, F61 & F86 Cardiomyocyte→skeletal myofiber, F84 & F90 Hepatocyte→OxPhos program / stellate cell, F83 CartilageMatrixCol9→periskeletal mesenchyme (and GP-*depleted*), F119 RetinalPigmentEpithelium→renal tubule, F126 GermCell→gut mesenchyme, F79 CiliatedCell→broad airway/tubular epithelium, F60 **M-phase→S-phase-coupled histone supply**.
- **47/192 (24%) currently ship a confident cell-type name for a factor that is NOISE, empty, or UNRESOLVED** — including 8 that are anatomically impossible or absent at P1: Spermatocyte (F185), SertoliCell (F156), Oocyte (F144, F154), GermCell (F105, F139, F153), Trophoblast (F97, F148, F158), Gonadotrope (F166).

---

## 2. ALIAS CHANGES (verified) — sorted by mass descending

Verdict codes: **RP** = RELIABLE-PROGRAM, **RBU** = REAL-BUT-UNSTABLE, **UNC** = UNCERTAIN. **†** = the annotator's original write-up was overturned here; the alias shown is the verifier's correction.
NOISE renames (39) are in §4. `mass` = % of total transcript mass; `rec` = median cross-fit recovery.

| Factor | mass % | rec | Current alias | Verified alias | V | Evidence (one line) |
|---|---|---|---|---|---|---|
| F0 | 3.288 | 0.966 | Imprinted-growthmetabolic | H19-Igf2-ImprintedLocusProgram | RP | Igf2/H19 dominate territory everywhere; gp_enrich 0.63 — an ambient imprinted module, not a cell type |
| F1 | 3.155 | 0.972 | Fibroblast | Igf2-high PerinatalInterstitialFibroblast | RP | eff_genes 415, no organ >2%; generic perinatal interstitium, Igf2-driven |
| F2 | 2.717 | 0.973 | SkeletalMuscleCell | FastTwitch-Myh1-Myofiber | RP | Myh1 fibre-type call; Rib Cage 8.9% (intercostals) |
| F3 | 2.671 | 0.932 | RNAprocessingChromatinAccessibility | AmbientBroadNuclearTranscript-Background (NOT a cell type) | RP | eff_genes 1466, conc_top1 0.179, present in every organ — reproducible ambient floor |
| F4 | 2.427 | 0.965 | CollagenousMatrixProgram | FibrillarCollagenI-DenseConnectiveTissueMatrix (tendon/perichondrium-biased) | RP | Col1a1 3412 / Col1a2 2136; Backskin 5.2%, gp 1.17 |
| F5† | 2.405 | 0.968 | Fibroblast | DermalFibroblast (Lum/Thbs2/Osr2/Tgfbr3) — reticular-vs-papillary UNRESOLVED | RP | Backskin 18.3% + mutual F14 edge (8.7/10.3) prove dermal; no reticular-specific marker exists in territory or lift |
| F6 | 2.341 | 0.961 | CraniofacialMesenchyme | EmbryonicMesenchyme-Igf2high (regional identity UNVERIFIED) | RP | eff 973, top organ only 1.1% — no evidence for a craniofacial restriction |
| F7 | 2.331 | 0.921 | MesenchymalCell | Col6-high InterstitialFibroblast (basement-membrane associated) | RP | Col6a1/2/3 + BM components measured; Backskin 14.3% |
| F8 | 2.274 | 0.985 | Hepatocyte | FetalNeonatalHepatocyte (Afp-high) | RP | Liver-1 77.0%; best lift↔territory concordance in the model (16/20) |
| F9 | 2.188 | 0.952 | SkeletalMuscleCell | GlycolyticMetabolic-MyofiberProgram | RP | Glycolytic enzymes on a myofiber background — a metabolic state, not a fibre type |
| F10† | 1.996 | 0.981 | ExcitatoryNeuron | ImmatureAxonogenicNeuron-Dpysl3high (brain; subtype/lineage UNRESOLVED) | RP | Neurod6/Foxg1 lift-only; territory Dpysl3/Dcx/Tubb3/Crmp1 = generic axonogenesis. Brain 83.4% |
| F11† | 1.915 | 0.901 | Fibroblast | Lepr+Lox ReticularFibroblast (dermal-dominant; marrow-stromal/CAR-like only conditionally) | RP | 8/8 global neighbours dermal, Backskin 9.1%, gp_enrich 0.31; Cxcl12 is shared marrow signal, not F11's |
| F12† | 1.901 | 0.953 | ChromatinNuclearMaintenance | Chaperonin(CCT)-RNAprocessing AnabolicBiosynthesisProgram (haematopoietic-proliferative) | RP | 19/20 lift genes absent from territory; real content is Cct5 756/Cct8/Cct3 + Srsf/hnRNP. Liver-1 17.6% |
| F13† | 1.833 | 0.977 | Epas1-HypoxicEndothelium | PulmonaryCapillaryEndothelium (Epas1/Acvrl1/Calcrl/Bmpr2) | RP | Lung 82.9% vs 1.4% next; **zero** hypoxia targets in territory; aerocyte-vs-general capillary unresolved |
| F14 | 1.769 | 0.965 | Twist-PeriostealProgenitor | Wnt-active(Axin2/Wls) PapillaryDermalFibroblast | RP | Backskin 13.9%, mutual F5 10.3x — dermal, not periosteal |
| F15 | 1.712 | 0.945 | FastTwitchSkeletalMuscle | PerinatalMyosin(Myh8) ImmatureMyofiber | RP | Myh8 is the P1 perinatal isoform — maturity state, not fast/slow |
| F16 | 1.708 | 0.928 | SlowTwitchOxidativeSkeletalMuscle | SlowOxidativeMyofiber (Casq2/Slc2a4) | RP | Casq2/Slc2a4 measured in territory |
| F17 | 1.614 | 0.979 | Neuron | PanNeuronal-GproteinSignalingProgram (Uchl1/Gnao1) | RP | Brain 87.8%; pan-neuronal, no subtype resolvable |
| F18 | 1.589 | 0.962 | Perichondrial | Perichondrium/Periosteum (Gdf10/Ogn/Prrx1) | RP | gp 2.04; gp_neighbours entirely fibroblastic (F1 5.7, F4 4.1, F7 3.9) = fibrous sheath |
| F19 | 1.497 | 0.960 | Fibroblast | Microfibrillar/ElasticFiberFibroblast (Fbn1/Mfap5/Eln/Loxl1) | RP | 12/20 lift↔territory overlap on the elastic-fibre module |
| F20 | 1.467 | 0.981 | Neuron | SynapticAssembly/AxonalTransportNeuron (Vamp2/Dlg4/Kif5c) | RP | Brain 78.2%; synaptic/transport machinery measured |
| F21 | 1.459 | 0.968 | CapillaryTipEndothelium | AngiogenicCapillaryEndothelium (Col4a1/2-Fscn1) | RP | Col4a1/2 + Fscn1; no tip-cell-specific marker (Apln is F152) |
| F22† | 1.387 | 0.909 | S-phase | S-phase (DNA replication) | RP | 6/20 overlap but all 14 lift-only genes are S-phase → no trap. "Best concordance" and "must regress out" claims struck as unsupported |
| F23 | 1.372 | 0.962 | Myocyte | Myogenin+ NascentMyotube (Actc1/Myog/Rapsn) | RP | Myog + Rapsn (sole territory home) = newly-fused myotube |
| F24 | 1.358 | 0.975 | SchwannCell | MyelinatingSchwannCell | RP | Mag 487, Cnp 552, Ugt8a — myelinating, not precursor (cf. F93) |
| F25 | 1.305 | 0.971 | BrownAdipocyte | BrownAdipocyte(Ucp1/Cidea thermogenic) | RP | Ucp1 856 / Cidea 1243 — sole territory homes in the model |
| F26 | 1.290 | 0.965 | Keratinocyte | BasalKeratinocyte-Trp63Progenitor | RP | Backskin 16.6%; basal-layer progenitor programme |
| F27 | 1.279 | 0.981 | Erythrocyte | TerminalErythroblast | RP | Liver-1 71.8% (fetal liver erythropoiesis) — nucleated, not "erythrocyte" |
| F28 | 1.261 | 0.978 | SatelliteCell | MyogenicProgenitor(Myf5/MyoD, Cdkn1c-high) | RP | Myf5/MyoD = activated progenitor, not quiescent Pax7 satellite cell |
| F29 | 1.190 | 0.949 | LipidTransportingCapillaryEndothelium(adiposeEnriched) | Cd36-LipidTransportingCapillaryEndothelium | RP | Cd36-led; Backskin 9.6%, Lung 4.3% — not adipose-restricted |
| F31 | 1.158 | 0.982 | **TuftCell** | BasalKeratinocyte-Desmosome/HemidesmosomeAdhesion | RP | Backskin 14.4%; desmosome/hemidesmosome module — no tuft-cell gene anywhere |
| F32 | 1.120 | 0.883 | CytoskeletalRemodeling | Anxa2-CorticalActin/MembraneRemodelingProgram | RP | Anxa2-led; gp 1.96 with own Anxa2 113 in gp_territory + F77 3.8/F21 3.2/F118 2.8 |
| F33 | 1.111 | 0.961 | HairFollicleCell | HairGerm/Matrix-ShhProgenitor | RP | Backskin 27.8%; Shh-driven matrix/germ compartment (distinct from F89 IRS, F125 precortex) |
| F34 | 1.054 | 0.963 | Neuron | NewbornNeuron-AxonOutgrowth | RP | Brain 89.4% (highest of any factor); Gap43/Uchl1 axon-outgrowth band |
| F35 | 1.050 | 0.970 | GlutamatergicNeuron | Sox4/Sox11-Neuroblast(immature neuron) | RP | Sox4/Sox11 immature-neuron TFs; no glutamatergic marker measured |
| F36 | 0.977 | 0.891 | CapillaryCaveolarTransportProgram | Caveolar-MembraneTransportProgram(endothelium-biased) | RP | Caveolar machinery is not endothelium-exclusive; Lung 8.1%, Backskin 5.7% |
| F37 | 0.970 | 0.949 | MesenchymalCell | DiffuseInterstitialMesenchyme(low-information; do not over-read) | RP | eff_genes 1492 (flattest non-ambient), no organ >2.7% |
| F38† | 0.960 | 0.958 | ProjectionNeuron | MaturingNeuron-AxonalCytoskeleton(F34/F38 band) | RP | Snap25/Grik3/Grm3 all lift-only; territory ≈ F34 + Nr4a2/Ndrg4. Brain 79.3% |
| F39 | 0.935 | 0.937 | SkeletalMuscleCell | Myofiber-TriadEC-CouplingProgram(Trdn/Ryr1/Casq1) | RP | Excitation-contraction coupling module; Rib Cage 9.6% |
| F40 | 0.931 | 0.964 | Tbx-MesodermalPatterning | PulmonaryMesenchyme(Tbx4/Tbx5/Gata5) | RP | Lung 64.8% — the Tbx code here is lung-specific |
| F41 | 0.854 | 0.917 | PlvapFenestratedSinusoidalEndothelial | Plvap+FenestratedSinusoidalEndothelium | RP | Lung 12.9 / Kidney 8.5 / Liver 6.4% — fenestrated beds |
| F42 | 0.839 | 0.958 | PerivascularBasementMembrane | Pericyte/MuralCell(Pdgfrb/Kcnj8/Notch3) | RP | Pdgfrb/Kcnj8/Notch3 are cell-identity genes, not just matrix |
| F43 | 0.805 | 0.929 | MetabolicLipidProgram | Adipocyte-NuclearReceptorLipidProgram(Rxrb/Nr1h2/Ppargc1b/Ebf2) | RP | Nuclear-receptor lipid axis; adipocyte-lineage neighbourhood |
| F44 | 0.770 | 0.952 | CartilageECMBiosynthesis | CartilageECMBiosynthesis(Sox9/Fgfr3 resting-proliferative) | RP | **Calibration anchor.** gp 18.8; Col9a3 610/Col9a2 436/Acan 202/Sox9 67/Fgfr3 111 |
| F45 | 0.760 | 0.920 | VascularSmoothMuscleCell | ElasticArterialWall(arterialEC+SMC, mixed unit) | RP | Eln 1858 + Vwf/Pecam1/Gja5 + Tagln — a mixed wall unit, not pure SMC |
| F46† | 0.741 | 0.902 | MatureEndotheliumVenousBiased | MatureEndothelium(pan-vascular, mild venous tilt: Ephb4) | RP | Ephb4 181 present, Sox17/Notch4 absent → venous tilt softened, **not** deleted |
| F48 | 0.712 | 0.937 | MyeloidLineageProgram | MyeloidInnateImmuneSignaling(Myd88-IRF5) | RP | Signalling state, not a lineage; gp 1.69 |
| F49† | 0.685 | 0.974 | BoneMatrixDepositionProgram | MatureOsteoblastBoneMatrix(Bglap-Ibsp-Sp7) | RP | Ibsp 1087/Bglap 806/Sp7 49; gp Dmp1 41 is F116 spill → "-Osteocyte" removed |
| F51† | 0.670 | 0.935 | Adipocyte | Adipocyte-Lipolysis-FattyAcidOxidation | RP | Acox1/Cat/Bnip3/Pcx; **no** depot discriminator — F25 brown is its rank-2 neighbour (11.3x) |
| F52† | 0.653 | 0.921 | Keratinocyte | Gata3-NotchKeratinocyteDifferentiation(suprabasal+follicular) | RP | Gata3 316 (unique home) + Notch1/2; top neighbours are hair-follicle F89 27.8/F33 26.5 → "suprabasal" alone unsupported |
| F53 | 0.632 | 0.976 | NeutrophilOxidativeBurst | NeutrophilGranulocyteProgram | RP | Liver-1 51.4%; granulocyte identity, oxidative burst over-specific |
| F54† | 0.632 | 0.939 | Erythrocyte | ErythroidNuclear-ChromatinMachinery(Gfi1b-Ldb1) | RP | Gata1/Tal1/Klf1 in **no** factor's territory anywhere; only Gfi1b 141 erythroid-specific. F27 12.9x |
| F55† | 0.632 | 0.924 | IntermediateMesoderm | RenalStromal-IntermediateMesenchyme(Nr2f2-Aldh1a2-Pax2) | RP | Six2/Wt1/Foxd1 absent → not cap mesenchyme; Nr2f2 654 + Aldh1a2. Kidney 34.4% |
| F56 | 0.622 | 0.956 | Neuron | PostmitoticCorticalProjectionNeuron(Pou3f3-Rbfox3) | RP | Rbfox3/Mef2c/Pou3f3/Rorb measured; Brain 62.0% |
| F58 | 0.602 | 0.961 | Cxcl14-GapJunctionSignaling | EpidermalFollicularSignalingNiche(Gja1-Cxcl14) | RP | Backskin 18.2%; a niche, located |
| F59† | 0.582 | 0.920 | Cd24a-EpithelialSurfaceProgram | Epcam-Cdh1-EpithelialIdentity(focal,unresolved-epithelium) | RP | conc_top1 0.706 is too focal for "pan-epithelial"; F115 salivary 17.2x → one unROI'd gland |
| F60† | 0.576 | 0.920 | **M-phase** | ReplicationDependentHistone-ChromatinAssembly(S-phase-coupled) | RP | Mitotic apparatus (Cenpf/Mki67/Bub1/Ccnb1) is in **F30**, not F60; F60 = Hist2h2bb 2482 replication histones |
| F61† | 0.571 | 0.875 | **Cardiomyocyte** | Desmin-highImmatureSkeletalMyotube | RP | No cardiac gene in territory; Myh3 358 (embryonic skeletal myosin). Confidence **medium** — F86 is the real cardiac-gene factor |
| F63 | 0.516 | 0.954 | MesenchymalCell | PosteriorHoxCaudalMesenchyme(Hoxa10/11-Meis1-Gdnf) | RP | Hoxa10 439/Hoxa11 188/Hoxd11 188/Gdnf 219; Kidney 14.4%, Intestine-1 8.0% |
| F64† | 0.507 | 0.811 | Neuron | NeuralBiasedHousekeepingProgram(do-not-anchor) | RP | Verdict upgraded UNC→RP: rec 0.811, coherent neural company (F80 9.0/F91 7.1/F110 6.7); but content is COP9/14-3-3/PP2A |
| F66† | 0.492 | 0.980 | SkeletalMuscleCell | NeuromuscularJunction-AChRProgram(Chrna1-Chrnd-Chrng-Ache) | RP | Musk has zero territory hits model-wide; Chrna1 322/Chrnd/Chrng/Ache measured (γ-subunit = P1-appropriate) |
| F67 | 0.476 | 0.914 | SecretoryVesicle-LysosomalExocytosis | AlveolarType2Cell-SurfactantLamellarBody(Abca3-Lamp3) | RP | Lung 66.7%; the "lysosome" is the lamellar body |
| F68† | 0.469 | 0.912 | LensFiberCell | LensFiber-Cryab/Mip-Differentiating | RP | Cryaa is shared with F73 (1528); only Cryab 362 + Mip 271 (sole home) separate them |
| F69 | 0.463 | 0.944 | Keratinocyte | CornifiedGranularKeratinocyte(Dsg1a-Evpl-Klf4) | RP | Dsp 871/Dsg1a 592/Evpl 314 — cornified envelope |
| F70† | 0.458 | 0.939 | Adipocyte | MatureWhiteAdipocyte(Adipoq-Lpl-Slc7a10) | RP | Adipoq 584 + Slc7a10 (sole homes); **GP role deleted** — gp 0.30, and BMAT does not exist in P1 proximal skeleton |
| F71 | 0.455 | 0.894 | GlutamatergicNeuron | Slc17a7-GlutamatergicSynapticProgram | RP | Slc17a7 measured (unlike F35); Brain 48.4% |
| F72† | 0.452 | 0.838 | Meis-HoxCofactorPatterning | PanEpithelialAssociatedProgram | RP | Elf3/Cldn6/Itgb4 all lift-only; only Pard3 292 supports polarity → mechanism dropped. F59 23.2x reciprocal |
| F74† | 0.441 | 0.982 | BCell | BLymphopoiesis-DevelopingBCell | RP | Igll1 lift-only and Igkc 277 present → pro-B/pre-B stage claim removed. Cd19 462/Ighm 369; gp 1.90 |
| F75† | 0.437 | 0.961 | SmoothMuscleCell | VisceralSmoothMuscle-Muscularis | RP | Acta2 is in **no** factor's territory model-wide → the "no Acta2" argument was void; Actg2 1265 + mutual F63 (18.9/25.3) carry it |
| F76 | 0.434 | 0.927 | SkeletalMuscleCell | FastOxidativeMyofiber-Myh2 | RP | Myh2 IIa; Rib Cage 9.5% |
| F78 | 0.388 | 0.895 | AT1Cell | AT1AlveolarBarrier-VegfaCol4 | RP | Lung 62.8%; the barrier/Vegfa arm of AT1 (F47 is the identity factor) |
| F79† | 0.381 | 0.926 | **CiliatedCell** | AirwayTubularEpithelium-BarrierDetox | RP | Territory floor 103/10k with **no** cilia gene; Foxj1/Dnah/Cfap lift-only. Lung 43.2%, Kidney 7.2% |
| F80 | 0.370 | 0.958 | RetinalNeuron | RetinalAmacrine-HorizontalInterneuron | RP | Eye 50.1%; interneuron class resolvable |
| F81 | 0.364 | 0.968 | HedgehogSignalingResponse | DermalPapilla-ShhResponsiveCondensate | RP | Backskin 9.2% + follicular neighbourhood locates the Shh response |
| F82 | 0.345 | 0.972 | Erythrocyte | Erythroblast-TerminalMembraneSkeleton | RP | Slc4a1/Spta1 membrane-skeleton module; Liver-1 47.1% |
| F83† | 0.324 | 0.945 | **CartilageMatrixCol9** | Eya1-Tbx18-PeriskeletalMesenchyme | RP | Col9a2 lift-only; **gp_enrich 0.76 = depleted from annotated growth plates**. F18 8.7x. "Cranial" unverified (Eya1/Tbx18 also = kidney stroma) |
| F84† | 0.323 | 0.814 | **Hepatocyte** | OxPhos-FattyAcidOxidationProgram | RP | Territory is 100% OxPhos/β-oxidation; hepatocyte refuted. GP role narrowed (see §5) |
| F85† | 0.322 | 0.760 | Zeb1-TranscriptionalRegulation | Ctnnb1-Zeb1-SignalingScaffoldProgram | RP | Wwtr1/Nf2/Nes all lift-only → "Hippo" and "Progenitor" removed; Ctnnb1 878 + Zeb1 338 |
| F86 | 0.316 | 0.946 | **Cardiomyocyte** | SlowTypeIMyofiber-Myh7-Myl2 | RP | Sole territory home of Myl2 602/Myh7 210 in the model, but reads as slow skeletal; Rib Cage 7.6% |
| F87 | 0.285 | 0.852 | SatelliteCell | MyofiberBasalLamina-SatelliteNiche | RP | Basal-lamina/niche matrix, not the satellite cell itself |
| F89† | 0.278 | 0.919 | HairFollicleCell | HairFollicle-IRSDifferentiation | RP | Krt82/Krt71 lift-only → "HairShaft" dropped; only Krt28 216 (IRS) measured. Backskin 27.5%, conc 0.890 |
| F90 | 0.274 | 0.933 | **Hepatocyte** | HepaticStellate-PortalFibroblast | RP | Liver-1 51.3% but mesenchymal territory — the non-parenchymal liver compartment |
| F91 | 0.267 | 0.858 | Astrocyte | RadialGlia-AstroglialProgenitor | RP | Brain 50.1%; P1 = radial glia, not mature astrocyte |
| F92 | 0.263 | 0.875 | HoxB-PosteriorPositionalCode | NephricLineage-HoxPositionalIdentity | RP | Kidney 33.4% — the Hox code is nephric here |
| F93† | 0.260 | 0.811 | NeuralCrest-GlialProgram | PeripheralNerve-SchwannCellPrecursor | RP | Phox2a/Gal/Sox10 lift-only → autonomic claim void; Erbb3 222/Ngfr 159/Moxd1 286 + mutual F24 (5.6/3.3) |
| F96† | 0.244 | 0.778 | ScleraxisTendon-MesenchymalProgenitor | Tgfb3-Thbs4 MesenchymalProgenitor (TF/receptor layer of F4's collagen factory; perichondrial/fibrous) | RP | Scx/Tnmd/Mkx absent and **no collagen at all** in territory; company is F4 6.8/F11 4.6/F18 3.1 |
| F97 | 0.242 | 0.723 | **Trophoblast** | Lif-high LowComplexityResidual (abdominal viscera; NOT trophoblast) | **UNC** | No placenta at P1. Neighbours are the F97/F101/F105/F114 attractor; largest unexplained mass in the model |
| F98 | 0.212 | 0.941 | BrainEndothelialCell | BloodBrainBarrierEndothelium (Slc2a1/Mfsd2a; Zic1+ meningeal admixture) | RP | Slc2a1/Mfsd2a BBB transporters; Zic1 flags meningeal contamination |
| F99 | 0.205 | 0.876 | Pdgfra-ProgenitorIdentity | OligodendrocytePrecursorCell (Olig1/2-Pdgfra-Cspg5) | RP | Olig1/2 + Cspg5 make the lineage call; Brain 37.6% |
| F100 | 0.202 | 0.846 | RestingZoneECMProgram | Matn1-Peg3 Resting/ProliferativeCartilageMatrix | RP | gp 11.6, GP-ROI rank 2 (8.1x / 20.8x). Mutual F44 (18.6/31.9) → resting-vs-proliferative **not** separable here |
| F101 | 0.195 | 0.917 | Enterocyte | IntestinalEpithelialIdentity (Cdx1/Hnf4a/Vil1/Gpa33) | RP | Intestine 41.7/19.4/6.3%; identity factor, F114 is the absorptive state |
| F102 | 0.192 | 0.875 | RANKL-NFkB-SignalingAxis | NonCanonicalNFkB LymphoidOrganizerAxis (RANK/LTbR; COJ niche) | RP | **Calibration anchor.** Global gp 0.75 (depleted) but conditional GP company F27 2.8/F53 2.6/F41 2.5/F48 2.4 |
| F103 | 0.178 | 0.955 | Melanocyte | Melanocyte-MelanosomeBiogenesis (follicular-dominant) | RP | Backskin 15.7%, Eye 4.8% — follicular, not epidermal |
| F104 | 0.156 | 0.843 | CD8+TCell | TCell-TCRSignaling (Tcf7/Lat/Lcp2; subtype unresolved) | RP | No Cd8a in territory; CD8 restriction not established |
| F105 | 0.156 | 0.664 | **GermCell** | Lif-high LowComplexityResidual (paired with F97; NOT germ cell) | **UNC** | Second half of the F97/F105 residual pair; rec 0.664 MARGINAL |
| F106 | 0.154 | 0.947 | Photoreceptor | PhotoreceptorPrecursor (Crx+; connecting-cilium/IFT machinery) | RP | Eye 26.8%; Crx+ precursor stage at P1 (no outer segments yet) |
| F107 | 0.142 | 0.926 | Sebocyte | Sebocyte-DeNovoLipogenesis (Fasn/Acaca/Hmgcr/Krt79) | RP | Fasn/Acaca/Hmgcr measured — the lipogenic arm |
| F108 | 0.138 | 0.875 | MediumSpinyNeuron | MediumSpinyNeuron-Immature (Tshz1/Pbx3/Pde1b/Rxrg) | RP | Brain 19.6%; striatal identity, immature at P1 |
| F109 | 0.133 | 0.818 | GABAergicNeuron | GABAergicInterneuron (Dlx5/Arx/Gad2/Erbb4; migratory) | RP | Dlx5/Arx = migratory interneuron; Brain 27.8% |
| F110† | 0.128 | 0.842 | Neuroblast | RetinalNeurogenicTransition (Ccnd1/Prdm13/Sncg; retina-restricted) | RP | Eye 24.6%, F62 29.4/F80 26.5 both reciprocal. The "62–89% = real brain factor" rule was struck (would demote F91/F99/F109) |
| F111† | 0.125 | 0.903 | Thbs1-ThrombospondinECMSignaling | Myh9/Thbs1 IntegrinActomyosinAdhesion (Mpl+, MK/platelet-biased; MK markers lift-only, identity unconfirmed) | RP | 14/20 lift genes absent incl. **every** MK surface gene (Itga2b, Tubb1, Itgb3, Vwf, Selp); only Mpl 152 is MK-specific. Thinnest neighbourhood of any RP (max 4.1x) |
| F112† | 0.115 | 0.956 | Keratinocyte | Keratinocyte VesicleTrafficking/UbiquitinProteostasis (Rab7/Furin/Cul3/Itch; F69 partner) | RP | Pnpla1/Alox12b/Klk5 lift-only → "BarrierLipid" removed; carried by the single mutual F69 edge (19.1/16.5) |
| F114 | 0.108 | 0.903 | Enterocyte | AbsorptiveEnterocyte-LipidUptake/FcRn (Apoa4/Mttp/Fcgrt) | RP | Intestine 37.4/24.0/11.2%; Fcgrt = neonatal Ig uptake, stage-appropriate |
| F115 | 0.099 | 0.939 | SalivaryAcinarCell | SalivaryAcinarCell-SecretoryProgram (Smgc/Rab3d/Sec61a1) | RP | Smgc; conc_top1 0.915 — one focal gland with no ROI |
| F116 | 0.095 | 0.897 | OsteocyteMineralizationProgram | Osteocyte-Dmp1/Sost MineralizationProgram | RP | Dmp1 1199 (sole territory home, 484 in gp); gp 4.30, GP-ROI rank 4 (4.6x) |
| F117 | 0.094 | 0.622 | HoxAB-ImmediateEarlyResponse | Ccn1/Egr1 Mechano-ImmediateEarlyResponse (YAP-TAZ axis; F129 partner) | **RBU** | Ccn1 130 + Ccn2 75 in gp; F129 4.5x rank-1. rec 0.622 → unstable container |
| F118 | 0.093 | 0.932 | MatrixResorptionProgram | Osteoclast-BoneResorption (Nfatc1/Ctsk/Acp5/V-ATPase) | RP | Only factor with both Ctsk 198 and Acp5 110; gp 5.89, GP-ROI rank 3 (6.4x) |
| F119 | 0.067 | 0.689 | **RetinalPigmentEpithelium** | RenalTubularEpithelium (proximal-biased; Ezr/Rdx/Casr — NOT RPE) | **RBU** | Kidney 22.5%; F133 7.5/F92 6.6 reciprocal renal company. No RPE gene |
| F120† | 0.065 | 0.559 | CiliaHedgehogSignaling | Unresolved-DiffuseFactor(Ruvbl2/Pcm1/Rab28) | **UNC**† | Neighbours max 3.8x with 3 residual-hub members; only ~4/20 territory genes cilium-specific; top gene 413/10k |
| F121† | 0.061 | 0.582 | **EpithelialCell** | Cxcl12-Kitl-PerivascularStromalNiche | **RBU** | Cxcl12 253 leads gp_territory (genuine own-gene) + F53 4.6/F41 4.5/F42 4.3; but **more** enriched in gut (4.6x) than GP (1.7x) → "CAR" and high confidence removed |
| F122 | 0.060 | 0.761 | SstNeuron | Lhx6-MGE-GABAergicInterneuron | RP | Lhx6 = MGE origin; Sst not measured |
| F123 | 0.052 | 0.522 | LensFiberCell | Crygd-LensCrystallinShard | **RBU** | eff_genes **1**; F73 37.9x/F68 17.1x — a crystallin shard split off the lens factors, not a cell type |
| F124 | 0.044 | 0.871 | IFNResponsiveCell | TypeI-InterferonResponse(ISG)Program | RP | eff 25 ISG module at rec 0.871 — a *state*, applicable to any cell |
| F125 | 0.043 | 0.728 | HairFollicleCell | Bmp2-HairFollicleDifferentiation(IRS/precortex) | RP | Bmp2-driven; distinguishes from F33 (matrix) and F89 (IRS keratins) |
| F126† | 0.038 | 0.728 | **GermCell** | Ptch1/Wnt2b-IntestinalSubepithelialMesenchyme | RP | Col6a2 2045/Lum 758/Mmp2; Intestine-1 rank 3 at 7.5x, mutual F63. Rspo2 sits at the territory floor → ISC-niche claim thinned |
| F127 | 0.031 | 0.775 | NKCell | NKCell (gloss: NK/ILC1-CytotoxicLymphoid, Id2/Gzma) | RP | Id2/Gzma; ILC1 not separable from NK at this resolution |
| F128 | 0.022 | 0.403 | KupfferCell | Mafb-LXR/RXR-ScavengerMacrophage(Kupffer-like) | **RBU** | Liver-1 20.0%, F90 5.5/F8 5.1/F48 4.5 — coherent hepatic-macrophage company at rec 0.40 |
| F129 | 0.019 | 0.451 | CCN2-HypertrophicSignaling | CCN2-YAP/TAZ-MechanotransductionProgram | **RBU** | **Calibration anchor.** Ccn2 206 in cartilage + Ager/Epas1/Vegfa/Hopx in lung; F44 11.6/F100 8.9/F113 8.2/F50 6.3 |
| F130† | 0.018 | 0.186 | **AdrenalCorticalCell** | Unresolved-Otic?(Kcnq1/Slc12a2/Esrrb/Hmx2+Cfap45/Ttll6/Agr3) | **UNC** | Only factor model-wide with a multi-gene axonemal cluster in territory **plus** the stria-vascularis K⁺ set; no inner-ear ROI exists to test it |
| F131† | 0.017 | 0.263 | Keratinocyte | Pou4f3/Slc40a1-SingleGeneShard(gut-skin-liver, identity unresolved) | **UNC** | eff_genes **1**; Pou4f3 3588/10k in gut+liver is not credible. F114 13.5/F101 12.4 + follicular F89 6.9/F125 6.6 |
| F132 | 0.017 | 0.582 | SkeletalMuscleCell | Myh4-FastIIbGlycolyticMyofiber | **RBU** | Myh4 IIb; F15 5.8/F39 4.6/F9 4.2 — an entirely muscular neighbourhood |
| F133 | 0.017 | 0.552 | DistalConvolutedTubuleCell | DistalConvoluted-ConnectingTubule(DCT/CNT) | **RBU** | Kidney 20.1%, F92 7.6/F119 3.6. **Caution:** F133 appears in 106/192 gp_neighbour lists — a background attractor |
| F134 | 0.016 | 0.154 | **Mesoderm** | Stmn2-AxonOutgrowth/NeuriteProgram | **RBU** | rec 0.154 but F80 7.0/F20 6.8/F38 6.5/F110 6.3/F34 5.5 — textbook "real biology, unstable container". **Also the rank-1 gp_neighbour of 99/192 factors** — never use as GP evidence |
| F135† | 0.016 | 0.367 | Macrophage | CCL-ChemokineInflammatoryMyeloidActivation | **RBU** | Ccl2/Ccl3/Ccl24 + mutual F57 (5.8/4.4), F48 (3.7/2.5). **GP "resorption-front chemokine arm" claim struck entirely** |
| F136 | 0.013 | 0.179 | Leukocyte | Complement-AcutePhaseProgram(C4b/Cfb/Serpina3n) | **RBU** | Liver-1 13.2%; but F44 4.5/F100 3.2 cartilage company and hindlimb-GP rank 5 (3.5x) are unexplained — flag |
| F152† | 0.009 | 0.093 | Neuron | Apln-TipCell-SproutingAngiogenesis (GP/COJ role NOT established) | **RBU** | 6 citers, all reliable and all endothelial; rank-1 neighbour of both F13 (6.6x) and F21 (4.8x). Lung 15.6% |
| F153 | 0.009 | 0.164 | **GermCell** | EnteroendocrineHormoneCell(Sct/Nts) | **RBU** | Sct/Nts + F101 7.2/F114 4.9 gut company |
| F156 | 0.008 | 0.069 | **SertoliCell** | UncertainLowMass-GutEndocrineTrace(Gcg/Sct) | **UNC** | No testis at P1. Gcg/Sct trace with eff_genes 5; company is the gut attractor |
| F158 | 0.008 | 0.078 | **Trophoblast** | UncertainLowMass-DermalFibroblastAssociated(Vegfc/Lgr5) | **UNC** | eff 3; F5 2.9x is its only non-attractor edge |
| F162† | 0.008 | 0.057 | Neuron | UncertainLowMass-SkeletalMuscleAssociated(Rtn2/Ptprn2) | **UNC** | Lowest recovery in its block (0.057, below the F185 noise anchor); F97 attractor is its **rank-1** neighbour, muscle edges ≤2.7x |
| F164† | 0.007 | 0.235 | SensoryNeuron | EpidermalAdnexalAssociated-Residual(Nrg1) | **RBU** | 8/10 citers reliable (most in its block); F112 4.7 mutual, F69 2.8 mutual, Backskin 8.3%. **Sstr3 excluded as probable probe background** |
| F166 | 0.007 | 0.116 | **Gonadotrope** | UncertainLowMass-DesmosomalKeratinocyteTrace(Dsc3) | **UNC** | Dsc3 trace; Backskin 5.7%; neighbourhood is attractor-dominated |
| F168† | 0.006 | 0.271 | Photoreceptor | Rfx2-CiliaryRetinalGeneModule(unlocalized) | **UNC** | ownFrac 0.80 with a coherent retinal/ciliary theme, but Eye ROI rank 14/15 at 1.6x and **zero** eye factors among neighbours |
| F169† | 0.006 | 0.083 | Keratinocyte | Prdm1-EpithelialDifferentiationProgram(skin+gut) | **RBU**† | Upgraded: 4 reciprocal links to RELIABLE anchors (F101 8.2/4.2, F112 6.3/3.8, F114 5.7/3.8, F13 2.9/3.7). Prdm1 is both sebaceous and neonatal-enterocyte master TF |
| F173 | 0.005 | 0.086 | Neuron | Ina-Brsk2-NeurofilamentAxonogenesisProgram | **RBU** | rec 0.086 but F34 5.6/F20 5.6/F17 5.1/F80 4.3 — coherent neuronal module, conc_top1 0.930 |
| F179 | 0.004 | 0.160 | MesothelialCell | Msln-Upk1b SerosalMesothelium (unstable sub-partition of F95) | **RBU** | F95 10.6x with 8.5x reciprocity; conc 0.957. Lung 18.9% = pleura |
| F180† | 0.003 | 0.091 | SympatheticNeuron | Slc18a2-CatecholaminergicPeripheralNeuronResidual | **UNC**† | Downgraded from RBU: one reciprocal F93 edge (4.8/3.8) is all; F80 retinal 3.4x is incoherent, and F180 is itself a promiscuous node (14/56 tail lists) |
| F181† | 0.003 | 0.098 | Neuron | Alk-Gpr20-GutWallNeuralResidual | **UNC** | F75 5.2 (recip 1.7) + F63 4.6 (recip 1.8) are genuine; Intestine-2 enrichment is non-discriminative (the NOISE anchor F185 scores higher there) |
| F182 | 0.002 | 0.074 | **BCell** | Ccl19-LymphoidOrganizerResidual | **UNC** | Ccl19 fits the F102 lymphoid-organizer axis (F102 3.2x) but nothing else does |
| F183 | 0.002 | 0.074 | Neuron | Gabrg2-NeuronalResidual (real biology, unstable container) | **RBU** | **Lesson-2 exemplar:** rec 0.074, yet Brain 32.7% + Eye 12.0% and F34 14.0/F17 11.4/F38 10.6/F10 9.8. conc_top1 = 1.000 |
| F184 | 0.001 | 0.184 | NKCell | Klrb1c-NKMarkerResidual | **UNC** | F127 NK 4.1x is real company, but rank-1 is F25 brown adipocyte 4.3x — incoherent |

---

## 3. REAL-BUT-UNSTABLE (18) — the rescued set

Low `recovery` (0.07–0.69) but coherent territory **and** coherent neighbourhood. `recovery` measures container stability across re-fits, **not** biological validity (lesson 2). These are the factors a reproducibility filter alone would have thrown away.

| Factor | mass % | rec | Program | Where it lives |
|---|---|---|---|---|
| **F117** | 0.094 | 0.622 | Ccn1/Egr1 immediate-early / AP-1 mechanoresponse — the IEG arm of the same YAP-TAZ axis as F129 | Lung 9.9%, Rib Cage 2.4%, Shoulder GP 1.6% (ROI rank 12); gp 1.82. Rank-1 neighbour F129 4.5x |
| **F119** | 0.067 | 0.689 | Renal tubular epithelium, proximal-biased (Ezr/Rdx/Casr) — **not** RPE | Kidney 22.5%; F133 7.5, F92 6.6, F55 3.8 (all renal, all reciprocal) |
| **F121** | 0.061 | 0.582 | Cxcl12/Kitl perivascular stromal niche | Diffuse: Liver 6.7%, Intestine-3 5.5%, Lung 5.5%; GP gp 1.57 but **less** enriched than gut. Cxcl12 253 is its own gene in gp_territory |
| **F123** | 0.052 | 0.522 | Crygd crystallin shard (eff_genes = 1) — a fragment of the lens factors, not a cell state | Eye 12.3%; F73 37.9x, F68 17.1x |
| **F128** | 0.022 | 0.403 | Mafb + LXR/RXR scavenger macrophage (Kupffer-like) | Liver-1 20.0%; F90 5.5, F8 5.1, F48 4.5, F74 4.0 |
| **F129** | 0.019 | 0.451 | **CCN2/YAP-TAZ mechanotransduction** — one program shared by mechanically loaded tissues | Lung 9.7% (Ager/Epas1/Vegfa/Hopx) **and** Shoulder GP 4.1% (Ccn2 206 on cartilage matrix); gp 5.75. F44 11.6, F100 8.9, F113 8.2, F50 6.3 |
| **F132** | 0.017 | 0.582 | Myh4 fast IIb glycolytic myofiber | Rib Cage 3.9%; F15 5.8, F39 4.6, F9 4.2, F23 2.9 — 8/8 muscle |
| **F133** | 0.017 | 0.552 | Distal convoluted / connecting tubule (DCT-CNT) | Kidney 20.1%; F92 7.6, F119 3.6. ⚠ also a background attractor in gp_neighbour lists (106/192) |
| **F134** | 0.016 | 0.154 | Stmn2 axon-outgrowth / neurite program | Brain 16.7% + Lung 15.3% (peripheral nerve); F80 7.0, F20 6.8, F38 6.5, F110 6.3, F34 5.5. ⚠ rank-1 gp_neighbour of 99/192 — a GP artifact generator |
| **F135** | 0.016 | 0.367 | CCL-chemokine inflammatory myeloid activation (a *state* on F57 macrophages) | Backskin 6.1%, Kidney 4.8%; mutual F57 (5.8/4.4) and F48 (3.7/2.5). **No GP role** |
| **F136** | 0.013 | 0.179 | Complement / acute-phase (C4b, Cfb, Serpina3n) | Liver-1 13.2%; but F44 4.5 / F100 3.2 cartilage company + hindlimb-GP rank 5 (3.5x) are unexplained — treat as tentative |
| **F152** | 0.009 | 0.093 | Apln⁺ tip-cell sprouting angiogenesis | Lung 15.6%; rank-1 neighbour of **both** F13 (6.6x) and F21 (4.8x), 6/6 citers reliable. GP/COJ localisation **withdrawn** |
| **F153** | 0.009 | 0.164 | Enteroendocrine hormone cell (Sct/Nts) | Intestine-1 5.9%; F101 7.2, F114 4.9 |
| **F164** | 0.007 | 0.235 | Epidermal/adnexal-associated residual (Nrg1) — program not nameable | Backskin 8.3% (ROI rank 9, 2.0x); 8/10 citers reliable, F112 4.7 mutual, F69 2.8 mutual |
| **F169** | 0.006 | 0.083 | Prdm1/Blimp1 epithelial differentiation — sebaceous **and** neonatal suckling enterocyte | Lung 10.0%, Intestine-3 5.3%, Backskin 5.0%; four reciprocal links to RELIABLE anchors (F101, F112, F114, F13) |
| **F173** | 0.005 | 0.086 | Ina/Brsk2 neurofilament axonogenesis | Brain 10.9%; F34 5.6, F20 5.6, F17 5.1, F80 4.3, F35 4.0. conc_top1 0.930 |
| **F179** | 0.004 | 0.160 | Msln/Upk1b serosal mesothelium — an unstable sub-partition of F95 | Lung 18.9% (pleura), Liver 5.8%; F95 10.6x with 8.5x reciprocity; conc 0.957 |
| **F183** | 0.002 | 0.074 | Gabrg2 neuronal residual — real neurons in a disintegrating container | Brain 32.7% + Eye 12.0%; F34 14.0, F17 11.4, F38 10.6, F10 9.8, F80 8.6. ⚠ also a promiscuous gp_neighbour (46 lists) |

**Pattern:** the RBU class is not random. It is dominated by (i) **cross-tissue signalling states** (F117, F129, F135, F136, F124-adjacent), (ii) **small anatomical structures with no organ ROI** (F119/F133 kidney tubule sub-segments, F179 pleura, F153 enteroendocrine), and (iii) **shards split off a larger stable factor** (F123 from F73/F68, F179 from F95, F132 from F15/F39). Category (iii) is a K-too-high artifact; categories (i) and (ii) are the biology worth keeping.

---

## 4. NOISE (39) — safe to disregard

Criterion applied: low `recovery` **and** no coherent neighbourhood — i.e. neighbours are either an incoherent scatter (the F185 template) or consist only of the F97/F101/F105/F114 residual attractor and the F134/F133/F8/F157/F183/F185 gp_neighbour background. Mass and organ profile were **not** used as discriminators (both failed, per lesson 3).

| Factors | Current alias(es) | rec range | Verified alias | Evidence |
|---|---|---|---|---|
| F137–F143 | Notochord, Cardiomyocyte, GermCell, Neuron, StromalCell, SensoryNeuron, NKCell | 0.073–0.193 | `Unassigned-LowMassResidual` | mass ~0.010–0.012%, at/below the 0.05% reproducibility cliff; no coherent company |
| F144–F151 | Oocyte, RegulatoryTCell, EpithelialCell, Neuron, Trophoblast, EnteroendocrineCell, MotorNeuron, NKCell | 0.079–0.173 | `Noise-LowMassResidual(<gene> spike)` | single-gene spikes (Asic1/Mael, Urm1/Wnt16, Wap/Ccl20, Apba1/Ttc8, Dmrt2/Spata25, Drd5/Per2, Gsc2); attractor-only neighbours |
| F150 † | MotorNeuron | 0.142 | `Noise-DiffuseMultiOrganResidual` | 0 citers model-wide, absent from every organ top-15, 9/20 lift genes absent. The proposed "liver ambient bleed" story was false (F150 absent from both Liver ROIs) |
| F154, F155, F157, F159, F160, F161, F163, F165, F167 | Oocyte, Pinealocyte, PituitaryCell, Somatotroph, Neuron, NeuralProgenitor, ThymicEpithelialCell, RetinalGanglionCell, GobletCell | 0.092–0.157 | `Noise-LowMassResidual(...)` / `AmbientResidual-DiffuseMultiOrgan` (F163) | flat multi-organ profiles at 4–9% per organ, the signature of ambient partitioning. **F157 and F163 are themselves background attractors** (98 and 35 neighbour lists) |
| F170 † | TCell | 0.099 | `Residual-OrphanGeneSink(Dsg1b/Mapk8ip2)` | ownFrac 0.85 on a biologically incompatible gene set (Dsg1b desmoglein + Mapk8ip2 JIP2 + Slc26a4 + Cd5); 61% attractor share. gp 2.60 is non-specific, not a GP program |
| F171, F172, F174–F178 | CiliatedCell, Neuron, Hepatocyte, GranuleCell, OrexinNeuron, Neuron, Neuron | 0.068–0.225 | `Residual-Orphan[Neuronal]GeneSink(...)` | orphan gene sinks: Ntf5/Lefty1, Gabrd/Disc1, Cd14/Syn2, Cox8b/Neurod2, Hcrt/Grin1, Pou4f2/Nptx2, Elavl3/Grm2 — genes with no plausible joint anatomy |
| **F185** | **Spermatocyte** | 0.071 | `Residual-OrphanGeneSink(Nr5a2/Ccna1)` | **NOISE calibration anchor.** Neighbours F37 3.0, F79 2.5, F101 2.4 — no biological company. Also: no spermatocytes exist at P1 |
| F186–F191 | *(blank)* | 0.645 | `EMPTY-UninstantiatedFactorSlot` | mass 4.8e-8, eff_genes = 5010 (**uniform over the whole panel**). The rec 0.645 is an artifact of uniform vectors matching each other across re-fits — **not** reproducibility. K is over-specified by ≥6 |

---

## 5. GROWTH-PLATE SECTION

`gp_enrich` = mean loading inside growth plate ÷ outside. Organ-ROI ranks are from `organ_minor_factors.tsv`, which **only lists factors with mass < 0.5%** — F44 (0.77%), F49 (0.69%), F50 (0.68%) and F18 (1.59%) are absent from those lists by the mass filter, not by absence from the tissue.

### 5A. Core cartilage programs

| Factor | Alias | mass % | rec | gp_enrich | GP evidence |
|---|---|---|---|---|---|
| **F113** | HypertrophicDifferentiationProgram | 0.111 | 0.918 | **31.4** (highest in model) | Shoulder + Hindlimb GP **rank 1** at 23.6x. Col10a1 **1828**/10k (next-highest factor: 361) + Alpl 110, Pth1r 56, Fgfr3 105. Neighbours F50 12.4, F44 11.5, F129 6.8, F100 6.4, F116 4.8 |
| **F44** | CartilageECMBiosynthesis (Sox9/Fgfr3, resting-proliferative) | 0.770 | 0.952 | **18.8** | Col9a3 610/Col9a2 436/Matn1 252/Acan 202/Hapln1 150 + Sox9 67, Fgfr3 111. Neighbours F100 18.6, F129 6.6, F113 4.7 |
| **F100** | Matn1-Peg3 Resting/ProliferativeCartilageMatrix | 0.202 | 0.846 | **11.6** | GP **rank 2** (Shoulder 8.1x, Hindlimb 20.8x). Matn1 870 (top in model), Col9a3 660. Neighbours F44 31.9, F18 5.7, F129 4.8, F113 4.2 |
| F117 | Ccn1/Egr1 Mechano-IEG | 0.094 | 0.622 | 1.82 | GP rank 12 (1.8x) / hindlimb rank 8 (1.7x); Ccn1 130 + Ccn2 75 in gp_territory — see 5D |

> **Unresolved and load-bearing for the manuscript:** F44 and F100 are near-duplicates (mutual 18.6x / 31.9x) with essentially the same gp_territory. **These columns cannot separate resting from proliferative zone.** The existing alias "RestingZoneECMProgram" (F100) asserts a zonal assignment the data does not support; the verified alias deliberately says "Resting/Proliferative". Zonal resolution needs the ROI-level work (Ihh×Col10a1 zonation, F113 = 25% PreHC/HC boundary), not this bundle.

**De-listed from the cartilage set:**
- **F83** (was `CartilageMatrixCol9`, mass 0.324%) — **gp_enrich 0.76, i.e. depleted from the annotated growth plates.** Col9a2 is lift-only; the cartilage collagens in its gp_territory are the ubiquitous background (Col9a3 appears in 168/192 gp_territory lists). Reassigned to periskeletal mesenchyme (F18 8.7x).
- **F0** (`H19-Igf2 imprinted`, mass 3.29%) — gp_enrich 0.63. Its gp_territory (Igf2 978, H19 945, then cartilage collagens) is the **ambient contamination source** for every other factor's gp_territory list. Not a chondrocyte program.

### 5B. Bone / resorption programs

| Factor | Alias | mass % | rec | gp_enrich | GP evidence |
|---|---|---|---|---|---|
| **F50** | EndochondralOssificationNiche | 0.679 | 0.928 | **11.4** | The best-supported COJ unit: Mmp13 504 (top in model), Col10a1 140, Mmp9 69, Mmp14 65, Alpl 60, Cxcl12 53, Tnc 164. Neighbours F113 11.4, F118 10.6, F116 9.1, F49 8.5, F129 5.1 |
| **F49** | MatureOsteoblastBoneMatrix (Bglap-Ibsp-Sp7) | 0.685 | 0.974 | **7.81** | Ibsp 536 (top in model), Col1a2 1440, Bglap 51/Bglap2 63, Alpl 73. Neighbours F116 18.7, F50 8.5, F118 3.1. **Dmp1 41 is F116 spill, not F49's own osteocyte content** |
| **F118** | Osteoclast-BoneResorption (Nfatc1/Ctsk/Acp5/V-ATPase) | 0.093 | 0.932 | **5.89** | GP **rank 3** (6.4x). Ctsk 198 + Acp5 110 — the only factor in the model carrying both. Mmp9 385, Mmp13 326, Mmp14 83. gp_neighbours are **vascular**: F21 3.2, F77 3.2, F50 2.8, F42 2.7, F36 2.7 |
| **F116** | Osteocyte-Dmp1/Sost Mineralization | 0.095 | 0.897 | **4.30** | GP **rank 4** (4.6x). Dmp1 484 in gp (1199 globally) — sole territory home model-wide. Neighbours F49 23.8, F50 13.0, F113 8.4, F118 6.2 |
| **F18** | Perichondrium/Periosteum (Gdf10/Ogn/Prrx1) | 1.589 | 0.962 | 2.04 | gp_neighbours are entirely fibroblastic (F1 5.7, F4 4.1, F7 3.9, F87 3.3) → the **fibrous sheath**, not an intra-GP compartment |
| F84 | OxPhos-FattyAcidOxidation | 0.323 | 0.814 | 1.45 | GP rank 15 (1.7x). Real GP enrichment, but **not osteoclast-selective**: in gp, Ibsp 97 and Dmp1 56 ≥ Ctsk 92 and Acp5 50, and those OC genes run at ~half F118's levels. 5/8 gp_neighbours are noise-tier. Defensible statement: mitochondria-dense bone cells at the ossification front, osteoblast/osteocyte as much as osteoclast |

### 5C. Niche / signalling programs (visible only conditionally)

| Factor | Alias | gp_enrich | Conditional evidence |
|---|---|---|---|
| **F102** | NonCanonicalNFkB LymphoidOrganizerAxis (RANK/LTβR) | **0.75 — globally depleted** | The lesson-4 case. Its global maximum is immune tissue, so column 12 is uninformative. Restricted to the growth plate, its company is myeloid/haematopoietic-vascular: F27 2.8, F53 2.6, F41 2.5, F48 2.4, F7 2.5; its gp_territory carries Cxcl12 78, Mmp9 69, Mmp13 100, Col10a1 56. **Real COJ / vascular-invasion niche role, only visible conditionally.** |
| **F32** | Anxa2-CorticalActin/MembraneRemodeling | 1.96 | Own gene present in gp (Anxa2 113) **and** reliable conditional company F77 3.8, F21 3.2, F118 2.8, F57 2.3, F41 2.2 — a genuine program at the resorption/vascular interface |
| **F41 / F21 / F77 / F46 / F42** | Sinusoidal / angiogenic / arterial EC, pericyte | 1.07 / 0.38 / 0.75 / 0.79 / 0.59 | The vascular-invasion front. F41's conditional neighbours are F21 7.0, F46 6.0, F77 5.9, F42 4.5, F29 3.8 — a fully coherent endothelial-mural module inside the GP even where global gp_enrich is <1 |
| **F121** | Cxcl12-Kitl-PerivascularStromalNiche | 1.57 | GP rank 13 (1.7x). Cxcl12 253 leads its gp_territory (own gene, rare). Conditional company F53 4.6, F41 4.5, F42 4.3, F74 3.9, F11 3.6. **But** it is more enriched in Intestine (4.6x) than GP, 3 of its top-6 gp_neighbours are noise-tier, and "CAR cell" is not established — confidence **medium**, not high |
| **Marrow contents (not GP programs)** | F74 B-lymphopoiesis (gp 1.90, GP rank 8 2.3x), F53 neutrophil (1.48), F48 myeloid (1.69), F12 anabolic (1.89), F54 erythroid-nuclear (1.06), F27 erythroblast, F111 adhesion (1.89, GP rank 11 2.2x), F104 T cell (1.41), F127 NK (1.46), F128 macrophage (1.83) | | These are the **primary spongiosa / marrow cavity contents**, correctly enriched inside the GP ROI but not chondro-osseous programs. The verifier explicitly reclassified F12's GP presence as marrow, not chondrocyte |

### 5D. Cross-tissue programs projecting into the growth plate (the F102/F129 class)

| Factor | Program | gp_enrich | Where else it lives | Why it counts |
|---|---|---|---|---|
| **F129** | CCN2 / YAP-TAZ mechanotransduction | **5.75** | Lung 9.7% (Ager, Epas1, Vegfa, Hopx = AT1 + mechanotransduction) | GP ROI rank 5 shoulder (4.6x), **rank 3 hindlimb (9.5x)**. Ccn2 206 in gp on a cartilage-matrix background; neighbours F44 11.6, F100 8.9, F113 8.2, F50 6.3. One program, two mechanically loaded tissues. rec 0.451 → REAL-BUT-UNSTABLE |
| **F117** | Ccn1/Egr1 immediate-early (AP-1) | 1.82 | Lung 9.9%, Rib Cage 2.4% | The IEG partner of F129 (mutual 4.5x / 2.3x); GP rank 12 shoulder, rank 8 hindlimb. Ccn1 130 + Ccn2 75 measured in gp |
| **F102** | Non-canonical NFκB lymphoid-organizer | 0.75 | Liver 8.3%, Backskin 4.8%, Lung 4.2% | See 5C — the archetype of a niche role invisible in column 12 |
| **F136** | Complement / acute-phase | 1.80 | Liver-1 13.2% | Hindlimb GP **rank 5 (3.5x)** with conditional company F55 4.0, F1 3.3, F100 3.0, F44 2.8. Thin (rec 0.179) — flag, do not build on it |
| **F22 / F30 / F60** | Cell cycle: S-phase / G2M / replication-histone supply | 0.95 / 1.35 / 1.07 | Liver 7.5–30.5% (fetal-liver haematopoiesis dominates all three) | GP proliferation is supported (F30 has the highest of the three at 1.35) but **cannot be placed** in the columnar-proliferative vs resting compartment: F30's gp_territory is indistinguishable from ambient cartilage, no proliferation gene survives in it, and all 8 of its gp_neighbours are sub-0.02%-mass noise. The "regress out the cycle factor before calling cell types" instruction was struck as uncited |

### 5E. Growth-plate claims withdrawn by verification (manuscript-relevant negatives)

| Factor | Withdrawn claim | Reason |
|---|---|---|
| **F70** MatureWhiteAdipocyte | "nascent marrow adipo-stromal cells in the primary spongiosa" | gp 0.30 (3.3× **depleted**); Lpl 53 in gp is 6% of its own level and not adipocyte-specific; regulated BMAT does not exist in P1 proximal skeleton |
| **F135** CCL-chemokine myeloid | "chemokine arm of the resorption front" | gp_neighbours are the F134/F169/F8/F133/F157 background string; **no F135 gene at all** in gp_territory |
| **F152** Apln tip cell | "Apln⁺ sprouting front at the COJ" | Its cited gp endothelial neighbours (F21 3.2, F77 3.0) sit **exactly at the model-wide median** for those factors as gp_neighbours (3.20, 2.95). Real GP presence (gp 2.35, ROI rank 7) but no identifiable COJ program |
| **F30** G2M-phase | zonal assignment to the columnar proliferative zone | see 5D |
| **F84** OxPhos | osteoclast-specific placement | Ibsp/Dmp1 ≥ Ctsk/Acp5 in its gp_territory; 5/8 gp_neighbours noise-tier |
| **F83** | membership in the cartilage-matrix set | gp 0.76 = depleted |
| **F121** | "marrow CAR cell", high confidence | more enriched in gut than GP |

### 5F. Structural warning for anything computed inside the GP ROI

The Shoulder-GP top-15 minor-factor list contains **7 NOISE/UNCERTAIN factors** (F170 3.1x, F152, F180 2.2x, F128, F121, plus attractors); the Hindlimb-GP list contains **10** (F160, F157, F172, F148, F141, F140, F149, F163 …). Separately, **F134 is the rank-1 gp_neighbour of 99/192 factors**, F133 appears in 106 lists, F8 in 102, F157 in 98, F83 in 90, F183 in 46, F185 in 41. **Any growth-plate conclusion resting on those factors as conditional company is an artifact.** Six of the eight overturned GP claims above failed on exactly this.

---

## 6. FLAGGED FOR HUMAN REVIEW

**(a) Verdict-class disagreements between annotator and verifier (4)**
- **F64** — annotator UNCERTAIN, verifier RELIABLE-PROGRAM. rec 0.811 and a single-themed neural neighbourhood (F80 9.0, F91 7.1, F110 6.7, F106 6.0, F62 3.2) pass the stated criteria; but the *content* is COP9/14-3-3/PP2A housekeeping. The alias says "do-not-anchor" — decide whether a reliable container with unspecific content should carry an RP label at all.
- **F120** — annotator REAL-BUT-UNSTABLE, verifier UNCERTAIN. Neighbours max 3.8x with three residual-hub members; only ~4/20 territory genes cilium-specific.
- **F169** — verifier *upgraded* to REAL-BUT-UNSTABLE on four reciprocal edges to RELIABLE anchors. This inverts the annotator's reading of which links were specific and which were attractor.
- **F180** — verifier *downgraded* to UNCERTAIN: one reciprocal edge (F93) is not the 3–4-factor module that certifies the RBU exemplars.

**(b) Identity explicitly left open in the alias (do not treat as resolved)**
F5 (reticular vs papillary dermal fibroblast), F6 (regional identity of the mesenchyme), F10 (neuronal subtype/lineage), F13 (aerocyte vs general lung capillary), F52 (interfollicular vs follicular keratinocyte), F59 (which focal epithelium — F115 salivary at 17.2x suggests salivary/oral/nasal, no ROI exists), F61 (skeletal call at *medium* confidence only), F104 (T-cell subtype), F111 (megakaryocyte identity unconfirmed — every MK surface gene is lift-only), F130 (otic hypothesis, no inner-ear ROI to test), F131/F123 (single-gene shards, eff_genes = 1).

**(c) Largest unexplained mass in the model**
**F97 (0.242%) + F105 (0.156%) = 0.40% of transcript mass, both UNCERTAIN.** They are the core of a **43-factor neighbour attractor** (all four of F97/F101/F105/F114 in the top-8 of 43 different factors). Any conclusion in the low-mass tail that leans on neighbour composition is contaminated by this hub — it is the single biggest methodological risk in the tail annotations. Worth a dedicated pass.

**(d) Aliases that must not ship as-is (anatomically impossible or absent at P1)**
Spermatocyte (F185 — meiosis starts ~P10), SertoliCell (F156), Oocyte (F144, F154), GermCell (F105, F126, F139, F153), Trophoblast (F97, F148, F158), Gonadotrope (F166), Notochord (F137), Somatotroph (F159), Pinealocyte (F155). All are NOISE or UNCERTAIN under verification.

**(e) Ambient / non-cell-type factors carrying 6% of the mass**
F3 (2.67%, `AmbientBroadNuclearTranscript-Background`, eff_genes 1466, conc_top1 0.179) and F0 (3.29%, imprinted locus). Decide explicitly whether these are excluded from downstream compositional and ROI-classification work — they will otherwise dominate any per-hexagon composition vector.

**(f) K is over-specified**
F186–F191 are 6 uninstantiated slots (mass 4.8e-8, uniform over all 5010 genes). Their `recovery` 0.645 / label MARGINAL is an artifact of uniform vectors matching each other — do not read it as reproducibility. Effective K ≈ 186, and with the 33 non-empty NOISE factors removed, ≈ 153 factors carry content.

---

## 7. CAVEATS

1. **66% of hexagons are unassigned to any organ ROI.** Absence of organ localisation is weak evidence and was never used to call a factor noise (lesson 5). Conversely, a low top-organ share does not demote a factor — F91 (Astrocyte, Brain 50.1%), F99 (OPC, 37.6%), F109 (27.8%) and F108 (19.6%) are all unambiguous brain factors well below the 62–89% band shown by the largest neuronal factors.
2. **There is no testis/gonad ROI, no inner-ear ROI, no salivary/oral ROI, no adrenal ROI, no thymus ROI.** Several UNCERTAIN calls (F130 otic, F59 focal gland, F115 salivary) are unresolvable *because the relevant structure has no annotation*, not because the factor is weak.
3. **Organ ROIs are coarse and internally heterogeneous.** "Rib Cage" evidently contains thoracic contents as well as intercostal muscle — the cardiac-gene factor F86 peaks there at 7.6%. "Liver 1/2", "Intestine 1/2/3", "Shoulder growth plate bone" and "Hindlimb growth plate bone" are separate ROIs of the same tissue with very different hexagon counts (6382 vs 1384), so enrichment values are not comparable across them. "Unknown" is itself an ROI and behaves as a junk attractor in the tail.
4. **Territory profiles are contaminated by ubiquitous abundant genes.** Measured across all 192 `gp_territory` lists: **Col1a2 in 188/192, Hnrnpa1 188, Igf2 181, H19 179, Nedd4 178, Fn1 178, Col1a1 174, Col9a3 168, Col9a2 163, Mmp13 163, Matn1 162, Col10a1 156, Thbs1 154, Acan 151.** Presence of any of these in a factor's territory means nothing; **only the level relative to the model-wide distribution is informative** (e.g. Col10a1 median 110/10k, F113 = 1828; Mmp13 median 67, F50 = 504; Ibsp median 49, F49 = 536; Dmp1 present in only 9 lists, F116 = 484). Trust only factor-defining genes whose level is an order of magnitude above the shared core.
5. **`lift_top20` must never be used alone.** On low-mass factors the lift ranking is dominated by genes essentially absent from where the factor lives. This is the single most common defect found in verification (≈19 of 49 overturns). Every alias in this report was checked against `territory_top20`; where a name still contains a gene, that gene is measured in territory unless the alias says otherwise.
6. **`recovery` measures container stability across re-fits, not biological validity.** F183 (rec 0.074) localises Brain 32.7% + Eye 12.0% with a perfectly coherent neuronal neighbourhood; F129 (rec 0.451) is a genuine mechanotransduction program. Conversely, the six empty slots score 0.645.
7. **Neighbour composition is the discriminator that works — but it has two known failure modes in this model**: the **43-factor F97/F101/F105/F114 global attractor**, and the **F134/F133/F8/F157/F83/F183/F185 conditional (gp) background** (F134 alone is the rank-1 gp_neighbour of 99/192 factors). Both generate spurious "coherent company". Every neighbour-based claim in §5 was checked against these baselines.
8. **This bundle cannot resolve growth-plate zonation.** F44 vs F100 (resting vs proliferative) and the placement of the cell-cycle factors are not separable from these columns. Zonal assignments must come from the ROI-level Ihh×Col10a1 work, not from `gp_enrich`.
---

## 8. POST-HOC CORRECTIONS from the domain-based re-test

Added after this report was written, from the data-driven spatial-domain test,
the cycle-module panel and the direct thymus scan of the original analysis. Per-factor verdicts:
[`program_vs_celltype_verdicts.tsv`](program_vs_celltype_verdicts.tsv).

### 8a. Alias corrections

| Factor | alias in §2 | corrected alias | why |
|---|---|---|---|
| **F60** | `ReplicationDependentHistone-ChromatinAssembly(S-phase-coupled)` | **`ChromatinAssembly-ChromosomeCondensation(S→M)`**<br>`Hist2h2bb/Hist1h4h + Smarca5/Supt16/Dek + Cdca5/Ncaph/Ndc80/Aurkb` | §2 over-corrected. Measured as fold over a whole-section background, F60 carries `Ndc80` **55×**, `Cdca5` **51×**, `Aurkb` **26×**, `Ncaph` **23×**, `Top2a` **22×** alongside histones at 50× — real chromosome-side mitotic content the territory top-20 hid. But §2 was right that the *apparatus* is F30's: `Bub1` **0.0×**, `Ttk` **0.0×**, `Bub1b` 1.9×, spindle module **1.8×**. |
| **F30** | `G2M-phase` | **`G2/M SpindleAssembly+Checkpoint`**<br>`(Cenpf/Ccnb1/Plk1/Aurka + Bub1/Bub1b/Ttk)` | strengthened, not changed: spindle module **48.2×** *and* SAC/kinetochore **28.6×** (`Bub1` 161×) |
| **F22** | `S-phase (DNA replication)` | unchanged | replication fork **43.9×**, every other module ≤ 7× |

### 8b. Claims withdrawn

- **§5D's "F60 = replication-histone supply"** — incomplete; see 8a.
- **An erythroid reading of F60** (invited by its F27 erythroblast neighbour at 20.9× and Liver
  30.5%) is **refuted**: the erythroid module runs at **3.5×** in its territory versus 20–50× for
  its own defining modules. F60 is a general chromatin program that is simply most active where
  proliferation is most intense. No context qualifier belongs in its alias.
- **F102's `MedullaryThymicEpithelialCell` reading is dead, not "correct at a different scope."**
  There is no thymus in this section. `Aire` has 1,226 counts across 1,134 scattered
  single-count hexagons; F102's own top spatial context is a **lymphoid aggregate** carrying
  `Cxcl13`. The `NonCanonicalNFkB LymphoidOrganizerAxis` alias in §2 stands as the only supported
  reading, and is now the best-evidenced cross-tissue program in the model (top-30 Jaccard **0.000**
  between its spatial contexts). Its conditional COJ role (§5C) is unaffected.
- **F163's `Psmb11`/cTEC association and F137's `Ccl25`/TEC association** — both artifacts of lift on
  low-count genes. F163 is a residual (ambient-only shared core); F137's non-gut territory is
  `Otof 335 / Fbxo2 106 / Gfi1 44 / S100a1 54` = **inner-ear hair cell**, which is the first positive
  evidence for the otic tissue §6b's F130 hypothesis had no ROI to test.
- ⚠ Note that **this report already had F89 right** (`HairFollicle-IRSDifferentiation`, Backskin
  27.5%). The original analysis nevertheless cited F89's `Foxn1` lift rank as thymic evidence, i.e. it
  contradicted its own annotation. Cross-check the verified alias before building on a lift rank.

### 8c. Names to strip rather than replace

`F97`, `F105`, `F158`, `F166` are **residuals**, not cross-tissue programs: their spatial contexts
share only `Lif` (F97/F105) or only ambient `H19/Igf2/Myh8` (F158/F166), and 52–83% of their
territory sits below the domain floor. The correct action is to carry **no** biological name, not to
substitute a program name. The "under uncertainty prefer the program name" prior does not
apply to a factor with no measurable content.

### 8d. Cell-type names confirmed by the domain test (35)

F1 F2 F7 F9 F11 F14 F15 F16 F19 F21 F24 F25 F29 F31 F39 F41 F42 F43 F46 F49 F51 F69 F70 F76 F86
F87 F98 F104 F107 F112 F115 F116 F118 F132 F153. Caveat 1 of §7 ("66% of hexagons are unassigned to
any organ ROI") is substantially retired for these: coverage is now 72.6% by data-driven domains,
and skeletal muscle, brown adipose, peripheral nerve, epidermis and pancreas — absent from the ROI
set entirely — are annotated.
