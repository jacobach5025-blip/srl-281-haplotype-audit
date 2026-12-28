# SRL (sarcalumenin) long-form exon — haplotype–missense architecture, a chimera trap and an honest audit of Claude Conjecture #281

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25672992-blue.svg)](https://doi.org/10.5281/zenodo.25672992)
[![Concept DOI](https://img.shields.io/badge/Concept%20DOI-10.5281%2Fzenodo.25672294-blue.svg)](https://doi.org/10.5281/zenodo.25672294)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0007--7658--6561-A6CE39.svg)](https://orcid.org/0009-0007-7658-6561)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](scripts/requirements.txt)

> **AlphaFold Server Output Terms of Use.** Five AlphaFold Server jobs (SRL 932 + SERCA2a, seed 11284, 5 models, received 2026-12-27 09:03 KST;
> SRL 857 + SERCA2a, seed 11285, 5 models, received 2026-12-27 09:15 KST; SRL 857 4-C haplotype monomer, seed 11287, 5 models, received 2026-12-27 09:24 KST;
> SRL 932 natural 4-C monomer, seed 11281, 5 models, received 2026-12-27 09:37 KST; SRL 473 canonical short isoform + SERCA2a, seed 11286, 5 models, received 2026-12-27 09:49 KST; 25 models in total) were executed; the summary statistics derived from them are subject to the AlphaFold Server Output Terms of Use found at
> <https://alphafoldserver.com/output-terms>. Full text: [`terms_of_use.md`](terms_of_use.md) · compliance notice: [`NOTICE.md`](NOTICE.md).
> No AF3 output coordinates, PAE matrices or MSAs are redistributed.

**Author:** Gilboda (@gilboda1), **Ph.D.** · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561) · **Version 1.2.0** · **업데이트: 2026-12-28 23:10 KST** · **Status:** computational preprint (not peer reviewed; no new wet-lab data; v1.2.0 is a local-only correction of v1.1.0) · **DOI:** [10.5281/zenodo.25672992](https://doi.org/10.5281/zenodo.25672992) (v1.1.0 Version DOI, unchanged; v1.0.0 Version DOI [10.5281/zenodo.25672295](https://doi.org/10.5281/zenodo.25672295); Concept DOI [10.5281/zenodo.25672294](https://doi.org/10.5281/zenodo.25672294); Zenodo record [https://zenodo.org/records/25672992](https://zenodo.org/records/25672992); GitHub repository [jacobach5025-blip/srl-281-haplotype-audit](https://github.com/jacobach5025-blip/srl-281-haplotype-audit))

**Question.** Conjecture #281 proposes that the common 1-bp deletion `rs58255304` restores the frame of the *SRL* (sarcalumenin, `16p13.3`) long-form exon to a 932-aa protein, that GRCh38 encodes a 486-aa NMD product, and that an upstream 5′ splice site gives an 857-aa isoform lacking residues 405–479. Six independent groups had already published audits, peptides, colocalisation, allele balance and AF3 protocols within nine days. What remains genuinely new — and what must be corrected — is the subject of this package.

> **Absolute honesty about AF3 (updated 2026-12-28 23:10 KST; v1.2.0).** Six AF3 inputs were prepared; **five were submitted and completed** (25 models total; **single seed per condition, n = 1 — the five models per job are not independent replicates and all ranges are descriptive**):
> (a) `af3_srl932_serca2a_complex.json` — SRL 932 = UniProt **Q86TD4-1** (natural 4-C haplotype, S294/A296) + SERCA2a P16615-2, seed 11284, 5 models:
> ipTM **0.18–0.23** (model_0 0.23), pTM 0.46–0.47, chain pTM SRL 0.40–0.42 / SERCA2a 0.65–0.69, cross-chain PAE median **31.5 Å** (min 18.6–29.2 Å),
> IDR(21–479) pLDDT 24.4–26.0, deleted 405–479 23.3–24.0, core(480–932) 71.8–76.0, 294/296 pLDDT 23.6–26.8, 0/5 contacts ≤4.5 Å (min distance 294 19.23–37.50 Å, 296 18.35–34.51 Å; deleted segment 2.79 Å in m2 only).
> (b) `af3_srl857_serca2a_complex.json` — SRL 857 = **ENSP00000660635** (5-C reference, N294/S296) + SERCA2a P16615-2, seed 11285, 5 models:
> ipTM **0.17–0.19** (m0 0.18, m1 0.19, m2 0.19, m3 0.17, m4 0.17), pTM 0.47–0.48, chain pTM SRL 0.43–0.44 / SERCA2a 0.65–0.69, cross-chain PAE median **31.3–31.5 Å** (min 24.2–26.7 Å),
> IDR(21–404) pLDDT 23.5–25.7, core(405–857) 74.7–76.3, 294/296 pLDDT 23.0–25.4 / 23.2–25.5, 0/5 contacts ≤4.5 Å (min distance 294 10.36–60.54 Å, 296 9.42–55.82 Å; IDR min 0.72 Å in m3 — disordered-tail proximity/collision-like artifact — to 8.97 Å).
> (c) `af3_srl857_4Chap_monomer.json` — SRL 857 **4-C haplotype (S294/A296) monomer**, seed 11287, 5 models: pTM **0.51–0.52** (m0–m3 0.52, m4 0.51),
> fraction_disordered **0.51–0.52**, has_clash 0.0; core(405–857) mean Cα pLDDT **86.5–86.8**, IDR(21–404) **22.0–22.4**, 294(S) **17.9–20.7**, 296(A) **20.4–22.2**.
> (d) `af3_srl932_monomer.json` — SRL 932 **natural 4-C (Q86TD4-1; S294/A296) monomer**, seed 11281, 5 models: pTM **0.48–0.49** (m0 0.49, m1–m4 0.48),
> fraction_disordered **0.55** (5/5), has_clash 0.0; core(480–932) mean Cα pLDDT **86.0–86.4**, IDR(21–479) **22.9–23.3**, deleted loop(405–479) **24.5–25.2**, 294(S) **18.5–19.5**, 296(A) **19.8–21.6**.
> (e) `af3_srl473_serca2a_complex.json` — SRL 473 **canonical short isoform** (ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932; no long-form IDR) + SERCA2a P16615-2, seed 11286, 5 models (received 2026-12-27 09:49 KST):
> ipTM **0.15–0.17** (m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66, cross-chain PAE median **30.6–31.1 Å** (min 27.1–28.9 Å),
> core(21–473) pLDDT **75.8–76.3**, signal(1–20) 29.0–31.9, SERCA2a 82.6–84.4; core–SERCA2a min heavy-atom distance 1.90–2.59 Å (m0–m3); **model_4 is a steric-clash artifact** (SRL loop 407 to SERCA2a 26 at **0.32 Å**; 4 atom pairs <1.0 Å, 9 <1.5 Å) although the AF3 `has_clash` flag is 0.0 (5/5).
> **All three complex jobs** failed to give a high-confidence static 1:1 interface. **Removing the whole 459-aa acidic IDR (473) does not restore one — ipTM is if anything lower (0.15–0.17)**, so the static negative is not explained by the IDR alone: in these single-seed static predictions the C-terminal core does not form a fixed 1:1 SERCA2a dock (static-prediction limit; no membrane, ATP/Ca²⁺, cofactors or full-length charge context). Static monomer comparison (descriptive; n = 1 per condition): the 932 core (86.0–86.4) and 857 4-C core (86.5–86.8) pLDDT ranges were similar; the 405–479 deletion shortened the disordered region (fraction_disordered 0.55 → 0.51–0.52; pTM 0.48–0.49 → 0.51–0.52). These descriptive similarities do not establish structural invariance, and the cause of the lower core pLDDT in the co-folding complexes (~72–76; 473 75.8–76.3) is undetermined. `has_clash` = 0.0 is AF3's **global** clash flag and does not exclude local overlaps (473 m4 0.323 Å; 857 m3 0.721 Å). This is an **uninformative / low-confidence negative, not evidence that SRL never binds SERCA2a**.
> The remaining one input (`857` 5-C monomer) is **unsubmitted**.

---

## Headline findings

1. **Novelty ledger first.** Within nine days of the conjecture, six independent groups published work on #281 (Robinson 12-18; Li 12-19; Abdel Monsef 12-20; Wilder 12-19–21; Sarapultsev & Hu 12-22; Thale/his-slowlife 12-24–26). Robinson already reported the 930/932 match to Q86TD4-1 with p.N294S/p.S296A; Thale already reported the pLDDT/IDR anatomy (59.28/35.31/33.63/83.92). **The Phase-1 working report's claim that no team had addressed these topics was overstated and is corrected here.** What is new is listed in §1.2 of `MANUSCRIPT.md`.
2. **Ancestry-resolved haplotype map (1000G Phase 3 phased; 2,504 samples, 5,008 haplotypes).** 757 exon variants → 53 coding (AF ≥ 0.1%) → 7 LD-core variants. Joint 2×4 table (MANUSCRIPT Table 10b): 4-C S294/A296 2,490, N294/S296 4; 5-C S294/A296 4, N294/S296 2,268, N294/A296 241, S294/S296 1. In phased data, **2,490/2,494 4-C (deletion) haplotypes (99.84%) carry `rs9924822-C` (p.Asn294Ser) and `rs9922726-C` (p.Ser296Ala)**; 4 rare 4-C haplotypes carry N294/S296 (2 not easily explained by a simple phasing switch error), with no expression evidence for a 932-aa protein from them; only 5/2,514 5-C haplotypes (0.20%) carry 294S. **`rs9922726-C` (296A) sits on 245/2,514 5-C haplotypes (9.75% of 5-C; 4.89% of all; 20.47% of 5-C in AMR = 12.7% of all AMR haplotypes)** — 241 of these are the N294/A296 recombinant class (4.81% of all haplotypes) that separates **296A** from the deletion, while **294S cannot be separated** from 4-C. The 4-C sub-branches are S294/A296 in 100% (1,557/1,557, 369A) and 99.57% (933/937, 369G). At 294/296, 99.84% of 4-C haplotypes match **UniProt Q86TD4-1 (S294/A296)**; across the four LD-core coding sites F161/S294/A296/G346, concordance is only **57.06% (1,423/2,494)** — an upper bound on full-length Q86TD4-1 match.
3. **The chimera trap — a haplotype-mismatch / sequence-selection risk.** Translating "GRCh38 + the 1-bp deletion" gives N294/S296 — rare on 4-C (4/2,494 = 0.16%, so not absent from nature) but a haplotype mismatch with the dominant 4-C product (99.84% S294/A296). **Thale's public `reference/derived/SRL_932.fasta` is this GRCh38-deletion-only sequence (N294/S296)**, so their "N294 NQS" N-glycosylation sequon does not apply to the major natural 4-C 932-aa protein. Sarapultsev & Hu used the natural Q86TD4-1; Li's peptides do not cover 294/296 (P1–P5).
4. **Natural vs chimera are biophysically equivalent.** Net charge −108.0 (pH 7.4), pI 4.04 and GRAVY −0.723 vs −0.728 are identical; tryptic boundaries are identical. The only differences are the 5-C-only N294–Q295–S296 sequon and the mass of the 77-aa tryptic peptide 288–364 (7,849.990 vs 7,892.995 Da; Δ +43.0058 Da; 3+ m/z 2617.67 vs 2632.01). **No published MS peptide covers 294/296** (Li P1–P5; 41/41 Sarapultsev peptides match the natural sequence).
5. **Conservation self-falsification.** Codons 294 and 296 fall in the **bottom 6.7% and 3.1%** of insertion codons by phyloP100way (−1.684, −2.170; phastCons 0.0), versus a core codon mean of +5.014 (98.5% phastCons > 0.5). Across 29 mammalian long-form orthologues (core identity 89.2–100%), 294 matches human S in **3/29** and 296 matches A in **6/29** (mouse E/K, rabbit D/V). The "functional missense" hypothesis (H1/H4) is **not supported** (this does not exclude a subtle functional effect); haplotype–missense confounding remains a statistical confounder only.
6. **`rs201805957` (p.Gln176Ter) natural LoF audit.** gnomAD v4 joint 2,164/439,336 = 0.493%, **63 homozygotes (62 SAS)**; in 1000G, 58 A haplotypes (57 SAS, 1 EAS) are **100% on 5-C** (0 on 4-C); PTC → last exon junction **1,462 nt (486-aa ENST00000572111) / 1,236 nt (857-aa ENST00000990818) → NMD predicted**; the variant is inside the 857-aa bypass exon (cannot be bypassed); ClinVar 0, GWAS Catalog 0, Open Targets absent; SRL LoF-tolerant (pLI 0.0001, LOEUF 0.825). It is predicted (NMD; protein-level loss not directly measured) to remove 857/486-aa products on a 5-C background and **cannot decouple 294S or the deletion from 296A**.
7. **Phase-1 reproduction (kept for completeness).** Conjecture core numbers reproduced: 486/932/857 aa; 17,298/75,984 = 22.77% reference homozygotes (EAS 52.27%, AFR 6.19%, NFE 26.47%, SAS 39.42%; exome 30.25%); SAS exact HWE p = 0.0467 (borderline); UniProt frameshift flag belongs to the partial cDNA CAD89901.1 (the conjecture's factual error); the 75-aa deletion is a disordered acidic spacer (pLDDT 33.63; 100% < 50; D/E 25.3%; core 83.92; mouse/rabbit identity 42.7%/41.3% vs core 96.7%/97.4%).
8. **Five completed AF3 jobs (25 models): SRL 932 + SERCA2a (seed 11284), SRL 857 + SERCA2a (seed 11285), SRL 473 + SERCA2a (seed 11286), SRL 857 4-C monomer (seed 11287), SRL 932 natural monomer (seed 11281).** (a) **932 (Q86TD4-1; S294/A296):** ipTM 0.18–0.23 (model_0 0.23), pTM 0.46–0.47, chain pTM SRL 0.40–0.42 / SERCA2a 0.65–0.69; cross-chain PAE (SRL→SERCA2a) min 18.6–29.2 Å, **median 31.5 Å (5/5)**; Cα pLDDT IDR(21–479) 24.4–26.0, deleted 405–479 23.3–24.0, core 480–932 71.8–76.0, 294 23.6–26.8, 296 23.9–26.6; min SERCA2a heavy-atom distance 294 19.23–37.50 Å, 296 18.35–34.51 Å (0/5 contacts ≤4.5 Å), deleted segment 2.79 Å (model_2 only; otherwise 14.75–26.85 Å). (b) **857 (ENSP00000660635; N294/S296):** ipTM 0.17–0.19 (m0 0.18, m1 0.19, m2 0.19, m3 0.17, m4 0.17), pTM 0.47–0.48, chain pTM SRL 0.43–0.44 / SERCA2a 0.65–0.69; cross-chain PAE min 24.2–26.7 Å, **median 31.3–31.5 Å**; Cα pLDDT IDR(21–404) 23.5–25.7, core 405–857 74.7–76.3, 294 23.0–25.4, 296 23.2–25.5; min distance 294 10.36–60.54 Å, 296 9.42–55.82 Å (0/5 contacts ≤4.5 Å), IDR min 0.72 Å (m3 — disordered-tail proximity/collision-like artifact; other models 1.80–8.97 Å). (c) **857 4-C monomer (S294/A296):** pTM 0.51–0.52 (m0–m3 0.52, m4 0.51), fraction_disordered 0.51–0.52, has_clash 0.0; core(405–857) mean Cα pLDDT **86.5–86.8**, IDR(21–404) **22.0–22.4**, 294(S) **17.9–20.7**, 296(A) **20.4–22.2**. (d) **932 natural monomer (S294/A296):** pTM 0.48–0.49 (m0 0.49, m1–m4 0.48), fraction_disordered 0.55 (5/5), has_clash 0.0; core(480–932) mean Cα pLDDT **86.0–86.4**, IDR(21–479) **22.9–23.3**, deleted loop(405–479) **24.5–25.2**, 294(S) **18.5–19.5**, 296(A) **19.8–21.6**. (e) **473 canonical short isoform (ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932; no long-form IDR) + SERCA2a (seed 11286):** ipTM **0.15–0.17** (m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66; cross-chain PAE (SRL→SERCA2a) min 27.1–28.9 Å, **median 30.6–31.1 Å**; Cα pLDDT core 21–473 **75.8–76.3**, signal 1–20 29.0–31.9, SERCA2a 82.6–84.4; core–SERCA2a min heavy-atom distance 1.90–2.59 Å (m0–m3), **m4 = steric-clash artifact** (SRL 407 to SERCA2a 26 at **0.32 Å**, 4 atom pairs <1.0 Å, 9 <1.5 Å; `has_clash` flag 0.0 in 5/5). **Reading:** all three complexes are uninformative / low-confidence negatives for a static 1:1 interface — **removing the whole 459-aa acidic IDR does not restore a confident interface (ipTM is if anything lower)** — a static-prediction limit (no membrane, ATP/Ca²⁺, cofactors, full-length charge); the two single-seed monomers show similar core pLDDT ranges (932 86.0–86.4 vs 857 4-C 86.5–86.8; descriptive only) and the 405–479 deletion shortened the disordered region (fraction_disordered 0.55 → 0.51–0.52); these observations do not establish that the deletion has no effect on the core fold, and the cause of the lower core pLDDT in the co-folding complexes (~72–76; 473 75.8–76.3) is undetermined. **Single seed per condition (n = 1).** The remaining one input (857 5-C monomer) is unsubmitted.

---

## Key numbers at a glance

| Quantity | Value | Source |
|---|---|---|
| Gene / band | *SRL*, ENSG00000185739, chr16:4,189,374–4,242,080, **16p13.3** | [DB] Ensembl/UCSC |
| Transcripts | 473 aa (ENST00000399609.7) · 486 aa (ENST00000572111.1) · 857 aa (ENST00000990818) · 932 aa (deletion allele) | [DB][calc] |
| Deletion allele | rs58255304, chr16:4,206,754 TC>T (gnomAD `16-4206754-TC-T`) | [DB] |
| gnomAD v4.1.1 ref homozygotes | 17,298/75,984 (22.77%); EAS 1,349/2,581 (52.27%); exome 46,065/152,292 (30.25%) | [calc] |
| Exon variants → coding → LD-core | 757 → 53 → 7 | [DB][calc] |
| 1000G phased (2,504 samples; 5,008 hap) | 4-C 2,494 · 5-C 2,514 · 3-C 0 | [calc] |
| 294S on 4-C | 2,490/2,494 = **99.84%** (only 5/2,514 5-C = 0.20%) | [calc] |
| 296A on 5-C (recombinant class) | **245/2,514 = 9.75%** of 5-C (4.89% of all; **241 N294/A296 = 4.81%** of all; AMR 20.47% of 5-C = 12.7% of all AMR haplotypes) | [calc] |
| Full-length Q86TD4-1 concordance | 2-site S294/A296 99.84% (2,490/2,494) · 4-site F161/S294/A296/G346 **57.06%** (1,423/2,494) | [calc] |
| 4-C sub-branch S294/A296 | 369A 100% (1,557/1,557) · 369G 99.57% (933/937) | [calc] |
| Natural vs chimera 932 | Q −108.0 both; pI 4.04 both; GRAVY −0.723 vs −0.728 | [calc] |
| 77-aa tryptic peptide 288–364 | 7,849.990 vs 7,892.995 Da (Δ +43.0058); 3+ 2617.67 vs 2632.01 | [calc] |
| phyloP100way codons 294 / 296 | −1.684 (6.7th pct) / −2.170 (3.1st pct); core mean +5.014 | [DB][calc] |
| 29 mammal orthologues: 294 = S / 296 = A | 3/29 · 6/29 | [calc] |
| rs201805957 | joint 2,164/439,336 (0.493%), 63 hom (62 SAS); 1000G 58 A haplotypes all 5-C; NMD 1,462 nt (486) / 1,236 nt (857) | [DB][calc] |
| AF3 SRL 932 + SERCA2a (5 models) | ipTM 0.18–0.23 · cross-chain PAE median 31.5 Å · 294/296 0/5 contact · core pLDDT 71.8–76.0 | [calc] |
| AF3 SRL 857 + SERCA2a (5 models) | ipTM 0.17–0.19 · cross-chain PAE median 31.3–31.5 Å · 294/296 0/5 contact · core pLDDT 74.7–76.3 | [calc] |
| AF3 SRL 473 canonical + SERCA2a (5 models) | ipTM 0.15–0.17 · cross-chain PAE median 30.6–31.1 Å · core pLDDT 75.8–76.3 · m4 0.32 Å clash artifact · no IDR | [calc] |
| AF3 SRL 857 4-C monomer (5 models) | pTM 0.51–0.52 · fraction_disordered 0.51–0.52 · core 86.5–86.8 · IDR 22.0–22.4 · 294/296 17.9–22.2 | [calc] |
| AF3 SRL 932 monomer (5 models) | pTM 0.48–0.49 · fraction_disordered 0.55 · core 86.0–86.4 · IDR 22.9–23.3 · deleted 24.5–25.2 · 294/296 18.5–21.6 | [calc] |

---

## Repository contents

```
publish/srl-281-haplotype-audit/
├── MANUSCRIPT.md            English preprint v1.2.0 (Tables 1–22 incl. 10b, 18b–18c, 21b; Figures 1–8; References 1–29)
├── MANUSCRIPT_KO.pdf        Korean manuscript PDF v1.2.0 (identical numbers)
├── sha256_manifest.txt      SHA-256 of all tracked package files (excluding .git)
├── README.md                this file
├── CITATION.cff             citation file (DOI 10.5281/zenodo.25672992 — v1.1.0 archived Version DOI; v1.2.0 local revision)
├── NOTICE.md                AI-collaboration, AF3 terms, prior-work respect, data attribution
├── LICENSE                  MIT (code)
├── LICENSE-DATA             CC BY 4.0 (manuscript, tables, figures, derived results)
├── terms_of_use.md          AlphaFold Server Output Terms of Use
├── .gitignore
├── figures/
│   ├── fig1_haplotype_missense_architecture.png       (300 dpi)
│   ├── fig2_biophysics_conservation_anatomy.png       (300 dpi)
│   ├── fig3_ancestry_allelic_series.png               (300 dpi)
│   ├── fig4_af3_srl932_serca2a_audit.png              (300 dpi; completed AF3 job: SRL 932 + SERCA2a, seed 11284)
│   ├── fig5_af3_srl857_serca2a_audit.png              (300 dpi; completed AF3 job: SRL 857 + SERCA2a, seed 11285)
│   ├── fig6_af3_srl857_4c_monomer_audit.png           (300 dpi; completed AF3 job: SRL 857 4-C monomer, seed 11287)
│   ├── fig7_af3_srl932_monomer_audit.png              (300 dpi; completed AF3 job: SRL 932 monomer, seed 11281)
│   └── fig8_af3_srl473_serca2a_audit.png              (300 dpi; completed AF3 job: SRL 473 canonical + SERCA2a, seed 11286)
├── inputs/
│   ├── af3_srl932_serca2a_complex.json   ← EXECUTED 2026-12-27 09:03 KST (seed 11284, 5 models)
│   ├── af3_srl857_serca2a_complex.json   ← EXECUTED 2026-12-27 09:15 KST (seed 11285, 5 models)
│   ├── af3_srl473_serca2a_complex.json   ← EXECUTED 2026-12-27 09:49 KST (seed 11286, 5 models)
│   ├── af3_srl932_monomer.json           ← EXECUTED 2026-12-27 09:37 KST (seed 11281, 5 models)
│   ├── af3_srl857_monomer.json           ← unsubmitted (5-C reference)
│   ├── af3_srl857_4Chap_monomer.json     ← EXECUTED 2026-12-27 09:24 KST (seed 11287, 5 models)
│   ├── SRL_sequences_verified.fasta      9 verified sequences (932 natural/chimera, 857 5C/4C, 473, 486, 431, SERCA2a, SERCA2b)
│   ├── SRL_sequence_metadata.json        lengths, SHA-256, coordinates, numbering, checks
│   └── README_inputs.md                  input notes and AF3 status
├── results/
│   ├── phase1/  transcript_reconstruction.json · gnomad_verification.json · afdb_structure_analysis.json · SRL_isoforms.fasta · reconstruct_stdout.txt
│   └── phase2/  candidate_variants.json · haplotype_scan.json · haplotype_scan_table.tsv · ortholog_conservation_294_296.json
│                · biophysics_comparison.json · rs201805957_audit.json · af3_srl932_serca2a_audit.json
│                · af3_srl857_serca2a_audit.json · af3_serca2a_10model_comparison.json · af3_srl857_4c_monomer_audit.json · af3_srl932_monomer_audit.json
│                · af3_srl473_serca2a_audit.json · af3_serca2a_15model_comparison.json
└── scripts/
    ├── README.md · requirements.txt
    ├── phase1/  4 scripts (reconstruct_srl.py, verify_gnomad.py, analyze_afdb.py, make_inputs.py)
    └── phase2/  11 Phase-2 scripts (01–10, incl. 05b) + 12_analyze_af3_serca2a.py + 13_fig4_5_af3_serca2a.py + 14_analyze_af3_monomer_857_4c.py + 15_fig6_af3_srl857_4c_monomer.py + 16_analyze_af3_monomer_932.py + 17_fig7_af3_srl932_monomer.py + 18_analyze_af3_srl473_serca2a.py + 19_fig8_af3_srl473_serca2a.py
```

**Not redistributed (by design):** the raw API cache `research/srl-281/data/` (11 MB) and `research/srl-281/phase2/data/` (44 MB); the AlphaFold DB coordinate files and the five AlphaFold Server output folders (`research/srl-281/af3_srl932_serca2a/`, 262 MB; `research/srl-281/af3_srl857_serca2a/`, 247 MB; `research/srl-281/af3_srl857_4c_monomer/`, ~35 MB; `research/srl-281/af3_srl932_monomer/`, ~41 MB; `research/srl-281/af3_srl473_serca2a/`, ~185 MB: CIF, full_data JSON, MSAs). To reproduce, fetch the public API responses with the `*_fetch_*.py` scripts, download the AlphaFold DB models AF-Q86TD4-1-F1 / AF-Q86TD4-F1 (v6) from <https://alphafold.ebi.ac.uk/entry/Q86TD4-1>, and point `SRL_AF3_932_DIR` / `SRL_AF3_857_DIR` / `SRL_AF3_MON857_4C_DIR` / `SRL_AF3_MON932_DIR` / `SRL_AF3_473_DIR` at the five AF3 output folders.

---

## Reproducing the results

```bash
# Working tree layout expected by the scripts: research/srl-281/ with data/ and phase2/data/ (API cache or network)
cd research/srl-281
python3 scripts/reconstruct_srl.py && python3 scripts/verify_gnomad.py \
  && python3 scripts/analyze_afdb.py && python3 scripts/make_inputs.py
cd phase2
for s in 01_fetch_exon_vep 02_fetch_ld_panel 03_candidate_variants 04_haplotype_scan \
         05_fetch_conservation 05b_fetch_core_conservation 06_orthologs_fetch \
         07_ortholog_alignment 08_biophysics_ptm 09_rs201805957_audit 10_figures; do
  python3 scripts/$s.py
done

# Five completed AF3 jobs (need the five AF3 output folders, not redistributed)
SRL_AF3_932_DIR=../af3_srl932_serca2a SRL_AF3_857_DIR=../af3_srl857_serca2a python3 scripts/phase2/12_analyze_af3_serca2a.py
SRL_AF3_932_DIR=../af3_srl932_serca2a SRL_AF3_857_DIR=../af3_srl857_serca2a python3 scripts/phase2/13_fig4_5_af3_serca2a.py
SRL_AF3_MON857_4C_DIR=../af3_srl857_4c_monomer python3 scripts/phase2/14_analyze_af3_monomer_857_4c.py
SRL_AF3_MON857_4C_DIR=../af3_srl857_4c_monomer python3 scripts/phase2/15_fig6_af3_srl857_4c_monomer.py
SRL_AF3_MON932_DIR=../af3_srl932_monomer python3 scripts/phase2/16_analyze_af3_monomer_932.py
SRL_AF3_MON932_DIR=../af3_srl932_monomer python3 scripts/phase2/17_fig7_af3_srl932_monomer.py
SRL_AF3_473_DIR=../af3_srl473_serca2a python3 scripts/phase2/18_analyze_af3_srl473_serca2a.py
SRL_AF3_473_DIR=../af3_srl473_serca2a python3 scripts/phase2/19_fig8_af3_srl473_serca2a.py
```

All scripts are unchanged copies of the working scripts (`scripts/phase2/` also contains the eight AF3 scripts, which locate the AF3 folders via `SRL_AF3_932_DIR` / `SRL_AF3_857_DIR` / `SRL_AF3_MON857_4C_DIR` / `SRL_AF3_MON932_DIR` / `SRL_AF3_473_DIR` or package-adjacent paths). Python 3.9+ with `numpy>=1.24`, `matplotlib>=3.7` (the Korean PDF builder uses `reportlab`, see `reports/source/` in the workspace, not part of the package).

**Rebuilding the Korean PDF** (not part of the package): `python3 reports/source/srl281_build_pdf.py` → `reports/2026-281-SRL-하플로타입-키메라-감사논문.pdf` and its copy `MANUSCRIPT_KO.pdf`.

---

## Citation

`CITATION.cff` is provided. **Version DOI (v1.1.0 archived; v1.2.0 is a local-only correction): [`10.5281/zenodo.25672992`](https://doi.org/10.5281/zenodo.25672992)** · **Version DOI (v1.0.0): [`10.5281/zenodo.25672295`](https://doi.org/10.5281/zenodo.25672295)** · **Concept DOI: [`10.5281/zenodo.25672294`](https://doi.org/10.5281/zenodo.25672294)** (resolves to the latest version, v1.1.0) · **Zenodo record:** [`https://zenodo.org/records/25672992`](https://zenodo.org/records/25672992) (v1.1.0) · [`https://zenodo.org/records/25672295`](https://zenodo.org/records/25672295) (v1.0.0) · **GitHub repository:** [`jacobach5025-blip/srl-281-haplotype-audit`](https://github.com/jacobach5025-blip/srl-281-haplotype-audit)

```bibtex
@misc{gilboda2026srl281,
  author       = {Gilboda (@gilboda1)},
  title        = {Haplotype--missense architecture of the SRL (sarcalumenin) long-form exon and a chimera
                  trap in the 932-aa sequence: an independent, honest audit of Claude Conjecture #281},
  year         = {2026},
  month        = dec,
  note         = {Version 1.2.0, 2026-12-28 (업데이트: 2026-12-28 23:10 KST); archived Version DOI is v1.1.0 (10.5281/zenodo.25672992). Preprint, not peer reviewed.
                  ORCID: 0009-0007-7658-6561. Zenodo DOI: 10.5281/zenodo.25672992 (v1.1.0 Version DOI; v1.0.0: 10.5281/zenodo.25672295; Concept DOI: 10.5281/zenodo.25672294).},
  howpublished = {\url{https://zenodo.org/records/25672992}},
  doi          = {10.5281/zenodo.25672992},
  orcid        = {0009-0007-7658-6561}
}
```

**Author ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)

**Related prior work (cited as prior studies, not ours):** Robinson, Zenodo `10.5281/zenodo.25368024` (2026-12-18); Li, Zenodo `10.5281/zenodo.25405588` (2026-12-19); Abdel Monsef, Zenodo `10.5281/zenodo.25451443` (2026-12-20); Wilder, GitHub `jaredwilder/srl-rs58255304-allele-balance`; Sarapultsev & Hu, Zenodo `10.5281/zenodo.25532710` (2026-12-22); his-slowlife (Thale), GitHub `his-slowlife/thale-srl-conjecture-281` v2.2.1-pre-host (2026-12-24–26). Conjecture: Anthropic, *Claude Conjectures #281*, Version 1, 17 Dec 2026, <https://conjectures.claude.com/genome-gazing/281>.

---

## Licence and data attribution

- **Code (`scripts/`):** MIT — see [`LICENSE`](LICENSE).
- **Manuscript, tables, figures, derived results (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`, `figures/`):** CC BY 4.0 — see [`LICENSE-DATA`](LICENSE-DATA).
- **AlphaFold Server output** (the five completed jobs, 25 models: summary confidence metrics, PAE-derived statistics, pLDDT, distances): subject to the **AlphaFold Server Output Terms of Use** — see [`terms_of_use.md`](terms_of_use.md) and <https://alphafoldserver.com/output-terms>. Used only for non-commercial academic research and open publication; no commercial use, no ligand-docking automation, no model training. No AF3 output coordinates are redistributed.
- **Source data:** Ensembl REST, gnomAD v4.1.1, UniProt, NCBI (Gene, ClinVar), UCSC hg38 conservation tracks, AlphaFold Protein Structure Database v6, GTEx v10, Open Targets, GWAS Catalog v2, FinnGen R12/R13, BioBank Japan PheWeb, 1000 Genomes Phase 3 — see [`NOTICE.md`](NOTICE.md). No individual-level human data are redistributed.
- **Prior-team public files** were read for comparison only; their content remains theirs (see NOTICE §3).

---

## 국문 요약

**「SRL(사르칼루메닌) 장형 exon의 하플로타입–미스센스 구조와 932-aa 서열의 키메라 함정 — Claude Conjecture #281 독립 감사」** — Gilboda (@gilboda1), **Ph.D.** · ORCID 0009-0007-7658-6561 ·
v1.2.0 · **업데이트: 2026-12-28 23:10 KST** · DOI **`10.5281/zenodo.25672992`**(v1.1.0 archived Version DOI, v1.2.0은 로컬 전용 교정, v1.0.0 Version DOI `10.5281/zenodo.25672295`, Concept `10.5281/zenodo.25672294`, Zenodo record `https://zenodo.org/records/25672992`; GitHub `jacobach5025-blip/srl-281-haplotype-audit`) · 선행 6팀(Robinson·Li·Abdel Monsef·Wilder·Sarapultsev & Hu·Thale)의 공개물을 정직하게 인용한다.

### 핵심 결론

1. **선행연구 장부(Novelty ledger)부터.** 난제 #281 공개 후 9일 만에 6개 독립 그룹이 감사·펩타이드·coloc·allele balance·AF3 프로토콜을 발표했다(Robinson 12-18, Li 12-19, Abdel Monsef 12-20, Wilder 12-19~21, Sarapultsev & Hu 12-22, Thale 12-24~26). Robinson은 이미 930/932 일치와 p.N294S/p.S296A를, Thale은 이미 pLDDT/IDR 해부(59.28/35.31/33.63/83.92)를 보고했다. Phase 1의 "6팀 어느 곳도 겹치는 분석을 안 했다"는 서술은 **과장**이었고 이 논문에서 정정한다.
2. **1000G 위상 하플로타입 구조.** exon 변이 757 → 코딩 53(AF ≥ 0.1%) → LD-core 7. 위상 2,504명(5,008 hap)의 2×4 표(원고 표 10b): 4-C S294/A296 2,490, N294/S296 4; 5-C S294/A296 4, N294/S296 2,268, N294/A296 241, S294/S296 1. **4-C(결실) 2,494개 중 2,490개(99.84%)가 `rs9924822-C`(p.Asn294Ser)와 `rs9922726-C`(p.Ser296Ala)를 함께 가진다**. 4-C에 N294/S296 조합도 4개(0.16%) 존재하나(2개는 단순 위상 전환 오류로 설명 어려움) 이들에서 932-aa 전장 단백질 발현 증거는 없다. 5-C(2,514개) 중 294S는 5개(0.20%)뿐 — **294S는 결실과 분리 불가**. **296A는 5-C에 245개(5-C의 9.75%, 전체 4.89%)**이며 그중 **241개가 N294/A296 재조합 클래스(전체 4.81%; AMR 5-C 내 20.47% = AMR 전체의 12.7%)**로 결실과 분리 가능하다. 4-C 두 갈래의 S294/A296 일치율은 369A 100%(1,557/1,557), 369G 99.57%(933/937)다. 294/296 두 자리에서 4-C의 99.84%가 **UniProt Q86TD4-1**과 일치하나, LD-core 코딩 4자리 **F161/S294/A296/G346 동시 일치율은 57.06%(1,423/2,494)**가 상한이다.
3. **키메라 함정 — 하플로타입 불일치/서열 선택 위험.** GRCh38에 결실만 적용한 932는 N294/S296으로, 4-C에서는 희귀(4/2,494 = 0.16%)하여 자연계에 없는 서열은 아니지만 우세한 4-C 산물(99.84% S294/A296)과는 하플로타입이 다르다. **Thale의 공개 `SRL_932.fasta`가 이 GRCh38-결실-단독 서열**(294=N, 296=S)이어서, 그들의 "N294 NQS" N-글리코실화 시퀀온은 자연 4-C 932-aa에는 해당하지 않는다. Sarapultsev & Hu는 자연 Q86TD4-1을 사용했고, Li의 펩타이드(P1–P5)는 294/296을 덮지 않는다.
4. **자연 vs 키메라는 물리화학적으로 사실상 동일.** 순전하 −108.0, pI 4.04, GRAVY −0.723 vs −0.728, 트립신 절단 경계 동일. 차이는 5-C 전용 N294–Q295–S296 시퀀온과 77-aa 트립신 펩타이드 288–364의 질량뿐(자연 7,849.990 Da vs 키메라 7,892.995 Da; Δ +43.0058 Da; 3+ m/z 2617.67 vs 2632.01). **발표된 어떤 MS 펩타이드도 294/296을 덮지 않는다**(Li P1–P5, Sarapultsev 41/41 자연 서열 일치).
5. **보존도 자기반증.** 294·296 코돈은 phyloP100way −1.684 / −2.170으로 삽입부 코돈 449개 중 **하위 6.7%·3.1% 백분위**(phastCons 0.0), 코어 480–932 평균은 +5.014(98.5% phastCons > 0.5). 29종 포유류 장형 정렬(코어 일치 89.2–100%)에서 294 일치 3/29, 296 일치 6/29(마우스 E/K, 토끼 D/V). → **미스센스가 기능적 원인이라는 가설(H1/H4)은 지지되지 않음**(미묘한 효과를 배제하지는 않음), 하플로타입 교란은 통계적 교란 변수로만 유효.
6. **`rs201805957`(p.Gln176Ter) 자연 KO 감사.** gnomAD v4 joint 2,164/439,336 = 0.493%, **동형접합 63명(SAS 62)**. 1000G에서 A 하플로타입 58개(SAS 57, EAS 1)는 **100% 5-C 위**(4-C 0개). PTC→마지막 exon 경계 **1,462 nt(486형 ENST00000572111) / 1,236 nt(857형 ENST00000990818) → NMD 예측**, bypass exon 안에 있어 우회 불가. ClinVar 0, GWAS Catalog 0, Open Targets 없음; SRL은 LoF 관용(pLI 0.0001, LOEUF 0.825). → 5-C 배경의 857/486 산물을 NMD로 제거할 것으로 예측될 뿐(단백질 수준 직접 측정 없음), **294S·결실을 296A와 분리하지 못한다**.
7. **Phase 1 재현(요약).** 486/932/857 aa; 참조 동형접합 17,298/75,984 = 22.77%(EAS 52.27%, AFR 6.19%, NFE 26.47%, SAS 39.42%; exome 30.25%); SAS exact HWE p=0.0467(경계); UniProt frameshift flag는 부분 cDNA CAD89901.1에 대한 것(원문의 사실 오류); 75-aa 결실은 무질서 산성 스페이서(pLDDT 33.63, 100% < 50, D/E 25.3%, 코어 83.92, 마우스·토끼 일치 42.7%·41.3% vs 코어 96.7%·97.4%).
8. **실측 AF3 5건·25모델(2026-12-27 09:03/09:15/09:24/09:37/09:49 KST 도착).** 6개 입력 중 **① `SRL 932 (Q86TD4-1, S294/A296) + SERCA2a`(seed 11284), ② `SRL 857 (ENSP00000660635, N294/S296) + SERCA2a`(seed 11285), ③ `SRL 857 (4-C 하플로타입, S294/A296)` 단량체(seed 11287), ④ `SRL 932 (Q86TD4-1, 자연 4-C, S294/A296)` 단량체(seed 11281), ⑤ `SRL 473 (canonical 단축형, Q86TD4-2 = 932의 1–20 + 480–932) + SERCA2a`(seed 11286) 각 5모델 실행 완료**, 남은 1건(857 5-C 단독체) 미실행. **단일 seed(n=1/조건) 주의:** 5모델은 독립 반복이 아니며 모든 범위는 기술통계다. `has_clash`=0.0은 AF3 전역 플래그로 국소 충돌(473 m4 0.323 Å, 857 m3 0.721 Å)을 배제하지 않는다. **932 복합체:** ipTM 0.18–0.23(model_0 0.23), pTM 0.46–0.47, chain pTM SRL 0.40–0.42 / SERCA2a 0.65–0.69; PAE 최소 18.6–29.2 Å·**중앙값 31.5 Å(5/5)**; Cα pLDDT IDR(21–479) 24.4–26.0, 결실 405–479 23.3–24.0, 코어 480–932 71.8–76.0, 294 23.6–26.8, 296 23.9–26.6; 최소거리 294 19.23–37.50 Å, 296 18.35–34.51 Å(접촉 **0/5**), 결실 구간 2.79 Å(m2 우연 접촉; 그 외 14.75–26.85 Å). **857 복합체:** ipTM 0.17–0.19(m0 0.18, m1 0.19, m2 0.19, m3 0.17, m4 0.17), pTM 0.47–0.48, chain pTM SRL 0.43–0.44 / SERCA2a 0.65–0.69; PAE 최소 24.2–26.7 Å·**중앙값 31.3–31.5 Å**; Cα pLDDT IDR(21–404) 23.5–25.7, 코어 405–857 74.7–76.3, 294 23.0–25.4, 296 23.2–25.5; 최소거리 294 10.36–60.54 Å, 296 9.42–55.82 Å(접촉 **0/5**), IDR 최소 0.72 Å(m3 무질서 꼬리 근접/충돌성 아티팩트; 그 외 1.80–8.97 Å). **473 복합체(v1.1.0 신규):** ipTM **0.15–0.17**(m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66; PAE 최소 27.1–28.9 Å·**중앙값 30.6–31.1 Å**; Cα pLDDT 코어(21–473) **75.8–76.3**, 신호펩타이드(1–20) 29.0–31.9, SERCA2a 82.6–84.4; 코어–SERCA2a 최소거리 1.90–2.59 Å(m0–m3), **m4는 0.32 Å 중원자 충돌 아티팩트**(SRL 루프 407–SERCA2a 26, 1.0 Å 미만 원자쌍 4개, 1.5 Å 미만 9개; `has_clash` 플래그는 5/5 0.0). **857 4-C 단량체:** pTM **0.51–0.52**(m0–m3 0.52, m4 0.51), fraction_disordered **0.51–0.52**, has_clash 0.0; 코어(405–857) 평균 Cα pLDDT **86.5–86.8**, IDR(21–404) **22.0–22.4**, 294(S) **17.9–20.7**, 296(A) **20.4–22.2**. **932 자연 단량체:** pTM **0.48–0.49**(m0 0.49, m1–m4 0.48), fraction_disordered **0.55**(5/5), has_clash 0.0; 코어(480–932) 평균 Cα pLDDT **86.0–86.4**, IDR(21–479) **22.9–23.3**, 결실 루프(405–479) **24.5–25.2**, 294(S) **18.5–19.5**, 296(A) **19.8–21.6**. → **세 복합체 모두 정적 1:1 고신뢰 계면 미예측(uninformative / low-confidence negative)**이며 ‘결합하지 않는다’가 아니다 — **산성 IDR(459 aa)을 통째로 없앤 473조차 고정 계면이 예측되지 않았고(ipTM 0.15–0.17, 932·857보다 오히려 낮음)**, 이는 정적 예측의 한계(막·ATP/Ca²⁺·보조인자·전장 전하 미반영)이지 IDR 하나의 탓이 아니다. 정적 단량체 비교에서 932 코어(86.0–86.4)와 857 4-C 코어(86.5–86.8)의 pLDDT 범위는 유사했고 405–479 결실은 무질서 영역을 줄였다(fraction_disordered 0.55 → 0.51–0.52; pTM 0.48–0.49 → 0.51–0.52). 다만 조건당 seed 1개(n=1)이므로 이는 기술적 관찰이며, 구조 불변성을 입증하지 못하고 복합체 코어 pLDDT 저하(~72–76; 473 75.8–76.3)의 원인(샘플링 변이·복합체 문맥 효과·정적 탐색 거동)도 이 설계로는 정할 수 없다.

### 정직한 한계

- 원문 RNA-seq 정량(0.39, 45 vs 3,649, 665 vs 143, 6/16%, 13/32%, 695/759), 영장류 126종 정렬, 엑손 내 다른 희귀 frameshift는 재현하지 않았다. GTEx v10 sQTL은 방향만 지지한다.
- phyloP100way는 100-척추동물 기반이고 삽입부는 저복잡도라 294/296 정렬 대응이 불확실하다. "보존 신호 없음"이지 "기능 없음"의 증명은 아니다.
- N-글리코실화 시퀀온·인산화 모티프는 서열 기반 예측이고 실험 근거는 없다. 1000G 2,504명 위상 데이터로 소수 인종(SAS·AMR) 추정은 불확실하다.
- rs201805957의 QRS/HR/AF/HCM GWAS 요약통계 직접 추출은 하지 않았다(Robinson의 underpowered null 2건만 인용).
- 선행팀 공개 파일은 Robinson 6문서·Thale 주요 문서·FASTA·Sarapultsev zip·Li PDF만 직접 열었다(Thale 전체 파일 정독 아님).
- AF3는 6개 입력 중 5건 실행(932·857·473 + SERCA2a 복합체 15모델; 857 4-C·932 단독체 10모델; 총 25모델), 정적 예측(ΔΔG·친화도 없음)이며 **조건당 seed 1개(n=1)뿐**이라 5모델은 독립 반복이 아니고 모든 범위는 기술통계다. 복합체 3건은 low-confidence negative, 단독체는 접힘만 시험(결합 시험 아님)이다. 473 m4의 0.32 Å 접촉과 857 m3의 0.721 Å 국소 겹침은 충돌 아티팩트이지 계면이 아니며, AF3 전역 `has_clash` 플래그는 0.0이다. 날 것 좌표·PAE는 비배포라 패키지에서 외부 재측정은 불가능했다. 남은 1건(857 5-C 단독체)은 미제출.
- 본 문서는 계산 프리프린트이며 동료심사 전·습식 실험 전 단계다. 의료 조언이 아니며, v1.2.0은 v1.1.0의 로컬 전용 교정이고 Zenodo·DOI는 변경하지 않았다. v1.1.0 Version DOI는 10.5281/zenodo.25672992, v1.0.0 Version DOI는 10.5281/zenodo.25672295, Concept DOI는 10.5281/zenodo.25672294다.
