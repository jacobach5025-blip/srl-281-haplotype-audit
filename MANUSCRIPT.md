# Haplotype–missense architecture of the SRL (sarcalumenin) long-form exon and a chimera trap in the 932-aa sequence: an independent, honest audit of Claude Conjecture #281

**Author:** Gilboda (@gilboda1), Ph.D. · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)  
**Affiliation:** Independent researcher (open-science computational study)  
**Version:** 1.2.0 · **업데이트: 2026-12-28 23:10 KST**  
**Revision note (v1.2.0, 2026-12-28):** full correction after an independent mathematical/statistical audit of v1.1.0 — joint 2×4 haplotype table (4 rare 4-C·N294/S296 haplotypes), 4-site Q86TD4-1 concordance upper bound 57.06%, corrected Table 19 values, single-seed (n = 1/condition) AF3 caveat, 857-transcript NMD distance 1,236 nt, and softened interpretation claims.  
**Preprint status:** Not peer reviewed; computational re-analysis of public data; no new wet-lab data. Five of the six prepared AlphaFold Server inputs were executed — SRL 932 (Q86TD4-1) + SERCA2a (seed 11284, 5 models), SRL 857 (ENSP00000660635) + SERCA2a (seed 11285, 5 models), SRL 473 (canonical short isoform, Q86TD4-2) + SERCA2a (seed 11286, 5 models), SRL 857 (4-C haplotype, S294/A296) monomer (seed 11287, 5 models), and SRL 932 (natural 4-C, S294/A296) monomer (seed 11281, 5 models); 25 models in total. Their summary statistics are reported in §3.9 and Figures 4–8. The remaining one input (857 5-C monomer) remains unsubmitted.  
**Conjecture:** Anthropic, *Claude Conjectures — Conjecture #281*, Version 1, 17 Dec 2026, <https://conjectures.claude.com/genome-gazing/281>  
**Licence:** manuscript, tables and figures CC BY 4.0 (`LICENSE-DATA`); code MIT (`LICENSE`).  
**AlphaFold Server Output Terms of Use:** the five completed AlphaFold Server jobs (25 models) and the summary statistics derived from them are subject to the AlphaFold Server Output Terms of Use (<https://alphafoldserver.com/output-terms>; full text in `terms_of_use.md`). No AF3 output coordinates, PAE matrices or MSAs are redistributed; only derived summary statistics are reported.  
**DOI:** [10.5281/zenodo.25672992](https://doi.org/10.5281/zenodo.25672992) (v1.1.0 Version DOI; v1.0.0 Version DOI [10.5281/zenodo.25672295](https://doi.org/10.5281/zenodo.25672295); Concept DOI [10.5281/zenodo.25672294](https://doi.org/10.5281/zenodo.25672294); Zenodo record <https://zenodo.org/records/25672992>). **Repository:** <https://github.com/jacobach5025-blip/srl-281-haplotype-audit>.

---

## Abstract

**Background.** Conjecture #281 (Version 1, 17 Dec 2026) proposes that a common 1-bp deletion, `rs58255304`, restores the reading frame of a long-form exon of *SRL* (sarcalumenin, `16p13.3`) to encode a 932-aa protein, that the GRCh38 reference allele instead frameshifts to 486 aa, and that use of an upstream 5′ splice site yields an 857-aa isoform lacking residues 405–479 of the 932-aa protein. In the nine days after release, at least six independent groups (Robinson; Li; Abdel Monsef; Wilder; Sarapultsev & Hu; his-slowlife/"Thale") published audits, proteoform analyses, colocalisation, allele-balance analyses, peptide re-analyses and experimental protocols. A first local audit (Phase 1) reproduced the molecular core of the conjecture but overstated its own novelty. This paper reports the Phase-2 dissection that corrects that overstatement and tests what remains genuinely open: the ancestry-resolved haplotype structure of the long-form exon, the difference between the natural 932-aa sequence and a widely used chimeric sequence, and the limits of the natural-knockout allele `rs201805957`.

**Methods.** We screened all 757 Ensembl variants in the long-form exon (`chr16:4,206,727–4,208,104`, ENST00000572111), selected 53 coding variants with allele frequency ≥0.1%, and scanned the seven in linkage-disequilibrium core variants across 2,504 phased 1000 Genomes Phase-3 samples (5,008 haplotypes; 4-C deletion 2,494; 5-C reference 2,514). We compared the natural 932-aa protein (UniProt Q86TD4-1; S294/A296) with the GRCh38-deletion-only "chimera" (N294/S296) for charge, pI, GRAVY, tryptic peptides, monoisotopic masses, published mass-spectrometry peptides and PTM motifs. Conservation was measured with UCSC hg38 phyloP100way/phastCons100way codon means and Gotoh alignments of 29 mammalian long-form orthologues. The nonsense allele `rs201805957` (p.Gln176Ter) was audited in gnomAD v4 (genome, exome, joint), 1000 Genomes, ClinVar, GWAS Catalog, Open Targets and transcript-structure/NMD terms. Five AlphaFold Server jobs were analysed (25 models in total): SRL 932 (Q86TD4-1, natural 4-C sequence S294/A296) + SERCA2a (P16615-2), seed 11284; SRL 857 (ENSP00000660635, 5-C reference sequence N294/S296) + SERCA2a, seed 11285; SRL 473 (canonical short isoform ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932) + SERCA2a, seed 11286; the SRL 857 (4-C haplotype, S294/A296) monomer, seed 11287; and the SRL 932 (natural 4-C, S294/A296) monomer, seed 11281 — for ipTM/pTM, cross-chain PAE, pLDDT, disorder fraction and heavy-atom distances. The remaining prepared input (857 5-C monomer) remains unsubmitted.

**Results.** (1) *Haplotype architecture.* Of 53 coding variants, seven are LD-core (r² ≥ 0.2 with `rs58255304` in any ancestry). In phased 1000 Genomes data (2,504 individuals; 5,008 haplotypes), the joint 2×4 table of 4-C/5-C by residues 294/296 is: **S294/A296 2,490 (4-C) and 4 (5-C); N294/S296 4 (4-C) and 2,268 (5-C); N294/A296 0 (4-C) and 241 (5-C); S294/S296 0 (4-C) and 1 (5-C); totals 2,494 4-C and 2,514 5-C** (Table 10b). Thus **2,490 of 2,494 4-C (deletion) haplotypes (99.84%) carry `rs9924822-C` (p.Asn294Ser; Ser294) and `rs9922726-C` (p.Ser296Ala; Ala296)**; 4 rare 4-C haplotypes carry N294/S296 (the GRCh38-deletion-only combination; 2 of the 4 are not easily explained by a simple phasing switch error), with no expression evidence for a 932-aa full-length protein from those 4; 294S is on 5 of 2,514 5-C haplotypes (0.20%). **`rs9922726-C` (296A) is present on 245 of 2,514 5-C haplotypes (9.75% of 5-C; 4.89% of all haplotypes; 20.47% of 5-C in AMR = 12.7% of all AMR haplotypes)** — of these 245, **241 are the `N294/A296` recombinant class (9.59% of 5-C; 4.81% of all haplotypes)** that separates 296A from the deletion, whereas 294S cannot be separated from 4-C in common human haplotypes. The 4-C class splits into two sub-branches (369A 31.1%, 369G 18.6% of all haplotypes): concordance with S294/A296 is **100% (1,557/1,557) in 369A and 99.57% (933/937) in 369G**. At the two 294/296 sites 99.84% of 4-C haplotypes match UniProt Q86TD4-1, but across the four LD-core coding sites **F161/S294/A296/G346 the concordance is only 57.06% (1,423/2,494)**, an upper bound on full-length Q86TD4-1 match. The GRCh38-deletion-only translation (N294/S296) is therefore a **haplotype-mismatch / sequence-selection risk** (rare on 4-C, 0.16%, not absent from nature), not the major human 4-C product. (2) *Natural vs chimera.* Natural and chimeric 932-aa proteins are physico-chemically equivalent (net charge −108.0 at pH 7.4, pI 4.04, GRAVY −0.723 vs −0.728; identical tryptic cleavage boundaries). The only differences are a 5-C-specific N-glycosylation sequon N294–Q295–S296 and the mass of the 77-aa tryptic peptide 288–364 (7,849.990 vs 7,892.995 Da; Δ +43.0058 Da; 3+ m/z 2617.67 vs 2632.01). No published SRL peptide (Li P1–P5; 41/41 Sarapultsev peptides) covers residues 294/296. (3) *Conservation self-falsification.* Codons 294 and 296 rank in the bottom 6.7% and 3.1% of insertion codons by phyloP100way (−1.684 and −2.170; phastCons 0.0), versus a core codon mean of +5.014 (98.5% phastCons > 0.5). Across 29 mammalian long-form orthologues, 294 matches human S in 3/29 species and 296 matches A in 6/29. These observations do not support the functional-missense hypothesis, but they do not prove that the variants have no subtle effect. (4) *Natural NMD-predicted LoF.* `rs201805957` (nonsense, p.Gln176Ter; 63 homozygotes in gnomAD v4 joint, 62 SAS) lies 100% on 5-C chromosomes in 1000 Genomes (57 SAS + 1 EAS; 0 on 4-C); its PTC is 1,462 nt upstream of the last exon–exon junction in the 486-aa transcript (1,236 nt in the 857-aa bypass transcript) and predicts NMD. It is therefore predicted to remove 857-aa and 486-aa products from a 5-C background (NMD-mediated; residual escape/product not directly measured) and does **not** decouple the 4-C deletion or 294S from 296A. (5) *Prior-team files.* The "SRL-932" sequence used by Thale's public pipeline (`reference/derived/SRL_932.fasta`) is the GRCh38-deletion-only sequence N294/S296 (a haplotype mismatch with the major 4-C product), not Q86TD4-1; Sarapultsev & Hu used the natural sequence; Li's peptides do not span 294/296. (6) *Five completed AlphaFold 3 jobs (25 models; single seed per condition, n = 1).* Single-seed caveat: one seed per condition; the five models per job are not independent replicates and all ranges are descriptive, not confidence intervals. (a) SRL 932 (Q86TD4-1; S294/A296) + SERCA2a (seed 11284): ipTM **0.18–0.23** (model_0 0.23), pTM 0.46–0.47, chain pTM SRL 0.40–0.42 / SERCA2a 0.65–0.69, cross-chain PAE (SRL→SERCA2a) minimum 18.6–29.2 Å and **median 31.5 Å in 5/5 models**, IDR (21–479) Cα pLDDT 24.4–26.0, deleted segment (405–479) 23.3–24.0, core (480–932) 71.8–76.0, 294/296 pLDDT 23.6–26.8, and no ≤4.5 Å contact of 294 or 296 with SERCA2a in any model (minimum distance 19.23–37.50 Å and 18.35–34.51 Å; deleted segment 2.79 Å in model_2 only, otherwise 14.7–26.9 Å). (b) SRL 857 (ENSP00000660635; N294/S296) + SERCA2a (seed 11285): ipTM **0.17–0.19** (m0 0.18, m1 0.19, m2 0.19, m3 0.17, m4 0.17), pTM 0.47–0.48, chain pTM SRL 0.43–0.44 / SERCA2a 0.65–0.69, cross-chain PAE minimum 24.2–26.7 Å and **median 31.3–31.5 Å**, IDR (21–404) 23.5–25.7, core (405–857) 74.7–76.3, 294/296 pLDDT 23.0–25.4 / 23.2–25.5, no ≤4.5 Å contact of 294 or 296 in 0/5 models (294 10.36–60.54 Å, 296 9.42–55.82 Å; IDR minimum 0.72 Å in m3 — disordered-tail proximity/collision-like artifact — to 8.97 Å). (c) SRL 857 4-C haplotype (S294/A296) monomer (seed 11287): pTM **0.51–0.52** (m0–m3 0.52, m4 0.51), fraction_disordered **0.51–0.52**, has_clash 0.0, C-terminal core (405–857) mean Cα pLDDT **86.5–86.8** (confident fold retained), IDR (21–404) **22.0–22.4** (fully disordered), 294(S) **17.9–20.7**, 296(A) **20.4–22.2**. (d) SRL 932 natural 4-C (Q86TD4-1; S294/A296) monomer (seed 11281): pTM **0.48–0.49** (m0 0.49, m1–m4 0.48), fraction_disordered **0.55** (5/5), has_clash 0.0, core (480–932) mean Cα pLDDT **86.0–86.4**, IDR (21–479) **22.9–23.3**, deleted loop (405–479) **24.5–25.2**, 294(S) **18.5–19.5**, 296(A) **19.8–21.6**. (e) SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2; 932 residues 1–20 + 480–932; no long-form insertion) + SERCA2a (seed 11286): ipTM **0.15–0.17** (m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66, cross-chain PAE minimum 27.1–28.9 Å and **median 30.6–31.1 Å**, core (21–473) Cα pLDDT **75.8–76.3**, signal peptide (1–20) 29.0–31.9, SERCA2a 82.6–84.4; core–SERCA2a minimum heavy-atom distance 1.90–2.59 Å in m0–m3, while model_4 is a steric-clash artifact (SRL loop 407 to SERCA2a 26 at **0.32 Å**; 4 atom pairs < 1.0 Å, 9 < 1.5 Å; AF3 global has_clash flag 0.0 in 5/5 — the flag does not exclude local overlaps, and a 0.721 Å local overlap is also present in the 857 complex model_3). **All three complex jobs** failed to give a high-confidence static 1:1 SERCA2a interface — removing the entire 459-aa acidic IDR does not restore one (ipTM is if anything lower, 0.15–0.17), so the low static confidence is not explained by the IDR alone: in these single-seed static predictions the C-terminal core does not form a fixed 1:1 SERCA2a dock. The C-terminal core pLDDT ranges were similar across the three single-seed complexes (932 71.8–76.0; 857 74.7–76.3; 473 75.8–76.3) and across the two single-seed monomers (932 86.0–86.4 vs 857 4-C 86.5–86.8); the 405–479 deletion shortened the disordered region (fraction_disordered 0.55 → 0.51–0.52). Because each condition was run with a single seed (n = 1), these descriptive similarities do not establish structural invariance, and the cause of the lower core pLDDT in the co-folding complexes (~72–76) is not determined. These are uninformative / low-confidence negatives, not evidence that SRL never binds SERCA2a (Ca²⁺-dependent transient interactions, membrane/cofactor context and the static 1:1 test limit this approach). The 932 complex job used the natural 4-C sequence (S294/A296), the 857 complex job the 5-C reference sequence (N294/S296), the 473 complex job the canonical short sequence (which lacks residues 294/296 of the 932 numbering), and both monomer jobs the 4-C 857 (S294/A296) and natural 4-C 932 (S294/A296) sequences.

**Conclusions.** The honest contribution of this package is narrower than a "first audit": (i) an ancestry-resolved, phased haplotype map of the *SRL* long-form exon showing that 296A is separable from the deletion (245/2,514 5-C haplotypes = 9.75%, of which 241 are N294/A296 = 4.81% of all haplotypes) but 294S is not, together with 4 rare 4-C·N294/S296 haplotypes and a 57.06% upper bound on full-length Q86TD4-1 match at four LD-core sites; (ii) a quantitative natural-vs-chimera comparison showing that the missense differences are biophysically negligible and unobserved in all published mass-spectrometry peptides; (iii) the demonstration that Thale's public 932-aa sequence is the GRCh38-deletion-only haplotype (N294/S296), a sequence-selection mismatch; (iv) an NMD/ancestry/database audit of the natural LoF allele; and (v) five honest AF3 results (25 models; single seed per condition): three low-confidence negatives for the SERCA2a complexes (932, 857 and 473; 15 models) — even with the whole 459-aa acidic IDR removed (473) no confident static 1:1 interface is predicted (ipTM 0.15–0.17) — and similar core-fold pLDDT in two single-seed monomers (932 86.0–86.4; 857 4-C 86.5–86.8; descriptive only) with low-pLDDT IDRs (5 models each; the 405–479 deletion shortened the disordered region, fraction_disordered 0.55 → 0.51–0.52); 857 5-C monomer unsubmitted. The 294/296 missense variants are not supported as causal by conservation and biophysical equivalence, though this does not exclude a subtle functional effect; the haplotype–missense confounding remains a statistical confounder. Any structural, biophysical or proteomic work on the 932-aa product should use UniProt Q86TD4-1 (S294/A296), report the full 4-site haplotype, and state its haplotype explicitly.

**Keywords:** sarcalumenin; SRL; rs58255304; rs9924822; rs9922726; rs201805957; 1000 Genomes phased haplotypes; haplotype–missense confounding; chimera sequence; tryptic peptide; phyloP100way; AlphaFold Database; AlphaFold Server; SERCA2a; Claude Conjecture #281

---

## 1. Introduction

### 1.1 The conjecture

Conjecture #281 [1] concerns human *SRL* (sarcalumenin; Ensembl `ENSG00000185739`, NCBI Gene 6345, MIM 604992; minus strand; `chr16:4,189,374–4,242,080`, GRCh38; cytoband **16p13.3** — a "16p12.3" label in the working brief was an error). The long-form exon `ENSE00002643237` (`chr16:4,206,727–4,208,104`, 1,378 nt on the reference) carries a 5-cytosine / 5-guanine run; the GRCh38 (5-C; 5-G on the transcript) reference allele adds one base at the exon end and frameshifts to a 486-aa NMD product (ENST00000572111.1), whereas the 1-bp deletion allele `rs58255304` (4-C) restores the frame to encode a 932-aa protein, and use of an upstream 5′ splice site removes 226 nt (reference) / 225 nt (deletion) to give an 857-aa isoform (ENST00000990818, ENSP00000660635). The conjecture reported ~45% reference allele frequency, 17,298/75,984 (22.8%) reference homozygotes in gnomAD genomes (6.2% AFR to 52.3% EAS), 63 homozygotes for the nonsense variant `rs201805957`, RNA allelic ratios, QRS-duration GWAS and colocalisation signals (H4 = 0.996) and linked variants. The full list of original claims is given in Table 4 (verdicts).

The canonical short isoform (473 aa; MANE Select ENST00000399609.7 / NM_001098814.2) equals UniProt Q86TD4-2 and corresponds to residues 1–20 plus 480–932 of the 932-aa protein. The 486-aa reference read-through product equals TrEMBL I3L4D6. `SRL` encodes sarcalumenin, a luminal sarcoplasmic-reticulum glycoprotein of skeletal and cardiac muscle that has been discussed as a SERCA2a-stabilising factor (Shimura et al. 2007; Jiao et al. 2009, as cited in [1]).

### 1.2 Prior independent work already exists: the novelty ledger

Within nine days of the conjecture, at least six independent groups published audits, proteoform analyses, colocalisation analyses, allele-balance analyses, peptide re-analyses or experimental protocols (Table 1). This must be stated before any claim to novelty: a "first independent audit" title was already taken by Robinson (18 Dec 2026). The Phase-1 working report of this lab had stated that none of the six teams had combined the 75-aa deletion anatomy with the haplotype–missense analysis; **direct inspection of the public repositories (this work, §3.7) showed that statement to be overstated** and it is corrected here. Robinson's `c281_followup.md` explicitly writes that the GRCh38 deletion-only 932-aa sequence "matches UniProt Q86TD4-1 at 930/932 residues, differing exclusively at the two tightly linked common Exon 2 missense polymorphisms p.N294S (rs9924822) and p.S296A (rs9922726)", and Thale's `sequence_audit.md` names the same two residues. Phase 1 itself reported the two missense variants, the AlphaFold DB disorder anatomy and the pLDDT profile (Thale's `proteoform_biophysics` README also reports pLDDT 59.28/35.31/33.63/83.92, metapredict and IDR status). What remained genuinely new after that inspection is listed in the last column of Table 1.

| # | Group (date) | Public record (DOI / URL) | What it already reported | Overlap with the present work |
|---|---|---|---|---|
| P1 | **Andrew Robinson** (`andrewrobinson8-blip`), 2026-12-18 | Zenodo `10.5281/zenodo.25368024` (Catalog I, 16 conjectures incl. #281); GitHub `claude-conjectures-verifications` — `reports/c281_{auditor,followup,peer_reviewer,remeasure_redteam,librarian}.md`, `feedback/conjecture_281.md` | Re-measured GRCh38/UniProt/gnomAD v4.1.1/GTEx v10/Open Targets 26.09; audited the conjecture's 4 SVGs; corrected the UniProt frameshift-flag interpretation; showed rs201805957 is 687 bp upstream of the bypass 5′SS and therefore cannot be bypassed; reported the N294S/S296A sequence difference (930/932), GTEx v10 sQTL (full-exon loss P = 2.4e-305, bypass gain P = 7.3e-171), PICs-based CLPP 0.204 / PIP 0.240, and SomaScan p.S296A aptamer artefact | Almost everything in the "re-verification" category — **not new** |
| P2 | **Jiayi Li** (Univ. of Toronto), 2026-12-19 | Zenodo `10.5281/zenodo.25405588`; GitHub `JayLeeCreates/Claude-Conjecture-281-SRL` | Targeted DIA of predicted SRL proteoforms in public muscle RNA-seq/DIA (GSE302582, PXD059070), 5 peptide pairs (P1–P5); FDR not applied (stated by author) | Proteoform peptide evidence (P1–P5 do not cover 294/296) |
| P3 | **Ahmed Shaban Abdel Monsef** (IMSIU), 2026-12-20 | Zenodo `10.5281/zenodo.25451443` (concept 25440720); GitHub `Drphysiologistas/SRL-cardiac-colocalization` v1.0.1 | SRL splicing QTL × HCM (GCST90435254/57) and pulse rate (GCST90691730) colocalisation with coloc.abf and SuSiE-coloc; GTEx v10 replication; LD stress test | GWAS–sQTL colocalisation |
| P4 | **Jared Wilder**, 2026-12-19–21 | GitHub `jaredwilder/srl-rs58255304-allele-balance` | Public RNA-seq 164 runs (159 individuals): 5-C read fraction spanning rs58255304 is 8.8% (173/1,969) vs gnomAD-expected 54.3% (p = 2.2e-17); GEUVADIS LCLs SRL = 0 → NOT TESTABLE | RNA allele balance |
| P5 | **Alexey Sarapultsev · Desheng Hu**, 2026-12-22 | Zenodo `10.5281/zenodo.25532710` | Peptide evidence for retention of residues 405–479 in human muscle proteomics; explicit caveat that detection proves neither quantity nor function of the deletion product | 75-aa deletion peptide evidence |
| P6 | **his-slowlife ("Thale")**, 2026-12-24~26 | GitHub `his-slowlife/thale-srl-conjecture-281` v2.2.1-pre-host | Pre-host experimental protocol (Stages 0–2) + grant package; gnomAD re-counts (17,298/75,984; 46,065/152,292); 35-row claim matrix; "audited AlphaFold 3 structural run" (8 jobs, 40 models already run); AlphaGenome 2; SpliceAI/Pangolin/MMSplice; power simulation | gnomAD, structure (AF3), splice prediction, experimental design |
| P7 | *this work* (2026-12-27; v1.2.0 local correction 2026-12-28) | Zenodo `10.5281/zenodo.25672992` (v1.1.0 Version DOI; v1.0.0 `10.5281/zenodo.25672295`; concept `10.5281/zenodo.25672294`); GitHub `jacobach5025-blip/srl-281-haplotype-audit`; v1.2.0 local-only | Phase 1 reproduction; Phase 2: (i) full 1000G phased haplotype structure of all 53 common coding variants (757 → 53 → 7); (ii) quantitative natural-vs-chimera biophysics, tryptic mass and PTM comparison; (iii) proof that Thale's `SRL_932.fasta` is the chimera; (iv) rs201805957 NMD/ancestry/database audit; (v) five AF3 jobs (SRL 932 + SERCA2a, seed 11284; SRL 857 + SERCA2a, seed 11285; SRL 473 + SERCA2a, seed 11286; SRL 857 4-C monomer, seed 11287; SRL 932 monomer, seed 11281; 25 models): three low-confidence negative complexes (932 0.18–0.23, 857 0.17–0.19, 473 0.15–0.17) and two monomer core folds (86.0–86.4 vs 86.5–86.8); 857 5-C monomer unsubmitted | **New:** ancestry-resolved phased haplotype map; natural-vs-chimera delta; chimera demonstration; NMD/ancestry audit; AF3 results (932, 857, 473 complexes; 857 4-C and 932 monomers) |

*Table 1. Prior independent work on Conjecture #281 already public on 2026-12-27, and the residual novelty of this package. Sources: public Zenodo records, GitHub repositories and files read directly ([literature]/[prior], see §2.9).*

### 1.3 Scope and what this paper is not

This is a computational preprint that (a) re-states, with source tags, which parts of the conjecture are reproduced and which need qualification, (b) reports the Phase-2 analyses that had not been published elsewhere at the time of writing, and (c) explicitly retracts the Phase-1 novelty overstatement. It does **not** claim a first audit, does not claim a causal missense effect, does not report any wet-lab experiment, and does not interpret the two low-confidence AF3 complex jobs (932 and 857 + SERCA2a) as evidence that SRL does not bind SERCA2a.

---

## 2. Data and Methods

### 2.1 Conjecture, public databases and evidence tags

Data were retrieved on 2026-12-26 and 2026-12-27 (KST) from public REST APIs and portals: Ensembl REST (lookup, overlap/region, VEP, variation with genotypes, LD, sequence), gnomAD v4 GraphQL (`gnomad_r4`), UniProt, NCBI E-utilities (Gene, ClinVar), UCSC hg38 conservation tracks (`phyloP100way`, `phastCons100way`), AlphaFold Protein Structure Database v6 (AF-Q86TD4-1-F1 932 aa; AF-Q86TD4-F1 473 aa), GTEx v10, Open Targets 26.06/26.09 and v4 GraphQL, GWAS Catalog v2, FinnGen R12/R13, BioBank Japan PheWeb, 1000 Genomes Phase 3 through Ensembl genotypes, and the public repositories of the prior teams (Table 1). Every statement carries an evidence tag: **[DB]** public database/API response; **[calc]** calculation by the scripts of this package; **[literature]** a paper or public repository file read directly; **[prior]** a value reported by a prior audit and quoted without re-computation; **[inference]** interpretation; **[unverified]** not verified.

Gene coordinate note. `SRL` spans `chr16:4,189,374–4,242,080` in Ensembl v.14/gnomAD (the latest Ensembl range is 4,189,369–4,242,283). UCSC cytoBand places chr16:0–7,800,000 in 16p13.3; the cytoband is **16p13.3**, not 16p12.3 [DB].

### 2.2 Phase 1: transcript reconstruction, gnomAD verification, AlphaFold DB anatomy

`reconstruct_srl.py` rebuilt the reference (486 aa), deletion (932 aa) and bypass (857 aa) alleles from the GRCh38 region sequence and Ensembl exon boundaries, checked exon-length mod-3 and the bypass boundary, and mapped the 75-aa deletion. `verify_gnomad.py` recomputed gnomAD v4.1.1 reference-homozygote counts and exact Hardy–Weinberg tests by ancestry. `analyze_afdb.py` computed pLDDT, secondary structure (`_struct_conf`), PAE block means, composition and charge from the AlphaFold DB v6 model AF-Q86TD4-1-F1 (932 aa) and the 473-aa canonical model; a Needleman–Wunsch alignment (match +2, mismatch −1, gap −2) compared human 932 aa with mouse Q7TQ48-1 (910 aa) and rabbit P13666-1 (908 aa). `make_inputs.py` wrote the verified sequences (`inputs/SRL_sequences_verified.fasta`, 9 sequences) and six AlphaFold Server job-request JSONs (`inputs/af3_*.json`).

### 2.3 Long-form-exon variant screen and VEP annotation

All Ensembl-registered variants overlapping `chr16:4,206,727–4,208,104` were retrieved (757 variants; `01_fetch_exon_vep.py`) and annotated with Ensembl VEP. Coding/splice variants on ENST00000572111 were filtered for gnomAD genome or exome maximum allele frequency ≥0.001 or 1000 Genomes maximum super-population frequency ≥0.001 → **53 variants** (the index deletion `rs58255304` plus 52 others). Ensembl LD (`02_fetch_ld_panel.py`) defined the LD-core as any variant with r² ≥ 0.2 with `rs58255304` in any super-population: **seven variants** (`rs9924822`, `rs9922726`, `rs13334970`, `rs9932378`, `rs9934893`, `rs1104968`, `rs868302`).

### 2.4 1000 Genomes Phase 3 phased haplotypes

Phased genotypes (Ensembl `/variation?genotypes=1`, 2,504 samples of the 1000 Genomes Phase-3 panel; 5,008 haplotypes) were obtained for the 53 candidate variants (`03_candidate_variants.py`). Haplotypes were built from the phase-3 panel table (`1kg_panel.tsv`), the index allele being called 4-C (`CCCC`, deletion; n = 2,494) or 5-C (`CCCCC`, reference; n = 2,514); 3-C haplotypes were absent (n = 0). Pairwise phased r², D′ and the 4-C/5-C allele partition were computed for all 52 non-index coding variants (`04_haplotype_scan.py` → `results/phase2/haplotype_scan.json`, `haplotype_scan_table.tsv`). The joint 2×4 table of the index allele (4-C/5-C) by residues 294/296 (Table 10b) and the four-site concordance (rs868302 Phe161 / rs9924822 Ser294 / rs9922726 Ala296 / rs9932378 Gly346) were re-tabulated directly from the same phased haplotypes; allele-to-amino-acid assignment was checked against the VEP allele order (rs9924822-C = Ser294, rs9922726-C = Ala296, rs9932378-C = Gly346, rs868302-A = Phe161). LD values from Ensembl (`/ld`) were used only for candidate selection and cross-check; phased r² was our own calculation and differs from Ensembl at the third decimal (e.g. rs9924822 ALL: 0.993 here vs 0.996 Ensembl; Phase 1 quoted 0.997 from Ensembl).

### 2.5 Conservation

UCSC hg38 `phyloP100way` and `phastCons100way` base-wise values were averaged over each codon in the GRCh38 frame (codons 22–470 shared by the 486/932 frame; core codons 480–932 mapped through canonical ENST00000399609 exons; `05_fetch_conservation.py`, `05b_fetch_core_conservation.py`). Codon percentiles of 294 and 296 were computed within insertion codons 22–470 (n = 449). Mammalian long-form orthologues: UniProt long-form sequences of 30 mammals were fetched (`06_orthologs_fetch.py`); 29 were aligned to human 932 aa with a Gotoh global alignment (match +2, mismatch −1, gap open −5, extend −1; `07_ortholog_alignment.py`), and residue identity at 294/296 and per-residue identity were recorded.

### 2.6 Biophysical, tryptic, mass and PTM-motif analysis

`08_biophysics_ptm.py` read the nine verified sequences (`inputs/SRL_sequences_verified.fasta`): 932 natural (Q86TD4-1; S294/A296), 932 chimera (GRCh38-deletion-only; N294/S296), 857 natural 5-C, 857 hypothetical 4-C, 473, 486, 431, SERCA2a, SERCA2b. Net charge at pH 7.4 (EMBOSS pKa), pI, GRAVY (Kyte–Doolittle), Shannon entropy, low-complexity windows (20-aa H < 2.5), D/E clusters (4-aa windows with ≥3 D/E per 100 aa), tryptic cleavage (K/R not before P), monoisotopic peptide mass and m/z were computed, together with N-X-[S/T] sequons and a small phosphorylation-motif scan (CK2, PKA, PKC, CK1, GSK3, CDK, AKT). Published peptide lists were read directly from Li 2026 (Supplemental Table 1 of the Zenodo PDF) and Sarapultsev & Hu 2026 (`SRL_processed_v1.0.0.zip`, `Peptides.csv`, 41 peptides) and mapped onto the natural 932-aa sequence.

### 2.7 rs201805957 (p.Gln176Ter) audit

`09_rs201805957_audit.py` collected gnomAD v4 genome/exome/joint counts and ancestry frequencies (from the Phase-1 gnomAD response and new queries), built the 1000 Genomes background of the `rs201805957-A` haplotypes relative to the 4-C/5-C partition, constructed the SAS diplotypes (rs58255304 | rs201805957), computed the PTC-to-last-junction distance from the ENST00000572111 exon table, and queried ClinVar, GWAS Catalog v2 and Open Targets v4. gnomAD constraint (pLI, LOEUF, oe_lof) was taken from the Phase-1 response.

### 2.8 AlphaFold 3: six prepared inputs, five completed jobs (25 models)

Six AlphaFold Server job-request files (`inputs/af3_*.json`; dialect `alphafoldserver`, version 3) were prepared on 2026-12-27 08:26 KST: `af3_srl932_monomer` (932 aa, seed 11281), `af3_srl857_monomer` (857 aa, seed 11283), `af3_srl932_serca2a_complex` (932 + SERCA2a 997 = 1,929 aa, seed 11284), `af3_srl857_serca2a_complex` (857 + 997 = 1,854 aa, seed 11285), `af3_srl473_serca2a_complex` (1,470 aa, seed 11286) and `af3_srl857_4Chap_monomer` (857 aa, seed 11287). **Status (2026-12-27 09:49 KST, v1.1.0):** the author executed **five** inputs on alphafoldserver.com — `af3_srl932_serca2a_complex.json` (job `SRL_932_Q86TD4_1__SERCA2a`, seed 11284, 5 models, received 09:03 KST; natural 4-C Q86TD4-1, S294/A296 + SERCA2a), `af3_srl857_serca2a_complex.json` (job `SRL_857_ENSP00000660635__SERCA2a`, seed 11285, 5 models, received 09:15 KST; 5-C reference ENSP00000660635, N294/S296 + SERCA2a), `af3_srl857_4Chap_monomer.json` (job `SRL_857_4C_haplotype`, seed 11287, 5 models, received 09:24 KST; hypothetical 4-C 857, S294/A296, monomer), `af3_srl932_monomer.json` (job `SRL_932_Q86TD4_1`, seed 11281, 5 models, received 09:37 KST; natural 4-C Q86TD4-1, S294/A296, monomer) and `af3_srl473_serca2a_complex.json` (job `SRL_473_canonical__SERCA2a`, seed 11286, 5 models, received 09:49 KST; canonical short isoform ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932 + SERCA2a); sequence identity with the prepared JSONs was confirmed (job_request.json sequence SHA-256 and seed check in `af3_srl473_serca2a_audit.json` → `job_request_check`). Output folders `research/srl-281/af3_srl932_serca2a/` (262 MB), `af3_srl857_serca2a/` (247 MB), `af3_srl857_4c_monomer/` (~35 MB), `af3_srl932_monomer/` (~41 MB) and `af3_srl473_serca2a/` (~185 MB) are not redistributed. The remaining one input (`af3_srl857_monomer`) is **unsubmitted**. `12_analyze_af3_serca2a.py` (932/857 complexes), `18_analyze_af3_srl473_serca2a.py` (473 complex), `14_analyze_af3_monomer_857_4c.py` and `16_analyze_af3_monomer_932.py` (monomers) extracted summary confidences (ipTM, pTM, chain pTM, chain-pair ipTM, chain-pair PAE minimum, fraction_disordered), the cross-chain PAE matrix (SRL rows → SERCA2a columns, complexes), CA pLDDT by region, the minimum heavy-atom distance from SRL residues to SERCA2a (complexes) and, for 473, a direct steric-clash check (heavy-atom pairs < 1.0/1.5/2.0/2.5 Å) into `results/phase2/af3_srl932_serca2a_audit.json`, `af3_srl857_serca2a_audit.json`, `af3_serca2a_10model_comparison.json`, `af3_srl857_4c_monomer_audit.json`, `af3_srl932_monomer_audit.json`, `af3_srl473_serca2a_audit.json` and `af3_serca2a_15model_comparison.json` (932, 857 and 473 complexes = 15 models); `13_fig4_5_af3_serca2a.py`, `15_fig6_af3_srl857_4c_monomer.py`, `17_fig7_af3_srl932_monomer.py` and `19_fig8_af3_srl473_serca2a.py` drew Figures 4–8. No inference beyond the confidence metrics is drawn; AF3 reports neither ΔΔG nor binding affinity. **Single-seed design:** each job used one seed (n = 1 per condition) and returned 5 models; the 5 models are not independent replicates of a condition and all ranges are descriptive model-to-model variation, not confidence intervals. `has_clash` is AF3's global clash flag (threshold-based over the whole structure); has_clash = 0.0 does not exclude local steric overlaps, and raw coordinates/PAE matrices are not redistributed.

### 2.9 Inspection of prior-team public files

The public files of Robinson (6 markdown reports), Thale (README, `sequence_audit.md`, `proteoform_biophysics/README.md`, derived `SRL_932.fasta`, ortholog conservation table), Sarapultsev & Hu (`sequences.json`, `Peptides.csv`, README) and Li (manuscript PDF, Supplemental Table 1) were read directly; the sequences were compared residue by residue with Q86TD4-1 and the GRCh38-deletion-only translation.

### 2.10 Software and reproducibility

Python 3.12 with NumPy, matplotlib and reportlab (for the Korean PDF); no external alignment library (Gotoh implemented in `07_ortholog_alignment.py`). All Phase-1 and Phase-2 scripts are reproduced in `scripts/phase1/` and `scripts/phase2/` (including the eight AF3 scripts 12–19; v1.2.0 updated scripts 09, 10, 12–19 so that rebuilds carry the corrected numbers and do not reintroduce retracted interpretations); the 44 MB raw API cache `research/srl-281/data/` and `phase2/data/` is not redistributed (re-fetchable by the `*_fetch_*.py` scripts; see README). The package is publicly available on GitHub (https://github.com/jacobach5025-blip/srl-281-haplotype-audit; v1.1.0) and archived on Zenodo (v1.1.0 DOI 10.5281/zenodo.25672992; v1.0.0 DOI 10.5281/zenodo.25672295; concept DOI 10.5281/zenodo.25672294); v1.2.0 is a local-only revision (not pushed; no new DOI).

---

## 3. Results

### 3.1 The molecular core of Conjecture #281 is reproduced [DB][calc]

**Transcript and allele reconstruction (Table 2).** Re-building the three alleles from GRCh38 and Ensembl exon boundaries reproduces every molecular statement: the reference exon (1,378 nt; 1,378 mod 3 = 1) yields a 486-aa NMD product identical to ENSP00000461179 (diverging after codon 470 into `EGESHHCCPGRDGGCK` and stopping); the 1-bp deletion (1,377 nt; mod 3 = 0) yields 932 aa; the upstream-splice-site bypass (1,152 nt; mod 3 = 0; exon start `chr16:4,206,953`) yields 857 aa, identical to ENST00000990818/ENSP00000660635 and equal to 932 aa lacking residues 405–479 (75 codons; 226 nt reference / 225 nt deletion removed). The 473-aa canonical protein equals Q86TD4-2 and is identical to residues 1–20 plus 480–932 of the 932-aa protein.

| Item | Result | Verdict |
|---|---|---|
| Gene / locus | *SRL*, ENSG00000185739, NCBI 6345, MIM 604992, minus strand; chr16:4,189,374–4,242,080 (GRCh38); **16p13.3** | [DB] |
| MANE Select | ENST00000399609.7 / NM_001098814.2, 473 aa, 6 exons, protein_coding | [DB] |
| Long-form (NMD) transcript | ENST00000572111.1, 7 exons, 486 aa | [DB] |
| 857-aa transcript | ENST00000990818, 7 exons, 857 aa, ENSP00000660635 (bypass 5′SS) | [DB] |
| Long-form exon | ENSE00002643237, chr16:4,206,727–4,208,104; 1,378 nt reference, 1,377 nt deletion | [DB][calc] |
| rs58255304 | gnomAD `16-4206754-TC-T`; GRCh38 chr16:4,206,754 TC>T; C-run 16:4,206,755–4,206,759 (`CCCCC/CCC/CCCC`); HGVS on ENST00000572111 `c.1411del p.Glu471ArgfsTer463`; canonical ENST00000399609 `c.62-2121del` intron_variant | [DB] |
| Reference allele (5-C) translation | 486 aa; identical to ENSP00000461179 / I3L4D6; diverges from codon 471 | [calc] |
| Deletion allele (4-C) translation | 932 aa; equals Q86TD4-1 except at 294/296 when GRCh38-only (see §3.4) | [calc] |
| Bypass translation | 857 aa; deletion of 405–479 (75 aa); boundary chr16:4,206,953 | [calc] |
| UniProt frameshift flag | Q86TD4 `SEQUENCE CAUTION: Frameshift, CAD89901.1` refers to the short partial cDNA CAD89901.1 (485 aa, starting at Q86TD4-2 residue 6), **not** to rs58255304; the conjecture's "the frameshift UniProt already flags" is a factual error (independently noted by Robinson [P1]) | [DB] |

*Table 2. Phase-1 reconstruction of the SRL long-form exon alleles (scripts `scripts/phase1/reconstruct_srl.py`; `results/phase1/transcript_reconstruction.json`).*

**gnomAD v4.1.1 reference homozygotes (Table 3).** In gnomAD genomes (variant `16-4206754-TC-T`, ALT = 4-C deletion: AC = 82,788, AN = 151,968, ALT AF = 0.5448; ALT homozygotes 24,102; heterozygotes 34,584), the reference (5-C) homozygote count is 75,984 − 24,102 − 34,584 = **17,298 (22.77%)**, and the exome count is 46,065/152,292 (30.25%). All ancestry percentages in the conjecture are reproduced exactly. Two nuances: (i) exact HWE is consistent in 9 of 10 ancestry groups but **SAS is borderline (exact p = 0.0467; observed heterozygotes 1,089 vs ~1,135 expected; mild homozygote excess)** — not significant after multiple-testing correction over 10 groups; (ii) pooled HWE is broken as expected (Wahlund effect, χ² = 515) because allele frequencies differ between ancestries; the conjecture correctly said "within each group". The nonsense variant `rs201805957` (`16-4207640-G-A`, ENST00000572111 `c.526C>T p.Gln176Ter`) has 7 genome + 56 exome = **63 joint homozygotes** (62 SAS, 1 other), matching the conjecture [DB].

| Group (genome) | n | Ref (5-C) AF | Ref hom | Ref hom % | HWE-expected % | Exact HWE p |
|---|---:|---:|---:|---:|---:|---:|
| **All** | **75,984** | 0.4552 | **17,298** | **22.77%** | 20.72% | (Wahlund, χ² = 515) |
| AFR | 20,727 | 0.2448 | 1,282 | 6.19% | 6.00% | 0.138 |
| AMR | 7,641 | 0.5491 | 2,323 | 30.40% | 30.15% | 0.380 |
| **EAS** | **2,581** | 0.7212 | **1,349** | **52.27%** | 52.02% | 0.525 |
| FIN | 5,275 | 0.5462 | 1,562 | 29.61% | 29.83% | 0.541 |
| MID | 147 | 0.3061 | 16 | 10.88% | 9.37% | 0.437 |
| NFE | 33,957 | 0.5134 | **8,989** | **26.47%** | 26.36% | 0.409 |
| SAS | 2,410 | 0.6201 | **950** | **39.42%** | 38.46% | **0.0467** |
| ASJ | 1,735 | 0.5458 | 522 | 30.09% | 29.79% | 0.628 |
| AMI | 455 | 0.3714 | 69 | 15.16% | 13.80% | 0.228 |
| remaining | 1,056 | 0.4616 | 236 | 22.35% | 21.31% | 0.174 |
| **Exome all** | **152,292** | 0.5428 | **46,065** | **30.25%** | — | — |

*Table 3. gnomAD v4.1.1 reference (5-C) homozygotes by ancestry re-computed from the gnomAD GraphQL response (`results/phase1/gnomad_verification.json`).*

**Cardiovascular genetics (Phase 1 summary, quoted for completeness).** GTEx v10: `rs58255304` is the top sQTL for the full-exon junction (skeletal muscle P = 2.43×10⁻³⁰⁵, NES +1.399; atrium 9.60×10⁻¹¹⁹; left ventricle 5.63×10⁻⁶⁰; tibial artery 5.75×10⁻⁴⁰) and the bypass junction (muscle P = 7.26×10⁻¹⁷¹, NES −1.120), whereas total-expression eQTLs are essentially null (NES 0.08–0.15 in four tissues; none in muscle) [DB]. QRS duration GWAS GCST90179162 (Young et al. 2022): lead rs58255304-T, β = +0.0267 SD (95% CI 0.019–0.034), P = 2×10⁻¹², RAF 0.4881, = +0.2097 ms per deletion copy (P = 2.487×10⁻¹²; conversion quoted from P6 [prior]); QRS ↔ left-ventricle long-exon coloc H4 = 0.996 (H3 0.004; CLPP 0.204; PIP 0.240), skeletal muscle H4 = 0.997, MAJIQ muscle long-exon H4 = 0.997, L2G 0.786; heart rate H4 = 0.974, pulse rate 0.956, atrial fibrillation 0.950, HCM (multi-trait MTAG) 0.890 [DB]. FinnGen R12/R13 and BioBank Japan show **no genome-wide significant** association at this variant for any cardiac trait (FinnGen R12 minimum p = 3.65×10⁻⁴; HCM p = 0.0037; BBJ HCM p = 0.12; AF p = 0.88) [DB]. Plasma ITGB6 pQTL GCST90860250 coloc H4 = 0.994 (lead rs9924822; β = −0.0636; P = 5×10⁻²⁸; trait label ITGB6, interpret with care) [DB]. These numbers are prior-team territory and are not re-adjudicated here; they are included because the Phase-2 discussion depends on them.

**Qualifying verdicts on the original claims.** Among the 16 original statements re-tested in Phase 1 (Table 4 summarises the decisive ones), four received qualifications: F5 (SAS HWE borderline), F7 (the UniProt frameshift flag refers to a partial cDNA, a factual error in the conjecture), F8 (raw RNA counts not re-computed; direction supported by GTEx v10 sQTL) and F16 (two coding missense variants are among the "13–20 linked variants", §3.3). All others were supported.

| ID | Claim of Conjecture #281 | Test | Result | Verdict |
|---|---|---|---|---|
| F1 | Reference allele frameshifts to 486 aa | Genomic reconstruction | 486 aa, identical to ENSP00000461179 | Supported [calc] |
| F2 | Deletion rs58255304 encodes 932 aa | Genomic reconstruction | 932 aa; equals Q86TD4-1 except 294/296 (linked missense) | Supported (qualified) |
| F3 | Upstream 5′SS bypass → 857 aa | ENST00000990818 | 857 aa; deletion 405–479; boundary 4,206,953 | Supported [calc] |
| F4 | gnomAD 22.8%, EAS 52.3%, AFR 6.2%, NFE 26.5%, SAS 39.4%, exome 30.2% | gnomAD GraphQL recalculation | All exact | Supported [calc] |
| F5 | HWE consistent in each ancestry group | Exact HWE | 9/10 consistent; SAS p = 0.047 borderline | Largely supported (nuance) |
| F6 | rs201805957 63 homozygotes | gnomAD joint | 63 (SAS 62); inside the bypass exon | Supported [DB] |
| F7 | "UniProt already flags the frameshift" | Q86TD4 SEQUENCE CAUTION vs CAD89901.1 | Flag refers to partial cDNA CAD89901.1 — unrelated | **Refuted (factual error)** |
| F8 | RNA 0.39; 45 vs 3,649; 665 vs 143; 6/16%; 13/32%; 695/759 | Raw reads not re-analysed | Direction supported by GTEx v10 sQTL (P = 2.4×10⁻³⁰⁵; bypass P = 7.3×10⁻¹⁷¹); counts not reproduced | Unverified (indirectly supported) |
| F10 | QRS −0.21 ms per reference copy, P = 2.5×10⁻¹² | GWAS Catalog GCST90179162 | rs58255304-T β = +0.0267 SD, P = 2×10⁻¹² | Supported [DB] (ms conversion [prior]) |
| F11 | QRS ↔ LV exon H4 = 0.996 | Open Targets colocalisation | H4 = 0.996 but CLPP 0.204, PIP 0.240 | Supported (variant-level uncertainty) |
| F13 | Plasma peptide −0.47 SD, P = 2×10⁻³² | Not re-computed | P6/P1 report Suhre ST15 −0.465 SD, p = 1.895×10⁻³², n = 1,187 | [prior] |
| F14 | Affinity assay opposite direction | Not re-computed | P1: Fenland SomaScan peak rs9922726 p.S296A (EUR r² = 0.723); aptamer artefact possible | [prior] |
| F15 | Reference allele ancestral; 125/126 primates identical | Not performed | Mouse/rabbit long forms exist (910/908 aa) | [unverified] |
| F16 | Any of 13–20 linked variants could be causal | 1000G LD | Two coding missense (rs9924822 r² = 0.997/0.993; rs9922726 r² = 0.858/0.819) belong to the linked set | **Reinforced finding** |

*Table 4. Selected falsification verdicts for Conjecture #281 (full Phase-1 table: `research/srl-281/phase1-audit-2026-12-27.md`, not redistributed; scripts in `scripts/phase1/`).*

### 3.2 The 75-aa deletion is a disordered acidic spacer, not a folded domain [calc]

The AlphaFold DB v6 model of the natural 932-aa protein (AF-Q86TD4-1-F1) is essentially an IDR appended to the folded 473-aa core (Table 5). Residues 21–479 (459 aa) have mean pLDDT 35.31 with 99.8% of residues below 50 and 96.9% coil; they carry 27.1% D/E, net charge −102.3 and 5.9 acidic clusters per 100 aa. The 75 deleted residues (405–479; sequence `GGDPQEAREPQEAREPQEGAELPEATGTTSHRDRGAQPGPEELNTESMGSETLDMKAEEPEEGHQGRESPIIVAQ`) have mean pLDDT 33.63 (median 33.66, range 27.6–44.0), **100% of residues below pLDDT 50**, 96.0% coil (a four-residue left-handed poly-Pro helix at 412–414), 25.3% D/E, net charge −12.8. The core 480–932 has mean pLDDT 83.92 (median 89.5; 46.6% ≥ 90; 54.3% helix, 10.4% sheet) and the 473-aa model scores 86.12 — the insertion does not disturb core folding. PAE is 19.57 within the deleted segment (disorder–disorder), 29.81 between the deleted segment and the rest (no fixed position), 9.25 within the core and 24.09 overall. The 932-aa protein carries 95% of its negative charge in the insertion; the 75-aa deletion removes 12.8 negative charges (~12% of the whole protein) and pI 3.96 → the insertion is an acidic spacer, not a structural domain, so "loss of a structural domain" is not a valid narrative [calc]. This confirms and extends Thale's `proteoform_biophysics` result (pLDDT 59.28/35.31/33.63/83.92; metapredict; IDR), which was already public [literature].

| Segment (932-aa numbering) | Length | Mean pLDDT | pLDDT < 50 | Secondary structure (AFDB CIF) | Composition |
|---|---:|---:|---:|---|---|
| Whole protein 1–932 | 932 | 59.28 | 53.2% | helix 28.6% / sheet 5.0% / coil 57.1% | — |
| Signal peptide 1–20 | 20 | 51.38 | 30% | helix 50% | — |
| **Long-form insertion 21–479** | **459** | **35.31** | **99.8%** | helix 2.4% (left-handed 412–414), **coil 96.9%** | D/E 27.1%, K/R 3.6%, net charge ≈ −102 |
| ↳ retained 21–404 | 384 | 35.64 | 99.7% | coil 97.1% | D/E 27.1% |
| ↳ **deleted 405–479** | **75** | **33.63** (median 33.66; 27.6–44.0) | **100%** | **coil 96.0%**, helix 4.0% (412–414) | **D/E 25.3%**, K/R 8.0%, net −12.8, P 10.7%, G 12.0% |
| Core 480–932 | 453 | **83.92** (median 89.5; 46.6% ≥ 90) | 7.1% | helix 54.3% / sheet 10.4% | D/E 14.1%, K/R 12.6% |
| 473-aa model (21–473 ↔ 480–932) | 453 | 86.12 | 7.1% | — | — |

*Table 5. AlphaFold DB v6 anatomy of the 932-aa SRL model (`results/phase1/afdb_structure_analysis.json`). PAE: deleted-internal 19.57; deleted vs rest 29.81; core-internal 9.25; whole 24.09 [calc].*

Evolutionary conservation (Needleman–Wunsch) gives the same picture (Table 6): the deleted 75 residues are only 42.7% identical to mouse and 41.3% to rabbit (73/75 aligned), versus 96.7% and 97.4% for the core. Note that the simple match/mismatch scoring and the acidic composition may inflate the insertion identity; the conclusion (weak conservation of the spacer) is robust to this.

| Comparison | Long-form length | Overall identity | Signal 1–20 | Insertion 21–479 | Retained 21–404 | **Deleted 405–479** | Core 480–932 | Insertion residues |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Human vs **mouse** Q7TQ48-1 | 910 | 72.7% | 75.0% | 49.0% | 50.3% | **42.7%** (73/75) | **96.7%** | 437 |
| Human vs **rabbit** P13666-1 | 908 | 74.5% | 75.0% | 51.9% | 53.9% | **41.3%** (73/75) | **97.4%** | 436 |

*Table 6. Phase-1 Needleman–Wunsch comparison of human 932 aa with mouse and rabbit long-form SRL.*

### 3.3 Coding-variant architecture of the long-form exon: 757 → 53 → 7 [DB][calc]

All 757 Ensembl variants in the long-form exon were annotated. Fifty-three coding variants reached ≥0.1% frequency in gnomAD or 1000 Genomes (33 missense — three of them also carry a synonymous allele — 17 synonymous-only, 2 stop-gained (rs558211940 p.Glu320Ter, which also carries a missense annotation, and rs201805957 p.Gln176Ter), 1 frameshift — rs58255304; counts follow the most severe consequence, so the mutually exclusive classes sum to 53). Seven variants form the LD core (r² ≥ 0.2 with rs58255304 in at least one ancestry): rs9924822 (p.N294S), rs9922726 (p.S296A), rs13334970 (p.G369=), rs9932378 (p.G346R), rs9934893 (p.P146=), rs1104968 (p.A54=) and rs868302 (p.F161L).

| Layer | n | Content |
|---|---:|---|
| Ensembl variants in long-form exon | **757** | `chr16:4,206,727–4,208,104`, all coding/splice on ENST00000572111 |
| Coding variants AF ≥ 0.1% | **53** | 33 missense (3 also synonymous), 17 synonymous-only, 2 stop-gained (rs558211940 also missense; rs201805957), 1 frameshift (rs58255304) |
| LD core (r² ≥ 0.2 with rs58255304, any ancestry) | **7** | rs9924822, rs9922726, rs13334970, rs9932378, rs9934893, rs1104968, rs868302 |

*Table 7. Variant layers of the SRL long-form exon (`results/phase2/candidate_variants.json`).*

| Variant (protein) | ALL | EAS | SAS | EUR | AFR | AMR |
|---|---:|---:|---:|---:|---:|---:|
| rs9924822 **p.N294S** | **0.993** | 0.995 | **1.000** | 0.988 | 0.978 | 1.000 |
| rs9922726 **p.S296A** | 0.819 | 0.991 | 0.735 | 0.724 | 0.974 | 0.597 |
| rs13334970 p.G369= | 0.453 | 0.323 | 0.501 | 0.411 | 0.346 | 0.512 |
| rs9932378 p.G346R | 0.230 | 0.483 | 0.277 | 0.269 | 0.078 | 0.268 |
| rs9934893 p.P146= | 0.192 | 0.477 | 0.205 | 0.182 | 0.106 | 0.086 |
| rs1104968 p.A54= | 0.129 | 0.477 | 0.199 | 0.179 | 0.037 | 0.059 |
| rs868302 p.F161L | 0.195 | 0.476 | 0.205 | 0.182 | 0.109 | 0.088 |
| *(control)* rs201805957 p.Q176\* | 0.012 | 0.001 | 0.038 | n/a | n/a | n/a |

*Table 8. Ancestry-resolved phased r² with rs58255304 (1000 Genomes Phase 3; 2,504 individuals, 5,008 haplotypes; `results/phase2/haplotype_scan.json`). Table 8 is the phased re-computation; Ensembl `/ld` values in Phase 1 were 0.997 for rs9924822 and 0.858 for rs9922726.*

| Variant–allele | 4-C haplotypes | 5-C haplotypes | Probability on 4-C |
|---|---:|---:|---:|
| rs9924822-C (p.294Ser) | 2,490 | 5 | **99.80%** (2,490/2,495) |
| rs13334970-A (p.369=) | 1,557 | 2 | 99.87% |
| rs9922726-C (p.296Ala) | 2,490 | 245 | 91.04% |
| rs9932378-C (Gly346; ref) | 1,559 | 2,512 | 38.3% |
| rs9934893-C (p.146=) | 1,473 | 2,406 | 38.0% |
| rs1104968-C (p.54=) | 1,697 | 2,406 | 41.4% |
| rs868302-A (Phe161; ref) | 1,463 | 2,406 | 37.8% |

*Table 9. Allele partition between 4-C (deletion; n = 2,494) and 5-C (reference; n = 2,514) haplotypes. Three-C haplotypes: 0. Allele-to-residue check: **rs9932378-C encodes Gly346** (the Arg346 allele is rs9932378-G) and **rs868302-A encodes Phe161** (the Leu161 allele is rs868302-G); the reference allele at each site is the one enriched on 4-C. Read: 2,490/2,494 = **99.84%** of 4-C haplotypes carry 294S; 245/2,514 = **9.75%** of 5-C haplotypes carry 296A (245/5,008 = 4.89% of all haplotypes; the 5-C·N294/A296 class alone is 241/5,008 = 4.81%; AMR 296A within 5-C = 20.47%).*

| Haplotype class | ALL | AFR | AMR | EUR | SAS | EAS |
|---|---:|---:|---:|---:|---:|---:|
| 4-C · S294/A296 · 369A ("4-C major") | 31.1% | 55.7% | 23.9% | 28.6% | 23.5% | 13.5% |
| 4-C · S294/A296 · 369G ("4-C minor") | 18.6% | 22.2% | 14.1% | 20.6% | 14.5% | 19.0% |
| **5-C · N294/S296** | 45.3% | 21.6% | 49.3% | 42.7% | 54.5% | 67.3% |
| **5-C · N294/A296 (296A recombinant)** | **4.8%** | 0.1% | **12.7%** | 7.8% | 7.5% | 0.1% |
| other | 0.2% | 0.4% | 0.0% | 0.3% | 0.0% | 0.1% |

*Table 10. Haplotype composition of the 4-C/5-C core variants by super-population (1000 Genomes Phase 3 phased genotypes; Figure 1C). Table 10 percentages use all haplotypes of each super-population; within 5-C, 296A is 20.47% in AMR (15.3% EUR, 12.1% SAS, 1.4% AFR, 0.3% EAS).*

| 294/296 haplotype | 4-C haplotypes | 5-C haplotypes | Total |
|---|---:|---:|---:|
| **S294/A296** | **2,490** | 4 | 2,494 |
| **N294/S296** (GRCh38-deletion-only combination) | **4** | **2,268** | 2,272 |
| **N294/A296** (296A recombinant) | 0 | **241** | 241 |
| S294/S296 | 0 | 1 | 1 |
| **Total** | **2,494** | **2,514** | **5,008** |

*Table 10b. Joint 2×4 haplotype table of the index allele (4-C/5-C) and residues 294/296 (rs9924822/rs9922726) in 1000 Genomes Phase 3 (2,504 individuals, 5,008 haplotypes; re-tabulated from the phased genotypes). Four rare 4-C·N294/S296 haplotypes exist (4/2,494 = 0.16% of 4-C): two (AFR individuals HG02429 and HG02479) are compatible with a simple phasing switch error, and two (EUR individuals NA12004 and NA20525) are not easily explained by a simple switch error. There is no expression evidence for a 932-aa full-length protein from these four. The 5-C 296A count (245) = 241 N294/A296 + 4 S294/A296; the single 5-C S294/S296 haplotype carries 294S but not 296A.*

Three conclusions follow (Figure 1) [calc]:

1. The 4-C deletion haplotype is not a single chromosome: it splits into two sub-branches (369A and 369G, with coordinated alleles of rs9932378, rs9934893, rs1104968 and rs868302), with S294/A296 concordance **100% (1,557/1,557) in the 369A sub-branch and 99.57% (933/937) in the 369G sub-branch**. The major human 4-C 932-aa protein is therefore **UniProt Q86TD4-1 (S294/A296)** — 99.84% at the two 294/296 sites, but only **57.06% (1,423/2,494) at the four LD-core coding sites F161/S294/A296/G346**, an upper bound on full-length Q86TD4-1 match. The GRCh38-deletion-only translation (N294/S296) is rare on 4-C (4/2,494 haplotypes = 0.16%) rather than absent from nature: it is a **haplotype-mismatch / sequence-selection risk** relative to the dominant 4-C product, not an impossible sequence.
2. `rs9924822` (p.N294S) is essentially fixed on 4-C (2,490/2,494 = 99.84% of 4-C haplotypes carry 294S; only 5 of 2,514 5-C haplotypes, 0.20%, carry 294S). **294S cannot be separated from the deletion or from 296A** by any common natural haplotype.
3. `rs9922726` (p.S296A) is present on **245 of 2,514 5-C haplotypes (9.75% of 5-C; 4.89% of all haplotypes; AMR 20.47% of 5-C = 12.7% of all AMR haplotypes, EUR 15.3% of 5-C = 7.8% all, SAS 12.1% of 5-C = 7.5% all)**. Of these 245, **241 are the 5-C·N294/A296 recombinant class (9.59% of 5-C; 4.81% of all haplotypes)** — a **natural control that separates 296A from the deletion** (but not from the 294 N allele); the other 4 are 5-C·S294/A296.
4. The 4-C frequency in 1000 Genomes (49.8%) agrees with gnomAD genome ALT frequency (54.5%) and shows the same ancestry direction (AFR high, EAS low: 5-C 72.1% in gnomAD EAS, 67.3% in 1000G EAS) [calc].

### 3.4 Natural 932 (S294/A296) versus GRCh38-deletion-only "chimera" 932 (N294/S296) [calc][literature]

Here "chimera" means the GRCh38-deletion-only translation (N294/S296), a haplotype-mismatched sequence (rare on 4-C: 4/2,494 haplotypes), not a claim that it cannot exist in nature.

#### 3.4.1 Physico-chemistry: the two missense substitutions are equivalent

| Metric | 932 natural (S294/A296) | 932 chimera (N294/S296) | 857 natural 5-C | 857 hypothetical 4-C | 486 | 473 |
|---|---:|---:|---:|---:|---:|---:|
| Length | 932 | 932 | 857 | 857 | 486 | 473 |
| Net charge pH 7.4 (EMBOSS pKa) | **−108.0** | **−108.0** | −95.3 | −95.3 | −102.6 | −5.7 |
| pI | 4.04 | 4.04 | 4.06 | 4.06 | 3.56 | 6.27 |
| D/E fraction | 0.201 | 0.201 | 0.196 | 0.196 | 0.257 | 0.135 |
| GRAVY (Kyte–Doolittle) | −0.723 | −0.728 | −0.669 | −0.662 | −1.093 | −0.291 |
| Shannon entropy (bits) | 3.98 | 3.98 | 4.00 | 4.00 | 3.56 | 4.14 |
| Low-complexity 20-aa windows (H < 2.5) | 0.070 | 0.070 | 0.074 | 0.074 | 0.137 | 0.000 |
| Longest D/E run | 3 | 3 | 3 | 3 | 3 | 2 |
| Acidic clusters (4-aa ≥3 D/E) per 100 aa | 3.22 | 3.22 | 3.50 | 3.50 | 5.56 | 0.63 |

*Table 11. Biophysical comparison of the natural and chimeric 932-aa sequences (`results/phase2/biophysics_comparison.json`). Segment values (932 numbering): signal 1–20 (n = 20, Q = +0.8); insertion 21–479 (n = 459, Q = −102.3, pI 3.49, D/E 26.8%, clusters 5.88/100); retained 21–404 (n = 384, Q = −89.6); deleted 405–479 (n = 75, Q = −12.8, pI 3.96, D/E 25.3%); core 480–932 (n = 453, Q = −6.6, pI 6.09, D/E 14.1%, clusters 0.66/100).*

The delta (natural − chimera) is essentially zero: 294 S↔N and 296 A↔S are both neutral polar↔neutral polar, net charge and pI are identical and GRAVY differs by 0.005. The two missense substitutions are thus **physico-chemically near-equivalent**.

#### 3.4.2 Tryptic peptide, mass and m/z

The tryptic peptide containing 294/296 is residues **288–364 (77 aa)** in both sequences, with all 74 cleavage sites identical:

- natural 932: `AGDTEESQAPEMTEEDADEASSEEESGDGSGSEEEGGVPSEEESEEDSGDGASSEEAEGASEEATEPQEAGEPQEAR` — monoisotopic mass **7,849.990 Da**; m/z 3926.00 (2+), **2617.67** (3+), 1963.50 (4+), 1571.01 (5+);
- chimera 932: `AGDTEENQSPEMTEEDADEASSEEESGDGSGSEEEGGVPSEEESEEDSGDGASSEEAEGASEEATEPQEAGEPQEAR` — **7,892.995 Da**; m/z 3947.51 (2+), **2632.01** (3+), 1974.26 (4+), 1579.61 (5+);
- Δ mass (chimera − natural) = **+43.0058 Da** (S294→N +27.0109; A296→S +15.9949); 3+ m/z difference **+14.34**.

This is a 77-residue acidic peptide that is extremely difficult to detect in routine bottom-up LC-MS/MS, and indeed **no published peptide covers 294/296** (below). For orientation, seven 932-aa tryptic peptides span the 405–479 boundary (365–412, 413–418, 419–436, 437–438, 439–460, 461–471, 472–492), and the 857-aa junction peptide is 365–417 (53 aa; 5,660.33 Da; 7+ m/z 809.63), the region reported by Li P3 [calc].

#### 3.4.3 Published mass-spectrometry peptides do not address 294/296

- **Li 2026** (Zenodo 25405588; Supplemental Table 1): P1 `ESPIIVAQEETEDANEEAPLRDR` = 932 residues **472–494** (does not include 294/296); P2 `AEEPEEGHQGEGESHHCCPGRDGGCK` is a 486-specific peptide absent from 932; P3 `EPQEGGDLQEAEESQEGGDPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLRDR` is the 857/818/621 junction peptide, absent from 932; P4 `STMINYLLGLENTR` = 566–579; P5 `AITQELPGLLGSLGLGK` = 893–909. **None covers 294/296.** Li's six sequence models (932/857/486/473/818/621) have no stated accessions [unverified], but the choice is immaterial to Li's results because no peptide spans 294/296.
- **Sarapultsev & Hu 2026** (Zenodo 25532710, `SRL_processed_v1.0.0.zip`): `sequences.json` uses **932 = Q86TD4-1 (S294/A296)** and 473 = Q86TD4-2, with a "857 sensitivity model with S294N and A296S" noted in the README; all **41/41 peptides in `Peptides.csv` match the natural 932-aa sequence**, and **0/41 cover 294/296** (closest: 269–279, 280–288, …).

**Practical conclusion:** no published SRL protein peptide has observed residues 294/296, so protein-level evidence for or against p.N294S/p.S296A is absent and earlier MS conclusions (including detection of the 932-aa product) are unaffected by the two missense variants [literature][calc].

#### 3.4.4 PTM motifs: the only difference is a 5-C-specific N-glycosylation sequon

| | 932 natural (S294/A296) | 932 chimera (N294/S296) | 857 natural 5-C |
|---|---|---|---|
| N-X-[S/T] sequons (932 numbering) | 99, 740, 848 | **99, 294, 740, 848** | 99, 294, 740 (665 in 857 numbering), 773 |
| Local sequence 294–296 | `…DTEE S Q A PEMTEE…` | `…DTEE N Q S PEMTEE…` | `…DTEE N Q S PEMTEE…` |
| UniProt Q86TD4 annotated N-glycosylation | canonical 281, 389 = **932 740, 848** | same | same |

*Table 12. N-glycosylation sequons and local sequence of the 294–296 region (`results/phase2/biophysics_comparison.json`).*

**The 5-C haplotype (including the 857-aa bypass product) gains an unannotated N294–Q295–S296 (NQS) sequon that the natural 4-C 932-aa protein does not have.** Sarcalumenin is a luminal SR glycoprotein (after signal-peptide cleavage at 1–20 the whole insertion is luminal), so N-glycosylation at 294 is geometrically possible, but there is **no experimental evidence** (UniProt does not annotate it; no MS peptide covers it) — it remains a hypothesis. Robinson interpreted the SomaScan reversal as an aptamer-binding artefact of p.S296A [prior]. A short phosphorylation-motif scan shows that 296A removes a [S/T]-P site and 296S in the chimera/5-C creates one (GSK3-type and CDK-type counts 14→15 and 9→10); no strong PKA/PKC/CK2 consensus motif is created near 294/296, and **motif scans are predictions, not evidence** [calc].

### 3.5 Conservation: codons 294 and 296 are among the least conserved insertions [DB][calc]

UCSC hg38 phyloP100way codon means place codons 294 (AAC; −1.684) and 296 (TCC; −2.170) in the **6.7th and 3.1st percentile** of the 449 insertion codons 22–470, with phastCons 0.0 at both; the core codons 480–932 average +5.014 (98.5% phastCons > 0.5; 98.0% phyloP > 1) (Table 13, Figure 2D). The deleted segment 405–470 is also weakly conserved (mean −0.447), consistent with the 41–43% amino-acid identity in §3.2.

| Region (932 numbering) | Codons | Mean phyloP | phyloP > 0 | phyloP > 1 | phastCons > 0.5 |
|---|---:|---:|---:|---:|---:|
| **Core 480–932** | 453 | **+5.014** | 99.8% | 98.0% | **98.5%** |
| Insertion 22–470 | 449 | −0.156 | 39.6% | 13.1% | 13.6% |
| ↳ retained 22–404 | 383 | −0.106 | — | — | — |
| ↳ deleted 405–470 | 66 | −0.447 | — | — | — |
| **Codon 294 (AAC)** | — | **−1.684** (6.7th pct) | — | — | 0.0 |
| **Codon 296 (TCC)** | — | **−2.170** (3.1st pct) | — | — | 0.0 |

*Table 13. Codon-level vertebrate conservation (UCSC hg38 phyloP100way / phastCons100way; 100 vertebrates; GRCh38 frame).*

Across 29 mammalian long-form orthologues (Gotoh alignment), **294 matches human S in only 3/29 species** (chimpanzee, beaver, Tasmanian devil) and **296 matches human A in 6/29** (chimpanzee, tufted capuchin, beaver, cat, leopard, red fox); examples: gorilla E/S, macaque E/Q, mouse **E/K**, rat A/S, rabbit **D/V**, dog/cat P/A, cow/pig/platypus gap. Core identity is **89.2–100%** (lowest: Mus caroli 89.2%, Rhinolophus ferrumequinum 90.0%, platypus 93.8%) and insertion identity 31–99% (the low-complexity insertion makes residue-level alignment at 294/296 uncertain; interpretation is cautious). Thale's independent per-residue table (their chimera 932 numbering) gives the same direction: 294~N 22.2% (mammal9) / 16.7% (non-primate); 296~S 11.1% / 16.7%; chicken 0/1 [literature]. **Verdict: 294/296 show no conservation signal, so the "functional missense" hypothesis (H4) is not supported; this does not prove that the variants have no function (alignment uncertainty in the low-complexity insertion).**

### 3.6 rs201805957 (p.Gln176Ter): a natural NMD-predicted LoF allele that cannot decouple 294S from the deletion [DB][calc]

**gnomAD v4 counts (Table 14).** `rs201805957` is effectively a South-Asian-specific natural NMD-predicted LoF allele: joint AC 2,164 / AN 439,336 = 0.493%, **63 homozygotes (62 SAS, 1 other)**; outside SAS the allele frequency is 7.8×10⁻⁵ (NFE, 17 heterozygotes) to 6.8×10⁻⁴ (MID, 2), and 0 in EAS, FIN, ASJ, AMI. Within SAS the observed 62 homozygotes exceed the 35.5 expected (χ² = 21.2, p = 4.1×10⁻⁶; homozygote excess — sub-population structure or chance); the pooled test is broken as expected (χ² = 630) [calc].

| Dataset | AN | AC | AF | hom | SAS AF | SAS hom |
|---|---:|---:|---:|---:|---:|---:|
| Genome | 152,310 | 202 | 0.133% | 7 | 3.94% | 7 |
| Exome | 287,026 | 1,962 | 0.684% | 56 | 3.35% | 55 |
| **Joint** | **439,336** | **2,164** | **0.493%** | **63** | **3.39%** | **62** |

*Table 14. gnomAD v4 counts of rs201805957 (p.Gln176Ter) (`results/phase2/rs201805957_audit.json`).*

**Phased background in 1000 Genomes.** The 58 `rs201805957-A` haplotypes (57 SAS, 1 EAS; 0 elsewhere) are **100% on 5-C chromosomes** (57/57 SAS, 1/1 EAS) and **0 on 4-C** chromosomes. SAS diplotypes (rs58255304 | rs201805957): RR·wt/wt 165, DR·wt/wt 186, DD·wt/wt 83, RR·KO/wt 33, DR·KO/wt 20, **RR·KO/KO 2**, DD·KO 0. D′ = 1, r² = 0.038 (SAS); r² with rs9922726 = 0.0517 (Robinson's 0.051668). **There is no Gln176Ter allele on a 4-C (932-aa) chromosome.** [calc]

**NMD and isoform impact.** ENST00000572111 has 7 exons; c.526C>T (p.Gln176Ter) lies in the second transcript exon (ENSE00002643237, the long-form exon) with 5 downstream exons. The PTC is **1,462 nt upstream of the last exon–exon junction** → NMD is predicted by the 50–55 nt rule, and the Ensembl biotype is `nonsense_mediated_decay`. The variant is also contained in the 857-aa bypass transcript (exon start 4,206,953) at residue 176 → **Q176Ter cannot be bypassed**; because the bypass shortens the variant-containing exon by 226 nt downstream of the PTC, the PTC-to-last-junction distance in the 857-aa transcript is **1,236 nt** (also >55 nt → NMD predicted). The canonical 473-aa transcript skips this exon (intron_variant) and is unaffected. **Implication:** homozygotes are predicted (NMD) to lose both the 857-aa and the 486-aa long-form products on a 5-C background (which makes no 932-aa protein). This does not establish a complete natural knockout at the protein level: RNA/protein abundance in homozygotes was not measured here, and residual escape or truncated product cannot be excluded [calc][inference].

**Clinical/GWAS/constraint audit.** ClinVar: **0 records** for rs201805957 and rs58255304 (only 2 large CNVs cover the long-form exon). GWAS Catalog v2: rs201805957 **0 associations** (rs58255304 1, QRS duration; rs9924822 2, ITGB6 levels and I3L4D6 protein level; rs9922726 1, Sarcalumenin levels, SomaScan GCST90249653). Open Targets v4: variant `16_4207640_G_A` absent (0 hits) → no credible set (rs9924822 57 records, rs9922726 8). gnomAD constraint for SRL: pLI = 0.0001, **LOEUF 0.825**, oe_lof 0.582, obs_lof 23 vs exp 39.5 → LoF-tolerant. Prior public-GWAS lookups (Robinson [prior]): atrial fibrillation GCST90624411 P = 0.689; quantitative trait GCST90165291 P = 0.880 (N = 22,382; underpowered) [DB].

**Can rs201805957 separate "dosage" from "missense"? (Table 15)** Not for 294S/932: Q176Ter is 100% on 5-C, and 5-C never makes 932 aa. Homozygotes are predicted instead to remove 857-aa (and 486-aa) products; they therefore **cannot decouple 294S or the 4-C deletion from 296A**. Partly yes for 296A: the 5-C·N294/A296 recombinant class (241 haplotypes; 4.81% of all haplotypes; AMR 20.47% of 5-C = 12.7% of all AMR haplotypes) carries 296A without the deletion and is a natural control for 296A's effect on QRS or expression. What rs201805957 *can* do: test the physiological necessity of the long-form products (63 homozygotes survive → not essential); compare 5-C/5-C vs RR·KO/KO (SAS, n = 2 in 1000G; 63 in gnomAD) for residual 857 contribution; and test whether a dosage-proportional QRS effect is larger in knockouts — but with 62 SAS homozygotes the GWAS power is effectively nil [inference].

| Question | Answer |
|---|---|
| Does rs201805957 separate 294S from the 4-C deletion? | **No** — 58/58 A haplotypes on 5-C; 0 on 4-C |
| Does it separate 296A from the deletion? | **No** — 296A is present on 245 5-C haplotypes (241 N294/A296); the 5-C·N294/A296 recombinant class (4.81% of all haplotypes) does separate 296A |
| Does it remove 857-aa and 486-aa products? | **Predicted** — PTC at 176 is within the bypass transcript; NMD predicted (1,462 nt in 486-aa ENST00000572111; 1,236 nt in 857-aa ENST00000990818); protein-level loss not directly demonstrated |
| Is the canonical 473-aa isoform affected? | **No** — canonical transcript skips the long-form exon |
| Can it test "long-form dosage"? | Partly (SAS-limited, 63 homozygotes; no coded QRS data) |

*Table 15. Decoupling audit of the rs201805957 natural LoF allele.*

### 3.7 Prior-team public files: Thale's SRL_932.fasta is the GRCh38-deletion-only chimera [literature]

Direct inspection of public files (Table 16) shows that Robinson (2026-12-18) and Thale (2026-12-24~26) both **knew** about the 294/296 difference in their documents, Sarapultsev & Hu used the natural Q86TD4-1 sequence, Li's peptides do not touch 294/296 — but **Thale's actual pipeline used the chimera**: the derived file `reference/derived/SRL_932.fasta` has **N at 294 and S at 296** (not S294/A296), as stated in their own biophysics README ("930/932 exact match, diffs at 294 N→S and 296 S→A"; "N294 NQS unannotated in the IDR"). Therefore the "SRL-932 N294 NQS sequon" in Thale's report does not occur in the major natural 4-C 932-aa protein (S294/A296); it belongs to the N294/S296 sequence (common 5-C and rare 4-C·N294/S296 haplotypes) — a haplotype-mismatch artefact. Because S→N and A→S change neither charge nor pI (§3.4.1), Thale's charge/pI conclusions are unaffected; the N-glycosylation sequon is the single sequence-specific artefact. Sarapultsev & Hu used Q86TD4-1 (S294/A296), so their peptide mapping is unaffected. Table 16 records the residue-level evidence.

| Team / public record | rs9924822·rs9922726 mentioned? | 294/296 chimera recognised? | 932 sequence model actually used | Evidence read directly |
|---|---|---|---|---|
| **Robinson** (Zenodo 25368024; GitHub `claude-conjectures-verifications`) | **Yes — detailed** (p.N294S/p.S296A; 930/932; SomaScan; QT) | **Yes** ("differing exclusively at the two … missense polymorphisms") | Not stated; discussion is in natural-sequence terms | `c281_followup.md`, `c281_remeasure_redteam.md`, `c281_auditor.md` |
| **Thale / his-slowlife** (GitHub, v2.2.1-pre-host) | Yes (LD, primer overlap, rs9924822 r² = 0.988–1.0) | **Yes in text — but the pipeline used the chimera** | **N294/S296 (GRCh38-del-only)**: `reference/derived/SRL_932.fasta` 294 = N, 296 = S; biophysics README; "N294 NQS unannotated in the IDR" | `sequence_audit.md`; `proteoform_biophysics/README.md`; derived FASTA |
| **Sarapultsev & Hu** (Zenodo 25532710) | Not directly (sequence models named in README) | **Yes** ("857-residue sensitivity model with S294N and A296S") | **Q86TD4-1 (S294/A296)** — natural 4-C sequence | `sequences.json`; README; `Peptides.csv` |
| **Li** (Zenodo 25405588; GitHub) | No | Not applicable | Six models (932/857/486/473/818/621), accessions not stated [unverified]; P1–P5 do not cover 294/296 | manuscript PDF Supp. Table 1 |
| **Abdel Monsef** (`Drphysiologistas/SRL-cardiac-colocalization`) | rs9924822 only as a colocalisation input variant | No | Not applicable (QTL analysis) | README |
| **Wilder** (`jaredwilder/srl-rs58255304-allele-balance`) | No | No | Not applicable (RNA allele balance) | README |

*Table 16. Who addressed the 294/296 haplotype — direct inspection of public files (2026-12-27, KST).*

### 3.8 Phase 2 self-falsification verdicts (H1–H7) [calc][DB]

| ID | Hypothesis entering Phase 2 | Test | Result | Verdict |
|---|---|---|---|---|
| H1 | rs9924822 (p.N294S) / rs9922726 (p.S296A) could be the causal variants for QRS/sQTL/pQTL | Ancestry phased LD, 4-C exclusivity, biophysics, PTM, tryptic mass, conservation | 99.8% linkage on 4-C is real, but charge, pI, cleavage and conservation are all neutral; the only difference is a 5-C-specific N-glyc sequon (no experimental evidence) | **Not supported** (does not exclude a subtle effect). Valid only as a statistical confounder |
| H2 | The chimera sequence trap has produced a substantive error in prior work | Public FASTA/README comparison | Thale 932 = N294/S296 → N294 NQS sequon and "4 sequons" do not apply to the major natural 4-C 932 (S294/A296); N294/S296 is rare on 4-C (4/2,494) rather than absent; Sarapultsev used natural; Li peptides unaffected | **Partially supported** — limited to one N-glyc sequon; charge and structure conclusions not affected |
| H3 | rs201805957 (p.Gln176Ter) natural KO separates "dosage" from "missense" | 1000G background, gnomAD, NMD, constraint | KO is 100% on 5-C (0 on 4-C); 5-C makes no 932-aa protein | **Rejected** for 294S/932; 296A is partly separable via 5-C·296A |
| H4 | 294/296 conservation is high, suggesting functional importance | phyloP/phastCons; 29-species alignment; Thale's table | 294 percentile 6.7%, 296 3.1%, phastCons 0; 29-species identity 3/29 and 6/29 | **Not supported** |
| H5 | rs201805957 homozygotes are healthy (natural KO viable) | gnomAD 63 hom, ClinVar 0, LOEUF 0.825 | LoF-tolerant gene; 63 homozygotes exist | Supported (phenotype not measured) |
| H6 | Natural 932 (Q86TD4-1) is the true product of the 4-C haplotype | Phased 4-C exclusivity | 2,490/2,494 = 99.84% at 294/296; 1,423/2,494 = 57.06% at the four LD-core coding sites | Supported at 294/296; **qualified** for full-length Q86TD4-1 (upper bound 57.06%) |
| H7 | rs9922726 p.S296A is in complete linkage with the deletion (inseparable) | 5-C·296A recombinant class | 245 haplotypes (9.75% of 5-C; 4.89% of all; 241 N294/A296 = 4.81%; AMR 20.47% of 5-C) | **Not supported (separable)** |

*Table 17. Hypothesis adjudication for the Phase-2 analyses.*

### 3.9 Five completed AlphaFold 3 jobs (25 models): SRL 932 + SERCA2a, SRL 857 + SERCA2a, SRL 473 + SERCA2a, SRL 857 4-C monomer, SRL 932 monomer [calc]

**v1.2.0 single-seed caveat (n = 1 per condition).** Each AlphaFold Server job used one seed and returned 5 models; the 5 models are not independent replicates of a condition. All ranges are descriptive model-to-model variation (not confidence intervals); no replicate-based uncertainty, structural-invariance or absence-of-effect claim is made. `has_clash` is AF3's global clash flag (threshold-based over the whole structure): has_clash = 0.0 does not exclude local steric overlaps — a 0.323 Å overlap is present in 473 model_4 (SRL 407 CG1–SERCA2a 26 O) and a 0.721 Å overlap in the 857 complex model_3 (IDR tail), although the flag is 0.0 in both. Raw coordinates and PAE matrices are not redistributed, so external coordinate remeasurement from the package was not possible.

**Status and sequence note.** Of the six prepared inputs, five were submitted by the author and completed: (i) `af3_srl932_serca2a_complex.json` — job `SRL_932_Q86TD4_1__SERCA2a`, seed 11284, SRL 932 aa (**UniProt Q86TD4-1, natural 4-C sequence, S294/A296**) + SERCA2a 997 aa = 1,929 residues, 5 models, received 2026-12-27 09:03 KST; (ii) `af3_srl857_serca2a_complex.json` — job `SRL_857_ENSP00000660635__SERCA2a`, seed 11285, SRL 857 aa (**ENSP00000660635, 5-C reference bypass sequence, N294/S296**) + SERCA2a 997 aa = 1,854 residues, 5 models, received 2026-12-27 09:15 KST; (iii) `af3_srl857_4Chap_monomer.json` — job `SRL_857_4C_haplotype`, seed 11287, SRL 857 aa (**hypothetical 4-C haplotype, S294/A296**) monomer, 857 residues, 5 models, received 2026-12-27 09:24 KST; (iv) `af3_srl932_monomer.json` — job `SRL_932_Q86TD4_1`, seed 11281, SRL 932 aa (**natural 4-C Q86TD4-1, S294/A296**) monomer, 932 residues, 5 models, received 2026-12-27 09:37 KST; and (v) `af3_srl473_serca2a_complex.json` — job `SRL_473_canonical__SERCA2a`, seed 11286, SRL 473 aa (**canonical short isoform ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932**; no long-form IDR) + SERCA2a 997 aa = 1,470 residues, 5 models, received 2026-12-27 09:49 KST (added in v1.1.0). The 932 complex run and the 857 complex run therefore differ at 294/296 as well as by the 75-aa deletion (932 = S294/A296; 857 = N294/S296); the 473 run has no long-form insertion and therefore no 294/296; the 857 monomer run uses the 4-C 857 sequence (S294/A296) and the 932 monomer run the natural 932 sequence (S294/A296). Output folders (262 MB + 247 MB + ~35 MB + ~41 MB + ~185 MB) are not redistributed. **One input remains unsubmitted:** `af3_srl857_monomer` (11283; 5-C reference 857).

**Complex jobs — confidence metrics (Table 18; the 473 job in Table 18b; all three side by side in Table 18c).** All three isoforms give low interface confidence in every model. **932:** ipTM **0.18–0.23** (model_0 0.23, m1 0.20, m2 0.19, m3 0.18, m4 0.18), pTM 0.46–0.47, chain pTM (self) 0.40–0.42 for SRL and 0.65–0.69 for SERCA2a, cross-chain PAE (SRL→SERCA2a) minimum 18.62–29.18 Å and **median 31.5 Å in all 5 models**. **857:** ipTM **0.17–0.19** (m0 0.18, m1 0.19, m2 0.19, m3 0.17, m4 0.17), pTM 0.47–0.48, chain pTM (self) 0.43–0.44 for SRL and 0.65–0.69 for SERCA2a, cross-chain PAE minimum 24.22–26.74 Å and **median 31.3–31.5 Å**. **473:** ipTM **0.15–0.17** (m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM (self) 0.62–0.65 for SRL and 0.62–0.66 for SERCA2a, cross-chain PAE minimum 27.10–28.90 Å and **median 30.6–31.1 Å** (Table 18b). The AF3 summary `has_clash` flag is 0.0 in all 15 models, but the 473 model_4 contains an actual steric collision (0.32 Å; see below) and the 857 complex model_3 contains a 0.721 Å local overlap (IDR tail) — the global flag therefore does not exclude local clashes. By AlphaFold's usual interpretation (ipTM < 0.6 indicates a low-confidence interface; cross-chain PAE of ~31 Å indicates no fixed relative orientation), **AF3 did not predict a high-confidence static 1:1 SRL–SERCA2a interface for any of the three isoforms (932, 857, 473)**. This is an *uninformative / low-confidence negative*. It does **not** show that SRL never binds SERCA2a: the literature describes Ca²⁺-dependent, presumably transient and indirect SERCA2a stabilisation by sarcalumenin, and the long acidic IDR (459 residues in 932; 384 in 857) has low pLDDT (24.4–26.0; 23.5–25.7) and high flexibility, which makes a static 1:1 docking test unfavourable; crucially, removing that IDR entirely (473) does not restore a confident interface (below), so the static negative cannot be attributed to the IDR alone.

| Isoform · model | ipTM | pTM | chain pTM SRL / SERCA2a | PAE min SRL→SERCA2a (Å) | PAE median (Å) | pLDDT IDR | pLDDT core | pLDDT 294 / 296 | min dist 294 / 296 (Å) | min dist segment† (Å) |
|---|---:|---:|---|---:|---:|---:|---:|---|---|---|
| 932 · model_0 | 0.23 | 0.46 | 0.42 / 0.65 | 18.62 | 31.5 | 24.4 | 76.0 | 23.6 / 23.9 | 37.50 / 34.51 | 25.85 |
| 932 · model_1 | 0.20 | 0.47 | 0.42 / 0.69 | 25.29 | 31.5 | 25.1 | 75.5 | 25.9 / 25.9 | 19.23 / 18.35 | 26.85 |
| 932 · model_2 | 0.19 | 0.47 | 0.40 / 0.69 | 28.04 | 31.5 | 25.4 | 71.8 | 25.7 / 25.6 | 29.28 / 27.97 | **2.79** |
| 932 · model_3 | 0.18 | 0.46 | 0.42 / 0.66 | 25.44 | 31.5 | 26.0 | 73.9 | 26.8 / 26.6 | 30.65 / 31.81 | 19.68 |
| 932 · model_4 | 0.18 | 0.46 | 0.41 / 0.66 | 29.18 | 31.5 | 25.6 | 74.3 | 26.2 / 26.0 | 36.63 / 32.00 | 14.75 |
| **932 range** | **0.18–0.23** | 0.46–0.47 | 0.40–0.42 / 0.65–0.69 | **18.6–29.2** | **31.5 (5/5)** | **24.4–26.0** | **71.8–76.0** | **23.6–26.8 / 23.9–26.6** | 19.23–37.50 / 18.35–34.51 (0/5 contact) | 2.79–26.85 (no consistent site) |
| 857 · model_0 | 0.18 | 0.48 | 0.44 / 0.69 | 24.22 | 31.3 | 23.5 | 76.1 | 23.0 / 23.2 | 60.54 / 55.82 | 8.97 |
| 857 · model_1 | 0.19 | 0.47 | 0.43 / 0.66 | 26.24 | 31.3 | 25.4 | 75.0 | 24.2 / 24.4 | 34.40 / 27.97 | 2.46 |
| 857 · model_2 | 0.19 | 0.47 | 0.43 / 0.65 | 26.74 | 31.4 | 25.7 | 74.7 | 25.4 / 25.5 | 10.36 / 9.42 | 7.52 |
| 857 · model_3 | 0.17 | 0.47 | 0.44 / 0.66 | 25.17 | 31.5 | 24.9 | 76.3 | 25.0 / 24.7 | 25.94 / 26.87 | **0.72** |
| 857 · model_4 | 0.17 | 0.48 | 0.44 / 0.69 | 24.80 | 31.4 | 25.0 | 75.9 | 24.6 / 24.5 | 30.84 / 36.91 | 1.80 |
| **857 range** | **0.17–0.19** | 0.47–0.48 | 0.43–0.44 / 0.65–0.69 | **24.2–26.7** | **31.3–31.5** | **23.5–25.7** | **74.7–76.3** | **23.0–25.4 / 23.2–25.5** | 10.36–60.54 / 9.42–55.82 (0/5 contact) | 0.72–8.97 (tail proximity artifact in m3; no consistent site) |

*Table 18. Ten models from the two completed AlphaFold Server jobs (932: Q86TD4-1 + SERCA2a, seed 11284; 857: ENSP00000660635 + SERCA2a, seed 11285). Single seed per condition (n = 1); 5 models are not independent replicates; ranges are descriptive. "IDR" = 21–479 (932) or 21–404 (857); "core" = 480–932 (932) or 405–857 (857). †min dist segment = deleted segment 405–479 for 932; IDR 21–404 for 857. Minimum heavy-atom distances were computed over all SRL atoms of the listed residues against all SERCA2a atoms. Residues 294 and 296 show no ≤4.5 Å contact in any model for either isoform; for 932 the 405–479 segment approaches SERCA2a at 2.79 Å in model_2 only (two residues, 454/457; not consistent), and for 857 the IDR 21–404 minimum is 0.72 Å (model_3; disordered-tail proximity / collision-like artifact, has_clash = 0) — not consistent interfaces. See Figures 4–5 and `results/phase2/af3_srl932_serca2a_audit.json`, `af3_srl857_serca2a_audit.json`, `af3_serca2a_10model_comparison.json`.*

**Region pLDDT and distances.** In the 932/857 complexes the IDR stays disordered (932: 21–479 Cα pLDDT 24.4–26.0, deleted segment 405–479 23.3–24.0; 857: 21–404 23.5–25.7), residues 294/296 remain low (932: 23.6–26.8 / 23.9–26.6; 857: 23.0–25.4 / 23.2–25.5), and the C-terminal core folds with moderate confidence in both isoforms (**932 core 480–932 71.8–76.0; 857 core 405–857 74.7–76.3**; lower than the AlphaFold DB monomer 83.9, as expected in a low-confidence complex). In these single-seed runs the core pLDDT ranges were similar across isoforms (932 71.8–76.0; 857 74.7–76.3; 473 75.8–76.3); this descriptive similarity does not establish that the 75-aa deletion has no structural effect. SERCA2a is confidently modelled (mean Cα pLDDT 82.8–84.6 in 932; 82.8–84.9 in 857; 82.6–84.4 in 473). Residues 294/296 lie far from SERCA2a with **no contact ≤4.5 Å in 0/5 models for either isoform**: 932 294 19.23–37.50 Å, 296 18.35–34.51 Å; 857 294 10.36–60.54 Å, 296 9.42–55.82 Å. The SRL core sits against SERCA2a in all models (minimum 1.82–2.41 Å in 932; 2.33–2.66 Å in 857; 1.90–2.59 Å in 473 m0–m3, with the m4 0.32 Å clash artifact) but with low confidence (PAE median ~31 Å), so this placement is not a confident interface. In the 473 isoform (no IDR) the core keeps the same moderate confidence (75.8–76.3) and the same contact patches as the core of 932/857 — no confident interface emerges. **Reading:** two low-confidence 932/857 + SERCA2a runs with the same negative; no conclusion about the role of the deleted segment or of 294/296 in SERCA2a contact can be drawn from them.

**Fifth job — SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2) + SERCA2a (seed 11286, 5 models; Table 18b, Figure 8).** The `af3_srl473_serca2a_complex.json` input (SRL 473 aa canonical = 932 residues 1–20 + 480–932; i.e. the whole 459-aa acidic IDR removed; residues 294/296 of the 932 numbering are absent) was executed and verified (job_request.json: name `SRL_473_canonical__SERCA2a`, seed 11286, chain A 473 aa with SHA-256 `39f71eeb…594268` = verified 473 sequence = 932 1–20 + 480–932, chain B 997 aa SERCA2a SHA-256 `5b11e014…d2db61`; dialect `alphafoldserver` version 3). ipTM is **0.15–0.17** (m0 0.17, m1 0.16, m2 0.16, m3 0.15, m4 0.15), pTM 0.50–0.52, chain pTM (self) 0.62–0.65 for SRL and 0.62–0.66 for SERCA2a, and the cross-chain PAE (SRL→SERCA2a) minimum is 27.10–28.90 Å with a **median of 30.6–31.1 Å** — no confident static interface, and ipTM is if anything lower than in 932/857. The core (21–473) folds with mean Cα pLDDT **75.8–76.3** (same range as the core in the 932/857 complexes: 71.8–76.0 / 74.7–76.3), the signal peptide (1–20) is disordered (29.0–31.9), and SERCA2a is confidently modelled (82.6–84.4). Core–SERCA2a minimum heavy-atom distances are 1.90–2.59 Å in m0–m3 (an ordinary vdW contact, not an interface: PAE median ~31 Å), whereas **model_4 is a steric-clash artifact**: SRL loop residue 407 (CG1) sits **0.32 Å** from SERCA2a residue 26 (O), with 4 atom pairs < 1.0 Å, 9 < 1.5 Å and 19 < 2.0 Å (473 residues 399–410 = 932 equivalents 858–869, against the SERCA2a N-terminal tail 26–30) — while the AF3 summary `has_clash` flag is 0.0 in 5/5 models. Its 32 "contacts" ≤4.5 Å are therefore a collision, not an interface. In m0–m3 the ≤4.5 Å contact residues (22–30 per model; union 49 of 453 core residues) map to the same core surface patches as in 932/857 (473 numbering 144–171, 199–209, 354–369, 403–414 = 932 numbering 603–630, 658–668, 813–828, 862–873), but with low interface confidence. **Reading:** deleting the entire 459-aa acidic IDR does not restore a confident static 1:1 interface (ipTM 0.15–0.17 vs 0.18–0.23 for 932 and 0.17–0.19 for 857; PAE median ~31 Å) — the low static AF3 confidence is not explained by the IDR alone, and the folded C-terminal core itself does not form a fixed 1:1 SERCA2a dock in this static prediction. This remains an uninformative / low-confidence negative and not evidence that SRL never binds SERCA2a: the static two-chain prediction lacks membrane, ATP/Ca²⁺ and cofactor context and the full-length charge of SRL, and the interaction may be Ca²⁺-dependent and transient.

| 473 · model | ipTM | pTM | chain pTM SRL / SERCA2a | PAE min (Å) | PAE median (Å) | pLDDT core 21–473 | pLDDT signal 1–20 | min dist signal / core (Å) | Note |
|---|---:|---:|---|---:|---:|---:|---:|---|---|
| model_0 | 0.17 | 0.52 | 0.65 / 0.66 | 27.10 | 30.7 | 76.3 | 29.5 | 9.46 / 2.59 | 22 res ≤4.5 Å |
| model_1 | 0.16 | 0.51 | 0.64 / 0.63 | 28.40 | 30.6 | 75.8 | 29.0 | 36.65 / 2.06 | 30 res ≤4.5 Å |
| model_2 | 0.16 | 0.52 | 0.65 / 0.65 | 28.70 | 30.7 | 76.0 | 31.9 | 37.84 / 2.29 | 22 res ≤4.5 Å |
| model_3 | 0.15 | 0.51 | 0.62 / 0.64 | 28.90 | 31.1 | 76.0 | 29.4 | 40.32 / 1.90 | 25 res ≤4.5 Å |
| model_4 | 0.15 | 0.50 | 0.65 / 0.62 | 28.50 | 30.9 | 76.2 | 29.4 | 25.79 / **0.32** | **steric-clash artifact** (loop 407 · SERCA2a 26; 4 atom pairs <1.0 Å; `has_clash` flag 0.0) |
| **473 range** | **0.15–0.17** | 0.50–0.52 | 0.62–0.65 / 0.62–0.66 | **27.1–28.9** | **30.6–31.1** | **75.8–76.3** | 29.0–31.9 | 9.46–40.32 / **0.32–2.59** (m0–m3 1.90–2.59) | SERCA2a mean Cα pLDDT 82.6–84.4 |

*Table 18b. SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2; 932 residues 1–20 + 480–932) + SERCA2a — AlphaFold Server job `SRL_473_canonical__SERCA2a`, seed 11286, 5 models (`results/phase2/af3_srl473_serca2a_audit.json`; Figure 8). Single seed per condition (n = 1); ranges are descriptive. 473 residue i (21–473) = 932 residue i+459 (480–932). Residues 294/296 of the 932 numbering are absent from the 473 canonical sequence. Minimum heavy-atom distances were computed over all SRL atoms of the listed residues against all SERCA2a atoms. model_4 minimum 0.32 Å = SRL res 407 CG1 – SERCA2a res 26 O; atom pairs <1.5 Å: m4 = 9, m0–m3 = 0 (m3 has one pair 1.90 Å). AF3 `has_clash` summary flag = 0.0 in 5/5 models; this is a global threshold flag and does not exclude the local 0.323 Å overlap.*

| SERCA2a-complex job (5 models each) | ipTM | pTM | chain pTM SRL | chain pTM SERCA2a | cross-chain PAE min (Å) | PAE median (Å) | core pLDDT | IDR pLDDT | SERCA2a mean pLDDT | core–SERCA2a min dist (Å) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| 932 (Q86TD4-1, natural 4-C; seed 11284) | 0.18–0.23 | 0.46–0.47 | 0.40–0.42 | 0.65–0.69 | 18.6–29.2 | **31.5 (5/5)** | 71.8–76.0 (480–932) | 24.4–26.0 (deleted 23.3–24.0) | 82.8–84.6 | 1.82–2.41 (m2 deleted-seg 2.79) |
| 857 (ENSP00000660635, 5-C ref.; seed 11285) | 0.17–0.19 | 0.47–0.48 | 0.43–0.44 | 0.65–0.69 | 24.2–26.7 | **31.3–31.5** | 74.7–76.3 (405–857) | 23.5–25.7 | 82.8–84.9 | 2.33–2.66 |
| **473 (Q86TD4-2, canonical short; seed 11286)** | **0.15–0.17** | 0.50–0.52 | 0.62–0.65 | 0.62–0.66 | 27.1–28.9 | **30.6–31.1** | 75.8–76.3 (21–473) | none (no IDR; signal 1–20 29.0–31.9) | 82.6–84.4 | 1.90–2.59 (m4 0.32 clash) |

*Table 18c. Three SERCA2a-complex jobs side by side (15 models; `results/phase2/af3_serca2a_15model_comparison.json`; Figures 4, 5, 8). All three fail to give a high-confidence static 1:1 interface (ipTM < 0.6; cross-chain PAE median ~31 Å); removing the whole IDR (473) does not raise ipTM. Low-confidence negatives, not evidence of no binding. Single seed per condition (n = 1); ranges are descriptive. has_clash = 0.0 is the global AF3 flag and does not exclude local overlaps (473 m4 0.323 Å; 857 m3 0.721 Å).*

![Figure 8](figures/fig8_af3_srl473_serca2a_audit.png)

*Figure 8. AF3 SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2; 932 residues 1–20 + 480–932) + SERCA2a, seed 11286, 5 models. (A) Confidence scores per model: ipTM 0.15–0.17, pTM 0.50–0.52, chain pTM 0.62–0.66. (B) pLDDT profile (model_0): canonical core 21–473 75.8–76.3, signal peptide 29.0–31.9 — no IDR. (C) Cross-chain PAE (model_0): median 30.7 Å, min 27.1 Å. (D) Closest approach to SERCA2a: core 1.90–2.59 Å (m0–m3); model_4 0.32 Å is a steric-clash artifact.*

**Monomer jobs — SRL 857 4-C haplotype (seed 11287) and SRL 932 natural 4-C (seed 11281); Table 19, Figure 6.** The `af3_srl857_4Chap_monomer` input (the hypothetical 4-C-haplotype 857-aa sequence, S294/A296; sensitivity model) was executed as a monomer. pTM is **0.51–0.52** (m0–m3 0.52, m4 0.51), fraction_disordered **0.51–0.52**, has_clash 0.0 in 5/5 (global AF3 flag); ipTM is not defined for a single chain. The C-terminal core (405–857) has high pLDDT (mean Cα pLDDT **86.5–86.8** per model), the IDR (21–404) is low-pLDDT (**22.0–22.4**), and residues 294(S) and 296(A) lie in that IDR (**17.9–20.7** and **20.4–22.2**; signal peptide 1–20 40.6–47.4; whole chain 56.7–57.0). Single seed (n = 1 per condition): descriptive statistics only.

| Model | pTM | fraction_disordered | has_clash | pLDDT core 405–857 | pLDDT IDR 21–404 | pLDDT 294 (S) | pLDDT 296 (A) | pLDDT 1–20 | pLDDT all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| model_0 | 0.52 | 0.51 | 0.0 | 86.5 | 22.1 | 20.7 | 21.7 | 46.7 | 56.7 |
| model_1 | 0.52 | 0.51 | 0.0 | 86.8 | 22.2 | 19.8 | 21.9 | 40.6 | 56.7 |
| model_2 | 0.52 | 0.51 | 0.0 | 86.7 | 22.0 | 20.6 | 22.2 | 46.0 | 56.8 |
| model_3 | 0.52 | 0.51 | 0.0 | 86.7 | 22.4 | 17.9 | 20.4 | 47.4 | 57.0 |
| model_4 | 0.51 | 0.52 | 0.0 | 86.6 | 22.1 | 19.4 | 21.7 | 45.8 | 56.8 |
| **Range** | **0.51–0.52** | **0.51–0.52** | **0 (5/5)** | **86.5–86.8** | **22.0–22.4** | **17.9–20.7** | **20.4–22.2** | 40.6–47.4 | 56.7–57.0 |

*Table 19. SRL 857 (4-C haplotype, S294/A296) monomer — AlphaFold Server job `SRL_857_4C_haplotype`, seed 11287, 5 models (`results/phase2/af3_srl857_4c_monomer_audit.json`; Figure 6). Mean CA pLDDT per region. **Single-seed caveat (n = 1 per condition):** the 5 models are not independent replicates; ranges are descriptive. has_clash = 0.0 is the global AF3 flag. The 4-C haplotype sequence carries S294/A296 (same two residues as the natural 932 protein).*

![Figure 6](figures/fig6_af3_srl857_4c_monomer_audit.png)

*Figure 6. AF3 SRL 857 (4-C haplotype, S294/A296) monomer, seed 11287, 5 models (single seed, n = 1; descriptive). (A) pLDDT profile (model_0): IDR 21–404 22.0–22.4, core 405–857 86.5–86.8, 294/296 in the IDR. (B) pTM 0.51–0.52 and fraction_disordered 0.51–0.52 per model. (C) Region pLDDT per model (core, IDR, 294, 296).*

**Fourth job — SRL 932 natural 4-C (Q86TD4-1; S294/A296) monomer (seed 11281, 5 models; Table 20, Figure 7).** The `af3_srl932_monomer` input (natural 932-aa sequence, S294/A296; monomer) was executed. pTM is **0.48–0.49** (m0 0.49, m1–m4 0.48), fraction_disordered **0.55** in 5/5, has_clash 0.0 (global AF3 flag); ipTM is not defined. The C-terminal core (480–932) has high pLDDT (mean Cα pLDDT **86.0–86.4**), the IDR (21–479) is low-pLDDT (**22.9–23.3**), the deleted loop (405–479) is likewise low-pLDDT (**24.5–25.2**), and residues 294(S) and 296(A) lie in the IDR (**18.5–19.5** and **19.8–21.6**; signal peptide 1–20 38.6–42.8; whole chain 53.9–54.3). **Static monomer comparison (descriptive; single seed, n = 1):** the 932 core (86.0–86.4) and the 857 4-C core (86.5–86.8) pLDDT ranges were similar in these single-seed models; the 405–479 deletion shortened the disordered region (fraction_disordered 0.55 → 0.51–0.52; pTM 0.48–0.49 → 0.51–0.52). These observations do not establish that the deletion has no effect on the core fold, and this is not a binding test.

| Model | pTM | fraction_disordered | has_clash | pLDDT core 480–932 | pLDDT IDR 21–479 | pLDDT deleted 405–479 | pLDDT 294 (S) | pLDDT 296 (A) | pLDDT 1–20 | pLDDT all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| model_0 | 0.49 | 0.55 | 0.0 | 86.0 | 22.9 | 24.9 | 19.0 | 20.4 | 40.1 | 53.9 |
| model_1 | 0.48 | 0.55 | 0.0 | 86.4 | 23.3 | 24.8 | 18.7 | 20.8 | 38.6 | 54.3 |
| model_2 | 0.48 | 0.55 | 0.0 | 86.3 | 23.3 | 24.6 | 18.5 | 19.8 | 38.9 | 54.3 |
| model_3 | 0.48 | 0.55 | 0.0 | 86.4 | 23.1 | 25.2 | 19.4 | 20.6 | 42.7 | 54.3 |
| model_4 | 0.48 | 0.55 | 0.0 | 86.3 | 22.9 | 24.5 | 19.5 | 21.6 | 42.8 | 54.2 |
| **Range** | **0.48–0.49** | **0.55 (5/5)** | **0 (5/5)** | **86.0–86.4** | **22.9–23.3** | **24.5–25.2** | **18.5–19.5** | **19.8–21.6** | 38.6–42.8 | 53.9–54.3 |

*Table 20. SRL 932 natural 4-C (Q86TD4-1; S294/A296) monomer — AlphaFold Server job `SRL_932_Q86TD4_1`, seed 11281, 5 models (`results/phase2/af3_srl932_monomer_audit.json`; Figure 7). Mean CA pLDDT per region. Single seed per condition (n = 1); ranges are descriptive. Compare Table 19 (857 4-C monomer, seed 11287): core 86.5–86.8, IDR 22.0–22.4, fraction_disordered 0.51–0.52, pTM 0.51–0.52.*

![Figure 7](figures/fig7_af3_srl932_monomer_audit.png)

*Figure 7. AF3 SRL 932 natural 4-C (Q86TD4-1; S294/A296) monomer, seed 11281, 5 models, with the 857 4-C monomer (seed 11287) beside it (single seed each, n = 1; descriptive). (A) pLDDT profile (model_0): IDR 21–479 22.9–23.3, deleted loop 405–479 24.5–25.2, core 480–932 86.0–86.4. (B) pTM per model (932 0.48–0.49 vs 857 0.51–0.52). (C) fraction_disordered (0.55 vs 0.51–0.52). (D) Core pLDDT per model (86.0–86.4 vs 86.5–86.8).*

### 3.10 What Phase 1 got right and what it overstated (corrigenda)

| Phase-1 statement | Correction in this work |
|---|---|
| "None of the six teams combined (a) the 75-aa deletion AlphaFold DB structure/disorder/conservation anatomy with (b) the haplotype–missense confounding; 'not touched' by prior work" | **Overstated.** Robinson (12-18) had already reported the 930/932 match and p.N294S/p.S296A; Thale (12-24~26) had already reported the pLDDT/IDR anatomy and pLDDT 59.28/35.31/33.63/83.92. Phase 2 confirms that both had the content in public; what is new is the quantitative phased haplotype map, the natural-vs-chimera delta and the chimera demonstration (§1.2, Table 1) |
| "rs9924822 r² = 0.997" | Ensembl `/ld` value; the 1000G phased re-computation gives ALL 0.993, SAS 1.000, EUR 0.988, AFR 0.978, EAS 0.995, AMR 1.000. Conclusion unchanged |
| "C 100% on 4-C" for rs9924822 and rs9922726 | Essentially true but not 100%: rs9924822-C 2,490/2,494 (99.84%) on 4-C, 5 on 5-C; rs9922726-C 2,490/2,494 on 4-C, **245 on 5-C (9.75%)** — the 296A recombinant class |
| "The 294/296 missense could be the causal missense variants (H1)" | **Not supported** (not a definitive rejection): biophysical equivalence and lowest-conservation percentile (§3.4–3.5) do not exclude a subtle effect |
| "AF3 JSON 6종 prepared; not submitted" | Superseded: **5 of 6 submitted and completed** — af3_srl932_serca2a_complex (seed 11284), af3_srl857_serca2a_complex (seed 11285), af3_srl473_serca2a_complex (seed 11286), af3_srl857_4Chap_monomer (seed 11287) and af3_srl932_monomer (seed 11281), 5 models each — 25 models in total; remaining 1 (857 5-C monomer) not submitted (§3.9) |

*Table 21. Phase-1 corrigenda recorded in this paper.*

| v1.2.0 correction (2026-12-28 independent audit) | Before (v1.1.0) → after (v1.2.0) |
|---|---|
| Chimera non-existence claim | "virtually absent from humans / essentially not present" → joint 2×4 table (Table 10b): 4 rare 4-C·N294/S296 haplotypes exist (2 not easily explained by a simple phasing switch error); no expression evidence for a 932-aa protein from them; "chimera trap" reframed as haplotype-mismatch / sequence-selection risk |
| Full-length Q86TD4-1 concordance | 2-site 99.84% → 2-site 99.84% (2,490/2,494), but 4-site F161/S294/A296/G346 **57.06% (1,423/2,494)** upper bound; Table 9 allele labels corrected: rs9932378-C = Gly346 (not Arg346), rs868302-A = Phe161 (not Leu161) |
| 296A denominators | 245 vs 241 separated: 245/2,514 = 9.75% of 5-C; 245/5,008 = 4.89% of all; N294/A296 = 241/5,008 = 4.81%; AMR 296A within 5-C = 20.47% |
| Table 10 other (AFR) | 0.2% → 0.4% (5/1,322) |
| 4-C sub-branch concordance | both 99.84% → 369A 100% (1,557/1,557), 369G 99.57% (933/937) |
| Core conservation range | 95.6–100% → 89.2–100% |
| 857-transcript NMD distance | 1,462 nt (486 transcript) → 1,462 nt (ENST00000572111) and **1,236 nt** (857-aa ENST00000990818) |
| Variant class counts (Fig. 1A) | 34 missense/1 stop → 33 missense, 17 synonymous-only, 2 stop-gained (rs558211940 also missense; rs201805957), 1 frameshift (53 total) |
| Table 19 (seed 11287) | 7 confirmed value errors fixed: m0 signal 40.6→46.7; m1 signal 43.6→40.6, overall 57.0→56.7; m2 signal 45.7→46.0, overall 56.9→56.8; m3 overall 56.8→57.0; m4 signal 40.9→45.8. Single-seed (n = 1/condition) disclaimer added |
| Overclaims softened | Functional-missense dismissal, complete natural knockout, core-structure invariance, "search noise", "two monomers identical" → not supported / descriptive only; has_clash = 0.0 clarified as AF3 global flag (local overlaps 473 m4 0.323 Å; 857 m3 0.721 Å) |

*Table 21b. v1.2.0 corrections after the 2026-12-28 independent audit.*

---

## 4. Discussion

### 4.1 The haplotype–missense confounder is real statistically, but it is not a causal missense

The defining result of this package is asymmetric: **294S is inseparable from the 4-C deletion** (99.84% of 4-C haplotypes; 0.20% of 5-C), while **296A is separable** — 245 5-C haplotypes carry 296A (9.75% of 5-C; 4.89% of all; 20.47% of 5-C in AMR = 12.7% of all AMR haplotypes); 241 of these are N294/A296 (9.59% of 5-C; 4.81% of all) and carry 296A without the deletion and without 294S, while 4 are S294/A296. Therefore any genetic association of rs58255304 with QRS duration, splicing or peptide levels is a *haplotype* association that includes rs9924822 (N294S) and, in most 4-C copies, rs9922726 (S296A). However, three observations do not support a strong functional effect of these missense variants (they do not exclude a subtle one): (i) the substitutions are physico-chemically near-equivalent (identical net charge and pI; GRAVY Δ 0.005; identical tryptic boundaries; only a 5-C-specific N-glycosylation sequon differs, with no MS or annotation evidence); (ii) codons 294 and 296 are in the least-conserved 3–7% of the insertion (phyloP −1.68/−2.17, phastCons 0; 3/29 and 6/29 mammalian matches); and (iii) no published peptide observes residues 294/296. Because full-length concordance to Q86TD4-1 at the four LD-core coding sites is only 57.06% (1,423/2,494), the 4-C haplotype is not a single uniform sequence, and future studies should state the full 4-site haplotype. The confounder is therefore a *statistical* one: studies that treat "rs9924822" as a neutral linked marker must state that it is a coding variant (p.N294S) in near-complete LD with the deletion — the marker is not neutral, but it also has no demonstrated function. The remaining path to test 296A directly is the 5-C·N294/A296 recombinant class (§4.4).

### 4.2 Dosage, not domain loss

The 75-aa deletion is a disordered acidic spacer inside a 459-aa IDR (pLDDT 33.6; 100% < 50; D/E 25.3%; net charge −12.8), not a folded domain; the folded core 480–932 is unchanged in the AlphaFold DB static models (pLDDT 83.9 vs 86.1 in the 473-aa model). No folded domain or conserved motif has been shown to be lost in the 857-aa bypass product; it loses 75 residues of an acidic, low-complexity spacer and reduces the amount of the long-form product. Together with the GTEx v10 sQTL (full-exon inclusion P ≈ 10⁻³⁰⁵ in muscle; bypass P ≈ 10⁻¹⁷¹) and the null total-expression eQTL, the data support re-framing the phenotype as a **dosage** axis (amount of 932/857 long-form product) rather than a "structural domain loss" axis. This is a hypothesis-level re-interpretation; the current data cannot assign the QRS effect to the long-form dosage rather than to an unmeasured linked variant.

### 4.3 The chimera trap: a haplotype-mismatch / sequence-selection risk

Any structural, biophysical or proteomic analysis that starts from "GRCh38 + 1-bp deletion" obtains N294/S296. This is **not** a sequence absent from nature — 4 of 2,494 4-C haplotypes (0.16%) carry N294/S296 (Table 10b) — but it is a **haplotype mismatch** with the dominant 4-C product: 2,490/2,494 (99.84%) of 4-C haplotypes carry S294/A296. The "chimera trap" is therefore best reframed as a **haplotype-mismatch / sequence-selection risk**, not an absolute natural non-existence claim; and no expression evidence exists for a 932-aa full-length protein from the 4 rare 4-C·N294/S296 haplotypes. For charge, pI and folding the difference is negligible, but for PTM sites it matters: N294-Q295-S296 is a 5-C-specific N-glycosylation sequon (740 and 848 are annotated; 294 is not). Thale's public pipeline (`reference/derived/SRL_932.fasta`) used N294/S296; their "N294 NQS" statement should not be transferred to the major 4-C protein (S294/A296). Future work should use UniProt Q86TD4-1 for the 4-C 932-aa product, report the full 4-site haplotype (F161/S294/A296/G346 in 57.06% of 4-C haplotypes vs other combinations), and state haplotype explicitly (4-C 932 S294/A296; 5-C 857 N294/S296; hypothetical 4-C 857 S294/A296).

### 4.4 Natural controls and their limits

- **296A** can be tested against the 5-C·N294/A296 recombinant class (241 haplotypes; 4.81% of all haplotypes; AMR 20.47% of 5-C = 12.7% of all AMR haplotypes): conditional genetic association (e.g. GTEx sQTL, Open Targets colocalisation, QRS GWAS conditioned on rs58255304) comparing 5-C·296A with 5-C·296S haplotypes. This class also provides a natural test of the SomaScan aptamer hypothesis (Robinson: p.S296A aptamer artefact; pQTL lead rs9922726).
- **294S** has no natural control: it is fixed on 4-C. Neither the frame-restoring deletion nor 857 bypass can be separated from it.
- **rs201805957** (p.Gln176Ter): 100% on 5-C; predicts NMD (PTC → last junction 1,462 nt in ENST00000572111; 1,236 nt in the 857-aa transcript); 63 homozygotes (62 SAS). It is predicted to be a natural NMD-mediated LoF of the 857-aa/486-aa long-form products (protein-level loss not directly measured), not of 932-aa, and cannot test the 294S/all dosage question; surgical QRS power in 62 SAS homozygotes is negligible.

### 4.5 What the five AF3 jobs did and did not say

Low interface confidence for SRL 932 + SERCA2a (ipTM 0.18–0.23; cross-chain PAE median 31.5 Å), SRL 857 + SERCA2a (ipTM 0.17–0.19; PAE median 31.3–31.5 Å) and SRL 473 + SERCA2a (ipTM 0.15–0.17; PAE median 30.6–31.1 Å) must be reported as **uninformative / low-confidence** rather than "no binding". Static prediction is not suited to a transient, Ca²⁺-dependent interaction, and lacks membrane, ATP/Ca²⁺ and cofactor context; the negative for all three isoforms neither supports nor excludes the SERCA2a-stabilisation mechanism. The most informative of the three runs is the 473 complex: deleting the whole 459-aa acidic IDR does not restore a confident interface (ipTM is if anything lower, 0.15–0.17; PAE median ~31 Å), so the static negative is not explained by the IDR alone — in these single-seed static predictions the folded C-terminal core does not form a fixed 1:1 SERCA2a dock (the model_4 contact is a 0.32 Å steric collision, not an interface). The AF3 `has_clash` flag is 0.0 in all 15 complex models, but this global flag does not exclude local overlaps (473 model_4 0.323 Å; 857 complex model_3 0.721 Å). In these single-seed runs the monomer core pLDDT was 86.0–86.4 (932 natural, seed 11281) and 86.5–86.8 (857 4-C, seed 11287), whereas in the co-folding complexes it was ~72–76 for 932, 857 and 473 alike (71.8–76.0; 74.7–76.3; 75.8–76.3). The 405–479 deletion shortened the disordered region (fraction_disordered 0.55 → 0.51–0.52; pTM 0.48–0.49 → 0.51–0.52). With one seed per condition (n = 1), these are descriptive observations; neither structural invariance nor the cause of the lower complex core pLDDT (sampling variation, complex-context effect, or static search behaviour) can be determined from this design. The 932 complex run used the natural 4-C sequence (S294/A296), the 857 complex run the 5-C reference sequence (N294/S296), the 473 complex run the canonical short sequence (no 294/296), and the monomers the 857 4-C (S294/A296) and 932 natural (S294/A296) sequences. The remaining prepared input (857 5-C monomer, seed 11283) is unsubmitted; if run, it should be interpreted only with the same confidence caveats.

### 4.6 Falsifiable next steps

1. Ancestry-specific conditional tests: compare 5-C·N294/A296 vs 5-C·N294/S296 for SRL exon sQTL and QRS in stratified cohorts (AMR-first) — the only natural design that isolates 296A.
2. Re-search DIA/PRM for the 288–364 tryptic peptide (7,849.99 vs 7,892.99 Da; 3+ m/z 2617.67 vs 2632.01) across haplotypes — but its 77-aa acidic nature makes this difficult.
3. Haplotype-resolved sequencing of rs201805957 homozygotes (SAS) to test the long-form-KO phenotype (if any coded QRS/ECG data become available).
4. Submit the remaining AF3 input (857 5-C monomer) or, better, targeted experiments (not in this package); a static 1:1 complex prediction is not suited to resolving the SERCA2a interaction (membrane, ATP/Ca²⁺ and full-length context are missing).
5. Reinstate the terminology: do not call "rs9924822" a neutral marker; state "rs9924822 = p.Asn294Ser" and the haplotype class.

---

## 5. Limitations and [unverified] items

- **Conservation**: phyloP100way is 100-vertebrate-based (not mammals only); the insertion is low-complexity, so the residue correspondence at 294/296 in the Gotoh alignment is uncertain (alignment-sensitive). The conclusion is "no conservation signal", not "no function".
- **PTM**: N-glycosylation sequons and phospho-motifs are sequence-based predictions; no predictor (NetPhos, NetOGlyc) or experimental data were used beyond UniProt annotation.
- **1000 Genomes**: 2,504 phased samples; r² estimation is uncertain for rare variants and small super-populations (SAS 978 haplotypes; AMR 694); the 5-C·296A class (n = 245; 241 N294/A296) is small; rs201805957 is monomorphic in EUR/AFR/AMR (LD not computable).
- **Haplotype exceptions and full-length concordance**: 4 rare 4-C·N294/S296 haplotypes exist (2 not easily explained by a simple phasing switch error); no expression evidence exists for a 932-aa full-length protein from them. The 57.06% four-site concordance uses only the four LD-core coding sites; other coding variants on 4-C haplotypes may further reduce full-length Q86TD4-1 identity.
- **Phenotype links**: we did not extract GWAS summary statistics for rs201805957 (no coded QRS/HR/AF/HCM association was computed here; GWAS Catalog and Open Targets absence only; Robinson's underpowered nulls quoted from [prior]). No causal test was possible with SAS-limited 63 homozygotes.
- **Protein data**: only published peptide lists (Li, Sarapultsev) were compared; raw spectra were not re-analysed.
- **Prior-work review scope**: Robinson's 6 documents, Thale's README/sequence audit/biophysics README/derived FASTA/ortholog table, the Sarapultsev zip and the Li PDF were read directly; the remaining hundreds of Thale files were not exhaustively read — so "they did not address X" is limited to the files read.
- **AF3**: five jobs out of six prepared (SRL 932 + SERCA2a, seed 11284; SRL 857 + SERCA2a, seed 11285; SRL 473 + SERCA2a, seed 11286; SRL 857 4-C monomer, seed 11287; SRL 932 natural monomer, seed 11281; 25 models); **single seed per condition (n = 1)** — the 5 models are not independent replicates, all ranges are descriptive, and no replicate-based uncertainty, structural-invariance or absence-of-effect claim is made; static prediction only (no ΔΔG, no affinity); the three complex jobs are low-confidence negatives and the monomer runs test fold only (no binding); no AF3 output coordinates redistributed; the remaining one input (857 5-C monomer) is unsubmitted. Sequences: 932 complex = natural 4-C (S294/A296); 857 complex = 5-C reference (N294/S296); 473 complex = canonical short isoform (ENSP00000382518 = Q86TD4-2; 932 residues 1–20 + 480–932; no 294/296); 857 monomer = hypothetical 4-C (S294/A296); 932 monomer = natural 4-C (S294/A296). The 473 model_4 contact is a steric-clash artifact (0.32 Å; 4 atom pairs < 1.0 Å) and the 857 complex model_3 contains a 0.721 Å local overlap, although the AF3 global `has_clash` flag is 0.0 in all models — the global flag does not exclude local clashes, and such contacts are not interfaces. Raw coordinates/PAE matrices are not redistributed, so external coordinate remeasurement from the package was not possible. The cause of the lower complex core pLDDT (~72–76) is undetermined (single seed).
- **Phase 1**: raw RNA-seq counts (0.39; 45 vs 3,649; 665 vs 143; 6/16%; 13/32%; 695/759; 58 heterozygotes; four studies, 140 samples) were not re-computed; the GTEx v10 sQTL only supports the direction. The primate 126-species alignment and the mouse/rabbit reading-frame equivalence were not re-performed (mouse/rabbit long-form sequences exist; alignment checked). Other rare exon frameshifts (AF ≤ 0.0002) were not re-checked individually.
- **Genome version**: `SRL` coordinates are given for GRCh38; the canonical transcript is MANE Select ENST00000399609.7. The current Ensembl gene span (4,189,369–4,242,283) differs slightly from the older range used (4,189,374–4,242,080).

---

## 6. Reproducibility and data/code availability

The package `publish/srl-281-haplotype-audit/` is the complete public record of this preprint (GitHub <https://github.com/jacobach5025-blip/srl-281-haplotype-audit>; v1.1.0 Zenodo Version DOI 10.5281/zenodo.25672992, Zenodo record <https://zenodo.org/records/25672992>; v1.0.0 Version DOI 10.5281/zenodo.25672295; Concept DOI 10.5281/zenodo.25672294, which resolves to the latest version). **v1.2.0 (2026-12-28) is a local-only correction of v1.1.0; the Zenodo record (v1.1.0) and its DOI have not been modified and no new DOI has been assigned.** Heavy raw data are **not** redistributed: `research/srl-281/data/` (11 MB) and `research/srl-281/phase2/data/` (44 MB) are the API cache and can be re-created by the fetch scripts; the five AlphaFold Server output folders (262 MB + 247 MB + ~35 MB + ~41 MB + ~185 MB) are likewise not included.

| Path | Contents |
|---|---|
| `MANUSCRIPT.md` · `MANUSCRIPT_KO.pdf` | English preprint (this file; v1.2.0) · Korean manuscript PDF (same numbers) |
| `sha256_manifest.txt` | SHA-256 manifest of all tracked package files (excluding `.git`) |
| `README.md` · `CITATION.cff` · `NOTICE.md` · `LICENSE` · `LICENSE-DATA` · `terms_of_use.md` · `.gitignore` | Package guide, citation (DOI 10.5281/zenodo.25672992), notices, MIT (code) / CC BY 4.0 (data), AF3 output terms, ignore rules |
| `figures/fig1_haplotype_missense_architecture.png` | Fig. 1 — exon variant architecture, ancestry r² heat-map, haplotype classes (300 dpi) |
| `figures/fig2_biophysics_conservation_anatomy.png` | Fig. 2 — pLDDT, sliding charge, D/E, phyloP, mouse/rabbit/chimpanzee identity (300 dpi) |
| `figures/fig3_ancestry_allelic_series.png` | Fig. 3 — ancestry distribution, rs201805957 5-C background, allelic series (300 dpi) |
| `figures/fig4_af3_srl932_serca2a_audit.png` · `fig5_…` · `fig6_…` · `fig7_af3_srl932_monomer_audit.png` · `fig8_af3_srl473_serca2a_audit.png` | Fig. 4–8 — the five completed AF3 jobs: SRL 932 + SERCA2a (seed 11284), SRL 857 + SERCA2a (seed 11285), SRL 857 4-C monomer (seed 11287), SRL 932 monomer (seed 11281), SRL 473 + SERCA2a (seed 11286) (300 dpi) |
| `scripts/phase1/` | 4 scripts: reconstruct_srl.py, verify_gnomad.py, analyze_afdb.py, make_inputs.py |
| `scripts/phase2/` | 11 Phase-2 scripts (01–10 incl. 05b) + 12_analyze_af3_serca2a.py + 13_fig4_5_af3_serca2a.py + 14_analyze_af3_monomer_857_4c.py + 15_fig6_af3_srl857_4c_monomer.py + 16_analyze_af3_monomer_932.py + 17_fig7_af3_srl932_monomer.py + 18_analyze_af3_srl473_serca2a.py + 19_fig8_af3_srl473_serca2a.py |
| `results/phase1/` | transcript_reconstruction.json, gnomad_verification.json, afdb_structure_analysis.json, SRL_isoforms.fasta, reconstruct_stdout.txt |
| `results/phase2/` | candidate_variants.json, haplotype_scan.json, haplotype_scan_table.tsv, ortholog_conservation_294_296.json, biophysics_comparison.json, rs201805957_audit.json, af3_srl932_serca2a_audit.json, af3_srl857_serca2a_audit.json, af3_serca2a_10model_comparison.json, af3_srl857_4c_monomer_audit.json, af3_srl932_monomer_audit.json, af3_srl473_serca2a_audit.json, af3_serca2a_15model_comparison.json |
| `inputs/` | 6 AF3 job-request JSONs (five executed: 932 + SERCA2a, 857 + SERCA2a, 473 + SERCA2a, 857 4-C monomer, 932 monomer; one unsubmitted: 857 5-C monomer), SRL_sequences_verified.fasta, SRL_sequence_metadata.json, README_inputs.md |
| `scripts/README.md` · `scripts/requirements.txt` | Execution order, data-directory layout, dependencies (numpy ≥ 1.24, matplotlib ≥ 3.7) |

*Table 22. Package contents (`publish/srl-281-haplotype-audit/`).*

Reproduction (in a working tree `research/srl-281/` with the API cache or network access):
```bash
cd research/srl-281
python3 scripts/reconstruct_srl.py && python3 scripts/verify_gnomad.py && python3 scripts/analyze_afdb.py && python3 scripts/make_inputs.py
cd phase2
for s in 01_fetch_exon_vep 02_fetch_ld_panel 03_candidate_variants 04_haplotype_scan \
         05_fetch_conservation 05b_fetch_core_conservation 06_orthologs_fetch \
         07_ortholog_alignment 08_biophysics_ptm 09_rs201805957_audit 10_figures; do python3 scripts/$s.py; done
# AF3 (needs the five AlphaFold Server output folders, not redistributed):
SRL_AF3_932_DIR=../af3_srl932_serca2a SRL_AF3_857_DIR=../af3_srl857_serca2a python3 scripts/phase2/12_analyze_af3_serca2a.py
SRL_AF3_932_DIR=../af3_srl932_serca2a SRL_AF3_857_DIR=../af3_srl857_serca2a python3 scripts/phase2/13_fig4_5_af3_serca2a.py
SRL_AF3_MON857_4C_DIR=../af3_srl857_4c_monomer python3 scripts/phase2/14_analyze_af3_monomer_857_4c.py
SRL_AF3_MON857_4C_DIR=../af3_srl857_4c_monomer python3 scripts/phase2/15_fig6_af3_srl857_4c_monomer.py
SRL_AF3_MON932_DIR=../af3_srl932_monomer python3 scripts/phase2/16_analyze_af3_monomer_932.py
SRL_AF3_MON932_DIR=../af3_srl932_monomer python3 scripts/phase2/17_fig7_af3_srl932_monomer.py
SRL_AF3_473_DIR=../af3_srl473_serca2a python3 scripts/phase2/18_analyze_af3_srl473_serca2a.py
SRL_AF3_473_DIR=../af3_srl473_serca2a python3 scripts/phase2/19_fig8_af3_srl473_serca2a.py
```

---

## 7. References

1. Anthropic. *Claude Conjectures — Conjecture #281: A common human frameshift may reduce and shorten the long form of the muscle protein sarcalumenin.* Version 1, 17 Dec 2026. <https://conjectures.claude.com/genome-gazing/281>
2. Robinson A. *Claude Conjectures verifications* — Catalog I (16 conjectures incl. #281); `reports/c281_auditor.md`, `c281_followup.md`, `c281_peer_reviewer.md`, `c281_remeasure_redteam.md`, `c281_librarian.md`; GitHub `andrewrobinson8-blip/claude-conjectures-verifications`. Zenodo, 18 Dec 2026. doi:10.5281/zenodo.25368024.
3. Li J. *An agentic workflow for targeted DIA analysis of predicted SRL proteoforms.* Zenodo, 19 Dec 2026. doi:10.5281/zenodo.25405588. GitHub `JayLeeCreates/Claude-Conjecture-281-SRL`.
4. Abdel Monsef AS. *SRL cardiac colocalization* (SRL splicing QTL × HCM and pulse rate; coloc.abf and SuSiE-coloc; GTEx v10). Zenodo, 20 Dec 2026. doi:10.5281/zenodo.25451443 (concept 25440720). GitHub `Drphysiologistas/SRL-cardiac-colocalization` v1.0.1.
5. Wilder J. *srl-rs58255304-allele-balance.* GitHub `jaredwilder/srl-rs58255304-allele-balance`, 19–21 Dec 2026.
6. Sarapultsev A, Hu D. *Peptide evidence for retention of sarcalumenin residues 405–479 in human muscle.* Zenodo, 22 Dec 2026. doi:10.5281/zenodo.25532710.
7. his-slowlife ("Thale"). *thale-srl-conjecture-281* v2.2.1-pre-host. GitHub `his-slowlife/thale-srl-conjecture-281`, 24–26 Dec 2026 (README, sequence_audit.md, proteoform_biophysics/README.md, reference/derived/SRL_932.fasta).
8. UniProt Consortium. Human sarcalumenin Q86TD4 (isoforms Q86TD4-1 932 aa, Q86TD4-2 473 aa, Q86TD4-3 431 aa), I3L4D6, SERCA2a P16615-2, SERCA2b P16615-1, mouse Q7TQ48-1, rabbit P13666-1. <https://www.uniprot.org> (accessed 2026-12-26/27).
9. Ensembl. Gene ENSG00000185739 (SRL); transcripts ENST00000399609.7, ENST00000572111.1, ENST00000990818; exon ENSE00002643237; REST API. <https://www.ensembl.org> (accessed 2026-12-26/27).
10. Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature* 2024;625:92–100. doi:10.1038/s41586-023-06792-8. (gnomAD v4.1.1, accessed 2026-12-26/27.)
11. McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol* 2016;17:122. doi:10.1186/s13059-016-0974-4.
12. The 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature* 2015;526:68–74. doi:10.1038/nature15393. Byrska-Bishop M, et al. *Cell* 2022;185:3426–3440. doi:10.1016/j.cell.2022.08.004.
13. Siepel A, Bejerano G, Pedersen JS, et al. Evolutionarily conserved elements in vertebrate, insect, worm, and yeast genomes. *Genome Res* 2005;15:1034–1050. doi:10.1101/gr.3715005. Pollard KS, Hubisz MJ, Rosenbloom KR, Siepel A. Detection of nonneutral substitution rates on mammalian phylogenies. *Genome Res* 2010;20:110–121. doi:10.1101/gr.097857.109. (UCSC hg38 phyloP100way / phastCons100way.)
14. Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models. *Nucleic Acids Res* 2022;50:D439–D444. doi:10.1093/nar/gkab1061. (AF-Q86TD4-1-F1 v6; AF-Q86TD4-F1 v6.)
15. Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. *Nature* 2021;596:583–589. doi:10.1038/s41586-021-03819-2.
16. Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 2024;630:493–500. doi:10.1038/s41586-024-07487-w. (AlphaFold Server, <https://alphafoldserver.com>.)
17. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 2020;369:1318–1330. doi:10.1126/science.aaz1776. GTEx Portal API v2, v10 sQTL/eQTL (accessed 2026-12-26).
18. Young WJ, et al. Genetic analyses of the electrocardiographic QT and QRS intervals (QRS duration GWAS GCST90179162). *Nat Commun* 2022. PMID 36050321. <https://www.ebi.ac.uk/gwas/studies/GCST90179162>.
19. Open Targets Platform 26.06/26.09 (variant credible sets; studyLocusId f686a54c436cd4bbfdf8ebb27908f440). <https://platform.opentargets.org>.
20. Kurki MI, et al. FinnGen (R12, R13). <https://r12.finngen.fi/variant/16-4206754-TC-T>; <https://r13.finngen.fi/variant/16-4206754-TC-T>.
21. Sakaue S, et al. BioBank Japan PheWeb (hg19 16:4256755-TC-T). <https://pheweb.jp/variant/16:4256755-TC-T>.
22. Landrum MJ, Lee JM, Benson M, et al. ClinVar. *Nucleic Acids Res* 2018;46:D1062–D1067. doi:10.1093/nar/gkx1153.
23. Sollis E, Mosaku A, Abid A, et al. The NHGRI-EBI GWAS Catalog: knowledgebase and deposition resource. *Nucleic Acids Res* 2023;51:D977–D985. doi:10.1093/nar/gkac1010.
24. Kyte J, Doolittle RF. A simple method for displaying the hydropathic character of a protein. *J Mol Biol* 1982;157:105–132. doi:10.1016/0022-2836(82)90515-0. Rice P, Longden I, Bleasby A. EMBOSS. *Trends Genet* 2000;16:276–277. doi:10.1016/S0168-9525(00)02024-2.
25. Needleman SB, Wunsch CD. A general method applicable to the search for similarities in the amino acid sequence of two proteins. *J Mol Biol* 1970;48:443–453. doi:10.1016/0022-2836(70)90057-4. Gotoh O. An improved algorithm for matching biological sequences. *J Mol Biol* 1982;162:705–708. doi:10.1016/0022-2836(82)90398-9.
26. Nagy E, Maquat LE. A rule for termination-codon position within intron-containing genes: when nonsense affects RNA abundance. *Trends Biochem Sci* 1998;23:198–199. doi:10.1016/S0968-0004(98)01208-0.
27. Shimura M, et al. (2007) and Jiao Q, et al. (2009), as cited in Conjecture #281 [1]: sarcalumenin and SERCA2a stability.
28. Suhre K, et al. / PMID 41310232, as cited in Conjecture #281 [1]; SomaScan visit 15 (ST15) −0.465 SD, p = 1.895×10⁻³², n = 1,187 (quoted from P6/P1 [prior]).
29. GWAS Catalog GCST90249653 (Fenland SomaScan, Sarcalumenin levels; peak rs9922726 p.S296A) and GCST90860250 (plasma ITGB6 pQTL, lead rs9924822), as reported in [2] and [1].

---

## Appendix. Document metadata and version history

| Field | Value |
|---|---|
| Title | Haplotype–missense architecture of the SRL (sarcalumenin) long-form exon and a chimera trap in the 932-aa sequence: an independent, honest audit of Claude Conjecture #281 |
| Author | Gilboda (@gilboda1), Ph.D. · ORCID 0009-0007-7658-6561 |
| Version | 1.2.0 (third edition — v1.2.0 local correction after the 2026-12-28 independent audit; adds Table 10b, Table 21b, corrected Table 19 and single-seed AF3 caveat) |
| **업데이트** | **2026-12-28 23:10 KST** |
| Data cutoff | 2026-12-27 09:49 KST (five AlphaFold Server jobs: SRL 932 + SERCA2a, seed 11284, received 09:03 KST; SRL 857 + SERCA2a, seed 11285, received 09:15 KST; SRL 857 4-C monomer, seed 11287, received 09:24 KST; SRL 932 monomer, seed 11281, received 09:37 KST; SRL 473 + SERCA2a, seed 11286, received 09:49 KST; 25 models); all other data 2026-12-26/27 KST; 2026-12-28 KST independent-audit corrections (no new primary data) |
| Licence | Code MIT · manuscript/tables/figures CC BY 4.0 · AF3 Server output subject to AlphaFold Server Output Terms of Use (`terms_of_use.md`) |
| DOI | [10.5281/zenodo.25672992](https://doi.org/10.5281/zenodo.25672992) (v1.1.0 Version DOI) · v1.0.0 Version DOI [10.5281/zenodo.25672295](https://doi.org/10.5281/zenodo.25672295) · Concept DOI [10.5281/zenodo.25672294](https://doi.org/10.5281/zenodo.25672294) (resolves to the latest version, v1.1.0) · Zenodo record <https://zenodo.org/records/25672992> |
| Repository | <https://github.com/jacobach5025-blip/srl-281-haplotype-audit> |
| Document status | computational preprint, not peer reviewed; no wet-lab data |

| Version | Date · update | Content | Author |
|---|---|---|---|
| **v1.2.0** | 2026-12-28 · **업데이트: 2026-12-28 23:10 KST** | Third edition — local-only correction after the 2026-12-28 independent mathematical/statistical audit of v1.1.0 (no GitHub push, no Release/tag/Zenodo edit). **① Chimera claim retracted**: joint 2×4 table added (Table 10b; 4-C: S294/A296 2,490, N294/S296 4; 5-C: S294/A296 4, N294/S296 2,268, N294/A296 241, S294/S296 1); 4 rare 4-C·N294/S296 haplotypes (2 not easily explained by a simple switch error); no expression evidence for a 932-aa protein from them; "chimera trap" reframed as haplotype-mismatch / sequence-selection risk. **② Full-length concordance**: rs9932378-C = Gly346 (not Arg346), rs868302-A = Phe161 (not Leu161); 2-site S294/A296 99.84% (2,490/2,494) vs 4-site F161/S294/A296/G346 **57.06% (1,423/2,494)** upper bound. **③ Table/denominator/NMD fixes**: 245 vs 241 separated (245/2,514 = 9.75%; 245/5,008 = 4.89%; 241/5,008 = 4.81%; AMR 296A within 5-C = 20.47%); AFR other 0.2→0.4%; sub-branch concordance 100% (1,557/1,557) and 99.57% (933/937); core conservation 89.2–100%; 857 NMD distance 1,236 nt (486 transcript 1,462 nt); complete-knockout and functional-causality wording softened. **④ Table 19 (seed 11287)**: 7 confirmed value fixes (m0 signal 40.6→46.7; m1 signal 43.6→40.6, overall 57.0→56.7; m2 signal 45.7→46.0, overall 56.9→56.8; m3 overall 56.8→57.0; m4 signal 40.9→45.8); single-seed (n = 1/condition) caveat added at top of §3.9 and in Tables 18–20 captions; "core structure invariant", "two monomers identical", "search noise" claims retracted/softened; has_clash = 0.0 clarified as AF3 global flag (local overlaps 473 m4 0.323 Å, 857 m3 0.721 Å). **⑤ Figures/scripts**: Fig. 1A variant counts (33/17/2/1), Fig. 1B AFR included in 5-C range (22–67%), Fig. 3D complete-KO wording removed, Fig. 6 search-noise wording removed, Fig. 7 core-invariance wording removed; scripts 10, 12–19 updated so rebuilds do not revert fixes; `sha256_manifest.txt` added; metadata/PDF refreshed. Tables 1–22 incl. 10b, 18b–18c, 21b; Figures 1–8; References 1–29. | Gilboda (@gilboda1), Ph.D. |
| **v1.1.0** | 2026-12-27 · **업데이트: 2026-12-27 11:14 KST** | Second edition. Adds the **fifth completed AF3 job: SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932) + SERCA2a (seed 11286, 5 models)** — ipTM **0.15–0.17**, pTM 0.50–0.52, cross-chain PAE median 30.6–31.1 Å (min 27.1–28.9 Å), core 21–473 pLDDT 75.8–76.3, signal 1–20 29.0–31.9, SERCA2a 82.6–84.4; model_4 is a steric-clash artifact (0.32 Å; 4 atom pairs <1.0 Å; `has_clash` flag 0.0 in 5/5); core–SERCA2a min distance 1.90–2.59 Å (m0–m3). **Cumulative 5 jobs / 25 models** (3 SERCA2a complexes = 15 models; 2 monomers = 10 models); the 857 5-C monomer input remains unsubmitted. Honest reading: removing the whole 459-aa acidic IDR does not restore a confident static 1:1 interface (ipTM 0.15–0.17, lower than 932 0.18–0.23 / 857 0.17–0.19), so the static negative is not explained by the IDR alone — static prediction limit (no membrane, ATP/Ca²⁺, cofactors, full-length charge), not evidence of no binding. New: §3.9 fifth-job text, Tables 18b–18c, Figure 8, analysis/figure scripts 18–19, results `af3_srl473_serca2a_audit.json` + `af3_serca2a_15model_comparison.json`; all v1.0.0 numbers unchanged; v1.1.0 Version DOI 10.5281/zenodo.25672992 and v1.0.0 Version DOI 10.5281/zenodo.25672295 / Concept DOI 10.5281/zenodo.25672294 retained; metadata date refreshed throughout. | Gilboda (@gilboda1), Ph.D. |
| **v1.0.0** | 2026-12-27 · **업데이트: 2026-12-27 10:05 KST** | First edition. Phase-1 reproduction (transcripts, gnomAD, AFDB anatomy, conservation, cardiovascular genetics summary); Phase-2 haplotype–missense architecture (757 → 53 → 7; 1000G phased 2,504 samples / 5,008 haplotypes; 4-C 99.84% 294S/296A; 5-C·296A 9.75% recombinant class); natural vs chimera biophysics/tryptic/MS/PTM; conservation self-falsification (phyloP percentile 6.7/3.1; 29-species 3/29 and 6/29); rs201805957 audit; Thale chimera demonstration; H1–H7 verdicts; Phase-1 corrigenda; **four completed AF3 jobs (20 models): SRL 932 Q86TD4-1 + SERCA2a (seed 11284, 5 models), SRL 857 ENSP00000660635 + SERCA2a (seed 11285, 5 models) — both low-confidence negatives — SRL 857 4-C monomer (seed 11287, 5 models; core 86.5–86.8, IDR 22.0–22.4) and SRL 932 natural 4-C monomer (seed 11281, 5 models; core 86.0–86.4, IDR 22.9–23.3, deleted loop 24.5–25.2)** (Tables 1–22, Figures 1–7, References 1–29). | Gilboda (@gilboda1), Ph.D. |

**Document last updated: 2026-12-28 23:10 KST (v1.2.0).** This v1.2.0 local revision corrects v1.1.0 after an independent mathematical/statistical audit (2026-12-28, KST); no new primary data were added. All numbers remain limited to public data responses of 2026-12-26/27 (KST) and the five AlphaFold Server jobs received 2026-12-27 09:03 KST (SRL 932 + SERCA2a), 09:15 KST (SRL 857 + SERCA2a), 09:24 KST (SRL 857 4-C monomer), 09:37 KST (SRL 932 monomer) and 09:49 KST (SRL 473 + SERCA2a); this is a pre-experiment computational preprint. The archived DOI is 10.5281/zenodo.25672992 (v1.1.0 Version DOI; v1.0.0 Version DOI 10.5281/zenodo.25672295; Concept DOI 10.5281/zenodo.25672294; Zenodo record https://zenodo.org/records/25672992; unchanged by the local v1.2.0 revision) and the public repository is https://github.com/jacobach5025-blip/srl-281-haplotype-audit.
