# NOTICE — attribution, AF3 terms, prior-work respect and licence scope

**Version 1.2.0 · 업데이트: 2026-12-28 23:10 KST**

> **Status note (2026-12-28 23:10 KST; v1.2.0).** This preprint package is published on GitHub (<https://github.com/jacobach5025-blip/srl-281-haplotype-audit>) and archived on Zenodo ([Version DOI 10.5281/zenodo.25672992](https://doi.org/10.5281/zenodo.25672992), v1.1.0; v1.0.0 Version DOI 10.5281/zenodo.25672295; Concept DOI 10.5281/zenodo.25672294 — resolves to the latest version, v1.1.0; <https://zenodo.org/records/25672992>). Five of the six prepared AlphaFold Server inputs were executed by the author — (i) `af3_srl932_serca2a_complex.json` (SRL 932 Q86TD4-1, S294/A296 + SERCA2a P16615-2; seed 11284; 5 models; received 2026-12-27 09:03 KST), (ii) `af3_srl857_serca2a_complex.json` (SRL 857 ENSP00000660635, N294/S296 + SERCA2a P16615-2; seed 11285; 5 models; received 2026-12-27 09:15 KST), (iii) `af3_srl857_4Chap_monomer.json` (SRL 857 4-C haplotype, S294/A296, monomer; seed 11287; 5 models; received 2026-12-27 09:24 KST), (iv) `af3_srl932_monomer.json` (SRL 932 natural 4-C Q86TD4-1, S294/A296, monomer; seed 11281; 5 models; received 2026-12-27 09:37 KST), and (v) `af3_srl473_serca2a_complex.json` (SRL 473 canonical short isoform ENSP00000382518 = Q86TD4-2 + SERCA2a P16615-2; seed 11286; 5 models; received 2026-12-27 09:49 KST) — 25 models in total. The remaining one input (857 5-C monomer) is unsubmitted.

> **v1.2.0 local correction note (2026-12-28).** v1.2.0 is a local-only correction of v1.1.0 after an independent mathematical/statistical audit (no GitHub push, no Release/tag/Zenodo edit; the archived v1.1.0 DOI remains 10.5281/zenodo.25672992). Key corrections: joint 2×4 haplotype table (4 rare 4-C·N294/S296 haplotypes exist; "chimera trap" reframed as a haplotype-mismatch / sequence-selection risk), 4-site Q86TD4-1 concordance upper bound 57.06% (1,423/2,494), 857-transcript NMD distance 1,236 nt, Table 19 values corrected, and a single-seed (n = 1 per condition) caveat for all AF3 statistics; has_clash = 0.0 is AF3's global flag and does not exclude local overlaps (473 m4 0.323 Å; 857 m3 0.721 Å).

## 1. Scope

This package is the public record of a computational preprint prepared on 2026-12-27 (KST) that independently audits Claude Conjecture #281 (SRL / sarcalumenin, 16p13.3; `rs58255304`) after the first working report (Phase 1) and the deep-dissection phase (Phase 2). It contains no new wet-lab data and has not been peer reviewed.

## 2. AI collaboration notice

The analysis scripts, figures, manuscript text and this notice were prepared by Gilboda (@gilboda1), Ph.D., working with an AI research assistant (Claude-based agent, Anthropic) in the Gilboda one-person laboratory as a computational and editorial aid. All quantitative statements are traceable to the scripts in `scripts/` and the JSON/TSV files in `results/` and can be recomputed from public data. The author is responsible for all scientific claims, interpretations and errors. AI tools were not authors and are not listed as such.

## 3. Prior independent work — respect and citation

Conjecture #281 attracted at least six independent groups within nine days. Their work is prior to this package and is cited throughout; this package does not claim a "first audit". We explicitly acknowledge:

- **Andrew Robinson** — Zenodo `10.5281/zenodo.25368024` (Catalog I; GitHub `andrewrobinson8-blip/claude-conjectures-verifications`, 2026-12-18): re-measured GRCh38/UniProt/gnomAD/GTEx/Open Targets audit; reported the 930/932 match to Q86TD4-1 with p.N294S/p.S296A; corrected the UniProt frameshift-flag interpretation; noted that rs201805957 cannot be bypassed; proposed the SomaScan p.S296A aptamer artefact.
- **Jiayi Li** — Zenodo `10.5281/zenodo.25405588` (GitHub `JayLeeCreates/Claude-Conjecture-281-SRL`, 2026-12-19): targeted DIA of predicted SRL proteoforms; peptides P1–P5.
- **Ahmed Shaban Abdel Monsef** — Zenodo `10.5281/zenodo.25451443` (GitHub `Drphysiologistas/SRL-cardiac-colocalization` v1.0.1, 2026-12-20): SRL splicing QTL × HCM / pulse-rate colocalisation.
- **Jared Wilder** — GitHub `jaredwilder/srl-rs58255304-allele-balance` (2026-12-19–21): RNA allele-balance analysis.
- **Alexey Sarapultsev & Desheng Hu** — Zenodo `10.5281/zenodo.25532710` (2026-12-22): peptide evidence for retention of residues 405–479; natural Q86TD4-1 sequence model.
- **his-slowlife ("Thale")** — GitHub `his-slowlife/thale-srl-conjecture-281` v2.2.1-pre-host (2026-12-24–26): experimental protocol, gnomAD re-counts, AF3 protocol, conservation table. Note: their derived `reference/derived/SRL_932.fasta` uses the GRCh38-deletion-only sequence (N294/S296), as shown in `MANUSCRIPT.md` §3.7 — a haplotype mismatch relative to the dominant 4-C product (99.84% S294/A296; 4 rare 4-C·N294/S296 haplotypes exist, 4/2,494); their charge/pI conclusions are unaffected, and one N-glycosylation sequon is sequence-specific.
- **Anthropic** — *Claude Conjectures — Conjecture #281*, Version 1, 17 Dec 2026, <https://conjectures.claude.com/genome-gazing/281>.

Prior-team files were read for comparison only; their content remains under their authors' terms, and nothing from them is relicensed here.

## 4. AlphaFold terms and AF3 status

- **AlphaFold Server output (five completed jobs: `SRL_932_Q86TD4_1__SERCA2a`, seed 11284, 5 models; `SRL_857_ENSP00000660635__SERCA2a`, seed 11285, 5 models; `SRL_857_4C_haplotype`, seed 11287, 5 models; `SRL_932_Q86TD4_1`, seed 11281, 5 models; `SRL_473_canonical__SERCA2a`, seed 11286, 5 models).** The summary confidence metrics (ipTM/pTM, chain pTM, chain-pair ipTM, chain-pair PAE minimum, fraction_disordered), PAE-derived statistics, pLDDT values and distances reported in `MANUSCRIPT.md` §3.9, `results/phase2/af3_srl932_serca2a_audit.json`, `af3_srl857_serca2a_audit.json`, `af3_serca2a_10model_comparison.json`, `af3_srl857_4c_monomer_audit.json`, `af3_srl932_monomer_audit.json`, `af3_srl473_serca2a_audit.json`, `af3_serca2a_15model_comparison.json` and `figures/fig4_…` – `fig8_af3_srl473_serca2a_audit.png` are derived from AlphaFold Server output and remain subject to the **AlphaFold Server Output Terms of Use** (`terms_of_use.md`; <https://alphafoldserver.com/output-terms>). Our use is non-commercial academic research with open publication; no commercial use, no automated ligand-docking, no model training. **No AF3 output coordinates (CIF), full_data JSON, PAE matrices or MSAs are redistributed**; the five output folders (262 MB + 247 MB + ~35 MB + ~41 MB + ~185 MB) are not included. AF3 reports neither ΔΔG nor binding affinity; all three complex results are **uninformative / low-confidence negatives** for a static 1:1 interface and not evidence that SRL never binds SERCA2a — the 473 complex, with the whole 459-aa acidic IDR removed, still gives ipTM 0.15–0.17 (if anything lower than 932 0.18–0.23 or 857 0.17–0.19), and its model_4 contact is a steric-clash artifact (0.32 Å; 4 atom pairs <1.0 Å; `has_clash` flag 0.0 in 5/5); the monomer runs test fold only (857 4-C core 405–857 pLDDT 86.5–86.8, IDR 22.0–22.4; 932 natural core 480–932 86.0–86.4, IDR 22.9–23.3, deleted loop 405–479 24.5–25.2) and are not binding tests. **Single seed per condition (n = 1):** the 5 models are not independent replicates and all ranges are descriptive; the 473 model_4 0.323 Å and 857 complex model_3 0.721 Å local overlaps coexist with the global has_clash flag 0.0. Note the sequence difference: the 932 complex job used the natural 4-C sequence (S294/A296), the 857 complex job the 5-C reference sequence (N294/S296), the 473 complex job the canonical short isoform sequence (ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932; no 294/296), the 857 monomer job the hypothetical 4-C 857 sequence (S294/A296), and the 932 monomer job the natural 4-C 932 sequence (S294/A296).
- **AlphaFold Server inputs.** The six job-request JSONs in `inputs/` are prepared inputs; five were executed (932 + SERCA2a, 857 + SERCA2a, 473 + SERCA2a, 857 4-C monomer, 932 monomer) and one is **unsubmitted** (857 5-C monomer) (see `inputs/README_inputs.md`). Submitting it requires the user to comply with the AlphaFold Server Output Terms of Use.
- **AlphaFold DB (v6).** The pLDDT/PAE/secondary-structure analysis of AF-Q86TD4-1-F1 (932 aa) and AF-Q86TD4-F1 (473 aa) uses models from the AlphaFold Protein Structure Database (EMBL-EBI/DeepMind; CC BY 4.0), downloaded on 2026-12-27; the coordinate files are not redistributed.

## 5. Licences

- **Code** (`scripts/`): MIT Licence — `LICENSE`.
- **Manuscript, derived results, figures and AF3 input JSONs** (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`, `figures/`, `inputs/`): Creative Commons Attribution 4.0 International — `LICENSE-DATA`, except that AlphaFold Server output (and derivatives thereof) remains subject to the AlphaFold Server Output Terms of Use (§4).
- **Source data** remain subject to their providers' terms. No individual-level human data are redistributed.

## 6. Public data sources and attribution (accessed 2026-12-26/27 KST)

| Source | Use | Link |
|---|---|---|
| Anthropic Claude Conjectures | Conjecture #281 (Version 1, 17 Dec 2026) | https://conjectures.claude.com/genome-gazing/281 |
| Ensembl REST | gene/transcript lookup, overlap/region (757 variants), VEP, variation with genotypes (1000G Phase 3), LD, sequence | https://rest.ensembl.org |
| gnomAD v4.1.1 GraphQL | `rs58255304`, `rs201805957`, gene constraint | https://gnomad.broadinstitute.org |
| UniProt KB | Q86TD4 (isoforms 1–3), I3L4D6, P16615 (SERCA2a/b), mouse Q7TQ48, rabbit P13666, 29 mammal long forms | https://www.uniprot.org |
| UCSC hg38 conservation tracks | phyloP100way, phastCons100way | https://genome.ucsc.edu |
| AlphaFold Protein Structure Database v6 | AF-Q86TD4-1-F1 (932 aa), AF-Q86TD4-F1 (473 aa) | https://alphafold.ebi.ac.uk |
| AlphaFold Server | five completed jobs: SRL 932 + SERCA2a (seed 11284, 09:03 KST), SRL 857 + SERCA2a (seed 11285, 09:15 KST), SRL 857 4-C monomer (seed 11287, 09:24 KST), SRL 932 monomer (seed 11281, 09:37 KST), SRL 473 canonical + SERCA2a (seed 11286, 09:49 KST), 5 models each | https://alphafoldserver.com |
| NCBI E-utilities / ClinVar | Gene 6345; variant and gene queries | https://www.ncbi.nlm.nih.gov/clinvar |
| GWAS Catalog v2 | rs58255304, rs9924822, rs9922726, rs201805957 | https://www.ebi.ac.uk/gwas |
| Open Targets | variant credible sets / colocalisation (26.06/26.09; v4) | https://platform.opentargets.org |
| GTEx v10 / eQTL Catalogue | sQTL/eQTL (Phase 1 summary only) | https://gtexportal.org |
| FinnGen R12/R13 · BioBank Japan PheWeb | cardiac association lookups (Phase 1) | https://r12.finngen.fi · https://pheweb.jp |
| Prior-team public files | Robinson reports; Thale README/sequence audit/biophysics README/FASTA/ortholog table; Sarapultsev zip; Li PDF | See §3 and `MANUSCRIPT.md` Table 1, Table 16 |

## 7. Analytical caveats (summary)

- Conservation uses phyloP100way (100 vertebrates); the insertion is low-complexity and alignment-sensitive — "no conservation signal", not "no function".
- N-glycosylation sequons and phosphorylation motifs are sequence-based predictions; no experimental evidence exists for the 294 NQS sequon.
- 1000 Genomes Phase 3: 2,504 samples; small super-populations (SAS, AMR) and the 5-C·296A class (n = 245; 241 N294/A296) give uncertain r². Four rare 4-C·N294/S296 haplotypes exist (2 not easily explained by a simple phasing switch error); no expression evidence exists for a 932-aa protein from them.
- rs201805957: no coded QRS/ECG association was computed; prior public GWAS nulls are quoted from Robinson.
- Five AF3 jobs (out of six prepared; 25 models: 932 + SERCA2a, 857 + SERCA2a and 473 + SERCA2a complexes; 857 4-C and 932 monomers): **single seed per condition (n = 1)**, static, no ΔΔG, no affinity; the three complexes are low-confidence negatives; the monomers test fold only (cores 86.0–86.4 and 86.5–86.8; descriptive, no structural-invariance claim). 473 model_4 contains a 0.323 Å steric overlap and 857 complex model_3 a 0.721 Å local overlap although the AF3 global `has_clash` flag is 0.0 — not interfaces. One input unsubmitted (857 5-C monomer).
- This is a computational preprint, not medical advice, and has not been peer reviewed. DOI: [10.5281/zenodo.25672992](https://doi.org/10.5281/zenodo.25672992) (v1.1.0 Version DOI; v1.0.0 Version DOI [10.5281/zenodo.25672295](https://doi.org/10.5281/zenodo.25672295); Concept DOI [10.5281/zenodo.25672294](https://doi.org/10.5281/zenodo.25672294), which resolves to the latest version).

## 8. Contact / citation

Use `CITATION.cff` and the BibTeX entry in `README.md`. Author ORCID: `0009-0007-7658-6561` (<https://orcid.org/0009-0007-7658-6561>). Version 1.2.0, **업데이트: 2026-12-28 23:10 KST** (v1.2.0 local-only correction; archived v1.1.0). Version DOI: **10.5281/zenodo.25672992** (v1.1.0 archived · v1.0.0 Version DOI: **10.5281/zenodo.25672295** · Concept DOI: **10.5281/zenodo.25672294** (resolves to the latest version, v1.1.0) · Zenodo record: <https://zenodo.org/records/25672992> · GitHub: <https://github.com/jacobach5025-blip/srl-281-haplotype-audit>.
