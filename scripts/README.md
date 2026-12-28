# scripts/ — execution notes

**업데이트: 2026-12-28 23:10 KST (v1.2.0)**

All scripts are copies of the working scripts used for the local #281 research tree (v1.2.0 updated scripts 09, 10 and 12–19 so that rebuilds carry the corrected numbers and do not reintroduce retracted interpretations)
(`research/srl-281/`). They expect the original directory layout, where the working directory
`research/srl-281/` has a sibling `data/` API cache and a `phase2/` subdirectory with its own
`data/` and `results/` directories. The raw API cache is **not** part of this package; each
`*_fetch_*.py` script re-creates its own cache file from the public API when the file is absent.

```
research/srl-281/
├── data/                       (API cache; not redistributed, ~11 MB)
├── inputs/                     (this package: inputs/)
├── results/                    (this package: results/phase1/)
├── scripts/                    (this package: scripts/phase1/)
└── phase2/
    ├── data/                   (API cache; not redistributed, ~44 MB)
    ├── results/                (this package: results/phase2/)
    ├── figures/                (this package: figures/fig1–3)
    └── scripts/                (this package: scripts/phase2/)
```

## Phase 1 (`phase1/`)

| Order | Script | Reads | Writes (package: `results/phase1/`) |
|---|---|---|---|
| 1 | `reconstruct_srl.py` | `data/ensembl_region_16_4189369_4242283_plus.txt`, `data/ensembl_ENST00000572111_cdna.txt`, `data/uniprot_Q86TD4-1.fasta` | `transcript_reconstruction.json`, `SRL_isoforms.fasta` |
| 2 | `verify_gnomad.py` | `data/gnomad_variant1.json`, `data/gnomad_rs201805957.json` | `gnomad_verification.json` |
| 3 | `analyze_afdb.py` | `data/AF-Q86TD4-1-F1-model_v6.pdb`, `...confidence_v6.json`, `...model_v6.cif`, `AF-Q86TD4-F1-model_v6.pdb`, `...pae_v6.json` | `afdb_structure_analysis.json` |
| 4 | `make_inputs.py` | `results/*`, `data/uniprot_*.fasta` | `inputs/SRL_sequences_verified.fasta`, `inputs/SRL_sequence_metadata.json`, `inputs/af3_*.json` (6) |

## Phase 2 (`phase2/`)

Run in this order (all use `phase2/data/` as cache and `phase2/results/` for output):

| Order | Script | Notes |
|---|---|---|
| 01 | `01_fetch_exon_vep.py` | Ensembl overlap/region (757 variants) + VEP POST + exon reference sequence |
| 02 | `02_fetch_ld_panel.py` | Ensembl LD for rs58255304 in 6 super-populations + 1000G panel table |
| 03 | `03_candidate_variants.py` | 53 common coding variants; fetch phased genotypes (Ensembl `/variation?genotypes=1`) |
| 04 | `04_haplotype_scan.py` | 1000G phased r²/D′, 4-C vs 5-C partition, haplotype classes → `haplotype_scan.json/.tsv` |
| 05 | `05_fetch_conservation.py` | UCSC phyloP100way/phastCons100way for the long-form exon |
| 05b | `05b_fetch_core_conservation.py` | UCSC conservation for the canonical (core) exons |
| 06 | `06_orthologs_fetch.py` | 30 mammal long-form UniProt sequences |
| 07 | `07_ortholog_alignment.py` | Gotoh alignment of 29 orthologues → `ortholog_conservation_294_296.json` |
| 08 | `08_biophysics_ptm.py` | biophysics, tryptic peptides, mass/mz, sequons, motif scan, phyloP codon map → `biophysics_comparison.json` |
| 09 | `09_rs201805957_audit.py` | gnomAD v4, 1000G background, NMD, ClinVar/GWAS Catalog/Open Targets, constraint → `rs201805957_audit.json` |
| 10 | `10_figures.py` | Fig. 1–3 (300 dpi) |
| 12 | `12_analyze_af3_serca2a.py` | **AF3 audit** for the two completed SERCA2a complex jobs (SRL 932 + SERCA2a, seed 11284; SRL 857 + SERCA2a, seed 11285; 10 models). Needs the two AlphaFold Server output folders (not redistributed): set `SRL_AF3_932_DIR` and `SRL_AF3_857_DIR`. Writes `results/phase2/af3_srl932_serca2a_audit.json`, `af3_srl857_serca2a_audit.json`, `af3_serca2a_10model_comparison.json` (override directory with `SRL_AF3_OUT_DIR`). |
| 13 | `13_fig4_5_af3_serca2a.py` | Fig. 4 (SRL 932 + SERCA2a) and Fig. 5 (SRL 857 + SERCA2a), 300 dpi, from the audit JSONs + AF3 output folders (`SRL_AF3_932_DIR` / `SRL_AF3_857_DIR`; overrides `SRL_AF3_RES_DIR`, `SRL_AF3_FIG_DIR`). |
| 14 | `14_analyze_af3_monomer_857_4c.py` | **AF3 audit** for the completed SRL 857 4-C haplotype monomer job (seed 11287; 5 models). Needs the output folder (`SRL_AF3_MON857_4C_DIR`). Writes `results/phase2/af3_srl857_4c_monomer_audit.json` (override `SRL_AF3_OUT_DIR`). |
| 15 | `15_fig6_af3_srl857_4c_monomer.py` | Fig. 6 (SRL 857 4-C monomer), 300 dpi, from the audit JSON + output folder (`SRL_AF3_MON857_4C_DIR`; overrides `SRL_AF3_RES_DIR`, `SRL_AF3_FIG_DIR`). |
| 16 | `16_analyze_af3_monomer_932.py` | **AF3 audit** for the completed SRL 932 natural monomer job (seed 11281; 5 models). Needs the output folder (`SRL_AF3_MON932_DIR`). Writes `results/phase2/af3_srl932_monomer_audit.json` (override `SRL_AF3_OUT_DIR`). |
| 17 | `17_fig7_af3_srl932_monomer.py` | Fig. 7 (SRL 932 monomer vs 857 4-C monomer), 300 dpi (`SRL_AF3_MON932_DIR`; overrides `SRL_AF3_RES_DIR`, `SRL_AF3_FIG_DIR`). |
| 18 | `18_analyze_af3_srl473_serca2a.py` | **AF3 audit** for the completed SRL 473 canonical short isoform + SERCA2a job (job `SRL_473_canonical__SERCA2a`, seed 11286; 5 models; received 2026-12-27 09:49 KST). Needs the output folder (`SRL_AF3_473_DIR`). Writes `results/phase2/af3_srl473_serca2a_audit.json` and `af3_serca2a_15model_comparison.json` (932 + 857 + 473 complexes; override `SRL_AF3_OUT_DIR`). Also checks the job_request.json sequence/seed and computes a direct steric-clash check (atom pairs <1.0/1.5/2.0/2.5 Å; model_4 = 0.32 Å). |
| 19 | `19_fig8_af3_srl473_serca2a.py` | Fig. 8 (SRL 473 canonical + SERCA2a), 300 dpi (`SRL_AF3_473_DIR`; overrides `SRL_AF3_RES_DIR`, `SRL_AF3_FIG_DIR`). |

`12_…`–`19_…` are the only scripts that need the AF3 output folders. They search the env vars, then
`<package>/../../research/srl-281/af3_srl932_serca2a` (or `…af3_srl857_serca2a`, `…af3_srl857_4c_monomer`, `…af3_srl932_monomer`, `…af3_srl473_serca2a`), then
`<package>/../research/srl-281/…`, then `<package>/af3_srl932_serca2a`. `SRL281_RESEARCH` can point at a research tree explicitly.

## Environment

Python 3.9+; `numpy>=1.24`, `matplotlib>=3.7` (`requirements.txt`). The Korean PDF is built outside the
package by `reports/source/srl281_build_pdf.py` (reportlab, Noto Sans/Serif KR fonts).

## AF3 status (2026-12-28 23:10 KST; v1.2.0)

- **Completed (5/6; 25 models):**
  - `inputs/af3_srl932_serca2a_complex.json` → job `SRL_932_Q86TD4_1__SERCA2a`, seed 11284, 1,929 residues (SRL 932 = natural 4-C Q86TD4-1, S294/A296), 5 models, received 2026-12-27 09:03 KST. ipTM 0.18–0.23; cross-chain PAE median 31.5 Å (min 18.6–29.2 Å); IDR(21–479) pLDDT 24.4–26.0; deleted 405–479 23.3–24.0; core(480–932) 71.8–76.0; 294/296 0/5 contact ≤4.5 Å.
  - `inputs/af3_srl857_serca2a_complex.json` → job `SRL_857_ENSP00000660635__SERCA2a`, seed 11285, 1,854 residues (SRL 857 = 5-C reference ENSP00000660635, N294/S296), 5 models, received 2026-12-27 09:15 KST. ipTM 0.17–0.19; cross-chain PAE median 31.3–31.5 Å (min 24.2–26.7 Å); IDR(21–404) pLDDT 23.5–25.7; core(405–857) 74.7–76.3; 294/296 0/5 contact ≤4.5 Å (294 10.36–60.54 Å, 296 9.42–55.82 Å; IDR min 0.72 Å in m3 — disordered-tail proximity / collision-like artifact).
  - `inputs/af3_srl857_4Chap_monomer.json` → job `SRL_857_4C_haplotype`, seed 11287, 857 residues (SRL 857 4-C haplotype, S294/A296, monomer), 5 models, received 2026-12-27 09:24 KST. pTM 0.51–0.52; fraction_disordered 0.51–0.52; has_clash 0; core(405–857) mean CA pLDDT 86.5–86.8; IDR(21–404) 22.0–22.4; 294(S) 17.9–20.7; 296(A) 20.4–22.2.
  - `inputs/af3_srl932_monomer.json` → job `SRL_932_Q86TD4_1`, seed 11281, 932 residues (SRL 932 natural 4-C Q86TD4-1, S294/A296, monomer), 5 models, received 2026-12-27 09:37 KST. pTM 0.48–0.49 (m0 0.49, m1–m4 0.48); fraction_disordered 0.55 (5/5); has_clash 0; core(480–932) mean CA pLDDT 86.0–86.4; IDR(21–479) 22.9–23.3; deleted loop(405–479) 24.5–25.2; 294(S) 18.5–19.5; 296(A) 19.8–21.6.
  - `inputs/af3_srl473_serca2a_complex.json` → job `SRL_473_canonical__SERCA2a`, seed 11286, 1,470 residues (SRL 473 canonical short isoform ENSP00000382518 = Q86TD4-2 = 932 residues 1–20 + 480–932, no long-form IDR + SERCA2a P16615-2), 5 models, received 2026-12-27 09:49 KST. ipTM 0.15–0.17; pTM 0.50–0.52; chain pTM SRL 0.62–0.65 / SERCA2a 0.62–0.66; cross-chain PAE median 30.6–31.1 Å (min 27.1–28.9 Å); core(21–473) mean CA pLDDT 75.8–76.3; signal(1–20) 29.0–31.9; SERCA2a 82.6–84.4; core–SERCA2a min distance 1.90–2.59 Å (m0–m3); model_4 = steric-clash artifact (0.32 Å, 4 atom pairs <1.0 Å, has_clash flag 0.0 in 5/5).
  - **All three complexes: uninformative / low-confidence negative for a static 1:1 interface — not evidence that SRL never binds SERCA2a.** Removing the whole 459-aa acidic IDR (473) does not restore a confident interface (ipTM 0.15–0.17, if anything lower than 932 0.18–0.23 / 857 0.17–0.19). Static monomer comparison (single seed per condition, n = 1; descriptive only): core pLDDT 86.0–86.4 vs 86.5–86.8; the 405–479 deletion reduces disordered length (fraction_disordered 0.55 → 0.51–0.52); no structural-invariance claim is made. `has_clash` 0.0 is AF3's global clash flag (local overlaps: 473 m4 0.323 Å; 857 m3 0.721 Å).
- **Unsubmitted (1):** `af3_srl857_monomer.json` (5-C reference).
