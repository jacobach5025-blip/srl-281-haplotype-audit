#!/usr/bin/env python3
"""Build verified SRL sequence files and AlphaFold 3 (AlphaFold Server) JSON inputs.

All sequences are derived/verified from public sources:
 - GRCh38 + Ensembl exon boundaries (data/ensembl_region_16_4189369_4242283_plus.txt, lookup JSONs)
 - UniProt Q86TD4 isoforms (Q86TD4-1 932 aa, Q86TD4-2 473 aa, Q86TD4-3 431 aa)
 - Ensembl translations ENST00000990818 (857 aa), ENST00000572111 (486 aa), ENST00000399609 (473 aa)
 - 1000 Genomes phase 3 genotypes (Ensembl variation ?genotypes=1) for haplotype phasing of rs9924822 / rs9922726
 - UniProt P16615-2 = human SERCA2a (ATP2A2 isoform 2, 997 aa), P16615-1 = SERCA2b (1042 aa)
No AF3 job has been submitted by this script.
"""
import json, os, hashlib

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(B, "data")
IN = os.path.join(B, "inputs")
os.makedirs(IN, exist_ok=True)

def fa(p): return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()

rec = json.load(open(os.path.join(B, "results", "transcript_reconstruction.json")))
iso = open(os.path.join(B, "results", "SRL_isoforms.fasta")).read().split(">")[1:]
seq_by_name = {}
for block in iso:
    lines = block.strip().split("\n")
    seq_by_name[lines[0]] = "".join(lines[1:])

prot_del_refsnps = seq_by_name["SRL_long_932aa_del_allele_GRCh38"]   # GRCh38 deletion allele only: N294/S296 (chimeric haplotype)
u932 = fa(os.path.join(D, "uniprot_Q86TD4-1.fasta"))                  # Q86TD4-1: S294/A296 (natural 4C haplotype)
s857 = seq_by_name["SRL_longform_857aa_splice_bypass_ENSP00000660635"]  # ENSP00000660635: N294/S296 (natural 5C haplotype bypass)
s473 = seq_by_name["SRL_canonical_short_473aa_ENSP00000382518"]
s486 = seq_by_name["SRL_ref_frameshift_486aa_ENSP00000461179_NMD"]    # N294/S296, 486 aa
s431 = seq_by_name["SRL_isoform3_431aa_Q86TD4-3"]
serca2a = fa(os.path.join(D, "uniprot_P16615-2.fasta"))
serca2b = fa(os.path.join(D, "uniprot_P16615.fasta"))

s857_del_hap = u932[:404] + u932[479:]       # hypothetical bypass product on the 4C (S294/A296) haplotype

checks = {
    "u932_len_932": len(u932) == 932,
    "s857_len_857": len(s857) == 857,
    "s473_len_473": len(s473) == 473,
    "s486_len_486": len(s486) == 486,
    "s431_len_431": len(s431) == 431,
    "serca2a_len_997": len(serca2a) == 997,
    "857_equals_GRCh38del_minus_405_479": prot_del_refsnps[:404] + prot_del_refsnps[479:] == s857,
    "GRCh38del_vs_UniProt_diffs_at_294_296": [i + 1 for i, (a, b) in enumerate(zip(prot_del_refsnps, u932)) if a != b] == [294, 296],
    "473_equals_932_480_932": s473[20:] == u932[479:] and s473[:20] == u932[:20],
    "473_equals_UniProt_Q86TD4-2": s473 == fa(os.path.join(D, "uniprot_Q86TD4-2.fasta")),
    "486_equals_I3L4D6": s486 == fa(os.path.join(D, "uniprot_I3L4D6.fasta")),
    "857_del_hap_len_857": len(s857_del_hap) == 857,
}
assert all(v is True for k, v in checks.items() if isinstance(v, bool)), checks

rows = [
    ("SRL_932_UniProt_Q86TD4-1_NATURAL_4C_haplotype",
     "PRIMARY 932-aa long form. UniProt Q86TD4-1 (isoform 2). Equals the in-frame 4-C (deletion) haplotype: carries rs9924822-C (p.Asn294Ser) and rs9922726-C (p.Ser296Ala) in cis (1000G: 100% on 4C chromosomes)",
     u932, "https://www.uniprot.org/uniprotkb/Q86TD4-1"),
    ("SRL_857_ENSP00000660635_NATURAL_5C_reference_bypass",
     "PRIMARY 857-aa splice-bypass product. Ensembl ENST00000990818 / ENSP00000660635 (857 aa) = 5-C reference haplotype using the upstream 5' splice site (exon chr16:4206953-4208104). Carries N294/S296 (reference alleles of rs9924822/rs9922726). = 932-aa minus residues 405-479 (75 aa)",
     s857, "https://www.ensembl.org/id/ENST00000990818"),
    ("SRL_857_4C_haplotype_HYPOTHETICAL",
     "Hypothetical 857-aa bypass product encoded on the 4-C (deletion) haplotype = Q86TD4-1 minus residues 405-479 (S294/A296). Not an annotated transcript",
     s857_del_hap, "derived: Q86TD4-1[1-404]+[480-932]"),
    ("SRL_932_GRCh38_del_only_CHIMERIC",
     "CHIMERIC sequence: GRCh38 deletion allele only (removes one C in 5-C run) keeping GRCh38 reference alleles at rs9924822 (T, 294N) and rs9922726 (A, 296S). Not observed as a natural haplotype (rs9924822-C is ~100% linked to the deletion)",
     prot_del_refsnps, "GRCh38 16:4,189,369-4,242,283 + 1-bp deletion"),
    ("SRL_473_canonical_ENSP00000382518",
     "Canonical short form ENST00000399609 / ENSP00000382518 (473 aa) = UniProt Q86TD4-2; = 932-aa signal peptide (1-20) + residues 480-932",
     s473, "https://www.ensembl.org/id/ENST00000399609"),
    ("SRL_486_ref_frameshift_ENSP00000461179",
     "GRCh38 5-C reference-allele long-form translation ENST00000572111 / ENSP00000461179 (486 aa) = TrEMBL I3L4D6; codon 471 frameshift tail EGESHHCCPGRDGGCK then stop",
     s486, "https://www.ensembl.org/id/ENST00000572111"),
    ("SRL_431_Q86TD4-3",
     "UniProt Q86TD4-3 (isoform 3, 431 aa); different first 42 residues",
     s431, "https://www.uniprot.org/uniprotkb/Q86TD4-3"),
    ("SERCA2a_ATP2A2_isoform2_P16615-2",
     "Human SERCA2a = ATP2A2 isoform 2 (997 aa) = P16615-1 residues 1-993 + AILE",
     serca2a, "https://www.uniprot.org/uniprotkb/P16615-2"),
    ("SERCA2b_ATP2A2_isoform1_P16615",
     "Human SERCA2b = ATP2A2 isoform 1 (canonical, 1042 aa) — housekeeping splice form, not cardiac SERCA2a",
     serca2b, "https://www.uniprot.org/uniprotkb/P16615"),
]
with open(os.path.join(IN, "SRL_sequences_verified.fasta"), "w") as f:
    for nm, desc, s, src in rows:
        f.write(f">{nm} len={len(s)} | {desc} | source: {src}\n")
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + "\n")

meta = {
    "generated": "2026-12-27 KST",
    "checks": checks,
    "lengths": {nm: len(s) for nm, _, s, _ in rows},
    "sha256": {nm: hashlib.sha256(s.encode()).hexdigest() for nm, _, s, _ in rows},
    "coordinates_GRCh38": {
        "SRL_gene": "chr16:4,189,374-4,242,080 (minus strand); cytoband 16p13.3 (NCBI Gene 6345; 16p12.3 is incorrect)",
        "long_form_exon_ENST00000572111": "ENSE00002643237 chr16:4,206,727-4,208,104 (1,378 nt reference exon; 1,377 nt deletion allele)",
        "rs58255304": "GRCh38 chr16:4,206,754 anchor TC>T (deletes one C of the 5-C run 16:4206755-4206759; transcript G-run at ENST00000572111 cDNA positions ~1414-1418)",
        "bypass_5ss": "upstream 5' splice site: exon starts chr16:4,206,953 (ENST00000990818; 1,152-nt exon); removes 226 nt in reference / 225 nt in deletion allele = 75 codons",
        "rs201805957": "chr16:4,207,640 G>A = c.526C>T p.Gln176Ter on ENST00000572111; inside the bypass exon (4206953-4208104) so not bypassable",
        "linked_missense": {
            "rs9924822": "chr16:4,207,285 T/A/C; p.Asn294Ser (C) / p.Asn294Ile (A); 1000G r2=0.997 with rs58255304; C is 100% on the 4-C deletion haplotype",
            "rs9922726": "chr16:4,207,280 A/C; p.Ser296Ala (C); 1000G r2=0.858 with rs58255304; C is 100% on the 4-C deletion haplotype",
        },
    },
    "numbering": {
        "932_form": "residues 1-932 (UniProt Q86TD4-1). Signal peptide 1-20. Long-form insertion 21-479 (459 aa). Canonical remainder 480-932 (= canonical 473-aa residues 21-473).",
        "deleted_75aa_in_857": {"932_start": 405, "932_end": 479, "sequence": u932[404:479],
                                "note": "857 residue k (1-404) = 932 residue k; 857 residue k (405-857) = 932 residue k+75"},
        "857_form": "residues 1-404 of 932 + residues 480-932 of 932",
        "frameshift_tail_486": {"first_divergent_codon": 471, "tail": "EGESHHCCPGRDGGCK",
                                "gnomAD_HGVS": "ENST00000572111:c.1411del p.Glu471ArgfsTer463 (ALT = deletion allele, 932 aa)"},
        "GRCh38_vs_UniProt_Q86TD4-1": {"positions": [294, 296], "GRCh38_del_only": [prot_del_refsnps[293], prot_del_refsnps[295]],
                                       "UniProt_Q86TD4-1": [u932[293], u932[295]],
                                       "note": "difference is explained by rs9924822 (294) and rs9922726 (296), both in cis on the 4-C haplotype"},
        "SERCA2a": "P16615-2, 997 aa; residues 1-993 = P16615-1; C-terminal AILE",
    },
    "af3_files": [],
}

def af3_job(name, chains, seeds):
    return [{
        "name": name,
        "modelSeeds": [str(s) for s in seeds],
        "sequences": [{"proteinChain": {"sequence": seq, "count": 1, "useStructureTemplate": tmpl}} for seq, tmpl in chains],
        "dialect": "alphafoldserver",
        "version": 3,
    }]

jobs = [
    ("af3_srl932_monomer.json", "SRL_932_Q86TD4_1", [(u932, True)], [11281],
     [("A", "SRL 932-aa long form (UniProt Q86TD4-1, natural 4-C haplotype)", len(u932))]),
    ("af3_srl857_monomer.json", "SRL_857_ENSP00000660635", [(s857, True)], [11283],
     [("A", "SRL 857-aa splice-bypass (ENSP00000660635, natural 5-C haplotype)", len(s857))]),
    ("af3_srl932_serca2a_complex.json", "SRL_932_Q86TD4_1__SERCA2a", [(u932, True), (serca2a, True)], [11284],
     [("A", "SRL 932-aa long form (Q86TD4-1)", len(u932)), ("B", "SERCA2a (ATP2A2 isoform 2, P16615-2)", len(serca2a))]),
    ("af3_srl857_serca2a_complex.json", "SRL_857_ENSP00000660635__SERCA2a", [(s857, True), (serca2a, True)], [11285],
     [("A", "SRL 857-aa splice-bypass", len(s857)), ("B", "SERCA2a (ATP2A2 isoform 2, P16615-2)", len(serca2a))]),
    ("af3_srl473_serca2a_complex.json", "SRL_473_canonical__SERCA2a", [(s473, True), (serca2a, True)], [11286],
     [("A", "SRL 473-aa canonical short form (ENSP00000382518)", len(s473)), ("B", "SERCA2a (ATP2A2 isoform 2, P16615-2)", len(serca2a))]),
    ("af3_srl857_4Chap_monomer.json", "SRL_857_4C_haplotype", [(s857_del_hap, True)], [11287],
     [("A", "SRL 857-aa hypothetical 4-C haplotype product (S294/A296)", len(s857_del_hap))]),
]
for fn, name, chains, seeds, desc in jobs:
    job = af3_job(name, chains, seeds)
    with open(os.path.join(IN, fn), "w") as f:
        json.dump(job, f, indent=1)
    meta["af3_files"].append({"file": fn, "job_name": name,
                              "chains": [{"chain": c, "description": d, "length": ln} for c, d, ln in desc],
                              "total_residues": sum(ln for _, _, ln in desc), "seeds": seeds})
json.dump(meta, open(os.path.join(IN, "SRL_sequence_metadata.json"), "w"), indent=1, ensure_ascii=False)

print(json.dumps(checks, indent=1))
print(json.dumps([{k: v for k, v in a.items() if k != "chains"} for a in meta["af3_files"]], indent=1))
print("lengths:", meta["lengths"])
