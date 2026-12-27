#!/usr/bin/env python3
"""Reconstruct SRL long-form transcripts/alleles from GRCh38 + Ensembl exon boundaries.

Checks:
 1. ENST00000572111 cDNA from genome == Ensembl cDNA (reference allele, frameshifted, 486 aa NMD)
 2. rs58255304 deletion allele (remove one G in the 5-G run of the long-form exon) == 932 aa == UniProt Q86TD4-1
 3. Upstream splice-site bypass transcript ENST00000990818 == 857 aa; map deleted residues against 932 aa
 4. Exact residue numbering of the 75-aa deletion and the frameshifted tail (residues 471-486)
"""
import json, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(BASE, "data")
R = os.path.join(BASE, "results")
os.makedirs(R, exist_ok=True)

REGION_START = 4189369
plus = "".join(open(os.path.join(D, "ensembl_region_16_4189369_4242283_plus.txt")).read().split()).upper()
COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
def gseq(a, b):  # 1-based inclusive genomic plus-strand slice
    return plus[a - REGION_START: b - REGION_START + 1]

CODON = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
 'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
 'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def translate(seq):
    aa = []
    for i in range(0, len(seq) - 2, 3):
        c = CODON.get(seq[i:i+3], 'X')
        if c == '*': break
        aa.append(c)
    return ''.join(aa)

def tx_positions(exons):
    """genomic position list in transcript (5'->3') order for minus-strand exons."""
    pos = []
    for (a, b) in sorted(exons, reverse=True):
        pos.extend(range(b, a - 1, -1))
    return pos

def tx_from_exons(exons):
    return "".join(rc(gseq(s, e)) for s, e in sorted(exons, reverse=True))

EX_LONG = [(4189374,4192964),(4195553,4195786),(4197799,4197915),(4203166,4203261),
           (4204533,4204634),(4206727,4208104),(4242007,4242075)]          # ENST00000572111 NMD 486 aa
EX_CANON = [(4189374,4192964),(4195553,4195786),(4197799,4197915),(4203166,4203261),
            (4204533,4204634),(4242007,4242080)]                            # ENST00000399609 473 aa
EX_BYPASS = [(4189369,4192964),(4195553,4195786),(4197799,4197915),(4203166,4203261),
             (4204533,4204634),(4206953,4208104),(4242007,4242283)]        # ENST00000990818 857 aa

def rd(p): return "".join(open(os.path.join(D, p)).read().split()).upper()
ens_cdna_long = rd("ensembl_ENST00000572111_cdna.txt")
ens_cdna_bypass = rd("ensembl_ENST00000990818_cdna.txt")
ens_857 = rd("ensembl_ENST00000990818_protein.txt")
ens_486 = rd("ensembl_ENST00000572111_protein.txt")
ens_473 = rd("ensembl_ENST00000399609_protein.txt")
def read_fasta(p): return "".join(l.strip() for l in open(os.path.join(D, p)) if not l.startswith(">")).upper()
u932 = read_fasta("uniprot_Q86TD4-1.fasta"); u473 = read_fasta("uniprot_Q86TD4-2.fasta"); u431 = read_fasta("uniprot_Q86TD4-3.fasta")

out = {}
# ---- 1. reference long-form transcript
cDNA_long = tx_from_exons(EX_LONG)
out["ref_long_cdna_len"] = len(cDNA_long)
out["ref_long_cdna_matches_ensembl"] = (cDNA_long == ens_cdna_long)
pos_long = tx_positions(EX_LONG)
# CDS 5' start = genomic 4242067 (high coord); 3' end = 4204613 (low coord, stop codon end)
i0, i1 = pos_long.index(4242067), pos_long.index(4204613)
cds_ref = cDNA_long[i0:i1 + 1]
prot_ref = translate(cds_ref)
out["ref_long_cds_len_nt"] = len(cds_ref)
out["ref_long_protein_len"] = len(prot_ref)
out["ref_long_protein_matches_ensembl_486"] = (prot_ref == ens_486)

# ---- 2. deletion allele
run_i0, run_i1 = pos_long.index(4206759), pos_long.index(4206755)
out["variant_run_transcript_indices_0based"] = [run_i0, run_i1]
out["variant_run_bases"] = cDNA_long[run_i0:run_i1 + 1]
out["context_around_run"] = cDNA_long[run_i0 - 10:run_i1 + 11]
cDNA_del = cDNA_long[:run_i0] + cDNA_long[run_i0 + 1:]
pos_del = pos_long[:run_i0] + pos_long[run_i0 + 1:]
i0d, i1d = pos_del.index(4242067), pos_del.index(4192153)
cds_del = cDNA_del[i0d:i1d + 1]
prot_del = translate(cds_del)
out["del_cds_len_nt"] = len(cds_del)
out["del_protein_len"] = len(prot_del)
out["del_protein_matches_UniProt_Q86TD4-1_932"] = (prot_del == u932)
if prot_del != u932:
    out["del_first_diff"] = next(iter([[k + 1, x, y] for k, (x, y) in enumerate(zip(prot_del, u932)) if x != y]), None)

# ---- 3. bypass transcript (857 aa)
cDNA_bypass = tx_from_exons(EX_BYPASS)
out["bypass_cdna_len"] = len(cDNA_bypass)
out["bypass_cdna_matches_ensembl"] = (cDNA_bypass == ens_cdna_bypass)
pos_b = tx_positions(EX_BYPASS)
j0, j1 = pos_b.index(4242067), pos_b.index(4192153)
cds_bypass = cDNA_bypass[j0:j1 + 1]
prot_bypass = translate(cds_bypass)
out["bypass_cds_len_nt"] = len(cds_bypass)
out["bypass_protein_len"] = len(prot_bypass)
out["bypass_protein_matches_ensembl_857"] = (prot_bypass == ens_857)

# ---- 4. alignment 932 (GRCh38 deletion allele, prot_del) vs 857 (Ensembl bypass)
p932, p857 = prot_del, ens_857
pre = 0
while pre < min(len(p932), len(p857)) and p932[pre] == p857[pre]: pre += 1
suf = 0
while suf < min(len(p932), len(p857)) - pre and p932[-1 - suf] == p857[-1 - suf]: suf += 1
out["932_vs_857"] = {"len932": len(p932), "len857": len(p857),
                     "identical_prefix_residues": pre, "identical_suffix_residues": suf,
                     "deleted_in_857_1based_incl": [pre + 1, len(p932) - suf],
                     "deleted_len": len(p932) - suf - pre,
                     "deleted_sequence": p932[pre:len(p932) - suf]}
out["UniProt_Q86TD4-1_vs_GRCh38_del_allele_diffs"] = [[i + 1, a, b] for i, (a, b) in enumerate(zip(u932, prot_del)) if a != b]
out["UniProt_Q86TD4-1_deleted_405_479_sequence"] = u932[404:479]
out["UniProt_932_minus_405_479_equals_857_except_diffs"] = (u932[:404] + u932[479:] == p857)
out["UniProt_932_minus_405_479_vs_857_diffs"] = [[i + 1, a, b] for i, (a, b) in enumerate(zip(u932[:404] + u932[479:], p857)) if a != b]

# ---- 5. map key genomic boundaries to codon positions in the 932-aa protein
# In the deletion-allele CDS: map genomic->cds index (0-based nt) using pos_del
def g_to_cds_idx(g, pos, cds_start_g):
    k = pos.index(g) - pos.index(cds_start_g)
    return k
for g in [4206953, 4208104, 4206727, 4206755, 4206758, 4242007, 4204634]:
    k = g_to_cds_idx(g, pos_del, 4242067)
    out.setdefault("genomic_to_932_cds", {})[g] = {"cds_nt_0based": k, "codon_1based": k // 3 + 1, "phase": k % 3}

# deletion endpoint in 932 protein from genomic boundary: bypass exon begins at 4206953 (transcript 5' end of exon 6 part)
kb = g_to_cds_idx(4206953, pos_del, 4242067)
out["bypass_boundary_in_932"] = {"cds_nt_0based": kb, "codon_1based": kb // 3 + 1, "phase": kb % 3,
                                  "aa_932_at_codon": p932[kb // 3], "codons_removed": (4206953 - 4206727) // 3}
# Check: does 857 == p932 with residues [kb//3 .. kb//3+75) removed?
st = kb // 3
out["check_857_equals_932_minus_residues"] = (p932[:st] + p932[st + 75:] == p857)
out["check_deleted_is_75aa"] = (len(p932) - len(p857))
out["deleted_residue_range_by_boundary"] = [st + 1, st + 75]

# ---- 6. frameshift tail of the reference allele
d = next((i for i, (x, y) in enumerate(zip(cds_ref, cds_del)) if x != y), None)
out["ref_vs_del_first_diff_nt_0based_in_cds"] = d
out["ref_vs_del_first_diff_codon"] = (d // 3 + 1) if d is not None else None
out["ref_tail"] = {"first_divergent_codon": (d // 3 + 1),
                   "ref_aa_from_divergence": prot_ref[d // 3:],
                   "del_aa_from_divergence_first30": prot_del[d // 3: d // 3 + 30]}
out["ref_486_prefix_identical_to_932"] = (prot_ref[:d // 3] == prot_del[:d // 3])
out["ref_protein_last_20"] = prot_ref[-20:]
out["ref_tail_diff_positions"] = None

# ---- 7. isoform relations
out["canonical_473_matches_UniProt_Q86TD4-2"] = (ens_473 == u473)
# 473 (short) aligns to suffix of 932?
st473 = next((s for s in range(len(p932) - len(ens_473) + 1) if p932[s:s + len(ens_473)] == ens_473), None)
out["473_aligned_to_932"] = {"starts_at_932_residue": (st473 + 1) if st473 is not None else None,
                             "matches_932_suffix": st473 is not None}
# Q86TD4-3 (431) relation
out["isoform3_431_prefix_match_932"] = (u431[:20] == p932[:20], u431[-20:] == p932[-20:])
# insertion length in 932 vs 473
if st473 is not None:
    out["insertion_in_932_vs_473_after_residue"] = st473
    out["insertion_len"] = len(p932) - len(ens_473)

# ---- 8. exon lengths and frame
out["exon6"] = {"ref_len": 4208104 - 4206727 + 1, "del_len": 4208104 - 4206727,
                "bypass_len": 4208104 - 4206953 + 1,
                "mod3": {"ref": (4208104 - 4206727 + 1) % 3, "del": (4208104 - 4206727) % 3, "bypass": (4208104 - 4206953 + 1) % 3}}
out["exon6_nt_removed_by_bypass_vs_del"] = 4206953 - 4206727
out["exon6_aa_removed_by_bypass"] = (4206953 - 4206727) // 3

json.dump(out, open(os.path.join(R, "transcript_reconstruction.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

with open(os.path.join(R, "SRL_isoforms.fasta"), "w") as f:
    for nm, s in [("SRL_long_932aa_del_allele_GRCh38", prot_del),
                  ("SRL_long_932aa_UniProt_Q86TD4-1", u932),
                  ("SRL_longform_857aa_splice_bypass_ENSP00000660635", ens_857),
                  ("SRL_canonical_short_473aa_ENSP00000382518", ens_473),
                  ("SRL_ref_frameshift_486aa_ENSP00000461179_NMD", ens_486),
                  ("SRL_isoform3_431aa_Q86TD4-3", u431)]:
        f.write(">" + nm + "\n")
        for i in range(0, len(s), 60): f.write(s[i:i+60] + "\n")
print("saved FASTA")
