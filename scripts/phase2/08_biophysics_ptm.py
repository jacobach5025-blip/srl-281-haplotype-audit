#!/usr/bin/env python3
"""Phase 2 — Step 8: quantitative biophysical comparison of SRL proteoforms and the
haplotype-resolved missense variants p.Asn294Ser / p.Ser296Ala.

Compares: 932 natural (S294/A296, UniProt Q86TD4-1), 932 GRCh38-del-only chimera (N294/S296),
857 natural 5C (N294/S296), 857 hypothetical 4C (S294/A296), 486, 473, 431, and segments.

Includes: charge/pI/GRAVY/D-E fractions/sliding windows, acidic-cluster (Ca2+-binding proxy)
motifs, in-silico trypsin digest + monoisotopic m/z, PTM motif scan (N-glyc sequon,
phosphorylation motifs, O-Glyc), UCSC phyloP/phastCons codon conservation, and checks of the
published peptide assays (Li 2026 P1-P5; Sarapultsev & Hu 2026 Peptides.csv).

Outputs: results/biophysics_comparison.json
"""
import json, os, math, re
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")
P1 = os.path.dirname(P2)

AA = "ACDEFGHIKLMNPQRSTVWY"
# Kyte-Doolittle hydropathy
KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
      "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
      "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
# monoisotopic residue masses
MONO = {"A": 71.0371138, "R": 156.101111, "N": 114.042927, "D": 115.026943, "C": 103.009185,
        "E": 129.042593, "Q": 128.058578, "G": 57.021464, "H": 137.058912, "I": 113.084064,
        "L": 113.084064, "K": 128.094963, "M": 131.040485, "F": 147.068414, "P": 97.052764,
        "S": 87.032028, "T": 101.047679, "W": 186.079313, "Y": 163.063329, "V": 99.068414}
H2O = 18.010565
PROTON = 1.007276

# pKa (EMBOSS-like)
PKA = {"Nterm": 8.6, "Cterm": 3.6, "D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1, "H": 6.5, "K": 10.8, "R": 12.5}


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for l in open(path):
        l = l.strip()
        if not l:
            continue
        if l.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name = l[1:].split()[0]
            buf = []
        else:
            buf.append(l)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def net_charge(seq, pH=7.4):
    pos = 1 / (1 + 10 ** (pH - PKA["Nterm"]))
    neg = 1 / (1 + 10 ** (PKA["Cterm"] - pH))
    for aa in ("K", "R", "H"):
        pos += seq.count(aa) / (1 + 10 ** (pH - PKA[aa]))
    for aa in ("D", "E", "C", "Y"):
        neg += seq.count(aa) / (1 + 10 ** (PKA[aa] - pH))
    return pos - neg


def pI(seq):
    lo, hi = 2.0, 13.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if net_charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def shannon(seq):
    c = Counter(seq)
    n = len(seq)
    return -sum((v / n) * math.log2(v / n) for v in c.values())


def low_complexity_frac(seq, w=20, thr=2.5):
    if len(seq) < w:
        return None
    hits = 0
    for i in range(0, len(seq) - w + 1):
        if shannon(seq[i:i + w]) < thr:
            hits += 1
    return round(hits / (len(seq) - w + 1), 3)


def max_de_run(seq):
    m = cur = 0
    for a in seq:
        if a in "DE":
            cur += 1
            m = max(m, cur)
        else:
            cur = 0
    return m


def count_de_clusters(seq, k=4, min_de=3):
    """# of k-residue windows with >= min_de D/E (acidic clusters; Ca2+-binding proxy)."""
    n = 0
    for i in range(0, len(seq) - k + 1):
        if sum(1 for a in seq[i:i + k] if a in "DE") >= min_de:
            n += 1
    return n


def biophys(seq):
    n = len(seq)
    de = sum(seq.count(x) for x in "DE")
    kr = seq.count("K") + seq.count("R")
    return {
        "length": n,
        "net_charge_pH7.4": round(net_charge(seq, 7.4), 2),
        "net_charge_pH7.0": round(net_charge(seq, 7.0), 2),
        "pI": round(pI(seq), 2),
        "charge_per_residue": round(net_charge(seq, 7.4) / n, 4),
        "D_E_count": de, "D_E_frac": round(de / n, 4),
        "K_R_count": kr, "K_R_frac": round(kr / n, 4),
        "acidic_minus_basic": de - kr,
        "P_frac": round(seq.count("P") / n, 4),
        "G_frac": round(seq.count("G") / n, 4),
        "S_T_frac": round((seq.count("S") + seq.count("T")) / n, 4),
        "GRAVY": round(sum(KD[a] for a in seq) / n, 4),
        "shannon_entropy_bits": round(shannon(seq), 3),
        "low_complexity_frac_20aa_entropy_lt2.5": low_complexity_frac(seq),
        "max_contiguous_DE_run": max_de_run(seq),
        "DE_cluster_windows(k=4,>=3_D/E)": count_de_clusters(seq),
        "DE_clusters_per_100aa": round(100 * count_de_clusters(seq) / n, 2),
        "D_E_pairs_DE": len(re.findall(r"(?=[DE][DE])", seq)),
        "DE_triplet_3of4": len(re.findall(r"(?=[DE].{0,2}[DE].{0,2}[DE])", seq)),
    }


def tryptic_peptides(seq):
    """Full tryptic digest (cleave after K/R not before P), no missed cleavages."""
    cuts = [0]
    for i, a in enumerate(seq):
        if a in "KR" and (i + 1 == len(seq) or seq[i + 1] != "P"):
            cuts.append(i + 1)
    if cuts[-1] != len(seq):
        cuts.append(len(seq))
    peps = []
    for s, e in zip(cuts[:-1], cuts[1:]):
        if e > s:
            peps.append((s + 1, e, seq[s:e]))
    return peps


def pep_mass(p):
    return sum(MONO[a] for a in p) + H2O


def main():
    seqs = read_fasta(os.path.join(P1, "inputs", "SRL_sequences_verified.fasta"))
    S932 = seqs["SRL_932_UniProt_Q86TD4-1_NATURAL_4C_haplotype"]
    CHIM = seqs["SRL_932_GRCh38_del_only_CHIMERIC"]
    S857n = seqs["SRL_857_ENSP00000660635_NATURAL_5C_reference_bypass"]
    S857h = seqs["SRL_857_4C_haplotype_HYPOTHETICAL"]
    S473 = seqs["SRL_473_canonical_ENSP00000382518"]
    S486 = seqs["SRL_486_ref_frameshift_ENSP00000461179"]
    S431 = seqs["SRL_431_Q86TD4-3"]

    assert S932[293] == "S" and S932[295] == "A"
    assert CHIM[293] == "N" and CHIM[295] == "S"
    assert S857n[293] == "N" and S857n[295] == "S"
    assert S857h[293] == "S" and S857h[295] == "A"

    full = {"932_natural_Q86TD4-1_S294_A296": S932, "932_GRCh38_del_only_CHIMERA_N294_S296": CHIM,
            "857_natural_5C_N294_S296": S857n, "857_hypothetical_4C_S294_A296": S857h,
            "486_ref_frameshift": S486, "473_canonical": S473, "431_Q86TD4-3": S431}
    out = {"sequences": {k: biophys(v) for k, v in full.items()}}

    # segments (932 numbering)
    segs = {"signal_1_20": S932[:20], "insertion_21_479": S932[20:479],
            "retained_21_404": S932[20:404], "deleted_405_479": S932[404:479],
            "core_480_932": S932[479:], "exon_encoded_21_479": S932[20:479],
            "N_1_479": S932[:479]}
    out["segments_932"] = {k: biophys(v) for k, v in segs.items()}

    # delta from the two missense substitutions (local window 285-305)
    out["missense_delta"] = {
        "positions": [294, 296],
        "natural_932_codon_294_296": [S932[293], S932[295]],
        "chimera_932_codon_294_296": [CHIM[293], CHIM[295]],
        "context_280_310_natural": S932[279:310],
        "context_280_310_chimera": CHIM[279:310],
        "delta_mass_Da_chimera_minus_natural": round(sum(MONO[a] for a in CHIM[279:310]) - sum(MONO[a] for a in S932[279:310]), 4),
        "single_substitution_deltas_Da": {"N294S (natural minus chimera)": round(MONO["S"] - MONO["N"], 4),
                                           "S296A (natural minus chimera)": round(MONO["A"] - MONO["S"], 4)},
        "window_280_310_biophys_natural": biophys(S932[279:310]),
        "window_280_310_biophys_chimera": biophys(CHIM[279:310]),
    }

    # sliding window (15 aa) net charge and D/E fraction over 932
    w = 15
    slide = {"window": w, "step": 1, "start": [], "net_charge_pH7.4": [], "DE_frac": []}
    for i in range(0, len(S932) - w + 1):
        s = S932[i:i + w]
        slide["start"].append(i + 1)
        slide["net_charge_pH7.4"].append(round(net_charge(s, 7.4), 2))
        slide["DE_frac"].append(round(sum(1 for a in s if a in "DE") / w, 3))
    out["sliding_window_932"] = slide

    # tryptic digest & the 294/296 peptide
    def find_peptide_with(peps, pos):
        for s, e, p in peps:
            if s <= pos <= e:
                return {"start": s, "end": e, "length": len(p), "sequence": p,
                        "mass_monoisotopic_Da": round(pep_mass(p), 4),
                        "mz": {f"{z}+": round((pep_mass(p) + z * PROTON) / z, 4) for z in (2, 3, 4, 5, 6)},
                        "contains_K_R": bool(set(p) & set("KR"))}
        return None

    peps_nat = tryptic_peptides(S932)
    peps_chim = tryptic_peptides(CHIM)
    p294_nat = find_peptide_with(peps_nat, 294)
    p294_chim = find_peptide_with(peps_chim, 294)
    p296_nat = find_peptide_with(peps_nat, 296)
    p296_chim = find_peptide_with(peps_chim, 296)
    out["tryptic_294_296"] = {
        "n_peptides_932_natural": len(peps_nat), "n_peptides_932_chimera": len(peps_chim),
        "same_cleavage_boundaries": [x[:2] for x in peps_nat] == [x[:2] for x in peps_chim],
        "peptide_covering_294_932_natural": p294_nat,
        "peptide_covering_294_932_chimera": p294_chim,
        "peptide_covering_296_932_natural": p296_nat,
        "peptide_covering_296_932_chimera": p296_chim,
        "delta_mass_chimera_minus_natural_Da": round(pep_mass(p294_chim["sequence"]) - pep_mass(p294_nat["sequence"]), 4)
        if p294_chim and p294_nat else None,
        "mz_delta_charge3": round((pep_mass(p294_chim["sequence"]) - pep_mass(p294_nat["sequence"])) / 3, 4)
        if p294_chim and p294_nat else None,
    }
    # peptides covering deleted region 405-479 & junction in 857
    del_peps = [{"start": s, "end": e, "length": len(p), "sequence": p,
                 "mass_monoisotopic_Da": round(pep_mass(p), 4)} for s, e, p in peps_nat if s <= 479 and e >= 405]
    # 857 junction peptide: residues spanning 404-405 in 857 numbering
    peps_857 = tryptic_peptides(S857n)
    junc = [{"start857": s, "end857": e, "length": len(p), "sequence": p,
             "mass_monoisotopic_Da": round(pep_mass(p), 4),
             "mz": {f"{z}+": round((pep_mass(p) + z * PROTON) / z, 3) for z in (2, 3, 4, 5, 6, 7)}}
            for s, e, p in peps_857 if s <= 405 and e >= 404]

    # starting position in 932 for 857 junction peptide
    out["tryptic_405_479_and_junction"] = {"932_peptides_overlapping_405_479": del_peps,
                                            "857_junction_peptides_around_404_405": junc}

    # published peptide assays (Li 2026; Sarapultsev & Hu 2026)
    li = {"P1": "ESPIIVAQEETEDANEEAPLRDR", "P2": "AEEPEEGHQGEGESHHCCPGRDGGCK",
          "P3": "EPQEGGDLQEAEESQEGGDPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLRDR",
          "P4": "STMINYLLGLENTR", "P5": "AITQELPGLLGSLGLGK"}
    li_check = {}
    for k, p in li.items():
        i = S932.find(p)
        li_check[k] = {"sequence": p, "in_932_natural": i >= 0,
                       "start_932": i + 1 if i >= 0 else None, "end_932": i + len(p) if i >= 0 else None,
                       "overlaps_294_296": bool(i >= 0 and i + 1 <= 296 and i + len(p) >= 294)}
    sar_pep_file = os.path.join(DATA, "sarapultsev", "SRL_processed_v1.0.0", "Peptides.csv")
    sar_check = {"source": "Sarapultsev & Hu 2026 Peptides.csv (Zenodo 25532710)", "n_peptides": 0,
                 "n_found_in_932_natural": 0, "n_overlapping_294_296": 0, "overlapping": []}
    if os.path.exists(sar_pep_file):
        lines = open(sar_pep_file).read().strip().split("\n")[1:]
        for l in lines:
            p = l.split(",")[0].strip()
            sar_check["n_peptides"] += 1
            i = S932.find(p)
            if i >= 0:
                sar_check["n_found_in_932_natural"] += 1
                if i + 1 <= 296 and i + len(p) >= 294:
                    sar_check["n_overlapping_294_296"] += 1
                    sar_check["overlapping"].append(p)
    out["published_peptide_assays"] = {"Li_2026_P1_P5": li_check, "Sarapultsev_2026": sar_check}

    # PTM motifs
    def nglyc(seq):
        return [m.start() + 1 for m in re.finditer(r"(?=(N[^P][ST]))", seq)]
    def phospho_motifs(seq):
        """Simple consensus kinase motif scan (CK2, PKA, PKC, GSK3, CDK, AKT, P38/ERK SP)."""
        res = {}
        for name, rx in [("CK2 [ST]-x-x-[DE]", r"(?=([ST]..[DE]))"),
                         ("PKA [RK][RK]-x-[ST]", r"(?=([RK][RK].[ST]))"),
                         ("PKC [ST]-x-[RK]", r"(?=([ST].[RK]))"),
                         ("CK1 [ST]-x-x-[ST] (pS/T-x-x-S/T)", r"(?=([ST]..[ST]))"),
                         ("GSK3 [ST]-x-x-x-[ST]", r"(?=([ST]...[ST]))"),
                         ("CDK/SP [ST]-P", r"(?=([ST]P))"),
                         ("AKT R-x-R-x-x-[ST]", r"(?=(R.R..[ST]))"),
                         ("acidophilic E/D decoy: [DE].[ST]", r"(?=([DE].[ST]))")]:
            hits = [m.start() + 1 for m in re.finditer(rx, seq)]
            res[name] = {"n": len(hits), "near_294_296": [h for h in hits if 285 <= h <= 305]}
        return res
    out["ptm"] = {
        "N_glyc_sequons_932_natural": nglyc(S932),
        "N_glyc_sequons_932_chimera": nglyc(CHIM),
        "N_glyc_sequons_857_natural": nglyc(S857n),
        "N_glyc_sequon_gained_by_chimera_294_296": (294 in nglyc(CHIM)) and (294 not in nglyc(S932)),
        "UniProt_Q86TD4_annotated_glyco_canonical": [281, 389],
        "UniProt_annotated_glyco_mapped_to_932": [740, 848],
        "phospho_motifs_932_natural": phospho_motifs(S932),
        "phospho_motifs_932_chimera": phospho_motifs(CHIM),
        "window_285_305_natural": S932[284:305],
        "window_285_305_chimera": CHIM[284:305],
    }

    # conservation (UCSC phyloP100way / phastCons100way) mapped to codons 22..470 (shared frame)
    ex = open(os.path.join(DATA, "exon_ref_sequence.txt")).read().strip()
    cons = json.load(open(os.path.join(DATA, "conservation_exon.json")))
    pp = cons["phyloP100way"]; pc = cons["phastCons100way"]
    comp = str.maketrans("ACGT", "TGCA")
    rc = ex.translate(comp)[::-1]
    G0 = 4206727
    cod = {}
    for r in range(22, 471):
        j = 3 * r - 64
        g = [G0 + (1377 - j - 2), G0 + (1377 - j - 1), G0 + (1377 - j)]
        cod[r] = {"codon": rc[j:j + 3], "genomic": g,
                  "phyloP_mean": round(sum(pp[str(x)] for x in g) / 3, 3),
                  "phastCons_mean": round(sum(pc[str(x)] for x in g) / 3, 4)}
    vals_ins = [cod[r]["phyloP_mean"] for r in range(22, 480) if r in cod]
    vals_core = [cod[r]["phyloP_mean"] for r in range(480, 471)]  # not in ref frame here
    # distribution for insertion (22-470) and deleted (405-470) + 294/296
    import statistics
    out["conservation"] = {
        "source": "UCSC hg38 phyloP100way / phastCons100way (100 vertebrates), per-codon mean over 3 bases; "
                  "GRCh38 reference frame (codons 22-470 shared by 486/932 frame)",
        "codon_294": cod[294], "codon_296": cod[296],
        "codon_293": cod[293], "codon_295": cod[295], "codon_297": cod[297],
        "insertion_22_470": {"n_codons": len(vals_ins), "mean_phyloP": round(statistics.mean(vals_ins), 3),
                              "median_phyloP": round(statistics.median(vals_ins), 3),
                              "frac_phyloP_gt_0": round(sum(1 for v in vals_ins if v > 0) / len(vals_ins), 3),
                              "frac_phyloP_gt_1": round(sum(1 for v in vals_ins if v > 1) / len(vals_ins), 3),
                              "frac_phastCons_gt_0.5": round(sum(1 for r in range(22, 471) if cod[r]["phastCons_mean"] > 0.5) / len(vals_ins), 3)},
        "deleted_405_470": {"n_codons": 66,
                             "mean_phyloP": round(statistics.mean([cod[r]["phyloP_mean"] for r in range(405, 471)]), 3)},
        "retained_22_404": {"n_codons": 383,
                             "mean_phyloP": round(statistics.mean([cod[r]["phyloP_mean"] for r in range(22, 405)]), 3)},
        "percentile_rank_of_codon_294_in_22_470": round(100 * sum(1 for v in vals_ins if v < cod[294]["phyloP_mean"]) / len(vals_ins), 1),
        "percentile_rank_of_codon_296_in_22_470": round(100 * sum(1 for v in vals_ins if v < cod[296]["phyloP_mean"]) / len(vals_ins), 1),
        "codon_profile_22_470": {str(r): [cod[r]["phyloP_mean"], cod[r]["phastCons_mean"]] for r in range(22, 471)},
    }

    # ortholog summary
    ortho = json.load(open(os.path.join(RES, "ortholog_conservation_294_296.json")))
    out["ortholog_summary"] = ortho["summary"]
    out["ortholog_species_table"] = [{k: v for k, v in s.items() if k in
                                      ("organism", "accession", "length", "aligned", "identity_pct_core_480_932",
                                       "identity_pct_insertion_21_479")} for s in ortho["species"]]

    # core conservation via canonical ENST00000399609 (473 aa = 932 residues 480-932)
    cons_core = json.load(open(os.path.join(DATA, "conservation_canonical_exons.json")))
    pp_all = dict(pp); pp_all.update(cons_core["phyloP100way"])
    pc_all = dict(pc); pc_all.update(cons_core["phastCons100way"])
    can_lookup = json.load(open(os.path.join(P1, "data", "ensembl_ENST00000399609_lookup.json")))
    can_cdna = open(os.path.join(P1, "data", "ensembl_ENST00000399609_cdna.txt")).read().strip()
    exons = sorted(can_lookup["Exon"], key=lambda e: -e["start"])
    cum = []
    tot = 0
    for e in exons:
        cum.append((tot, tot + e["end"] - e["start"] + 1, e))
        tot += e["end"] - e["start"] + 1
    cds0 = can_cdna.find("ATG")
    assert cds0 == 13, cds0
    def _gpos(c):
        for a, b, e in cum:
            if a <= c < b:
                return e["end"] - (c - a)
        raise ValueError(c)
    core_cod = {}
    for r in range(21, 474):
        g = [_gpos(cds0 + 3 * (r - 1) + k) for k in range(3)]
        core_cod[r] = {"genomic": g,
                       "phyloP_mean": round(sum(pp_all[str(x)] for x in g) / 3, 3),
                       "phastCons_mean": round(sum(pc_all[str(x)] for x in g) / 3, 4)}
    vals_core = [core_cod[r]["phyloP_mean"] for r in range(21, 474)]
    out["conservation"]["core_480_932_via_canonical_473"] = {
        "n_codons": len(vals_core), "mean_phyloP": round(statistics.mean(vals_core), 3),
        "median_phyloP": round(statistics.median(vals_core), 3),
        "frac_phyloP_gt_0": round(sum(1 for v in vals_core if v > 0) / len(vals_core), 3),
        "frac_phyloP_gt_1": round(sum(1 for v in vals_core if v > 1) / len(vals_core), 3),
        "frac_phastCons_gt_0.5": round(sum(1 for r in range(21, 474) if core_cod[r]["phastCons_mean"] > 0.5) / len(vals_core), 3),
        "codon_profile_473": {str(r): [core_cod[r]["phyloP_mean"], core_cod[r]["phastCons_mean"]] for r in range(21, 474)},
    }
    json.dump(out, open(os.path.join(RES, "biophysics_comparison.json"), "w"), indent=1)

    # console summary
    print("== full-sequence biophysics ==")
    for k, v in out["sequences"].items():
        print(f'{k:42s} len={v["length"]:4d} Q7.4={v["net_charge_pH7.4"]:8.1f} pI={v["pI"]:5.2f} DE={v["D_E_frac"]:.3f} GRAVY={v["GRAVY"]:6.3f} entropy={v["shannon_entropy_bits"]:.2f}')
    print("\n== segments ==")
    for k, v in out["segments_932"].items():
        print(f'{k:24s} len={v["length"]:4d} Q7.4={v["net_charge_pH7.4"]:8.1f} pI={v["pI"]:5.2f} DE={v["D_E_frac"]:.3f} GRAVY={v["GRAVY"]:6.3f} maxDE={v["max_contiguous_DE_run"]} clus/100={v["DE_clusters_per_100aa"]}')
    print("\n== 294/296 tryptic peptide ==")
    print(json.dumps(out["tryptic_294_296"], indent=1)[:1600])
    print("\n== PTM ==")
    print("N-glyc 932 nat:", out["ptm"]["N_glyc_sequons_932_natural"], "chimera:", out["ptm"]["N_glyc_sequons_932_chimera"])
    print("phospho natural near:", {k: v["near_294_296"] for k, v in out["ptm"]["phospho_motifs_932_natural"].items() if v["near_294_296"]})
    print("phospho chimera near:", {k: v["near_294_296"] for k, v in out["ptm"]["phospho_motifs_932_chimera"].items() if v["near_294_296"]})
    print("\n== conservation ==")
    print("294:", out["conservation"]["codon_294"], "296:", out["conservation"]["codon_296"])
    print("insertion 22-470:", out["conservation"]["insertion_22_470"])
    print("ranks:", out["conservation"]["percentile_rank_of_codon_294_in_22_470"], out["conservation"]["percentile_rank_of_codon_296_in_22_470"])
    print("\n== published peptide overlap with 294/296 ==")
    print({k: (v["start_932"], v["end_932"], v["overlaps_294_296"]) for k, v in li_check.items()})
    print("Sarapultsev:", {k: v for k, v in sar_check.items() if k != "overlapping"})


if __name__ == "__main__":
    main()
