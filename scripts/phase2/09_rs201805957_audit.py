#!/usr/bin/env python3
"""Phase 2 — Step 9: rs201805957 (p.Gln176Ter) natural-KO allelic series audit.

- gnomAD v4 joint/genome/exome counts by ancestry (from Phase 1 downloaded JSON)
- 1000G phased haplotype background of rs201805957-A (4C vs 5C at rs58255304)
- NMD: exon structure of ENST00000572111 / ENST00000990818, PTC-to-last-junction distance
- ClinVar / GWAS Catalog / Open Targets lookups
Outputs: results/rs201805957_audit.json
"""
import json, os, sys
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")
P1DATA = os.path.join(os.path.dirname(P2), "data")
POPS = ["afr", "amr", "eas", "fin", "mid", "nfe", "sas", "asj", "ami"]
SNP = "rs201805957"


def gnomad_block():
    v = json.load(open(os.path.join(P1DATA, "gnomad_rs201805957.json")))["data"]["variant"]
    out = {}
    for seq in ("genome", "exome", "joint"):
        s = v[seq]
        ant = s["an"]; ac = s["ac"]; hom = s["homozygote_count"]
        het = ac - 2 * hom
        n = ant / 2
        p = ac / ant
        exp_hom = n * p * p
        exp_het = 2 * p * (1 - p) * n
        exp_ref = n * (1 - p) ** 2
        chi = 0
        for obs, exp in ((hom, exp_hom), (het, exp_het), (n - hom - het, exp_ref)):
            if exp > 0:
                chi += (obs - exp) ** 2 / exp
        import math
        blk = {"an": ant, "ac": ac, "af": round(p, 6), "hom": hom, "het": het, "n_samples": int(n),
               "HWE_exp_hom": round(exp_hom, 1), "HWE_chi2_1df": round(chi, 2),
               "HWE_p": float(f"{math.erfc(math.sqrt(chi / 2)):.3g}") if chi > 0 else 1.0,
               "by_pop": {}}
        for pp in s.get("populations", []):
            if pp["id"] in POPS:
                an = pp["an"]; ac = pp["ac"]; hom = pp["homozygote_count"]
                blk["by_pop"][pp["id"]] = {"an": an, "ac": ac, "af": round(ac / an, 6) if an else None,
                                           "hom": hom, "het": ac - 2 * hom}
        out[seq] = blk
    out["transcript_consequences"] = v.get("transcript_consequences")
    out["rsids"] = v.get("rsids")
    return out


def kg_background():
    import csv
    panel = {}
    with open(os.path.join(DATA, "1kg_panel.tsv")) as fh:
        hdr = fh.readline().split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                panel[p[0]] = p[2]
    def load(rs):
        d = json.load(open(os.path.join(DATA, "genotypes", f"{rs}.json")))
        out = {}
        for g in d.get("genotypes", []):
            s = g["sample"].replace("1000GENOMES:phase_3:", "")
            if s in panel:
                out[s] = g["genotype"].split("|")
        return out
    g201 = load(SNP)
    gidx = load("rs58255304")
    g4822 = load("rs9924822")
    g2726 = load("rs9922726")
    from collections import Counter
    by_sp = {}
    for s, gt in g201.items():
        sp = panel[s]
        for h in range(2):
            a = gt[h]
            idx = gidx.get(s, ["?", "?"])[h]
            idx_cat = {"CCCC": "4C", "CCCCC": "5C"}.get(idx, idx)
            key = (sp, a)
            by_sp.setdefault(sp, Counter())[a] += 1
            if a == "A":
                by_sp.setdefault(sp + "_A_on", Counter())[idx_cat] += 1
    # homozygote counts by superpop
    hom_by_sp = Counter(panel[s] for s, gt in g201.items() if gt == ["A", "A"])
    het_by_sp = Counter(panel[s] for s, gt in g201.items() if ("A" in gt and gt != ["A", "A"]))
    # allelic series: joint genotype (rs58255304 diplotype x rs201805957)
    combo = Counter()
    for s in g201:
        if s not in gidx:
            continue
        sp = panel[s]
        d1 = "".join(sorted(["D" if len(x) == 4 else "R" for x in gidx[s]]))
        d2 = "".join(sorted(["KO" if x == "A" else "wt" for x in g201[s]]))
        combo[(sp, d1, d2)] += 1
    return {"rs201805957_alleles_by_superpop": {k: dict(v) for k, v in by_sp.items() if not k.endswith("_A_on")},
            "rs201805957_A_haplotype_index_background": {k.replace("_A_on", ""): dict(v) for k, v in by_sp.items() if k.endswith("_A_on")},
            "homozygotes_by_superpop": dict(hom_by_sp), "heterozygotes_by_superpop": dict(het_by_sp),
            "diplotype_combo": {"|".join(k): v for k, v in combo.items()},
            "n_samples": len(g201)}


def nmd_analysis():
    lk = json.load(open(os.path.join(P1DATA, "ensembl_ENST00000572111_lookup.json")))
    exons = sorted(lk["Exon"], key=lambda e: -e["start"])  # transcript order (minus strand)
    # cumulative cDNA coordinates (1-based)
    lens = [e["end"] - e["start"] + 1 for e in exons]
    cum = []
    c = 0
    for e, L in zip(exons, lens):
        cum.append((c + 1, c + L, e["id"], e["start"], e["end"]))
        c += L
    # variant cDNA position: c.526 (CDS). CDS starts at cDNA 9 (0-based 8) per reconstruction: cds0=9
    cds0 = 9  # 1-based cDNA coordinate of CDS base 1
    var_cdna = cds0 + 526 - 1
    ex_hit = [x for x in cum if x[0] <= var_cdna <= x[1]][0]
    # last exon-exon junction upstream of the PTC (in transcript direction): junction between exon i and i+1
    # PTC codon 176 spans CDS 526-528 -> cDNA 534-536
    ptc_end_cdna = cds0 + 528 - 1
    # distance from PTC (first base) to 3' end of its exon -> then to next junctions
    # Last junction 3' of the PTC = boundary between exon 5 and exon 6 (index 5|6 in list = last two)
    last_junc_5prime_cdna = cum[-2][1]  # cDNA coordinate of last base of penultimate exon
    dist = last_junc_5prime_cdna - var_cdna
    # 857-aa bypass transcript ENST00000990818 starts at chr16:4,206,953 (226 nt 3' of the
    # ENST00000572111 long-form exon start 4,206,727 on the minus strand), so the part of the
    # variant-containing exon downstream of the PTC is shortened by 226 nt; the downstream exons
    # are shared -> PTC-to-last-junction distance = dist - 226.
    bypass_trim_nt = 4206953 - 4206727
    dist_857 = dist - bypass_trim_nt
    return {
        "transcript": "ENST00000572111 (486 aa reference, 7 exons, minus strand)",
        "exons_transcript_order": [{"id": x[2], "genomic": [x[3], x[4]], "cdna": [x[0], x[1]], "len": x[1] - x[0] + 1} for x in cum],
        "variant_cDNA_CDS_c.526C>T": 526, "variant_cDNA_abs": var_cdna,
        "variant_exon_index_transcript_order(1-based)": cum.index(ex_hit) + 1,
        "exon_containing_variant": ex_hit[2],
        "n_downstream_exons_after_variant_exon": len(cum) - (cum.index(ex_hit) + 1),
        "PTC_to_last_exon_junction_nt": dist,
        "PTC_to_last_exon_junction_857_bypass_nt": dist_857,
        "bypass_5ss_trim_nt": bypass_trim_nt,
        "NMD_rule_50_55nt": "PTC >50-55 nt upstream of the last exon-exon junction -> NMD",
        "NMD_predicted": dist > 55,
        "NMD_predicted_857": dist_857 > 55,
        "transcript_biotype_ensembl": lk.get("biotype"),
        "note": "ENST00000990818 (857-aa bypass transcript) starts at chr16:4,206,953 (226 nt 3' of the ENST00000572111 exon start); the variant lies inside this shortened exon, so the stop codon at position 176 is retained in the 857-aa reading frame too, and the PTC-to-last-junction distance is 1,462 - 226 = 1,236 nt.",
    }


def external_lookups():
    out = {}
    # GWAS Catalog v2
    for rs in ("rs201805957", "rs9924822", "rs9922726", "rs58255304"):
        try:
            r = requests.get("https://www.ebi.ac.uk/gwas/rest/api/v2/associations",
                             params={"rs_id": rs, "size": 1}, timeout=60)
            d = r.json()
            out[f"gwas_catalog_v2_{rs}"] = {"totalElements": d.get("page", {}).get("totalElements")}
        except Exception as e:
            out[f"gwas_catalog_v2_{rs}"] = {"error": str(e)}
    # Open Targets (variant lookup previously saved)
    for vid, f in (("16_4207640_G_A", "ot_variant_16_4207640_G_A.json"),
                   ("16_4207285_T_C", "ot_variant_16_4207285_T_C.json"),
                   ("16_4207280_A_C", "ot_variant_16_4207280_A_C.json")):
        p = os.path.join(DATA, f)
        if os.path.exists(p):
            d = json.load(open(p))
            v = d.get("data", {}).get("variant")
            if v is None:
                out[f"open_targets_{vid}"] = {"variant": None, "note": "variant not present / no credible set"}
            else:
                rows = v["credibleSets"]["rows"]
                out[f"open_targets_{vid}"] = {"count": v["credibleSets"]["count"],
                                             "studies": [r_["studyId"] for r_ in rows]}
    # ClinVar (Phase 1 searches)
    cv = json.load(open(os.path.join(P1DATA, "clinvar_rs201805957_search.json")))
    out["clinvar_rs201805957_hits"] = int(cv["esearchresult"]["count"])
    cv2 = json.load(open(os.path.join(P1DATA, "clinvar_rs58255304_search.json")))
    out["clinvar_rs58255304_hits"] = int(cv2["esearchresult"]["count"])
    return out


def main():
    out = {"gnomad_v4_rs201805957": gnomad_block(),
           "thousand_genomes_background": kg_background(),
           "nmd": nmd_analysis(),
           "external_lookups": external_lookups()}
    # constraint
    p = os.path.join(P1DATA, "gnomad_constraint_SRL.json")
    if os.path.exists(p):
        c = json.load(open(p))
        try:
            g = c["data"]["gene"]
            out["gnomAD_constraint_SRL"] = {k: g.get(k) for k in ("gene_id", "symbol", "lof", "mis", "syn", "obs_lof", "exp_lof", "oe_lof", "oe_lof_lower", "oe_lof_upper", "pli", "pLI")}
        except Exception:
            out["gnomAD_constraint_SRL"] = c if isinstance(c, dict) else None
    json.dump(out, open(os.path.join(RES, "rs201805957_audit.json"), "w"), indent=1)
    import pprint
    print(json.dumps(out["gnomad_v4_rs201805957"]["joint"], indent=1)[:1500])
    print("\n1000G background:", json.dumps(out["thousand_genomes_background"]["rs201805957_A_haplotype_index_background"]))
    print("homozygotes 1000G:", out["thousand_genomes_background"]["homozygotes_by_superpop"])
    print("diplotypes:", json.dumps(out["thousand_genomes_background"]["diplotype_combo"]))
    print("\nNMD:", {k: out["nmd"][k] for k in ("variant_cDNA_abs", "variant_exon_index_transcript_order(1-based)", "n_downstream_exons_after_variant_exon", "PTC_to_last_exon_junction_nt", "NMD_predicted", "transcript_biotype_ensembl")})
    print("\nexternal:", json.dumps(out["external_lookups"], indent=1)[:2000])
    print("\nconstraint:", out.get("gnomAD_constraint_SRL"))


if __name__ == "__main__":
    main()
