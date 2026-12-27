#!/usr/bin/env python3
"""Verify Conjecture #281 gnomAD v4.1.1 genotype claims from the gnomAD GraphQL API response.

Inputs : data/gnomad_variant1.json (rs58255304 = 16-4206754-TC-T), data/gnomad_rs201805957.json
Outputs: results/gnomad_verification.json
"""
import json, os, math

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D, R = os.path.join(B, "data"), os.path.join(B, "results")
os.makedirs(R, exist_ok=True)

v = json.load(open(os.path.join(D, "gnomad_variant1.json")))["data"]["variant"]
out = {"variant_id": v["variant_id"], "rsids": v["rsids"], "ref": v["ref"], "alt": v["alt"],
       "note": "gnomAD reports ac/homozygote_count for ALT (the deletion allele T, 4-C). "
               "GRCh38 reference allele = TC (5-C, frameshift). ref_hom = n - alt_hom - het.",
       "dataset": "gnomAD v4 (browser API dataset gnomad_r4; v4.1.1 release)"}

def block(seq):
    s = v[seq]
    an, ac, hom = s["an"], s["ac"], s["homozygote_count"]
    n = an / 2.0
    het = ac - 2 * hom
    ref_hom = n - hom - het
    ref_ac = an - ac
    p_ref = ref_ac / an               # reference (5-C) allele frequency
    exp_ref_hom_hwe = n * p_ref ** 2
    exp_alt_hom_hwe = n * (1 - p_ref) ** 2
    exp_het_hwe = n * 2 * p_ref * (1 - p_ref)
    # chi-square HWE (1 df): observed [ref_hom, het, alt_hom]
    chi = ((ref_hom - exp_ref_hom_hwe) ** 2 / exp_ref_hom_hwe +
           (het - exp_het_hwe) ** 2 / exp_het_hwe +
           (hom - exp_alt_hom_hwe) ** 2 / exp_alt_hom_hwe)
    # p-value chi2 1df = erfc(sqrt(chi/2))
    p_hwe = math.erfc(math.sqrt(chi / 2))
    return {"n_samples": n, "alt_ac": ac, "alt_hom": hom, "het": het, "ref_hom": ref_hom,
            "ref_allele_freq": round(p_ref, 6), "alt_allele_freq": round(1 - p_ref, 6),
            "ref_hom_pct": round(100 * ref_hom / n, 3),
            "HWE_expected_ref_hom_pct": round(100 * exp_ref_hom_hwe / n, 3),
            "HWE_chi2_1df": round(chi, 2), "HWE_p": float(f"{p_hwe:.3g}")}

out["genome_all"] = block("genome")
out["exome_all"] = block("exome")
pop_order = ["afr", "amr", "eas", "fin", "mid", "nfe", "sas", "asj", "ami", "remaining"]
out["genome_by_ancestry"] = {}
out["exome_by_ancestry"] = {}
for seq, key in [("genome", "genome_by_ancestry"), ("exome", "exome_by_ancestry")]:
    pops = {p["id"]: p for p in v[seq]["populations"]}
    for pid in pop_order:
        if pid in pops:
            p = pops[pid]
            an, ac, hom = p["an"], p["ac"], p["homozygote_count"]
            n = an / 2.0
            het = ac - 2 * hom
            ref_hom = n - hom - het
            p_ref = (an - ac) / an
            exp = n * p_ref ** 2
            chi = (((ref_hom - exp) ** 2 / exp) if exp > 0 else 0) + \
                  (((het - n * 2 * p_ref * (1 - p_ref)) ** 2 / (n * 2 * p_ref * (1 - p_ref))) if 0 < p_ref < 1 else 0) + \
                  (((hom - n * (1 - p_ref) ** 2) ** 2 / (n * (1 - p_ref) ** 2)) if p_ref < 1 else 0)
            out[key][pid] = {"n_samples": n, "alt_ac": ac, "alt_hom": hom, "het": het, "ref_hom": ref_hom,
                             "ref_allele_freq": round(p_ref, 4), "ref_hom_pct": round(100 * ref_hom / n, 2),
                             "HWE_expected_ref_hom_pct": round(100 * exp / n, 2),
                             "HWE_chi2_1df": round(chi, 2),
                             "HWE_p": float(f"{math.erfc(math.sqrt(chi / 2)):.3g}")}

# Conjecture #281 claims to compare
out["conjecture_claims"] = {
    "genomes_total": 75984, "genome_ref_hom": 17298, "genome_ref_hom_pct": 22.8,
    "genome_ref_allele_freq_about": 0.45,
    "afr_ref_hom_pct": 6.2, "afr_ref_hom_n": 1282,
    "nfe_ref_hom_pct": 26.5, "nfe_ref_hom_n": 8989,
    "sas_ref_hom_pct": 39.4, "sas_ref_hom_n": 950,
    "eas_ref_hom_pct": 52.3, "eas_ref_hom_n": 1349,
    "exomes_total": 152292, "exome_ref_hom_pct": 30.2,
    "nonsense_rs201805957_hom": 63,
}
g = out["genome_all"]; ga = out["genome_by_ancestry"]; e = out["exome_all"]
out["checks"] = {
    "genome_n_equals_75984": g["n_samples"] == 75984,
    "genome_ref_hom_equals_17298": g["ref_hom"] == 17298,
    "genome_ref_hom_pct_22.8": round(g["ref_hom_pct"], 1) == 22.8,
    "ref_af_about_0.45": abs(g["ref_allele_freq"] - 0.45) < 0.01,
    "eas_ref_hom_1349_52.3pct": ga["eas"]["ref_hom"] == 1349 and round(ga["eas"]["ref_hom_pct"], 1) == 52.3,
    "afr_ref_hom_1282_6.2pct": ga["afr"]["ref_hom"] == 1282 and round(ga["afr"]["ref_hom_pct"], 1) == 6.2,
    "nfe_ref_hom_8989_26.5pct": ga["nfe"]["ref_hom"] == 8989 and round(ga["nfe"]["ref_hom_pct"], 1) == 26.5,
    "sas_ref_hom_950_39.4pct": ga["sas"]["ref_hom"] == 950 and round(ga["sas"]["ref_hom_pct"], 1) == 39.4,
    "exome_n_equals_152292": e["n_samples"] == 152292,
    "exome_ref_hom_pct_30.2": round(e["ref_hom_pct"], 1) == 30.2,
}
# nonsense variant
n = json.load(open(os.path.join(D, "gnomad_rs201805957.json")))["data"]["variant"]
out["nonsense_rs201805957"] = {
    "variant_id": n["variant_id"], "joint_hom": n["joint"]["homozygote_count"],
    "genome_hom": n["genome"]["homozygote_count"], "exome_hom": n["exome"]["homozygote_count"],
    "joint_hom_equals_63": n["joint"]["homozygote_count"] == 63,
    "genome_sas": next(p for p in n["genome"]["populations"] if p["id"] == "sas"),
    "joint_sas": next(p for p in n["joint"]["populations"] if p["id"] == "sas"),
    "joint_by_pop": {p["id"]: {"ac": p["ac"], "an": p["an"], "hom": p["homozygote_count"]}
                     for p in n["joint"]["populations"] if p["id"] in pop_order},
}
json.dump(out, open(os.path.join(R, "gnomad_verification.json"), "w"), indent=1, ensure_ascii=False)
print(json.dumps(out["checks"], indent=1))
print(json.dumps(out["genome_all"], indent=1))
print(json.dumps(out["genome_by_ancestry"], indent=1))
print(json.dumps(out["nonsense_rs201805957"], indent=1))
