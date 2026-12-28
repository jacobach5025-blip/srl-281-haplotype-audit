#!/usr/bin/env python3
"""Audit the THIRD completed AlphaFold Server job of the #281 package:
   SRL 857 aa, hypothetical 4-C haplotype (S294/A296; input af3_srl857_4Chap_monomer.json), monomer, seed 11287, 5 models.
   Output (package: results/phase2/): af3_srl857_4c_monomer_audit.json
Honest scope: monomer fold only. The core (405-857) is confidently folded (~86.5-86.8); the IDR (21-404) is fully
disordered (~22-22.4); residues 294/296 are in the disordered IDR.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_ROOT = os.path.dirname(os.path.dirname(HERE))
_rs_cands = [os.environ.get("SRL281_RESEARCH"),
             os.path.join(PKG_ROOT, "..", "..", "research", "srl-281"),
             os.path.join(PKG_ROOT, "..", "research", "srl-281")]
RS = next((os.path.abspath(c) for c in _rs_cands if c and os.path.isdir(c)), None)
DIR = os.environ.get("SRL_AF3_MON857_4C_DIR") or (os.path.join(RS, "af3_srl857_4c_monomer") if RS else None)
if not (DIR and os.path.isdir(DIR)):
    raise SystemExit("Set SRL_AF3_MON857_4C_DIR to the AlphaFold Server output folder af3_srl857_4c_monomer (not redistributed; see README).")
OUT_DIR = os.environ.get("SRL_AF3_OUT_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
os.makedirs(OUT_DIR, exist_ok=True)
PREFIX = os.path.join(DIR, "fold_srl_857_4c_haplotype")
MODELS = [0, 1, 2, 3, 4]
REGIONS = {
    "SRL_1_20_signal": [1, 20], "SRL_21_404_IDR": [21, 404], "SRL_405_857_core": [405, 857],
    "SRL_294": [294, 294], "SRL_296": [296, 296], "SRL_all": [1, 857],
}

def ca_plddt_file(k):
    ca = {}
    for line in open(f"{PREFIX}_model_{k}.cif"):
        if line.startswith("ATOM "):
            f = line.split()
            if f[3] == "CA":
                ca[int(f[8])] = float(f[14])
    return ca

def region(ca, lo, hi):
    v = [ca[p] for p in range(lo, hi + 1) if p in ca]
    return {"n": len(v), "mean": float(np.mean(v)), "median": float(np.median(v)), "min": float(np.min(v)), "max": float(np.max(v))}

out = {"job": "SRL_857_4C_haplotype", "isoform": "857_4C_monomer",
       "sequence_variant": "SRL 857 aa, hypothetical 4-C haplotype (S294/A296; input af3_srl857_4Chap_monomer.json) monomer",
       "seed": 11287, "n_models": 5, "per_model": {}}
for k in MODELS:
    sc = json.load(open(f"{PREFIX}_summary_confidences_{k}.json"))
    ca = ca_plddt_file(k)
    r = {"summary": {kk: sc.get(kk) for kk in ["ptm", "iptm", "ranking_score", "fraction_disordered", "has_clash", "chain_ptm"]},
         "plddt_CA": {name: region(ca, lo, hi) for name, (lo, hi) in REGIONS.items()},
         "n_ca": len(ca)}
    out["per_model"][str(k)] = r

def agg_region(name, key="mean"):
    vals = [out["per_model"][str(k)]["plddt_CA"][name][key] for k in MODELS]
    return {"min": float(min(vals)), "max": float(max(vals)), "mean": float(sum(vals) / len(vals)), "values": vals}

out["aggregate"] = {
    "ptm": {"min": min(out["per_model"][str(k)]["summary"]["ptm"] for k in MODELS),
            "max": max(out["per_model"][str(k)]["summary"]["ptm"] for k in MODELS),
            "values": [out["per_model"][str(k)]["summary"]["ptm"] for k in MODELS]},
    "fraction_disordered": {"min": min(out["per_model"][str(k)]["summary"]["fraction_disordered"] for k in MODELS),
                            "max": max(out["per_model"][str(k)]["summary"]["fraction_disordered"] for k in MODELS),
                            "values": [out["per_model"][str(k)]["summary"]["fraction_disordered"] for k in MODELS]},
    "has_clash": [out["per_model"][str(k)]["summary"]["has_clash"] for k in MODELS],
}
for name in REGIONS:
    out["aggregate"]["plddt_" + name] = agg_region(name)
out["aggregate"]["interpretation"] = (
    "Descriptive summary only (single seed, n=1 per condition; the 5 models are not independent replicates). "
    "Monomer SRL 857 4-C (S294/A296): the C-terminal core 405-857 has mean CA pLDDT "
    f"{out['aggregate']['plddt_SRL_405_857_core']['min']:.1f}-{out['aggregate']['plddt_SRL_405_857_core']['max']:.1f}, "
    "the IDR 21-404 is low-pLDDT "
    f"{out['aggregate']['plddt_SRL_21_404_IDR']['min']:.1f}-{out['aggregate']['plddt_SRL_21_404_IDR']['max']:.1f}, "
    "residues 294/296 lie in that IDR "
    f"({out['aggregate']['plddt_SRL_294']['min']:.1f}-{out['aggregate']['plddt_SRL_294']['max']:.1f} / "
    f"{out['aggregate']['plddt_SRL_296']['min']:.1f}-{out['aggregate']['plddt_SRL_296']['max']:.1f}), "
    f"pTM {out['aggregate']['ptm']['min']:.2f}-{out['aggregate']['ptm']['max']:.2f}, "
    f"fraction_disordered {out['aggregate']['fraction_disordered']['min']:.2f}-{out['aggregate']['fraction_disordered']['max']:.2f}, has_clash 0. "
    "No invariance or causal claim is made about the lower core pLDDT in the SERCA2a co-folding complexes."
)
json.dump(out, open(os.path.join(OUT_DIR, "af3_srl857_4c_monomer_audit.json"), "w"), indent=1)
a = out["aggregate"]
print("ptm", a["ptm"]["min"], a["ptm"]["max"], "frac_dis", a["fraction_disordered"]["min"], a["fraction_disordered"]["max"])
for kk, v in a.items():
    if kk.startswith("plddt_"):
        print(kk, round(v["min"], 2), round(v["max"], 2))
for m in map(str, range(5)):
    r = out["per_model"][m]
    print("m" + m, "ptm", r["summary"]["ptm"], "frac_dis", r["summary"]["fraction_disordered"], "core", round(r["plddt_CA"]["SRL_405_857_core"]["mean"], 1),
          "IDR", round(r["plddt_CA"]["SRL_21_404_IDR"]["mean"], 1), "294", round(r["plddt_CA"]["SRL_294"]["mean"], 1), "296", round(r["plddt_CA"]["SRL_296"]["mean"], 1))
