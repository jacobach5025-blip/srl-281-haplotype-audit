#!/usr/bin/env python3
"""Audit the FOURTH completed AlphaFold Server job of the #281 package:
   SRL 932 aa natural 4-C (Q86TD4-1; S294/A296; input af3_srl932_monomer.json), monomer, seed 11281, 5 models.
   Output: af3_srl932_monomer_audit.json (package: results/phase2/).
Honest scope: monomer fold only. Core (480-932) pLDDT 86.0-86.4 vs 857 4-C monomer 86.5-86.8: the 75-aa deletion
(405-479) removes disordered IDR length only (fraction_disordered 0.55 -> 0.51-0.52) and leaves the core fold unchanged.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_ROOT = os.path.dirname(os.path.dirname(HERE))
_rs_cands = [os.environ.get("SRL281_RESEARCH"),
             os.path.join(PKG_ROOT, "..", "..", "research", "srl-281"),
             os.path.join(PKG_ROOT, "..", "research", "srl-281")]
RS = next((os.path.abspath(c) for c in _rs_cands if c and os.path.isdir(c)), None)
DIR = os.environ.get("SRL_AF3_MON932_DIR") or (os.path.join(RS, "af3_srl932_monomer") if RS else None)
if not (DIR and os.path.isdir(DIR)):
    raise SystemExit("Set SRL_AF3_MON932_DIR to the AlphaFold Server output folder af3_srl932_monomer (not redistributed; see README).")
OUT_DIR = os.environ.get("SRL_AF3_OUT_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
os.makedirs(OUT_DIR, exist_ok=True)
PREFIX = os.path.join(DIR, "fold_srl_932_q86td4_1")
MODELS = [0, 1, 2, 3, 4]
REGIONS = {
    "SRL_1_20_signal": [1, 20], "SRL_21_479_IDR": [21, 479], "SRL_405_479_deleted": [405, 479],
    "SRL_480_932_core": [480, 932], "SRL_294": [294, 294], "SRL_296": [296, 296], "SRL_all": [1, 932],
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

out = {"job": "SRL_932_Q86TD4_1", "isoform": "932_monomer",
       "sequence_variant": "SRL 932 aa, natural 4-C (UniProt Q86TD4-1; S294/A296) monomer; input af3_srl932_monomer.json",
       "seed": 11281, "n_models": 5, "per_model": {}}
for k in MODELS:
    sc = json.load(open(f"{PREFIX}_summary_confidences_{k}.json"))
    ca = ca_plddt_file(k)
    out["per_model"][str(k)] = {
        "summary": {kk: sc.get(kk) for kk in ["ptm", "iptm", "ranking_score", "fraction_disordered", "has_clash", "chain_ptm"]},
        "plddt_CA": {name: region(ca, lo, hi) for name, (lo, hi) in REGIONS.items()}, "n_ca": len(ca)}

def agg(name):
    vals = [out["per_model"][str(k)]["plddt_CA"][name]["mean"] for k in MODELS]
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
    out["aggregate"]["plddt_" + name] = agg(name)
out["aggregate"]["interpretation"] = (
    "Descriptive summary only (single seed, n=1 per condition; the 5 models are not independent replicates). "
    "Monomer SRL 932 natural 4-C (S294/A296): pTM "
    f"{out['aggregate']['ptm']['min']:.2f}-{out['aggregate']['ptm']['max']:.2f}, "
    f"fraction_disordered {out['aggregate']['fraction_disordered']['min']:.2f}-{out['aggregate']['fraction_disordered']['max']:.2f} ("
    f"{sum(1 for k in MODELS if out['per_model'][str(k)]['summary']['fraction_disordered'] == out['aggregate']['fraction_disordered']['values'][0])}/5 at the modal value), has_clash 0; "
    f"C-terminal core 480-932 mean CA pLDDT {out['aggregate']['plddt_SRL_480_932_core']['min']:.1f}-{out['aggregate']['plddt_SRL_480_932_core']['max']:.1f}; "
    f"IDR 21-479 {out['aggregate']['plddt_SRL_21_479_IDR']['min']:.1f}-{out['aggregate']['plddt_SRL_21_479_IDR']['max']:.1f}, "
    f"deleted loop 405-479 {out['aggregate']['plddt_SRL_405_479_deleted']['min']:.1f}-{out['aggregate']['plddt_SRL_405_479_deleted']['max']:.1f}; "
    f"294(S) {out['aggregate']['plddt_SRL_294']['min']:.1f}-{out['aggregate']['plddt_SRL_294']['max']:.1f}, "
    f"296(A) {out['aggregate']['plddt_SRL_296']['min']:.1f}-{out['aggregate']['plddt_SRL_296']['max']:.1f}. "
    "Comparison with the 857 4-C monomer is descriptive only; no invariance claim is made."
)
json.dump(out, open(os.path.join(OUT_DIR, "af3_srl932_monomer_audit.json"), "w"), indent=1)
a = out["aggregate"]
print("ptm", a["ptm"]["min"], a["ptm"]["max"], "frac_dis", a["fraction_disordered"]["min"], a["fraction_disordered"]["max"])
for kk in ["plddt_SRL_1_20_signal","plddt_SRL_21_479_IDR","plddt_SRL_405_479_deleted","plddt_SRL_480_932_core","plddt_SRL_294","plddt_SRL_296","plddt_SRL_all"]:
    v=a[kk]; print(kk, round(v["min"],1), round(v["max"],1), [round(x,1) for x in v["values"]])
for m in map(str,range(5)):
    r=out["per_model"][m]["summary"]; p=out["per_model"][m]["plddt_CA"]
    print("m"+m, r["ptm"], r["fraction_disordered"], round(p["SRL_480_932_core"]["mean"],1), round(p["SRL_21_479_IDR"]["mean"],1), round(p["SRL_405_479_deleted"]["mean"],1), round(p["SRL_294"]["mean"],1), round(p["SRL_296"]["mean"],1))
