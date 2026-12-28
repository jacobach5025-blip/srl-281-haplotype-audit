#!/usr/bin/env python3
"""Audit the TWO completed AlphaFold Server jobs of the #281 package:
   1) SRL 932 aa (UniProt Q86TD4-1, natural 4-C haplotype; seed 11284) + SERCA2a (P16615-2)
   2) SRL 857 aa (ENSP00000660635, 5-C reference, N294/S296; seed 11285) + SERCA2a (P16615-2)
   (SRL 473 + SERCA2a and the three monomer inputs remain UNSUBMITTED.)

Outputs (package: results/phase2/):
   af3_srl932_serca2a_audit.json
   af3_srl857_serca2a_audit.json
   af3_serca2a_10model_comparison.json

Honest scope: both runs are uninformative / low-confidence NEGATIVES for a static 1:1 interface;
this is NOT evidence that SRL never binds SERCA2a (Ca2+-dependent / transient binding; long acidic IDR).
Note the sequence difference: the 932 job used the natural 4-C sequence (Q86TD4-1, S294/A296) and the
857 job used the 5-C reference sequence (ENSP00000660635, N294/S296).
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_ROOT = os.path.dirname(os.path.dirname(HERE))
# AlphaFold Server output folders (262 MB + 247 MB) are NOT redistributed in this package.
# Point SRL_AF3_932_DIR / SRL_AF3_857_DIR at them, or keep the original research tree next to the package.
_rs_cands = [os.environ.get("SRL281_RESEARCH"),
             os.path.join(PKG_ROOT, "..", "..", "research", "srl-281"),
             os.path.join(PKG_ROOT, "..", "research", "srl-281")]
RS = next((os.path.abspath(c) for c in _rs_cands if c and os.path.isdir(c)), None)
D932 = os.environ.get("SRL_AF3_932_DIR") or (os.path.join(RS, "af3_srl932_serca2a") if RS else None)
D857 = os.environ.get("SRL_AF3_857_DIR") or (os.path.join(RS, "af3_srl857_serca2a") if RS else None)
if not (D932 and os.path.isdir(D932) and D857 and os.path.isdir(D857)):
    raise SystemExit("Set SRL_AF3_932_DIR and SRL_AF3_857_DIR to the AlphaFold Server output folders (not redistributed; see README).")
OUT_DIR = os.environ.get("SRL_AF3_OUT_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
os.makedirs(OUT_DIR, exist_ok=True)

JOBS = {
    "932": {
        "dir": D932,
        "prefix": "fold_srl_932_q86td4_1_serca2a",
        "seq": "SRL 932 aa, UniProt Q86TD4-1 (natural 4-C haplotype; S294/A296) + SERCA2a (P16615-2)",
        "seed": 11284,
        "len_a": 932,
        "regions": {
            "SRL_1_20_signal": [1, 20], "SRL_21_479_IDR": [21, 479], "SRL_405_479_deleted": [405, 479],
            "SRL_480_932_core": [480, 932], "SRL_294": [294, 294], "SRL_296": [296, 296], "SRL_all": [1, 932],
        },
        "dist_regions": {"res294": [294, 294], "res296": [296, 296], "deleted_405_479": [405, 479],
                          "IDR_21_479": [21, 479], "core_480_932": [480, 932], "SRL_all": [1, 932]},
    },
    "857": {
        "dir": D857,
        "prefix": "fold_srl_857_ensp00000660635_serca2a",
        "seq": "SRL 857 aa, ENSP00000660635 (5-C reference bypass product; N294/S296) + SERCA2a (P16615-2)",
        "seed": 11285,
        "len_a": 857,
        "regions": {
            "SRL_1_20_signal": [1, 20], "SRL_21_404_IDR": [21, 404], "SRL_405_857_core": [405, 857],
            "SRL_294": [294, 294], "SRL_296": [296, 296], "SRL_all": [1, 857],
        },
        "dist_regions": {"res294": [294, 294], "res296": [296, 296], "IDR_21_404": [21, 404],
                          "core_405_857": [405, 857], "SRL_all": [1, 857]},
    },
}


def load_cif_atoms(path):
    chains, res, names, xyz = [], [], [], []
    for line in open(path):
        if line.startswith("ATOM "):
            f = line.split()
            if f[2] == "H" or f[3] == "H":
                continue
            chains.append(f[6]); res.append(int(f[8])); names.append(f[3])
            xyz.append((float(f[10]), float(f[11]), float(f[12])))
    return np.array(chains), np.array(res), np.array(names), np.array(xyz, dtype=float)


def min_dist(xyz_a, xyz_b, chunk=256):
    if len(xyz_a) == 0 or len(xyz_b) == 0:
        return None
    best = (1e18, -1, -1)
    for s in range(0, len(xyz_a), chunk):
        a = xyz_a[s:s + chunk]
        d2 = ((a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(-1)
        i, j = np.unravel_index(np.argmin(d2), d2.shape)
        if d2[i, j] < best[0]:
            best = (float(d2[i, j]), s + int(i), int(j))
    return float(np.sqrt(best[0])), best[1], best[2]


def analyze_job(key, spec):
    PREFIX = os.path.join(spec["dir"], spec["prefix"])
    MODELS = [0, 1, 2, 3, 4]
    out = {"job": os.path.basename(spec["prefix"]), "isoform": key, "sequence_variant": spec["seq"],
           "seed": spec["seed"], "n_models": 5, "per_model": {}}
    ch0, rs0, nm0, xy0 = load_cif_atoms(PREFIX + "_model_0.cif")
    out["chains"] = {}
    for ch in ("A", "B"):
        m = (ch0 == ch) & (nm0 == "CA")
        rr = rs0[m]
        out["chains"][ch] = {"n_ca": int(m.sum()), "res_min": int(rr.min()), "res_max": int(rr.max()),
                             "contiguous": bool((np.diff(rr) == 1).all())}
    summary_keys = ["iptm", "ptm", "ranking_score", "fraction_disordered", "has_clash", "chain_ptm", "chain_iptm",
                    "chain_pair_iptm", "chain_pair_pae_min"]

    for k in MODELS:
        sc = json.load(open(f"{PREFIX}_summary_confidences_{k}.json"))
        fd = json.load(open(f"{PREFIX}_full_data_{k}.json"))
        ch, rs, nm, xyz = load_cif_atoms(f"{PREFIX}_model_{k}.cif")
        pae = np.array(fd["pae"], dtype=float)
        tok_chain = np.array(fd["token_chain_ids"]); tok_res = np.array(fd["token_res_ids"], dtype=int)
        ia = np.where(tok_chain == "A")[0]; ib = np.where(tok_chain == "B")[0]
        pab = pae[np.ix_(ia, ib)]; pba = pae[np.ix_(ib, ia)]
        within_a = pae[np.ix_(ia, ia)]; within_b = pae[np.ix_(ib, ib)]
        off_a = within_a[~np.eye(len(ia), dtype=bool)]; off_b = within_b[~np.eye(len(ib), dtype=bool)]
        r = {
            "summary": {kk: sc.get(kk) for kk in summary_keys},
            "pae_srl_to_serca2a": {"min": float(pab.min()), "median": float(np.median(pab)), "max": float(pab.max()),
                                    "argmin_srl_res": int(tok_res[ia[np.unravel_index(np.argmin(pab), pab.shape)[0]]]),
                                    "argmin_serca2a_res": int(tok_res[ib[np.unravel_index(np.argmin(pab), pab.shape)[1]]])},
            "pae_serca2a_to_srl": {"min": float(pba.min()), "median": float(np.median(pba)), "max": float(pba.max())},
            "pae_within_srl": {"median": float(np.median(off_a)), "mean": float(off_a.mean())},
            "pae_within_serca2a": {"median": float(np.median(off_b)), "mean": float(off_b.mean())},
            "n_tokens": int(pae.shape[0]),
        }
        ca_b = {}
        for line in open(f"{PREFIX}_model_{k}.cif"):
            if line.startswith("ATOM "):
                f = line.split()
                if f[3] == "CA":
                    ca_b[(f[6], int(f[8]))] = float(f[14])
        def region(lo, hi, chn="A"):
            v = [ca_b[(chn, p)] for p in range(lo, hi + 1) if (chn, p) in ca_b]
            return {"n": len(v), "mean": float(np.mean(v)), "median": float(np.median(v)),
                    "min": float(np.min(v)), "max": float(np.max(v))}
        r["plddt_CA"] = {name: region(lo, hi) for name, (lo, hi) in spec["regions"].items()}
        r["plddt_CA"]["SERCA2a_all"] = region(1, 997, "B")

        xB = xyz[ch == "B"]
        def srl_min(lo, hi):
            sel = (ch == "A") & (rs >= lo) & (rs <= hi)
            md = min_dist(xyz[sel], xB)
            if md is None:
                return None
            d, i, j = md
            sel_res = rs[sel]; sel_nm = nm[sel]
            return {"min_dist_A": round(d, 3), "srl_res": int(sel_res[i]), "srl_atom": str(sel_nm[i])}
        r["serca2a_min_heavy_atom_dist"] = {name: srl_min(lo, hi) for name, (lo, hi) in spec["dist_regions"].items()}

        xA = xyz[ch == "A"]; rA = rs[ch == "A"]
        mind = np.empty(len(xA))
        for s0 in range(0, len(xA), 256):
            a = xA[s0:s0 + 256]
            mind[s0:s0 + 256] = np.sqrt(((a[:, None, :] - xB[None, :, :]) ** 2).sum(-1)).min(1)
        close = np.where(mind <= 4.5)[0]
        r["srl_res_within_4.5A_of_serca2a"] = int(len(np.unique(rA[close])))
        r["srl_res_within_4.5A_list"] = sorted(set(int(x) for x in rA[close]))[:80]
        out["per_model"][str(k)] = r

    def agg(path):
        vals = []
        for k in MODELS:
            v = out["per_model"][str(k)]
            for kk in path:
                v = v[kk]
            vals.append(v)
        return {"min": float(min(vals)), "max": float(max(vals)), "mean": float(sum(vals) / len(vals)), "values": vals}

    def mm(path):  # for dict with min_dist_A
        vals = [agg(path)["values"][i] for i in range(5)]
        return {"min": float(min(vals)), "max": float(max(vals)), "values": vals}

    out["aggregate"] = {
        "iptm": agg(["summary", "iptm"]),
        "ptm": agg(["summary", "ptm"]),
        "chain_ptm_SRL": {"min": min(out["per_model"][str(k)]["summary"]["chain_ptm"][0] for k in MODELS),
                           "max": max(out["per_model"][str(k)]["summary"]["chain_ptm"][0] for k in MODELS)},
        "chain_ptm_SERCA2a": {"min": min(out["per_model"][str(k)]["summary"]["chain_ptm"][1] for k in MODELS),
                               "max": max(out["per_model"][str(k)]["summary"]["chain_ptm"][1] for k in MODELS)},
        "pae_srl_to_serca2a_min": agg(["pae_srl_to_serca2a", "min"]),
        "pae_srl_to_serca2a_median": agg(["pae_srl_to_serca2a", "median"]),
    }
    for name in spec["regions"]:
        if "plddt_CA" in out["per_model"]["0"] and name in out["per_model"]["0"]["plddt_CA"]:
            out["aggregate"]["plddt_" + name] = agg(["plddt_CA", name, "mean"])
    out["aggregate"]["plddt_SERCA2a_all"] = agg(["plddt_CA", "SERCA2a_all", "mean"])
    for name in spec["dist_regions"]:
        out["aggregate"]["dist_" + name] = mm(["serca2a_min_heavy_atom_dist", name, "min_dist_A"])
    out["aggregate"]["n_models_res296_contact_le_4.5A"] = sum(
        1 for k in MODELS if out["per_model"][str(k)]["serca2a_min_heavy_atom_dist"]["res296"]["min_dist_A"] <= 4.5)
    out["aggregate"]["n_models_res294_contact_le_4.5A"] = sum(
        1 for k in MODELS if out["per_model"][str(k)]["serca2a_min_heavy_atom_dist"]["res294"]["min_dist_A"] <= 4.5)
    out["aggregate"]["interpretation"] = (
        "low-confidence / uninformative negative: AF3 did not predict a high-confidence static 1:1 SRL-SERCA2a interface "
        "(ipTM 0.17-0.23; cross-chain PAE median ~31 A). NOT evidence that SRL never binds SERCA2a "
        "(Ca2+-dependent/transient binding; 459-aa (932) / 384-aa (857) acidic IDR). "
        "Single seed per condition (n=1): the 5 models are not independent replicates; statistics are descriptive only.")
    return out


def main():
    outs = {}
    for key, spec in JOBS.items():
        o = analyze_job(key, spec)
        outs[key] = o
        json.dump(o, open(os.path.join(OUT_DIR, f"af3_srl{key}_serca2a_audit.json"), "w"), indent=1)
        a = o["aggregate"]
        print(f"== {key}: ipTM {a['iptm']['min']:.2f}-{a['iptm']['max']:.2f} pTM {a['ptm']['min']:.2f}-{a['ptm']['max']:.2f} "
              f"chainPTM SRL {a['chain_ptm_SRL']['min']:.2f}-{a['chain_ptm_SRL']['max']:.2f} / SERCA2a {a['chain_ptm_SERCA2a']['min']:.2f}-{a['chain_ptm_SERCA2a']['max']:.2f} "
              f"PAEmin {a['pae_srl_to_serca2a_min']['min']:.1f}-{a['pae_srl_to_serca2a_min']['max']:.1f} PAEmed {a['pae_srl_to_serca2a_median']['min']:.1f}-{a['pae_srl_to_serca2a_median']['max']:.1f}")
        for k in ["932", "857"]:
            if k != key:
                continue
            for reg_key in a:
                if reg_key.startswith("plddt_"):
                    print("   ", reg_key, round(a[reg_key]["min"], 2), round(a[reg_key]["max"], 2))
            for reg_key in a:
                if reg_key.startswith("dist_"):
                    print("   ", reg_key, round(a[reg_key]["min"], 3), round(a[reg_key]["max"], 3))
            for m in map(str, range(5)):
                r = o["per_model"][m]
                print("    m" + m, "ipTM", r["summary"]["iptm"], "PAEmin/med", round(r["pae_srl_to_serca2a"]["min"], 2), round(r["pae_srl_to_serca2a"]["median"], 2),
                      "d294", r["serca2a_min_heavy_atom_dist"]["res294"]["min_dist_A"], "d296", r["serca2a_min_heavy_atom_dist"]["res296"]["min_dist_A"],
                      "IDR/core", [ (kk, r["serca2a_min_heavy_atom_dist"][kk]["min_dist_A"]) for kk in r["serca2a_min_heavy_atom_dist"] if kk not in ("res294", "res296")][:2],
                      "plddt294/296", round(r["plddt_CA"]["SRL_294"]["mean"], 1), round(r["plddt_CA"]["SRL_296"]["mean"], 1))

    # ---- combined 10-model comparison
    comp = {"jobs": {"932": {"seed": 11284, "sequence": JOBS["932"]["seq"], "dir": "af3_srl932_serca2a"},
                      "857": {"seed": 11285, "sequence": JOBS["857"]["seq"], "dir": "af3_srl857_serca2a"}},
            "n_models_total": 10,
            "rows": [],
            "summary_by_isoform": {}}
    for key in ("932", "857"):
        o = outs[key]; a = o["aggregate"]
        comp["summary_by_isoform"][key] = {
            "iptm": [a["iptm"]["min"], a["iptm"]["max"]],
            "ptm": [a["ptm"]["min"], a["ptm"]["max"]],
            "chain_ptm_SRL": [a["chain_ptm_SRL"]["min"], a["chain_ptm_SRL"]["max"]],
            "chain_ptm_SERCA2a": [a["chain_ptm_SERCA2a"]["min"], a["chain_ptm_SERCA2a"]["max"]],
            "pae_min": [a["pae_srl_to_serca2a_min"]["min"], a["pae_srl_to_serca2a_min"]["max"]],
            "pae_median": [a["pae_srl_to_serca2a_median"]["min"], a["pae_srl_to_serca2a_median"]["max"]],
            "plddt": {k_: [round(v["min"], 2), round(v["max"], 2)] for k_, v in a.items() if k_.startswith("plddt_")},
            "dist": {k_: [v["min"], v["max"]] for k_, v in a.items() if k_.startswith("dist_")},
            "res294_contact_models": a["n_models_res294_contact_le_4.5A"],
            "res296_contact_models": a["n_models_res296_contact_le_4.5A"],
        }
        for m in map(str, range(5)):
            r = o["per_model"][m]
            row = {"isoform": key, "model": int(m),
                   "iptm": r["summary"]["iptm"], "ptm": r["summary"]["ptm"],
                   "chain_ptm_SRL": r["summary"]["chain_ptm"][0], "chain_ptm_SERCA2a": r["summary"]["chain_ptm"][1],
                   "pae_min": round(r["pae_srl_to_serca2a"]["min"], 2), "pae_median": round(r["pae_srl_to_serca2a"]["median"], 2),
                   "plddt_294": round(r["plddt_CA"]["SRL_294"]["mean"], 1), "plddt_296": round(r["plddt_CA"]["SRL_296"]["mean"], 1),
                   "dist_294": r["serca2a_min_heavy_atom_dist"]["res294"]["min_dist_A"],
                   "dist_296": r["serca2a_min_heavy_atom_dist"]["res296"]["min_dist_A"],
                   "plddt_SERCA2a_mean": round(r["plddt_CA"]["SERCA2a_all"]["mean"], 1)}
            if key == "932":
                row.update({"plddt_IDR": round(r["plddt_CA"]["SRL_21_479_IDR"]["mean"], 1),
                            "plddt_core": round(r["plddt_CA"]["SRL_480_932_core"]["mean"], 1),
                            "plddt_segment_deleted": round(r["plddt_CA"]["SRL_405_479_deleted"]["mean"], 1),
                            "dist_segment": r["serca2a_min_heavy_atom_dist"]["deleted_405_479"]["min_dist_A"]})
            else:
                row.update({"plddt_IDR": round(r["plddt_CA"]["SRL_21_404_IDR"]["mean"], 1),
                            "plddt_core": round(r["plddt_CA"]["SRL_405_857_core"]["mean"], 1),
                            "dist_segment": r["serca2a_min_heavy_atom_dist"]["IDR_21_404"]["min_dist_A"]})
            comp["rows"].append(row)
    comp["interpretation"] = (
        "Both isoforms (932 natural 4-C S294/A296; 857 5-C N294/S296) fail to give a high-confidence static 1:1 SERCA2a interface "
        "(ipTM 0.18-0.23 for 932, 0.17-0.19 for 857; cross-chain PAE median 31.5 vs 31.3-31.5 A). Residues 294/296 show 0/5 contacts "
        "to SERCA2a for both. Core pLDDT was similar in these single-seed runs (932 71.8-76.0 vs 857 74.7-76.3), a descriptive "
        "observation that does not establish that the 75-aa deletion has no structural effect. "
        "Low-confidence negatives, not evidence of no binding. Single seed per condition (n=1); the 5 models are not independent replicates.")
    json.dump(comp, open(os.path.join(OUT_DIR, "af3_serca2a_10model_comparison.json"), "w"), indent=1)
    print("wrote comparison")


if __name__ == "__main__":
    main()
