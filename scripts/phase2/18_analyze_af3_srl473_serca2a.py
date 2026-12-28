#!/usr/bin/env python3
"""Audit the FIFTH completed AlphaFold Server job of the #281 package:
   SRL 473 aa canonical short isoform (ENSP00000382518 = UniProt Q86TD4-2; residues 1-20 + 480-932 of the
   932-aa protein) + SERCA2a (P16615-2).  Input af3_srl473_serca2a_complex.json, job SRL_473_canonical__SERCA2a,
   seed 11286, 5 models, received 2026-12-27 09:49 KST.

Outputs (package: results/phase2/):
   af3_srl473_serca2a_audit.json
   af3_serca2a_15model_comparison.json   (3 SERCA2a-complex jobs = 15 models: 932, 857, 473)

Honest scope: even after removing the whole 459-aa acidic IDR (canonical 473-aa short form), AF3 still did not
predict a high-confidence static 1:1 SRL-SERCA2a interface (ipTM 0.15-0.17; cross-chain PAE median ~30.6-31.1 A).
This is an uninformative / low-confidence negative for a static 1:1 dock, NOT evidence that SRL never binds
SERCA2a (static prediction limit; no membrane, no cofactors/ions, no full-length charge context).
Model_4 contains a steric-collision artifact: an SRL core loop (residues 399-410; 932-equivalent 858-869) is
jammed against the SERCA2a N-terminal tail (residues 26-30; minimum heavy-atom distance 0.32 A, 4 atom pairs
< 1.0 A) although the AF3 summary flag has_clash is 0.0.  Its "contact" is therefore a clash artifact, not an
interface.
"""
import hashlib
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_ROOT = os.path.dirname(os.path.dirname(HERE))
_rs_cands = [os.environ.get("SRL281_RESEARCH"),
             os.path.join(PKG_ROOT, "..", "..", "research", "srl-281"),
             os.path.join(PKG_ROOT, "..", "research", "srl-281")]
RS = next((os.path.abspath(c) for c in _rs_cands if c and os.path.isdir(c)), None)
DIR = (os.environ.get("SRL_AF3_473_DIR") or os.environ.get("SRL_AF3_SRL473_DIR")
       or (os.path.join(RS, "af3_srl473_serca2a") if RS else None))
if not (DIR and os.path.isdir(DIR)):
    raise SystemExit("Set SRL_AF3_473_DIR to the AlphaFold Server output folder af3_srl473_serca2a (not redistributed; see README).")
OUT_DIR = os.environ.get("SRL_AF3_OUT_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
os.makedirs(OUT_DIR, exist_ok=True)
PREFIX = os.path.join(DIR, "fold_srl_473_canonical_serca2a")
MODELS = [0, 1, 2, 3, 4]

# 473-aa numbering: 1-20 = signal peptide; 21-473 = canonical core = 932-aa residues 480-932 (offset +459).
REGIONS = {
    "SRL_1_20_signal": [1, 20],
    "SRL_21_473_core": [21, 473],
    "SRL_all": [1, 473],
}
DIST_REGIONS = {
    "signal_1_20": [1, 20],
    "core_21_473": [21, 473],
    "SRL_all": [1, 473],
}


def load_cif_atoms(path):
    chains, res, names, xyz, bfac = [], [], [], [], []
    for line in open(path):
        if line.startswith("ATOM "):
            f = line.split()
            if f[2] == "H" or f[3] == "H":
                continue
            chains.append(f[6]); res.append(int(f[8])); names.append(f[3])
            xyz.append((float(f[10]), float(f[11]), float(f[12])))
            bfac.append(float(f[14]))
    return (np.array(chains), np.array(res), np.array(names), np.array(xyz, dtype=float), np.array(bfac))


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


def atom_pairs_within(xyz_a, res_a, nm_a, xyz_b, res_b, nm_b, thr, chunk=256):
    out = []
    for s in range(0, len(xyz_a), chunk):
        a = xyz_a[s:s + chunk]
        d2 = ((a[:, None, :] - xyz_b[None, :, :]) ** 2).sum(-1)
        ii, jj = np.where(d2 < thr * thr)
        for u, v in zip(ii, jj):
            out.append({"srl_res": int(res_a[s + u]), "srl_atom": str(nm_a[s + u]),
                        "serca2a_res": int(res_b[v]), "serca2a_atom": str(nm_b[v]),
                        "dist_A": round(float(np.sqrt(d2[u, v])), 3)})
    out.sort(key=lambda d: d["dist_A"])
    return out


def verify_job_request():
    """Check the job_request.json sequence, seed and version against the verified inputs."""
    chk = {}
    jr_path = PREFIX + "_job_request.json"
    jr = json.load(open(jr_path))[0]
    sa = jr["sequences"][0]["proteinChain"]["sequence"]
    sb = jr["sequences"][1]["proteinChain"]["sequence"]
    chk["job_name"] = jr.get("name")
    chk["modelSeeds"] = [str(s) for s in jr.get("modelSeeds", [])]
    chk["dialect"] = jr.get("dialect"); chk["version"] = jr.get("version")
    chk["chainA_len"] = len(sa); chk["chainB_len"] = len(sb)
    chk["chainA_count"] = jr["sequences"][0]["proteinChain"].get("count")
    chk["chainB_count"] = jr["sequences"][1]["proteinChain"].get("count")
    chk["chainA_sha256"] = hashlib.sha256(sa.encode()).hexdigest()
    chk["chainB_sha256"] = hashlib.sha256(sb.encode()).hexdigest()
    # cross-check against the verified package inputs (FASTA + metadata), if present
    fasta = os.path.join(PKG_ROOT, "inputs", "SRL_sequences_verified.fasta")
    meta = os.path.join(PKG_ROOT, "inputs", "SRL_sequence_metadata.json")
    recs = {}
    if os.path.isfile(fasta):
        name = None
        for line in open(fasta):
            if line.startswith(">"):
                name = line[1:].strip().split()[0]; recs[name] = ""
            else:
                recs[name] += line.strip()
        s932 = recs.get("SRL_932_UniProt_Q86TD4-1_NATURAL_4C_haplotype", "")
        s473 = recs.get("SRL_473_canonical_ENSP00000382518", "")
        sser = recs.get("SERCA2a_ATP2A2_isoform2_P16615-2", "")
        chk["chainA_equals_fasta_473"] = (sa == s473)
        chk["chainB_equals_fasta_SERCA2a"] = (sb == sser)
        chk["chainA_equals_932_1_20_plus_480_932"] = bool(s932) and (sa == s932[:20] + s932[479:])
    if os.path.isfile(meta):
        m = json.load(open(meta))
        chk["chainA_matches_metadata_sha256"] = (m.get("sha256", {}).get("SRL_473_canonical_ENSP00000382518") == chk["chainA_sha256"])
        chk["chainB_matches_metadata_sha256"] = (m.get("sha256", {}).get("SERCA2a_ATP2A2_isoform2_P16615-2") == chk["chainB_sha256"])
    chk["expected_seed_11286"] = (chk["modelSeeds"] == ["11286"])
    chk["residue_map"] = "473 pos i (21-473) = 932 pos i+459 (480-932); residues 294/296 of the 932 numbering are absent from the 473 canonical sequence (they lie in the 21-479 long-form insertion)"
    return chk


def analyze():
    out = {"job": os.path.basename(PREFIX), "isoform": "473",
           "sequence_variant": "SRL 473 aa canonical short isoform (ENSP00000382518 = UniProt Q86TD4-2; = 932 aa residues 1-20 + 480-932) + SERCA2a (P16615-2)",
           "seed": 11286, "n_models": 5, "per_model": {},
           "job_request_check": verify_job_request()}

    ch0, rs0, nm0, xy0, bf0 = load_cif_atoms(PREFIX + "_model_0.cif")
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
        ch, rs, nm, xyz, bf = load_cif_atoms(f"{PREFIX}_model_{k}.cif")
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
        mca = nm == "CA"
        def region(lo, hi, chn="A"):
            v = bf[(ch == chn) & (rs >= lo) & (rs <= hi) & mca]
            return {"n": int(len(v)), "mean": float(np.mean(v)), "median": float(np.median(v)),
                    "min": float(np.min(v)), "max": float(np.max(v))}
        r["plddt_CA"] = {name: region(lo, hi) for name, (lo, hi) in REGIONS.items()}
        r["plddt_CA"]["SERCA2a_all"] = region(1, 997, "B")

        xA = xyz[ch == "A"]; rA = rs[ch == "A"]; nA = nm[ch == "A"]
        xB = xyz[ch == "B"]; rB = rs[ch == "B"]; nB = nm[ch == "B"]

        def srl_min(lo, hi):
            sel = (rA >= lo) & (rA <= hi)
            md = min_dist(xA[sel], xB)
            if md is None:
                return None
            d, i, j = md
            return {"min_dist_A": round(d, 3), "srl_res": int(rA[sel][i]), "srl_atom": str(nA[sel][i]),
                    "serca2a_res": int(rB[j]), "serca2a_atom": str(nB[j])}
        r["serca2a_min_heavy_atom_dist"] = {name: srl_min(lo, hi) for name, (lo, hi) in DIST_REGIONS.items()}

        # interface contact residues within 4.5 A
        mind = np.empty(len(xA))
        for s0 in range(0, len(xA), 256):
            a = xA[s0:s0 + 256]
            mind[s0:s0 + 256] = np.sqrt(((a[:, None, :] - xB[None, :, :]) ** 2).sum(-1)).min(1)
        close = np.where(mind <= 4.5)[0]
        r["srl_res_within_4.5A_of_serca2a"] = int(len(np.unique(rA[close])))
        r["srl_res_within_4.5A_list"] = sorted(set(int(x) for x in rA[close]))

        # steric-clash diagnostics (AF3 summary has_clash is 0.0 for all 5 models; check the atoms directly)
        pairs = atom_pairs_within(xA, rA, nA, xB, rB, nB, 2.5)
        r["clash_check"] = {
            "summary_has_clash": sc.get("has_clash"),
            "closest_pair": r["serca2a_min_heavy_atom_dist"]["SRL_all"],
            "atom_pairs_lt_1.0A": sum(1 for p in pairs if p["dist_A"] < 1.0),
            "atom_pairs_lt_1.5A": sum(1 for p in pairs if p["dist_A"] < 1.5),
            "atom_pairs_lt_2.0A": sum(1 for p in pairs if p["dist_A"] < 2.0),
            "atom_pairs_lt_2.5A": len(pairs),
            "closest_pairs": pairs[:8],
            "steric_clash_artifact": bool(pairs and pairs[0]["dist_A"] < 1.5),
        }
        out["per_model"][str(k)] = r

    def agg(path):
        vals = []
        for k in MODELS:
            v = out["per_model"][str(k)]
            for kk in path:
                v = v[kk]
            vals.append(v)
        return {"min": float(min(vals)), "max": float(max(vals)), "mean": float(sum(vals) / len(vals)), "values": vals}

    out["aggregate"] = {
        "iptm": agg(["summary", "iptm"]),
        "ptm": agg(["summary", "ptm"]),
        "chain_ptm_SRL": {"min": min(out["per_model"][str(k)]["summary"]["chain_ptm"][0] for k in MODELS),
                          "max": max(out["per_model"][str(k)]["summary"]["chain_ptm"][0] for k in MODELS),
                          "values": [out["per_model"][str(k)]["summary"]["chain_ptm"][0] for k in MODELS]},
        "chain_ptm_SERCA2a": {"min": min(out["per_model"][str(k)]["summary"]["chain_ptm"][1] for k in MODELS),
                              "max": max(out["per_model"][str(k)]["summary"]["chain_ptm"][1] for k in MODELS),
                              "values": [out["per_model"][str(k)]["summary"]["chain_ptm"][1] for k in MODELS]},
        "pae_srl_to_serca2a_min": agg(["pae_srl_to_serca2a", "min"]),
        "pae_srl_to_serca2a_median": agg(["pae_srl_to_serca2a", "median"]),
        "pae_serca2a_to_srl_min": agg(["pae_serca2a_to_srl", "min"]),
        "pae_serca2a_to_srl_median": agg(["pae_serca2a_to_srl", "median"]),
        "fraction_disordered": agg(["summary", "fraction_disordered"]),
    }
    for name in REGIONS:
        out["aggregate"]["plddt_" + name] = agg(["plddt_CA", name, "mean"])
    out["aggregate"]["plddt_SERCA2a_all"] = agg(["plddt_CA", "SERCA2a_all", "mean"])
    for name in DIST_REGIONS:
        out["aggregate"]["dist_" + name] = agg(["serca2a_min_heavy_atom_dist", name, "min_dist_A"])
    out["aggregate"]["has_clash_summary_flag"] = [out["per_model"][str(k)]["summary"]["has_clash"] for k in MODELS]
    out["aggregate"]["n_models_with_steric_clash_artifact_lt_1.5A"] = sum(
        1 for k in MODELS if out["per_model"][str(k)]["clash_check"]["steric_clash_artifact"])
    out["aggregate"]["min_dist_core_by_model"] = [
        out["per_model"][str(k)]["serca2a_min_heavy_atom_dist"]["core_21_473"]["min_dist_A"] for k in MODELS]
    out["aggregate"]["srl_res_within_4.5A_per_model"] = [
        out["per_model"][str(k)]["srl_res_within_4.5A_of_serca2a"] for k in MODELS]
    out["aggregate"]["interpretation"] = (
        "low-confidence / uninformative negative: even after removing the whole 459-aa acidic long-form IDR "
        "(canonical 473-aa short form = 932 residues 1-20 + 480-932), AF3 did not predict a high-confidence static "
        "1:1 SRL-SERCA2a interface (ipTM 0.15-0.17; cross-chain PAE median 30.6-31.1 A, min 27.1-28.9 A; core "
        "21-473 pLDDT 75.8-76.3, SERCA2a 82.6-84.4). NOT evidence that SRL never binds SERCA2a: static prediction "
        "limit; no membrane, no cofactors/ions (ATP/Ca2+), no full-length charge context. model_4 carries a steric "
        "collision artifact (SRL loop 399-410 vs SERCA2a N-terminal tail 26-30; min heavy-atom distance 0.32 A, "
        "4 atom pairs < 1.0 A) although the AF3 has_clash flag is 0.0 in 5/5 models; its contact is not an interface. "
        "Single seed per condition (n=1): the 5 models are not independent replicates; statistics are descriptive only.")

    json.dump(out, open(os.path.join(OUT_DIR, "af3_srl473_serca2a_audit.json"), "w"), indent=1)

    # ---------------- combined 15-model comparison (932, 857, 473 complexes) ----------------
    comp = {"jobs": {
        "932": {"seed": 11284, "sequence": "SRL 932 aa, UniProt Q86TD4-1 (natural 4-C haplotype; S294/A296) + SERCA2a (P16615-2)", "dir": "af3_srl932_serca2a"},
        "857": {"seed": 11285, "sequence": "SRL 857 aa, ENSP00000660635 (5-C reference bypass product; N294/S296) + SERCA2a (P16615-2)", "dir": "af3_srl857_serca2a"},
        "473": {"seed": 11286, "sequence": "SRL 473 aa, canonical short isoform ENSP00000382518 = Q86TD4-2 (= 932 residues 1-20 + 480-932) + SERCA2a (P16615-2)", "dir": "af3_srl473_serca2a"},
    }, "n_models_total": 15, "rows": [], "summary_by_isoform": {}}

    a932 = json.load(open(os.path.join(OUT_DIR, "af3_srl932_serca2a_audit.json")))
    a857 = json.load(open(os.path.join(OUT_DIR, "af3_srl857_serca2a_audit.json")))
    audits = {"932": a932, "857": a857, "473": out}
    for key in ("932", "857", "473"):
        o = audits[key]; a = o["aggregate"]
        comp["summary_by_isoform"][key] = {
            "iptm": [a["iptm"]["min"], a["iptm"]["max"]],
            "ptm": [a["ptm"]["min"], a["ptm"]["max"]],
            "chain_ptm_SRL": [a["chain_ptm_SRL"]["min"], a["chain_ptm_SRL"]["max"]],
            "chain_ptm_SERCA2a": [a["chain_ptm_SERCA2a"]["min"], a["chain_ptm_SERCA2a"]["max"]],
            "pae_min": [a["pae_srl_to_serca2a_min"]["min"], a["pae_srl_to_serca2a_min"]["max"]],
            "pae_median": [a["pae_srl_to_serca2a_median"]["min"], a["pae_srl_to_serca2a_median"]["max"]],
            "plddt": {k_: [round(v["min"], 2), round(v["max"], 2)] for k_, v in a.items() if k_.startswith("plddt_")},
            "dist": {k_: [v["min"], v["max"]] for k_, v in a.items() if k_.startswith("dist_")},
        }
        for m in map(str, range(5)):
            r = o["per_model"][m]
            s = r["summary"]
            row = {"isoform": key, "model": int(m), "seed": comp["jobs"][key]["seed"],
                   "iptm": s["iptm"], "ptm": s["ptm"],
                   "chain_ptm_SRL": s["chain_ptm"][0], "chain_ptm_SERCA2a": s["chain_ptm"][1],
                   "pae_min": round(r["pae_srl_to_serca2a"]["min"], 2),
                   "pae_median": round(r["pae_srl_to_serca2a"]["median"], 2),
                   "plddt_SERCA2a_mean": round(r["plddt_CA"]["SERCA2a_all"]["mean"], 1),
                   "n_contact_res_le_4.5A": r["srl_res_within_4.5A_of_serca2a"]}
            if key == "932":
                row.update({"plddt_IDR": round(r["plddt_CA"]["SRL_21_479_IDR"]["mean"], 1),
                            "plddt_core": round(r["plddt_CA"]["SRL_480_932_core"]["mean"], 1),
                            "plddt_segment_deleted": round(r["plddt_CA"]["SRL_405_479_deleted"]["mean"], 1),
                            "dist_segment": r["serca2a_min_heavy_atom_dist"]["deleted_405_479"]["min_dist_A"],
                            "plddt_294": round(r["plddt_CA"]["SRL_294"]["mean"], 1),
                            "plddt_296": round(r["plddt_CA"]["SRL_296"]["mean"], 1),
                            "dist_294": r["serca2a_min_heavy_atom_dist"]["res294"]["min_dist_A"],
                            "dist_296": r["serca2a_min_heavy_atom_dist"]["res296"]["min_dist_A"]})
            elif key == "857":
                row.update({"plddt_IDR": round(r["plddt_CA"]["SRL_21_404_IDR"]["mean"], 1),
                            "plddt_core": round(r["plddt_CA"]["SRL_405_857_core"]["mean"], 1),
                            "dist_segment": r["serca2a_min_heavy_atom_dist"]["IDR_21_404"]["min_dist_A"],
                            "plddt_294": round(r["plddt_CA"]["SRL_294"]["mean"], 1),
                            "plddt_296": round(r["plddt_CA"]["SRL_296"]["mean"], 1),
                            "dist_294": r["serca2a_min_heavy_atom_dist"]["res294"]["min_dist_A"],
                            "dist_296": r["serca2a_min_heavy_atom_dist"]["res296"]["min_dist_A"]})
            else:
                row.update({"plddt_IDR": None,
                            "plddt_core": round(r["plddt_CA"]["SRL_21_473_core"]["mean"], 1),
                            "plddt_signal": round(r["plddt_CA"]["SRL_1_20_signal"]["mean"], 1),
                            "dist_segment": r["serca2a_min_heavy_atom_dist"]["core_21_473"]["min_dist_A"],
                            "dist_signal": r["serca2a_min_heavy_atom_dist"]["signal_1_20"]["min_dist_A"],
                            "clash_artifact": r["clash_check"]["steric_clash_artifact"],
                            "atom_pairs_lt_1.0A": r["clash_check"]["atom_pairs_lt_1.0A"]})
            comp["rows"].append(row)
    comp["interpretation"] = (
        "All three SERCA2a-complex jobs (932 natural 4-C S294/A296 seed 11284; 857 5-C N294/S296 seed 11285; "
        "473 canonical short form seed 11286) fail to give a high-confidence static 1:1 interface: ipTM 0.18-0.23 "
        "(932), 0.17-0.19 (857), 0.15-0.17 (473); cross-chain PAE median 31.5 (932), 31.3-31.5 (857), 30.6-31.1 A "
        "(473). Removing the entire 459-aa acidic IDR (473) does not restore a confident interface - ipTM is "
        "if anything lower - so the low static AF3 confidence is not explained by the IDR alone; in these single-seed "
        "static predictions the C-terminal core does not form a fixed 1:1 SERCA2a dock. Core pLDDT in the complexes: 932 "
        "71.8-76.0, 857 74.7-76.3, 473 75.8-76.3 (descriptive only; single seed per condition, n=1). model_4 of 473 is a steric-clash artifact (0.32 A; has_clash "
        "flag 0.0). Low-confidence negatives, not evidence of no binding (Ca2+-dependent/transient binding; no "
        "membrane, cofactors or full-length charge context in this static test). Residues 294/296 are absent "
        "from the 473 canonical sequence.")
    json.dump(comp, open(os.path.join(OUT_DIR, "af3_serca2a_15model_comparison.json"), "w"), indent=1)

    a = out["aggregate"]
    print(f"== 473: ipTM {a['iptm']['min']:.2f}-{a['iptm']['max']:.2f} pTM {a['ptm']['min']:.2f}-{a['ptm']['max']:.2f} "
          f"chainPTM SRL {a['chain_ptm_SRL']['min']:.2f}-{a['chain_ptm_SRL']['max']:.2f} / SERCA2a {a['chain_ptm_SERCA2a']['min']:.2f}-{a['chain_ptm_SERCA2a']['max']:.2f} "
          f"PAEmin {a['pae_srl_to_serca2a_min']['min']:.1f}-{a['pae_srl_to_serca2a_min']['max']:.1f} PAEmed {a['pae_srl_to_serca2a_median']['min']:.1f}-{a['pae_srl_to_serca2a_median']['max']:.1f}")
    for kk in ["plddt_SRL_1_20_signal", "plddt_SRL_21_473_core", "plddt_SRL_all", "plddt_SERCA2a_all"]:
        print("   ", kk, round(a[kk]["min"], 2), round(a[kk]["max"], 2), [round(x, 1) for x in a[kk]["values"]])
    for kk in ["dist_signal_1_20", "dist_core_21_473", "dist_SRL_all"]:
        print("   ", kk, a[kk]["min"], a[kk]["max"], a[kk]["values"])
    for m in map(str, range(5)):
        r = out["per_model"][m]
        print("    m" + m, "ipTM", r["summary"]["iptm"], "PAEmin/med", round(r["pae_srl_to_serca2a"]["min"], 2),
              round(r["pae_srl_to_serca2a"]["median"], 2), "dmin", r["clash_check"]["closest_pair"],
              "pairs<1A", r["clash_check"]["atom_pairs_lt_1.0A"], "clash?", r["clash_check"]["steric_clash_artifact"])
    print("wrote 473 audit + 15-model comparison")


if __name__ == "__main__":
    analyze()
