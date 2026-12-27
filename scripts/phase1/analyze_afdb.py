#!/usr/bin/env python3
"""Analyse AlphaFold DB v6 models for SRL (Q86TD4-1 = 932-aa long form; Q86TD4 = 473-aa canonical).

Maps the 75-aa segment (residues 405-479 of the 932-aa form) deleted by the upstream 5' splice site
(splice-bypass 857-aa isoform, ENSP00000660635) onto pLDDT, secondary structure and PAE.
"""
import json, os, statistics

B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D, R = os.path.join(B, "data"), os.path.join(B, "results")
os.makedirs(R, exist_ok=True)

def parse_pdb(path):
    aa = {}; plddt = {}; ss = {}; atoms = []
    helix = set(); sheet = set()
    for line in open(path):
        if line.startswith("ATOM"):
            if line[12:16].strip() == "CA":
                res = int(line[22:26]); aa[res] = line[17:20].strip(); plddt[res] = float(line[60:66])
        elif line.startswith("HELIX"):
            try:
                s = int(line[21:25]); e = int(line[33:37])
                for r in range(s, e + 1): helix.add(r)
            except: pass
        elif line.startswith("SHEET"):
            try:
                s = int(line[22:26]); e = int(line[33:37])
                for r in range(s, e + 1): sheet.add(r)
            except: pass
    for r in aa:
        ss[r] = "H" if r in helix else ("E" if r in sheet else "C")
    return aa, plddt, ss

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
       'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def parse_cif_ss(path, n):
    """Parse AlphaFold DB mmCIF _struct_conf loop -> per-residue SS class (H/E/T/B/C)."""
    lines = open(path).read().split('\n')
    ss = {i: 'C' for i in range(1, n + 1)}
    try:
        start = [i for i, l in enumerate(lines) if l.startswith('_struct_conf.beg_auth_asym_id')][0]
    except IndexError:
        return ss
    j = start
    while j < len(lines) and (lines[j].startswith('_') or lines[j].startswith('loop_')): j += 1
    for k in range(j, len(lines)):
        if lines[k].startswith('#'): break
        parts = lines[k].split()
        if len(parts) < 14: continue
        try:
            s = int(parts[2]); e = int(parts[9]); ctype = parts[6]
        except ValueError:
            continue
        c = 'H' if ctype.startswith('HELX') else ('E' if ctype.startswith('STRN') else ('T' if ctype.startswith('TURN') else 'B'))
        for r in range(s, e + 1):
            if r in ss and ss[r] == 'C': ss[r] = c
    return ss

def analyze(tag, pdb_path, conf_path=None):
    aa3, plddt, ss = parse_pdb(pdb_path)
    n = max(aa3)
    seq = "".join(AA3[aa3[i]] for i in range(1, n + 1))
    conf = json.load(open(conf_path)) if conf_path else None
    out = {"n_res": n, "mean_plddt": round(statistics.mean(plddt.values()), 2)}
    return {"seq": seq, "plddt": plddt, "ss": ss, "conf": conf, "n": n}

x932 = analyze("932", os.path.join(D, "AF-Q86TD4-1-F1-model_v6.pdb"), os.path.join(D, "AF-Q86TD4-1-F1-confidence_v6.json"))
# replace CIF-derived secondary structure (AFDB PDB has no HELIX/SHEET records)
ss_cif = parse_cif_ss(os.path.join(D, "AF-Q86TD4-1-F1-model_v6.cif"), x932["n"])
x932["ss"] = {k: ss_cif[k] for k in ss_cif}
x473 = analyze("473", os.path.join(D, "AF-Q86TD4-F1-model_v6.pdb"))

plddt = x932["plddt"]; ss = x932["ss"]; seq = x932["seq"]

def seg(i, j):
    v = [plddt[k] for k in range(i, j + 1)]
    return {"range": [i, j], "len": j - i + 1, "mean_plddt": round(statistics.mean(v), 2),
            "median_plddt": round(statistics.median(v), 2), "min": round(min(v), 1), "max": round(max(v), 1),
            "frac_ge90": round(sum(1 for t in v if t >= 90) / len(v), 3),
            "frac_70_90": round(sum(1 for t in v if 70 <= t < 90) / len(v), 3),
            "frac_50_70": round(sum(1 for t in v if 50 <= t < 70) / len(v), 3),
            "frac_lt50": round(sum(1 for t in v if t < 50) / len(v), 3),
            "helix_frac": round(sum(1 for k in range(i, j + 1) if ss[k] == "H") / (j - i + 1), 3),
            "sheet_frac": round(sum(1 for k in range(i, j + 1) if ss[k] == "E") / (j - i + 1), 3),
            "turn_frac": round(sum(1 for k in range(i, j + 1) if ss[k] == "T") / (j - i + 1), 3),
            "bend_frac": round(sum(1 for k in range(i, j + 1) if ss[k] == "B") / (j - i + 1), 3),
            "coil_frac": round(sum(1 for k in range(i, j + 1) if ss[k] == "C") / (j - i + 1), 3)}

def comp(i, j):
    s = seq[i - 1:j]
    acidic = sum(1 for c in s if c in "DE"); basic = sum(1 for c in s if c in "KR")
    return {"len": len(s), "D_E_frac": round(acidic / len(s), 3), "K_R_frac": round(basic / len(s), 3),
            "net_charge_approx": acidic * -1 + basic, "P_frac": round(sum(1 for c in s if c == "P") / len(s), 3),
            "G_frac": round(sum(1 for c in s if c == "G") / len(s), 3),
            "E_frac": round(sum(1 for c in s if c == "E") / len(s), 3),
            "S_frac": round(sum(1 for c in s if c == "S") / len(s), 3),
            "unique_aa": len(set(s)), "seq": s}

res = {
    "model": {"entry": "AF-Q86TD4-1-F1", "version": "v6", "n_res": x932["n"],
              "note": "AlphaFold DB v6 prediction for UniProt Q86TD4-1 isoform 2 (932 aa long form). "
                      "Note: Q86TD4-1 differs from the GRCh38-encoded 932-aa sequence at residues 294 (S vs N) and 296 (A vs S)."},
    "whole_932": seg(1, 932),
    "signal_1_20": seg(1, 20),
    "insertion_21_479": seg(21, 479),
    "insertion_retained_21_404": seg(21, 404),
    "DELETED_405_479": seg(405, 479),
    "canonical_part_480_932": seg(480, 932),
    "composition": {"insertion_21_479": comp(21, 479), "retained_21_404": comp(21, 404),
                    "deleted_405_479": comp(405, 479), "canonical_480_932": comp(480, 932)},
    "fraction_of_insertion_plddt_below_50": round(sum(1 for k in range(21, 480) if plddt[k] < 50) / 459, 3),
    "deleted_segment_plddt_lt50_count": sum(1 for k in range(405, 480) if plddt[k] < 50),
    "deleted_segment_low_plddt_positions": [k for k in range(405, 480) if plddt[k] < 50][:20],
}

# PAE analysis for 932 model
pae_raw = json.load(open(os.path.join(D, "AF-Q86TD4-1-F1-predicted_aligned_error_v6.json")))
pae = pae_raw[0]["predicted_aligned_error"]
def pae_block(i, j):  # 1-based inclusive
    vals = [pae[a][b] for a in range(i - 1, j) for b in range(i - 1, j)]
    return round(statistics.mean(vals), 2)
res["pae"] = {
    "deleted_405_479_mean_pae": pae_block(405, 479),
    "insertion_21_404_mean_pae": pae_block(21, 404),
    "canonical_480_932_mean_pae": pae_block(480, 932),
    "deleted_vs_rest_mean_pae": round(statistics.mean(
        [pae[a][b] for a in range(404, 479) for b in list(range(0, 404)) + list(range(479, 932))]), 2),
    "retained21_404_vs_canonical480_932": round(statistics.mean(
        [pae[a][b] for a in range(20, 404) for b in range(479, 932)]), 2),
    "whole_mean_pae": round(statistics.mean([pae[a][b] for a in range(932) for b in range(932)]), 2),
}

# residue-level outline every 5 residues for the deleted region
res["deleted_region_residues"] = [
    {"res": k, "aa": seq[k - 1], "plddt": plddt[k], "ss": ss[k]} for k in range(400, 485)
]
# 473 model summary for comparison (canonical residues 21-473 == 932 residues 480-932)
p473 = x473["plddt"]; s473 = x473["ss"]
def seg473(i, j):
    v = [p473[k] for k in range(i, j + 1)]
    return {"range": [i, j], "mean_plddt": round(statistics.mean(v), 2), "min": round(min(v), 1),
            "frac_lt50": round(sum(1 for t in v if t < 50) / len(v), 3),
            "helix_frac": round(sum(1 for k in range(i, j + 1) if s473[k] == "H") / (j - i + 1), 3)}
res["model_473"] = {"whole": seg473(1, 473), "residues_21_473": seg473(21, 473), "n": x473["n"],
                    "seq_matches_932_480_932": x473["seq"][20:] == seq[479:932],
                    "note": "473 model = UniProt Q86TD4-2 canonical short form; residues 21-473 are identical to 932-aa residues 480-932 (checked)"}
res["ss_source"] = "AlphaFold DB mmCIF _struct_conf (HELX*/STRN->H/E, TURN->T, BEND->B, else C); PDB file itself has no HELIX/SHEET records"
# compare 473 model pLDDT for residues 21-473 with 932 model residues 480-932
res["model_473"]["mean_plddt_473_res21_473"] = round(statistics.mean([p473[k] for k in range(21, 474)]), 2)
res["model_473"]["mean_plddt_932_res480_932"] = round(statistics.mean([plddt[k] for k in range(480, 933)]), 2)

# check the deleted region pLDDT profile in 10-aa windows
res["deleted_profile_10aa_windows"] = [
    {"range": [k, k + 9], "mean_plddt": round(statistics.mean([plddt[t] for t in range(k, k + 10)]), 1),
     "ss": "".join(ss[t] for t in range(k, k + 10))} for k in range(405, 480, 10)]

json.dump(res, open(os.path.join(R, "afdb_structure_analysis.json"), "w"), indent=1)
for k in ["whole_932", "signal_1_20", "insertion_21_479", "insertion_retained_21_404", "DELETED_405_479", "canonical_part_480_932"]:
    print(k, res[k])
print("composition deleted:", {a: b for a, b in res["composition"]["deleted_405_479"].items() if a != "seq"})
print("composition retained:", {a: b for a, b in res["composition"]["retained_21_404"].items() if a != "seq"})
print("composition canonical:", {a: b for a, b in res["composition"]["canonical_480_932"].items() if a != "seq"})
print("PAE:", json.dumps(res["pae"], indent=1))
print("473 model:", json.dumps(res["model_473"], indent=1))
print("profile:")
for w in res["deleted_profile_10aa_windows"]: print("  ", w)
