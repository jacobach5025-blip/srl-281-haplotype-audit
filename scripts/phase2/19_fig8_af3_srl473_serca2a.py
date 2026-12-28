#!/usr/bin/env python3
"""Figure 8 — the FIFTH completed AlphaFold Server job: SRL 473 canonical short isoform (ENSP00000382518 = Q86TD4-2;
residues 1-20 + 480-932 of the 932-aa protein) + SERCA2a (P16615-2), job SRL_473_canonical__SERCA2a, seed 11286, 5 models.
Output (package: figures/): fig8_af3_srl473_serca2a_audit.png (300 dpi)
Honest framing: even with the whole 459-aa acidic IDR removed, AF3 still did not predict a high-confidence static
1:1 interface (ipTM 0.15-0.17; cross-chain PAE median 30.6-31.1 A) — low-confidence negative, NOT evidence of no binding.
model_4 contact is a steric-clash artifact (0.32 A, 4 atom pairs < 1.0 A; has_clash flag 0.0).
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

HERE = os.path.dirname(os.path.abspath(__file__))
PKG_ROOT = os.path.dirname(os.path.dirname(HERE))
_rs_cands = [os.environ.get("SRL281_RESEARCH"),
             os.path.join(PKG_ROOT, "..", "..", "research", "srl-281"),
             os.path.join(PKG_ROOT, "..", "research", "srl-281")]
RS = next((os.path.abspath(c) for c in _rs_cands if c and os.path.isdir(c)), None)
D473 = (os.environ.get("SRL_AF3_473_DIR") or os.environ.get("SRL_AF3_SRL473_DIR")
        or (os.path.join(RS, "af3_srl473_serca2a") if RS else None))
if not (D473 and os.path.isdir(D473)):
    raise SystemExit("Set SRL_AF3_473_DIR to the AlphaFold Server output folder af3_srl473_serca2a (not redistributed; see README).")
RESDIR = os.environ.get("SRL_AF3_RES_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
OUTDIR = os.environ.get("SRL_AF3_FIG_DIR") or os.path.join(PKG_ROOT, "figures")
os.makedirs(OUTDIR, exist_ok=True)
PREFIX = os.path.join(D473, "fold_srl_473_canonical_serca2a")
AUD = json.load(open(os.path.join(RESDIR, "af3_srl473_serca2a_audit.json")))

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.0, "axes.titlesize": 10.0,
    "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
    "axes.linewidth": 0.8, "savefig.dpi": 300, "figure.dpi": 300,
})
NAVY = "#1B2A41"; TERRA = "#B05A3C"; TEAL = "#2B6654"; GOLD = "#C8A45C"; GREY = "#8A97A8"


def ca_plddt(prefix, k):
    xs, ys = [], []
    for line in open(f"{prefix}_model_{k}.cif"):
        if line.startswith("ATOM "):
            f = line.split()
            if f[3] == "CA" and f[6] == "A":
                xs.append(int(f[8])); ys.append(float(f[14]))
    o = np.argsort(xs)
    return np.array(xs)[o], np.array(ys)[o]


per = AUD["per_model"]; ms = [str(k) for k in range(5)]
fig = plt.figure(figsize=(13.5, 9.6))
gs = GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.26, left=0.07, right=0.975, top=0.86, bottom=0.07)
fig.suptitle("Figure 8 · AF3 SRL 473 canonical (Q86TD4-2; 932 residues 1–20 + 480–932) + SERCA2a · seed 11286 · 5 models — low-confidence static 1:1 interface",
             fontsize=10.9, fontweight="bold", y=0.955)
fig.text(0.5, 0.917, "ipTM 0.15–0.17 (932 0.18–0.23; 857 0.17–0.19) · cross-chain PAE median 30.6–31.1 Å · core 21–473 pLDDT 75.8–76.3 — low-confidence negative, NOT evidence that SRL never binds SERCA2a",
         ha="center", fontsize=7.6, color=NAVY)

# A confidence scores
axA = fig.add_subplot(gs[0, 0])
iptm = [per[m]["summary"]["iptm"] for m in ms]; ptm = [per[m]["summary"]["ptm"] for m in ms]
cptm_a = [per[m]["summary"]["chain_ptm"][0] for m in ms]; cptm_b = [per[m]["summary"]["chain_ptm"][1] for m in ms]
x = np.arange(5); w = 0.2
axA.bar(x - 1.5 * w, iptm, w, label="ipTM (interface)", color=TERRA)
axA.bar(x - 0.5 * w, ptm, w, label="pTM (complex)", color=NAVY)
axA.bar(x + 0.5 * w, cptm_a, w, label="chain pTM: SRL", color=GOLD)
axA.bar(x + 1.5 * w, cptm_b, w, label="chain pTM: SERCA2a", color=TEAL)
for i in range(5):
    axA.text(x[i] - 1.5 * w, iptm[i] + 0.012, f"{iptm[i]:.2f}", ha="center", fontsize=5.6, color=TERRA, rotation=90, va="bottom")
axA.axhline(0.8, ls="--", lw=1.0, color=GREY)
axA.text(4.42, 0.81, "confident (0.8)", ha="right", va="bottom", fontsize=7.6, color=GREY)
axA.axhline(0.6, ls=":", lw=1.0, color=GREY)
axA.text(4.42, 0.615, "moderate (0.6)", ha="right", va="bottom", fontsize=7.6, color=GREY)
axA.set_xticks(x); axA.set_xticklabels([f"model_{i}" for i in range(5)])
axA.set_ylim(0, 1.08); axA.set_ylabel("confidence score")
axA.set_title("A  Confidence scores by model — interface ipTM far below threshold", loc="left", fontweight="bold", fontsize=9.8)
axA.legend(fontsize=7.0, frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0.0, 0.98))

# B pLDDT profile
axB = fig.add_subplot(gs[0, 1])
axB.axvspan(1, 20, color="#E3E8EE", zorder=0)
axB.axvspan(21, 473, color="#DDEFE4", zorder=0)
xs, ys = ca_plddt(PREFIX, 0)
axB.plot(xs, ys, lw=0.9, color=NAVY)
axB.axhline(50, ls="--", lw=0.8, color=GREY)
axB.text(470, 52, "pLDDT 50", ha="right", va="bottom", fontsize=7.4, color=GREY)
axB.annotate("signal 1–20\nmean 29.0–31.9", xy=(10, 29.5), xytext=(40, 8), fontsize=7.2, color="#54657A",
             ha="left", va="bottom", arrowprops=dict(arrowstyle="->", color="#54657A", lw=0.8))
axB.text(247, 14, "canonical core 21–473 (= 932 residues 480–932)\nmean 75.8–76.3 (5 models)", ha="center", va="bottom", fontsize=8.0, color=TEAL)
axB.set_xlim(1, 473); axB.set_ylim(0, 100)
axB.set_xlabel("SRL 473-aa residue (ENSP00000382518 = Q86TD4-2)"); axB.set_ylabel("CA pLDDT (model_0)")
axB.set_title("B  SRL 473 pLDDT (model_0): no IDR; only the signal peptide is disordered", loc="left", fontweight="bold", fontsize=9.6)

# C cross-chain PAE heatmap, model_0
axC = fig.add_subplot(gs[1, 0])
fd = json.load(open(f"{PREFIX}_full_data_0.json"))
pae = np.array(fd["pae"], dtype=float)
tc = np.array(fd["token_chain_ids"]); tr = np.array(fd["token_res_ids"], dtype=int)
ia = np.where(tc == "A")[0]; ib = np.where(tc == "B")[0]
sub = pae[np.ix_(ia, ib)]
im = axC.imshow(sub, aspect="auto", cmap="viridis_r", vmin=14, vmax=31.5, extent=(1, 997, 473, 1), interpolation="nearest")
axC.set_xlabel("SERCA2a residue (chain B, 1–997)"); axC.set_ylabel("SRL 473 residue (chain A, 1–473)")
axC.set_title("C  Cross-chain PAE, model_0 (SRL 473 → SERCA2a) — median 30.7 Å, min 27.1 Å", loc="left", fontweight="bold", fontsize=9.4)
cb = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.02)
cb.set_label("PAE (Å), colour clipped at 14–31.5")
axC.axhline(20, color="white", lw=0.6, ls="--")
axC.text(20, 13, "signal→core boundary (20)", color="white", fontsize=7.2, va="bottom")

# D min distances per region
axD = fig.add_subplot(gs[1, 1])
dk = [("signal_1_20", "signal 1–20", "#8A97A8", -0.5), ("core_21_473", "core 21–473", TEAL, 0.5)]
for key, lab, col, off in dk:
    vals = [per[m]["serca2a_min_heavy_atom_dist"][key]["min_dist_A"] for m in ms]
    axD.bar(x + off * 0.38, vals, 0.36, label=lab, color=col)
for i in range(5):
    cv = per[str(i)]["serca2a_min_heavy_atom_dist"]["core_21_473"]["min_dist_A"]
    axD.text(x[i] + 0.19, cv + 0.7, f"{cv:.2f}", ha="center", va="bottom", fontsize=6.6, color=TEAL)
axD.axhline(4.5, ls="--", lw=1.0, color=GREY)
axD.text(0.99, 0.06, "contact cut-off 4.5 Å", transform=axD.transAxes, ha="right", va="bottom", fontsize=7.2, color="#54657A",
         bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.0))
axD.annotate("0.32 Å — m4 clash artifact\n(loop 407 · SERCA2a 26; 4 pairs <1.0 Å)",
             xy=(4.19, 0.323), xytext=(0.05, 20.0), fontsize=7.0, color="#8E4139", ha="left",
             arrowprops=dict(arrowstyle="->", color="#8E4139", lw=0.9))
axD.set_xticks(x); axD.set_xticklabels([f"model_{i}" for i in range(5)])
axD.set_ylim(0, 46); axD.set_ylabel("min heavy-atom distance to SERCA2a (Å)")
axD.set_title("D  Closest approach to SERCA2a — core 1.90–2.59 Å; m4 is a clash", loc="left", fontweight="bold", fontsize=9.6)
axD.legend(fontsize=7.0, frameon=False, loc="upper right")

fig.text(0.07, 0.010, "Source: AF3 job SRL_473_canonical__SERCA2a (seed 11286; 5 models; SRL 473 = Q86TD4-2 = 932 residues 1–20 + 480–932 + SERCA2a P16615-2). "
         "AF3 Server output — subject to Output Terms of Use. Low-confidence negative for a static 1:1 interface.\n"
         "Not evidence of no binding. Single seed (n=1 per condition). has_clash 0.0 = global AF3 flag; local 0.32 Å overlap in model_4 remains.",
         fontsize=6.2, color=GREY, va="bottom")
out = os.path.join(OUTDIR, "fig8_af3_srl473_serca2a_audit.png")
fig.savefig(out, dpi=300); plt.close(fig)
print("wrote", out)
