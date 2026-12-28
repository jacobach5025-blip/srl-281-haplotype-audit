#!/usr/bin/env python3
"""Figure 7 — the FOURTH completed AlphaFold Server job: SRL 932 natural 4-C (Q86TD4-1; S294/A296) monomer, seed 11281, 5 models,
with the 857 4-C monomer (seed 11287) beside it for a static monomer comparison.
Output: fig7_af3_srl932_monomer_audit.png (300 dpi)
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
DIR = os.environ.get("SRL_AF3_MON932_DIR") or (os.path.join(RS, "af3_srl932_monomer") if RS else None)
if not (DIR and os.path.isdir(DIR)):
    raise SystemExit("Set SRL_AF3_MON932_DIR to the AlphaFold Server output folder af3_srl932_monomer (not redistributed; see README).")
PREFIX = os.path.join(DIR, "fold_srl_932_q86td4_1")
RESDIR = os.environ.get("SRL_AF3_RES_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
A932 = json.load(open(os.path.join(RESDIR, "af3_srl932_monomer_audit.json")))
A857 = json.load(open(os.path.join(RESDIR, "af3_srl857_4c_monomer_audit.json")))
OUTDIR = os.environ.get("SRL_AF3_FIG_DIR") or os.path.join(PKG_ROOT, "figures"); os.makedirs(OUTDIR, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.0, "axes.titlesize": 10.0,
                     "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
                     "axes.linewidth": 0.8, "savefig.dpi": 300, "figure.dpi": 300})
NAVY = "#1B2A41"; TERRA = "#B05A3C"; TEAL = "#2B6654"; GOLD = "#C8A45C"; GREY = "#8A97A8"

def ca(prefix, k):
    xs, ys = [], []
    for line in open(f"{prefix}_model_{k}.cif"):
        if line.startswith("ATOM "):
            f = line.split()
            if f[3] == "CA" and f[6] == "A":
                xs.append(int(f[8])); ys.append(float(f[14]))
    o = np.argsort(xs); return np.array(xs)[o], np.array(ys)[o]

fig = plt.figure(figsize=(13.5, 9.0))
gs = GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.28, left=0.07, right=0.975, top=0.855, bottom=0.075)
fig.suptitle("Figure 7 · AF3 SRL 932 (natural 4-C; S294/A296) monomer · seed 11281 · 5 models — core 86.0–86.4; 857 4-C monomer 86.5–86.8",
             fontsize=12.0, fontweight="bold", y=0.955)
fig.text(0.5, 0.917, "pTM 0.48–0.49 · fraction_disordered 0.55 (5/5) · has_clash 0 · 405–479 loop 24.5–25.2 — single seed (n=1 per condition); descriptive monomer statistics only",
         ha="center", fontsize=8.4, color=NAVY)

axA = fig.add_subplot(gs[0, :])
axA.axvspan(21, 404, color="#FBEFD5", zorder=0); axA.axvspan(405, 479, color="#F6D9D2", zorder=0); axA.axvspan(480, 932, color="#DDEFE4", zorder=0)
xs, ys = ca(PREFIX, 0)
axA.plot(xs, ys, lw=0.9, color=NAVY)
axA.axvline(294, color=TERRA, ls=":", lw=1.0); axA.axvline(296, color=TERRA, ls=":", lw=1.0)
axA.text(305, 46, "294/296", ha="left", fontsize=7.4, color=TERRA)
axA.axhline(50, ls="--", lw=0.8, color=GREY)
axA.text(926, 52, "pLDDT 50", ha="right", fontsize=7.4, color=GREY)
axA.text(212, 74, "IDR 21–479: mean 22.9–23.3 (fully disordered)", ha="center", va="top", fontsize=8.0, color="#8A6A2C")
axA.text(442, 78, "deleted\n405–479\n24.5–25.2", ha="center", va="top", fontsize=7.4, color="#8A3B28")
axA.text(706, 8, "C-terminal core 480–932: mean 86.0–86.4 (high pLDDT)", ha="center", va="bottom", fontsize=8.2, color=TEAL)
axA.set_xlim(1, 932); axA.set_ylim(0, 100)
axA.set_xlabel("SRL 932-aa residue (natural 4-C, Q86TD4-1, S294/A296)"); axA.set_ylabel("CA pLDDT (model_0)")
axA.set_title("A  SRL 932 natural monomer pLDDT (model_0) — high core pLDDT, low-pLDDT IDR + deleted loop", loc="left", fontweight="bold")

ms = [str(k) for k in range(5)]; x = np.arange(5); w = 0.38
A = A932["per_model"]; B = A857["per_model"]

axB = fig.add_subplot(gs[1, 0])
t932 = [A[m]["summary"]["ptm"] for m in ms]; t857 = [B[m]["summary"]["ptm"] for m in ms]
axB.bar(x - w / 2, t932, w, label="932 natural monomer", color=NAVY)
axB.bar(x + w / 2, t857, w, label="857 4-C monomer", color=GOLD)
for i in range(5):
    axB.text(x[i] - w / 2, t932[i] + 0.01, f"{t932[i]:.2f}", ha="center", fontsize=6.8)
    axB.text(x[i] + w / 2, t857[i] + 0.01, f"{t857[i]:.2f}", ha="center", fontsize=6.8)
axB.set_xticks(x); axB.set_xticklabels([f"model_{i}" for i in range(5)]); axB.set_ylim(0, 0.72)
axB.set_ylabel("pTM"); axB.set_title("B  pTM — 932 0.48–0.49 vs 857 0.51–0.52", loc="left", fontweight="bold")
axB.legend(fontsize=7.0, frameon=False, loc="upper right")

axC = fig.add_subplot(gs[1, 1])
f932 = [A[m]["summary"]["fraction_disordered"] for m in ms]; f857 = [B[m]["summary"]["fraction_disordered"] for m in ms]
axC.bar(x - w / 2, f932, w, label="932 natural monomer", color=NAVY)
axC.bar(x + w / 2, f857, w, label="857 4-C monomer", color=GOLD)
for i in range(5):
    axC.text(x[i] - w / 2, f932[i] + 0.01, f"{f932[i]:.2f}", ha="center", fontsize=6.8)
    axC.text(x[i] + w / 2, f857[i] + 0.01, f"{f857[i]:.2f}", ha="center", fontsize=6.8)
axC.set_xticks(x); axC.set_xticklabels([f"model_{i}" for i in range(5)]); axC.set_ylim(0, 0.72)
axC.set_ylabel("fraction_disordered")
axC.set_title("C  fraction_disordered — 0.55 (5/5) vs 0.51–0.52", loc="left", fontweight="bold")
axC.legend(fontsize=7.0, frameon=False, loc="upper right")

axD = fig.add_subplot(gs[1, 2])
c932 = [A[m]["plddt_CA"]["SRL_480_932_core"]["mean"] for m in ms]
c857 = [B[m]["plddt_CA"]["SRL_405_857_core"]["mean"] for m in ms]
axD.bar(x - w / 2, c932, w, label="932 core 480–932", color=TEAL)
axD.bar(x + w / 2, c857, w, label="857 core 405–857", color="#7BA98F")
for i in range(5):
    axD.text(x[i] - w / 2, c932[i] + 0.6, f"{c932[i]:.1f}", ha="center", fontsize=6.8)
    axD.text(x[i] + w / 2, c857[i] + 0.6, f"{c857[i]:.1f}", ha="center", fontsize=6.8)
axD.set_xticks(x); axD.set_xticklabels([f"model_{i}" for i in range(5)]); axD.set_ylim(0, 118)
axD.set_ylabel("mean CA pLDDT"); axD.set_title("D  Core pLDDT — 86.0–86.4 vs 86.5–86.8", loc="left", fontweight="bold", fontsize=9.2)
axD.legend(fontsize=6.8, frameon=False, loc="upper center", ncol=2, columnspacing=0.8, handlelength=1.2)

fig.text(0.07, 0.010, "Source: AlphaFold Server jobs SRL_932_Q86TD4_1 (seed 11281) and SRL_857_4C_haplotype (seed 11287); 5 models each. "
         "AF3 Server output — subject to AlphaFold Server Output Terms of Use. Static monomer comparison only; no binding test.\n"
         "Single seed (n=1 per condition); the 5 models are not independent replicates; similarity of core pLDDT is descriptive, not a structural-invariance proof.",
         fontsize=6.2, color=GREY, va="bottom")
out = os.path.join(OUTDIR, "fig7_af3_srl932_monomer_audit.png")
fig.savefig(out, dpi=300); plt.close(fig)
print("wrote", out)
