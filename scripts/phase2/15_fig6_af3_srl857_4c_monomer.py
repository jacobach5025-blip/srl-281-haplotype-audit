#!/usr/bin/env python3
"""Figure 6 — the THIRD completed AlphaFold Server job: SRL 857 4-C haplotype (S294/A296) monomer, seed 11287, 5 models.
Output (package: figures/): fig6_af3_srl857_4c_monomer_audit.png (300 dpi)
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
DIR = os.environ.get("SRL_AF3_MON857_4C_DIR") or (os.path.join(RS, "af3_srl857_4c_monomer") if RS else None)
if not (DIR and os.path.isdir(DIR)):
    raise SystemExit("Set SRL_AF3_MON857_4C_DIR to the AlphaFold Server output folder af3_srl857_4c_monomer (not redistributed; see README).")
PREFIX = os.path.join(DIR, "fold_srl_857_4c_haplotype")
RESDIR = os.environ.get("SRL_AF3_RES_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
AUD = json.load(open(os.path.join(RESDIR, "af3_srl857_4c_monomer_audit.json")))
OUTDIR = os.environ.get("SRL_AF3_FIG_DIR") or os.path.join(PKG_ROOT, "figures")
os.makedirs(OUTDIR, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.0, "axes.titlesize": 10.0,
                     "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
                     "axes.linewidth": 0.8, "savefig.dpi": 300, "figure.dpi": 300})
NAVY = "#1B2A41"; TERRA = "#B05A3C"; TEAL = "#2B6654"; GOLD = "#C8A45C"; GREY = "#8A97A8"


def ca(k):
    xs, ys = [], []
    for line in open(f"{PREFIX}_model_{k}.cif"):
        if line.startswith("ATOM "):
            f = line.split()
            if f[3] == "CA" and f[6] == "A":
                xs.append(int(f[8])); ys.append(float(f[14]))
    o = np.argsort(xs); return np.array(xs)[o], np.array(ys)[o]


fig = plt.figure(figsize=(13.5, 8.8))
gs = GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.24, left=0.07, right=0.975, top=0.86, bottom=0.08)
fig.suptitle("Figure 6 · AF3 SRL 857 (4-C; S294/A296) monomer · seed 11287 · 5 models — high core pLDDT, low-pLDDT IDR",
             fontsize=12.0, fontweight="bold", y=0.955)
fig.text(0.5, 0.917, "pTM 0.51–0.52 · fraction_disordered 0.51–0.52 · has_clash 0 · 294/296 pLDDT 17.9–22.2 — single seed (n=1 per condition); descriptive monomer statistics only",
         ha="center", fontsize=8.4, color=NAVY)

axA = fig.add_subplot(gs[0, :])
axA.axvspan(21, 404, color="#FBEFD5", zorder=0); axA.axvspan(405, 857, color="#DDEFE4", zorder=0)
xs, ys = ca(0)
axA.plot(xs, ys, lw=0.9, color=NAVY)
axA.axvline(294, color=TERRA, ls=":", lw=1.0); axA.axvline(296, color=TERRA, ls=":", lw=1.0)
axA.text(305, 46, "294/296", ha="left", fontsize=7.4, color=TERRA)
axA.axhline(50, ls="--", lw=0.8, color=GREY)
axA.text(850, 52, "pLDDT 50", ha="right", fontsize=7.4, color=GREY)
axA.text(212, 72, "IDR 21–404: mean 22.0–22.4 (fully disordered)", ha="center", va="top", fontsize=8.2, color="#8A6A2C")
axA.text(631, 8, "C-terminal core 405–857: mean 86.5–86.8 (high pLDDT)", ha="center", va="bottom", fontsize=8.2, color=TEAL)
axA.set_xlim(1, 857); axA.set_ylim(0, 100)
axA.set_xlabel("SRL 857-aa residue (4-C haplotype, S294/A296)"); axA.set_ylabel("CA pLDDT (model_0)")
axA.set_title("A  SRL 857 4-C monomer pLDDT (model_0) — high core pLDDT, low-pLDDT IDR", loc="left", fontweight="bold")

axB = fig.add_subplot(gs[1, 0])
per = AUD["per_model"]; ms = [str(k) for k in range(5)]
x = np.arange(5); w = 0.3
ptm = [per[m]["summary"]["ptm"] for m in ms]; fd = [per[m]["summary"]["fraction_disordered"] for m in ms]
axB.bar(x - w / 2, ptm, w, label="pTM", color=NAVY)
axB.bar(x + w / 2, fd, w, label="fraction_disordered", color=GOLD)
for i in range(5):
    axB.text(x[i] - w / 2, ptm[i] + 0.012, f"{ptm[i]:.2f}", ha="center", fontsize=7.0)
    axB.text(x[i] + w / 2, fd[i] + 0.012, f"{fd[i]:.2f}", ha="center", fontsize=7.0)
axB.set_xticks(x); axB.set_xticklabels([f"model_{i}" for i in range(5)])
axB.set_ylim(0, 0.75); axB.set_ylabel("score / fraction")
axB.set_title("B  pTM 0.51–0.52, fraction_disordered 0.51–0.52 (has_clash 0 in 5/5)", loc="left", fontweight="bold")
axB.legend(fontsize=7.4, frameon=False, loc="upper right")

axC = fig.add_subplot(gs[1, 1])
core = [per[m]["plddt_CA"]["SRL_405_857_core"]["mean"] for m in ms]
idr = [per[m]["plddt_CA"]["SRL_21_404_IDR"]["mean"] for m in ms]
p294 = [per[m]["plddt_CA"]["SRL_294"]["mean"] for m in ms]
p296 = [per[m]["plddt_CA"]["SRL_296"]["mean"] for m in ms]
w4 = 0.2
axC.bar(x - 1.5 * w4, core, w4, label="core 405–857", color=TEAL)
axC.bar(x - 0.5 * w4, idr, w4, label="IDR 21–404", color="#8E6C2C")
axC.bar(x + 0.5 * w4, p294, w4, label="294 (S)", color=GOLD)
axC.bar(x + 1.5 * w4, p296, w4, label="296 (A)", color=TERRA)
axC.axhline(50, ls="--", lw=0.8, color=GREY)
axC.set_xticks(x); axC.set_xticklabels([f"model_{i}" for i in range(5)])
axC.set_ylim(0, 118); axC.set_ylabel("mean CA pLDDT")
axC.set_title("C  Region pLDDT — core 86.5–86.8; IDR 22.0–22.4; 294/296 17.9–22.2", loc="left", fontweight="bold")
axC.legend(fontsize=7.0, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.0), columnspacing=0.9, handlelength=1.2)

fig.text(0.07, 0.010, "Source: AlphaFold Server job SRL_857_4C_haplotype (seed 11287; 5 models; input af3_srl857_4Chap_monomer.json). "
         "AF3 Server output — subject to AlphaFold Server Output Terms of Use. Monomer fold only; no binding test in this job.\n"
         "Single seed (n=1 per condition); the 5 models are not independent replicates. has_clash 0 is the global AF3 clash flag, not a local-overlap test.",
         fontsize=6.4, color=GREY, va="bottom")
out = os.path.join(OUTDIR, "fig6_af3_srl857_4c_monomer_audit.png")
fig.savefig(out, dpi=300); plt.close(fig)
print("wrote", out)
