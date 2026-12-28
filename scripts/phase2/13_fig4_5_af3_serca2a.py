#!/usr/bin/env python3
"""Figures for the TWO completed AlphaFold Server jobs (SRL 932 + SERCA2a, seed 11284; SRL 857 + SERCA2a, seed 11285).
Outputs (package: figures/):
  fig4_af3_srl932_serca2a_audit.png (300 dpi)
  fig5_af3_srl857_serca2a_audit.png (300 dpi)
Honest framing: low-confidence negative for a static 1:1 interface; NOT evidence of no binding.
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
D932 = os.environ.get("SRL_AF3_932_DIR") or (os.path.join(RS, "af3_srl932_serca2a") if RS else None)
D857 = os.environ.get("SRL_AF3_857_DIR") or (os.path.join(RS, "af3_srl857_serca2a") if RS else None)
if not (D932 and os.path.isdir(D932) and D857 and os.path.isdir(D857)):
    raise SystemExit("Set SRL_AF3_932_DIR and SRL_AF3_857_DIR to the AlphaFold Server output folders (not redistributed; see README).")
RESDIR = os.environ.get("SRL_AF3_RES_DIR") or os.path.join(PKG_ROOT, "results", "phase2")
OUTDIR = os.environ.get("SRL_AF3_FIG_DIR") or os.path.join(PKG_ROOT, "figures")
os.makedirs(OUTDIR, exist_ok=True)

SPEC = {
    "932": {
        "dir": D932,
        "prefix": "fold_srl_932_q86td4_1_serca2a",
        "aud": os.path.join(RESDIR, "af3_srl932_serca2a_audit.json"),
        "fig": os.path.join(OUTDIR, "fig4_af3_srl932_serca2a_audit.png"),
        "title": "Figure 4 · AF3 SRL 932 (Q86TD4-1, 4-C natural S294/A296) + SERCA2a · seed 11284 · 5 models — low-confidence static 1:1 interface",
        "subtitle": "ipTM 0.18–0.23 · cross-chain PAE median 31.5 Å (5/5) · 294/296 pLDDT 23.6–26.8 — an uninformative / low-confidence negative, NOT evidence that SRL never binds SERCA2a",
        "len": 932,
        "regions": [("IDR 21–479", 21, 479, "#FBEFD5", "#8A6A2C"), ("deleted 405–479", 405, 479, "#F6C9BE", "#8D452C"), ("core 480–932", 480, 932, "#DDEFE4", "#2B6654")],
        "plddt_labels": [("IDR 21–479\nmean 24.4–26.0 (5 models)", 215, 72, "center", "#8A6A2C"),
                         ("deleted\n405–479\n23.3–24.0", 442, 66, "center", "#8D452C"),
                         ("core 480–932\nmean 71.8–76.0", 706, 14, "center", "#2B6654")],
        "dist_keys": [("res294", "294", "#C8A45C"), ("res296", "296", "#B05A3C"), ("deleted_405_479", "405–479", "#8E4139"), ("core_480_932", "480–932", "#2B6654")],
        "btitle": "B  SRL pLDDT (model_0): the IDR stays disordered (24–26)",
        "dtitle": "D  Closest approach to SERCA2a — 294/296: 0/5 contact (≤4.5 Å)",
        "ctitle": "C  Cross-chain PAE, model_0 (SRL → SERCA2a) — median 31.5 Å, min 18.6 Å",
        "d_annot": ("2.79 Å (m2; local only, no consistent site)", (2.5, 2.79), (0.55, 31.0)),
        "src": "AlphaFold Server job SRL_932_Q86TD4_1__SERCA2a (seed 11284; 5 models).",
    },
    "857": {
        "dir": D857,
        "prefix": "fold_srl_857_ensp00000660635_serca2a",
        "aud": os.path.join(RESDIR, "af3_srl857_serca2a_audit.json"),
        "fig": os.path.join(OUTDIR, "fig5_af3_srl857_serca2a_audit.png"),
        "title": "Figure 5 · AF3 SRL 857 (ENSP00000660635, 5-C reference N294/S296) + SERCA2a · seed 11285 · 5 models — low-confidence static 1:1 interface",
        "subtitle": "ipTM 0.17–0.19 · cross-chain PAE median 31.3–31.5 Å · 294/296 pLDDT 23.0–25.5 — an uninformative / low-confidence negative (same conclusion as 932); NOT evidence that SRL never binds SERCA2a",
        "len": 857,
        "regions": [("IDR 21–404", 21, 404, "#FBEFD5", "#8A6A2C"), ("core 405–857", 405, 857, "#DDEFE4", "#2B6654")],
        "plddt_labels": [("IDR 21–404\nmean 23.5–25.7 (5 models)", 180, 72, "center", "#8A6A2C"),
                         ("core 405–857\nmean 74.7–76.3", 640, 14, "center", "#2B6654")],
        "dist_keys": [("res294", "294", "#C8A45C"), ("res296", "296", "#B05A3C"), ("IDR_21_404", "IDR 21–404", "#8E6C2C"), ("core_405_857", "405–857", "#2B6654")],
        "btitle": "B  SRL 857 pLDDT (model_0): the IDR stays disordered (23–26)",
        "dtitle": "D  Closest approach to SERCA2a — 294/296: 0/5 contact (≤4.5 Å)",
        "ctitle": "C  Cross-chain PAE, model_0 (SRL 857 → SERCA2a) — median 31.3 Å, min 24.2 Å",
        "d_annot": ("0.72 Å (m3; IDR tail, artifact/local)", (3.5, 0.72), (0.45, 32.0)),
        "src": "AlphaFold Server job SRL_857_ENSP00000660635__SERCA2a (seed 11285; 5 models).",
    },
}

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


def draw(key):
    sp = SPEC[key]
    AUD = json.load(open(sp["aud"]))
    per = AUD["per_model"]; ms = [str(k) for k in range(5)]
    prefix = os.path.join(sp["dir"], sp["prefix"])
    fig = plt.figure(figsize=(13.5, 9.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.26, left=0.07, right=0.975, top=0.86, bottom=0.07)
    fig.suptitle(sp["title"], fontsize=11.8, fontweight="bold", y=0.955)
    fig.text(0.5, 0.917, sp["subtitle"], ha="center", fontsize=8.0, color=NAVY)

    # A confidences
    axA = fig.add_subplot(gs[0, 0])
    iptm = [per[m]["summary"]["iptm"] for m in ms]; ptm = [per[m]["summary"]["ptm"] for m in ms]
    cptm_a = [per[m]["summary"]["chain_ptm"][0] for m in ms]; cptm_b = [per[m]["summary"]["chain_ptm"][1] for m in ms]
    x = np.arange(5); w = 0.2
    axA.bar(x - 1.5 * w, iptm, w, label="ipTM (interface)", color=TERRA)
    axA.bar(x - 0.5 * w, ptm, w, label="pTM (complex)", color=NAVY)
    axA.bar(x + 0.5 * w, cptm_a, w, label="chain pTM: SRL", color=GOLD)
    axA.bar(x + 1.5 * w, cptm_b, w, label="chain pTM: SERCA2a", color=TEAL)
    axA.axhline(0.8, ls="--", lw=1.0, color=GREY)
    axA.text(4.42, 0.81, "confident (0.8)", ha="right", va="bottom", fontsize=7.6, color=GREY)
    axA.axhline(0.6, ls=":", lw=1.0, color=GREY)
    axA.text(4.42, 0.615, "moderate (0.6)", ha="right", va="bottom", fontsize=7.6, color=GREY)
    axA.set_xticks(x); axA.set_xticklabels([f"model_{i}" for i in range(5)])
    axA.set_ylim(0, 1.08); axA.set_ylabel("confidence score")
    axA.set_title("A  Confidence scores by model — interface ipTM far below threshold", loc="left", fontweight="bold")
    axA.legend(fontsize=7.0, frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0.0, 0.98))

    # B pLDDT profile
    axB = fig.add_subplot(gs[0, 1])
    for lab, lo, hi, fc, tc in sp["regions"]:
        axB.axvspan(lo, hi, color=fc, zorder=0)
    xs, ys = ca_plddt(prefix, 0)
    axB.plot(xs, ys, lw=0.9, color=NAVY)
    axB.axvline(294, color=TERRA, ls=":", lw=1.0); axB.axvline(296, color=TERRA, ls=":", lw=1.0)
    axB.text(305, 46, "294/296", ha="left", va="bottom", fontsize=7.4, color=TERRA)
    axB.axhline(50, ls="--", lw=0.8, color=GREY)
    axB.text(925 if sp["len"] == 932 else 850, 52, "pLDDT 50", ha="right", va="bottom", fontsize=7.4, color=GREY)
    for lab, xx, yy, ha, col in sp["plddt_labels"]:
        axB.text(xx, yy, lab, ha=ha, va="top" if yy > 30 else "bottom", fontsize=7.8, color=col)
    axB.set_xlim(1, sp["len"]); axB.set_ylim(0, 100)
    axB.set_xlabel(f"SRL {sp['len']}-aa residue"); axB.set_ylabel("CA pLDDT (model_0)")
    axB.set_title(sp["btitle"], loc="left", fontweight="bold")

    # C cross-chain PAE heatmap, model_0
    axC = fig.add_subplot(gs[1, 0])
    fd = json.load(open(f"{prefix}_full_data_0.json"))
    pae = np.array(fd["pae"], dtype=float)
    tc = np.array(fd["token_chain_ids"]); tr = np.array(fd["token_res_ids"], dtype=int)
    ia = np.where(tc == "A")[0]; ib = np.where(tc == "B")[0]
    sub = pae[np.ix_(ia, ib)]
    im = axC.imshow(sub, aspect="auto", cmap="viridis_r", vmin=14, vmax=31.5, extent=(1, 997, sp["len"], 1), interpolation="nearest")
    axC.set_xlabel("SERCA2a residue (chain B, 1–997)"); axC.set_ylabel(f"SRL residue (chain A, 1–{sp['len']})")
    axC.set_title(sp["ctitle"], loc="left", fontweight="bold")
    cb = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.02)
    cb.set_label("PAE (Å), colour clipped at 14–31.5")
    ib_ = sp["regions"][0][2]
    axC.axhline(ib_, color="white", lw=0.6, ls="--")
    axC.text(20, ib_ - 8, f"IDR→core boundary ({ib_})", color="white", fontsize=7.2, va="bottom")

    # D min distances
    axD = fig.add_subplot(gs[1, 1])
    for j, (dk, lab, col) in enumerate(sp["dist_keys"]):
        vals = [per[m]["serca2a_min_heavy_atom_dist"][dk]["min_dist_A"] for m in ms]
        axD.bar(x + (j - 1.5) * w, vals, w, label=lab, color=col)
        axD.text((j - 1.5) * w, 39.0, lab, ha="center", va="bottom", fontsize=6.8, color=col, rotation=90)
    axD.axhline(4.5, ls="--", lw=1.0, color=GREY)
    axD.text(0.99, 0.06, "contact cut-off 4.5 Å", transform=axD.transAxes, ha="right", va="bottom", fontsize=7.2, color="#54657A",
             bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.0))
    atxt, a_xy, a_xytext = sp["d_annot"]
    axD.annotate(atxt, xy=a_xy, xytext=a_xytext, fontsize=7.2, color="#8E4139",
                 arrowprops=dict(arrowstyle="->", color="#8E4139", lw=0.9))
    axD.set_xticks(x); axD.set_xticklabels([f"model_{i}" for i in range(5)])
    axD.set_ylim(0, 65); axD.set_ylabel("min heavy-atom distance to SERCA2a (Å)")
    axD.set_title(sp["dtitle"], loc="left", fontweight="bold", fontsize=9.7)

    fig.text(0.07, 0.010, "Source: " + sp["src"] + " AF3 Server output — subject to AlphaFold Server Output Terms of Use. "
             "Uninformative/low-confidence negative for a static 1:1 interface, not evidence of no binding.\n"
             "Single seed per condition (n=1); the 5 models are not independent replicates. "
             "932 job = natural 4-C (Q86TD4-1, S294/A296); 857 job = 5-C reference (ENSP00000660635, N294/S296).",
             fontsize=6.4, color=GREY, va="bottom")
    fig.savefig(sp["fig"], dpi=300)
    plt.close(fig)
    print("wrote", sp["fig"])


if __name__ == "__main__":
    draw("932"); draw("857")
