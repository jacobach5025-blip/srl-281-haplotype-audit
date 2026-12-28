#!/usr/bin/env python3
"""Phase 2 — Step 10: publication-grade figures (300 dpi).

Fig 1: Haplotype–missense architecture across the SRL long-form exon + ancestry r2 heatmap
Fig 2: Biophysical & conservation anatomy of SRL 932 (pLDDT, sliding charge, D/E, phyloP, mouse/rabbit)
Fig 3: Ancestry distribution & rs201805957 vs rs58255304 allelic series
"""
import json, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.gridspec import GridSpec

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")
FIG = os.path.join(P2, "figures")
P1 = os.path.dirname(P2)
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
    "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8, "savefig.dpi": 300, "figure.dpi": 300,
})

EX0, EX1 = 4206727, 4208104
BYPASS = 4206953
POP_ORDER = ["ALL", "EAS", "SAS", "EUR", "AFR", "AMR"]
POP_LABEL = {"ALL": "ALL", "EAS": "EAS", "SAS": "SAS", "EUR": "EUR", "AFR": "AFR", "AMR": "AMR"}


def load():
    cv = json.load(open(os.path.join(RES, "candidate_variants.json")))
    hs = json.load(open(os.path.join(RES, "haplotype_scan.json")))
    bp = json.load(open(os.path.join(RES, "biophysics_comparison.json")))
    r201 = json.load(open(os.path.join(RES, "rs201805957_audit.json")))
    gv = json.load(open(os.path.join(P1, "results", "gnomad_verification.json")))
    return cv, hs, bp, r201, gv


def panel_label(ax, s, x=-0.085, y=1.04, size=12):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=size, fontweight="bold", va="bottom", ha="left")


# ----------------------------------------------------------------------------- Fig 1
def fig1():
    cv, hs, bp, r201, gv = load()
    variants = cv["candidate_coding_variants"]
    core = hs["ld_core_variants_r2_ge_0.2_any_ancestry"]

    # genotypes for panel C and the rs201805957-vs-index r2
    panel = {}
    with open(os.path.join(DATA, "1kg_panel.tsv")) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                panel[p[0]] = p[2]

    def load_gt(rs):
        d = json.load(open(os.path.join(DATA, "genotypes", f"{rs}.json")))
        out = {}
        for g in d.get("genotypes", []):
            s = g["sample"].replace("1000GENOMES:phase_3:", "")
            if s in panel:
                out[s] = g["genotype"].split("|")
        return out
    gi = load_gt("rs58255304"); g4822 = load_gt("rs9924822"); g2726 = load_gt("rs9922726")
    g369 = load_gt("rs13334970"); g201 = load_gt("rs201805957")

    def r2_idx_vs(gt, alt="A"):
        out = {}
        for pop in POP_ORDER:
            ss = [s for s in gi if (pop == "ALL" or panel[s] == pop) and s in gt]
            hap = []
            for s in ss:
                for h in range(2):
                    x = 1 if len(gi[s][h]) == 4 else 0
                    hap.append((x, 1 if gt[s][h] == alt else 0))
            n = len(hap)
            pa = sum(a for a, _ in hap) / n
            pb = sum(b for _, b in hap) / n
            pab = sum(a * b for a, b in hap) / n
            den = pa * (1 - pa) * pb * (1 - pb)
            out[pop] = round((pab - pa * pb) ** 2 / den, 4) if den > 0 else None
        return out
    r2_q176 = r2_idx_vs(g201, "A")

    fig = plt.figure(figsize=(13.8, 12.0))
    gs = GridSpec(2, 2, height_ratios=[1.25, 1.0], width_ratios=[1.22, 1.0],
                  hspace=0.50, wspace=0.26, left=0.07, right=0.985, top=0.925, bottom=0.075)

    # ---------- Panel A: exon map
    ax = fig.add_subplot(gs[0, :])
    ax.add_patch(Rectangle((EX0, -0.18), EX1 - EX0, 0.36, facecolor="#e8ecf2", edgecolor="#4a4a4a", lw=0.9, zorder=1))
    ax.add_patch(Rectangle((EX0, -0.18), BYPASS - EX0, 0.36, facecolor="#f6d6cf", edgecolor="none", zorder=1))
    ax.axvline(BYPASS, color="#b03a2e", lw=1.2, ls="--", zorder=2)
    ax.text(BYPASS + 12, 5.55, "bypass 5′SS 4,206,953\n(−226 nt = −75 aa)", ha="left", va="top", fontsize=7.8,
            color="#b03a2e")
    ax.annotate("", xy=(EX0 + 150, 0.42), xytext=(EX1 - 150, 0.42),
                arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.2))
    ax.text((EX0 + EX1) / 2, 0.52, "SRL long-form exon ENSE00002643237 · chr16:4,206,727–4,208,104 · minus strand (transcription ←)",
            ha="center", va="bottom", fontsize=8.3)

    cols = {"missense": "#d35400", "synonymous": "#7f8c8d", "stop": "#111111", "frameshift": "#7d3c98"}
    n_mis = n_syn = n_fs = n_stop = 0
    for r in variants:
        af = max(r["gnomad_af_max"], 1e-5)
        y = -math.log10(af)
        t = r["terms"]
        if "frameshift_variant" in t:
            c = cols["frameshift"]; m = "D"; n_fs += 1
        elif "stop_gained" in t:
            c = cols["stop"]; m = "*"; n_stop += 1
        elif "missense_variant" in t:
            c = cols["missense"]; m = "o"; n_mis += 1
        else:
            c = cols["synonymous"]; m = "o"; n_syn += 1
        s = 55 if r["rsid"] in core else 22
        ax.scatter(r["pos"], y, c=c, s=s, marker=m, zorder=3,
                   edgecolors="white" if r["rsid"] in core else "none", linewidths=0.8)

    ax.set_ylim(-0.35, 5.75)
    ax.set_xlim(EX0 - 40, EX1 + 40)
    ax.set_yticks([0, 1, 2, 3, 4])
    ax.set_ylabel("−log₁₀(gnomAD AF)")
    ax.set_xlabel("GRCh38 chr16 position (bp) →  (protein numbering runs right-to-left)")

    lab = {
        "rs58255304": ("rs58255304\nc.1411del p.Glu471fs", 0.075, 0.70, "left"),
        "rs13334970": ("rs13334970\np.Gly369=", 0.165, 0.80, "center"),
        "rs9932378": ("rs9932378\np.Gly346Arg", 0.255, 0.90, "center"),
        "rs9922726": ("rs9922726\np.Ser296Ala", 0.335, 0.62, "center"),
        "rs9924822": ("rs9924822\np.Asn294Ser", 0.445, 0.80, "center"),
        "rs201805957": ("rs201805957\np.Gln176Ter", 0.612, 0.90, "center"),
        "rs868302": ("rs868302\np.Phe161Leu", 0.700, 0.605, "center"),
        "rs9934893": ("rs9934893\np.Pro146=", 0.795, 0.82, "center"),
        "rs1104968": ("rs1104968\np.Ala54=", 0.925, 0.70, "center"),
    }
    afs = {"rs58255304": 0.5448, "rs201805957": 0.0068}
    for rs, (txt, fx, fy, ha) in lab.items():
        r = next(x for x in variants if x["rsid"] == rs)
        af = afs.get(rs, r["gnomad_af_max"])
        y = -math.log10(max(af, 1e-5))
        ax.annotate(txt, xy=(r["pos"], y + 0.10), xycoords="data",
                    xytext=(fx, fy), textcoords="axes fraction", fontsize=7.6, ha=ha, va="center",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cccccc", lw=0.5, alpha=0.92),
                    arrowprops=dict(arrowstyle="-", lw=0.7, color="#666666", shrinkA=0, shrinkB=2),
                    zorder=6)

    leg = [plt.Line2D([], [], marker="o", ls="", color=cols["missense"], label=f"missense ({n_mis})"),
           plt.Line2D([], [], marker="o", ls="", color=cols["synonymous"], label=f"synonymous ({n_syn})"),
           plt.Line2D([], [], marker="D", ls="", color=cols["frameshift"], label=f"frameshift ({n_fs})"),
           plt.Line2D([], [], marker="*", ls="", color=cols["stop"], markersize=9, label=f"stop-gained ({n_stop}; 1 also missense)"),
           plt.Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="#333333",
                      label="ring = LD-core (r² ≥ 0.2 with rs58255304 in ≥1 ancestry)")]
    ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.155), ncol=5, frameon=False, fontsize=7.8,
              handletextpad=0.25, columnspacing=1.0)
    ax.set_title("A  Coding-variant architecture of the SRL long-form exon (53 variants with AF ≥ 0.1%)", loc="left", pad=6)

    # ---------- Panel B: ancestry r² heatmap
    axb = fig.add_subplot(gs[1, 0])
    rows = [r for r in ["rs9924822", "rs9922726", "rs13334970", "rs9932378", "rs9934893", "rs1104968", "rs868302"] if r in core]
    labels = {"rs9924822": "rs9924822  p.N294S", "rs9922726": "rs9922726  p.S296A",
              "rs13334970": "rs13334970  p.G369=", "rs9932378": "rs9932378  p.G346R",
              "rs9934893": "rs9934893  p.P146=", "rs1104968": "rs1104968  p.A54=",
              "rs868302": "rs868302  p.F161L"}
    mat = []
    for r in rows:
        mat.append([(hs["ld_vs_index"][r][p] or {}).get("r2", np.nan) for p in POP_ORDER])
    mat = np.array(mat, dtype=float)
    im = axb.imshow(mat, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    axb.set_xticks(range(len(POP_ORDER)))
    axb.set_xticklabels(POP_ORDER)
    axb.set_yticks(range(len(rows)))
    axb.set_yticklabels([labels[r] for r in rows], fontsize=8.3)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if not np.isnan(v):
                axb.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.6,
                         color="white" if v < 0.55 else "black")
    axb.set_title("B  LD with rs58255304 by ancestry (1000G phase 3, phased r²)", loc="left", pad=6)
    cb = fig.colorbar(im, ax=axb, fraction=0.045, pad=0.02)
    cb.set_label("r² vs rs58255304", fontsize=8)
    cb.ax.tick_params(labelsize=7.5)
    for i in range(len(POP_ORDER)):
        v = r2_q176[POP_ORDER[i]]
        axb.text(i, len(rows) - 0.02, "n/a" if v is None else f"{v:.3f}", ha="center", va="top",
                 fontsize=7.0, color="#444444")
    axb.text(-0.55, len(rows) - 0.02, "rs201805957 p.Q176* (for contrast):", ha="right", va="top", fontsize=7.0,
             color="#444444")
    fivec_fracs = {}
    for sp in ["AFR", "AMR", "EAS", "EUR", "SAS"]:
        tot_sp = sum(1 for s in gi if panel[s] == sp for h in range(2))
        n5_sp = sum(1 for s in gi if panel[s] == sp for h in range(2) if len(gi[s][h]) == 5)
        fivec_fracs[sp] = 100.0 * n5_sp / tot_sp if tot_sp else float("nan")
    lo5 = min(fivec_fracs.values()); hi5 = max(fivec_fracs.values())
    axb.text(len(POP_ORDER) - 0.5, len(rows) + 0.30,
             f"Q176* sits on 5-C only (D′ = 1); r² is low because 5-C is {lo5:.0f}–{hi5:.0f}% (AFR {fivec_fracs['AFR']:.0f}%–EAS {fivec_fracs['EAS']:.0f}%)",
             ha="right", va="top", fontsize=7.0, color="#444444", style="italic")

    # ---------- Panel C: haplotype class composition by superpopulation (1000G)
    axc = fig.add_subplot(gs[1, 1])
    classes = ["4C · S294/A296 · 369A", "4C · S294/A296 · 369G", "5C · N294/S296", "5C · N294/A296 (296A recomb.)", "other"]
    colors = ["#1f6f8b", "#6cc0d6", "#c0392b", "#f0a07c", "#cccccc"]
    cnt = {sp: {c: 0 for c in classes} for sp in ["AFR", "AMR", "EAS", "EUR", "SAS"]}
    for s, g in gi.items():
        sp = panel[s]
        for h in range(2):
            if len(g[h]) == 4:
                if g4822[s][h] == "C" and g2726[s][h] == "C":
                    k = "4C · S294/A296 · 369A" if g369[s][h] == "A" else "4C · S294/A296 · 369G"
                else:
                    k = "other"
            else:
                if g4822[s][h] == "T" and g2726[s][h] == "A":
                    k = "5C · N294/S296"
                elif g4822[s][h] == "T" and g2726[s][h] == "C":
                    k = "5C · N294/A296 (296A recomb.)"
                else:
                    k = "other"
            cnt[sp][k] += 1
    order = ["AFR", "AMR", "EUR", "SAS", "EAS"]
    left = np.zeros(len(order))
    for ci, c in enumerate(classes):
        vals = np.array([cnt[sp][c] for sp in order], dtype=float)
        tot = np.array([sum(cnt[sp].values()) for sp in order], dtype=float)
        pct = 100 * vals / tot
        axc.barh(order, pct, left=left, color=colors[ci], label=c, height=0.68)
        for i, (p_, l_) in enumerate(zip(pct, left)):
            if p_ > 9:
                axc.text(l_ + p_ / 2, i, f"{p_:.0f}%", ha="center", va="center", fontsize=7.5,
                         color="white" if ci in (0, 2) else "#1b1b1b")
        left += pct
    axc.set_xlim(0, 100)
    axc.set_xlabel("1000G phase 3 haplotypes (%)")
    axc.set_title("C  Haplotype composition by ancestry (phased 1000G)", loc="left", pad=6)
    axc.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=7.4, frameon=False)
    axc.invert_yaxis()

    fig.suptitle("Figure 1 · SRL long-form exon: haplotype–missense architecture and ancestry-resolved LD",
                 fontsize=12.5, fontweight="bold", y=0.985)
    out = os.path.join(FIG, "fig1_haplotype_missense_architecture.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", out)


# ----------------------------------------------------------------------------- Fig 2
def fig2():
    bp = json.load(open(os.path.join(RES, "biophysics_comparison.json")))
    orth = json.load(open(os.path.join(RES, "ortholog_conservation_294_296.json")))
    pdb = os.path.join(P1, "data", "AF-Q86TD4-1-F1-model_v6.pdb")
    plddt = {}
    for line in open(pdb):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            plddt[int(line[22:26])] = float(line[60:66])
    n = 932
    x = np.arange(1, n + 1)
    pl = np.array([plddt[i] for i in x])

    fig = plt.figure(figsize=(13.5, 12.6))
    gs = GridSpec(5, 1, height_ratios=[1.35, 1.0, 1.0, 1.25, 0.42], hspace=0.36,
                  left=0.07, right=0.985, top=0.945, bottom=0.05)

    def shade(ax):
        ax.axvspan(1, 20, color="#f2f2f2", zorder=0)
        ax.axvspan(21, 479, color="#fff3e0", zorder=0)
        ax.axvspan(405, 479, color="#f8c9bd", zorder=0)
        ax.axvspan(480, 932, color="#e3f0e3", zorder=0)
        for xx in (294, 296):
            ax.axvline(xx, color="#c0392b", lw=0.9, ls=":", zorder=4)

    # A: pLDDT
    ax = fig.add_subplot(gs[0])
    ax.plot(x, pl, color="#1f4e79", lw=0.9)
    shade(ax)
    for th, ls in ((90, "--"), (70, "--"), (50, "-")):
        ax.axhline(th, color="#888888", lw=0.7, ls=ls)
    ax.set_ylim(0, 100)
    ax.set_xlim(1, 932)
    ax.set_ylabel("AlphaFold pLDDT")
    ax.set_title("A  AlphaFold DB v6 (Q86TD4-1, 932 aa): pLDDT and domain anatomy", loc="left", pad=4)
    ax.text(3, 96, "signal 1–20", ha="left", fontsize=7.5)
    ax.text(240, 8, "long-form insertion 21–479  (mean pLDDT 35.3; 99.8% < 50)", ha="center", fontsize=8)
    ax.text(442, 66, "deleted\n405–479\n(pLDDT 33.6)", ha="center", fontsize=7.5, color="#8e2a1a")
    ax.text(700, 8, "canonical core 480–932  (mean pLDDT 83.9)", ha="center", fontsize=8)
    ax.annotate("S294\nA296", xy=(295, 35), xytext=(330, 52), fontsize=7.5, color="#c0392b",
                arrowprops=dict(arrowstyle="->", lw=0.7, color="#c0392b"))

    # B: sliding net charge
    sl = bp["sliding_window_932"]
    xs = np.array(sl["start"]) + sl["window"] / 2
    q = np.array(sl["net_charge_pH7.4"])
    axb = fig.add_subplot(gs[1])
    axb.plot(xs, q, color="#6a3d9a", lw=1.0)
    shade(axb)
    axb.axhline(0, color="#555555", lw=0.6)
    axb.set_xlim(1, 932)
    axb.set_ylim(-15.5, 9.5)
    axb.set_ylabel("net charge (15-aa window, pH 7.4)")
    axb.set_title("B  Sliding-window net charge — the insertion is a −102 acidic block (whole protein −108)", loc="left", pad=4)
    axb.text(250, -14.2, "insertion 21–479: Q = −102.3", fontsize=8, ha="center")
    axb.text(700, -14.2, "core 480–932: Q = −6.6", fontsize=8, ha="center")

    # C: sliding D/E fraction
    de = np.array(sl["DE_frac"])
    axc = fig.add_subplot(gs[2])
    axc.plot(xs, de, color="#b03a2e", lw=1.0)
    shade(axc)
    axc.set_xlim(1, 932)
    axc.set_ylim(0, 0.62)
    axc.set_ylabel("D/E fraction (15-aa window)")
    axc.set_title("C  Sliding-window acidic-residue density (D/E) — Ca²⁺-binding acidic clusters concentrate in the insertion", loc="left", pad=4)
    axc.text(250, 0.565, "insertion D/E 26.8% (5.9 acidic clusters/100 aa)", fontsize=8, ha="center",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    axc.text(700, 0.565, "core D/E 14.1% (0.7 clusters/100 aa)", fontsize=8, ha="center",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))

    # D: phyloP per codon
    axd = fig.add_subplot(gs[3])
    cons = bp["conservation"]
    prof = cons["codon_profile_22_470"]
    px = [int(k) for k in prof]
    pv = [prof[k][0] for k in prof]
    corep = cons["core_480_932_via_canonical_473"]["codon_profile_473"]
    cx = [int(k) + 459 for k in corep]
    cv = [corep[k][0] for k in corep]
    axd.plot(px, pv, color="#1f4e79", lw=0.9, label="insertion codons (reference frame)")
    axd.plot(cx, cv, color="#1e6b3a", lw=0.9, label="core codons 480–932")
    shade(axd)
    axd.axhline(0, color="#555555", lw=0.6)
    axd.axhline(-0.156, color="#1f4e79", ls="--", lw=0.8)
    axd.axhline(5.014, color="#1e6b3a", ls="--", lw=0.8)
    axd.set_xlim(1, 932)
    axd.set_ylim(-6, 9)
    axd.set_ylabel("phyloP100way (codon mean)")
    axd.set_title("D  Basewise vertebrate conservation (UCSC hg38 phyloP100way): 294 and 296 are among the least conserved codons",
                  loc="left", pad=4)
    axd.annotate("294: −1.68\n(6.7th pct)", xy=(294, -1.684), xytext=(190, -5.6), fontsize=7.5, color="#c0392b",
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="#c0392b"))
    axd.annotate("296: −2.17\n(3.1st pct)", xy=(296, -2.17), xytext=(360, -5.6), fontsize=7.5, color="#c0392b",
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="#c0392b"))
    axd.text(250, 6.6, "insertion mean −0.16", fontsize=7.6, color="#1f4e79")
    axd.text(640, 7.9, "core mean +5.01 (98.5% phastCons > 0.5)", fontsize=7.6, color="#1e6b3a")
    axd.legend(loc="upper left", fontsize=7.5, frameon=False, ncol=2, bbox_to_anchor=(0.0, 1.0))

    # E: mouse / rabbit identity strips
    axe = fig.add_subplot(gs[4])
    pr = orth["per_residue_identity"]
    keys = [("Mus musculus", "mouse"), ("Oryctolagus cuniculus", "rabbit"), ("Pan troglodytes", "chimp")]
    imat = np.zeros((len(keys), n))
    for i, (k, _) in enumerate(keys):
        arr = pr.get(k)
        if arr is None:
            continue
        imat[i, :len(arr)] = np.array(arr[:n], dtype=float)
    axe.imshow(imat, aspect="auto", cmap=matplotlib.colors.ListedColormap(["#f0d6cf", "#2e86c1"]),
               interpolation="nearest", extent=[1, n, len(keys) - 0.5, -0.5])
    axe.set_yticks(range(len(keys)))
    axe.set_yticklabels([b for _, b in keys], fontsize=8)
    axe.set_xlim(1, 932)
    axe.set_xlabel("SRL 932-aa residue")
    axe.set_title("E  Identity to ortholog long forms (Gotoh alignment): 294/296 → mouse E/K, rabbit D/V, chimp S/A", loc="left", pad=3)
    for xx in (294, 296):
        axe.axvline(xx, color="#c0392b", lw=0.9, ls=":")
    axe.axvline(405, color="#8e2a1a", lw=0.8)
    axe.axvline(479, color="#8e2a1a", lw=0.8)

    fig.suptitle("Figure 2 · Biophysical and conservation anatomy of sarcalumenin: the 294/296 missense sites sit in the least-conserved acidic loop",
                 fontsize=12.5, fontweight="bold", y=0.985)
    out = os.path.join(FIG, "fig2_biophysics_conservation_anatomy.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", out)


# ----------------------------------------------------------------------------- Fig 3
def fig3():
    r201 = json.load(open(os.path.join(RES, "rs201805957_audit.json")))
    gv = json.load(open(os.path.join(P1, "results", "gnomad_verification.json")))
    gb = gv["genome_by_ancestry"]
    order = ["afr", "amr", "eas", "fin", "mid", "nfe", "sas", "asj", "ami", "remaining"]
    lab = {"afr": "AFR", "amr": "AMR", "eas": "EAS", "fin": "FIN", "mid": "MID", "nfe": "NFE",
           "sas": "SAS", "asj": "ASJ", "ami": "AMI", "remaining": "Rem."}

    fig = plt.figure(figsize=(13.5, 10.2))
    gs = GridSpec(2, 2, height_ratios=[1.0, 1.0], hspace=0.42, wspace=0.26,
                  left=0.07, right=0.985, top=0.93, bottom=0.08)

    # A: reference (5C) homozygote % by ancestry
    ax = fig.add_subplot(gs[0, 0])
    pct = [gb[p]["ref_hom_pct"] for p in order]
    n = [int(gb[p]["n_samples"]) for p in order]
    bars = ax.bar([lab[p] for p in order], pct, color="#1f6f8b", width=0.7)
    for b, p_, nn in zip(bars, pct, n):
        ax.text(b.get_x() + b.get_width() / 2, p_ + 0.8, f"{p_:.0f}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_ylabel("Reference (5-C) homozygotes, % of gnomAD v4 genomes")
    ax.set_ylim(0, 60)
    ax.set_title("A  gnomAD v4 genomes: 5-C reference homozygotes by ancestry (22.8% overall)", loc="left", pad=5)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{lab[p]}\n(n={int(gb[p]['n_samples']):,})" for p in order], fontsize=7.0, rotation=30, ha="right")

    # B: rs201805957-A AF by ancestry (joint)
    axb = fig.add_subplot(gs[1, 0])
    joint = r201["gnomad_v4_rs201805957"]["joint"]
    pops = ["sas", "mid", "afr", "amr", "nfe", "fin", "eas", "asj", "ami"]
    af = [joint["by_pop"][p]["af"] * 100 if joint["by_pop"][p]["af"] is not None else 0 for p in pops]
    hom = [joint["by_pop"][p]["hom"] for p in pops]
    cols = ["#c0392b" if p == "sas" else "#95a5a6" for p in pops]
    bars = axb.bar([lab[p] for p in pops], af, color=cols, width=0.7)
    for b, a_, h_ in zip(bars, af, hom):
        if a_ > 0:
            axb.text(b.get_x() + b.get_width() / 2, a_ + 0.08, f"{a_:.2f}%\n(hom {h_})" if a_ > 1 else f"{a_:.3f}%",
                     ha="center", va="bottom", fontsize=7.2)
    axb.set_ylabel("rs201805957-A (p.Gln176Ter) allele frequency, %")
    axb.set_ylim(0, 4.3)
    axb.set_title("B  Natural-null allele rs201805957 (p.Gln176Ter): SAS-specific — 62 of 63 homozygotes are SAS", loc="left", pad=5)
    axb.text(0.98, 0.93, "gnomAD v4 joint: 2,164 / 439,336 alleles = 0.49%\n63 homozygotes (SAS 62, remaining 1)\n"
             "GWAS Catalog: 0 associations · ClinVar: 0 · OT variant: absent",
             transform=axb.transAxes, ha="right", va="top", fontsize=7.4)

    # C: 1000G haplotype background of rs201805957-A
    axc = fig.add_subplot(gs[0, 1])
    bg = r201["thousand_genomes_background"]["rs201805957_A_haplotype_index_background"]
    dpg = r201["thousand_genomes_background"]["diplotype_combo"]
    sas_5c = bg.get("SAS", {}).get("5C", 0); sas_4c = bg.get("SAS", {}).get("4C", 0)
    eas_5c = bg.get("EAS", {}).get("5C", 0); eas_4c = bg.get("EAS", {}).get("4C", 0)
    xs = ["SAS 5-C", "SAS 4-C", "EAS 5-C", "EAS 4-C"]
    ys = [sas_5c, sas_4c, eas_5c, eas_4c]
    cs = ["#c0392b", "#1f6f8b", "#c0392b", "#1f6f8b"]
    bars = axc.bar(xs, ys, color=cs, width=0.6)
    for b, v in zip(bars, ys):
        axc.text(b.get_x() + b.get_width() / 2, v + 0.8, str(v), ha="center", va="bottom", fontsize=8.5)
    axc.set_ylabel("rs201805957-A haplotypes (1000G phase 3)")
    axc.set_ylim(0, 70)
    axc.set_title("C  1000G phased background: the Gln176Ter allele sits 100% on the 5-C chromosome", loc="left", pad=5)
    axc.text(0.98, 0.95, "SAS diplotypes (rs58255304 | rs201805957):\n"
             "RR·wt/wt 165 · DR·wt/wt 186 · DD·wt/wt 83\n"
             "RR·KO/wt 33 · DR·KO/wt 20 · RR·KO/KO 2\n"
             "→ no KO allele on a 4-C (932-aa) chromosome",
             transform=axc.transAxes, ha="right", va="top", fontsize=7.4)

    # D: allelic series schematic
    axd = fig.add_subplot(gs[1, 1])
    axd.axis("off")
    hap = ["4-C deletion\n(S294/A296)", "5-C reference\n(N294/S296)", "5-C + rs201805957-A\n(p.Gln176Ter)"]
    prod = [["932 aa (in-frame)", "857 aa (if bypass)", "— 486 (no FS)"],
            ["no 932 (frameshift)", "857 aa (bypass)", "486 aa (NMD)"],
            ["no 932", "no 857 (PTC at 176)", "486 truncated (NMD)"]]
    counts = ["4-C/4-C: 24,102 genomes (31.7%)\n(AFR 57%, EAS 8%, NFE 24% of each group)",
              "5-C/5-C: 17,298 genomes (22.8%)\n(EAS 52%, SAS 39%, AFR 6% of each group)",
              "Q176*/Q176*: 63 homozygotes\n(62 SAS; 1 remaining)"]
    y0 = 0.90
    axd.text(0.0, 0.99, "D  Allelic series: what each chromosome can make", fontsize=10.5, fontweight="bold", va="top")
    for i, (h, pr, c) in enumerate(zip(hap, prod, counts)):
        y = y0 - i * 0.29
        axd.add_patch(Rectangle((0.0, y - 0.21), 0.30, 0.24, transform=axd.transAxes,
                                facecolor=["#1f6f8b", "#c0392b", "#7d3c98"][i], alpha=0.18, edgecolor="none"))
        axd.text(0.015, y - 0.09, h, transform=axd.transAxes, fontsize=8.4, va="center", fontweight="bold")
        axd.text(0.32, y - 0.02, " · ".join(pr), transform=axd.transAxes, fontsize=8.1, va="center")
        axd.text(0.32, y - 0.145, c, transform=axd.transAxes, fontsize=7.4, va="center", color="#444444")
    axd.text(0.0, 0.02, "Q176* homozygotes are predicted (NMD) to lack 857-aa and 486-aa products on a 5-C background;\n"
             "residual escape/product is not measured by RNA or protein data. The 473-aa canonical transcript skips this exon and is unaffected.",
             transform=axd.transAxes, fontsize=7.5, va="bottom", color="#333333")

    fig.suptitle("Figure 3 · Ancestry distribution and the rs201805957 (p.Gln176Ter) natural LoF (NMD-predicted) allelic series",
                 fontsize=12.5, fontweight="bold", y=0.985)
    out = os.path.join(FIG, "fig3_ancestry_allelic_series.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
