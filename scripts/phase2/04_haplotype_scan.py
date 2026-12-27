#!/usr/bin/env python3
"""Phase 2 — Step 4: full 1000 Genomes Phase 3 haplotype scan of the SRL long-form exon.

For every common/low-frequency coding variant (AF>=0.1%) in the long-form exon
(chr16:4,206,727-4,208,104) + the rs58255304 indel, this script computes ancestry-specific
r2 / D' from phased haplotypes (ALL, EAS, SAS, EUR, AFR, AMR) and reconstructs the
haplotype architecture on the 4-C (deletion) and 5-C (reference) chromosomes.

Inputs : data/genotypes/*.json, data/1kg_panel.tsv, results/candidate_variants.json
Outputs: results/haplotype_scan.json
         results/haplotype_scan_table.tsv
"""
import json, os, itertools
from collections import defaultdict, Counter

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")
GT = os.path.join(DATA, "genotypes")

POPS = ["ALL", "EAS", "SAS", "EUR", "AFR", "AMR"]
INDEX = "rs58255304"


def load_panel():
    m = {}
    with open(os.path.join(DATA, "1kg_panel.tsv")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            m[p[0]] = {"pop": p[1], "super_pop": p[2], "gender": p[3] if len(p) > 3 else ""}
    return m


def parse_gt(path, panel):
    d = json.load(open(path))
    out = {}
    for g in d.get("genotypes", []):
        s = g["sample"].replace("1000GENOMES:phase_3:", "")
        if s not in panel:
            continue
        gt = g["genotype"]
        sep = "|" if "|" in gt else "/"
        a = gt.split(sep)
        if len(a) != 2:
            continue
        out[s] = a
    return out


def r2_dprime(haps, var, ref_allele=None):
    """haps: list of (del4_bool, allele_str) for 2N haplotypes.
    Returns r2, D' for the allele with maximal r2 (and its name)."""
    n = len(haps)
    a_cnt = sum(1 for x, _ in haps if x)
    if a_cnt in (0, n):
        return None
    alleles = sorted(set(b for _, b in haps))
    best = None
    for al in alleles:
        b_cnt = sum(1 for _, b in haps if b == al)
        if b_cnt in (0, n):
            continue
        ab = sum(1 for x, b in haps if x and b == al)
        pa, pb, pab = a_cnt / n, b_cnt / n, ab / n
        D = pab - pa * pb
        den = pa * (1 - pa) * pb * (1 - pb)
        if den <= 0:
            continue
        r2 = D * D / den
        # D'
        if D >= 0:
            dmax = min(pa * (1 - pb), (1 - pa) * pb)
        else:
            dmax = min(pa * pb, (1 - pa) * (1 - pb))
        dp = D / dmax if dmax > 0 else float("nan")
        if best is None or r2 > best["r2"]:
            best = {"allele": al, "r2": round(r2, 6), "dprime": round(dp, 6),
                    "pA": round(pa, 5), "pB": round(pb, 5),
                    "n_hap": n, "n_del4": a_cnt, "n_allele": b_cnt, "n_both": ab}
    return best


def main():
    panel = load_panel()
    samples = sorted(panel.keys())
    print("panel samples:", len(samples))

    cv = json.load(open(os.path.join(RES, "candidate_variants.json")))
    variants = {r["rsid"]: r for r in cv["candidate_coding_variants"]}
    variants[INDEX] = cv["index"]

    # load all genotypes (sample-level, phased)
    gt = {}
    for rs in variants:
        p = os.path.join(GT, f"{rs}.json")
        if os.path.exists(p):
            gt[rs] = parse_gt(p, panel)
        else:
            print("missing genotypes", rs)
    print("loaded genotypes:", len(gt))

    # keep samples present for index and at least most variants
    idx_gt = gt[INDEX]
    s_common = [s for s in samples if s in idx_gt]
    print("samples with index genotype:", len(s_common))

    # index haplotype = del4 (allele length 4 -> 'CCCC'); 3-C ('CCC') treated separately
    idx_alleles = Counter(a for s in s_common for a in idx_gt[s])
    print("index allele counts:", dict(idx_alleles))
    idx_coding = {}
    for s in s_common:
        idx_coding[s] = [1 if len(a) == 4 else (0 if len(a) == 5 else -1) for a in idx_gt[s]]
    n3c = sum(1 for s in s_common for x in idx_coding[s] if x == -1)
    print("3-C haplotypes:", n3c)

    # ---- per-variant ancestry LD vs index ----
    ld = {}
    for rs, r in variants.items():
        if rs == INDEX:
            continue
        g = gt.get(rs)
        if g is None:
            continue
        ld[rs] = {}
        for pop in POPS:
            ss = [s for s in s_common if pop == "ALL" or panel[s]["super_pop"] == pop]
            haps = []
            for s in ss:
                if s not in g or s not in idx_coding:
                    continue
                for h in (0, 1):
                    x = idx_coding[s][h]
                    if x == -1:
                        continue
                    haps.append((x == 1, g[s][h]))
            ld[rs][pop] = r2_dprime(haps, rs)
        if rs == "rs9924822":
            pass

    # NOTE: special direct check rs201805957 vs rs9924822 / rs9922726 too
    extra_ld = {}
    for target in ("rs9924822", "rs9922726", "rs13334970", "rs9932378"):
        if target not in gt:
            continue
        extra_ld[f"rs201805957_vs_{target}"] = {}
        gt201 = gt.get("rs201805957")
        if gt201 is None:
            continue
        for pop in POPS:
            ss = [s for s in s_common if pop == "ALL" or panel[s]["super_pop"] == pop]
            haps = []
            for s in ss:
                if s not in gt201:
                    continue
                for h in (0, 1):
                    haps.append((gt201[s][h] == "A", gt[target][s][h]))
            # r2 between rs201805957-A and each target allele
            n = len(haps)
            a_cnt = sum(1 for x, _ in haps if x)
            if a_cnt in (0, n) or n == 0:
                extra_ld[f"rs201805957_vs_{target}"][pop] = None
                continue
            best = None
            for al in sorted(set(b for _, b in haps)):
                b_cnt = sum(1 for _, b in haps if b == al)
                if b_cnt in (0, n):
                    continue
                ab = sum(1 for x, b in haps if x and b == al)
                pa, pb, pab = a_cnt / n, b_cnt / n, ab / n
                D = pab - pa * pb
                den = pa * (1 - pa) * pb * (1 - pb)
                r2 = D * D / den if den > 0 else 0
                dmax = min(pa * (1 - pb), (1 - pa) * pb) if D >= 0 else min(pa * pb, (1 - pa) * (1 - pb))
                dp = D / dmax if dmax > 0 else float("nan")
                if best is None or r2 > best["r2"]:
                    best = {"allele": al, "r2": round(r2, 6), "dprime": round(dp, 6), "pA": round(pa, 5),
                            "pB": round(pb, 5), "n_hap": n, "n_A": a_cnt, "n_allele": b_cnt, "n_both": ab}
            extra_ld[f"rs201805957_vs_{target}"][pop] = best

    # ---- LD-core set: variants with r2>=0.2 in ANY ancestry ----
    core = []
    for rs, dd in ld.items():
        mx = max([(dd[p] or {}).get("r2", 0) for p in POPS])
        if mx >= 0.2:
            core.append((rs, mx))
    core = [c[0] for c in sorted(core, key=lambda x: -x[1])]
    print("LD-core coding variants (any ancestry r2>=0.2):", core)

    # ---- haplotype enumeration across [index + core] ----
    # index coded as '4' (del4) / '5' (5C); others: allele string; '?' when missing
    hap_counts = defaultdict(Counter)   # superpop -> Counter of haplotype tuples
    hap_counts_all = Counter()
    for s in s_common:
        sp = panel[s]["super_pop"]
        for h in (0, 1):
            x = idx_coding[s][h]
            if x == -1:
                continue
            tup = ("4C" if x == 1 else "5C",)
            for rs in core:
                if rs == INDEX:
                    continue
                g = gt.get(rs)
                tup += (g[s][h] if (g and s in g) else "?",)
            # collapse: only report haplotypes with index 4C/5C
            hap_counts[sp][tup] += 1
            hap_counts_all[tup] += 1

    # Summaries
    def summarize(tup_counter, topn=15):
        tot = sum(tup_counter.values())
        out = []
        for tup, c in tup_counter.most_common(topn):
            out.append({"haplotype": list(tup), "n": c, "freq": round(c / tot, 5)})
        return out

    haplotype_summary = {"core_variant_order": ["rs58255304"] + [r for r in core if r != INDEX],
                         "by_superpop": {}, "ALL": summarize(hap_counts_all, 25)}
    for sp in ["AFR", "AMR", "EAS", "EUR", "SAS"]:
        haplotype_summary["by_superpop"][sp] = summarize(hap_counts[sp], 20)

    # fraction of 4C haplotypes carrying each core allele
    core_stats = {}
    for rs in core:
        if rs == INDEX:
            continue
        i = 1 + [r for r in core if r != INDEX].index(rs)
        for grp, cond in (("4C", lambda t: t[0] == "4C"), ("5C", lambda t: t[0] == "5C")):
            sub = Counter()
            for tup, c in hap_counts_all.items():
                if cond(tup):
                    sub[tup[i]] += c
            tot = sum(sub.values())
            core_stats.setdefault(rs, {})[grp] = {"alleles": dict(sub), "n_haplotypes": tot,
                                                    "top_allele": sub.most_common(1)[0][0] if sub else None,
                                                    "top_frac": round(sub.most_common(1)[0][1] / tot, 4) if tot else None}
    # 4C exclusivity: for each core variant allele, what fraction of haplotypes carrying it are 4C?
    exclusivity = {}
    for rs in core:
        if rs == INDEX:
            continue
        i = 1 + [r for r in core if r != INDEX].index(rs)
        alt = None
        # choose allele that is enriched on 4C
        st = core_stats[rs]["4C"]["alleles"]
        alt = max(st, key=st.get) if st else None
        if alt is None:
            continue
        n4 = sum(c for tup, c in hap_counts_all.items() if tup[i] == alt and tup[0] == "4C")
        n5 = sum(c for tup, c in hap_counts_all.items() if tup[i] == alt and tup[0] == "5C")
        exclusivity[rs] = {"4C_enriched_allele": alt, "n_on_4C": n4, "n_on_5C": n5,
                           "frac_on_4C": round(n4 / (n4 + n5), 5) if (n4 + n5) else None}

    # ---- output ----
    out = {
        "dataset": "1000 Genomes Phase 3 (Ensembl REST /variation?genotypes=1), 2,504 panel samples",
        "n_samples_used": len(s_common),
        "n_haplotypes": 2 * len(s_common),
        "index_variant": INDEX,
        "index_allele_def": "del4 = 4-C allele (CCCC, rs58255304-T = in-frame 932-aa/857-aa haplotype); 5C = CCCCC reference; 3C rare excluded",
        "index_allele_counts_haplotypes": dict(idx_alleles),
        "n_3C_haplotypes_excluded": n3c,
        "n_coding_variants_screened": len(variants) - 1,
        "ld_vs_index": ld,
        "ld_core_variants_r2_ge_0.2_any_ancestry": core,
        "core_allele_partition_4C_vs_5C": core_stats,
        "core_allele_4C_exclusivity": exclusivity,
        "haplotype_architecture": haplotype_summary,
        "extra_ld_rs201805957": extra_ld,
        "screening_criteria": cv["all_common_coding_criteria"],
    }
    json.dump(out, open(os.path.join(RES, "haplotype_scan.json"), "w"), indent=1)

    # TSV table
    hdr = ["rsid", "pos", "terms", "prot", "aa", "gnomad_af_max", "kg_af_max"] + [f"r2_{p}" for p in POPS] + [f"dp_{p}" for p in POPS]
    with open(os.path.join(RES, "haplotype_scan_table.tsv"), "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for rs, r in sorted(variants.items(), key=lambda kv: kv[1]["pos"]):
            if rs == INDEX:
                row = [rs, r["pos"], ";".join(r["terms"]), ";".join(map(str, r["prot"])), ";".join(r["aa"]),
                       r["gnomad_af_max"], r["kg_af_max"]] + ["index"] * 12
                fh.write("\t".join(map(str, row)) + "\n")
                continue
            dd = ld.get(rs, {})
            row = [rs, r["pos"], ";".join(r["terms"]), ";".join(map(str, r["prot"])), ";".join(r["aa"]),
                   r["gnomad_af_max"], r["kg_af_max"]]
            row += [(dd.get(p) or {}).get("r2", "NA") for p in POPS]
            row += [(dd.get(p) or {}).get("dprime", "NA") for p in POPS]
            fh.write("\t".join(map(str, row)) + "\n")

    # console summary
    print("\n== LD core variants (max r2 across ancestries) ==")
    for rs in core:
        dd = ld.get(rs, {})
        print(f"{rs:12s} " + " ".join(f"{p}={ (dd.get(p) or {}).get('r2', float('nan')):.3f}" for p in POPS))
    print("\n== 4C exclusivity ==")
    for rs, e in sorted(exclusivity.items(), key=lambda kv: -(kv[1]["frac_on_4C"] or 0)):
        print(rs, e)
    print("\n== top haplotypes ALL (core = index +", [r for r in core if r != INDEX], ") ==")
    for h in haplotype_summary["ALL"][:12]:
        print(h["n"], h["freq"], h["haplotype"])
    print("\n== rs201805957 LD ==")
    for k, v in extra_ld.items():
        print(k, {p: (None if v[p] is None else (v[p]["r2"], v[p]["dprime"])) for p in POPS})


if __name__ == "__main__":
    main()
