#!/usr/bin/env python3
"""Phase 2 — Step 7: pairwise alignment of the mammal long-form SRL panel to human 932 aa
(Q86TD4-1) and residue-level conservation at positions 294 and 296.

Affine-gap global alignment (Gotoh): match +2, mismatch -1, gap open -5, extend -1.
Outputs: results/ortholog_conservation_294_296.json
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")

MATCH, MISMATCH, GAPOPEN, GAPEXT = 2, -1, -5, -1
NEG = -10 ** 6


def gotoh(a, b):
    n, m = len(a), len(b)
    # M: match state, X: gap in b (consume a), Y: gap in a (consume b)
    M = [[NEG] * (m + 1) for _ in range(n + 1)]
    X = [[NEG] * (m + 1) for _ in range(n + 1)]
    Y = [[NEG] * (m + 1) for _ in range(n + 1)]
    tbM = [[0] * (m + 1) for _ in range(n + 1)]
    tbX = [[0] * (m + 1) for _ in range(n + 1)]
    tbY = [[0] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        X[i][0] = GAPOPEN + (i - 1) * GAPEXT
        tbX[i][0] = 1
    for j in range(1, m + 1):
        Y[0][j] = GAPOPEN + (j - 1) * GAPEXT
        tbY[0][j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        Mi, Mprev = M[i], M[i - 1]
        Xi, Xprev = X[i], X[i - 1]
        Yi, Yprev = Y[i], Y[i - 1]
        tMi, tXi, tYi = tbM[i], tbX[i], tbY[i]
        for j in range(1, m + 1):
            s = MATCH if ai == b[j - 1] else MISMATCH
            # M
            v0, v1, v2 = Mprev[j - 1] + s, Xprev[j - 1] + s, Yprev[j - 1] + s
            if v0 >= v1 and v0 >= v2:
                Mi[j] = v0; tMi[j] = 0
            elif v1 >= v2:
                Mi[j] = v1; tMi[j] = 1
            else:
                Mi[j] = v2; tMi[j] = 2
            # X (gap in b)
            u0, u1 = Mprev[j] + GAPOPEN, Xprev[j] + GAPEXT
            if u0 >= u1:
                Xi[j] = u0; tXi[j] = 0
            else:
                Xi[j] = u1; tXi[j] = 1
            # Y (gap in a)
            w0, w1 = Mi[j - 1] + GAPOPEN, Yi[j - 1] + GAPEXT
            if w0 >= w1:
                Yi[j] = w0; tYi[j] = 1
            else:
                Yi[j] = w1; tYi[j] = 2
    # traceback
    i, j = n, m
    # best last state
    last = max((M[n][m], 0), (X[n][m], 1), (Y[n][m], 2))[1]
    al_a, al_b = [], []
    state = last
    while i > 0 or j > 0:
        if state == 0:
            al_a.append(a[i - 1]); al_b.append(b[j - 1])
            state = tbM[i][j]; i -= 1; j -= 1
        elif state == 1:
            al_a.append(a[i - 1]); al_b.append("-")
            state = tbX[i][j]; i -= 1
        else:
            al_a.append("-"); al_b.append(b[j - 1])
            state = tbY[i][j]; j -= 1
    return "".join(reversed(al_a)), "".join(reversed(al_b))


def main():
    panel = json.load(open(os.path.join(DATA, "ortholog_panel.json")))
    human = next(x for x in panel if x["organism"] == "Homo sapiens")
    hseq = human["sequence"]
    res = {"human": "Q86TD4-1 (932 aa)", "scoring": "match +2, mismatch -1, gap open -5, extend -1 (Gotoh)",
           "target_positions": [294, 296], "species": [], "per_residue_identity": {}}
    keep_arrays = {"Mus musculus", "Oryctolagus cuniculus", "Pan troglodytes", "Rattus norvegicus", "Felis catus"}
    for x in panel:
        if x["organism"] == "Homo sapiens":
            continue
        aa, ab = gotoh(hseq, x["sequence"])
        # map human positions
        pos_h = 0
        hit = {}
        ident = 0; aligned_cols = 0
        for c1, c2 in zip(aa, ab):
            if c1 != "-":
                pos_h += 1
            if c1 != "-" and c2 != "-":
                aligned_cols += 1
                if c1 == c2:
                    ident += 1
            if pos_h in (294, 296) and c1 != "-":
                hit[pos_h] = c2
            if pos_h > 296:
                pass
        # identity over 480-932 (canonical core) and over 21-479 (insertion)
        def span_ident(lo, hi):
            ph = 0; cols = 0; same = 0
            for c1, c2 in zip(aa, ab):
                if c1 != "-":
                    ph += 1
                if lo <= ph <= hi and c1 != "-" and c2 != "-":
                    cols += 1
                    same += (c1 == c2)
            return (round(100 * same / cols, 1) if cols else None), cols
        core_id, core_n = span_ident(480, 932)
        ins_id, ins_n = span_ident(21, 479)
        if x["organism"] in keep_arrays:
            arr = []
            ph = 0
            for c1, c2 in zip(aa, ab):
                if c1 == "-":
                    continue
                ph += 1
                arr.append(1 if (c2 != "-" and c1 == c2) else 0)
            res["per_residue_identity"][x["organism"]] = arr
        res["species"].append({
            "organism": x["organism"], "accession": x["accession"], "length": x["length"],
            "aligned": {"294": hit.get(294), "296": hit.get(296)},
            "matches_human_294_296": (hit.get(294) == hseq[293] and hit.get(296) == hseq[295]),
            "identity_pct_core_480_932": core_id, "core_aligned_cols": core_n,
            "identity_pct_insertion_21_479": ins_id, "insertion_aligned_cols": ins_n,
            "overall_identity_pct": round(100 * ident / aligned_cols, 1),
        })
        print(f'{x["organism"]:28s} {x["length"]:4d}  294={hit.get(294)} 296={hit.get(296)}  '
              f'core={core_id}% ins={ins_id}%', flush=True)
    # summary
    vals294 = [s["aligned"]["294"] for s in res["species"] if s["aligned"]["294"]]
    vals296 = [s["aligned"]["296"] for s in res["species"] if s["aligned"]["296"]]
    from collections import Counter
    res["summary"] = {
        "n_species": len(res["species"]),
        "human_294": hseq[293], "human_296": hseq[295],
        "aligned_residue_294_counts": dict(Counter(vals294)),
        "aligned_residue_296_counts": dict(Counter(vals296)),
        "species_matching_human_294": sum(1 for v in vals294 if v == hseq[293]),
        "species_matching_human_296": sum(1 for v in vals296 if v == hseq[295]),
    }
    json.dump(res, open(os.path.join(RES, "ortholog_conservation_294_296.json"), "w"), indent=1)
    print(json.dumps(res["summary"], indent=1))


if __name__ == "__main__":
    main()
