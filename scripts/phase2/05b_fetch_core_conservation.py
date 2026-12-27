#!/usr/bin/env python3
"""Phase 2 — Step 5b: UCSC hg38 phyloP100way / phastCons100way for the canonical
ENST00000399609 exons (473 aa = 932 residues 480-932), to compare core vs insertion conservation.

Outputs: data/conservation_canonical_exons.json
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
LOOKUP = os.path.join(os.path.dirname(P2), "data", "ensembl_ENST00000399609_lookup.json")
TRACKS = ["phyloP100way", "phastCons100way"]


def fetch_range(track, start, end):
    out = {}
    s = start
    while s <= end:
        e = min(end, s + 599)
        url = (f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track={track};"
               f"chrom=chr16;start={s - 1};end={e}")
        for k in range(3):
            try:
                r = requests.get(url, timeout=120)
                if r.status_code == 200:
                    d = r.json()
                    for x in d.get(track, []):
                        out[str(x["start"] + 1)] = x.get("value", 0.0)
                    break
            except Exception as ex:
                print("err", ex, file=sys.stderr)
            time.sleep(2)
        s = e + 1
        time.sleep(0.15)
    return out


def main():
    lk = json.load(open(LOOKUP))
    exons = [(e["start"], e["end"]) for e in lk["Exon"]]
    p = os.path.join(DATA, "conservation_canonical_exons.json")
    res = json.load(open(p)) if os.path.exists(p) else {t: {} for t in TRACKS}
    for t in TRACKS:
        for (s, e) in exons:
            missing = [x for x in range(s, e + 1) if str(x) not in res[t]]
            if missing:
                res[t].update(fetch_range(t, s, e))
                print(t, s, e, "fetched; total", len(res[t]))
        json.dump(res, open(p, "w"))
    print({t: len(res[t]) for t in TRACKS})


if __name__ == "__main__":
    main()
