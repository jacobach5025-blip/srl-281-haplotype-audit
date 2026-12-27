#!/usr/bin/env python3
"""Phase 2 — Step 5: fetch UCSC hg38 basewise conservation (phyloP100way, phastCons100way)
for the SRL long-form exon chr16:4,206,727-4,208,104 and map it onto codons.

Outputs: data/conservation_exon.json  {'phyloP100way': {pos: value}, 'phastCons100way': {...}}
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
START, END = 4206727, 4208104           # 1-based inclusive
TRACKS = ["phyloP100way", "phastCons100way"]


def fetch_track(track):
    out = {}
    step = 600
    s = START
    while s <= END:
        e = min(END, s + step - 1)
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
                print(track, r.status_code, r.text[:200], file=sys.stderr)
            except Exception as ex:
                print("err", ex, file=sys.stderr)
            time.sleep(2)
        s = e + 1
        time.sleep(0.2)
    return out


def main():
    res = {}
    for t in TRACKS:
        p = os.path.join(DATA, f"ucsc_{t}_exon.json")
        if os.path.exists(p):
            res[t] = json.load(open(p))
        else:
            res[t] = fetch_track(t)
            json.dump(res[t], open(p, "w"))
        print(t, len(res[t]), "positions")
    missing = [pos for pos in range(START, END + 1) if str(pos) not in res["phyloP100way"]]
    print("missing phyloP positions:", len(missing), missing[:10])
    json.dump(res, open(os.path.join(DATA, "conservation_exon.json"), "w"))


if __name__ == "__main__":
    main()
