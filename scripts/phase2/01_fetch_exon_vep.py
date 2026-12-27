#!/usr/bin/env python3
"""Phase 2 — Step 1: enumerate ALL dbSNP variants in the SRL long-form exon
(chr16:4,206,727-4,208,104, ENSE00002643237) and annotate them with VEP.

Outputs (phase2/data/):
  exon_overlap_variants.json     Ensembl overlap/region (variation)
  vep_exon_variants.json         VEP POST /vep/human/id for all exon variants
  exon_ref_sequence.txt          GRCh38 + strand exon sequence (1,378 bp)

Reproducible: requires network (Ensembl REST). Re-running uses cached files.
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
os.makedirs(DATA, exist_ok=True)

EXON = ("16", 4206727, 4208104)   # 1-based inclusive, GRCh38
H = {"Content-Type": "application/json", "Accept": "application/json"}
BASE = "https://rest.ensembl.org"


def get_json(url, params=None, tries=5):
    for k in range(tries):
        try:
            r = requests.get(url, headers=H, params=params, timeout=120)
            if r.status_code == 200:
                return r.json()
            print("GET", url, r.status_code, r.text[:200], file=sys.stderr)
        except Exception as e:
            print("GET error", url, e, file=sys.stderr)
        time.sleep(2 + 3 * k)
    raise RuntimeError("failed " + url)


def main():
    # 1) overlap/region -> all variants in exon
    p = os.path.join(DATA, "exon_overlap_variants.json")
    if not os.path.exists(p):
        url = f"{BASE}/overlap/region/human/{EXON[0]}:{EXON[1]}-{EXON[2]}"
        d = get_json(url, params={"feature": "variation"})
        json.dump(d, open(p, "w"))
    ov = json.load(open(p))
    print("exon variants (Ensembl overlap):", len(ov))

    # 2) reference exon sequence (+ strand)
    p = os.path.join(DATA, "exon_ref_sequence.txt")
    if not os.path.exists(p):
        url = f"{BASE}/sequence/region/human/{EXON[0]}:{EXON[1]}..{EXON[2]}:1"
        r = requests.get(url, headers={"Accept": "text/plain"}, timeout=120)
        r.raise_for_status()
        open(p, "w").write(r.text.strip() + "\n")
    seq = open(p).read().strip()
    assert len(seq) == EXON[2] - EXON[1] + 1, len(seq)
    print("exon ref length:", len(seq))

    # 3) VEP for all exon variants (POST /vep/human/id, max 200 per call)
    p = os.path.join(DATA, "vep_exon_variants.json")
    if os.path.exists(p):
        vep = json.load(open(p))
    else:
        vep = []
    done = {v.get("id") for v in vep}
    todo = [x["id"] for x in ov if x["id"] not in done]
    print("VEP todo:", len(todo))
    for i in range(0, len(todo), 200):
        chunk = todo[i:i + 200]
        for k in range(4):
            try:
                r = requests.post(f"{BASE}/vep/human/id", headers=H,
                                  json={"ids": chunk}, timeout=300)
                if r.status_code == 200:
                    res = r.json()
                    vep.extend(res)
                    json.dump(vep, open(p, "w"))
                    print("VEP chunk", i, len(res), "total", len(vep))
                    break
                print("VEP status", r.status_code, r.text[:200], file=sys.stderr)
            except Exception as e:
                print("VEP error", e, file=sys.stderr)
            time.sleep(3 + 3 * k)
        time.sleep(1.0)
    print("VEP total:", len(vep))


if __name__ == "__main__":
    main()
