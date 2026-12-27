#!/usr/bin/env python3
"""Phase 2 — Step 2: 1000 Genomes Phase 3 LD and panel data for the SRL exon haplotype scan.

Fetches:
  data/ld_rs58255304_<POP>.json   LD partners (r2, D') of rs58255304 per 1000G super-population
  data/1kg_panel.tsv              1000G phase 3 sample -> population / super-population table
  data/exon_ld_summary.json       merged per-variant r2/D' table across ALL/EAS/SAS/EUR/AFR/AMR
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), "data")
BASE = "https://rest.ensembl.org"
H = {"Content-Type": "application/json", "Accept": "application/json"}
POPS = ["ALL", "EAS", "SAS", "EUR", "AFR", "AMR"]
INDEX = "rs58255304"


def fetch(url, params=None, tries=5, timeout=180):
    for k in range(tries):
        try:
            r = requests.get(url, headers=H, params=params, timeout=timeout)
            if r.status_code == 200:
                return r.json()
            print("status", r.status_code, r.text[:200], file=sys.stderr)
        except Exception as e:
            print("err", e, file=sys.stderr)
        time.sleep(2 + 3 * k)
    raise RuntimeError(url)


def main():
    # --- 1000G panel (sample -> pop, super_pop) ---
    p = os.path.join(DATA, "1kg_panel.tsv")
    if not os.path.exists(p):
        url = ("http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/"
               "integrated_call_samples_v3.20130502.ALL.panel")
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        open(p, "w").write(r.text)
    print("panel lines:", sum(1 for _ in open(p)) - 1)

    # --- LD partners per population ---
    for pop in POPS:
        p = os.path.join(DATA, f"ld_rs58255304_{pop}.json")
        if os.path.exists(p):
            d = json.load(open(p))
        else:
            d = fetch(f"{BASE}/ld/human/{INDEX}/1000GENOMES:phase_3:{pop}")
            json.dump(d, open(p, "w"))
        print(pop, "LD partners r2>=0.05:", len(d))

    # --- merge into per-variant table ---
    merged = {}
    for pop in POPS:
        d = json.load(open(os.path.join(DATA, f"ld_rs58255304_{pop}.json")))
        for x in d:
            other = x["variation2"] if x["variation1"] == INDEX else x["variation1"]
            e = merged.setdefault(other, {"rsid": other})
            e[f"r2_{pop}"] = float(x["r2"])
            e[f"dprime_{pop}"] = float(x["d_prime"])
    json.dump(merged, open(os.path.join(DATA, "exon_ld_summary.json"), "w"), indent=1)
    print("merged LD variants:", len(merged))
    top = sorted(merged.values(), key=lambda e: -e.get("r2_ALL", 0))[:40]
    for e in top:
        print(f'{e["rsid"]:14s} r2_ALL={e.get("r2_ALL",0):.3f} EAS={e.get("r2_EAS",0):.3f} SAS={e.get("r2_SAS",0):.3f} '
              f'EUR={e.get("r2_EUR",0):.3f} AFR={e.get("r2_AFR",0):.3f} AMR={e.get("r2_AMR",0):.3f}')


if __name__ == "__main__":
    main()
