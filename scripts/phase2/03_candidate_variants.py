#!/usr/bin/env python3
"""Phase 2 — Step 3: build the candidate coding-variant table for the SRL long-form exon
and fetch phased 1000 Genomes genotypes for all common/low-frequency coding variants.

Inputs : data/exon_overlap_variants.json, data/vep_exon_variants.json, data/exon_ld_summary.json
Outputs: results/candidate_variants.json  (53 coding variants AF>=0.1% + index rs58255304)
         data/genotypes/<rsid>.json       (Ensembl /variation/human/:id?genotypes=1)
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
P1DATA = os.path.join(os.path.dirname(P2), "data")
RES = os.path.join(P2, "results")
GT = os.path.join(DATA, "genotypes")
os.makedirs(GT, exist_ok=True)
os.makedirs(RES, exist_ok=True)

T = "ENST00000572111"
T2 = "ENST00000990818"
CODING = {"missense_variant", "synonymous_variant", "stop_gained", "stop_lost", "start_lost",
          "frameshift_variant", "inframe_deletion", "inframe_insertion", "splice_region_variant",
          "splice_donor_variant", "splice_acceptor_variant", "protein_altering_variant",
          "stop_retained_variant"}
POPS = ["ALL", "EAS", "SAS", "EUR", "AFR", "AMR"]
INDEX = "rs58255304"
H = {"Content-Type": "application/json", "Accept": "application/json"}


def build_candidates():
    vep = json.load(open(os.path.join(DATA, "vep_exon_variants.json")))
    ld = json.load(open(os.path.join(DATA, "exon_ld_summary.json")))
    rows = []
    for v in vep:
        rid = v["id"]
        tcs = [tc for tc in v.get("transcript_consequences", []) if tc.get("transcript_id") == T]
        terms = sorted(set(t for tc in tcs for t in tc.get("consequence_terms", [])) - {"NMD_transcript_variant"})
        aas = sorted(set(tc.get("amino_acids") for tc in tcs if tc.get("amino_acids")))
        prot = sorted(set(tc.get("protein_start") for tc in tcs if tc.get("protein_start")))
        hgvs = sorted(set(tc.get("hgvsp") for tc in tcs if tc.get("hgvsp")))
        # bypass transcript (857 aa) consequence
        tcs2 = [tc for tc in v.get("transcript_consequences", []) if tc.get("transcript_id") == T2]
        terms2 = sorted(set(t for tc in tcs2 for t in tc.get("consequence_terms", [])))
        freqs = {}
        for cv in v.get("colocated_variants", []):
            if cv.get("id") == rid and "frequencies" in cv:
                freqs = cv["frequencies"]
        gmax, amax, kg_allele = 0.0, 0.0, None
        for al, dd in freqs.items():
            g = max(dd.get("gnomadg", 0), dd.get("gnomade", 0))
            a = max([dd.get(k, 0) for k in ("eas", "eur", "afr", "sas", "amr", "af")] + [0])
            if g > gmax:
                gmax = g
            if a > amax:
                amax, kg_allele = a, al
        l = ld.get(rid, {})
        rows.append(dict(rsid=rid, pos=v["start"], end=v["end"], alleles=v.get("allele_string"),
                         terms=terms, terms_bypass=terms2, aa=aas, prot=prot, hgvsp=hgvs,
                         gnomad_af_max=gmax, kg_af_max=amax, kg_af_allele=kg_allele,
                         ld_endpoint={p: l.get(f"r2_{p}") for p in POPS},
                         ld_endpoint_dprime={p: l.get(f"dprime_{p}") for p in POPS}))
    common = [r for r in rows if (r["gnomad_af_max"] >= 0.001 or r["kg_af_max"] >= 0.001)]
    coding = [r for r in common if set(r["terms"]) & CODING]
    # index variant information
    idx = next(r for r in rows if r["rsid"] == INDEX)
    return rows, coding, idx


def fetch_genotype(rsid, tries=4):
    p = os.path.join(GT, f"{rsid}.json")
    if os.path.exists(p) and os.path.getsize(p) > 1000:
        return True
    # reuse Phase 1 downloads for the four variants already fetched
    for fn in (f"geno_{rsid}.json",):
        q = os.path.join(P1DATA, fn)
        if os.path.exists(q):
            json.dump(json.load(open(q)), open(p, "w"))
            return True
    url = f"https://rest.ensembl.org/variation/human/{rsid}"
    for k in range(tries):
        try:
            r = requests.get(url, headers=H, params={"genotypes": 1}, timeout=180)
            if r.status_code == 200:
                json.dump(r.json(), open(p, "w"))
                return True
            print("status", rsid, r.status_code, r.text[:120], file=sys.stderr)
        except Exception as e:
            print("err", rsid, e, file=sys.stderr)
        time.sleep(2 + 2 * k)
    return False


def main():
    allrows, coding, idx = build_candidates()
    json.dump({"n_all_exon_variants": len(allrows), "n_common_coding": len(coding),
               "index": idx, "candidate_coding_variants": coding,
               "all_common_coding_criteria": "gnomADg/gnomADe max AF >= 0.001 OR 1000G max superpop AF >= 0.001; coding/splice on ENST00000572111"},
              open(os.path.join(RES, "candidate_variants.json"), "w"), indent=1, ensure_ascii=False)
    print("all exon variants:", len(allrows), "| common coding:", len(coding))
    todo = [INDEX] + [r["rsid"] for r in coding]
    ok = 0
    for i, rs in enumerate(todo):
        if fetch_genotype(rs):
            ok += 1
        time.sleep(0.15)
        if (i + 1) % 15 == 0:
            print("genotypes", i + 1, "/", len(todo))
    print("genotypes fetched:", ok, "/", len(todo))


if __name__ == "__main__":
    main()
