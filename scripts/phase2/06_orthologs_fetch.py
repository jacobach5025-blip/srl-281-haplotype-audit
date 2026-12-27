#!/usr/bin/env python3
"""Phase 2 — Step 6: mammal long-form SRL ortholog panel from UniProt + alignment at
residues 294 and 296 (NW alignment against human Q86TD4-1 932 aa).

Outputs: data/ortholog_long_form.fasta, data/ortholog_panel.json,
         results/ortholog_conservation_294_296.json
"""
import json, os, sys, time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.dirname(HERE)
DATA = os.path.join(P2, "data")
RES = os.path.join(P2, "results")
P1 = os.path.join(os.path.dirname(P2), "data")

# One long-form (>=600 aa) entry per species, spanning the mammalian tree
PANEL = [
    ("Homo sapiens", "Q86TD4-1", "human_932_UniProt"),
    ("Pan troglodytes", "A0A2I3TJ62", ""),
    ("Gorilla gorilla gorilla", "G3R6R0", ""),
    ("Macaca mulatta", "A0A1D5QA18", ""),
    ("Sapajus apella", "A0A6J3G6W4", ""),
    ("Microcebus murinus", "A0A8B7EV13", ""),
    ("Mus musculus", "Q7TQ48-1", "local"),
    ("Rattus norvegicus", "F1LWG8", ""),
    ("Mus caroli", "A0A6P7QPD8", ""),
    ("Octodon degus", "A0A6P6E4P0", ""),
    ("Heterocephalus glaber", "A0AAX6RWF6", ""),
    ("Castor canadensis", "A0AC58LGW2", ""),
    ("Mesocricetus auratus", "A0ABM2XMY9", ""),
    ("Oryctolagus cuniculus", "P13666-1", "local"),
    ("Felis catus", "A0ABI7WE53", ""),
    ("Panthera pardus", "A0A9W2UUB0", ""),
    ("Vulpes vulpes", "A0A3Q7TU27", ""),
    ("Ailuropoda melanoleuca", "A0A7N5JDJ7", ""),
    ("Capra hircus", "A0A452F309", ""),
    ("Equus caballus", "F6WRB4", ""),
    ("Sus scrofa", "F1RK48", ""),
    ("Bos indicus", "A0A6P5DYJ0", ""),
    ("Rhinolophus ferrumequinum", "A0A671FP44", ""),
    ("Pteropus vampyrus", "A0A6P3RJ96", ""),
    ("Balaenoptera acutorostrata", "A0A384A2L2", ""),
    ("Orycteropus afer afer", "A0AC54Z1Z8", ""),
    ("Echinops telfairi", "A0AC55CQ02", ""),
    ("Phascolarctos cinereus", "A0A6P5L6W1", ""),
    ("Sarcophilus harrisii", "G3WE47", ""),
    ("Ornithorhynchus anatinus", "A0A6I8PAB2", ""),
]


def read_fasta(path):
    seqs = {}
    name, buf = None, []
    for l in open(path):
        l = l.strip()
        if not l:
            continue
        if l.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name = l[1:]
            buf = []
        else:
            buf.append(l)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def main():
    fa = os.path.join(DATA, "ortholog_long_form.fasta")
    if not os.path.exists(fa):
        accs = [a for _, a, src in PANEL if src != "local" and src != "human_932_UniProt"]
        url = "https://rest.uniprot.org/uniprotkb/accessions"
        r = requests.get(url, params={"accessions": ",".join(accs), "format": "fasta"}, timeout=180)
        r.raise_for_status()
        open(fa, "w").write(r.text)
    seqs = read_fasta(fa)
    # add local human/mouse/rabbit long forms
    local = {
        "Homo sapiens": read_fasta(os.path.join(P1, "uniprot_Q86TD4-1.fasta")),
        "Mus musculus": read_fasta(os.path.join(P1, "uniprot_Q7TQ48-1.fasta")),
        "Oryctolagus cuniculus": read_fasta(os.path.join(P1, "uniprot_P13666-1.fasta")),
    }
    out = []
    for org, acc, src in PANEL:
        if src == "local":
            s = list(local[org].values())[0]
        elif src == "human_932_UniProt":
            s = list(local[org].values())[0]
        else:
            s = None
            for k, v in seqs.items():
                if acc in k.split("|")[1] if "|" in k else acc in k.split()[0]:
                    s = v
                    break
            if s is None:
                for k, v in seqs.items():
                    if k.startswith(acc) or ("|" + acc + "|") in k:
                        s = v
                        break
        if not s:
            print("MISSING", org, acc, file=sys.stderr)
            continue
        out.append({"organism": org, "accession": acc, "length": len(s), "sequence": s})
    json.dump(out, open(os.path.join(DATA, "ortholog_panel.json"), "w"))
    print("panel:", len(out), "sequences")
    for x in out[:5]:
        print(x["organism"], x["accession"], x["length"])


if __name__ == "__main__":
    main()
