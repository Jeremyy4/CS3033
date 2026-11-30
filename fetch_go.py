import argparse
import csv
import re
import time
from collections import defaultdict

import requests

SEARCH = "https://rest.uniprot.org/uniprotkb/search"
ENTRY = "https://rest.uniprot.org/uniprotkb/{acc}.tsv"
TERM = re.compile(r"\s*([^;]+?)\s*\[(GO:\d{7})\]")


def parse_go_column(text):
    return [(go, name) for name, go in TERM.findall(text or "")]


def fetch(acc):
    params = {"query": f"accession:{acc}", "fields": "accession,go_f", "format": "tsv"}
    r = requests.get(SEARCH, params=params, timeout=30)
    lines = r.text.strip().splitlines() if r.status_code == 200 else []
    if len(lines) < 2:
        r = requests.get(ENTRY.format(acc=acc), params={"fields": "accession,go_f"}, timeout=30)
        lines = r.text.strip().splitlines() if r.status_code == 200 else []
    if len(lines) < 2:
        return None
    cols = lines[1].split("\t")
    return parse_go_column(cols[1] if len(cols) > 1 else "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--out", default="uniprot_go.tsv")
    args = ap.parse_args()

    gold = defaultdict(set)
    with open(args.corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            go = r.get("property_id", "").strip()
            if not r.get("pmid", "").isdigit():
                continue
            for uid in filter(None, (u.strip() for u in r.get("uniprot_id", "").split(","))):
                gold[uid]
                if go:
                    gold[uid].add(go)

    rows, missing = [], []
    for i, acc in enumerate(sorted(gold), 1):
        try:
            terms = fetch(acc)
        except requests.RequestException as e:
            terms = None
            print(f"  {acc}: network error ({e.__class__.__name__})")
        if terms is None:
            missing.append(acc)
        else:
            rows += [{"uniprot_id": acc, "go_id": go, "go_name": name} for go, name in terms]
        print(f"[{i:2}/{len(gold)}] {acc}: {len(terms) if terms else 0} molecular function terms")
        time.sleep(0.2)

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["uniprot_id", "go_id", "go_name"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    have = defaultdict(set)
    for r in rows:
        have[r["uniprot_id"]].add(r["go_id"])
    pairs = [(u, g) for u, gs in gold.items() for g in gs]
    inside = sum(g in have[u] for u, g in pairs)
    print(f"\nProteins: {len(gold)} | found in UniProt: {len(gold) - len(missing)} | GO terms saved: {len(rows)}")
    if missing:
        print("Not found in UniProt: " + ", ".join(missing))
    print(f"Answer-list (protein, GO) pairs whose GO term UniProt also lists: {inside}/{len(pairs)}")
    print(f"\nSaved: {args.out}")


if __name__ == "__main__":
    main()
