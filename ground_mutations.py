import argparse
import csv
from collections import defaultdict


def load_corpus(corpus):
    seqs, candidates, gold = {}, defaultdict(set), defaultdict(set)
    with open(corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pmid, uid = r.get("pmid", ""), r.get("uniprot_id", "").strip()
            if not pmid.isdigit() or not uid:
                continue
            candidates[pmid].add(uid)
            if r.get("uniprot_sequence"):
                seqs.setdefault(uid, r["uniprot_sequence"].strip())
            if r.get("position", "").isdigit():
                gold[(pmid, f'{r["wt_residue"]}{r["position"]}{r["m_residue"]}')].add(uid)
    return seqs, candidates, gold


def load_mutations(path):
    muts = defaultdict(dict)
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = r["mutation"]
            if key not in muts[r["pmid"]]:
                muts[r["pmid"]][key] = (r["wt"], int(r["position"]), r["mt"], r["sentence"])
    return muts


def residue_at(seq, pos):
    return seq[pos - 1] if 1 <= pos <= len(seq) else None


def best_offset(seq, muts, min_support):
    positions = {(wt, pos) for wt, pos, _, _ in muts}
    lo = 1 - max(p for _, p in positions)
    hi = len(seq) - min(p for _, p in positions)
    scores = {}
    for o in range(lo, hi + 1):
        scores[o] = sum(residue_at(seq, p + o) == wt for wt, p in positions)
    at_zero = scores.get(0, 0)
    o = max(scores, key=lambda k: (scores[k], -abs(k)))
    if o != 0 and scores[o] >= min_support and scores[o] > at_zero:
        return o, scores[o], at_zero
    return 0, at_zero, at_zero


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--mutations", default="mutations.csv")
    ap.add_argument("--min-support", type=int, default=3)
    args = ap.parse_args()

    seqs, candidates, gold = load_corpus(args.corpus)
    muts = load_mutations(args.mutations)

    out = []
    for pmid in sorted(muts, key=int):
        paper = list(muts[pmid].values())
        plans = []
        for uid in sorted(candidates.get(pmid, [])):
            if uid not in seqs:
                continue
            o, support, zero = best_offset(seqs[uid], paper, args.min_support)
            plans.append((uid, o, support))
            if o != 0:
                plans.append((uid, 0, zero))
        plans.sort(key=lambda x: (-x[2], abs(x[1])))

        for name, (wt, pos, mt, sent) in muts[pmid].items():
            hit = next(((uid, o) for uid, o, _ in plans
                        if residue_at(seqs[uid], pos + o) == wt), None)
            row = {"pmid": pmid, "mutation": name, "wt": wt, "position": pos, "mt": mt,
                   "uniprot_id": "", "offset": "", "uniprot_position": "",
                   "status": "not grounded", "in_gold": (pmid, name) in gold,
                   "sentence": sent}
            if hit:
                uid, o = hit
                row.update(uniprot_id=uid, offset=o, uniprot_position=pos + o,
                           status="grounded")
            out.append(row)

    with open("grounded_mutations.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    gold_rows = [r for r in out if r["in_gold"]]
    g_found = len(gold_rows)
    g_grounded = [r for r in gold_rows if r["status"] == "grounded"]
    g_right = [r for r in g_grounded if r["uniprot_id"] in gold[(r["pmid"], r["mutation"])]]
    other = [r for r in out if not r["in_gold"]]
    other_grounded = [r for r in other if r["status"] == "grounded"]
    shifted = [r for r in g_right if r["offset"] != 0]

    print(f"Unique mutations from step 2: {len(out)} "
          f"({g_found} gold mutations that have a UniProt ID, {len(other)} others)")
    print("\nGold mutations we found in the text:")
    print(f"  grounded to a sequence          : {len(g_grounded)}/{g_found}")
    print(f"  grounded to the right protein   : {len(g_right)}/{g_found} "
          f"= {len(g_right) / g_found:.2f}")
    print(f"    of these, needed an offset    : {len(shifted)}")
    print("\nOther mutations found in the text (not in the gold labels):")
    print(f"  grounded                        : {len(other_grounded)}/{len(other)}")
    kept = len(g_right) + len(other_grounded)
    print(f"\nPrecision of step 2 after grounding: {len(g_right)}/{kept} = "
          f"{len(g_right) / kept:.2f}  (only grounded mutations kept)")

    offsets = defaultdict(set)
    for r in out:
        if r["status"] == "grounded" and r["offset"] != 0:
            offsets[(r["pmid"], r["uniprot_id"])].add(r["offset"])
    if offsets:
        print("\nOffsets used (paper, protein: offset):")
        for (p, u), o in sorted(offsets.items()):
            print(f"  {p}, {u}: {', '.join(map(str, sorted(o)))}")

    wrong = [r for r in gold_rows if r not in g_right]
    if wrong:
        print(f"\nGold mutations not grounded correctly ({len(wrong)}):")
        for r in wrong:
            print(f"  {r['pmid']} {r['mutation']}: got {r['uniprot_id'] or '-'} "
                  f"(gold {', '.join(sorted(gold[(r['pmid'], r['mutation'])]))})")
    print("\nSaved: grounded_mutations.csv")


if __name__ == "__main__":
    main()
