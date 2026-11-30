import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).with_name("mutationfinder")))
from mutation_finder import mutation_finder_from_regex_filepath
from extract_mutations import find_mutations, load_gold, normalise, ONE


def mf_mutations(mf, sentence):
    found = []
    for mut, spans in mf(sentence).items():
        if mut.wt not in ONE or mut.mut not in ONE:
            continue
        for start, end in spans:
            found.append((mut.wt, mut.position, mut.mut, sentence[start:end], "mutationfinder"))
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--papers", default="papers")
    ap.add_argument("--mode", choices=["mf", "ours", "both"], default="both")
    ap.add_argument("--out", default="mutations.csv")
    args = ap.parse_args()

    mf = mutation_finder_from_regex_filepath()
    gold, skipped = load_gold(args.corpus)
    rows, found_by_paper, by_source = [], defaultdict(set), defaultdict(lambda: defaultdict(set))

    for path in sorted(Path(args.papers).glob("*.txt"), key=lambda p: int(p.stem)):
        pmid = path.stem
        for line_no, sent in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            hits = []
            if args.mode in ("mf", "both"):
                hits += mf_mutations(mf, sent)
            if args.mode in ("ours", "both"):
                hits += find_mutations(sent)
            seen = set()
            for wt, pos, mt, text, how in hits:
                mut = normalise(wt, pos, mt)
                by_source["mutationfinder" if how == "mutationfinder" else "ours"][pmid].add(mut)
                if (mut, text) in seen:
                    continue
                seen.add((mut, text))
                found_by_paper[pmid].add(mut)
                rows.append({"pmid": pmid, "mutation": mut, "wt": wt, "position": pos, "mt": mt,
                             "matched_text": text, "pattern": how, "line": line_no,
                             "sentence": sent})

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["pmid", "mutation", "wt", "position", "mt",
                                          "matched_text", "pattern", "line", "sentence"])
        w.writeheader()
        w.writerows(rows)

    def score(found):
        tp = fp = fn = 0
        for pmid in gold:
            g, p = gold[pmid], found.get(pmid, set())
            tp, fp, fn = tp + len(g & p), fp + len(p - g), fn + len(g - p)
        P = tp / (tp + fp) if tp + fp else 0
        R = tp / (tp + fn) if tp + fn else 0
        F = 2 * P * R / (P + R) if P + R else 0
        return tp, fp, fn, P, R, F

    print(f"Papers read: {len(found_by_paper)} | mutation mentions saved: {len(rows)} | mode: {args.mode}")
    print(f"Gold mutations (amino acid swaps only): {sum(len(g) for g in gold.values())}  "
          f"(skipped {skipped} gold rows: stop codons, deletions, etc.)\n")
    print(f"  {'':24}{'found':>7}{'recall':>9}{'precision':>11}{'F1':>7}")
    parts = [("MutationFinder only", by_source["mutationfinder"]), ("Our extra rules only", by_source["ours"]),
             ("Saved (this run)", found_by_paper)]
    for name, found in parts:
        if not found:
            continue
        tp, fp, fn, P, R, F = score(found)
        print(f"  {name:24}{tp + fp:>7}{R:>9.2f}{P:>11.2f}{F:>7.2f}   ({tp}/{tp + fn} gold found)")

    missed = {p: sorted(gold[p] - found_by_paper.get(p, set())) for p in sorted(gold, key=int)}
    missed = {p: m for p, m in missed.items() if m}
    if missed:
        print(f"\nPapers with missed gold mutations ({len(missed)}):")
        for p, m in missed.items():
            print(f"  {p}: {' '.join(m)}")
    if args.mode == "both":
        mf_only = sum(len((by_source['mutationfinder'][p] - by_source['ours'][p]) & gold[p]) for p in gold)
        ours_only = sum(len((by_source['ours'][p] - by_source['mutationfinder'][p]) & gold[p]) for p in gold)
        print(f"\nGold mutations only MutationFinder found: {mf_only}")
        print(f"Gold mutations only our extra rules found: {ours_only}")
    print(f"\nSaved: {args.out}")


if __name__ == "__main__":
    main()
