import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


THREE = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "gln": "Q",
    "glu": "E", "gly": "G", "his": "H", "ile": "I", "leu": "L", "lys": "K",
    "met": "M", "phe": "F", "pro": "P", "ser": "S", "thr": "T", "trp": "W",
    "tyr": "Y", "val": "V",
}
FULL = {
    "alanine": "A", "arginine": "R", "asparagine": "N", "aspartate": "D",
    "aspartic acid": "D", "cysteine": "C", "glutamine": "Q", "glutamate": "E",
    "glutamic acid": "E", "glycine": "G", "histidine": "H", "isoleucine": "I",
    "leucine": "L", "lysine": "K", "methionine": "M", "phenylalanine": "F",
    "proline": "P", "serine": "S", "threonine": "T", "tryptophan": "W",
    "tyrosine": "Y", "valine": "V",
}
ONE = "ACDEFGHIKLMNPQRSTVWY"


def to_one(name):
    n = name.lower()
    if n in THREE:
        return THREE[n]
    if n in FULL:
        return FULL[n]
    if len(name) == 1 and name.upper() in ONE:
        return name.upper()
    return None


AA3 = "|".join(THREE)
AAFULL = "|".join(sorted(FULL, key=len, reverse=True))
AA_WORD = rf"(?:{AAFULL}|{AA3})"
ARROW = r"(?:->|-->|→|>|/|\s+to\s+|\s+into\s+)"


PATTERNS = [

    ("one_letter", re.compile(
        rf"(?<![A-Za-z0-9])([{ONE}])(\d{{1,4}})([{ONE}])(?![a-z])(?=\d?\b|\d?[^A-Za-z0-9])")),

    ("three_letter", re.compile(
        rf"\b({AA3})[\s-]?(\d{{1,4}})\s*(?:{ARROW}|-)?\s*({AA3})\b", re.I)),

    ("one_letter_arrow", re.compile(
        rf"(?<![A-Za-z0-9])([{ONE}])(\d{{1,4}})\s*(?:->|-->|→|>)\s*([{ONE}])\b")),
]


SENTENCE = re.compile(
    rf"\b({AA_WORD})[\s-]?(\d{{1,4}})\b"
    rf"([^.;:()]{{0,60}}?)"
    rf"\b(?:to|by|with|into|for)\s+(?:an?\s+|the\s+)?"
    rf"((?:{AA_WORD})(?:\s*(?:,|and|or|,\s*or|,\s*and)\s*(?:{AA_WORD}))*)\b"
    rf"(?![\s-]*\d)",
    re.I)
SENT_OK = re.compile(r"replac|substitut|mutat|chang|convert|exchang|alter|"
                     r"→|->|\bto\b", re.I)


NOT_MUTATIONS = {
    "F6P", "G6P", "G1P", "R5P", "S1P", "S2P", "P2A", "H2A", "H2B",
    "T4L", "C1Q", "C3A", "C5A", "D2R", "D3R", "H1R", "H2R",
}
FIGURE_BEFORE = re.compile(r"(?:Fig\.?|Figure|Table|Supplementary)\s*$", re.I)
MUTATION_WORDS = re.compile(r"mutat|mutant|substitut|replac|variant", re.I)


def looks_wrong(wt, pos, mt, m, sentence, name):
    if name == "one_letter":
        token = f"{wt}{pos}{mt}"
        if token in NOT_MUTATIONS:
            return True

        if FIGURE_BEFORE.search(sentence[max(0, m.start() - 15):m.start()]):
            return True

        if pos < 10 and not MUTATION_WORDS.search(sentence):
            return True
    return False


def find_mutations(sentence):
    found = []
    for name, pat in PATTERNS:
        for m in pat.finditer(sentence):
            wt, pos, mt = to_one(m.group(1)), int(m.group(2)), to_one(m.group(3))
            if wt and mt and wt != mt and 0 < pos < 5000 \
                    and not looks_wrong(wt, pos, mt, m, sentence, name):
                found.append((wt, pos, mt, m.group(0).strip(), name))
    for m in SENTENCE.finditer(sentence):
        wt, pos = to_one(m.group(1)), int(m.group(2))
        between = m.group(3)
        if not wt or not (0 < pos < 5000):
            continue

        if not SENT_OK.search(between + " " + sentence):
            continue
        for aa in re.split(r"\s*(?:,\s*or|,\s*and|,|\band\b|\bor\b)\s*", m.group(4)):
            mt = to_one(aa.strip())
            if mt and mt != wt:
                found.append((wt, pos, mt, m.group(0).strip(), "sentence"))
    return found


def normalise(wt, pos, mt):
    return f"{wt}{pos}{mt}"


def load_gold(corpus):
    gold = defaultdict(set)
    skipped = 0
    with open(corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            wt, mt, pos = r.get("wt_residue", ""), r.get("m_residue", ""), r.get("position", "")
            if r.get("pmid", "").isdigit() and wt in ONE and mt in ONE and pos.isdigit():
                gold[r["pmid"]].add(normalise(wt, int(pos), mt))
            else:
                skipped += 1
    return gold, skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--papers", default="papers")
    args = ap.parse_args()

    gold, skipped = load_gold(args.corpus)
    rows, found_by_paper = [], defaultdict(set)

    for path in sorted(Path(args.papers).glob("*.txt"), key=lambda p: int(p.stem)):
        pmid = path.stem
        for line_no, sent in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            for wt, pos, mt, text, how in find_mutations(sent):
                mut = normalise(wt, pos, mt)
                found_by_paper[pmid].add(mut)
                rows.append({"pmid": pmid, "mutation": mut, "wt": wt,
                             "position": pos, "mt": mt, "matched_text": text,
                             "pattern": how, "line": line_no, "sentence": sent})

    with open("mutations.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["pmid", "mutation", "wt", "position", "mt",
                                          "matched_text", "pattern", "line", "sentence"])
        w.writeheader()
        w.writerows(rows)


    scores, TP, FP, FN = [], 0, 0, 0
    for pmid in sorted(gold, key=int):
        g, p = gold[pmid], found_by_paper.get(pmid, set())
        tp, fp, fn = len(g & p), len(p - g), len(g - p)
        TP, FP, FN = TP + tp, FP + fp, FN + fn
        scores.append({"pmid": pmid, "gold": len(g), "found": len(p), "correct": tp,
                       "missed": " ".join(sorted(g - p)),
                       "has_text": Path(args.papers, f"{pmid}.txt").exists()})
    with open("mutation_scores.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scores[0]))
        w.writeheader()
        w.writerows(scores)

    no_text = [s for s in scores if not s["has_text"]]
    if no_text:
        print(f"WARNING: {len(no_text)} papers have no text file: "
              + ", ".join(s["pmid"] for s in no_text))
    P = TP / (TP + FP) if TP + FP else 0
    R = TP / (TP + FN) if TP + FN else 0
    F = 2 * P * R / (P + R) if P + R else 0
    print(f"Papers read: {len(found_by_paper)} | mutation mentions found: {len(rows)}")
    print(f"Gold mutations (amino acid swaps only): {TP + FN}  "
          f"(skipped {skipped} gold rows: stop codons, deletions, etc.)")
    print(f"\nRecall    = {TP}/{TP + FN} = {R:.2f}   (share of gold mutations we found)")
    print(f"Precision = {TP}/{TP + FP} = {P:.2f}   (share of our mutations that are in the gold labels)")
    print(f"F1        = {F:.2f}")
    print("\nNote: the gold labels only list mutations whose effect was annotated,")
    print("so papers mention many real mutations that are not in the gold set.")
    print("That makes precision look lower than it really is; recall is the key number.")
    missed = [s for s in scores if s["missed"]]
    if missed:
        print(f"\nPapers with missed gold mutations ({len(missed)}):")
        for s in missed:
            print(f"  {s['pmid']}: {s['missed']}")
    print("\nSaved: mutations.csv and mutation_scores.csv")


if __name__ == "__main__":
    main()
