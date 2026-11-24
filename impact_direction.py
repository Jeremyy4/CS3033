import argparse
import csv
import random
import re
from collections import Counter, defaultdict

NEUTRAL = [
    r"no (?:significant |major |measurable |obvious |apparent )?(?:effect|impact|change|difference|reduction|increase)",
    r"(?:did|does|do) not (?:significantly |substantially |seem to |appear to )?(?:affect|alter|change|reduce|impair|decrease|increase)",
    r"not (?:significantly |substantially )?(?:affected|altered|changed|different)",
    r"\bunaffected\b", r"\bunchanged\b", r"\bunaltered\b", r"\bindistinguishable\b",
    r"\bsimilar\b", r"\bcomparable\b", r"\bsame\b", r"\bresembl", r"little effect",
    r"\bretain(?:s|ed)? (?:full|normal|wild)", r"\bmaintain", r"\bpreserved\b",
    r"as active as", r"close to (?:that of )?(?:the )?wild", r"\bnormal\b", r"\btolerated\b",
]
NEGATIVE = [
    r"\breduc", r"\bdecreas", r"\blower", r"\bloss\b", r"\blost\b", r"\blos(?:e|es|ing)\b",
    r"\babolish", r"\babrogat", r"\beliminat", r"\binactiv", r"\bimpair", r"\bdiminish",
    r"\battenuat", r"\bdisrupt", r"\bdefect", r"\bdeficien", r"\bweak", r"\bpoor",
    r"\bless\b", r"\bfail", r"\bunable\b", r"\black", r"\bdevoid\b", r"\bundetectable\b",
    r"no (?:measurable |detectable |discernable |significant )?(?:in vitro )?activity",
    r"\bdestabili", r"\bdetrimental\b", r"\bincompetent\b", r"\bblock", r"\bhardly\b",
    r"\bsever(?:e|ely)\b", r"\bdrastic", r"\bslow", r"\blow\b",
    r"\bonly (?:about |~|∼|≈)?\d", r"\d+ ?% of (?:the )?(?:wild|WT|that of)", r"only when",
]
POSITIVE = [
    r"\bincreas", r"\benhanc", r"\bhigher\b", r"\bgreater\b", r"\bimprov", r"\belevat",
    r"\bstimulat", r"more (?:active|effective|efficient)", r"\bbetter\b", r"\bstronger\b",
    r"\bpromot", r"\bhigh\b",
]
NEGATION = re.compile(r"\b(?:not|no|nor|without|n't)\b(?:\s+\S+){0,2}\s*$", re.I)
KM = re.compile(r"\bK\s?[mM]\b|\bKM\b|Michaelis", re.I)
SPLIT = re.compile(r";|,? whereas |,? while |,? but |,? although ", re.I)


def clause_with(sentence, text):
    parts = SPLIT.split(sentence)
    for p in parts:
        if text and text in p:
            return p
    return sentence


def count(patterns, clause):
    hits = []
    for pat in patterns:
        for m in re.finditer(pat, clause, re.I):
            hits.append(m)
    return hits


def classify(clause):
    clause = re.sub(r"\s+", " ", clause)
    neutral = len(count(NEUTRAL, clause))
    neg = pos = 0
    for m in count(NEGATIVE, clause):
        if NEGATION.search(clause[:m.start()]):
            neutral += 1
        else:
            neg += 1
    for m in count(POSITIVE, clause):
        if NEGATION.search(clause[:m.start()]):
            neutral += 1
        else:
            pos += 1
    if KM.search(clause) and (neg or pos):
        neg, pos = pos, neg
    if neg > pos and neg >= neutral:
        return "-"
    if pos > neg and pos >= neutral:
        return "+"
    if neutral:
        return "O"
    return "-"


def vote(preds):
    c = Counter(p for p in preds if p)
    if not c:
        return None
    best = max(c.values())
    for d in ("-", "O", "+"):
        if c.get(d) == best:
            return d


def split_papers(pmids, test_size, seed):
    p = sorted(pmids, key=int)
    random.Random(seed).shuffle(p)
    return set(p[test_size:]), set(p[:test_size])


def macro_f1(pairs):
    f1s = []
    for d in ("+", "-", "O"):
        tp = sum(1 for g, p in pairs if g == d and p == d)
        fp = sum(1 for g, p in pairs if g != d and p == d)
        fn = sum(1 for g, p in pairs if g == d and p != d)
        pr = tp / (tp + fp) if tp + fp else 0
        rc = tp / (tp + fn) if tp + fn else 0
        f1s.append(2 * pr * rc / (pr + rc) if pr + rc else 0)
    return sum(f1s) / 3


def report(name, pairs, base):
    if not pairs:
        return
    acc = sum(g == p for g, p in pairs) / len(pairs)
    base_f1 = macro_f1([(g, "-") for g, _ in pairs])
    print(f"  {name:28} n={len(pairs):3}  accuracy {acc:.2f}  macro-F1 {macro_f1(pairs):.2f}"
          f"   (always '-': accuracy {base:.2f}, macro-F1 {base_f1:.2f})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--mutations", default="mutations.csv")
    ap.add_argument("--test-size", type=int, default=13)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    gold_rows = []
    gold = defaultdict(list)
    with open(args.corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            d = r.get("direction", "").strip("[]")
            if r.get("pmid", "").isdigit() and d in ("+", "-", "O"):
                key = (r["pmid"], f'{r["wt_residue"]}{r["position"]}{r["m_residue"]}')
                gold[key].append(d)
                gold_rows.append((r["pmid"], key, d, r.get("text", "")))
    dev, test = split_papers({k[0] for k in gold}, args.test_size, args.seed)

    mentions = defaultdict(list)
    with open(args.mutations, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            clause = clause_with(r["sentence"], r["matched_text"])
            mentions[(r["pmid"], r["mutation"])].append((classify(clause), r["sentence"]))

    out = []
    for key, ms in sorted(mentions.items(), key=lambda x: (int(x[0][0]), x[0][1])):
        d = vote([p for p, _ in ms])
        evidence = next((s for p, s in ms if p == d), "")
        out.append({"pmid": key[0], "mutation": key[1], "direction": d or "unknown",
                    "sentences": len(ms),
                    "set": "test" if key[0] in test else "dev",
                    "in_gold": key in gold, "evidence": evidence})
    with open("impacts.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    print(f"Papers: {len(dev)} development, {len(test)} test (seed {args.seed})")
    print(f"Test papers: {', '.join(sorted(test, key=int))}\n")

    for part, papers in (("TEST set", test), ("Development set", dev)):
        print(f"{part}:")
        sent_pairs = [(d, classify(text)) for p, key, d, text in gold_rows if p in papers]
        report("A) answer-list sentences", [(g, p or "unknown") for g, p in sent_pairs],
               sum(g == "-" for g, _ in sent_pairs) / max(len(sent_pairs), 1))
        mut_pairs, base_hits = [], 0
        for r in out:
            key = (r["pmid"], r["mutation"])
            if r["pmid"] in papers and key in gold:
                g = gold[key]
                pred = r["direction"]
                mut_pairs.append((pred if pred in g else Counter(g).most_common(1)[0][0], pred))
                base_hits += "-" in g
        report("B) our own sentences", mut_pairs, base_hits / max(len(mut_pairs), 1))
        print()

    print("A) runs the rules on the sentences from the answer list.")
    print("B) runs the whole pipeline: our mutations, our sentences, one vote per mutation.")
    print("A guess counts as right in B if it matches any direction the answer list")
    print("gives for that mutation (one mutation can affect several things).")
    print("\nSaved: impacts.csv")


if __name__ == "__main__":
    main()
