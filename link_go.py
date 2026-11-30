import argparse
import csv
import random
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from impact_direction import clause_with, split_papers

GENERIC = {"GO:0005488": "binding", "GO:0005515": "protein binding", "GO:0003824": "catalytic activity"}
STOP = {"activity", "activities", "active", "binding", "bind", "binds", "bound", "the", "of", "and", "or",
        "to", "on", "as", "a", "an", "in", "with", "by", "for", "acting", "group", "other", "compounds",
        "donors", "acceptor", "protein", "proteins", "mutant", "mutants", "mutation", "mutations", "wild",
        "type", "enzyme", "enzymes", "was", "were", "is", "are", "that", "this", "these", "than", "not",
        "no", "fold", "both", "which", "its", "has", "had", "have", "from", "into", "at", "be", "been",
        "using", "showed", "shown", "also", "only", "all", "residue", "residues", "site", "sites",
        "effect", "effects", "level", "levels", "increased", "decreased", "reduced", "compared"}
BIND_CUES = re.compile(r"\bbind|\bbound\b|affinit|\bK\s?\(?m\)?\b|\bKM\b|\bkdiss|dissociat|"
                       r"interact|Michaelis", re.I)
ACT_CUES = re.compile(r"activit|catal|\bkcat|\brate|vmax|efficien|hydroly|turnover|"
                      r"cleav|inhibit|currents?\b|\bactive\b|inactiv", re.I)
KM = re.compile(r"\bK\s?\(?m\)?\b|\bKM\b|Michaelis", re.I)


def stems(text):
    out = set()
    for w in re.findall(r"[a-z0-9]+", text.lower()):
        if w in STOP or len(w) < 3 or w.isdigit():
            continue
        out.add(w[:6])
    return out


def load_go(path):
    go, parents = {}, {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            go[r["go_id"]] = r
            parents[r["go_id"]] = [p for p in r["parents"].split(",") if p]
            for a in filter(None, r["alt_ids"].split(",")):
                go.setdefault(a, r)
    return go, parents


class GO:
    def __init__(self, path):
        self.terms, self.parents = load_go(path)

    def canon(self, g):
        t = self.terms.get(g)
        if not t:
            return g
        if t["obsolete"] == "1" and t["replaced_by"]:
            return t["replaced_by"]
        return t["go_id"]

    def name(self, g):
        t = self.terms.get(g)
        return t["name"] if t else ""

    def names(self, g):
        t = self.terms.get(g)
        if not t:
            return []
        return [t["name"]] + [x for x in t["synonyms"].split("|") if x]

    @lru_cache(None)
    def ancestors(self, g):
        out = set()
        for p in self.parents.get(g, []):
            out |= {p} | self.ancestors(p)
        return frozenset(out)

    def close(self, a, b):
        a, b = self.canon(a), self.canon(b)
        return a == b or a in self.ancestors(b) or b in self.ancestors(a)


def kind_of(text):
    b, a = bool(BIND_CUES.search(text)), bool(ACT_CUES.search(text))
    if b and not a:
        return "binding"
    if a and b and (KM.search(text) or re.search(r"\bbind|\bbound\b|affinit|kdiss|dissociat", text, re.I)):
        return "binding"
    return "activity"


def term_kind(name):
    return "binding" if name.endswith("binding") else "activity"


class Linker:
    def __init__(self, go, uniprot_terms, papers=None):
        self.go = go
        self.uniprot = uniprot_terms
        self.papers = papers or {}
        self.index = []
        for g, t in go.terms.items():
            if g != t["go_id"] or t["obsolete"] == "1":
                continue
            for n in go.names(g):
                s = stems(n)
                enzyme_word = any(w.endswith("ase") and len(w) > 5 for w in re.findall(r"[a-z]+", n.lower()))
                if len(s) >= 2 or (s and enzyme_word):
                    self.index.append((g, s, term_kind(t["name"])))

    def listed(self, uids):
        out = set()
        for u in uids:
            out |= self.uniprot.get(u, set())
        return out

    def main_activity(self, listed, pmid):
        acts = [g for g in listed if term_kind(self.go.name(g)) == "activity"
                and "homodimerization" not in self.go.name(g)]
        if not acts:
            return "GO:0003824"
        words = self.papers.get(pmid, Counter())

        def paper_score(g):
            best = 0
            for n in self.go.names(g):
                s = stems(n)
                if s:
                    best = max(best, sum(min(words[w], 20) for w in s) / len(s))
            return best

        return max(acts, key=lambda g: (paper_score(g), len(self.go.ancestors(g)), g))

    def link(self, text, uids, pmid=None):
        words = stems(text)
        kind = kind_of(text)
        listed = self.listed(uids)
        pool = {}
        for g in listed:
            pool[g] = 3
            for a in self.go.ancestors(g):
                pool.setdefault(a, 2)
        pool.pop("GO:0003674", None)
        for g in GENERIC:
            pool.setdefault(g, 1)
        best, best_key = None, None
        for g, source in pool.items():
            overlap = max((len(words & stems(n)) for n in self.go.names(g)), default=0)
            if not overlap or term_kind(self.go.name(g)) != kind:
                continue
            key = (overlap, source, len(self.go.ancestors(g)))
            if best_key is None or key > best_key:
                best, best_key = g, key
        for g, s, k in ([] if listed else self.index):
            if k == kind and s <= words:
                key = (len(s), 0, len(self.go.ancestors(g)))
                if best_key is None or key[0] > best_key[0] or (key[0] == best_key[0] and best_key[1] == 0 and key > best_key):
                    best, best_key = g, key
        if best:
            return best, "word match"
        if kind == "binding":
            return ("GO:0005488" if KM.search(text) else "GO:0005515"), "binding fallback"
        return self.main_activity(listed, pmid), "main activity"


def load_uniprot_terms(path):
    terms = defaultdict(set)
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            terms[r["uniprot_id"]].add(r["go_id"])
    return terms


def split_ids(text):
    return [u.strip() for u in text.split(",") if u.strip()]


def score(pairs, go):
    n = len(pairs)
    exact = sum(go.canon(p) == go.canon(g) for g, p in pairs)
    close = sum(go.close(g, p) for g, p in pairs)
    return n, exact / max(n, 1), close / max(n, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corpus", default="enzyminer-corpus-demo.csv")
    ap.add_argument("--mutations", default="mutations.csv")
    ap.add_argument("--grounded", default="grounded_mutations.csv")
    ap.add_argument("--uniprot-go", default="uniprot_go.tsv")
    ap.add_argument("--go", default="go_mf.tsv")
    ap.add_argument("--papers", default="papers")
    ap.add_argument("--test-size", type=int, default=13)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    go = GO(args.go)
    paper_words = {}
    for path in Path(args.papers).glob("*.txt"):
        text = path.read_text(encoding="utf-8").lower()
        paper_words[path.stem] = Counter(w[:6] for w in re.findall(r"[a-z0-9]+", text))
    linker = Linker(go, load_uniprot_terms(args.uniprot_go), paper_words)

    gold_rows, gold = [], defaultdict(set)
    with open(args.corpus, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = r.get("property_id", "").strip()
            if r.get("pmid", "").isdigit() and g:
                key = (r["pmid"], f'{r["wt_residue"]}{r["position"]}{r["m_residue"]}')
                gold[key].add(g)
                gold_rows.append((r["pmid"], split_ids(r["uniprot_id"]), r.get("text", ""), g))
    dev, test = split_papers({p for p, *_ in gold_rows}, args.test_size, args.seed)

    protein = {}
    with open(args.grounded, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["status"] == "grounded":
                protein[(r["pmid"], r["mutation"])] = r["uniprot_id"]

    votes = defaultdict(list)
    with open(args.mutations, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = (r["pmid"], r["mutation"])
            if key not in protein:
                continue
            clause = clause_with(r["sentence"], r["matched_text"])
            g, how = linker.link(clause, split_ids(protein[key]), key[0])
            votes[key].append((g, how, r["sentence"]))

    out = []
    for key, vs in sorted(votes.items(), key=lambda x: (int(x[0][0]), x[0][1])):
        word_votes = [g for g, how, _ in vs if how == "word match"]
        g = Counter(word_votes or [g for g, _, _ in vs]).most_common(1)[0][0]
        how, sent = next((h, s) for x, h, s in vs if x == g)
        out.append({"pmid": key[0], "mutation": key[1], "uniprot_id": protein[key], "go_id": g,
                    "go_name": go.name(g), "how": how, "sentences": len(vs),
                    "set": "test" if key[0] in test else "dev", "in_gold": key in gold,
                    "evidence": sent})
    with open("go_links.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    print(f"Papers: {len(dev)} development, {len(test)} test (seed {args.seed})\n")
    print("'exact' = same GO term as the answer list.")
    print("'close' = same term, or one is a parent/child of the other in the GO tree.\n")
    for part, papers in (("TEST set", test), ("Development set", dev)):
        print(f"{part}:")
        a_pairs = [(g, linker.link(t, u, p)[0]) for p, u, t, g in gold_rows if p in papers]
        base = [(g, "GO:0005515") for g, _ in a_pairs]
        n, ex, cl = score(a_pairs, go)
        _, bex, bcl = score(base, go)
        print(f"  A) answer-list sentences  n={n:3}  exact {ex:.2f}  close {cl:.2f}"
              f"   (always 'protein binding': exact {bex:.2f}, close {bcl:.2f})")
        preds = [r for r in out if r["pmid"] in papers and r["in_gold"]]
        gold_pairs = [(k, g) for k, gs in gold.items() if k[0] in papers for g in gs]
        hit_ex = sum(any(go.canon(r["go_id"]) == go.canon(g) for g in gold[(r["pmid"], r["mutation"])])
                     for r in preds)
        hit_cl = sum(any(go.close(r["go_id"], g) for g in gold[(r["pmid"], r["mutation"])]) for r in preds)
        found = {(r["pmid"], r["mutation"]): r["go_id"] for r in preds}
        rec_ex = sum(k in found and go.canon(found[k]) == go.canon(g) for k, g in gold_pairs)
        rec_cl = sum(k in found and go.close(found[k], g) for k, g in gold_pairs)
        if preds:
            print(f"  B) whole pipeline         n={len(preds):3}  precision exact {hit_ex / len(preds):.2f}"
                  f" close {hit_cl / len(preds):.2f} | recall exact {rec_ex / len(gold_pairs):.2f}"
                  f" close {rec_cl / len(gold_pairs):.2f}")
        print()
    hows = Counter(r["how"] for r in out)
    print("How each mutation was linked: " + ", ".join(f"{k} {v}" for k, v in hows.most_common()))
    print("\nSaved: go_links.csv")


if __name__ == "__main__":
    main()
