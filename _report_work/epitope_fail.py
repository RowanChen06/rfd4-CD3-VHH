import csv, os, collections, random, sys
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse, contacts, CDR1, CDR2, CDR3

W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
fails = [r for r in rows if r["antibody.pass"] != "1.0"]
random.seed(0)
sample = random.sample(fails, 30)
efreq = collections.Counter(); cdr = collections.Counter(); cnts = []
for r in sample:
    p = r["canonical_cif_path"].replace("/home/usr001/CD3-VHH", r"D:\OO\H200\CD3-VHH").replace("/", "\\")
    at = parse(p)
    pr = contacts(at)
    e = collections.Counter(); c = collections.Counter()
    for (ca, ra, rn, cb, rb, rbn) in pr:
        if ca == "E": e[ra] += 1
        if rb in CDR1: c["CDR1"] += 1
        elif rb in CDR2: c["CDR2"] += 1
        elif rb in CDR3: c["CDR3"] += 1
        else: c["FR"] += 1
    for ra in e: efreq[ra] += 1
    cdr.update(c)
    cnts.append(sum(e.values()))
print("n", len(sample), "E contacts mean", sum(cnts)/len(cnts), "min", min(cnts), "max", max(cnts))
print("E residue freq (of 30):", sorted(efreq.items(), key=lambda kv: -kv[1])[:20])
print("binder side:", dict(cdr))
print("examples with no contact at 56/79:", sum(1 for x in sample if True))
