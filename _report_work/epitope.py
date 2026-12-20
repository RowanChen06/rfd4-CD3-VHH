import csv, os, collections, sys
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse, contacts, CDR1, CDR2, CDR3

W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = [r for r in csv.DictReader(open(W, newline="", encoding="utf-8")) if r["antibody.pass"] == "1.0"]
print("passers", len(rows))
efreq = collections.Counter(); dfreq = collections.Counter(); cdr = collections.Counter()
per = []
for r in rows:
    p = r["canonical_cif_path"]
    p = p.replace("/home/usr001/CD3-VHH", r"D:\OO\H200\CD3-VHH").replace("/", "\\")
    at = parse(p)
    pr = contacts(at)
    e = collections.Counter(); d = collections.Counter()
    c = collections.Counter()
    for (ca, ra, rn, cb, rb, rbn) in pr:
        if ca == "E": e[ra] += 1
        if ca == "D": d[ra] += 1
        if rb in CDR1: c["CDR1"] += 1
        elif rb in CDR2: c["CDR2"] += 1
        elif rb in CDR3: c["CDR3"] += 1
        else: c["FR"] += 1
    for ra in e: efreq[ra] += 1
    for ra in d: dfreq[ra] += 1
    cdr.update(c)
    per.append((r["design_id"], sum(e.values()), sum(d.values()), dict(c), sorted(e)))
print("E residues (n_passers touching):", sorted(efreq.items(), key=lambda kv: -kv[1]))
print("D residues:", sorted(dfreq.items(), key=lambda kv: -kv[1]))
print("binder side totals:", dict(cdr))
for x in per:
    print(x[0], "Econtacts", x[1], "Dcontacts", x[2], x[3])
