import csv, os, sys, collections
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse, contacts

W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
for r in rows:
    if r["antibody.pass"] != "1.0":
        continue
    p = r["canonical_cif_path"].replace("/home/usr001/CD3-VHH", r"D:\OO\H200\CD3-VHH").replace("/", "\\")
    at = parse(p)
    h = collections.Counter()
    for (ca, ra, rn, cb, rb, rbn) in contacts(at):
        if cb == "H":
            h[(rb, rbn)] += 1
    print(r["design_id"], sorted(h))
