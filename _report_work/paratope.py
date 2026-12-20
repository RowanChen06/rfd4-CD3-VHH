import csv, os, sys, collections, random
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse, contacts

W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
def path(r):
    return r["canonical_cif_path"].replace("/home/usr001/CD3-VHH", r"D:\OO\H200\CD3-VHH").replace("/", "\\")

def hset(r):
    at = parse(path(r))
    s = set(); n = 0
    for (ca, ra, rn, cb, rb, rbn) in contacts(at):
        if cb == "H":
            s.add((rb, rbn)); n += 1
    return s, n

pas = [r for r in rows if r["antibody.pass"] == "1.0"]
fails = [r for r in rows if r["antibody.pass"] != "1.0"]
random.seed(0)
fs = random.sample(fails, 30)
for name, grp in (("PASS", pas), ("FAIL30", fs)):
    freq = collections.Counter(); tot = []
    for r in grp:
        s, n = hset(r); tot.append(n)
        for k in s: freq[k] += 1
    print(f"== {name} n={len(grp)} mean contact atom pairs={sum(tot)/len(tot):.1f} mean distinct H res={sum(1 for _ in grp) and 0}")
    print("   ", [(k, v) for k, v in sorted(freq.items(), key=lambda kv: -kv[1])])
