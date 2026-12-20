import csv, os, sys, collections, random, json
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse, contacts

W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
def path(r):
    return r["canonical_cif_path"].replace("/home/usr001/CD3-VHH", r"D:\OO\H200\CD3-VHH").replace("/", "\\")

def counts(r):
    at = parse(path(r)); e = collections.Counter(); h = collections.Counter()
    for (ca, ra, rn, cb, rb, rbn) in contacts(at):
        if ca == "E": e[ra] += 1
        if cb == "H": h[rb] += 1
    return e, h

pas = [r for r in rows if r["antibody.pass"] == "1.0"]
fails = [r for r in rows if r["antibody.pass"] != "1.0"]
random.seed(0)
fs = random.sample(fails, 30)
out = {}
for name, grp in (("pass", pas), ("fail", fs)):
    E = collections.Counter(); H = collections.Counter(); npair = []
    for r in grp:
        e, h = counts(r); npair.append(sum(e.values()))
        for k in e: E[k] += 1
        for k in h: H[k] += 1
    out[name] = {"n": len(grp), "E": dict(E), "H": dict(H),
                 "mean_pairs": sum(npair)/len(npair)}
json.dump(out, open(os.path.join(os.path.dirname(__file__), "contact_counts.json"), "w"), indent=1)
print({k: (v["n"], round(v["mean_pairs"], 1), len(v["E"]), len(v["H"])) for k, v in out.items()})
