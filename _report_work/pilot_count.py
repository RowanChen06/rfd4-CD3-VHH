import csv, glob, os
root = r"D:\OO\H200\CD3-VHH\3_small_generate_eval"
rows = []
for p in glob.glob(os.path.join(root, "*", "*", "seed_*", "inference_metrics", "per_example_metrics.csv")):
    parts = p.split(os.sep)
    grp, fw, seed = parts[-5], parts[-4], parts[-3]
    for r in csv.DictReader(open(p, newline="", encoding="utf-8")):
        rows.append((grp, fw, seed, r.get("example_id"), r.get("antibody.pass"), r.get("ppi.pass"), r.get("oracle_ppi.min_ipae_coi"), r.get("refolded_target_aligned_binder_rmsd.rmsd")))
print("runs", len({(a,b,c) for a,b,c,_,_,_,_,_ in rows}), "designs", len(rows))
def ok(v):
    try: return float(v) == 1.0
    except Exception: return False
ab = [r for r in rows if ok(r[4])]
pp = [r for r in rows if ok(r[5])]
print("antibody pass", len(ab), "ppi pass", len(pp))
for r in ab: print("  AB", r)
for r in pp:
    if not ok(r[4]): print("  PPI-only", r)
import collections
print("pass by framework", collections.Counter(r[1] for r in ab))
print("pass by group", collections.Counter(r[0] for r in ab))
print("ipae<=2 count", sum(1 for r in rows if r[6] and float(r[6]) <= 2.0))
