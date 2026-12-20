import csv, json, statistics as st, collections, math, os
W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
print("rows", len(rows))

def f(r, k):
    v = r.get(k, "")
    try:
        return float(v)
    except Exception:
        return None

seqs = collections.Counter(r["sequence_sha256"] for r in rows)
print("unique seq", len(seqs), "max dup", seqs.most_common(3))
print("dup groups", sum(1 for s, c in seqs.items() if c > 1))

ip = [(f(r, "oracle_ppi.min_ipae_coi"), f(r, "refolded_target_aligned_binder_rmsd.rmsd")) for r in rows]
ipv = [a for a, b in ip]
ipv.sort()
print("ipae min/med/max", round(ipv[0], 3), round(st.median(ipv), 3), round(ipv[-1], 3))
bins = [0, 1, 2, 3, 5, 10, 15, 20, 25, 30]
for lo, hi in zip(bins, bins[1:]):
    print(f"  ipae [{lo},{hi}): {sum(1 for v in ipv if lo <= v < hi)}")
print("  <2.0:", sum(v <= 2.0 for v in ipv), " <2.5:", sum(v <= 2.5 for v in ipv), " <5:", sum(v <= 5 for v in ipv))
# correlation
xs = [a for a, b in ip if a is not None and b is not None]
ys = [b for a, b in ip if a is not None and b is not None]
n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
cov = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / n
sx = math.sqrt(sum((a - mx) ** 2 for a in xs) / n); sy = math.sqrt(sum((b - my) ** 2 for b in ys) / n)
print("pearson ipae~rmsd", round(cov / (sx * sy), 3), "n", n)

per = collections.defaultdict(list)
for r in rows:
    per[r["batch"]].append(f(r, "oracle_ppi.min_ipae_coi"))
for b in sorted(per):
    v = sorted(per[b])
    print(b, "n", len(v), "median", round(st.median(v), 2), "p10", round(v[int(0.1 * len(v))], 2), "min", round(v[0], 2))

pas = [r for r in rows if f(r, "antibody.pass") == 1]
print("passers", len(pas))
for r in sorted(pas, key=lambda r: f(r, "oracle_ppi.min_ipae_coi")):
    print(" ", r["design_id"], r["batch"], "ipae", round(f(r, "oracle_ppi.min_ipae_coi"), 3),
          "rmsd", round(f(r, "refolded_target_aligned_binder_rmsd.rmsd"), 3),
          "ptm", f(r, "oracle_ppi.ptm_coi"), "plddt_coi", f(r, "oracle_ppi.plddt_coi"),
          "pae", f(r, "oracle_ppi.overall_pae"), "hb", f(r, "interchain_interactions.hbond_atom_pair_count_coi"),
          "sb", f(r, "interchain_interactions.saltbridge_residue_pair_count_coi"),
          "cms", round(f(r, "contact_molecular_surface.contact_ms_binder") or 0, 1),
          "cdrfrac", round(f(r, "antibody_contacts.cdr_contact_fraction") or 0, 2))
# hotspot P3 mapping
p3 = {}
for b, seed in [("b01", 42), ("b02", 46), ("b03", 50), ("b04", 54), ("b05", 58)]:
    d = rf"D:\OO\H200\CD3-VHH\4_expend_generate\scale\P12\ADI-98218\batch0{b[-1]}_seed{seed}"
    p = os.path.join(d, "hotspot_sampling.jsonl")
    if not os.path.isfile(p):
        print("missing", p); continue
    for line in open(p, encoding="utf-8"):
        rec = json.loads(line)
        s = rec.get("sampled_P3_hotspot") or {}
        m = rec["example_id"].split("_rep")[-1]
        p3[(b, m)] = f"{s.get('chain')}:{s.get('auth_res_id')}:{s.get('residue')}:{s.get('atom')}"
print("P3 records", len(p3), "distinct", len(set(p3.values())))
c = collections.Counter(p3.values())
print("P3 top", c.most_common(8))
print("passers P3:")
for r in sorted(pas, key=lambda r: f(r, "oracle_ppi.min_ipae_coi")):
    m = r["design_id"].split("_rep")[-1]
    print("  ", r["design_id"], p3.get((r["batch"], m)))
allp = collections.Counter(p3.values())
print("passer P3 distinct", len({p3.get((r['batch'], r['design_id'].split('_rep')[-1])) for r in pas}))
