import sqlite3, json, os, csv
p = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
con.row_factory = sqlite3.Row
cur = con.cursor()
print("=== designs schema")
print([r[1] for r in cur.execute("PRAGMA table_info(designs)")])
print("=== metric_observations schema")
print([r[1] for r in cur.execute("PRAGMA table_info(metric_observations)")])
print("=== criterion_results schema")
print([r[1] for r in cur.execute("PRAGMA table_info(criterion_results)")])
print("=== criteria")
for r in cur.execute("select * from criteria"):
    print(dict(r))
print("=== criteria_sets")
for r in cur.execute("select * from criteria_sets"):
    print(dict(r))
print("=== distinct metric names (top 80)")
for r in cur.execute("select metric_name, count(*) c from metric_observations group by 1 order by c desc limit 80"):
    print(r[0], r[1])
print("=== count by status")
for r in cur.execute("select status, count(*) from metric_observations group by 1"):
    print(r)
print("=== passers by batch")
q = """select d.design_id, d.run_id, d.seed, d.status,
 (select value_real from metric_observations m where m.design_id=d.design_id and m.metric_name='oracle_ppi.min_ipae_coi') ipae,
 (select value_real from metric_observations m where m.design_id=d.design_id and m.metric_name='refolded_target_aligned_binder_rmsd.rmsd') rmsd,
 (select value_real from metric_observations m where m.design_id=d.design_id and m.metric_name='oracle_ppi.ptm_coi') ptm,
 (select value_real from metric_observations m where m.design_id=d.design_id and m.metric_name='oracle_ppi.overall_plddt') plddt,
 (select value_real from metric_observations m where m.design_id=d.design_id and m.metric_name='oracle_ppi.overall_pae') pae
 from designs d order by ipae limit 40"""
for r in cur.execute(q):
    print(tuple(r))
