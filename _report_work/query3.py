import sqlite3
p = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
con.row_factory = sqlite3.Row
cur = con.cursor()
print("=== distinct metric names")
for r in cur.execute("select name, count(*) c from metric_observations group by 1 order by c desc limit 200"):
    print(r[0], r[1])
print("=== status")
for r in cur.execute("select status, count(*) from metric_observations group by 1"):
    print(tuple(r))
print("=== top passers detail")
q = """select d.id, d.run_id, d.seed,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='oracle_ppi.min_ipae_coi') ipae,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='refolded_target_aligned_binder_rmsd.rmsd') rmsd,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='oracle_ppi.ptm_coi') ptm,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='oracle_ppi.overall_plddt') plddt,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='oracle_ppi.overall_pae') pae,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='interchain_interactions.hbond_atom_pair_count_coi') hb,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='interchain_interactions.saltbridge_residue_pair_count_coi') sb,
 (select value_real from metric_observations m where m.design_id=d.id and m.name='interchain_interactions.pistack_residue_pair_count_coi') ps
 from designs d order by ipae limit 20"""
print(" | ".join(["design","run","seed","ipae","rmsd","ptm","plddt","pae","hb","sb","ps"]))
for r in cur.execute(q):
    print(" | ".join(str(x) for x in tuple(r)))
