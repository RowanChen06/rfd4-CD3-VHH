import sqlite3, json, sys
p = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{p}?mode=ro", uri=True)
cur = con.cursor()
tabs = [r[0] for r in cur.execute("select name from sqlite_master where type='table' order by 1")]
print("TABLES:", tabs)
for t in tabs:
    try:
        n = cur.execute(f"select count(*) from {t}").fetchone()[0]
        print(f"{t}: {n}")
    except Exception as e:
        print(t, "ERR", e)
print("--- runs")
for r in cur.execute("select * from runs order by started_at"):
    print(r)
print("--- designs per run")
for r in cur.execute("select run_id, count(*), group_concat(distinct seed) from designs group by run_id order by run_id"):
    print(r)
print("--- passer evals")
for r in cur.execute("select * from passer_evaluations"):
    print(r)
