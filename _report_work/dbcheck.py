import sqlite3, hashlib, os, glob
db = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
cur = con.cursor()
cur.execute("select name from sqlite_master where type='table'")
print([r[0] for r in cur.fetchall()])
cur.execute("select * from designs limit 1")
print([d[0] for d in cur.description])
for row in cur.execute("select design_id, run_id, seed from designs where design_id like '%rep01%'"):
    print(row)
