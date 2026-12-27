import sqlite3, hashlib, os
db = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
cur = con.cursor()
cur.execute("select id, example_id, structure_artifact_id, seed from designs where id like '%rep01%'")
for row in cur.fetchall():
    print(row)
cur.execute("select * from artifacts limit 1")
print([d[0] for d in cur.description])
