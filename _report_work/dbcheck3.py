import sqlite3, hashlib, os
db = r"D:\OO\H200\CD3-VHH\0_campaign_ledger\campaign.sqlite"
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
cur = con.cursor()
cur.execute("""select d.id, a.relative_path, a.original_path, a.sha256, a.size_bytes
from designs d join artifacts a on a.id = d.structure_artifact_id
where d.id in ('design_P12_ADI-98218_rep01','design_P12_ADI-98218_rep000')""")
for r in cur.fetchall(): print(r)
print("---")
p = r"D:\OO\H200\CD3-VHH\3_small_generate_eval\P12\ADI-98218\seed_42\inference_samples\CD3__ADI-98218__P12\CD3__ADI-98218__P12_generated.cif"
print(os.path.isfile(p), os.path.getsize(p) if os.path.isfile(p) else "")
print(hashlib.sha256(open(p,'rb').read()).hexdigest())
