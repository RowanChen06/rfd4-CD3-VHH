import csv
from pathlib import Path
ROOT = Path(r"D:\OO\H200\CD3-VHH")
rows = list(csv.DictReader(open(ROOT/"6_refine_eval/parents.tsv", encoding="utf-8"), delimiter="\t"))
for r in rows:
    if "rep017" in r["design_id"]:
        print(r["design_id"]); print(r["cif_path"])
        print(ROOT/"6_refine_eval/refine_inputs"/f'{r["design_id"]}.cif')
        print((ROOT/"6_refine_eval/refine_inputs"/f'{r["design_id"]}.cif').exists())
