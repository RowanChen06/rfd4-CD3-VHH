import re
p = r"D:\OO\H200\CD3-VHH\_report_work\iface.py"
s = open(p, encoding="utf-8").read()
s = s.replace('d["Cartesian_x"]', 'd["Cartn_x"]').replace('d["Cartesian_y"]', 'd["Cartn_y"]').replace('d["Cartesian_z"]', 'd["Cartn_z"]')
open(p, "w", encoding="utf-8").write(s)
print("patched")
