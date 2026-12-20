import io
p = r"D:\OO\H200\CD3-VHH\reports\CD3-VHH_全流程复盘_v1.md"
lines = io.open(p, encoding="utf-8").read().split("\n")
for i, l in enumerate(lines):
    if l.startswith("|---") or l.startswith("|:--"):
        print(i, l)
