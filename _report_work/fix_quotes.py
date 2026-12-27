import io, re
p = r"D:\OO\H200\CD3-VHH\reports\CD3-VHH_全流程复盘_v1.md"
src = io.open(p, encoding="utf-8").read().split("\n")
out = []
in_code = False
open_q = True
for line in src:
    if line.startswith("```"):
        in_code = not in_code
        out.append(line); continue
    if in_code or line.lstrip().startswith("|"):
        out.append(line); continue
    buf = []
    for ch in line:
        if ch == '"':
            buf.append("\u201c" if open_q else "\u201d")
            open_q = not open_q
        else:
            buf.append(ch)
    out.append("".join(buf))
txt = "\n".join(out)
io.open(p, "w", encoding="utf-8").write(txt)
print("quotes ", txt.count("\u201c"), txt.count("\u201d"))
