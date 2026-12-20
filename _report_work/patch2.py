p = r"D:\OO\H200\CD3-VHH\_report_work\epitope.py"
s = open(p, encoding="utf-8").read()
s = s.replace('''    if not os.path.isabs(p):
        p = os.path.join(r"D:\\OO\\H200\\CD3-VHH", p)''', '''    p = p.replace("/home/usr001/CD3-VHH", r"D:\\OO\\H200\\CD3-VHH").replace("/", "\\\\")''')
open(p, "w", encoding="utf-8").write(s)
print(open(p, encoding="utf-8").read()[300:700])
