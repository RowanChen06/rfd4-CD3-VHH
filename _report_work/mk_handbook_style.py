import io

src = r'D:\OO\H200\CD3-VHH\_report_work\style_docx.py'
dst = r'D:\OO\H200\CD3-VHH\_report_work\style_docx_handbook.py'
s = io.open(src, encoding='utf-8').read()
old_p = 'CD3-VHH_全流程复盘_v1.docx'
new_p = 'CD3-VHH_作业手册_v1.docx'
assert old_p in s
s = s.replace(old_p, new_p)
s = s.replace('全流程复盘 ｜ 第', '作业手册 ｜ 第')
io.open(dst, 'w', encoding='utf-8').write(s)
print('written')
