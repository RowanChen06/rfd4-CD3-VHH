import sys
import docx
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

P = sys.argv[1] if len(sys.argv) > 1 else r'D:\OO\H200\CD3-VHH\reports\CD3-VHH_作业手册_v1.docx'
d = docx.Document(P)

first = True
n = 0
for p in d.paragraphs:
    if p.style.name.startswith('Heading 1'):
        if first:
            first = False
            continue
        p.paragraph_format.page_break_before = True
        n += 1
    if p.style.name.startswith('Heading'):
        p.paragraph_format.keep_with_next = True

# keep table rows intact across pages
for t in d.tables:
    for row in t.rows:
        trPr = row._tr.get_or_add_trPr()
        cant = OxmlElement('w:cantSplit')
        trPr.append(cant)

d.save(P)
print('page breaks inserted:', n)
