import re, sys, collections
sys.path.insert(0, r'D:\OO\H200\CD3-VHH\_report_work')
from cifdump import read_cif

path = r'D:\OO\H200\CD3-VHH\2_annotated-cif\inputs\P12\ADI-98218\CD3__ADI-98218__P12.cif'
txt = open(path, encoding='utf-8', errors='replace').read()
cats = sorted(set(re.findall(r'^_(?!atom_site)(\w+)\.', txt, re.M)))
print('other categories:', cats)
print('header lines:', [l for l in txt.split('\n')[:25] if l.startswith(('data_', '_entry', '_struct.', '_entity.', 'loop_'))][:12])

cols, idx, rows = read_cif(path)
def col(r, name): return r[idx[name]].strip("'")
seq = collections.Counter()
for r in rows:
    if col(r, 'label_comp_id') in ('8-8', '10-10', '12-12'):
        seq[col(r, 'condition_sequence_1_residue')] += 1
print('sentinel condition_sequence values:', dict(seq))
cg = collections.Counter(col(r, 'condition_CoordinateGroup_1_atom') for r in rows)
print('CoordinateGroup counts:', dict(cg))
cath = collections.Counter(col(r, 'condition_cath-label_1_residue') for r in rows)
print('cath values:', dict(cath))
ix = collections.Counter(col(r, 'condition_index_1_residue') for r in rows)
print('index values:', dict(ix))
ig = collections.Counter(col(r, 'condition_index-group_1_token') for r in rows)
print('index-group tokens (top):', ig.most_common(6))
# a sentinel row and a framework row detail
for r in rows:
    if col(r, 'label_comp_id') == '8-8':
        print('sentinel row:', [(k, col(r, k)) for k in ['label_comp_id', 'label_seq_id', 'auth_seq_id', 'label_atom_id', 'condition_sequence_1_residue', 'condition_CoordinateGroup_1_atom', 'annotation_expsegmin_1_residue', 'Cartn_x']])
        break
h = [r for r in rows if col(r, 'auth_asym_id') == 'H']
fw = [r for r in h if col(r, 'label_comp_id') not in ('8-8', '10-10', '12-12')]
print('H framework atoms:', len(fw), 'residues:', len({col(r, 'label_seq_id') for r in fw}))
print('H first atom cond seq:', [(k, col(fw[0], k)) for k in ['label_comp_id', 'label_seq_id', 'condition_sequence_1_residue', 'condition_CoordinateGroup_1_atom']])
# residue-level: number of H residues with CoordinateGroup 1 at N
n1 = collections.Counter()
for r in h:
    if col(r, 'label_atom_id') == 'N':
        n1[col(r, 'condition_CoordinateGroup_1_atom')] += 1
print('H residues by N-atom CoordinateGroup:', dict(n1))
