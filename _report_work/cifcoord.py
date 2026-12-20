import re, sys, collections
sys.path.insert(0, r'D:\OO\H200\CD3-VHH\_report_work')
from cifdump import read_cif

p = r'D:\OO\H200\CD3-VHH\2_annotated-cif\inputs\P12\ADI-98218\CD3__ADI-98218__P12.cif'
cols, idx, rows = read_cif(p)


def get(r, name):
    return r[idx[name]].strip("'")


print('coordinate cols present:',
      [c.split('.')[-1] for c in cols if 'coordinate' in c.lower()])
for name in ('condition_coordinate_1_atom', 'condition_InternalCoordinate_1_atom'):
    if name not in idx:
        continue
    per = collections.defaultdict(collections.Counter)
    for r in rows:
        v = get(r, name)
        kind = 'set' if v not in ('.', '?') else 'null'
        per[get(r, 'auth_asym_id')][kind] += 1
    print(name, dict(per))
    for r in rows[:1]:
        print(' sample', get(r, 'auth_asym_id'), get(r, 'label_atom_id'), repr(get(r, name))[:80])
# sample non-null values for each
for name in ('condition_coordinate_1_atom', 'condition_InternalCoordinate_1_atom'):
    if name not in idx:
        continue
    vals = [(get(r, 'auth_asym_id'), get(r, 'label_seq_id'), get(r, 'label_atom_id'), get(r, name))
            for r in rows if get(r, name) not in ('.', '?')][:3]
    print(name, 'examples:', vals)
