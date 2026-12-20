import re, sys, collections


def read_cif(path):
    txt = open(path, encoding='utf-8', errors='replace').read()
    cols = re.findall(r'^_(atom_site\.\S+)', txt, re.M)
    m = re.search(r'^loop_\s*\n((?:_atom_site\.\S+\s*\n)+)', txt, re.M)
    body_start = m.end()
    lines = txt[body_start:].split('\n')
    rows = []
    for ln in lines:
        if not ln.strip():
            continue
        if ln.startswith('#'):
            break
        tok = re.findall(r"'[^']*'|\"[^\"]*\"|\S+", ln)
        if len(tok) < len(cols):
            continue
        rows.append(tok[:len(cols)])
        if len(rows) > 200000:
            break
    idx = {c.split('.')[-1]: i for i, c in enumerate(cols)}
    return cols, idx, rows


def main():
    path = sys.argv[1]
    cols, idx, rows = read_cif(path)
    print('n_atom_site_cols', len(cols))
    print('cols', [c.split('.')[-1] for c in cols])
    print('n_atoms', len(rows))
    ch = collections.Counter(r[idx['auth_asym_id']] for r in rows)
    print('chains', dict(ch))
    res = collections.OrderedDict()
    for r in rows:
        res.setdefault((r[idx['auth_asym_id']], r[idx['label_seq_id']].strip("'")),
                       r[idx['label_comp_id']].strip("'"))
    print('n_res', len(res))
    print('res per chain', {c: sum(1 for k in res if k[0] == c) for c in ch})
    print('comps', sorted({v for v in res.values()}))
    if 'condition_hotspot_1_atom' in idx:
        hot = [r for r in rows if r[idx['condition_hotspot_1_atom']].strip("'") in ('1', 'True')]
        print('hotspot atoms', len(hot), [(r[idx['auth_asym_id']], r[idx['auth_seq_id']],
                                           r[idx['label_comp_id']], r[idx['label_atom_id']]) for r in hot])
    if 'annotation_expsegmin_1_residue' in idx:
        seen = []
        for r in rows:
            if r[idx['annotation_expsegmin_1_residue']].strip("'") not in ('-1', '?', '.'):
                key = (r[idx['auth_asym_id']], r[idx['label_seq_id']], r[idx['label_comp_id']])
                if key not in [x[0] for x in seen]:
                    seen.append((key, r[idx['annotation_expsegmin_1_residue']],
                                 r[idx['annotation_expsegmax_1_residue']]))
        print('sentinel residues', seen)


if __name__ == '__main__':
    main()
