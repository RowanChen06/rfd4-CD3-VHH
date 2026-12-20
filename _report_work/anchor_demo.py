import re, sys, collections
sys.path.insert(0, r'D:\OO\H200\CD3-VHH\_report_work')
from cifdump import read_cif

AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))


def chain_seq(path, chain):
    cols, idx, rows = read_cif(path)
    out = []
    last = None
    for r in rows:
        if r[idx['auth_asym_id']].strip("'") != chain:
            continue
        key = r[idx['label_seq_id']].strip("'")
        if key == last:
            continue
        last = key
        comp = r[idx['label_comp_id']].strip("'")
        out.append(AA.get(comp, 'X'))
    return ''.join(out)


def anchor(sequence):
    n = len(sequence)
    positions = [i for i in range(19, min(28, n)) if sequence[i] == 'C']
    if not positions:
        positions = [i for i in range(min(35, n)) if sequence[i] == 'C']
    c23 = positions[0]
    w_cand = [i for i in range(c23 + 10, min(c23 + 25, n)) if sequence[i] == 'W']
    w41 = w_cand[0]
    cdr1 = (c23 + 4, w41 - 3)
    cdr2 = (w41 + 15, w41 + 24)
    wg = sequence.rfind('WG')
    c104 = sequence.rfind('C', 0, wg)
    cdr3 = (c104 + 1, wg - 1)
    fr3 = re.search(r'RFT[SIF]', sequence[cdr2[1]:wg]) or re.search(r'S[RKP]D', sequence[cdr2[1]:wg])
    return c23, w41, c104, wg, cdr1, cdr2, cdr3, fr3


for fw in ['ADI-98218', '60E11', 'ADI-98226']:
    p = rf'D:\OO\H200\CD3-VHH\VHH\{fw}\{fw}_sample_0.cif'
    s = chain_seq(p, 'B1')
    print('==', fw, 'len', len(s))
    print(s)
    c23, w41, c104, wg, c1, c2, c3, fr3 = anchor(s)
    print(f'C23 1based={c23+1} W41={w41+1} C104={c104+1} WG={wg+1}')
    for name, (lo, hi) in (('CDR1', c1), ('CDR2', c2), ('CDR3', c3)):
        print(f'  {name} {lo}-{hi} len={hi-lo+1} seq={s[lo-1:hi]}')
