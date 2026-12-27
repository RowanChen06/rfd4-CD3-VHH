import sys, numpy as np
from pathlib import Path
ROOT = Path(r"D:\OO\H200\CD3-VHH")
def parse(p):
    lines = p.read_text(errors="replace").splitlines()
    names=[l.split(".")[1].strip() for l in lines if l.startswith("_atom_site.")]
    ci={n:i for i,n in enumerate(names)}
    out=[]
    for l in lines:
        if not l.startswith("ATOM"): continue
        t=l.split()
        if len(t)!=len(names): continue
        if t[ci["auth_asym_id"]]!="H": continue
        out.append((int(t[ci["auth_seq_id"]]), t[ci["label_atom_id"]], t[ci["label_comp_id"]],
                    np.array([float(t[ci["Cartn_x"]]),float(t[ci["Cartn_y"]]),float(t[ci["Cartn_z"]])])))
    return out
parent = ROOT/"4_expend_generate/scale/P12/ADI-98218/batch01_seed42/inference_samples/CD3__ADI-98218__P12_rep17/CD3__ADI-98218__P12_rep17_generated.cif"
child = ROOT/"6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep8/design_P12_ADI-98218_rep017__f035_rep8_generated.cif"
P, C = parse(parent), parse(child)
pm={(r,a):(c,x) for r,a,c,x in P}; cm={(r,a):(c,x) for r,a,c,x in C}
# sequence diffs on CA
ca_p={r:c for (r,a),(c,x) in pm.items() if a=="CA"}; ca_c={r:c for (r,a),(c,x) in cm.items() if a=="CA"}
diffs=[(r,ca_p[r],ca_c[r]) for r in sorted(ca_p) if ca_p[r]!=ca_c[r]]
print("seq diffs:", diffs)
# common atoms of CDR residues (25-32,50-59,95-106)
cdr=set(list(range(25,33))+list(range(50,60))+list(range(95,107)))
coords=[]
for (r,a) in set(pm)&set(cm):
    if r in cdr:
        coords.append((r,a,np.linalg.norm(pm[(r,a)][1]-cm[(r,a)][1])))
d=[v for r,a,v in coords]
print("CDR common-atom count:", len(d), "median inplace dev:", np.median(d), "max:", max(d))
# also all atoms
allc=[np.linalg.norm(pm[k][1]-cm[k][1]) for k in set(pm)&set(cm)]
print("all-atom inplace dev median/max:", np.median(allc), max(allc))

