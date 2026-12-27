import numpy as np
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
        if len(t)!=len(names) or t[ci["auth_asym_id"]]!="H": continue
        out.append((int(t[ci["auth_seq_id"]]), t[ci["label_atom_id"]], t[ci["label_comp_id"]],
                    np.array([float(t[ci["Cartn_x"]]),float(t[ci["Cartn_y"]]),float(t[ci["Cartn_z"]])])))
    return out
parent = ROOT/"4_expend_generate/scale/P12/ADI-98218/batch01_seed42/inference_samples/CD3__ADI-98218__P12_rep17/CD3__ADI-98218__P12_rep17_generated.cif"
child = ROOT/"6_refine_eval/refine_output/design_P12_ADI-98218_rep017/f035/inference_samples/design_P12_ADI-98218_rep017__f035_rep8/design_P12_ADI-98218_rep017__f035_rep8_generated.cif"
pm={(r,a):(c,x) for r,a,c,x in parse(parent)}; cm={(r,a):(c,x) for r,a,c,x in parse(child)}
d=sorted(((np.linalg.norm(pm[k][1]-cm[k][1]),k,pm[k][0],cm[k][0]) for k in set(pm)&set(cm)), reverse=True)
for v,k,pc,cc in d[:8]: print(f"{k[0]:>3} {k[1]:<4} {pc}->{cc}  {v:.2f}")
# backbone (N,CA,C,O) only
bb=[t[0] for t in d if t[1][1] in ("N","CA","C","O")]
print("backbone atoms n=",len(bb),"median",round(float(np.median(bb)),3),"max",round(max(bb),3))

