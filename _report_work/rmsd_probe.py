import sys, collections
import numpy as np
sys.path.insert(0, r"D:\OO\H200\CD3-VHH\_report_work")
from iface import parse

DES = r"D:\OO\H200\CD3-VHH\4_expend_generate\scale\P12\ADI-98218\batch02_seed46\inference_samples\CD3__ADI-98218__P12_rep151\CD3__ADI-98218__P12_rep151_generated.cif"
REF = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\evaluation\P12\ADI-98218\evaluation_samples\CD3__ADI-98218__P12_rep151_generated_758b24b5\CD3__ADI-98218__P12_rep151_generated_758b24b5_af3_ppi_refolded.cif"

BB = ("N", "CA", "C", "O")

def load(path):
    at = parse(path)
    d = {}
    for a in at:
        d[(a[0], int(a[1]), a[3])] = np.array([a[4], a[5], a[6]], dtype=float)
    return d

def keys_for(d, chains, atoms):
    return [k for k in d if k[0] in chains and (atoms is None or k[2] in atoms)]

def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, pc, qc

def rmsd_after(d1, d2, align, calc, label):
    ka = [k for k in keys_for(d1, align[0], align[1]) if k in d2]
    P = np.array([d1[k] for k in ka]); Q = np.array([d2[k] for k in ka])
    R, pc, qc = kabsch(P, Q)
    kc = [k for k in keys_for(d1, calc[0], calc[1]) if k in d2]
    A = np.array([d1[k] for k in kc]); B = np.array([d2[k] for k in kc])
    A2 = (A - pc) @ R.T + qc
    rms = float(np.sqrt(((A2 - B) ** 2).sum(1).mean()))
    print(f"{label:58s} n={len(kc):5d}  rmsd={rms:.4f}")

d1, d2 = load(DES), load(REF)
print("chains design", dict(collections.Counter(k[0] for k in d1)))
print("chains refold", dict(collections.Counter(k[0] for k in d2)))
print("common keys", len(set(d1) & set(d2)), len(d1), len(d2))

rmsd_after(d1, d2, ({"D", "E"}, ("CA",)), ({"H"}, BB), "align target CA -> binder backbone")
rmsd_after(d1, d2, ({"D", "E"}, BB), ({"H"}, BB), "align target BB -> binder backbone")
rmsd_after(d1, d2, ({"D", "E"}, ("CA",)), ({"H"}, None), "align target CA -> binder ALL atoms")
rmsd_after(d1, d2, ({"D", "E", "H"}, BB), ({"D", "E", "H"}, BB), "align whole complex BB -> whole complex BB")
rmsd_after(d1, d2, ({"D", "E", "H"}, ("CA",)), ({"D", "E", "H"}, ("CA",)), "align whole complex CA -> whole complex CA")
rmsd_after(d1, d2, ({"H"}, BB), ({"H"}, BB), "align binder only -> binder backbone")
rmsd_after(d1, d2, ({"D", "E"}, BB), ({"D", "E"}, BB), "align target BB -> target BB (control)")
