import sys, os, math
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from iface import parse  # noqa

BASE = r"D:\OO\H200\CD3-VHH"
DES = BASE + r"\4_expend_generate\scale\P12\ADI-98218\batch02_seed46\inference_samples\CD3__ADI-98218__P12_rep151\CD3__ADI-98218__P12_rep151_generated.cif"
REF = BASE + r"\5_evaluation_aggregation\evaluation\P12\ADI-98218\evaluation_samples\CD3__ADI-98218__P12_rep151_generated_758b24b5\CD3__ADI-98218__P12_rep151_generated_758b24b5_af3_ppi_refolded.cif"
APO = BASE + r"\5_evaluation_aggregation\evaluation\P12\ADI-98218\evaluation_samples\CD3__ADI-98218__P12_rep151_generated_758b24b5\CD3__ADI-98218__P12_rep151_generated_758b24b5_apo_af3_apo_refolded.cif"
BB = ("N", "CA", "C", "O")


def load(p):
    return {(a[0], int(a[1]), a[3]): np.array([a[4], a[5], a[6]]) for a in parse(p)}


def sup(P, Q):
    cp, cq = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - cp).T @ (Q - cq))
    d = 1.0 if np.linalg.det(Vt.T @ U.T) > 0 else -1.0
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, cq - R @ cp


def apply_rmsd(A, B, koa, kob, kma, kmb):
    R, t = sup(np.array([A[k] for k in koa]), np.array([B[k] for k in kob]))
    P = np.array([A[k] for k in kma]); Q = np.array([B[k] for k in kmb])
    return float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(1).mean())), len(kma)


D, Rr, A = load(DES), load(REF), load(APO)
common = [k for k in D if k in Rr]
tgt = ("D", "E")


def sel(d, chains, atoms):
    return [k for k in d if k[0] in chains and (atoms is None or k[2] in atoms)]


def run(label, koa, kob, kma, kmb):
    v, n = apply_rmsd(D, Rr, koa, kob, kma, kmb)
    print(f"{label:52s} {v:8.4f}   measure n={n}")


hc = sel(D, ("H",), ("CA",)); hbb = sel(D, ("H",), BB); hall = sel(D, ("H",), None)
tc = sel(D, tgt, ("CA",)); tbb = sel(D, tgt, BB); tall = sel(D, tgt, None)
run("A target CA(188) -> binder CA(118)", tc, tc, hc, hc)
run("B target backbone(752) -> binder backbone(472)", tbb, tbb, hbb, hbb)
run("C target backbone(752) -> binder CA(118)", tbb, tbb, hc, hc)
run("D target all-heavy(1488) -> binder all-heavy(881)", tall, tall, hall, hall)
run("E target CA(188) -> binder all-heavy(881)", tc, tc, hall, hall)
run("F whole backbone -> whole backbone", sel(D, ("D", "E", "H"), BB), sel(D, ("D", "E", "H"), BB),
    sel(D, ("D", "E", "H"), BB), sel(D, ("D", "E", "H"), BB))
run("G binder backbone only (self) -> binder backbone", hbb, hbb, hbb, hbb)

print("apo chains:", sorted({k[0] for k in A}), "apo atoms:", len(A))
ak = [k for k in hc if k in A]
v, n = apply_rmsd(A, D, ak, ak, ak, ak)
print(f"apo-holo binder CA (apo vs design)                  {v:8.4f}   n={n}")
akb = [k for k in hbb if k in A]
v, n = apply_rmsd(A, D, akb, akb, akb, akb)
print(f"apo-holo binder backbone (apo vs design)            {v:8.4f}   n={n}")
