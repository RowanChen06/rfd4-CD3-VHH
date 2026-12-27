p = r"D:\OO\H200\CD3-VHH\4_expend_generate\scale\P12\ADI-98218\batch02_seed46\inference_samples\CD3__ADI-98218__P12_rep151\CD3__ADI-98218__P12_rep151_generated.cif"
lines = open(p, encoding="utf-8", errors="replace").read().splitlines()
hdr = [l.strip() for l in lines if l.startswith("_atom_site.")]
for i, h in enumerate(hdr):
    print(i, h)
