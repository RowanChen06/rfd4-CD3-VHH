p = r"D:\OO\H200\CD3-VHH\4_expend_generate\scale\P12\ADI-98218\batch02_seed46\inference_samples\CD3__ADI-98218__P12_rep151\CD3__ADI-98218__P12_rep151_generated.cif"
lines = open(p, encoding="utf-8", errors="replace").read().splitlines()
print("total lines", len(lines))
atom = [i for i, l in enumerate(lines) if l.startswith("ATOM")]
print("ATOM lines", len(atom), atom[:2])
i = atom[0]
print(repr(lines[i]))
print("nfields", len(lines[i].split()))
hdr = [j for j, l in enumerate(lines[:i]) if l.startswith("_atom_site.")]
print("hdr count", len(hdr), "first", hdr[0], "last", hdr[-1])
print(repr(lines[hdr[0]]), repr(lines[hdr[-1]]))
