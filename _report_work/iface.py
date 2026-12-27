import sys, json, collections, math

CDR1 = range(25, 33); CDR2 = range(50, 60); CDR3 = range(95, 107)

def parse(path):
    atoms = []
    in_site = False
    cols = None
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("_atom_site."):
            in_site = True
            name = line.strip().split(".")[1]
            if cols is None:
                cols = []
            cols.append(name)
            continue
        if in_site:
            if line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                break
            parts = line.rstrip("\n").split()
            d = dict(zip(cols, parts))
            try:
                atoms.append((d["label_asym_id"], d["label_seq_id"], d["label_comp_id"],
                              d["label_atom_id"], float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"])))
            except Exception:
                pass
    return atoms

def contacts(atoms, chain_b="H", r=4.0):
    a = [x for x in atoms if x[0] != chain_b]
    b = [x for x in atoms if x[0] == chain_b]
    # grid
    cell = r
    grid = collections.defaultdict(list)
    for x in a:
        grid[(int(x[4]//cell), int(x[5]//cell), int(x[6]//cell))].append(x)
    pairs = collections.Counter()
    for y in b:
        cx, cy, cz = int(y[4]//cell), int(y[5]//cell), int(y[6]//cell)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for x in grid.get((cx+dx, cy+dy, cz+dz), ()):
                        if (x[4]-y[4])**2 + (x[5]-y[5])**2 + (x[6]-y[6])**2 <= r*r:
                            pairs[(x[0], int(x[1]), x[2], y[0], int(y[1]), y[2])] += 1
    return pairs

if __name__ == "__main__":
    p = sys.argv[1]
    at = parse(p)
    print(p.split("\\")[-1], "atoms", len(at), "chains", collections.Counter(x[0] for x in at))
    pr = contacts(at)
    e = collections.Counter(); d = collections.Counter(); cdr = collections.Counter()
    for (ca, ra, rn, cb, rb, rbn) in pr:
        if ca == "E": e[ra] += 1
        if ca == "D": d[ra] += 1
        if rb in CDR1: cdr["CDR1"] += 1
        elif rb in CDR2: cdr["CDR2"] += 1
        elif rb in CDR3: cdr["CDR3"] += 1
        else: cdr["FR"] += 1
    print("E contact residues", sorted(e.items()))
    print("D contact residues", sorted(d.items()))
    print("binder side", dict(cdr))
