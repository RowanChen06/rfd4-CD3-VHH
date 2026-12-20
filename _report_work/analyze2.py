import csv, statistics as st
W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
def f(r, k):
    try: return float(r[k])
    except Exception: return None
pas = [r for r in rows if f(r, "antibody.pass") == 1]
fail = [r for r in rows if f(r, "antibody.pass") != 1]
def stats(rs, k):
    v = sorted(x for x in (f(r, k) for r in rs) if x is not None)
    if not v: return "n/a"
    return f"n={len(v)} med={st.median(v):.3f} p10={v[int(.1*len(v))]:.3f} p90={v[int(.9*len(v))]:.3f} min={v[0]:.3f} max={v[-1]:.3f}"
for k in ["oracle_ppi.plddt_coi", "oracle_ppi.overall_plddt", "oracle_ppi.ptm_coi",
          "contact_molecular_surface.contact_ms_binder", "hotspot_obedience.hotspot_obedience",
          "interchain_interactions.hbond_atom_pair_count_coi",
          "antibody_contacts.cdr_contact_fraction", "sse_distribution.sheet_fraction_coi",
          "cdr_torsion_naturalness.H3", "design_motif_allatom_rmsd.rmsd",
          "bond_length_metrics.bond_length.frac_unreasonable", "clash_metrics.frac_atoms_clashing_1p5A"]:
    print(k)
    print("  pass:", stats(pas, k))
    print("  fail:", stats(fail, k))
# dock-but-distorted
near = sorted([r for r in rows if (f(r, "oracle_ppi.min_ipae_coi") or 99) <= 2.0], key=lambda r: f(r, "oracle_ppi.min_ipae_coi"))
print("\nipae<=2.0:", len(near))
for r in near:
    ok = f(r, "antibody.pass") == 1
    print(f"  {'PASS' if ok else 'fail'} {r['design_id']} ipae={f(r,'oracle_ppi.min_ipae_coi'):.3f} rmsd={f(r,'refolded_target_aligned_binder_rmsd.rmsd'):.3f} bb={f(r,'refolded_target_backbone_aligned_binder_rmsd.rmsd'):.3f} ppi={r['ppi.pass']} ptm={f(r,'oracle_ppi.ptm_coi')}")
# top by cms among failures
print("\nlargest contact_ms failures:")
for r in sorted(fail, key=lambda r: -(f(r, "contact_molecular_surface.contact_ms_binder") or 0))[:5]:
    print("  ", r["design_id"], round(f(r, "contact_molecular_surface.contact_ms_binder"), 1), "ipae", round(f(r, "oracle_ppi.min_ipae_coi"), 2), "plddt", f(r, "oracle_ppi.plddt_coi"))
# high plddt but failed
hp = [r for r in fail if (f(r, "oracle_ppi.plddt_coi") or 0) > 92]
print("\nfailures with plddt_coi>92:", len(hp), "of", len(fail))
print("min ipae among failures with plddt_coi>90:", min((f(r, "oracle_ppi.min_ipae_coi") for r in hp), default=None))
