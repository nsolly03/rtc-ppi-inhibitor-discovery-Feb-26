#!/usr/bin/env python3
"""
RTC Interface Analysis Pipeline
Targets: NSP8-NSP7, NSP10-NSP14, NSP12-NSP7, NSP12-NSP9, NSP12-NSP13
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import json
from pathlib import Path

# ─── PATHS ────────────────────────────────────────────────────────────────────
PROJECT  = Path.home() / "projects/coronavirus-rtc-discovery"
AF3_DIR  = PROJECT / "01-target-identification/results/structures/alphafold3"
OUT_DIR  = PROJECT / "01-target-identification/results/interface_analysis_v2"
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = ["NSP8_NSP7","NSP10_NSP14","NSP12_NSP7","NSP12_NSP9","NSP12_NSP13"]

# ─── RESIDUE PROPERTIES ───────────────────────────────────────────────────────
HYDROPHOBIC = {"ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO"}
CHARGED_POS = {"LYS","ARG","HIS"}
CHARGED_NEG = {"ASP","GLU"}
POLAR       = {"SER","THR","ASN","GLN","CYS","TYR"}
AROMATIC    = {"PHE","TYR","TRP","HIS"}

PROP_COLOR = {
    "CHARGED_POS":"#E63946","CHARGED_NEG":"#457B9D",
    "AROMATIC":"#7209B7","HYDROPHOBIC":"#F4A261",
    "POLAR":"#2A9D8F","OTHER":"#ADB5BD",
}
HOTSPOT_WEIGHT = {
    "CHARGED_POS":3.0,"CHARGED_NEG":3.0,"AROMATIC":2.5,
    "HYDROPHOBIC":2.0,"POLAR":1.5,"OTHER":1.0,
}

# ─── MUTATION MAPS ────────────────────────────────────────────────────────────
MUT_CONSERVATIVE      = {"ARG":"LYS","LYS":"ARG","ASP":"GLU","GLU":"ASP","PHE":"TYR","TYR":"PHE","SER":"THR","THR":"SER","VAL":"ILE","ILE":"LEU","LEU":"VAL","ASN":"GLN","GLN":"ASN"}
MUT_DISRUPTIVE        = {"ARG":"ALA","LYS":"ALA","ASP":"ALA","GLU":"ALA","PHE":"ALA","TYR":"ALA","TRP":"ALA","HIS":"ALA"}
MUT_CHARGED_NEUTRAL   = {"ARG":"GLN","LYS":"GLN","ASP":"ASN","GLU":"ASN","HIS":"ASN"}
MUT_HYDROPHOBIC_POLAR = {"ALA":"SER","VAL":"THR","LEU":"SER","ILE":"THR","MET":"SER","PHE":"TYR","TRP":"SER"}

# ─── CIF PARSER ───────────────────────────────────────────────────────────────
def parse_cif(cif_path):
    atoms, headers, in_block = [], [], False
    with open(cif_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("_atom_site."):
                headers.append(line.split(".")[1]); in_block = True
            elif in_block and (line.startswith("ATOM") or line.startswith("HETATM")):
                parts = line.split()
                if len(parts) >= len(headers):
                    rec = dict(zip(headers, parts))
                    try:
                        atoms.append({
                            "atom":    rec.get("label_atom_id", rec.get("auth_atom_id","")),
                            "resname": rec.get("label_comp_id", rec.get("auth_comp_id","")),
                            "chain":   rec.get("label_asym_id", rec.get("auth_asym_id","")),
                            "resseq":  int(rec.get("label_seq_id", rec.get("auth_seq_id",0))),
                            "x": float(rec.get("Cartn_x",0)),
                            "y": float(rec.get("Cartn_y",0)),
                            "z": float(rec.get("Cartn_z",0)),
                            "plddt": float(rec.get("B_iso_or_equiv",0)),
                        })
                    except: pass
            elif in_block and line.startswith("#"):
                in_block = False
    return pd.DataFrame(atoms)

# ─── HELPERS ──────────────────────────────────────────────────────────────────
def classify(res):
    if res in CHARGED_POS: return "CHARGED_POS"
    if res in CHARGED_NEG: return "CHARGED_NEG"
    if res in AROMATIC:    return "AROMATIC"
    if res in HYDROPHOBIC: return "HYDROPHOBIC"
    if res in POLAR:       return "POLAR"
    return "OTHER"

def get_interface(df, chain_a, chain_b, cutoff):
    ca_a = df[(df.chain==chain_a)&(df.atom=="CA")].reset_index(drop=True)
    ca_b = df[(df.chain==chain_b)&(df.atom=="CA")].reset_index(drop=True)
    if ca_a.empty or ca_b.empty: return [], []
    coords_a = ca_a[["x","y","z"]].values
    coords_b = ca_b[["x","y","z"]].values
    iface_a, iface_b = set(), set()
    for _, ra in ca_a.iterrows():
        dists = np.linalg.norm(coords_b - np.array([ra.x,ra.y,ra.z]), axis=1)
        if np.any(dists <= cutoff):
            iface_a.add((int(ra.resseq), ra.resname, float(ra.plddt)))
    for _, rb in ca_b.iterrows():
        dists = np.linalg.norm(coords_a - np.array([rb.x,rb.y,rb.z]), axis=1)
        if np.any(dists <= cutoff):
            iface_b.add((int(rb.resseq), rb.resname, float(rb.plddt)))
    return sorted(iface_a), sorted(iface_b)

def build_hotspots(ra, rb, chain_a, chain_b):
    rows = []
    for resseq, resname, plddt in ra:
        prop = classify(resname)
        rows.append({"chain":chain_a,"resseq":resseq,"resname":resname,"property":prop,"hotspot_score":HOTSPOT_WEIGHT[prop],"plddt":plddt})
    for resseq, resname, plddt in rb:
        prop = classify(resname)
        rows.append({"chain":chain_b,"resseq":resseq,"resname":resname,"property":prop,"hotspot_score":HOTSPOT_WEIGHT[prop],"plddt":plddt})
    return pd.DataFrame(rows).sort_values("hotspot_score",ascending=False).reset_index(drop=True)

def druggability(hotspots, iface_size):
    if hotspots.empty: return 0.0, "LOW"
    size_s = min(4.0, iface_size/10.0)
    hs_s   = min(4.0, len(hotspots[hotspots.hotspot_score>=2.5])/3.0)
    props  = set(hotspots.property.unique())
    comp_s = (1.0 if props&{"CHARGED_POS","CHARGED_NEG"} else 0) + \
             (1.0 if props&{"HYDROPHOBIC","AROMATIC"} else 0)
    total  = round(size_s+hs_s+comp_s, 2)
    return total, ("HIGH" if total>=7 else "MEDIUM" if total>=4 else "LOW")

def simulate_mutations(hotspots):
    rows = []
    for _, r in hotspots.head(15).iterrows():
        aa = r.resname
        for mtype, mmap, base in [
            ("conservative",        MUT_CONSERVATIVE,      0.3),
            ("disruptive",          MUT_DISRUPTIVE,        0.9),
            ("charged_to_neutral",  MUT_CHARGED_NEUTRAL,   0.8),
            ("hydrophobic_to_polar",MUT_HYDROPHOBIC_POLAR, 0.6),
        ]:
            if aa in mmap:
                impact = round(min(1.0, base*(r.hotspot_score/3.0)), 3)
                risk   = "HIGH" if impact>=0.7 else "MEDIUM" if impact>=0.4 else "LOW"
                rows.append({"chain":r.chain,"resseq":r.resseq,"wild_type":aa,"mutant":mmap[aa],
                             "mutation_type":mtype,"impact_score":impact,"resistance_risk":risk,
                             "hotspot_score":r.hotspot_score})
    return pd.DataFrame(rows).sort_values("impact_score",ascending=False).reset_index(drop=True)

# ─── PLOT ─────────────────────────────────────────────────────────────────────
def plot_target(target, hotspots, mutations, iface_counts, drug_score, priority, tgt_dir):
    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    fig.suptitle(f"{target.replace('_','-')}  |  Druggability: {drug_score}/10  ({priority})",
                 fontsize=15, fontweight="bold")

    chains = hotspots.chain.unique().tolist() if not hotspots.empty else ["A","B"]
    chain_a_id = chains[0]
    chain_b_id = chains[-1]

    # A: Hotspot scores by position
    ax = axes[0,0]
    for cid, col in [(chain_a_id,"#E63946"),(chain_b_id,"#457B9D")]:
        sub = hotspots[hotspots.chain==cid].sort_values("resseq")
        if sub.empty: continue
        ax.scatter(sub.resseq, sub.hotspot_score,
                   c=[PROP_COLOR[p] for p in sub.property],
                   s=sub.hotspot_score*60, edgecolors=col, linewidths=1.5, alpha=0.85, zorder=3)
        ax.plot(sub.resseq, sub.hotspot_score, color=col, alpha=0.25, lw=1, label=f"Chain {cid}")
    ax.axhline(2.5, color="red", ls="--", lw=1.5, alpha=0.6, label="Hotspot threshold")
    ax.set_xlabel("Residue position"); ax.set_ylabel("Hotspot score")
    ax.set_title("A) Hotspot scores by position"); ax.legend(fontsize=8)
    patches = [plt.matplotlib.patches.Patch(color=v, label=k.replace("_"," ").title()) for k,v in PROP_COLOR.items()]
    ax.legend(handles=patches, fontsize=7, loc="upper right")

    # B: Interface size at cutoffs
    ax = axes[0,1]
    labels = [f"{c}Å" for c in [5.0,6.0,8.0]]
    values = [iface_counts.get(c,0) for c in [5.0,6.0,8.0]]
    bars = ax.bar(labels, values, color=["#3A86FF","#8338EC","#FF006E"], alpha=0.85, edgecolor="white", width=0.5)
    for b,v in zip(bars,values):
        ax.text(b.get_x()+b.get_width()/2, v+0.3, str(v), ha="center", fontsize=12, fontweight="bold")
    ax.set_ylabel("Interface residues"); ax.set_title("B) Interface size by cutoff")

    # C: Composition pie
    ax = axes[0,2]
    prop_counts = hotspots.property.value_counts()
    ax.pie(prop_counts.values,
           labels=[p.replace("_"," ").title() for p in prop_counts.index],
           colors=[PROP_COLOR.get(p,"#ADB5BD") for p in prop_counts.index],
           autopct="%1.0f%%", startangle=90,
           wedgeprops=dict(linewidth=1.5, edgecolor="white"))
    ax.set_title(f"C) Residue composition (n={len(hotspots)})")

    # D: Top 15 hotspots ranked
    ax = axes[1,0]
    top15 = hotspots.head(15)
    labels_hs = [f"{r.chain}:{r.resname}{r.resseq}" for _,r in top15.iterrows()]
    ax.barh(range(len(top15)), top15.hotspot_score.values,
            color=[PROP_COLOR[p] for p in top15.property], edgecolor="white", height=0.7)
    ax.set_yticks(range(len(top15))); ax.set_yticklabels(labels_hs, fontsize=8)
    ax.axvline(2.5, color="red", ls="--", alpha=0.5)
    ax.set_xlabel("Hotspot score"); ax.set_title("D) Top 15 hotspots ranked"); ax.invert_yaxis()

    # E: Mutation impact
    ax = axes[1,1]
    if not mutations.empty:
        mut_colors = {"conservative":"#2A9D8F","disruptive":"#E63946",
                      "charged_to_neutral":"#457B9D","hydrophobic_to_polar":"#F4A261"}
        for mtype, col in mut_colors.items():
            sub = mutations[mutations.mutation_type==mtype].impact_score
            if not sub.empty:
                ax.hist(sub, bins=8, alpha=0.65, color=col,
                        label=mtype.replace("_"," ").title(), edgecolor="white")
        ax.axvline(0.7, color="red", ls="--", lw=2, alpha=0.7, label="High risk")
        ax.set_xlabel("Impact score"); ax.set_ylabel("Count")
        ax.set_title("E) Mutation impact distribution"); ax.legend(fontsize=7)

    # F: pLDDT
    ax = axes[1,2]
    if "plddt" in hotspots.columns and hotspots.plddt.sum()>0:
        for cid, col in [(chain_a_id,"#E63946"),(chain_b_id,"#457B9D")]:
            sub = hotspots[hotspots.chain==cid].plddt
            if not sub.empty:
                ax.hist(sub, bins=15, alpha=0.6, color=col, label=f"Chain {cid}", edgecolor="white")
        ax.axvline(70, color="green", ls="--", lw=1.5, label="pLDDT>70")
        ax.axvline(90, color="orange", ls="--", lw=1.5, label="pLDDT>90")
        ax.set_xlabel("pLDDT"); ax.set_ylabel("Count")
        ax.set_title("F) AlphaFold3 confidence at interface"); ax.legend(fontsize=8)

    plt.tight_layout()
    fig.savefig(tgt_dir / f"{target}_analysis.png", dpi=150, bbox_inches="tight")
    plt.close()
    print(f"    → Plot saved")

# ─── REPORT ───────────────────────────────────────────────────────────────────
def write_report(target, hotspots, mutations, iface_counts, drug_score, priority, tgt_dir):
    lines = [f"# {target.replace('_','-')} Interface Analysis",
             f"**Druggability:** {drug_score}/10  |  **Priority:** {priority}","",
             "## Interface Size","|Cutoff|Residues|","|------|--------|"]
    for c,n in iface_counts.items(): lines.append(f"|{c}Å|{n}|")
    lines += ["","## Top 10 Hotspots","|Chain|ResSeq|Residue|Property|Score|","|-----|------|-------|--------|-----|"]
    for _,r in hotspots.head(10).iterrows():
        lines.append(f"|{r.chain}|{r.resseq}|{r.resname}|{r.property}|{r.hotspot_score}|")
    lines += ["","## High-Risk Mutations","|Chain|Mutation|Type|Impact|Risk|","|-----|--------|----|----- |----|"]
    high = mutations[mutations.resistance_risk=="HIGH"] if not mutations.empty else pd.DataFrame()
    for _,r in high.head(10).iterrows():
        lines.append(f"|{r.chain}|{r.wild_type}{r.resseq}{r.mutant}|{r.mutation_type}|{r.impact_score}|{r.resistance_risk}|")
    (tgt_dir / f"{target}_report.md").write_text("\n".join(lines))

# ─── MAIN ─────────────────────────────────────────────────────────────────────
def main():
    print("\n" + "="*60)
    print("  RTC INTERFACE ANALYSIS PIPELINE")
    print("="*60)
    all_summaries = []

    for target in TARGETS:
        print(f"\n[{target}]")
        cif = AF3_DIR / target / f"{target}_best_model.cif"
        if not cif.exists():
            print(f"  ✗ Not found: {cif}"); continue

        tgt_dir = OUT_DIR / target
        tgt_dir.mkdir(exist_ok=True)

        print(f"  → Parsing...")
        df = parse_cif(cif)
        if df.empty:
            print(f"  ✗ Parse failed"); continue

        chains = df.chain.unique().tolist()
        print(f"  → Chains: {chains}  |  Atoms: {len(df):,}")
        chain_a, chain_b = chains[0], chains[1] if len(chains)>1 else chains[0]

        iface_counts = {}
        for cutoff in [5.0, 6.0, 8.0]:
            ra, rb = get_interface(df, chain_a, chain_b, cutoff)
            iface_counts[cutoff] = len(ra)+len(rb)
            print(f"  → {cutoff}Å: {len(ra)}+{len(rb)} = {iface_counts[cutoff]}")

        ra5, rb5   = get_interface(df, chain_a, chain_b, 6.0)
        hotspots   = build_hotspots(ra5, rb5, chain_a, chain_b)
        drug_score, priority = druggability(hotspots, iface_counts[5.0])
        mutations  = simulate_mutations(hotspots)

        print(f"  → Druggability: {drug_score}/10 ({priority})")
        n_high = len(mutations[mutations.resistance_risk=="HIGH"]) if not mutations.empty else 0
        print(f"  → Hotspots: {len(hotspots)}  |  High-risk mutations: {n_high}")

        hotspots.to_csv(tgt_dir/"hotspots.csv", index=False)
        mutations.to_csv(tgt_dir/"mutations.csv", index=False)
        plot_target(target, hotspots, mutations, iface_counts, drug_score, priority, tgt_dir)
        write_report(target, hotspots, mutations, iface_counts, drug_score, priority, tgt_dir)

        all_summaries.append({
            "target":target, "chain_a":chain_a, "chain_b":chain_b,
            "interface_5A":iface_counts[5.0], "interface_6A":iface_counts[6.0],
            "interface_8A":iface_counts[8.0], "druggability_score":drug_score,
            "priority":priority,
            "n_hotspots":len(hotspots[hotspots.hotspot_score>=2.5]),
            "high_risk_mutations":n_high,
        })

    if all_summaries:
        df_sum = pd.DataFrame(all_summaries).sort_values("druggability_score",ascending=False)
        df_sum.to_csv(OUT_DIR/"master_summary.csv", index=False)
        print("\n" + "="*60)
        print("  RANKINGS")
        print("="*60)
        for _,r in df_sum.iterrows():
            print(f"  {r.priority:6s} | {r.target:15s} | {r.druggability_score}/10 | {r.interface_5A} res @ 5Å")
        print(f"\n  Output: {OUT_DIR}")

if __name__ == "__main__":
    main()
