#!/usr/bin/env python3
"""
Conservation Analysis Pipeline
Fetches coronavirus NSP sequences from NCBI, aligns them,
calculates per-position conservation, maps to hotspot residues.
"""

import time
import numpy as np
import pandas as pd
from pathlib import Path
from collections import Counter
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner

# ─── CONFIG ───────────────────────────────────────────────────────────────────
Entrez.email = "nseku@example.com"  # change to your email

PROJECT  = Path.home() / "projects/coronavirus-rtc-discovery"
CONS_DIR = PROJECT / "01-target-identification/results/conservation"
SEQ_DIR  = CONS_DIR / "sequences"
ALN_DIR  = CONS_DIR / "alignments"
OUT_DIR  = CONS_DIR / "scores"

for d in [SEQ_DIR, ALN_DIR, OUT_DIR]:
    d.mkdir(parents=True, exist_ok=True)

IFACE_DIR = PROJECT / "01-target-identification/results/interface_analysis_v2"

# ─── NCBI ACCESSIONS ──────────────────────────────────────────────────────────
# One accession per NSP per coronavirus species
# Format: (species_label, accession)
ACCESSIONS = {
    "NSP10": [
        ("SARS-CoV-2",      "YP_009724397.1"),
        ("SARS-CoV-1",      "NP_828857.1"),
        ("MERS-CoV",        "YP_009047218.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555242.1"),
        ("HKU1",            "YP_459941.1"),
        ("229E",            "NP_073554.1"),
        ("NL63",            "YP_003771.1"),
    ],
    "NSP14": [
        ("SARS-CoV-2",      "YP_009724400.1"),
        ("SARS-CoV-1",      "NP_828860.1"),
        ("MERS-CoV",        "YP_009047221.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555245.1"),
        ("HKU1",            "YP_459944.1"),
        ("229E",            "NP_073557.1"),
        ("NL63",            "YP_003774.1"),
    ],
    "NSP12": [
        ("SARS-CoV-2",      "YP_009725307.2"),
        ("SARS-CoV-1",      "NP_828858.1"),
        ("MERS-CoV",        "YP_009047219.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555243.1"),
        ("HKU1",            "YP_459942.1"),
        ("229E",            "NP_073555.1"),
        ("NL63",            "YP_003772.1"),
    ],
    "NSP7": [
        ("SARS-CoV-2",      "YP_009724394.1"),
        ("SARS-CoV-1",      "NP_828854.1"),
        ("MERS-CoV",        "YP_009047215.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555239.1"),
        ("HKU1",            "YP_459938.1"),
        ("229E",            "NP_073551.1"),
        ("NL63",            "YP_003768.1"),
    ],
    "NSP8": [
        ("SARS-CoV-2",      "YP_009724395.1"),
        ("SARS-CoV-1",      "NP_828855.1"),
        ("MERS-CoV",        "YP_009047216.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555240.1"),
        ("HKU1",            "YP_459939.1"),
        ("229E",            "NP_073552.1"),
        ("NL63",            "YP_003769.1"),
    ],
    "NSP9": [
        ("SARS-CoV-2",      "YP_009724396.1"),
        ("SARS-CoV-1",      "NP_828856.1"),
        ("MERS-CoV",        "YP_009047217.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555241.1"),
        ("HKU1",            "YP_459940.1"),
        ("229E",            "NP_073553.1"),
        ("NL63",            "YP_003770.1"),
    ],
    "NSP13": [
        ("SARS-CoV-2",      "YP_009724399.1"),
        ("SARS-CoV-1",      "NP_828859.1"),
        ("MERS-CoV",        "YP_009047220.1"),
        ("BatCoV-RaTG13",   "QHR63300.2"),
        ("OC43",            "YP_009555244.1"),
        ("HKU1",            "YP_459943.1"),
        ("229E",            "NP_073556.1"),
        ("NL63",            "YP_003773.1"),
    ],
}

# ─── FETCH SEQUENCES ──────────────────────────────────────────────────────────
def fetch_sequence(accession, retries=3):
    for attempt in range(retries):
        try:
            handle = Entrez.efetch(
                db="protein", id=accession,
                rettype="fasta", retmode="text"
            )
            record = SeqIO.read(handle, "fasta")
            handle.close()
            return str(record.seq)
        except Exception as e:
            print(f"    Retry {attempt+1}/{retries} for {accession}: {e}")
            time.sleep(2 ** attempt)
    return None

def fetch_all_sequences(nsp):
    fasta_path = SEQ_DIR / f"{nsp}_sequences.fasta"
    if fasta_path.exists():
        print(f"  [CACHED] {nsp} sequences")
        seqs = {}
        for rec in SeqIO.parse(fasta_path, "fasta"):
            seqs[rec.id] = str(rec.seq)
        return seqs

    print(f"  Fetching {nsp} sequences from NCBI...")
    seqs = {}
    entries = ACCESSIONS.get(nsp, [])

    with open(fasta_path, "w") as f:
        for species, acc in entries:
            print(f"    {species} ({acc})...")
            seq = fetch_sequence(acc)
            if seq:
                seqs[species] = seq
                f.write(f">{species}\n{seq}\n\n")
                print(f"    ✓ {len(seq)} aa")
            else:
                print(f"    ✗ Failed")
            time.sleep(0.4)   # NCBI rate limit

    print(f"  → {len(seqs)} sequences saved: {fasta_path.name}")
    return seqs

# ─── PAIRWISE ALIGNMENT ───────────────────────────────────────────────────────
def align_to_reference(seqs, nsp):
    """Align all sequences to SARS-CoV-2 reference using pairwise alignment."""
    aln_path = ALN_DIR / f"{nsp}_aligned.fasta"

    if aln_path.exists():
        print(f"  [CACHED] {nsp} alignment")
        aligned = {}
        for rec in SeqIO.parse(aln_path, "fasta"):
            aligned[rec.id] = str(rec.seq)
        return aligned

    if "SARS-CoV-2" not in seqs:
        print(f"  ✗ No SARS-CoV-2 reference for {nsp}")
        return {}

    ref = seqs["SARS-CoV-2"]
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    aligned = {"SARS-CoV-2": ref}

    for species, seq in seqs.items():
        if species == "SARS-CoV-2":
            continue
        try:
            alignments = aligner.align(ref, seq)
            best = next(iter(alignments))
            # Extract aligned query sequence
            aligned_seq = ""
            ref_idx = 0
            for r, q in zip(best.aligned[0], best.aligned[1]):
                # Gap in reference before this block
                while ref_idx < r[0]:
                    aligned_seq += "-"
                    ref_idx += 1
                # Aligned block
                q_pos = q[0]
                for i in range(r[1] - r[0]):
                    aligned_seq += seq[q_pos + i]
                    ref_idx += 1
            # Pad to reference length
            while len(aligned_seq) < len(ref):
                aligned_seq += "-"
            aligned[species] = aligned_seq[:len(ref)]
        except Exception as e:
            print(f"    Alignment failed for {species}: {e}")
            aligned[species] = seq[:len(ref)].ljust(len(ref), "-")

    # Save alignment
    with open(aln_path, "w") as f:
        for species, seq in aligned.items():
            f.write(f">{species}\n{seq}\n\n")

    print(f"  → Alignment saved: {aln_path.name}")
    return aligned

# ─── CONSERVATION SCORING ─────────────────────────────────────────────────────
def calculate_conservation(aligned_seqs, nsp):
    """Shannon entropy conservation per position."""
    if not aligned_seqs:
        return pd.DataFrame()

    ref = aligned_seqs.get("SARS-CoV-2", "")
    if not ref:
        return pd.DataFrame()

    all_seqs   = list(aligned_seqs.values())
    n_seqs     = len(all_seqs)
    aln_len    = len(ref)
    rows       = []
    ref_pos    = 0

    for col in range(aln_len):
        ref_aa = ref[col]
        if ref_aa == "-":
            continue
        ref_pos += 1

        col_aas = [s[col] for s in all_seqs if col < len(s)]
        non_gap = [aa for aa in col_aas if aa not in ("-","X","*")]

        if not non_gap:
            continue

        counts  = Counter(non_gap)
        total   = len(non_gap)
        # Shannon entropy
        entropy = -sum((c/total)*np.log2(c/total) for c in counts.values())
        max_ent = np.log2(min(20, total)) if total > 1 else 1
        conservation = round(1.0 - (entropy/max_ent if max_ent>0 else 0), 4)

        most_common_aa, most_common_count = counts.most_common(1)[0]
        gap_frac = round(1 - total/n_seqs, 4)

        rows.append({
            "nsp":              nsp,
            "ref_position":     ref_pos,
            "ref_aa":           ref_aa,
            "conservation":     conservation,
            "gap_fraction":     gap_frac,
            "most_common_aa":   most_common_aa,
            "frequency":        round(most_common_count/total, 4),
            "n_sequences":      total,
            "aa_distribution":  dict(counts),
        })

    df = pd.DataFrame(rows)
    out_path = OUT_DIR / f"{nsp}_conservation.csv"
    df[["nsp","ref_position","ref_aa","conservation","gap_fraction",
        "most_common_aa","frequency","n_sequences"]].to_csv(out_path, index=False)
    print(f"  → Conservation scores: {out_path.name} ({len(df)} positions)")
    return df

# ─── MAP TO HOTSPOTS ──────────────────────────────────────────────────────────
def map_to_hotspots(target, nsp_a, nsp_b, cons_dict):
    """Merge conservation scores onto hotspot residues."""
    hs_file = IFACE_DIR / target / "hotspots_8A.csv"
    if not hs_file.exists():
        print(f"  ✗ No hotspot file for {target}")
        return None

    hs = pd.read_csv(hs_file)
    hs = hs[hs.hotspot_score >= 2.5].copy()

    rows = []
    for _, r in hs.iterrows():
        nsp = nsp_a if r.chain == "A" else nsp_b
        cons_df = cons_dict.get(nsp, pd.DataFrame())

        if cons_df.empty:
            cons_score = None
            ref_aa     = None
            freq       = None
        else:
            match = cons_df[cons_df.ref_position == r.resseq]
            if match.empty:
                cons_score = None
                ref_aa     = None
                freq       = None
            else:
                cons_score = float(match.conservation.values[0])
                ref_aa     = match.ref_aa.values[0]
                freq       = float(match.frequency.values[0])

        rows.append({
            "target":         target,
            "chain":          r.chain,
            "nsp":            nsp,
            "resseq":         int(r.resseq),
            "resname":        r.resname,
            "property":       r.property,
            "hotspot_score":  r.hotspot_score,
            "plddt":          r.plddt,
            "conservation":   cons_score,
            "ref_aa":         ref_aa,
            "frequency":      freq,
            "priority_score": round(r.hotspot_score * (cons_score if cons_score else 0.5), 4),
        })

    df = pd.DataFrame(rows).sort_values("priority_score", ascending=False)
    out_path = IFACE_DIR / target / "hotspots_conserved.csv"
    df.to_csv(out_path, index=False)
    return df

# ─── PRINT RESULTS ────────────────────────────────────────────────────────────
def print_conserved_hotspots(target, df):
    if df is None or df.empty:
        return
    print(f"\n{'='*70}")
    print(f"  {target.replace('_','-')} — CONSERVED HOTSPOTS (8Å, score≥2.5)")
    print(f"{'='*70}")
    print(f"  {'NSP':<7} {'Res':>5} {'AA':>4} {'Prop':<14} {'HS':>4} {'Cons':>6} {'Freq':>6} {'Priority':>8} {'Flag'}")
    print(f"  {'─'*7} {'─'*5} {'─'*4} {'─'*14} {'─'*4} {'─'*6} {'─'*6} {'─'*8} {'─'*10}")
    for _, r in df.iterrows():
        cons  = r.conservation if r.conservation is not None else 0.0
        freq  = r.frequency    if r.frequency    is not None else 0.0
        flag  = ""
        if cons >= 0.9:   flag = "★ FULLY CONSERVED"
        elif cons >= 0.7: flag = "◆ HIGHLY CONSERVED"
        elif cons >= 0.5: flag = "◇ MODERATELY CONSERVED"
        else:             flag = "✗ VARIABLE"
        print(f"  {r.nsp:<7} {int(r.resseq):>5} {r.resname:>4} {r.property:<14} "
              f"{r.hotspot_score:>4.1f} {cons:>6.3f} {freq:>6.3f} {r.priority_score:>8.3f} {flag}")

# ─── MAIN ─────────────────────────────────────────────────────────────────────
def main():
    print("\n" + "="*70)
    print("  CONSERVATION ANALYSIS PIPELINE")
    print("="*70)

    TARGET_NSP = {
        "NSP8_NSP7":   ("NSP8",  "NSP7"),
        "NSP10_NSP14": ("NSP10", "NSP14"),
        "NSP12_NSP7":  ("NSP12", "NSP7"),
        "NSP12_NSP9":  ("NSP12", "NSP9"),
        "NSP12_NSP13": ("NSP12", "NSP13"),
    }

    # All unique NSPs needed
    all_nsps = ["NSP7","NSP8","NSP9","NSP10","NSP12","NSP13","NSP14"]

    cons_dict = {}

    for nsp in all_nsps:
        print(f"\n[{nsp}]")
        seqs    = fetch_all_sequences(nsp)
        aligned = align_to_reference(seqs, nsp)
        cons    = calculate_conservation(aligned, nsp)
        cons_dict[nsp] = cons

    # Map conservation to hotspots for all targets
    print("\n" + "="*70)
    print("  MAPPING CONSERVATION TO HOTSPOT RESIDUES")
    print("="*70)

    all_conserved = []
    for target, (nsp_a, nsp_b) in TARGET_NSP.items():
        print(f"\n  {target}...")
        df = map_to_hotspots(target, nsp_a, nsp_b, cons_dict)
        if df is not None:
            all_conserved.append(df)
            print_conserved_hotspots(target, df)

    # Master conserved hotspot table
    if all_conserved:
        master = pd.concat(all_conserved, ignore_index=True)
        master_path = IFACE_DIR / "master_conserved_hotspots.csv"
        master.to_csv(master_path, index=False)

        print(f"\n{'='*70}")
        print(f"  TOP DRUG TARGETS — HIGH HOTSPOT SCORE + HIGH CONSERVATION")
        print(f"{'='*70}")
        top = master[
            (master.hotspot_score >= 2.5) &
            (master.conservation >= 0.7)
        ].sort_values("priority_score", ascending=False).head(20)

        print(f"\n  {'Target':<15} {'NSP':<7} {'Res':>5} {'AA':>4} {'HS':>4} {'Cons':>6} {'Priority':>8}")
        print(f"  {'─'*15} {'─'*7} {'─'*5} {'─'*4} {'─'*4} {'─'*6} {'─'*8}")
        for _, r in top.iterrows():
            print(f"  {r.target:<15} {r.nsp:<7} {int(r.resseq):>5} {r.resname:>4} "
                  f"{r.hotspot_score:>4.1f} {r.conservation:>6.3f} {r.priority_score:>8.3f}")

        print(f"\n  Master table saved: {master_path}")

if __name__ == "__main__":
    main()
