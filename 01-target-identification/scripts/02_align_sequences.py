#!/usr/bin/env python3
"""
Step 1.2: Align RTC NSP sequences using MAFFT
"""

import subprocess
from pathlib import Path
from Bio import AlignIO
import matplotlib.pyplot as plt
import numpy as np

data_dir = Path("01-target-identification/data")
results_dir = Path("01-target-identification/results")
results_dir.mkdir(parents=True, exist_ok=True)

def run_mafft():
    """Run MAFFT alignment"""
    input_file = data_dir / "all_rtc_nsps.fasta"
    output_file = results_dir / "rtc_nsps_aligned.fasta"
    
    print("Running MAFFT alignment...")
    cmd = ["mafft", "--auto", "--thread", "4", str(input_file)]
    
    try:
        with open(output_file, 'w') as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, text=True)
        
        if result.returncode == 0:
            print(f"✓ Alignment saved: {output_file}")
            return output_file
        else:
            print(f"Error: {result.stderr}")
            return None
    except FileNotFoundError:
        print("Error: MAFFT not found")
        return None

def analyze_alignment(alignment_file):
    """Analyze alignment"""
    alignment = AlignIO.read(alignment_file, "fasta")
    
    print(f"\nAlignment Statistics:")
    print(f"  Sequences: {len(alignment)}")
    print(f"  Length: {alignment.get_alignment_length()}")
    
    # Conservation plot
    conservation = []
    for i in range(alignment.get_alignment_length()):
        column = alignment[:, i]
        residues = [r for r in column if r != '-']
        if residues:
            unique, counts = np.unique(residues, return_counts=True)
            max_freq = np.max(counts) / len(residues)
        else:
            max_freq = 0
        conservation.append(max_freq)
    
    plt.figure(figsize=(12, 4))
    plt.plot(conservation, linewidth=0.8)
    plt.axhline(y=0.8, color='r', linestyle='--', label='High conservation')
    plt.xlabel("Position")
    plt.ylabel("Conservation")
    plt.title("NSP Sequence Conservation")
    plt.legend()
    plt.tight_layout()
    
    plot_file = results_dir / "conservation_plot.png"
    plt.savefig(plot_file, dpi=150)
    print(f"✓ Plot saved: {plot_file}")

def main():
    print("Step 1.2: NSP Sequence Alignment")
    print("=" * 60)
    
    alignment_file = run_mafft()
    if alignment_file:
        analyze_alignment(alignment_file)
        print("\nNext: Structure prediction with AlphaFold")

if __name__ == "__main__":
    main()
