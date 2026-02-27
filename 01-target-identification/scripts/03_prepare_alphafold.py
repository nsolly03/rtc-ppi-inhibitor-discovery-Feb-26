#!/usr/bin/env python3
"""
Step 1.3: Prepare AlphaFold inputs for 5 PPI targets
"""

from pathlib import Path
from Bio import SeqIO

data_dir = Path("01-target-identification/data")
results_dir = Path("01-target-identification/results")
af_dir = results_dir / "alphafold_inputs"
af_dir.mkdir(parents=True, exist_ok=True)

PPI_TARGETS = [
    ('NSP7', 'NSP12', 'NSP7-NSP12_RdRp_cofactor'),
    ('NSP9', 'NSP12', 'NSP9-NSP12_RNA_binding'),
    ('NSP8', 'NSP7', 'NSP8-NSP7_heterodimer'),
    ('NSP12', 'NSP13', 'NSP12-NSP13_replication_helicase'),
    ('NSP10', 'NSP14', 'NSP10-NSP14_exonuclease_cofactor')
]

def create_input(nsp1, nsp2, description):
    seq1 = str(SeqIO.read(data_dir / f"{nsp1}.fasta", 'fasta').seq)
    seq2 = str(SeqIO.read(data_dir / f"{nsp2}.fasta", 'fasta').seq)
    
    fasta_content = f">{nsp1}_{nsp2}_{description}\n{seq1}:{seq2}\n"
    
    output_file = af_dir / f"{nsp1}_{nsp2}.fasta"
    with open(output_file, 'w') as f:
        f.write(fasta_content)
    
    total_len = len(seq1) + len(seq2)
    print(f"✓ {nsp1}-{nsp2}: {total_len} aa ({description})")
    
    return {'target': f"{nsp1}-{nsp2}", 'file': str(output_file), 'total': total_len}

def main():
    print("Preparing AlphaFold-Multimer Inputs")
    print("=" * 60)
    
    for nsp1, nsp2, desc in PPI_TARGETS:
        create_input(nsp1, nsp2, desc)
    
    print(f"\nInputs saved to: {af_dir}")
    print("\nTo run AlphaFold locally:")
    print("colabfold_batch results/alphafold_inputs/NSP8_NSP7.fasta results/structures/ --num-models 5")

if __name__ == "__main__":
    main()
