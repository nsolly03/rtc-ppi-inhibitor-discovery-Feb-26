#!/usr/bin/env python3
"""
Step 1: Fetch SARS-CoV-2 NSP sequences for RTC target identification
Target NSPs: 7, 8, 9, 10, 12, 13, 14, 16
"""

import requests
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Create directories
data_dir = Path("01-target-identification/data")
data_dir.mkdir(parents=True, exist_ok=True)

# NSP positions in P0DTD1 polyprotein
NSP_INFO = {
    'NSP7': {'start': 3860, 'end': 3942, 'gene': 'nsp7', 'function': 'Cofactor for RdRp'},
    'NSP8': {'start': 3943, 'end': 4140, 'gene': 'nsp8', 'function': 'Primase cofactor'},
    'NSP9': {'start': 4141, 'end': 4253, 'gene': 'nsp9', 'function': 'RNA-binding'},
    'NSP10': {'start': 4254, 'end': 4392, 'gene': 'nsp10', 'function': 'Exonuclease cofactor'},
    'NSP12': {'start': 4393, 'end': 5324, 'gene': 'nsp12', 'function': 'RNA-dependent RNA polymerase'},
    'NSP13': {'start': 5325, 'end': 5925, 'gene': 'nsp13', 'function': 'Helicase'},
    'NSP14': {'start': 5926, 'end': 6452, 'gene': 'nsp14', 'function': 'Exonuclease/NMTase'},
    'NSP16': {'start': 6799, 'end': 7096, 'gene': 'nsp16', 'function': '2-O-MTase'}
}

def fetch_full_sequence(uniprot_id):
    """Fetch full polyprotein sequence"""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    try:
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        lines = response.text.strip().split('\n')
        sequence = ''.join(lines[1:])
        return sequence
    except Exception as e:
        print(f"Error: {e}")
        return None

def main():
    print("Fetching SARS-CoV-2 RTC NSP Sequences")
    print("=" * 60)
    
    full_seq = fetch_full_sequence('P0DTD1')
    if not full_seq:
        print("Failed to fetch polyprotein")
        return
    
    print(f"Full polyprotein: {len(full_seq)} amino acids\n")
    
    sequences = []
    for name, info in NSP_INFO.items():
        start_idx = info['start'] - 1
        end_idx = info['end']
        nsp_seq = full_seq[start_idx:end_idx]
        
        print(f"{name}: {len(nsp_seq)} aa (pos {info['start']}-{info['end']})")
        
        record = SeqRecord(
            Seq(nsp_seq),
            id=name,
            description=f"{info['gene']}|{info['function']}"
        )
        sequences.append(record)
        
        individual_file = data_dir / f"{name}.fasta"
        SeqIO.write(record, individual_file, "fasta")
    
    combined_file = data_dir / "all_rtc_nsps.fasta"
    SeqIO.write(sequences, combined_file, "fasta")
    
    print(f"\nExtracted {len(sequences)} sequences")
    print(f"Saved to: {data_dir}")

if __name__ == "__main__":
    main()
