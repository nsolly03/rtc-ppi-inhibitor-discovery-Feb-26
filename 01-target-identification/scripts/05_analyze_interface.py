#!/usr/bin/env python3
"""
Step 1.5: Analyze PPI interfaces from AlphaFold3 structures
Identify interface residues, calculate interface area
"""

import json
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser, PPBuilder, is_aa
from Bio.PDB.DSSP import DSSP
import pandas as pd
import matplotlib.pyplot as plt

# Paths
structures_dir = Path("01-target-identification/results/structures/alphafold3")
results_dir = Path("01-target-identification/results")
results_dir.mkdir(parents=True, exist_ok=True)

# Distance threshold for interface (in Angstroms)
INTERFACE_DISTANCE = 5.0

def calculate_interface_residues(structure, chain_a_id='A', chain_b_id='B'):
    """Find residues at the interface between two chains"""
    interface_residues_a = []
    interface_residues_b = []
    
    chain_a = structure[0][chain_a_id]
    chain_b = structure[0][chain_b_id]
    
    # Get CA atoms for each residue
    residues_a = [res for res in chain_a if is_aa(res) and 'CA' in res]
    residues_b = [res for res in chain_b if is_aa(res) and 'CA' in res]
    
    # Find contacts
    for res_a in residues_a:
        ca_a = res_a['CA']
        for res_b in residues_b:
            ca_b = res_b['CA']
            distance = ca_a - ca_b
            
            if distance <= INTERFACE_DISTANCE:
                interface_residues_a.append({
                    'residue': res_a.resname,
                    'resnum': res_a.id[1],
                    'chain': chain_a_id,
                    'distance': distance
                })
                interface_residues_b.append({
                    'residue': res_b.resname,
                    'resnum': res_b.id[1],
                    'chain': chain_b_id,
                    'distance': distance
                })
                break  # Only count once per residue
    
    return interface_residues_a, interface_residues_b

def analyze_structure(target_folder):
    """Analyze interface for one target"""
    cif_file = structures_dir / target_folder / f"{target_folder}_best_model.cif"
    
    if not cif_file.exists():
        print(f"Warning: {cif_file} not found")
        return None
    
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(target_folder, cif_file)
    
    # Get interface residues
    interface_a, interface_b = calculate_interface_residues(structure)
    
    # Get confidence data
    full_data_file = structures_dir / target_folder / f"{target_folder}_full_data.json"
    plddt_values = []
    if full_data_file.exists():
        with open(full_data_file) as f:
            data = json.load(f)
            plddt_values = data.get('plddt', [])
    
    # Calculate metrics
    interface_size = len(interface_a)
    unique_residues_a = len(set(r['resnum'] for r in interface_a))
    unique_residues_b = len(set(r['resnum'] for r in interface_b))
    
    # Average pLDDT of interface residues
    interface_plddt = 0
    if plddt_values and interface_a:
        # Map residue numbers to pLDDT indices (approximate)
        indices = [r['resnum'] - 1 for r in interface_a if r['resnum'] <= len(plddt_values)]
        if indices:
            interface_plddt = np.mean([plddt_values[i] for i in indices if i < len(plddt_values)])
    
    return {
        'target': target_folder,
        'interface_residues_chain_a': unique_residues_a,
        'interface_residues_chain_b': unique_residues_b,
        'total_interface_residues': unique_residues_a + unique_residues_b,
        'interface_plddt': interface_plddt,
        'interface_area_estimate': interface_size * 100,  # Rough estimate: ~100 Å² per residue
        'sample_residues_a': [f"{r['residue']}{r['resnum']}" for r in interface_a[:5]],
        'sample_residues_b': [f"{r['residue']}{r['resnum']}" for r in interface_b[:5]]
    }

def main():
    print("=" * 70)
    print("Step 1.5: PPI Interface Analysis")
    print("=" * 70)
    print()
    
    targets = ["NSP8_NSP7", "NSP10_NSP14", "NSP12_NSP7", "NSP12_NSP9", "NSP12_NSP13"]
    
    results = []
    for target in targets:
        print(f"Analyzing {target}...")
        result = analyze_structure(target)
        if result:
            results.append(result)
            print(f"  Interface residues: {result['total_interface_residues']}")
            print(f"  Interface pLDDT: {result['interface_plddt']:.1f}")
    
    # Create summary
    df = pd.DataFrame(results)
    
    print("\n" + "=" * 70)
    print("Interface Summary")
    print("=" * 70)
    print(f"{'Target':<15} {'Residues':<10} {'Area(Å²)':<12} {'pLDDT':<8} {'Druggability'}")
    print("-" * 70)
    
    for _, row in df.iterrows():
        # Druggability assessment
        if row['total_interface_residues'] >= 15 and row['interface_plddt'] >= 70:
            druggability = "High"
        elif row['total_interface_residues'] >= 10 and row['interface_plddt'] >= 60:
            druggability = "Medium"
        else:
            druggability = "Low"
        
        print(f"{row['target']:<15} {row['total_interface_residues']:<10} "
              f"{row['interface_area_estimate']:<12} {row['interface_plddt']:.1f}     {druggability}")
    
    # Save results
    output_file = results_dir / "interface_analysis.csv"
    df.to_csv(output_file, index=False)
    print(f"\nResults saved to: {output_file}")
    
    print("\n" + "=" * 70)
    print("Next: Virtual screening setup (Phase 2)")
    print("=" * 70)

if __name__ == "__main__":
    main()
