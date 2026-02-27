#!/usr/bin/env python3
"""
Step 1.4: Analyze AlphaFold3 structure quality
Extract confidence scores (pLDDT, pTM, ipTM) for all 5 targets
"""

import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# Paths
structures_dir = Path("01-target-identification/results/structures/alphafold3")
results_dir = Path("01-target-identification/results")
results_dir.mkdir(parents=True, exist_ok=True)

# Your 5 targets
TARGETS = {
    "NSP8_NSP7": {"name": "NSP8-NSP7", "function": "Heterodimer", "priority": "Medium"},
    "NSP10_NSP14": {"name": "NSP10-NSP14", "function": "Exonuclease cofactor", "priority": "High"},
    "NSP12_NSP7": {"name": "NSP7-NSP12", "function": "RdRp cofactor", "priority": "High"},
    "NSP12_NSP9": {"name": "NSP9-NSP12", "function": "RNA binding", "priority": "High"},
    "NSP12_NSP13": {"name": "NSP12-NSP13", "function": "Replication-helicase", "priority": "Medium"}
}

def extract_confidence(target_folder):
    """Extract confidence scores from AlphaFold3 JSON files"""
    # Read confidence summary
    conf_file = structures_dir / target_folder / f"{target_folder}_confidence.json"
    # Read full data for pLDDT
    full_data_file = structures_dir / target_folder / f"{target_folder}_full_data.json"
    
    if not conf_file.exists():
        print(f"Warning: {conf_file} not found")
        return None
    
    with open(conf_file) as f:
        conf_data = json.load(f)
    
    # Try to get pLDDT from full_data
    plddt_mean = 0
    if full_data_file.exists():
        with open(full_data_file) as f:
            full_data = json.load(f)
        # pLDDT is usually under 'plddt' key as list
        plddt_list = full_data.get('plddt', [])
        if isinstance(plddt_list, list) and plddt_list:
            plddt_mean = sum(plddt_list) / len(plddt_list)
    
    return {
        'target': TARGETS[target_folder]['name'],
        'function': TARGETS[target_folder]['function'],
        'priority': TARGETS[target_folder]['priority'],
        'ptm': conf_data.get('ptm', 0),
        'iptm': conf_data.get('iptm', 0),
        'plddt': plddt_mean,
        'ranking_score': conf_data.get('ranking_score', 0),
        'fraction_disordered': conf_data.get('fraction_disordered', 0)
    }

def main():
    print("=" * 70)
    print("Step 1.4: AlphaFold3 Structure Quality Analysis")
    print("=" * 70)
    print()
    
    results = []
    for target in TARGETS.keys():
        result = extract_confidence(target)
        if result:
            results.append(result)
    
    # Create DataFrame
    df = pd.DataFrame(results)
    
    # Display results
    print("Structure Quality Summary:")
    print("-" * 70)
    print(f"{'Target':<15} {'pTM':<8} {'ipTM':<8} {'pLDDT':<8} {'Quality':<10} {'Priority'}")
    print("-" * 70)
    
    quality_assessment = []
    for _, row in df.iterrows():
        # Quality thresholds
        if row['iptm'] >= 0.75:
            quality = "Excellent"
        elif row['iptm'] >= 0.6:
            quality = "Good"
        elif row['iptm'] >= 0.4:
            quality = "Fair"
        else:
            quality = "Poor"
        
        quality_assessment.append(quality)
        print(f"{row['target']:<15} {row['ptm']:.3f}    {row['iptm']:.3f}    {row['plddt']:.1f}     {quality:<10} {row['priority']}")
    
    df['quality'] = quality_assessment
    
    print("-" * 70)
    print()
    
    # Interpretation
    print("Quality Thresholds:")
    print("  ipTM >= 0.75: Excellent (high confidence interface)")
    print("  ipTM 0.60-0.74: Good (confident interface)")
    print("  ipTM 0.40-0.59: Fair (moderate confidence)")
    print("  ipTM < 0.40: Poor (low confidence - may need caution)")
    print()
    
    # Recommendations
    excellent = df[df['quality'] == 'Excellent']
    good = df[df['quality'] == 'Good']
    
    print("RECOMMENDATIONS:")
    print(f"  High priority for drug design: {len(excellent)} targets")
    for _, row in excellent.iterrows():
        print(f"     - {row['target']} (ipTM: {row['iptm']:.3f})")
    
    print(f"  Proceed with caution: {len(good)} targets")
    for _, row in good.iterrows():
        print(f"     - {row['target']} (ipTM: {row['iptm']:.3f})")
    
    # Save results
    output_file = results_dir / "structure_quality_summary.csv"
    df.to_csv(output_file, index=False)
    print(f"\nResults saved to: {output_file}")
    
    # Create visualization
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # ipTM scores
    colors = ['green' if q == 'Excellent' else 'orange' if q == 'Good' else 'red' for q in df['quality']]
    axes[0].barh(df['target'], df['iptm'], color=colors)
    axes[0].axvline(x=0.75, color='darkgreen', linestyle='--', label='Excellent threshold')
    axes[0].axvline(x=0.6, color='orange', linestyle='--', label='Good threshold')
    axes[0].set_xlabel('ipTM Score')
    axes[0].set_title('Interface Confidence (ipTM)')
    axes[0].legend()
    
    # pLDDT scores
    axes[1].barh(df['target'], df['plddt'], color='skyblue')
    axes[1].axvline(x=90, color='darkgreen', linestyle='--', label='Very high')
    axes[1].axvline(x=70, color='green', linestyle='--', label='Confident')
    axes[1].set_xlabel('pLDDT Score')
    axes[1].set_title('Per-residue Confidence (pLDDT)')
    axes[1].legend()
    
    plt.tight_layout()
    plot_file = results_dir / "structure_quality_plot.png"
    plt.savefig(plot_file, dpi=150)
    print(f"Plot saved to: {plot_file}")
    
    print("\n" + "=" * 70)
    print("Next: Interface analysis and hotspot identification")
    print("=" * 70)

if __name__ == "__main__":
    main()
