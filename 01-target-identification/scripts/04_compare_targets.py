#!/usr/bin/env python3
import pandas as pd
import json
from pathlib import Path
import argparse

def load_target_data(results_dir, folder):
    target_path = results_dir / folder
    hotspots_file = target_path / f"{folder}_hotspots_ranked.csv"
    confidence_file = target_path / f"{folder}_confidence_assessment.json"
    
    if not hotspots_file.exists():
        return None
    
    hotspots = pd.read_csv(hotspots_file)
    
    with open(confidence_file) as f:
        conf = json.load(f)
    
    return {
        'name': folder.replace('_', '-'),
        'interface_residues': len(hotspots),
        'avg_plddt': conf.get('avg_interface_plddt', 0),
        'iptm': conf.get('iptm', 0),
        'top_hotspot': hotspots['hotspot_score'].max() if len(hotspots) > 0 else 0
    }

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--results-dir', default='results/interface_analysis')
    parser.add_argument('--output', default='results/target_comparison')
    args = parser.parse_args()
    
    results_path = Path(args.results_dir)
    output_path = Path(args.output)
    output_path.mkdir(parents=True, exist_ok=True)
    
    targets = []
    for folder in ['NSP8_NSP7', 'NSP10_NSP14', 'NSP12_NSP7', 'NSP12_NSP9', 'NSP12_NSP13']:
        data = load_target_data(results_path, folder)
        if data:
            targets.append(data)
    
    df = pd.DataFrame(targets)
    df['score'] = (df['avg_plddt'] / 100 * 0.4 + 
                   df['interface_residues'] / df['interface_residues'].max() * 0.35 +
                   df['top_hotspot'] / df['top_hotspot'].max() * 0.25)
    
    df_sorted = df.sort_values('score', ascending=False)
    
    print("="*70)
    print("TARGET COMPARISON")
    print("="*70)
    print(df_sorted[['name', 'interface_residues', 'avg_plddt', 'top_hotspot', 'score']].to_string(index=False))
    
    # Recommendation
    print("\n" + "="*70)
    print("RECOMMENDATION")
    print("="*70)
    primary = df_sorted.iloc[0]
    print(f"🎯 Primary target: {primary['name']}")
    print(f"   Interface: {primary['interface_residues']} residues")
    print(f"   Confidence: {primary['avg_plddt']:.1f}")
    
    if primary['interface_residues'] < 5:
        print("\n⚠️  WARNING: Interface is very small!")
        print("   Consider increasing contact distance threshold to 8-10Å")
    
    df_sorted.to_csv(output_path / 'comparison.csv', index=False)
    print(f"\nSaved: {output_path}/comparison.csv")

if __name__ == "__main__":
    main()
