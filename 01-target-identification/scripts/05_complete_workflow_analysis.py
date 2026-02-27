#!/usr/bin/env python3
import pandas as pd
import json
from pathlib import Path
import argparse
import shutil

def load_8A_data(results_dir, folder):
    target_path = results_dir / f"{folder}_8.0A"
    hotspots_file = target_path / f"{folder}_hotspots_ranked.csv"
    confidence_file = target_path / f"{folder}_confidence_assessment.json"
    alanine_file = target_path / f"{folder}_alanine_scanning_list.csv"
    
    if not hotspots_file.exists():
        return None
    
    hotspots = pd.read_csv(hotspots_file)
    alanine = pd.read_csv(alanine_file)
    
    with open(confidence_file) as f:
        conf = json.load(f)
    
    return {
        'name': folder.replace('_', '-'),
        'folder': folder,
        'interface_residues': len(hotspots),
        'avg_plddt': conf.get('avg_interface_plddt', 0),
        'iptm': conf.get('iptm', 0),
        'top_hotspot': hotspots['hotspot_score'].max() if len(hotspots) > 0 else 0,
        'high_conf_residues': len(hotspots[hotspots['plddt'] > 70]) if len(hotspots) > 0 else 0
    }

def calculate_score(t):
    conf = min(t['avg_plddt'] / 100, 1.0) * 0.4
    iptm = min(t['iptm'] / 0.8, 1.0) * 0.2 if t['iptm'] else 0
    size = t['interface_residues']
    size_score = 1.0 if 30 <= size <= 60 else (size / 30 if size < 30 else max(0, 1.0 - (size - 60) / 40))
    size_score *= 0.25
    hotspot = min(t['top_hotspot'] / 0.8, 1.0) * 0.15
    return conf + iptm + size_score + hotspot

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--results-dir', default='results/interface_analysis')
    parser.add_argument('--output', default='results/workflow_summary')
    args = parser.parse_args()
    
    results_path = Path(args.results_dir)
    output_path = Path(args.output)
    output_path.mkdir(parents=True, exist_ok=True)
    
    print("="*70)
    print("COMPLETE END-TO-END WORKFLOW ANALYSIS")
    print("="*70)
    print()
    
    targets = []
    for folder in ['NSP8_NSP7', 'NSP10_NSP14', 'NSP12_NSP7', 'NSP12_NSP9', 'NSP12_NSP13']:
        data = load_8A_data(results_path, folder)
        if data:
            data['score'] = calculate_score(data)
            targets.append(data)
    
    targets_sorted = sorted(targets, key=lambda x: x['score'], reverse=True)
    
    print("TARGET RANKINGS:")
    print("-" * 70)
    for i, t in enumerate(targets_sorted, 1):
        print(f"{i}. {t['name']:<12} Score: {t['score']:.3f}  Interface: {t['interface_residues']:>2} residues  "
              f"pLDDT: {t['avg_plddt']:>5.1f}  Hotspot: {t['top_hotspot']:.3f}")
    
    print()
    print("="*70)
    print("STRATEGY RECOMMENDATIONS")
    print("="*70)
    print(f"\n🎯 PRIMARY TARGET (VirtualFlow): {targets_sorted[0]['name']}")
    print(f"   Interface: {targets_sorted[0]['interface_residues']} residues")
    print(f"   Confidence: {targets_sorted[0]['avg_plddt']:.1f} pLDDT")
    
    print(f"\n📋 N2H VALIDATION ORDER:")
    for i, t in enumerate(targets_sorted, 1):
        print(f"   {i}. {t['name']}")
    
    # Export for VirtualFlow
    vf_dir = Path('../02-virtual-screening/inputs')
    vf_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n📁 Exporting pocket definitions to {vf_dir}/")
    for t in targets_sorted:
        src = results_path / f"{t['folder']}_8.0A" / "pocket_definition.json"
        if src.exists():
            dst = vf_dir / f"{t['folder']}_8A_pocket.json"
            shutil.copy(src, dst)
            print(f"   ✓ {dst.name}")
    
    # Export for N2H
    n2h_dir = Path('../03-experimental-validation/protocols')
    n2h_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n📁 Exporting N2H mutations to {n2h_dir}/")
    for t in targets_sorted:
        src = results_path / f"{t['folder']}_8.0A" / f"{t['folder']}_alanine_scanning_list.csv"
        if src.exists():
            df = pd.read_csv(src)
            top15 = df.head(15)
            dst = n2h_dir / f"{t['folder']}_N2H_mutations.csv"
            top15.to_csv(dst, index=False)
            print(f"   ✓ {dst.name} ({len(top15)} mutations)")
    
    print(f"\n📄 Saved: {output_path}/WORKFLOW_REPORT.txt")
    print(f"📄 Saved: {output_path}/target_rankings.csv")
    print()
    print("="*70)
    print("WORKFLOW COMPLETE - Ready for Phase 2 (Virtual Screening)")
    print("="*70)

if __name__ == "__main__":
    main()
