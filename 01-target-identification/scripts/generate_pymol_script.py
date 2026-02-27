#!/usr/bin/env python3
import argparse
from pathlib import Path

def generate_pymol_script(structures_dir, output_file):
    script = '''# PyMOL script for RTC interface visualization
set cartoon_fancy_helices, 1
set cartoon_fancy_sheets, 1
set_color chain_a, [0.2, 0.4, 0.8]
set_color chain_b, [0.9, 0.3, 0.2]
set_color interface, [1.0, 0.8, 0.0]

'''
    
    targets = [
        ('NSP8_NSP7', 'NSP8', 'NSP7'),
        ('NSP10_NSP14', 'NSP10', 'NSP14'),
        ('NSP12_NSP7', 'NSP12', 'NSP7'),
        ('NSP12_NSP9', 'NSP12', 'NSP9'),
        ('NSP12_NSP13', 'NSP12', 'NSP13')
    ]
    
    for folder, name_a, name_b in targets:
        cif_file = f"{structures_dir}/{folder}/{folder}_best_model.cif"
        script += f'''
# {folder}
load {cif_file}, {folder}
select {folder}_A, {folder} and chain A
select {folder}_B, {folder} and chain B
color chain_a, {folder}_A
color chain_b, {folder}_B
as cartoon, {folder}
select {folder}_interface, byres ( ({folder}_A within 8 of {folder}_B) or ({folder}_B within 8 of {folder}_A) )
show sticks, {folder}_interface
color interface, {folder}_interface
label {folder}_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded {folder}: {name_a} (blue) - {name_b} (red), Interface (yellow)"
save {folder}_view.pse, {folder}

'''
    
    script += '''
set grid_mode, 1
set grid_slot, 1, NSP8_NSP7
set grid_slot, 2, NSP10_NSP14
set grid_slot, 3, NSP12_NSP7
set grid_slot, 4, NSP12_NSP9
set grid_slot, 5, NSP12_NSP13

print "========================================"
print "All 5 RTC interfaces loaded!"
print "Grid mode: ON (view all 5 at once)"
print "========================================"
'''
    
    with open(output_file, 'w') as f:
        f.write(script)
    
    print(f"Generated: {output_file}")

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--structures-dir', default='../results/structures/alphafold3')
    parser.add_argument('--output', default='../visualize_interfaces.pml')
    args = parser.parse_args()
    generate_pymol_script(args.structures_dir, args.output)
