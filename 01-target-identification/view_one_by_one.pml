# View RTC interfaces one by one in PyMOL
# Usage: pymol view_one_by_one.pml
# Then type: load_complex NSP8_NSP7

python
import glob
import os

def load_complex(target_name):
    """Load a single complex and visualize it"""
    # Clear previous
    cmd.delete('all')
    
    # Find the file - use current working directory
    base = os.getcwd()
    cif_pattern = os.path.join(base, 'results', 'structures', 'alphafold3', target_name, '*.cif')
    cif_files = glob.glob(cif_pattern)
    
    if not cif_files:
        print(f"Error: No .cif file found for {target_name}")
        print(f"Looked in: {cif_pattern}")
        return
    
    cif_file = cif_files[0]
    print(f"\n{'='*60}")
    print(f"Loading: {target_name}")
    print(f"File: {os.path.basename(cif_file)}")
    print(f"{'='*60}")
    
    # Load and visualize
    cmd.load(cif_file, target_name)
    
    # Get chains
    chains = cmd.get_chains(target_name)
    if len(chains) >= 2:
        chain_a, chain_b = chains[0], chains[1]
    else:
        chain_a = chain_b = chains[0] if chains else 'A'
    
    # Setup visualization
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('cartoon_fancy_sheets', 1)
    
    # Color chains
    cmd.select(f'{target_name}_A', f'{target_name} and chain {chain_a}')
    cmd.select(f'{target_name}_B', f'{target_name} and chain {chain_b}')
    cmd.color('blue', f'{target_name}_A')
    cmd.color('red', f'{target_name}_B')
    cmd.show('cartoon', target_name)
    
    # Interface
    cmd.select(f'{target_name}_interface', 
               f'byres (({target_name}_A within 8 of {target_name}_B) or ({target_name}_B within 8 of {target_name}_A))')
    cmd.show('sticks', f'{target_name}_interface')
    cmd.color('yellow', f'{target_name}_interface')
    
    # Label
    cmd.label(f'{target_name}_interface and name CA', "'%s-%s' % (resn, resi)")
    
    # Center
    cmd.center(target_name)
    cmd.zoom(target_name, buffer=10)
    
    print(f"Chain A ({chain_a}): Blue")
    print(f"Chain B ({chain_b}): Red")
    print(f"Interface: Yellow sticks")
    print(f"\nTo view another, type: load_complex TARGET_NAME")
    print(f"Available: NSP8_NSP7, NSP10_NSP14, NSP12_NSP7, NSP12_NSP9, NSP12_NSP13")

# Extend command
cmd.extend('load_complex', load_complex)

# Print instructions
print("""
========================================
RTC Interface Visualizer - One by One
========================================

Usage:
  load_complex NSP8_NSP7     - View NSP8-NSP7 interface
  load_complex NSP10_NSP14   - View NSP10-NSP14 interface
  load_complex NSP12_NSP7    - View NSP12-NSP7 interface
  load_complex NSP12_NSP9    - View NSP12-NSP9 interface
  load_complex NSP12_NSP13   - View NSP12-NSP13 interface

Colors:
  Blue   = Chain A
  Red    = Chain B  
  Yellow = Interface residues (within 8A)
========================================
""")

python end
