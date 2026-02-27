#!/usr/bin/env python3
"""
visualize_interfaces.py

Visualize RTC protein-protein interfaces in PyMOL.
Places session files (.pse) in 01-target-identification/results/figures/

Usage:
    cd ~/projects/coronavirus-rtc-discovery/01-target-identification
    pymol scripts/visualize_interfaces.py
"""

import os
import sys
import glob
from pymol import cmd

# ============================================================================
# CONFIGURATION
# ============================================================================

TARGETS = [
    ("NSP8_NSP7", "NSP8", "NSP7"),
    ("NSP10_NSP14", "NSP10", "NSP14"),
    ("NSP12_NSP7", "NSP12", "NSP7"),
    ("NSP12_NSP9", "NSP12", "NSP9"),
    ("NSP12_NSP13", "NSP12", "NSP13")
]

COLORS = {
    'chain_a': [0.2, 0.4, 0.8],    # Blue
    'chain_b': [0.9, 0.3, 0.2],    # Red
    'interface': [1.0, 0.8, 0.0]   # Yellow
}

INTERFACE_CUTOFF = 8.0  # Angstroms

# ============================================================================
# PATH DETECTION - Based on actual folder structure
# ============================================================================

def find_paths():
    """Find project paths based on actual structure shown in image."""
    
    # Strategy 1: Try PyMOL current directory first
    try:
        pymol_cwd = cmd.get_pwd()
    except:
        pymol_cwd = os.getcwd()
    
    # Check if we're in 01-target-identification or a subdirectory
    if '01-target-identification' in pymol_cwd:
        # We're somewhere in 01-target-identification
        base_path = pymol_cwd.split('01-target-identification')[0] + '01-target-identification'
        
        structures_path = os.path.join(base_path, 'results', 'structures', 'alphafold3')
        output_dir = os.path.join(base_path, 'results', 'figures')
        
        if os.path.exists(structures_path):
            return base_path, structures_path, output_dir
    
    # Strategy 2: Try to find from script location
    try:
        script_path = os.path.abspath(__file__)
        if 'scripts' in script_path:
            # Script is in 01-target-identification/scripts/
            base_path = os.path.dirname(os.path.dirname(script_path))
            
            structures_path = os.path.join(base_path, 'results', 'structures', 'alphafold3')
            output_dir = os.path.join(base_path, 'results', 'figures')
            
            if os.path.exists(structures_path):
                return base_path, structures_path, output_dir
    except:
        pass
    
    # Strategy 3: Hardcoded path (UPDATE THIS TO YOUR ACTUAL PATH)
    home = os.path.expanduser("~")
    possible_paths = [
        os.path.join(home, 'projects', 'coronavirus-rtc-discovery', '01-target-identification'),
        os.path.join(home, 'coronavirus-rtc-discovery', '01-target-identification'),
    ]
    
    for base_path in possible_paths:
        structures_path = os.path.join(base_path, 'results', 'structures', 'alphafold3')
        if os.path.exists(structures_path):
            output_dir = os.path.join(base_path, 'results', 'figures')
            return base_path, structures_path, output_dir
    
    return None, None, None

# ============================================================================
# VISUALIZATION FUNCTIONS
# ============================================================================

def setup_visualization():
    """Configure PyMOL visualization settings."""
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_fancy_sheets", 1)
    cmd.set("ray_shadows", 0)
    
    for name, rgb in COLORS.items():
        cmd.set_color(name, rgb)
    
    print("[OK] Visualization settings configured")

def load_and_visualize(target_name, chain_a_name, chain_b_name, structures_path, output_dir):
    """Load a single target and create visualization."""
    
    # Find the structure file - look for any .cif file in the target directory
    target_dir = os.path.join(structures_path, target_name)
    
    if not os.path.exists(target_dir):
        print(f"[SKIP] {target_name}: Directory not found: {target_dir}")
        return False
    
    # Look for .cif files
    cif_pattern = os.path.join(target_dir, "*.cif")
    cif_files = glob.glob(cif_pattern)
    
    if not cif_files:
        print(f"[SKIP] {target_name}: No .cif files in {target_dir}")
        return False
    
    cif_file = cif_files[0]  # Take first match
    print(f"[LOAD] {target_name}: {os.path.basename(cif_file)}")
    
    try:
        # Load structure
        cmd.load(cif_file, target_name)
        
        # Get actual chain IDs
        chains = cmd.get_chains(target_name)
        if len(chains) < 2:
            print(f"[WARN] {target_name}: Only found {len(chains)} chain(s)")
            return False
        
        chain_a, chain_b = chains[0], chains[1]
        
        # Create selections and color
        cmd.select(f"{target_name}_A", f"{target_name} and chain {chain_a}")
        cmd.select(f"{target_name}_B", f"{target_name} and chain {chain_b}")
        cmd.color("chain_a", f"{target_name}_A")
        cmd.color("chain_b", f"{target_name}_B")
        
        # Show as cartoon
        cmd.show("cartoon", target_name)
        
        # Identify interface (8A cutoff)
        interface_sel = f"byres (({target_name}_A within {INTERFACE_CUTOFF} of {target_name}_B) or ({target_name}_B within {INTERFACE_CUTOFF} of {target_name}_A))"
        cmd.select(f"{target_name}_interface", interface_sel)
        cmd.show("sticks", f"{target_name}_interface")
        cmd.color("interface", f"{target_name}_interface")
        cmd.label(f"{target_name}_interface and name CA", "'%s-%s' % (resn, resi)")
        
        # Save session
        session_file = os.path.join(output_dir, f"{target_name}_view.pse")
        cmd.save(session_file, target_name)
        print(f"[SAVE] {session_file}")
        
        interface_count = cmd.count_atoms(f"{target_name}_interface and name CA")
        print(f"[INFO] Interface residues: {interface_count}")
        
        return True
        
    except Exception as e:
        print(f"[ERROR] {target_name}: {str(e)}")
        return False

def create_grid_view(loaded_targets):
    """Arrange loaded structures in grid mode."""
    if len(loaded_targets) == 0:
        return
    
    cmd.set("grid_mode", 1)
    for i, target in enumerate(loaded_targets, 1):
        cmd.set("grid_slot", i, target)
    
    print(f"[OK] Grid mode: {len(loaded_targets)} structures")

# ============================================================================
# MAIN
# ============================================================================

def main(target_filter=None):
    """Main function with optional target filter."""
    print("=" * 60)
    print("RTC Interface Visualizer")
    print("=" * 60)
    
    # Find paths
    base_path, structures_path, output_dir = find_paths()
    
    if not base_path:
        print("[ERROR] Could not find project paths!")
        print("        Please run from 01-target-identification/ directory")
        print("        or update the hardcoded path in the script.")
        return
    
    print(f"[OK] Base path: {base_path}")
    print(f"[OK] Structures: {structures_path}")
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    print(f"[OK] Output: {output_dir}")
    
    # Setup
    setup_visualization()
    
    # Process targets
    if target_filter:
        targets_to_process = [t for t in TARGETS if t[0] == target_filter]
        if not targets_to_process:
            print(f"[ERROR] Unknown target: {target_filter}")
            print(f"        Available: {[t[0] for t in TARGETS]}")
            return
    else:
        targets_to_process = TARGETS
    
    loaded = []
    print("-" * 60)
    
    for target_name, chain_a, chain_b in targets_to_process:
        if load_and_visualize(target_name, chain_a, chain_b, structures_path, output_dir):
            loaded.append(target_name)
        print()
    
    # Grid view
    if len(loaded) > 1:
        create_grid_view(loaded)
    
    # Summary
    print("=" * 60)
    print(f"Loaded: {len(loaded)}/{len(targets_to_process)}")
    for target in loaded:
        print(f"  • {target}")
    print("=" * 60)

# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "pymol":
    # Running from PyMOL
    main()
    
elif __name__ == "__main__":
    # Running as script
    if len(sys.argv) > 1 and not sys.argv[1].endswith('.py'):
        main(target_filter=sys.argv[1])
    else:
        main()
