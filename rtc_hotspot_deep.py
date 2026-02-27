from pathlib import Path
import nbformat as nbf

nb  = nbf.v4.new_notebook()
cells = []

# ── CELL 1: Imports and paths ──────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
import warnings
import numpy as np
import pandas as pd
import py3Dmol
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
warnings.filterwarnings('ignore')

PROJECT  = Path.home() / 'projects/coronavirus-rtc-discovery'
STRUCT   = PROJECT / '01-target-identification/results/structures/alphafold3'
IFACE    = PROJECT / '01-target-identification/results/interface_analysis_v2'
CONS_DIR = PROJECT / '01-target-identification/results/conservation/scores'
VIZ_OUT  = PROJECT / '01-target-identification/results/visualizations'
VIZ_OUT.mkdir(parents=True, exist_ok=True)

print('Paths OK')
""".strip()))

# ── CELL 2: CIF parser ─────────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
def parse_cif(cif_path):
    atoms, headers, in_atom = [], [], False
    with open(cif_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('_atom_site.'):
                headers.append(s.replace('_atom_site.', ''))
                in_atom = True
                continue
            if in_atom:
                if s.startswith('#') or s.startswith('_') or not s:
                    continue
                parts = s.split()
                if parts and parts[0] in ('ATOM','HETATM') and len(parts) >= len(headers) > 0:
                    atoms.append(dict(zip(headers, parts[:len(headers)])))
    df = pd.DataFrame(atoms)
    if df.empty:
        return df
    renames = {
        'label_asym_id':'chain',  'auth_asym_id':'chain',
        'label_seq_id': 'resseq', 'auth_seq_id': 'resseq',
        'label_comp_id':'resname','label_atom_id':'atom_name',
        'Cartn_x':'x','Cartn_y':'y','Cartn_z':'z',
        'B_iso_or_equiv':'plddt',
    }
    for old, new in renames.items():
        if old in df.columns and new not in df.columns:
            df[new] = df[old]
    for c in ['x','y','z','plddt']:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors='coerce')
    if 'resseq' in df.columns:
        df['resseq'] = pd.to_numeric(df['resseq'], errors='coerce').astype('Int64')
    return df

def to_pdb(df):
    lines = []
    for i, r in enumerate(df.itertuples(), 1):
        try:
            atom = str(getattr(r,'atom_name','CA')).ljust(4)[:4]
            res  = str(getattr(r,'resname',  'UNK')).ljust(3)[:3]
            ch   = str(getattr(r,'chain',    'A'))[:1]
            seq  = int(getattr(r,'resseq',   1))
            x,y,z = float(r.x), float(r.y), float(r.z)
            b    = float(getattr(r,'plddt',  50))
            elem = str(getattr(r,'type_symbol','C'))[:2].strip().rjust(2)
            lines.append(
                f'ATOM  {i:5d} {atom} {res} {ch}{seq:4d}    '
                f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}          {elem}\\n'
            )
        except:
            pass
    return ''.join(lines)

print('Parser ready')
""".strip()))

# ── CELL 3: Load all data ──────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
target = 'NSP10_NSP14'
cif    = STRUCT / target / f'{target}_best_model.cif'
atoms  = parse_cif(cif)
pdb    = to_pdb(atoms)

cv_df  = pd.read_csv(IFACE / target / 'hotspots_conserved.csv')
hs_df  = pd.read_csv(IFACE / target / 'hotspots_8A.csv')
mut_df = pd.read_csv(IFACE / target / 'mutations_8A.csv')
cons   = pd.read_csv(CONS_DIR / 'NSP10_conservation.csv')

# The 6 fully conserved primary targets
primary = cv_df[cv_df.conservation >= 1.0].sort_values('priority_score', ascending=False)

print(f'Structure atoms   : {len(atoms)}')
print(f'All hotspots (8A) : {len(hs_df)}')
print(f'Conserved hotspots: {len(cv_df)}')
print()
print('PRIMARY DRUG TARGETS (conservation = 1.0):')
print(f'  {"Res":>5}  {"AA":>4}  {"Property":<14}  {"HS":>4}  {"pLDDT":>6}  {"Priority":>8}')
print('  ' + '-'*52)
for _, r in primary.iterrows():
    print(f'  {int(r.resseq):>5}  {r.resname:>4}  {r.property:<14}  {r.hotspot_score:>4.1f}  {r.plddt:>6.2f}  {r.priority_score:>8.3f}')
""".strip()))

# ── CELL 4: Contact finder ─────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
def get_contacts(atoms, chain, resseq, partner_chain, cutoff=5.0):
    \"\"\"
    Find all residues on partner_chain within cutoff angstroms
    of any atom in the target residue.
    Returns DataFrame of contacting residues with min distance.
    \"\"\"
    target_atoms = atoms[
        (atoms.chain == chain) &
        (atoms.resseq == resseq)
    ][['x','y','z']].dropna().values

    partner_atoms = atoms[
        atoms.chain == partner_chain
    ][['chain','resseq','resname','atom_name','x','y','z']].dropna()

    contacts = []
    for _, pa in partner_atoms.iterrows():
        px, py, pz = float(pa.x), float(pa.y), float(pa.z)
        for tx, ty, tz in target_atoms:
            dist = np.sqrt((px-tx)**2 + (py-ty)**2 + (pz-tz)**2)
            if dist <= cutoff:
                contacts.append({
                    'chain':     pa.chain,
                    'resseq':    int(pa.resseq),
                    'resname':   pa.resname,
                    'atom_name': pa.atom_name,
                    'distance':  round(dist, 2),
                })
                break

    if not contacts:
        return pd.DataFrame()

    df = pd.DataFrame(contacts)
    # Keep only closest contact per residue
    df = df.sort_values('distance').drop_duplicates(subset=['resseq'])
    return df.sort_values('distance').reset_index(drop=True)


def classify_contact(resname):
    charged_pos = ['LYS','ARG','HIS']
    charged_neg = ['ASP','GLU']
    aromatic    = ['PHE','TYR','TRP']
    hydrophobic = ['ALA','VAL','LEU','ILE','MET','PRO']
    polar       = ['SER','THR','ASN','GLN','CYS']
    if resname in charged_pos: return 'CHARGED_POS', '#E63946'
    if resname in charged_neg: return 'CHARGED_NEG', '#4A90D9'
    if resname in aromatic:    return 'AROMATIC',    '#9B5DE5'
    if resname in hydrophobic: return 'HYDROPHOBIC', '#F4A261'
    if resname in polar:       return 'POLAR',       '#2A9D8F'
    return 'OTHER', '#ADB5BD'


print('Contact finder ready')
""".strip()))

# ── CELL 5: Per-hotspot viz function ──────────────────────────
cells.append(nbf.v4.new_code_cell("""
DRUG_NOTES = {
    ('A', 6):  {
        'role':    'N-terminal electrostatic anchor',
        'contact': 'Salt bridge with NSP14 LYS/ARG residues',
        'drug':    'Negatively charged warhead (carboxylate, phosphonate) or H-bond donor',
        'risk':    'LOW - fully conserved, virus cannot mutate without losing activation',
    },
    ('A', 68): {
        'role':    'Aromatic hydrophobic anchor',
        'contact': 'Pi-stacking and hydrophobic packing with NSP14 surface',
        'drug':    'Flat aromatic scaffold (benzene, naphthalene, indole ring)',
        'risk':    'LOW - PHE conserved, ring geometry essential for packing',
    },
    ('A', 78): {
        'role':    'Electrostatic anchor in 78-83 cluster',
        'contact': 'Salt bridge with NSP14 ASP/GLU - charge-charge interaction',
        'drug':    'Positively charged group (guanidinium mimic, amidine, amine)',
        'risk':    'LOW - ARG fully conserved, charge essential for interface',
    },
    ('A', 80): {
        'role':    'Metal coordination triad - HIS1',
        'contact': 'HIS80-ASP82-HIS83 triad - possible Zn2+ coordination',
        'drug':    'Metal chelator (hydroxamic acid, thiosemicarbazone, catechol)',
        'risk':    'VERY LOW - part of essential metal coordination motif',
    },
    ('A', 82): {
        'role':    'Metal coordination triad - ASP bridge',
        'contact': 'Bridges HIS80 and HIS83 - central coordination residue',
        'drug':    'Metal chelator targeting the Zn2+ site (bidentate ligand)',
        'risk':    'VERY LOW - ASP bridge conserved across all 7 species',
    },
    ('A', 83): {
        'role':    'Metal coordination triad - HIS2',
        'contact': 'HIS80-ASP82-HIS83 triad completes coordination sphere',
        'drug':    'Metal chelator (hydroxamic acid, thiosemicarbazone, catechol)',
        'risk':    'VERY LOW - part of essential metal coordination motif',
    },
}

PROP_COLOR = {
    'CHARGED_POS': '#E63946',
    'CHARGED_NEG': '#4A90D9',
    'AROMATIC':    '#9B5DE5',
    'HYDROPHOBIC': '#F4A261',
    'POLAR':       '#2A9D8F',
    'OTHER':       '#ADB5BD',
}

def hotspot_deep(chain, resseq, zoom_radius=12, contact_cutoff=5.0, w=920, h=580):
    \"\"\"
    Full deep analysis of one hotspot residue.
    Shows: 3D view + contact map + conservation bar + drug notes.
    \"\"\"
    row = primary[(primary.chain==chain) & (primary.resseq==resseq)]
    if row.empty:
        print(f'Residue {chain}:{resseq} not in primary hotspots')
        return

    r        = row.iloc[0]
    resname  = r.resname
    prop     = r.property
    hs_score = r.hotspot_score
    plddt    = r.plddt
    cons_val = r.conservation
    nsp      = r.nsp
    notes    = DRUG_NOTES.get((chain, resseq), {})

    partner_chain = 'B' if chain == 'A' else 'A'
    partner_nsp   = 'NSP14' if chain == 'A' else 'NSP10'

    # ── Get contacts ──────────────────────────────────────────
    contacts = get_contacts(atoms, chain, resseq, partner_chain, cutoff=contact_cutoff)

    # ── Get residue center ────────────────────────────────────
    res_atoms = atoms[(atoms.chain==chain) & (atoms.resseq==resseq)][['x','y','z']].dropna()
    cx = float(res_atoms.x.mean())
    cy = float(res_atoms.y.mean())
    cz = float(res_atoms.z.mean())

    # ── Print header ──────────────────────────────────────────
    print('=' * 65)
    print(f'  HOTSPOT: {nsp}:{resname}{resseq}  |  Chain {chain}  |  {prop}')
    print('=' * 65)
    print(f'  Hotspot score : {hs_score}  (max 3.0)')
    print(f'  pLDDT         : {plddt:.2f}  (AlphaFold3 confidence)')
    print(f'  Conservation  : {cons_val:.3f}  (1.0 = identical in all species)')
    print(f'  Priority score: {r.priority_score:.3f}')
    print()
    print(f'  Role          : {notes.get("role", "N/A")}')
    print(f'  Contact type  : {notes.get("contact", "N/A")}')
    print(f'  Drug strategy : {notes.get("drug", "N/A")}')
    print(f'  Mutation risk : {notes.get("risk", "N/A")}')
    print()
    print(f'  Contacts with {partner_nsp} within {contact_cutoff}A:')
    if contacts.empty:
        print('    None found at this cutoff')
    else:
        for _, c in contacts.iterrows():
            ctype, _ = classify_contact(c.resname)
            print(f'    {partner_nsp}:{c.resname}{int(c.resseq)}  dist={c.distance:.2f}A  [{ctype}]')

    # ── 3D VIEW ───────────────────────────────────────────────
    v = py3Dmol.view(width=w, height=h)
    v.addModel(pdb, 'pdb')

    # Full complex faint
    v.setStyle({'chain':'A'}, {'cartoon':{'color':'#C0D0E0','opacity':0.2}})
    v.setStyle({'chain':'B'}, {'cartoon':{'color':'#C0E0C0','opacity':0.2}})

    # All interface residues as thin yellow sticks
    for _, hr in hs_df.iterrows():
        v.addStyle({'chain':hr.chain,'resi':int(hr.resseq)},
                   {'stick':{'color':'#FFD700','radius':0.1}})

    # Contact residues on partner chain - colored by property
    if not contacts.empty:
        for _, c in contacts.iterrows():
            ctype, ccol = classify_contact(c.resname)
            v.addStyle({'chain':partner_chain,'resi':int(c.resseq)},
                       {'stick':  {'color':ccol,'radius':0.28},
                        'cartoon':{'color':ccol}})
            v.addLabel(f'{c.resname}{int(c.resseq)}',
                       {'position':{'chain':partner_chain,'resi':int(c.resseq),'atom':'CA'},
                        'backgroundColor':ccol,'fontColor':'white',
                        'fontSize':11,'showBackground':True,'backgroundOpacity':0.75})

    # The hotspot residue itself - large colored sphere + sticks
    main_col = PROP_COLOR.get(prop, '#FF0000')
    v.addStyle({'chain':chain,'resi':resseq},
               {'sphere':{'color':main_col,'radius':1.0},
                'stick': {'color':main_col,'radius':0.5}})
    v.addLabel(f'{resname}{resseq}',
               {'position':{'chain':chain,'resi':resseq,'atom':'CA'},
                'backgroundColor':main_col,'fontColor':'white',
                'fontSize':14,'showBackground':True,'backgroundOpacity':0.95})

    # Zoom to this residue
    v.setView([cx, cy, cz, zoom_radius, 0, 0, 0, 1])
    v.zoomTo({'chain':chain,'resi':resseq})

    return v

print('Deep hotspot analyzer ready')
""".strip()))

# ── CELLS 6-11: One cell per conserved hotspot ────────────────

HOTSPOTS = [
    ('A', 6,  'GLU6  - Electrostatic Anchor  [NSP10, Chain A]'),
    ('A', 68, 'PHE68 - Aromatic Anchor        [NSP10, Chain A]'),
    ('A', 78, 'ARG78 - Electrostatic Anchor   [NSP10, Chain A]'),
    ('A', 80, 'HIS80 - Metal Coordination     [NSP10, Chain A]'),
    ('A', 82, 'ASP82 - Metal Coordination     [NSP10, Chain A]'),
    ('A', 83, 'HIS83 - Metal Coordination     [NSP10, Chain A]'),
]

for chain, resseq, label in HOTSPOTS:
    cells.append(nbf.v4.new_markdown_cell(
        f'---\n## Hotspot: {label}'
    ))
    cells.append(nbf.v4.new_code_cell(
        f'v = hotspot_deep("{chain}", {resseq})\nif v: v.show()'
    ))

# ── CELL: Comparison bar chart all hotspots ────────────────────
cells.append(nbf.v4.new_markdown_cell(
    '---\n## All Hotspots Comparison — Bar Charts'
))
cells.append(nbf.v4.new_code_cell("""
fig, axes = plt.subplots(1, 3, figsize=(18, 6))
fig.suptitle('NSP10-NSP14 Hotspot Residues - Deep Comparison',
             fontsize=14, fontweight='bold')

all_hs = cv_df.sort_values('priority_score', ascending=False)
labels  = [f'{r.resname}{int(r.resseq)}' for _, r in all_hs.iterrows()]
colors  = []
for _, r in all_hs.iterrows():
    if r.conservation >= 1.0:
        colors.append('#FF0000')
    elif r.conservation >= 0.7:
        colors.append('#FF8C00')
    else:
        colors.append('#CCCCCC')

# A: Priority score
ax = axes[0]
bars = ax.barh(labels, all_hs.priority_score, color=colors, edgecolor='white')
ax.set_xlabel('Priority Score')
ax.set_title('A) Priority Score\n\n(hotspot x conservation)', fontweight='bold')
ax.axvline(2.5, color='red', ls='--', lw=2, label='Primary target threshold')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='x')
for bar, val in zip(bars, all_hs.priority_score):
    ax.text(val + 0.02, bar.get_y() + bar.get_height()/2,
            f'{val:.2f}', va='center', fontsize=8)

# B: pLDDT confidence
ax = axes[1]
plddt_colors = ['#1F4E79' if p >= 90 else '#F4A261' if p >= 70 else '#E63946'
                for p in all_hs.plddt]
bars = ax.barh(labels, all_hs.plddt, color=plddt_colors, edgecolor='white')
ax.set_xlabel('pLDDT Score')
ax.set_title('B) AlphaFold3 Confidence - blue>90 orange>70 red<70'), fontweight='bold')
ax.axvline(90, color='gold', ls='--', lw=2, label='High confidence (90)')
ax.set_xlim(80, 100)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='x')

# C: Conservation score
ax = axes[2]
cons_colors = ['#FF0000' if c >= 1.0 else '#FF8C00' if c >= 0.7 else
               '#FFD700' if c >= 0.4 else '#CCCCCC'
               for c in all_hs.conservation]
bars = ax.barh(labels, all_hs.conservation, color=cons_colors, edgecolor='white')
ax.set_xlabel('Conservation Score')
ax.set_title('C) Conservation Across 7 Coronavirus Species'), fontweight='bold')
ax.axvline(1.0, color='red',    ls='--', lw=2, label='Fully conserved')
ax.axvline(0.7, color='orange', ls='--', lw=2, label='Highly conserved')
ax.set_xlim(0, 1.1)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='x')

# Legend
red_p   = mpatches.Patch(color='#FF0000', label='Fully conserved (1.0)')
orange_p = mpatches.Patch(color='#FF8C00', label='Highly conserved (0.7-0.9)')
gray_p  = mpatches.Patch(color='#CCCCCC', label='Variable (<0.7)')
fig.legend(handles=[red_p, orange_p, gray_p],
           loc='lower center', ncol=3, fontsize=10, bbox_to_anchor=(0.5, -0.04))

plt.tight_layout()
out = VIZ_OUT / 'hotspot_comparison.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

# ── CELL: Metal triad zoom ─────────────────────────────────────
cells.append(nbf.v4.new_markdown_cell(
    '---\n## Metal Coordination Triad — HIS80 + ASP82 + HIS83\n'
    'These three residues form a zinc-binding geometry. '
    'Two histidines flanking an aspartate is the classic Zn2+ coordination motif. '
    'Metal-chelating drug scaffolds exploit this site.'
))
cells.append(nbf.v4.new_code_cell("""
v = py3Dmol.view(width=940, height=600)
v.addModel(pdb, 'pdb')

# Full complex faint
v.setStyle({'chain':'A'}, {'cartoon':{'color':'#C0D0E0','opacity':0.18}})
v.setStyle({'chain':'B'}, {'cartoon':{'color':'#C0E0C0','opacity':0.18}})

# All interface residues thin yellow
for _, hr in hs_df.iterrows():
    v.addStyle({'chain':hr.chain,'resi':int(hr.resseq)},
               {'stick':{'color':'#FFD700','radius':0.1}})

# Show PHE68 and ARG78 as context in magenta
for res in [68, 78]:
    v.addStyle({'chain':'A','resi':res},
               {'stick':  {'color':'#FF00FF','radius':0.35},
                'cartoon':{'color':'#FF00FF'}})

# Metal triad residues - unique colors
triad = {80: '#FF4500', 82: '#CC0000', 83: '#FF4500'}
triad_names = {80:'HIS80', 82:'ASP82', 83:'HIS83'}
for res, col in triad.items():
    v.addStyle({'chain':'A','resi':res},
               {'sphere':{'color':col,'radius':0.9},
                'stick': {'color':col,'radius':0.45}})
    v.addLabel(triad_names[res],
               {'position':{'chain':'A','resi':res,'atom':'CA'},
                'backgroundColor':col,'fontColor':'white',
                'fontSize':13,'showBackground':True,'backgroundOpacity':0.95})

# Contact residues from NSP14 near the triad
triad_contacts = set()
for res in [80, 82, 83]:
    c = get_contacts(atoms, 'A', res, 'B', cutoff=6.0)
    for _, cr in c.iterrows():
        triad_contacts.add(int(cr.resseq))

for cres in triad_contacts:
    rn = atoms[(atoms.chain=='B') & (atoms.resseq==cres)]
    resname = rn.iloc[0].get('resname','?') if not rn.empty else '?'
    ctype, ccol = classify_contact(resname)
    v.addStyle({'chain':'B','resi':cres},
               {'stick':  {'color':ccol,'radius':0.28},
                'cartoon':{'color':ccol}})
    v.addLabel(f'{resname}{cres}',
               {'position':{'chain':'B','resi':cres,'atom':'CA'},
                'backgroundColor':ccol,'fontColor':'white',
                'fontSize':11,'showBackground':True,'backgroundOpacity':0.75})

# Zinc sphere placeholder at centroid of triad
triad_coords = atoms[
    (atoms.chain=='A') &
    (atoms.resseq.isin([80,82,83])) &
    (atoms.atom_name == 'CA')
][['x','y','z']].dropna()
zx = float(triad_coords.x.mean())
zy = float(triad_coords.y.mean())
zz = float(triad_coords.z.mean())

v.addSphere({'center':{'x':zx,'y':zy,'z':zz},
             'radius':0.6,'color':'#C0C0C0'})
v.addLabel('Zn2+ site',
           {'position':{'x':zx,'y':zy,'z':zz},
            'backgroundColor':'#555555','fontColor':'white',
            'fontSize':12,'showBackground':True,'backgroundOpacity':0.85})

v.zoomTo({'chain':'A','resi':[78,79,80,81,82,83,84]})

print('METAL COORDINATION TRIAD: HIS80 - ASP82 - HIS83')
print('  HIS80 (orange) : first histidine - imidazole nitrogen coordinates Zn2+')
print('  ASP82 (red)    : aspartate bridge - carboxylate coordinates Zn2+')
print('  HIS83 (orange) : second histidine - imidazole nitrogen coordinates Zn2+')
print('  Gray sphere    : predicted Zn2+ coordination center')
print()
print('  Drug design strategy:')
print('  Metal-chelating scaffolds (hydroxamic acid, thiosemicarbazone,')
print('  catechol, 8-hydroxyquinoline) will displace Zn2+ and collapse')
print('  the coordination geometry, disrupting NSP10-NSP14 binding.')
v.show()
""".strip()))

# ── CELL: Contact network heatmap ─────────────────────────────
cells.append(nbf.v4.new_markdown_cell(
    '---\n## Contact Network Heatmap\n'
    'Which NSP10 hotspot contacts which NSP14 residue, and how close.'
))
cells.append(nbf.v4.new_code_cell("""
primary_res = [(r.chain, int(r.resseq), r.resname)
               for _, r in primary.iterrows()]

all_contacts = {}
all_partner_res = set()

for ch, res, rn in primary_res:
    partner = 'B' if ch == 'A' else 'A'
    c = get_contacts(atoms, ch, res, partner, cutoff=8.0)
    key = f'{rn}{res}'
    all_contacts[key] = {}
    for _, cr in c.iterrows():
        pkey = f'{cr.resname}{int(cr.resseq)}'
        all_contacts[key][pkey] = cr.distance
        all_partner_res.add(pkey)

partner_list = sorted(all_partner_res,
    key=lambda x: int(''.join(filter(str.isdigit, x))))
hotspot_list = [f'{rn}{res}' for _, res, rn in primary_res]

# Build matrix
matrix = np.zeros((len(hotspot_list), len(partner_list)))
matrix[:] = np.nan

for i, hs in enumerate(hotspot_list):
    for j, pr in enumerate(partner_list):
        if pr in all_contacts.get(hs, {}):
            matrix[i, j] = all_contacts[hs][pr]

fig, ax = plt.subplots(figsize=(max(14, len(partner_list)*0.5), 5))

cmap = plt.cm.RdYlGn_r
cmap.set_bad('#F5F5F5')
im = ax.imshow(matrix, cmap=cmap, vmin=3.0, vmax=8.0, aspect='auto')

ax.set_xticks(range(len(partner_list)))
ax.set_xticklabels(partner_list, rotation=90, fontsize=8)
ax.set_yticks(range(len(hotspot_list)))
ax.set_yticklabels(hotspot_list, fontsize=10)

for i in range(len(hotspot_list)):
    for j in range(len(partner_list)):
        if not np.isnan(matrix[i,j]):
            ax.text(j, i, f'{matrix[i,j]:.1f}',
                    ha='center', va='center', fontsize=7,
                    color='white' if matrix[i,j] < 5 else 'black')

plt.colorbar(im, ax=ax, label='Distance (A)')
ax.set_title('NSP10 Hotspot x NSP14 Contact Distance Heatmap (8A cutoff)',
             fontsize=12, fontweight='bold')
ax.set_ylabel('NSP10 conserved hotspots')
ax.set_xlabel('NSP14 contacting residues')

plt.tight_layout()
out = VIZ_OUT / 'contact_network_heatmap.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

# ── CELL: Conservation per-hotspot bar ────────────────────────
cells.append(nbf.v4.new_markdown_cell(
    '---\n## Per-Hotspot Conservation Profile\n'
    'For each of the 6 conserved residues: show its position on the full NSP10 conservation curve.'
))
cells.append(nbf.v4.new_code_cell("""
fig, axes = plt.subplots(2, 3, figsize=(18, 10))
fig.suptitle('NSP10 Conservation Profile - Per Hotspot Context',
             fontsize=13, fontweight='bold')

axes = axes.flatten()

HOTSPOT_INFO = [
    (6,  'GLU', '#CC0000', 'Electrostatic anchor'),
    (68, 'PHE', '#FF4500', 'Aromatic anchor'),
    (78, 'ARG', '#CC0000', 'Electrostatic anchor'),
    (80, 'HIS', '#FF6B00', 'Metal coord - HIS1'),
    (82, 'ASP', '#CC0000', 'Metal coord - ASP bridge'),
    (83, 'HIS', '#FF6B00', 'Metal coord - HIS2'),
]

for ax, (pos, resname, col, role) in zip(axes, HOTSPOT_INFO):
    # Full conservation curve
    ax.fill_between(cons.ref_position, cons.conservation,
                    alpha=0.15, color='#4A90D9')
    ax.plot(cons.ref_position, cons.conservation,
            color='#4A90D9', lw=1.2, alpha=0.8)

    # Threshold lines
    ax.axhline(0.9, color='gold',   ls='--', lw=1.5, alpha=0.8)
    ax.axhline(0.7, color='orange', ls='--', lw=1.0, alpha=0.6)

    # Highlight window around this hotspot
    win = 15
    ax.axvspan(pos-win, pos+win, alpha=0.08, color=col)

    # The hotspot itself
    sub = cons[cons.ref_position == pos]
    if not sub.empty:
        cv = float(sub.conservation.values[0])
        ax.axvline(pos, color=col, ls='-', lw=2.5)
        ax.scatter([pos], [cv], color=col, s=120, zorder=6)
        ax.text(pos, cv + 0.06, f'{resname}{pos}',
                ha='center', fontsize=9, color=col, fontweight='bold')

    # Neighboring hotspots faint
    for p2, rn2, c2, _ in HOTSPOT_INFO:
        if p2 != pos:
            sub2 = cons[cons.ref_position == p2]
            if not sub2.empty:
                cv2 = float(sub2.conservation.values[0])
                ax.scatter([p2], [cv2], color='#AAAAAA', s=40, zorder=4)

    ax.set_ylim(-0.05, 1.2)
    ax.set_xlim(max(1, pos-50), min(len(cons), pos+50))
    ax.set_title(f'{resname}{pos} - {role}',
                 fontsize=10, fontweight='bold', color=col)
    ax.set_ylabel('Conservation', fontsize=9)
    ax.set_xlabel('Residue position', fontsize=9)
    ax.grid(True, alpha=0.3, axis='y')

plt.tight_layout()
out = VIZ_OUT / 'hotspot_conservation_profiles.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

# ── CELL: Final drug design summary ───────────────────────────
cells.append(nbf.v4.new_markdown_cell(
    '---\n## Drug Design Summary Table'
))
cells.append(nbf.v4.new_code_cell("""
print('=' * 80)
print('  NSP10-NSP14 INTERFACE - DRUG DESIGN SUMMARY FOR 6 PRIMARY TARGETS')
print('=' * 80)

rows = [
    ('GLU6',  'CHARGED_NEG', 3.0, 97.01, 1.0, 'Electrostatic anchor',
     'Negatively charged warhead, phosphonate, H-bond donor'),
    ('PHE68', 'AROMATIC',    2.5, 97.35, 1.0, 'Aromatic/hydrophobic anchor',
     'Flat aromatic ring system (benzene, naphthalene, indole)'),
    ('ARG78', 'CHARGED_POS', 3.0, 97.64, 1.0, 'Electrostatic anchor',
     'Guanidinium mimic, amidine, positively charged amine'),
    ('HIS80', 'CHARGED_POS', 3.0, 97.80, 1.0, 'Metal coord triad - His1',
     'Metal chelator: hydroxamic acid, thiosemicarbazone'),
    ('ASP82', 'CHARGED_NEG', 3.0, 96.66, 1.0, 'Metal coord triad - Asp bridge',
     'Bidentate chelator targeting Zn2+ coordination sphere'),
    ('HIS83', 'CHARGED_POS', 3.0, 96.79, 1.0, 'Metal coord triad - His2',
     'Metal chelator: catechol, 8-hydroxyquinoline'),
]

print(f'  {"Residue":<8} {"Property":<14} {"HS":>4} {"pLDDT":>7} {"Cons":>6}  {"Role":<28} Drug Strategy')
print('  ' + '-'*100)
for res, prop, hs, pl, cv, role, drug in rows:
    print(f'  {res:<8} {prop:<14} {hs:>4.1f} {pl:>7.2f} {cv:>6.3f}  {role:<28} {drug}')

print()
print('  PHARMACOPHORE DESIGN:')
print('  The 6 residues form two functional groups:')
print()
print('  GROUP 1 - Charged anchors (GLU6, ARG78):')
print('    -> Electrostatic interactions with NSP14 surface')
print('    -> Drug needs both negative and positive charged groups')
print('    -> Peptidomimetic spanning GLU6 to ARG78 region')
print()
print('  GROUP 2 - Metal triad (HIS80-ASP82-HIS83) + aromatic (PHE68):')
print('    -> Zn2+ coordination site - highest priority sub-target')
print('    -> Metal chelating scaffold with aromatic component')
print('    -> PHE68 provides flat surface for aromatic docking')
print()
print('  COMBINED STRATEGY:')
print('  Bifunctional molecule = metal chelator (targeting HIS80-ASP82-HIS83)')
print('                        + aromatic group (anchoring at PHE68)')
print('                        + charged tail (competing with GLU6 or ARG78)')
""".strip()))

nb.cells = cells
path = Path.home() / 'projects/coronavirus-rtc-discovery/RTC_Hotspot_Deep_Analysis.ipynb'
nbf.write(nb, str(path))
print(f'Notebook written: {path}')
