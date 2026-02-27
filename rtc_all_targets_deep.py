from pathlib import Path
import nbformat as nbf

nb = nbf.v4.new_notebook()
cells = []

# ═══════════════════════════════════════════════════════════════
# CELL 1 — Imports and paths
# ═══════════════════════════════════════════════════════════════
cells.append(nbf.v4.new_code_cell("""
import warnings
import numpy as np
import pandas as pd
import py3Dmol
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from pathlib import Path
warnings.filterwarnings('ignore')

PROJECT  = Path.home() / 'projects/coronavirus-rtc-discovery'
STRUCT   = PROJECT / '01-target-identification/results/structures/alphafold3'
IFACE    = PROJECT / '01-target-identification/results/interface_analysis_v2'
CONS_DIR = PROJECT / '01-target-identification/results/conservation/scores'
VIZ_OUT  = PROJECT / '01-target-identification/results/visualizations'
VIZ_OUT.mkdir(parents=True, exist_ok=True)

TARGETS = {
    'NSP10_NSP14': ('NSP10','NSP14','A','B'),
    'NSP12_NSP13': ('NSP12','NSP13','A','B'),
    'NSP12_NSP7':  ('NSP12','NSP7', 'A','B'),
    'NSP12_NSP9':  ('NSP12','NSP9', 'A','B'),
    'NSP8_NSP7':   ('NSP8', 'NSP7', 'A','B'),
}

PROP_COLOR = {
    'CHARGED_POS':'#E63946',
    'CHARGED_NEG':'#4A90D9',
    'AROMATIC':   '#9B5DE5',
    'HYDROPHOBIC':'#F4A261',
    'POLAR':      '#2A9D8F',
    'OTHER':      '#ADB5BD',
}

HBOND_ATOMS = {
    'GLU':['OE1','OE2'],'ASP':['OD1','OD2'],
    'ARG':['NH1','NH2','NE'],'LYS':['NZ'],
    'HIS':['ND1','NE2'],'TYR':['OH'],
    'SER':['OG'],'THR':['OG1'],
    'ASN':['OD1','ND2'],'GLN':['OE1','NE2'],
    'PHE':[],'TRP':[],'ALA':[],'VAL':[],
    'LEU':[],'ILE':[],'MET':[],'PRO':[],
}

print('Paths OK')
for t in TARGETS:
    cif = STRUCT / t / f'{t}_best_model.cif'
    print(f'  {"OK" if cif.exists() else "MISSING"}  {t}')
""".strip()))

# ═══════════════════════════════════════════════════════════════
# CELL 2 — CIF parser
# ═══════════════════════════════════════════════════════════════
cells.append(nbf.v4.new_code_cell("""
def parse_cif(cif_path):
    atoms, headers, in_atom = [], [], False
    with open(cif_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('_atom_site.'):
                headers.append(s.replace('_atom_site.',''))
                in_atom = True
                continue
            if in_atom:
                if s.startswith('#') or s.startswith('_') or not s:
                    continue
                parts = s.split()
                if parts and parts[0] in ('ATOM','HETATM') and len(parts)>=len(headers)>0:
                    atoms.append(dict(zip(headers,parts[:len(headers)])))
    df = pd.DataFrame(atoms)
    if df.empty:
        return df
    renames = {
        'label_asym_id':'chain','auth_asym_id':'chain',
        'label_seq_id':'resseq','auth_seq_id':'resseq',
        'label_comp_id':'resname','label_atom_id':'atom_name',
        'Cartn_x':'x','Cartn_y':'y','Cartn_z':'z',
        'B_iso_or_equiv':'plddt',
    }
    for old,new in renames.items():
        if old in df.columns and new not in df.columns:
            df[new] = df[old]
    for c in ['x','y','z','plddt']:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c],errors='coerce')
    if 'resseq' in df.columns:
        df['resseq'] = pd.to_numeric(df['resseq'],errors='coerce').astype('Int64')
    return df

def to_pdb(df):
    lines = []
    for i,r in enumerate(df.itertuples(),1):
        try:
            atom = str(getattr(r,'atom_name','CA')).ljust(4)[:4]
            res  = str(getattr(r,'resname',  'UNK')).ljust(3)[:3]
            ch   = str(getattr(r,'chain',    'A'))[:1]
            seq  = int(getattr(r,'resseq',   1))
            x,y,z = float(r.x),float(r.y),float(r.z)
            b    = float(getattr(r,'plddt',  50))
            elem = str(getattr(r,'type_symbol','C'))[:2].strip().rjust(2)
            lines.append(
                f'ATOM  {i:5d} {atom} {res} {ch}{seq:4d}    '
                f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}          {elem}\\n')
        except:
            pass
    return ''.join(lines)

def classify_contact(resname):
    cp=['LYS','ARG','HIS']; cn=['ASP','GLU']
    ar=['PHE','TYR','TRP']; hp=['ALA','VAL','LEU','ILE','MET','PRO']
    po=['SER','THR','ASN','GLN','CYS']
    if resname in cp: return 'CHARGED_POS','#E63946'
    if resname in cn: return 'CHARGED_NEG','#4A90D9'
    if resname in ar: return 'AROMATIC',   '#9B5DE5'
    if resname in hp: return 'HYDROPHOBIC','#F4A261'
    if resname in po: return 'POLAR',      '#2A9D8F'
    return 'OTHER','#ADB5BD'

def get_contacts(atoms, chain, resseq, partner_chain, cutoff=5.0):
    t_atoms = atoms[(atoms.chain==chain)&(atoms.resseq==resseq)][['x','y','z']].dropna().values
    p_atoms = atoms[atoms.chain==partner_chain][['chain','resseq','resname','atom_name','x','y','z']].dropna()
    contacts = []
    for _,pa in p_atoms.iterrows():
        px,py,pz = float(pa.x),float(pa.y),float(pa.z)
        for tx,ty,tz in t_atoms:
            dist = ((px-tx)**2+(py-ty)**2+(pz-tz)**2)**0.5
            if dist <= cutoff:
                contacts.append({'chain':pa.chain,'resseq':int(pa.resseq),
                                 'resname':pa.resname,'atom_name':pa.atom_name,
                                 'distance':round(dist,2)})
                break
    if not contacts:
        return pd.DataFrame()
    df = pd.DataFrame(contacts).sort_values('distance').drop_duplicates(subset=['resseq'])
    return df.sort_values('distance').reset_index(drop=True)

def find_hbonds(atoms, chain1, res1, chain2, res2):
    r1n = atoms[(atoms.chain==chain1)&(atoms.resseq==res1)].resname.values
    r2n = atoms[(atoms.chain==chain2)&(atoms.resseq==res2)].resname.values
    if len(r1n)==0 or len(r2n)==0: return []
    a1s = HBOND_ATOMS.get(r1n[0],[])
    a2s = HBOND_ATOMS.get(r2n[0],[])
    if not a1s or not a2s: return []
    hbonds = []
    for a1 in a1s:
        p1 = atoms[(atoms.chain==chain1)&(atoms.resseq==res1)&(atoms.atom_name==a1)][['x','y','z']].dropna()
        if p1.empty: continue
        x1,y1,z1 = float(p1.x.values[0]),float(p1.y.values[0]),float(p1.z.values[0])
        for a2 in a2s:
            p2 = atoms[(atoms.chain==chain2)&(atoms.resseq==res2)&(atoms.atom_name==a2)][['x','y','z']].dropna()
            if p2.empty: continue
            x2,y2,z2 = float(p2.x.values[0]),float(p2.y.values[0]),float(p2.z.values[0])
            dist = ((x1-x2)**2+(y1-y2)**2+(z1-z2)**2)**0.5
            if dist <= 3.5:
                hbonds.append({'res1':f'{r1n[0]}{res1}','atom1':a1,
                               'res2':f'{r2n[0]}{res2}','atom2':a2,
                               'distance':round(dist,2),
                               'x1':x1,'y1':y1,'z1':z1,
                               'x2':x2,'y2':y2,'z2':z2})
    return hbonds

print('All helper functions ready')
""".strip()))

# ═══════════════════════════════════════════════════════════════
# CELL 3 — Load all target data
# ═══════════════════════════════════════════════════════════════
cells.append(nbf.v4.new_code_cell("""
DATA = {}
for target, (nsp_a, nsp_b, ch_a, ch_b) in TARGETS.items():
    cif  = STRUCT / target / f'{target}_best_model.cif'
    atoms = parse_cif(cif)
    pdb   = to_pdb(atoms)
    hs_df = pd.read_csv(IFACE / target / 'hotspots_8A.csv')
    cv_df = pd.read_csv(IFACE / target / 'hotspots_conserved.csv')
    mut_df= pd.read_csv(IFACE / target / 'mutations_8A.csv')
    DATA[target] = {
        'atoms': atoms, 'pdb': pdb,
        'hs':    hs_df, 'cv':  cv_df, 'mut': mut_df,
        'nsp_a': nsp_a, 'nsp_b': nsp_b,
        'ch_a':  ch_a,  'ch_b': ch_b,
    }

CONS = {
    'NSP10': pd.read_csv(CONS_DIR/'NSP10_conservation.csv'),
    'NSP12': pd.read_csv(CONS_DIR/'NSP12_conservation.csv'),
    'NSP13': pd.read_csv(CONS_DIR/'NSP13_conservation.csv'),
    'NSP7':  pd.read_csv(CONS_DIR/'NSP7_conservation.csv'),
    'NSP8':  pd.read_csv(CONS_DIR/'NSP8_conservation.csv'),
    'NSP9':  pd.read_csv(CONS_DIR/'NSP9_conservation.csv'),
    'NSP14': pd.read_csv(CONS_DIR/'NSP14_conservation.csv'),
}

print('All data loaded')
print()
print(f'{"Target":<20} {"Hotspots":>9} {"Conserved":>10} {"Primary(>=0.9)":>15}')
print('-'*56)
for t in TARGETS:
    cv = DATA[t]['cv']
    hs = DATA[t]['hs']
    n_primary = len(cv[cv.conservation>=0.9])
    print(f'{t:<20} {len(hs):>9} {len(cv):>10} {n_primary:>15}')
""".strip()))

# ═══════════════════════════════════════════════════════════════
# CELL 4 — Universal deep analysis function
# ═══════════════════════════════════════════════════════════════
cells.append(nbf.v4.new_code_cell("""
DRUG_NOTES = {
    'CHARGED_NEG': {
        'role':  'Electrostatic anchor (negative)',
        'drug':  'H-bond donor, positively charged group, guanidinium mimic',
        'risk':  'Moderate - charged residues sometimes substituted conservatively',
    },
    'CHARGED_POS': {
        'role':  'Electrostatic anchor (positive)',
        'drug':  'H-bond acceptor, negatively charged warhead, carboxylate mimic',
        'risk':  'Moderate - charge essential but polarity might swap',
    },
    'AROMATIC': {
        'role':  'Aromatic/hydrophobic anchor',
        'drug':  'Flat aromatic ring (benzene, naphthalene, indole, imidazole)',
        'risk':  'Low - aromatic packing geometry highly constrained',
    },
    'HYDROPHOBIC': {
        'role':  'Hydrophobic core packing',
        'drug':  'Hydrophobic groups (alkyl chains, aliphatic rings)',
        'risk':  'Higher - hydrophobic residues can substitute each other',
    },
    'POLAR': {
        'role':  'Hydrogen bond donor/acceptor',
        'drug':  'H-bond donor or acceptor matching polar geometry',
        'risk':  'Moderate - polar contacts important for specificity',
    },
}

def deep_analysis(target, chain, resseq, w=920, h=560):
    d      = DATA[target]
    atoms  = d['atoms']
    pdb    = d['pdb']
    hs_df  = d['hs']
    cv_df  = d['cv']
    nsp_a  = d['nsp_a']
    nsp_b  = d['nsp_b']

    row = cv_df[(cv_df.chain==chain)&(cv_df.resseq==resseq)]
    if row.empty:
        print(f'Residue {chain}:{resseq} not found in {target}')
        return None
    r = row.iloc[0]

    resname  = r.resname
    prop     = r.property
    hs_score = r.hotspot_score
    plddt    = r.plddt
    cons_val = r.conservation if not pd.isna(r.conservation) else 0.0
    nsp      = r.nsp
    partner_chain = 'B' if chain=='A' else 'A'
    partner_nsp   = nsp_b if chain=='A' else nsp_a
    notes    = DRUG_NOTES.get(prop, DRUG_NOTES['OTHER'] if 'OTHER' in DRUG_NOTES else {})

    contacts = get_contacts(atoms, chain, resseq, partner_chain, cutoff=5.0)

    all_hbonds = []
    for _,c in contacts.iterrows():
        hb = find_hbonds(atoms, chain, resseq, partner_chain, int(c.resseq))
        all_hbonds.extend(hb)

    res_atoms = atoms[(atoms.chain==chain)&(atoms.resseq==resseq)][['x','y','z']].dropna()
    cx = float(res_atoms.x.mean()) if not res_atoms.empty else 0
    cy = float(res_atoms.y.mean()) if not res_atoms.empty else 0
    cz = float(res_atoms.z.mean()) if not res_atoms.empty else 0

    print('='*65)
    print(f'  {target}  |  {nsp}:{resname}{resseq}  |  Chain {chain}')
    print('='*65)
    print(f'  Property      : {prop}')
    print(f'  Hotspot score : {hs_score}  (max 3.0)')
    print(f'  pLDDT         : {plddt:.2f}  (>90 = very high confidence)')
    print(f'  Conservation  : {cons_val:.3f}  (1.0 = identical across all species)')
    print(f'  Priority score: {r.priority_score:.3f}')
    print()
    print(f'  Role          : {notes.get("role","N/A")}')
    print(f'  Drug strategy : {notes.get("drug","N/A")}')
    print(f'  Mutation risk : {notes.get("risk","N/A")}')
    print()
    print(f'  Contacts with {partner_nsp} within 5A ({len(contacts)} residues):')
    for _,c in contacts.iterrows():
        ctype,_ = classify_contact(c.resname)
        print(f'    {partner_nsp}:{c.resname}{int(c.resseq):3d}  {c.distance:.2f}A  [{ctype}]')
    print()
    print(f'  H-bonds found : {len(all_hbonds)}')
    for hb in all_hbonds:
        print(f'    {hb["res1"]}:{hb["atom1"]} --- {hb["res2"]}:{hb["atom2"]}  {hb["distance"]:.2f}A')

    # ── 3D VIEW ───────────────────────────────────────────────
    v = py3Dmol.view(width=w, height=h)
    v.addModel(pdb,'pdb')

    # Faint complex background
    v.setStyle({'chain':'A'},{'cartoon':{'color':'#C0D0E0','opacity':0.18}})
    v.setStyle({'chain':'B'},{'cartoon':{'color':'#C0E0C0','opacity':0.18}})

    # All interface residues thin yellow
    for _,hr in hs_df.iterrows():
        v.addStyle({'chain':hr.chain,'resi':int(hr.resseq)},
                   {'stick':{'color':'#FFD700','radius':0.1}})

    # Contact residues on partner — colored by property
    if not contacts.empty:
        for _,c in contacts.iterrows():
            ctype,ccol = classify_contact(c.resname)
            v.addStyle({'chain':partner_chain,'resi':int(c.resseq)},
                       {'stick':  {'color':ccol,'radius':0.28},
                        'cartoon':{'color':ccol}})
            v.addLabel(f'{c.resname}{int(c.resseq)}',
                       {'position':{'chain':partner_chain,'resi':int(c.resseq),'atom':'CA'},
                        'backgroundColor':ccol,'fontColor':'white',
                        'fontSize':11,'showBackground':True,'backgroundOpacity':0.78})

    # H-bond lines
    for hb in all_hbonds:
        v.addCylinder({'start':{'x':hb['x1'],'y':hb['y1'],'z':hb['z1']},
                       'end':  {'x':hb['x2'],'y':hb['y2'],'z':hb['z2']},
                       'radius':0.07,'color':'#00FFFF','dashed':True})

    # The hotspot residue — large sphere
    main_col = PROP_COLOR.get(prop,'#FF0000')
    v.addStyle({'chain':chain,'resi':resseq},
               {'sphere':{'color':main_col,'radius':1.0},
                'stick': {'color':main_col,'radius':0.5}})
    v.addLabel(f'{resname}{resseq}',
               {'position':{'chain':chain,'resi':resseq,'atom':'CA'},
                'backgroundColor':main_col,'fontColor':'white',
                'fontSize':14,'showBackground':True,'backgroundOpacity':0.95})

    v.zoomTo({'chain':chain,'resi':resseq})
    return v

print('deep_analysis() ready')
""".strip()))

# ═══════════════════════════════════════════════════════════════
# TARGET SECTIONS — one markdown + cells per target
# ═══════════════════════════════════════════════════════════════


TARGETS = {
    'NSP10_NSP14': ('NSP10','NSP14','A','B'),
    'NSP12_NSP13': ('NSP12','NSP13','A','B'),
    'NSP12_NSP7':  ('NSP12','NSP7', 'A','B'),
    'NSP12_NSP9':  ('NSP12','NSP9', 'A','B'),
    'NSP8_NSP7':   ('NSP8', 'NSP7', 'A','B'),
}

TARGET_HOTSPOTS = {
    'NSP10_NSP14': [
        ('A',6,  'GLU6  - Electrostatic anchor'),
        ('A',68, 'PHE68 - Aromatic anchor'),
        ('A',78, 'ARG78 - Electrostatic anchor'),
        ('A',80, 'HIS80 - Metal coordination triad'),
        ('A',82, 'ASP82 - Metal coordination bridge'),
        ('A',83, 'HIS83 - Metal coordination triad'),
        ('B',13, 'LYS13 - NSP14 charged contact'),
        ('B',9,  'LYS9  - NSP14 charged contact'),
        ('B',26, 'HIS26 - NSP14 charged contact'),
        ('B',41, 'ASP41 - NSP14 moderately conserved'),
        ('B',10, 'ASP10 - NSP14 moderately conserved'),
    ],
    'NSP12_NSP13': [
        ('B',93,  'TYR93  - Fully conserved allosteric anchor'),
        ('A',291, 'ASP291 - NSP12 electrostatic contact'),
        ('A',735, 'ARG735 - NSP12 electrostatic contact'),
        ('A',736, 'ASP736 - NSP12 electrostatic contact'),
        ('A',303, 'ASP303 - NSP12 moderately conserved'),
        ('B',253, 'TYR253 - NSP13 aromatic contact'),
        ('A',362, 'HIS362 - NSP12 charged contact'),
        ('B',365, 'GLU365 - NSP13 charged contact'),
        ('B',392, 'ARG392 - NSP13 charged contact'),
        ('B',394, 'LYS394 - NSP13 charged contact'),
    ],
    'NSP12_NSP7': [
        ('A',2,   'LYS2   - NSP12 N-terminal contact'),
        ('A',36,  'HIS36  - NSP12 charged contact'),
        ('A',29,  'TRP29  - NSP12 aromatic anchor'),
        ('A',23,  'GLU23  - NSP12 moderately conserved'),
        ('B',431, 'GLU431 - NSP7 charged contact'),
        ('B',445, 'ASP445 - NSP7 charged contact'),
        ('B',411, 'LYS411 - NSP7 charged contact'),
        ('B',551, 'LYS551 - NSP7 charged contact'),
        ('B',436, 'GLU436 - NSP7 charged contact'),
        ('B',430, 'LYS430 - NSP7 charged contact'),
        ('B',438, 'LYS438 - NSP7 charged contact'),
        ('B',415, 'PHE415 - NSP7 aromatic cluster'),
        ('B',442, 'PHE442 - NSP7 aromatic cluster'),
        ('B',429, 'PHE429 - NSP7 aromatic cluster'),
        ('B',440, 'PHE440 - NSP7 aromatic cluster'),
    ],
    'NSP12_NSP9': [
        ('A',36,  'ASP36  - NSP12 electrostatic contact'),
        ('A',291, 'ASP291 - NSP12 electrostatic contact'),
        ('A',733, 'ARG733 - NSP12 electrostatic contact'),
        ('A',221, 'ASP221 - NSP12 electrostatic contact'),
        ('A',40,  'ASP40  - NSP12 moderately conserved'),
        ('A',38,  'TYR38  - NSP12 aromatic contact'),
        ('B',99,  'ARG99  - NSP9 electrostatic contact'),
        ('B',75,  'PHE75  - NSP9 aromatic contact'),
        ('B',3,   'GLU3   - NSP9 electrostatic contact'),
    ],
    'NSP8_NSP7': [
        ('B',5,   'ASP5   - NSP7 electrostatic contact'),
        ('B',51,  'LYS51  - NSP7 electrostatic contact'),
        ('B',74,  'GLU74  - NSP7 electrostatic contact'),
        ('B',50,  'GLU50  - NSP7 moderately conserved'),
        ('B',49,  'PHE49  - NSP7 aromatic contact'),
        ('B',2,   'LYS2   - NSP7 N-terminal contact'),
        ('A',92,  'PHE92  - NSP8 aromatic contact'),
        ('A',111, 'ARG111 - NSP8 electrostatic anchor'),
    ],
}

TARGET_DESCRIPTIONS = {
    'NSP10_NSP14': (
        'NSP10-NSP14 Interface — PRIMARY TARGET\n'
        'Druggability: 10/10 | 6 fully conserved hotspots | Pan-coronavirus pharmacophore\n'
        'NSP10 activates NSP14 exonuclease. Without this interaction, NSP14 cannot proofread\n'
        'the viral genome, causing lethal error accumulation. ALL NSP10 hotspots conservation=1.0.'
    ),
    'NSP12_NSP13': (
        'NSP12-NSP13 Interface — SECONDARY TARGET\n'
        'Druggability: 8.33/10 | 1 fully conserved hotspot (TYR93)\n'
        'NSP13 helicase must associate with NSP12 polymerase to unwind RNA ahead of replication.\n'
        'TYR93 is the allosteric stalk anchor. Strategy: conformational trap inhibitor.'
    ),
    'NSP12_NSP7': (
        'NSP12-NSP7 Interface — TERTIARY TARGET\n'
        'Druggability: 9.80/10 | No fully conserved hotspots but dense aromatic cluster\n'
        'NSP7 enhances NSP12 polymerase processivity. Notable: 4x PHE aromatic cluster on NSP7\n'
        '(PHE415, PHE429, PHE440, PHE442) — rare aromatic patch ideal for flat drug molecules.'
    ),
    'NSP12_NSP9': (
        'NSP12-NSP9 Interface — NOVEL TARGET\n'
        'Druggability: 8.80/10 | No fully conserved hotspots\n'
        'NSP9 interacts with NSP12 at a shallow electrostatic interface.\n'
        'Understudied interaction — no existing antivirals target this site.'
    ),
    'NSP8_NSP7': (
        'NSP8-NSP7 Interface — PROCESSIVITY TARGET\n'
        'Druggability: 8.67/10 | No fully conserved hotspots\n'
        'Charge-asymmetric interface: hydrophobic NSP8 surface meets charged NSP7 face.\n'
        'ARG111 on NSP8 is the key electrostatic anchor for the charged NSP7 approach.'
    ),
}

for target, hotspot_list in TARGET_HOTSPOTS.items():
    nsp_a = TARGETS[target][0]
    nsp_b = TARGETS[target][1]
    desc  = TARGET_DESCRIPTIONS[target]

    # Target header
    cells.append(nbf.v4.new_markdown_cell(
        f'---\n# {target.replace("_","-")}\n```\n{desc}\n```'
    ))

    # Overview 3D — full target hotspot view
    cells.append(nbf.v4.new_markdown_cell('## Overview — Full Interface'))
    cells.append(nbf.v4.new_code_cell(f"""
target = '{target}'
d      = DATA[target]
atoms  = d['atoms']
pdb    = d['pdb']
hs_df  = d['hs']
cv_df  = d['cv']

v = py3Dmol.view(width=940, height=560)
v.addModel(pdb,'pdb')
v.setStyle({{'chain':'A'}},{{'cartoon':{{'color':'#4A90D9','opacity':0.6}}}})
v.setStyle({{'chain':'B'}},{{'cartoon':{{'color':'#50C878','opacity':0.6}}}})

for _,r in hs_df.iterrows():
    col = '#FFD700'
    if r.hotspot_score >= 2.5:
        col = '#FF00FF'
    v.addStyle({{'chain':r.chain,'resi':int(r.resseq)}},
               {{'stick':{{'color':col,'radius':0.18}},
                'cartoon':{{'color':col}}}})

primary = cv_df[cv_df.conservation >= 0.9]
for _,r in primary.iterrows():
    col = PROP_COLOR.get(r.property,'#FF0000')
    v.addStyle({{'chain':r.chain,'resi':int(r.resseq)}},
               {{'sphere':{{'color':col,'radius':0.9}},
                'stick':{{'color':col,'radius':0.4}}}})
    v.addLabel(f'{{r.resname}}{{int(r.resseq)}}',
               {{'position':{{'chain':r.chain,'resi':int(r.resseq),'atom':'CA'}},
                'backgroundColor':col,'fontColor':'white',
                'fontSize':12,'showBackground':True,'backgroundOpacity':0.88}})
v.zoomTo()
print(f'{{target}} overview | yellow=interface | magenta=hotspots | colored spheres=conserved')
v.show()
""".strip()))

    # Conservation bar chart for this target
    cells.append(nbf.v4.new_markdown_cell('## Hotspot Conservation and Priority Scores'))
    cells.append(nbf.v4.new_code_cell(f"""
target = '{target}'
cv_df  = DATA[target]['cv'].sort_values('priority_score', ascending=False)

fig, axes = plt.subplots(1, 3, figsize=(18, max(5, len(cv_df)*0.35+2)))
fig.suptitle(f'{{target.replace("_","-")}} - Hotspot Analysis', fontsize=13, fontweight='bold')

labels = [f'{{r.resname}}{{int(r.resseq)}}\\n({{r.nsp}})' for _,r in cv_df.iterrows()]
colors = ['#FF0000' if c>=1.0 else '#FF8C00' if c>=0.7 else '#FFD700' if c>=0.4 else '#CCCCCC'
          for c in cv_df.conservation.fillna(0)]

ax = axes[0]
bars = ax.barh(labels, cv_df.priority_score, color=colors, edgecolor='white')
ax.axvline(2.5, color='red', ls='--', lw=2, label='Primary threshold')
ax.set_xlabel('Priority Score'); ax.set_title('A) Priority Score', fontweight='bold')
ax.legend(fontsize=9); ax.grid(True, alpha=0.3, axis='x')
for bar,val in zip(bars, cv_df.priority_score):
    ax.text(val+0.02, bar.get_y()+bar.get_height()/2,
            f'{{val:.2f}}', va='center', fontsize=8)

ax = axes[1]
pcols = ['#1F4E79' if p>=90 else '#F4A261' if p>=70 else '#E63946'
         for p in cv_df.plddt]
ax.barh(labels, cv_df.plddt, color=pcols, edgecolor='white')
ax.axvline(90, color='gold', ls='--', lw=2, label='High confidence')
ax.set_xlim(60, 101); ax.set_xlabel('pLDDT')
ax.set_title('B) AlphaFold3 Confidence', fontweight='bold')
ax.legend(fontsize=9); ax.grid(True, alpha=0.3, axis='x')

ax = axes[2]
cons_vals = cv_df.conservation.fillna(0)
ccols = ['#FF0000' if c>=1.0 else '#FF8C00' if c>=0.7 else '#FFD700' if c>=0.4 else '#CCCCCC'
         for c in cons_vals]
bars = ax.barh(labels, cons_vals, color=ccols, edgecolor='white')
ax.axvline(1.0, color='red',    ls='--', lw=2, label='Fully conserved')
ax.axvline(0.7, color='orange', ls='--', lw=2, label='Highly conserved')
ax.set_xlim(0, 1.15); ax.set_xlabel('Conservation')
ax.set_title('C) Conservation Score', fontweight='bold')
ax.legend(fontsize=9); ax.grid(True, alpha=0.3, axis='x')

plt.tight_layout()
out = VIZ_OUT / f'{{target}}_hotspot_analysis.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {{out}}')
plt.show()
""".strip()))

    # Conservation profile on NSP curve
    cells.append(nbf.v4.new_markdown_cell('## Conservation Profiles on NSP Sequence'))
    cells.append(nbf.v4.new_code_cell(f"""
target = '{target}'
cv_df  = DATA[target]['cv']
nsp_a, nsp_b = '{TARGETS[target][0]}', '{TARGETS[target][1]}'

nsps_to_plot = []
for nsp in [nsp_a, nsp_b]:
    if nsp in CONS:
        nsps_to_plot.append(nsp)

fig, axes = plt.subplots(len(nsps_to_plot), 1,
                          figsize=(16, 5*len(nsps_to_plot)))
if len(nsps_to_plot)==1:
    axes = [axes]
fig.suptitle(f'{{target.replace("_","-")}} - Conservation Profiles', fontsize=13, fontweight='bold')

nsp_colors = {{nsp_a:'#4A90D9', nsp_b:'#50C878'}}
for ax, nsp in zip(axes, nsps_to_plot):
    cons = CONS[nsp]
    col  = nsp_colors.get(nsp, '#888888')
    ax.fill_between(cons.ref_position, cons.conservation, alpha=0.2, color=col)
    ax.plot(cons.ref_position, cons.conservation, color=col, lw=1.5)
    ax.axhline(0.9, color='gold',   ls='--', lw=2,   label='Fully conserved (>=0.9)')
    ax.axhline(0.7, color='orange', ls='--', lw=1.5, label='Highly conserved (>=0.7)', alpha=0.7)

    nsp_hs = cv_df[cv_df.nsp==nsp]
    for _,r in nsp_hs.iterrows():
        pos = int(r.resseq)
        sub = cons[cons.ref_position==pos]
        cv_val = float(sub.conservation.values[0]) if not sub.empty else 0
        mc = '#FF0000' if r.conservation>=1.0 else '#FF8C00' if r.conservation>=0.7 else '#FF00FF'
        ax.axvline(pos, color=mc, ls='-', lw=2, alpha=0.8)
        ax.scatter([pos],[cv_val],color=mc,s=80,zorder=5)
        ax.text(pos, cv_val+0.05, f'{{r.resname}}{{pos}}',
                ha='center', fontsize=8, color=mc, fontweight='bold')

    ax.set_ylim(-0.05, 1.2)
    ax.set_ylabel('Conservation', fontsize=10)
    ax.set_xlabel('Residue position', fontsize=10)
    ax.set_title(f'{{nsp}} conservation profile', fontsize=11, fontweight='bold')
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(True, alpha=0.3, axis='y')

plt.tight_layout()
out = VIZ_OUT / f'{{target}}_conservation_profiles.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {{out}}')
plt.show()
""".strip()))

    # Contact network heatmap
    cells.append(nbf.v4.new_markdown_cell('## Contact Network Heatmap'))
    cells.append(nbf.v4.new_code_cell(f"""
target  = '{target}'
d       = DATA[target]
atoms   = d['atoms']
cv_df   = d['cv']
nsp_a, nsp_b = d['nsp_a'], d['nsp_b']

all_contacts = {{}}
all_partner  = set()

for _,r in cv_df.iterrows():
    partner = 'B' if r.chain=='A' else 'A'
    c = get_contacts(atoms, r.chain, int(r.resseq), partner, cutoff=8.0)
    key = f'{{r.resname}}{{int(r.resseq)}}'
    all_contacts[key] = {{}}
    for _,cr in c.iterrows():
        pkey = f'{{cr.resname}}{{int(cr.resseq)}}'
        all_contacts[key][pkey] = cr.distance
        all_partner.add(pkey)

hs_list = [f'{{r.resname}}{{int(r.resseq)}}' for _,r in cv_df.iterrows()]
pr_list = sorted(all_partner, key=lambda x: int(''.join(filter(str.isdigit,x))))

matrix = np.full((len(hs_list), len(pr_list)), np.nan)
for i,hs in enumerate(hs_list):
    for j,pr in enumerate(pr_list):
        if pr in all_contacts.get(hs,{{}}):
            matrix[i,j] = all_contacts[hs][pr]

fig, ax = plt.subplots(figsize=(max(12,len(pr_list)*0.45), max(5,len(hs_list)*0.45)))
cmap = plt.cm.RdYlGn_r
cmap.set_bad('#F0F0F0')
im = ax.imshow(matrix, cmap=cmap, vmin=3.0, vmax=8.0, aspect='auto')
ax.set_xticks(range(len(pr_list))); ax.set_xticklabels(pr_list, rotation=90, fontsize=8)
ax.set_yticks(range(len(hs_list))); ax.set_yticklabels(hs_list, fontsize=9)
for i in range(len(hs_list)):
    for j in range(len(pr_list)):
        if not np.isnan(matrix[i,j]):
            ax.text(j,i,f'{{matrix[i,j]:.1f}}',ha='center',va='center',fontsize=7,
                    color='white' if matrix[i,j]<5 else 'black')
plt.colorbar(im, ax=ax, label='Distance (A)')
ax.set_title(f'{{target.replace("_","-")}} Contact Distance Heatmap (8A cutoff)',
             fontsize=12, fontweight='bold')
ax.set_ylabel(f'{{nsp_a}}/{{nsp_b}} hotspot residues')
ax.set_xlabel('Partner contacting residues')
plt.tight_layout()
out = VIZ_OUT / f'{{target}}_contact_heatmap.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {{out}}')
plt.show()
""".strip()))

    # Individual hotspot deep dives
    cells.append(nbf.v4.new_markdown_cell('## Individual Hotspot Deep Dives'))
    for chain, resseq, label in hotspot_list:
        cells.append(nbf.v4.new_markdown_cell(f'### {label}'))
        cells.append(nbf.v4.new_code_cell(
            f"v = deep_analysis('{target}', '{chain}', {resseq})\nif v: v.show()"
        ))

    # H-bond network 3D
    cells.append(nbf.v4.new_markdown_cell('## Full H-Bond Network — 3D View'))
    cells.append(nbf.v4.new_code_cell(f"""
target = '{target}'
d      = DATA[target]
atoms  = d['atoms']
pdb    = d['pdb']
hs_df  = d['hs']
cv_df  = d['cv']

all_hbonds = []
partner_shown = set()
for _,r in cv_df.iterrows():
    partner = 'B' if r.chain=='A' else 'A'
    contacts = get_contacts(atoms, r.chain, int(r.resseq), partner, cutoff=6.0)
    for _,c in contacts.iterrows():
        hb = find_hbonds(atoms, r.chain, int(r.resseq), partner, int(c.resseq))
        all_hbonds.extend(hb)
        partner_shown.add((partner, int(c.resseq)))

v = py3Dmol.view(width=940, height=580)
v.addModel(pdb,'pdb')
v.setStyle({{'chain':'A'}},{{'cartoon':{{'color':'#C0D0E0','opacity':0.18}}}})
v.setStyle({{'chain':'B'}},{{'cartoon':{{'color':'#C0E0C0','opacity':0.18}}}})

for _,hr in hs_df.iterrows():
    v.addStyle({{'chain':hr.chain,'resi':int(hr.resseq)}},
               {{'stick':{{'color':'#FFD700','radius':0.1}}}})

for hb in all_hbonds:
    v.addCylinder({{'start':{{'x':hb['x1'],'y':hb['y1'],'z':hb['z1']}},
                   'end':  {{'x':hb['x2'],'y':hb['y2'],'z':hb['z2']}},
                   'radius':0.07,'color':'#00FFFF','dashed':True}})

for _,r in cv_df.iterrows():
    col = PROP_COLOR.get(r.property,'#FF0000')
    v.addStyle({{'chain':r.chain,'resi':int(r.resseq)}},
               {{'sphere':{{'color':col,'radius':0.85}},
                'stick': {{'color':col,'radius':0.38}}}})
    v.addLabel(f'{{r.resname}}{{int(r.resseq)}}',
               {{'position':{{'chain':r.chain,'resi':int(r.resseq),'atom':'CA'}},
                'backgroundColor':col,'fontColor':'white',
                'fontSize':11,'showBackground':True,'backgroundOpacity':0.88}})

for pch,pres in partner_shown:
    rn = atoms[(atoms.chain==pch)&(atoms.resseq==pres)]
    resname = rn.iloc[0].get('resname','?') if not rn.empty else '?'
    _,ccol = classify_contact(resname)
    v.addStyle({{'chain':pch,'resi':pres}},
               {{'stick':{{'color':ccol,'radius':0.25}}}})

v.zoomTo()
print(f'{{target}} H-bond network | cyan=H-bonds | colored=hotspots | yellow=interface')
print(f'Total H-bonds rendered: {{len(all_hbonds)}}')
v.show()
""".strip()))

    # Electrostatic surface
    cells.append(nbf.v4.new_markdown_cell('## Electrostatic Surface'))
    cells.append(nbf.v4.new_code_cell(f"""
target = '{target}'
d      = DATA[target]
pdb    = d['pdb']
cv_df  = d['cv']
atoms  = d['atoms']

v = py3Dmol.view(width=940, height=560)
v.addModel(pdb,'pdb')

v.addSurface(py3Dmol.SES,
    {{'opacity':0.80,'colorscheme':{{'prop':'b','gradient':'rwb','min':50,'max':100}}}},
    {{'chain':'A'}})

v.setStyle({{'chain':'B'}},{{'cartoon':{{'color':'#50C878','opacity':0.55}}}})

for _,r in cv_df[cv_df.conservation>=0.9].iterrows():
    col = PROP_COLOR.get(r.property,'#FF0000')
    v.addStyle({{'chain':r.chain,'resi':int(r.resseq)}},
               {{'sphere':{{'color':col,'radius':0.9}}}})
    v.addLabel(f'{{r.resname}}{{int(r.resseq)}}',
               {{'position':{{'chain':r.chain,'resi':int(r.resseq),'atom':'CA'}},
                'backgroundColor':col,'fontColor':'white',
                'fontSize':12,'showBackground':True,'backgroundOpacity':0.9}})

v.zoomTo()
print(f'{{target}} surface | blue=high pLDDT(confident) | red=low pLDDT(flexible)')
print('Colored spheres = fully conserved hotspot residues')
v.show()
""".strip()))

    # PyMOL export
    cells.append(nbf.v4.new_markdown_cell('## PyMOL Script Export'))
    cells.append(nbf.v4.new_code_cell(f"""
target   = '{target}'
d        = DATA[target]
cv_df    = d['cv']
hs_df    = d['hs']
cif_path = str(STRUCT / target / f'{{target}}_best_model.cif')
pml_path = VIZ_OUT / f'{{target}}_hotspots.pml'

lines = [
    f'# PyMOL Script - {{target}} Hotspot Visualization',
    f'# Generated by RTC Drug Discovery Pipeline',
    f'# Author: Olivier Nsekuye | University of Liege',
    '',
    f'load {{cif_path}}, {{target}}',
    'bg_color white',
    'set ray_shadows, 0',
    'set antialias, 2',
    'hide everything',
    'show cartoon, chain A',
    'show cartoon, chain B',
    'color skyblue,   chain A',
    'color palegreen, chain B',
    '',
    '# Interface residues - yellow sticks',
]
for _,r in hs_df.iterrows():
    lines.append(f'show sticks, chain {{r.chain}} and resi {{int(r.resseq)}}')
    lines.append(f'color yellow, chain {{r.chain}} and resi {{int(r.resseq)}}')

lines += ['', '# Conserved hotspots - colored spheres']
pml_col = {{
    'CHARGED_POS':'red','CHARGED_NEG':'blue',
    'AROMATIC':'purple','HYDROPHOBIC':'orange','POLAR':'teal'
}}
for _,r in cv_df.iterrows():
    col = pml_col.get(r.property,'magenta')
    lines += [
        f'show sticks,   chain {{r.chain}} and resi {{int(r.resseq)}}',
        f'show spheres,  chain {{r.chain}} and resi {{int(r.resseq)}}',
        f'color {{col}}, chain {{r.chain}} and resi {{int(r.resseq)}}',
        f'set sphere_scale, 0.4, chain {{r.chain}} and resi {{int(r.resseq)}}',
        f'label chain {{r.chain}} and resi {{int(r.resseq)}} and name CA, "{{r.resname}}{{int(r.resseq)}}"',
    ]

lines += [
    'set label_color, black',
    'set label_size, 14',
    'set label_font_id, 7',
    'zoom all',
    'ray 2400, 1800',
    f'png {{target}}_hotspots.png, dpi=300',
]

with open(pml_path,'w') as f:
    f.write('\\n'.join(lines))
print(f'Saved: {{pml_path}}')
print(f'Run with: pymol {{pml_path}}')
""".strip()))

# ═══════════════════════════════════════════════════════════════
# FINAL CELL — Master cross-target comparison
# ═══════════════════════════════════════════════════════════════
cells.append(nbf.v4.new_markdown_cell(
    '---\n# Master Cross-Target Comparison\n'
    'All 5 targets side by side — priority scores, conservation, pLDDT, hotspot counts.'
))
cells.append(nbf.v4.new_code_cell("""
all_rows = []
for target in TARGETS:
    cv = DATA[target]['cv']
    for _,r in cv.iterrows():
        all_rows.append({
            'target':       target.replace('_','-'),
            'residue':      f'{r.resname}{int(r.resseq)}',
            'nsp':          r.nsp,
            'property':     r.property,
            'hotspot_score':r.hotspot_score,
            'plddt':        r.plddt,
            'conservation': r.conservation if not pd.isna(r.conservation) else 0.0,
            'priority':     r.priority_score,
        })

master = pd.DataFrame(all_rows).sort_values('priority', ascending=False)

fig, axes = plt.subplots(2, 2, figsize=(20, 14))
fig.suptitle('Master Cross-Target Hotspot Comparison — All 5 RTC Interfaces',
             fontsize=14, fontweight='bold')

# A: Top 20 by priority
ax = axes[0,0]
top20 = master.head(20)
labels20 = [f'{r.residue}\\n({r.target})' for _,r in top20.iterrows()]
cols20 = ['#FF0000' if c>=1.0 else '#FF8C00' if c>=0.7 else '#FFD700' if c>=0.4 else '#CCCCCC'
          for c in top20.conservation]
bars = ax.barh(labels20, top20.priority, color=cols20, edgecolor='white')
ax.axvline(2.5, color='red', ls='--', lw=2, label='Primary threshold (2.5)')
ax.set_xlabel('Priority Score')
ax.set_title('A) Top 20 Hotspots by Priority', fontweight='bold')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='x')

# B: Conservation distribution per target
ax = axes[0,1]
targets_list = [t.replace('_','-') for t in TARGETS.keys()]
for i,t in enumerate(targets_list):
    tdata = master[master.target==t].conservation
    ax.scatter([i]*len(tdata), tdata,
               alpha=0.6, s=60, c=tdata,
               cmap='RdYlGn', vmin=0, vmax=1)
ax.set_xticks(range(len(targets_list)))
ax.set_xticklabels(targets_list, rotation=30, ha='right', fontsize=9)
ax.set_ylabel('Conservation Score')
ax.set_title('B) Conservation Distribution per Target', fontweight='bold')
ax.axhline(1.0, color='red',    ls='--', lw=2, label='Fully conserved')
ax.axhline(0.7, color='orange', ls='--', lw=1.5, label='Highly conserved')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis='y')

# C: Hotspots by property per target
ax = axes[1,0]
prop_order  = ['CHARGED_POS','CHARGED_NEG','AROMATIC','HYDROPHOBIC','POLAR','OTHER']
prop_colors = ['#E63946','#4A90D9','#9B5DE5','#F4A261','#2A9D8F','#ADB5BD']
bottom = np.zeros(len(targets_list))
for prop, col in zip(prop_order, prop_colors):
    counts = [len(master[(master.target==t)&(master.property==prop)]) for t in targets_list]
    ax.bar(targets_list, counts, bottom=bottom, color=col, label=prop, edgecolor='white')
    bottom += np.array(counts)
ax.set_xticklabels(targets_list, rotation=30, ha='right', fontsize=9)
ax.set_ylabel('Count')
ax.set_title('C) Hotspot Chemical Property Distribution', fontweight='bold')
ax.legend(fontsize=8, bbox_to_anchor=(1.01,1), loc='upper left')
ax.grid(True, alpha=0.3, axis='y')

# D: pLDDT vs conservation scatter
ax = axes[1,1]
prop_col_map = {'CHARGED_POS':'#E63946','CHARGED_NEG':'#4A90D9',
                'AROMATIC':'#9B5DE5','HYDROPHOBIC':'#F4A261',
                'POLAR':'#2A9D8F','OTHER':'#ADB5BD'}
for prop in prop_order:
    sub = master[master.property==prop]
    if not sub.empty:
        ax.scatter(sub.conservation, sub.plddt,
                   c=prop_col_map[prop], s=60, alpha=0.7, label=prop)
ax.axvline(1.0, color='red',    ls='--', lw=2, alpha=0.7)
ax.axhline(90,  color='gold',   ls='--', lw=2, alpha=0.7)
ax.set_xlabel('Conservation Score')
ax.set_ylabel('pLDDT Confidence')
ax.set_title('D) Conservation vs pLDDT (all hotspots)', fontweight='bold')
ax.legend(fontsize=8, bbox_to_anchor=(1.01,1), loc='upper left')
ax.grid(True, alpha=0.3)
ax.text(0.98, 91, 'HIGH CONF\\nHIGH CONS', ha='right', fontsize=8,
        color='darkred', fontweight='bold', transform=ax.get_xaxis_transform())

plt.tight_layout()
out = VIZ_OUT / 'master_cross_target_comparison.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

cells.append(nbf.v4.new_code_cell("""
print('='*70)
print('  COMPLETE RTC INTERFACE ANALYSIS - MASTER DRUG TARGET SUMMARY')
print('='*70)
print()
for target in TARGETS:
    cv   = DATA[target]['cv']
    nsp_a,nsp_b = DATA[target]['nsp_a'], DATA[target]['nsp_b']
    prim = cv[cv.conservation>=0.9]
    mod  = cv[(cv.conservation>=0.4)&(cv.conservation<0.9)]
    var  = cv[cv.conservation<0.4]
    print(f'{target.replace("_","-")}')
    print(f'  Fully conserved (>=1.0) : {len(prim):2d} hotspots')
    print(f'  Moderately conserved    : {len(mod):2d} hotspots')
    print(f'  Variable (<0.4)         : {len(var):2d} hotspots')
    if not prim.empty:
        for _,r in prim.sort_values('priority_score',ascending=False).iterrows():
            print(f'    ★ {r.nsp}:{r.resname}{int(r.resseq):<4}  '
                  f'HS={r.hotspot_score:.1f}  pLDDT={r.plddt:.1f}  '
                  f'cons={r.conservation:.3f}  [{r.property}]')
    print()
""".strip()))

nb.cells = cells
path = Path.home() / 'projects/coronavirus-rtc-discovery/RTC_All_Targets_Deep_Analysis.ipynb'
nbf.write(nb, str(path))
print(f'Notebook written: {path}')
