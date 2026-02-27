from pathlib import Path
import nbformat as nbf

nb = nbf.v4.new_notebook()

cells = []

# ── CELL 1: Imports and paths ──────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
import warnings
import numpy as np
import pandas as pd
import py3Dmol
import matplotlib.pyplot as plt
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
    'NSP10_NSP14': ('NSP10', 'NSP14'),
    'NSP12_NSP13': ('NSP12', 'NSP13'),
    'NSP12_NSP7':  ('NSP12', 'NSP7'),
    'NSP12_NSP9':  ('NSP12', 'NSP9'),
    'NSP8_NSP7':   ('NSP8',  'NSP7'),
}

FULLY_CONSERVED = {
    'NSP10_NSP14': [('A',6),('A',68),('A',78),('A',80),('A',82),('A',83)],
    'NSP12_NSP13': [('B',93)],
}

print('Paths OK')
for t in TARGETS:
    cif = STRUCT / t / f'{t}_best_model.cif'
    print(f'  {"OK" if cif.exists() else "MISSING"}  {t}')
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


test = parse_cif(STRUCT / 'NSP10_NSP14' / 'NSP10_NSP14_best_model.cif')
print(f'Atoms parsed: {len(test)}')
print(f'Chains: {sorted(test.chain.unique())}')
print(f'Residue range: {int(test.resseq.min())} - {int(test.resseq.max())}')
""".strip()))

# ── CELL 3: Data loader ────────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
def load_hs(target, cutoff='8A', min_score=0):
    f = IFACE / target / f'hotspots_{cutoff}.csv'
    if not f.exists():
        print(f'  missing: {f}')
        return pd.DataFrame()
    df = pd.read_csv(f)
    return df[df.hotspot_score >= min_score]

def load_cv(target):
    f = IFACE / target / 'hotspots_conserved.csv'
    if not f.exists():
        return pd.DataFrame()
    return pd.read_csv(f)

def load_mut(target):
    f = IFACE / target / 'mutations_8A.csv'
    if not f.exists():
        return pd.DataFrame()
    return pd.read_csv(f)

HS  = {t: load_hs(t)  for t in TARGETS}
CV  = {t: load_cv(t)  for t in TARGETS}
MUT = {t: load_mut(t) for t in TARGETS}

print(f'{"Target":<20} {"Interface":>10} {"Hotspots>=2.5":>14}')
print('-' * 46)
for t in TARGETS:
    h = HS[t]
    n = len(h[h.hotspot_score >= 2.5]) if not h.empty else 0
    print(f'{t:<20} {len(h):>10} {n:>14}')
""".strip()))

# ── CELL 4: viz() engine ───────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
PROP_COLORS = {
    'CHARGED_POS': '#E63946',
    'CHARGED_NEG': '#4A90D9',
    'AROMATIC':    '#9B5DE5',
    'HYDROPHOBIC': '#F4A261',
    'POLAR':       '#2A9D8F',
    'OTHER':       '#ADB5BD',
}

def viz(target, mode='hotspots', w=900, h=560):
    cif = STRUCT / target / f'{target}_best_model.cif'
    if not cif.exists():
        print(f'MISSING: {cif}')
        return None
    atoms = parse_cif(cif)
    if atoms.empty:
        print(f'Parse failed: {cif}')
        return None
    pdb    = to_pdb(atoms)
    hs_df  = HS.get(target,  pd.DataFrame())
    cv_df  = CV.get(target,  pd.DataFrame())
    mut_df = MUT.get(target, pd.DataFrame())

    iface, hotspots = set(), set()
    cons_full, cons_high, high_mut = set(), set(), set()

    if not hs_df.empty:
        for _, r in hs_df.iterrows():
            iface.add((r.chain, int(r.resseq)))
            if r.hotspot_score >= 2.5:
                hotspots.add((r.chain, int(r.resseq)))

    if not cv_df.empty:
        for _, r in cv_df.iterrows():
            c = r.conservation if not pd.isna(r.conservation) else 0
            if c >= 0.9:
                cons_full.add((r.chain, int(r.resseq)))
            elif c >= 0.7:
                cons_high.add((r.chain, int(r.resseq)))

    if not mut_df.empty and 'impact_score' in mut_df.columns:
        for _, r in mut_df.iterrows():
            if r.impact_score >= 0.7:
                high_mut.add((r.chain, int(r.resseq)))

    for ch, pos in FULLY_CONSERVED.get(target, []):
        cons_full.add((ch, pos))
        hotspots.add((ch, pos))
        iface.add((ch, pos))

    v = py3Dmol.view(width=w, height=h)
    v.addModel(pdb, 'pdb')

    if mode == 'plddt':
        for ch in ('A','B'):
            v.setStyle({'chain':ch}, {'cartoon':{
                'colorscheme':{'prop':'b','gradient':'rwb','min':50,'max':100}
            }})
    elif mode == 'chemistry':
        v.setStyle({'chain':'A'}, {'cartoon':{'color':'#C8D8E8','opacity':0.35}})
        v.setStyle({'chain':'B'}, {'cartoon':{'color':'#C8E8C8','opacity':0.35}})
        if not hs_df.empty:
            for _, r in hs_df[hs_df.hotspot_score >= 1.5].iterrows():
                col = PROP_COLORS.get(r.get('property','OTHER'), '#ADB5BD')
                rad = 0.35 if r.hotspot_score >= 2.5 else 0.18
                v.addStyle({'chain':r.chain,'resi':int(r.resseq)},
                           {'stick':{'color':col,'radius':rad},
                            'cartoon':{'color':col}})
    else:
        v.setStyle({'chain':'A'}, {'cartoon':{'color':'#4A90D9','opacity':0.65}})
        v.setStyle({'chain':'B'}, {'cartoon':{'color':'#50C878','opacity':0.65}})

    if mode in ('hotspots','full'):
        for ch, res in iface - hotspots:
            v.addStyle({'chain':ch,'resi':res},
                       {'stick':{'color':'#FFD700','radius':0.14},
                        'cartoon':{'color':'#FFD700'}})
        for ch, res in hotspots - cons_full:
            v.addStyle({'chain':ch,'resi':res},
                       {'stick':{'color':'#FF00FF','radius':0.28},
                        'cartoon':{'color':'#FF00FF'}})

    if mode in ('conservation','full'):
        for ch, res in cons_high:
            v.addStyle({'chain':ch,'resi':res},
                       {'stick':{'color':'#FF8C00','radius':0.3},
                        'cartoon':{'color':'#FF8C00'}})

    if mode in ('mutations','full'):
        for ch, res in high_mut - cons_full:
            v.addStyle({'chain':ch,'resi':res},
                       {'stick':{'color':'#FA8072','radius':0.22},
                        'cartoon':{'color':'#FA8072'}})

    if mode == 'plddt':
        for ch, res in hotspots - cons_full:
            v.addStyle({'chain':ch,'resi':res},
                       {'stick':{'color':'#FF00FF','radius':0.25}})

    if mode != 'mutations':
        for ch, res in cons_full:
            v.addStyle({'chain':ch,'resi':res},
                       {'sphere':{'color':'#FF0000','radius':0.85},
                        'stick': {'color':'#FF0000','radius':0.38}})
            rn = atoms[(atoms.chain==ch)&(atoms.resseq==res)]
            resname = rn.iloc[0].get('resname','?') if not rn.empty else '?'
            v.addLabel(f'{resname}{res}',
                       {'position':{'chain':ch,'resi':res,'atom':'CA'},
                        'backgroundColor':'red','fontColor':'white',
                        'fontSize':12,'showBackground':True,
                        'backgroundOpacity':0.82})

    v.zoomTo()
    nsa, nsb = TARGETS[target]
    TITLES = {
        'hotspots':     'yellow=interface | magenta=hotspots | RED=conserved',
        'conservation': 'RED=fully conserved | orange=highly conserved',
        'mutations':    'salmon=high escape risk',
        'chemistry':    'red=charged+ | blue=charged- | purple=aromatic | orange=hydrophobic',
        'plddt':        'blue=high pLDDT | white=moderate | red=low',
        'full':         'ALL LAYERS combined',
    }
    print(f'{target}  [{mode.upper()}]')
    print(f'  Chain A={nsa}(blue) | Chain B={nsb}(green)')
    print(f'  {TITLES.get(mode,"")}')
    print(f'  Interface:{len(iface)}  Hotspots:{len(hotspots)}  Conserved:{len(cons_full)}')
    if cons_full:
        labs = []
        for ch, res in sorted(cons_full):
            rn = atoms[(atoms.chain==ch)&(atoms.resseq==res)]
            nm = rn.iloc[0].get('resname','?') if not rn.empty else '?'
            labs.append(f'{nsa if ch=="A" else nsb}:{nm}{res}')
        print(f'  Primary targets: {" | ".join(labs)}')
    return v

print('viz() ready')
print('Modes: hotspots | conservation | mutations | chemistry | plddt | full')
""".strip()))

# ── CELL 5: NSP10_NSP14 hotspots ──────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='hotspots')
v.show()
""".strip()))

# ── CELL 6: NSP10_NSP14 conservation ──────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='conservation')
v.show()
""".strip()))

# ── CELL 7: NSP10_NSP14 plddt ─────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='plddt')
v.show()
""".strip()))

# ── CELL 8: NSP10_NSP14 chemistry ─────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='chemistry')
v.show()
""".strip()))

# ── CELL 9: NSP10_NSP14 mutations ─────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='mutations')
v.show()
""".strip()))

# ── CELL 10: NSP10_NSP14 full ─────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP10_NSP14', mode='full', w=960, h=620)
v.show()
""".strip()))

# ── CELL 11: Pharmacophore zoom + docking box ──────────────────
cells.append(nbf.v4.new_code_cell("""
target = 'NSP10_NSP14'
atoms  = parse_cif(STRUCT / target / f'{target}_best_model.cif')
pdb    = to_pdb(atoms)

pharm = {
    6:  '#CC0000',
    68: '#FF4500',
    78: '#CC0000',
    80: '#FF6B00',
    82: '#CC0000',
    83: '#FF6B00',
}

ca = atoms[
    (atoms.chain == 'A') &
    (atoms.resseq.isin(list(pharm.keys()))) &
    (atoms.atom_name == 'CA')
]
cx = float(ca.x.mean())
cy = float(ca.y.mean())
cz = float(ca.z.mean())

v = py3Dmol.view(width=940, height=620)
v.addModel(pdb, 'pdb')
v.setStyle({'chain':'A'}, {'cartoon':{'color':'#4A90D9','opacity':0.2}})
v.setStyle({'chain':'B'}, {'cartoon':{'color':'#50C878','opacity':0.2}})

hs_df = HS['NSP10_NSP14']
for _, r in hs_df[hs_df.hotspot_score >= 2.5].iterrows():
    if int(r.resseq) not in pharm:
        v.addStyle({'chain':r.chain,'resi':int(r.resseq)},
                   {'stick':{'color':'#CC88CC','radius':0.18}})

for res, col in pharm.items():
    v.addStyle({'chain':'A','resi':res},
               {'stick':  {'color':col,'radius':0.45},
                'sphere': {'color':col,'radius':0.55}})
    rn = atoms[(atoms.chain=='A') & (atoms.resseq==res)]
    resname = rn.iloc[0].get('resname','?') if not rn.empty else '?'
    v.addLabel(f'{resname}{res}',
               {'position':{'chain':'A','resi':res,'atom':'CA'},
                'backgroundColor':col,'fontColor':'white',
                'fontSize':13,'showBackground':True,'backgroundOpacity':0.9})

v.addBox({'center':{'x':cx,'y':cy,'z':cz},
          'dimensions':{'w':22,'h':22,'d':22},
          'color':'yellow','opacity':0.12,'wireframe':True})

v.addSphere({'center':{'x':cx,'y':cy,'z':cz},
             'radius':11,'color':'yellow','opacity':0.05})

v.zoomTo({'chain':'A','resi':list(range(55,95))})

print('NSP10 PHARMACOPHORE - 6 Fully Conserved Primary Drug Targets')
print('  Dark red : GLU6, ARG78, ASP82  (electrostatic anchors)')
print('  Orange   : PHE68, HIS80, HIS83 (aromatic + metal coordination triad)')
print('  Yellow   : docking grid 22x22x22 A')
print(f'  center_x = {cx:.2f}')
print(f'  center_y = {cy:.2f}')
print(f'  center_z = {cz:.2f}')
print('  size_x = 22 | size_y = 22 | size_z = 22')
v.show()
""".strip()))

# ── CELL 12: NSP12_NSP13 ──────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
v = viz('NSP12_NSP13', mode='hotspots')
v.show()
""".strip()))

cells.append(nbf.v4.new_code_cell("""
v = viz('NSP12_NSP13', mode='full')
v.show()
""".strip()))

# ── CELL 13: Remaining 3 targets hotspots ─────────────────────
cells.append(nbf.v4.new_code_cell("""
for t in ['NSP12_NSP7', 'NSP12_NSP9', 'NSP8_NSP7']:
    v = viz(t, mode='hotspots', w=880, h=460)
    if v:
        v.show()
""".strip()))

# ── CELL 14: Remaining 3 targets chemistry ────────────────────
cells.append(nbf.v4.new_code_cell("""
for t in ['NSP12_NSP7', 'NSP12_NSP9', 'NSP8_NSP7']:
    v = viz(t, mode='chemistry', w=880, h=460)
    if v:
        v.show()
""".strip()))

# ── CELL 15: Conservation profiles 2D ─────────────────────────
cells.append(nbf.v4.new_code_cell("""
fig, axes = plt.subplots(3, 1, figsize=(16, 12))
fig.suptitle('Conservation Profiles - Hotspot positions across 7 coronavirus species',
             fontsize=13, fontweight='bold')

PROFILES = [
    ('NSP10', None,
     [(6,'GLU','#CC0000'),(68,'PHE','#CC0000'),(78,'ARG','#CC0000'),
      (80,'HIS','#FF6B00'),(82,'ASP','#CC0000'),(83,'HIS','#FF6B00')],
     'NSP10 - 6 fully conserved hotspots (primary pharmacophore)', '#4A90D9'),
    ('NSP13', None,
     [(93,'TYR','#CC0000'),(253,'TYR','#FF8C00')],
     'NSP13 - TYR93 fully conserved (secondary allosteric target)', '#9B5DE5'),
    ('NSP12', (1, 200),
     [(2,'LYS','#FF00FF'),(23,'GLU','#FF00FF'),(29,'TRP','#FF00FF'),
      (36,'ASP','#FF00FF'),(38,'TYR','#FF00FF'),(40,'ASP','#FF00FF')],
     'NSP12 - hotspot region 1-200 (variable interface residues)', '#F4A261'),
]

for ax, (nsp, xlim, marks, title, color) in zip(axes, PROFILES):
    cf = CONS_DIR / f'{nsp}_conservation.csv'
    if not cf.exists():
        ax.text(0.5, 0.5, f'{nsp} data missing', ha='center', transform=ax.transAxes)
        continue
    cons = pd.read_csv(cf)
    if xlim:
        cons = cons[(cons.ref_position >= xlim[0]) & (cons.ref_position <= xlim[1])]
    ax.fill_between(cons.ref_position, cons.conservation, alpha=0.2, color=color)
    ax.plot(cons.ref_position, cons.conservation, color=color, lw=1.5)
    ax.axhline(0.9, color='gold',   ls='--', lw=2,   label='Fully conserved (>=0.9)')
    ax.axhline(0.7, color='orange', ls='--', lw=1.5, label='Highly conserved (>=0.7)', alpha=0.7)
    for pos, resname, mc in marks:
        sub = cons[cons.ref_position == pos]
        if not sub.empty:
            cv = float(sub.conservation.values[0])
            ax.axvline(pos, color=mc, ls='-', lw=2, alpha=0.7)
            ax.scatter([pos], [cv], color=mc, s=90, zorder=5)
            ax.text(pos, cv+0.05, f'{resname}{pos}',
                    ha='center', fontsize=8.5, color=mc, fontweight='bold')
    ax.set_ylim(-0.05, 1.2)
    ax.set_ylabel('Conservation', fontsize=10)
    ax.set_xlabel('Residue position', fontsize=10)
    ax.set_title(title, fontsize=11, fontweight='bold')
    ax.legend(fontsize=9, loc='upper right')
    ax.grid(True, alpha=0.3, axis='y')
    if xlim:
        ax.set_xlim(xlim)

plt.tight_layout()
out = VIZ_OUT / 'conservation_profiles.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

# ── CELL 16: Dashboard ─────────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
TM = {
    'NSP10/NSP14': dict(r5=20,r6=61,r8=98,  d5=4.67,d6=10.0,d8=10.0, h5=2,h6=17,h8=30,fc=6),
    'NSP12/NSP7':  dict(r5=3, r6=10,r8=38,  d5=1.97,d6=4.67,d8=9.80, h5=2,h6=5, h8=15,fc=0),
    'NSP12/NSP9':  dict(r5=3, r6=16,r8=38,  d5=1.63,d6=4.60,d8=8.80, h5=0,h6=0, h8=9, fc=0),
    'NSP8/NSP7':   dict(r5=2, r6=13,r8=52,  d5=1.20,d6=3.63,d8=8.67, h5=0,h6=0, h8=8, fc=0),
    'NSP12/NSP13': dict(r5=3, r6=5, r8=30,  d5=0.30,d6=1.50,d8=8.33, h5=0,h6=0, h8=10,fc=1),
}
labs = list(TM.keys())
COLS = ['#1F4E79','#2E75B6','#F4A261','#E63946','#7209B7']
x    = np.arange(len(labs))
bw   = 0.25

fig = plt.figure(figsize=(22,14))
gs  = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)
fig.suptitle('RTC Interface Analysis - 5-Target Comparison Dashboard',
             fontsize=14, fontweight='bold')

ax = fig.add_subplot(gs[0,0])
ax.bar(x-bw,[TM[t]['r5'] for t in labs],bw,label='5A',color='#4A90D9',ec='white')
ax.bar(x,   [TM[t]['r6'] for t in labs],bw,label='6A',color='#F4A261',ec='white')
ax.bar(x+bw,[TM[t]['r8'] for t in labs],bw,label='8A',color='#E63946',ec='white')
ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=9)
ax.set_ylabel('Residues'); ax.set_title('A) Interface Size',fontweight='bold')
ax.legend(fontsize=9); ax.grid(True,alpha=0.3,axis='y')

ax = fig.add_subplot(gs[0,1])
ax.bar(x-bw,[TM[t]['d5'] for t in labs],bw,label='5A',color='#4A90D9',ec='white')
ax.bar(x,   [TM[t]['d6'] for t in labs],bw,label='6A',color='#F4A261',ec='white')
ax.bar(x+bw,[TM[t]['d8'] for t in labs],bw,label='8A',color='#E63946',ec='white')
ax.axhline(7,color='gold',ls='--',lw=2,label='HIGH threshold')
ax.set_ylim(0,11); ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=9)
ax.set_ylabel('Score (0-10)'); ax.set_title('B) Druggability',fontweight='bold')
ax.legend(fontsize=9); ax.grid(True,alpha=0.3,axis='y')

ax = fig.add_subplot(gs[0,2])
ax.bar(x-bw,[TM[t]['h5'] for t in labs],bw,label='5A',color='#4A90D9',ec='white')
ax.bar(x,   [TM[t]['h6'] for t in labs],bw,label='6A',color='#F4A261',ec='white')
ax.bar(x+bw,[TM[t]['h8'] for t in labs],bw,label='8A',color='#E63946',ec='white')
ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=9)
ax.set_ylabel('Count'); ax.set_title('C) Hotspot Density',fontweight='bold')
ax.legend(fontsize=9); ax.grid(True,alpha=0.3,axis='y')

ax = fig.add_subplot(gs[1,0], polar=True)
cats = ['Interface Size','Druggability','Hotspot Density','Conserved Hotspots','pLDDT']
N    = len(cats)
angs = np.linspace(0,2*np.pi,N,endpoint=False).tolist() + [0]
radar = {
    'NSP10/NSP14':[9.8,10.0,8.6,10.0,9.5],
    'NSP12/NSP7': [3.8, 9.8,4.3, 0.0, 8.5],
    'NSP12/NSP9': [3.8, 8.8,2.6, 0.0, 8.0],
    'NSP8/NSP7':  [5.2, 8.7,2.3, 0.0, 8.8],
    'NSP12/NSP13':[3.0, 8.3,2.9, 1.7, 7.5],
}
for i,(t,vals) in enumerate(radar.items()):
    v2 = vals + vals[:1]
    ax.plot(angs,v2,'o-',lw=2,color=COLS[i],label=t)
    ax.fill(angs,v2,alpha=0.07,color=COLS[i])
ax.set_xticks(angs[:-1]); ax.set_xticklabels(cats,fontsize=8)
ax.set_ylim(0,11)
ax.set_title('D) Radar',fontweight='bold',pad=15)
ax.legend(loc='upper right',bbox_to_anchor=(1.45,1.15),fontsize=8)

ax = fig.add_subplot(gs[1,1])
fc  = [TM[t]['fc']             for t in labs]
var = [TM[t]['h8']-TM[t]['fc'] for t in labs]
ax.bar(x,fc, color='#FF0000',ec='white',label='Fully conserved')
ax.bar(x,var,bottom=fc,color='#FF00FF',ec='white',label='Variable hotspots')
for i,v in enumerate(fc):
    if v > 0:
        ax.text(i,v/2,f'{v}',ha='center',va='center',
                fontsize=12,color='white',fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(labs,fontsize=9)
ax.set_ylabel('Hotspot residues')
ax.set_title('E) Conserved vs Variable',fontweight='bold')
ax.legend(fontsize=9); ax.grid(True,alpha=0.3,axis='y')

ax = fig.add_subplot(gs[1,2])
tshort  = ['NSP10-14','NSP12-7','NSP12-9','NSP8-7','NSP12-13']
metrics = ['Druggab.','Hotspots','Conserv.','pLDDT','Archit.']
M = np.array([
    [10.0,10.0,10.0, 9.5, 9.5],
    [ 9.8, 7.5, 3.0, 8.5, 7.0],
    [ 8.8, 6.0, 2.5, 8.0, 6.0],
    [ 8.7, 5.5, 2.0, 8.8, 5.0],
    [ 8.3, 6.5, 4.0, 7.5, 4.0],
])
im = ax.imshow(M,cmap='RdYlGn',vmin=0,vmax=10,aspect='auto')
ax.set_xticks(range(5)); ax.set_xticklabels(metrics,fontsize=8)
ax.set_yticks(range(5)); ax.set_yticklabels(tshort, fontsize=9)
for i in range(5):
    for j in range(5):
        ax.text(j,i,f'{M[i,j]:.0f}',ha='center',va='center',fontsize=9,
                color='white' if M[i,j]<5 else 'black',fontweight='bold')
plt.colorbar(im,ax=ax,label='Score (0-10)')
ax.set_title('F) Priority Matrix',fontweight='bold')

out = VIZ_OUT / 'interface_dashboard.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f'Saved: {out}')
plt.show()
""".strip()))

# ── CELL 17: Summary ───────────────────────────────────────────
cells.append(nbf.v4.new_code_cell("""
print('=' * 60)
print('  PHASE 1 - FULLY CONSERVED DRUG TARGET RESIDUES')
print('=' * 60)

master = pd.read_csv(IFACE / 'master_conserved_hotspots.csv')
top    = master[master.conservation >= 0.9].sort_values('priority_score', ascending=False)

print(f'{"Target":<20} {"NSP":<7} {"Pos":>5} {"AA":>4} {"HS":>5} {"Priority":>9}')
print('-'*52)
for _, r in top.iterrows():
    print(f'{r.target:<20} {r.nsp:<7} {int(r.resseq):>5} '
          f'{r.resname:>4} {r.hotspot_score:>5.1f} {r.priority_score:>9.3f}')

print()
print('PRIMARY  : NSP10-NSP14')
print('           GLU6, PHE68, ARG78, HIS80, ASP82, HIS83')
print('           peptidomimetic + metal-chelating scaffold')
print()
print('SECONDARY: NSP12-NSP13')
print('           NSP13:TYR93 - allosteric conformational trap')
print()
print('NEXT     : Phase 2 Virtual Screening')
print('           dock compound library into NSP10 residues 68-83')
""".strip()))

nb.cells = cells
path = Path.home() / 'projects/coronavirus-rtc-discovery/RTC_3D_Visualization.ipynb'
nbf.write(nb, str(path))
print(f'Notebook written to: {path}')
