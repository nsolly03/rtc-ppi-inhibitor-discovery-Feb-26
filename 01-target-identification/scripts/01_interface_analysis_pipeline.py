#!/usr/bin/env python3
import numpy as np
import pandas as pd
import json
import argparse
import logging
from pathlib import Path
from typing import Dict, List
from dataclasses import dataclass

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

@dataclass
class InterfaceResidue:
    residue_id: str
    chain: str
    resnum: int
    resname: str
    coord: np.ndarray
    plddt: float = 0.0

@dataclass  
class Contact:
    res1: InterfaceResidue
    res2: InterfaceResidue
    distance: float
    contact_type: str

class InterfaceAnalyzer:
    def __init__(self, structure_file: str, chain_a: str = 'A', chain_b: str = 'B'):
        self.structure_file = structure_file
        self.chain_a = chain_a
        self.chain_b = chain_b
        self.residues_a = []
        self.residues_b = []
        self.contacts = []
        self.interface_residues = []
        
    def parse_structure(self) -> bool:
        try:
            from Bio.PDB import MMCIFParser, PDBParser
        except ImportError:
            logger.error("Biopython not installed. Run: conda install biopython")
            return False
        
        ext = Path(self.structure_file).suffix.lower()
        if ext == '.cif':
            parser = MMCIFParser(QUIET=True)
        else:
            parser = PDBParser(QUIET=True)
        
        structure = parser.get_structure('complex', self.structure_file)
        model = structure[0]
        
        for chain_id, residue_list in [(self.chain_a, self.residues_a), 
                                       (self.chain_b, self.residues_b)]:
            if chain_id not in [c.id for c in model]:
                logger.warning(f"Chain {chain_id} not found")
                continue
                
            chain = model[chain_id]
            for residue in chain:
                if residue.id[0] == ' ':
                    if 'CA' in residue:
                        coord = residue['CA'].coord
                        b_factor = residue['CA'].bfactor
                        
                        res = InterfaceResidue(
                            residue_id=f"{residue.resname}{chain_id}{residue.id[1]}",
                            chain=chain_id,
                            resnum=residue.id[1],
                            resname=residue.resname,
                            coord=coord,
                            plddt=b_factor
                        )
                        residue_list.append(res)
        
        logger.info(f"Chain {self.chain_a}: {len(self.residues_a)} residues")
        logger.info(f"Chain {self.chain_b}: {len(self.residues_b)} residues")
        return True
    
    def calculate_contacts(self, distance_threshold: float = 5.0) -> List[Contact]:
        self.contacts = []
        
        for res_a in self.residues_a:
            for res_b in self.residues_b:
                dist = np.linalg.norm(res_a.coord - res_b.coord)
                
                if dist <= distance_threshold:
                    contact_type = self._classify_contact(res_a.resname, res_b.resname)
                    
                    contact = Contact(
                        res1=res_a,
                        res2=res_b,
                        distance=dist,
                        contact_type=contact_type
                    )
                    self.contacts.append(contact)
        
        logger.info(f"Found {len(self.contacts)} contacts")
        return self.contacts
    
    def _classify_contact(self, res1: str, res2: str) -> str:
        hydrophobic = {'ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TRP', 'PRO'}
        charged_pos = {'LYS', 'ARG', 'HIS'}
        charged_neg = {'ASP', 'GLU'}
        aromatic = {'PHE', 'TYR', 'TRP', 'HIS'}
        
        set1, set2 = {res1}, {res2}
        
        if set1 & aromatic and set2 & aromatic:
            return 'aromatic'
        elif (set1 & charged_pos and set2 & charged_neg) or \
             (set1 & charged_neg and set2 & charged_pos):
            return 'salt_bridge'
        elif set1 & hydrophobic and set2 & hydrophobic:
            return 'hydrophobic'
        else:
            return 'polar'
    
    def define_interface(self, contact_threshold: int = 1) -> List[InterfaceResidue]:
        contact_counts = {}
        
        for contact in self.contacts:
            for res in [contact.res1, contact.res2]:
                key = (res.chain, res.resnum)
                contact_counts[key] = contact_counts.get(key, 0) + 1
        
        interface_set = set()
        for (chain, resnum), count in contact_counts.items():
            if count >= contact_threshold:
                interface_set.add((chain, resnum))
        
        all_residues = self.residues_a + self.residues_b
        self.interface_residues = [
            res for res in all_residues 
            if (res.chain, res.resnum) in interface_set
        ]
        
        logger.info(f"Interface: {len(self.interface_residues)} residues")
        return self.interface_residues
    
    def calculate_interface_properties(self) -> Dict:
        if not self.interface_residues:
            return {}
        
        coords = np.array([res.coord for res in self.interface_residues])
        center = np.mean(coords, axis=0)
        rg = np.sqrt(np.mean(np.sum((coords - center)**2, axis=1)))
        
        contact_types = {}
        for c in self.contacts:
            contact_types[c.contact_type] = contact_types.get(c.contact_type, 0) + 1
        
        avg_plddt = np.mean([res.plddt for res in self.interface_residues])
        
        return {
            'num_interface_residues': len(self.interface_residues),
            'num_contacts': len(self.contacts),
            'geometric_center': center.tolist(),
            'radius_of_gyration': rg,
            'contact_types': contact_types,
            'avg_interface_plddt': avg_plddt,
            'interface_area_estimate': len(self.interface_residues) * 100
        }

class ConfidenceAssessor:
    def __init__(self, plddt_scores: Dict[int, float], iptm_score: float = None, ptm_score: float = None):
        self.plddt = plddt_scores
        self.iptm = iptm_score
        self.ptm = ptm_score
        
    @classmethod
    def from_af3_json(cls, af3_json_file: str):
        with open(af3_json_file) as f:
            data = json.load(f)
        
        plddt = {i: score for i, score in enumerate(data.get('plddt', []))}
        iptm = data.get('iptm')
        ptm = data.get('ptm')
        
        return cls(plddt, iptm, ptm)
    
    def assess_interface_confidence(self, interface_residues: List[InterfaceResidue]) -> Dict:
        interface_plddts = [res.plddt for res in interface_residues]
        avg_plddt = np.mean(interface_plddts)
        
        if avg_plddt > 90:
            confidence_level = "Very high"
        elif avg_plddt > 70:
            confidence_level = "High"
        elif avg_plddt > 50:
            confidence_level = "Low"
        else:
            confidence_level = "Very low"
        
        return {
            'avg_interface_plddt': avg_plddt,
            'min_interface_plddt': min(interface_plddts),
            'max_interface_plddt': max(interface_plddts),
            'confidence_level': confidence_level,
            'iptm': self.iptm,
            'ptm': self.ptm
        }

class HotspotPredictor:
    def __init__(self, interface_analyzer: InterfaceAnalyzer, 
                 confidence_assessor: ConfidenceAssessor):
        self.analyzer = interface_analyzer
        self.assessor = confidence_assessor
        self.hotspots = []
        
    def calculate_hotspot_score(self, residue: InterfaceResidue) -> Dict:
        residue_contacts = [
            c for c in self.analyzer.contacts 
            if c.res1.residue_id == residue.residue_id or c.res2.residue_id == residue.residue_id
        ]
        
        contact_score = min(len(residue_contacts) / 10, 1.0)
        confidence_score = residue.plddt / 100
        
        quality_score = 0
        for contact in residue_contacts:
            if contact.contact_type in ['salt_bridge', 'aromatic']:
                quality_score += 0.2
            elif contact.contact_type == 'hydrophobic':
                quality_score += 0.1
            else:
                quality_score += 0.05
        quality_score = min(quality_score, 1.0)
        
        conservation_score = 0.5
        burial_score = min(len(residue_contacts) * 0.1, 1.0)
        
        total_score = (
            0.25 * contact_score +
            0.20 * confidence_score +
            0.25 * quality_score +
            0.20 * conservation_score +
            0.10 * burial_score
        )
        
        return {
            'residue_id': residue.residue_id,
            'chain': residue.chain,
            'resnum': residue.resnum,
            'resname': residue.resname,
            'plddt': residue.plddt,
            'num_contacts': len(residue_contacts),
            'contact_types': [c.contact_type for c in residue_contacts],
            'hotspot_score': total_score,
            'priority': 0
        }
    
    def predict_hotspots(self, top_n: int = 20) -> pd.DataFrame:
        logger.info("Predicting hotspots...")
        
        results = []
        for residue in self.analyzer.interface_residues:
            score_data = self.calculate_hotspot_score(residue)
            results.append(score_data)
        
        df = pd.DataFrame(results)
        df = df.sort_values('hotspot_score', ascending=False)
        df['priority'] = range(1, len(df) + 1)
        
        self.hotspots = df
        logger.info(f"Ranked {len(df)} residues")
        
        return df.head(top_n)
    
    def generate_alanine_scanning_list(self, top_n: int = 20) -> pd.DataFrame:
        top_hotspots = self.hotspots.head(top_n)
        
        mutations = []
        for _, row in top_hotspots.iterrows():
            mutations.append({
                'residue_id': row['residue_id'],
                'mutation': f"{row['resname']}{row['resnum']}A",
                'wild_type': row['resname'],
                'position': row['resnum'],
                'chain': row['chain'],
                'predicted_ddG': row['hotspot_score'] * 5,
                'priority': row['priority']
            })
        
        return pd.DataFrame(mutations)
    
    def export_for_docking(self, output_dir: str):
        top_residues = self.hotspots.head(10)
        
        pocket_config = {
            'center_x': 0.0,
            'center_y': 0.0,
            'center_z': 0.0,
            'size_x': 20.0,
            'size_y': 20.0,
            'size_z': 20.0,
            'hotspot_residues': top_residues['residue_id'].tolist(),
            'confidence': 'high' if top_residues['plddt'].mean() > 80 else 'medium'
        }
        
        output_path = Path(output_dir) / "pocket_definition.json"
        with open(output_path, 'w') as f:
            json.dump(pocket_config, f, indent=2)
        
        logger.info(f"Pocket definition: {output_path}")

def main():
    parser = argparse.ArgumentParser(description='Interface Analysis Pipeline')
    parser.add_argument('--structure', required=True, help='Path to structure file')
    parser.add_argument('--target', required=True, help='Target name')
    parser.add_argument('--af3-json', help='AlphaFold3 JSON output')
    parser.add_argument('--chain-a', default='A', help='Chain A ID')
    parser.add_argument('--chain-b', default='B', help='Chain B ID')
    parser.add_argument('--distance', type=float, default=5.0, help='Contact distance threshold')
    parser.add_argument('--output', default='./results', help='Output directory')
    parser.add_argument('--top-n', type=int, default=20, help='Number of top hotspots')
    
    args = parser.parse_args()
    
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger.info(f"Analyzing {args.target}")
    
    # Step 1: Interface Identification
    logger.info("Step 1: Interface Identification")
    analyzer = InterfaceAnalyzer(args.structure, args.chain_a, args.chain_b)
    
    if not analyzer.parse_structure():
        logger.error("Failed to parse structure")
        return
    
    analyzer.calculate_contacts(distance_threshold=args.distance)
    interface_residues = analyzer.define_interface(contact_threshold=1)
    interface_props = analyzer.calculate_interface_properties()
    
    # Save interface residues
    interface_df = pd.DataFrame([
        {
            'residue_id': r.residue_id,
            'chain': r.chain,
            'resnum': r.resnum,
            'resname': r.resname,
            'x': r.coord[0],
            'y': r.coord[1],
            'z': r.coord[2],
            'plddt': r.plddt
        }
        for r in interface_residues
    ])
    interface_df.to_csv(output_dir / f"{args.target}_interface_residues.csv", index=False)
    
    # Step 2: Confidence Assessment
    logger.info("Step 2: Confidence Assessment")
    
    if args.af3_json:
        assessor = ConfidenceAssessor.from_af3_json(args.af3_json)
    else:
        plddt_dict = {r.resnum: r.plddt for r in interface_residues}
        assessor = ConfidenceAssessor(plddt_dict)
    
    assessment = assessor.assess_interface_confidence(interface_residues)
    
    with open(output_dir / f"{args.target}_confidence_assessment.json", 'w') as f:
        json.dump(assessment, f, indent=2)
    
    # Step 3: Hotspot Prediction
    logger.info("Step 3: Hotspot Prediction")
    
    predictor = HotspotPredictor(analyzer, assessor)
    top_hotspots = predictor.predict_hotspots(top_n=args.top_n)
    
    predictor.hotspots.to_csv(output_dir / f"{args.target}_hotspots_ranked.csv", index=False)
    
    ala_list = predictor.generate_alanine_scanning_list(top_n=args.top_n)
    ala_list.to_csv(output_dir / f"{args.target}_alanine_scanning_list.csv", index=False)
    
    predictor.export_for_docking(output_dir)
    
    # Summary
    logger.info("Analysis complete!")
    logger.info(f"Interface residues: {len(interface_residues)}")
    logger.info(f"Average pLDDT: {assessment['avg_interface_plddt']:.1f}")
    logger.info(f"Top hotspot score: {top_hotspots['hotspot_score'].iloc[0]:.3f}")

if __name__ == "__main__":
    main()
