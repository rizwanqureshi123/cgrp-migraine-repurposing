#!/usr/bin/env python3
"""
Step 1: Fetch human CLR-RAMP1 crystal structures from RCSB PDB and
canonical isomeric SMILES / 3D SDFs for all candidate and reference ligands from PubChem.
"""
import json
import os
import urllib.request
import urllib.parse
from pathlib import Path
from Bio.PDB import PDBParser

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
REC_DIR = BASE / "data" / "receptors"
LIG_DIR = BASE / "data" / "ligands"
REC_DIR.mkdir(parents=True, exist_ok=True)
LIG_DIR.mkdir(parents=True, exist_ok=True)

PDB_IDS = ["3N7S", "3N7R", "6ZHO", "4RWG"]

print("=== 1. Downloading RCSB PDB structures ===")
parser = PDBParser(QUIET=True)
pdb_summary = {}

for pdb_id in PDB_IDS:
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    out = REC_DIR / f"{pdb_id}.pdb"
    if not out.exists():
        urllib.request.urlretrieve(url, out)
    struct = parser.get_structure(pdb_id, str(out))
    model = struct[0]
    chains_info = {}
    for ch in model:
        aa_res = [r for r in ch if r.id[0] == " "]
        het_res = [r for r in ch if r.id[0] != " " and r.resname != "HOH"]
        chains_info[ch.id] = {
            "n_aa": len(aa_res),
            "aa_range": f"{aa_res[0].id[1]}-{aa_res[-1].id[1]}" if aa_res else None,
            "hetatms": [(r.resname, r.id[1], len(list(r.get_atoms()))) for r in het_res],
        }
    # Also read COMPND lines from PDB
    compnd = []
    with open(out) as f:
        for line in f:
            if line.startswith("COMPND") or line.startswith("HETNAM"):
                compnd.append(line.strip())
    pdb_summary[pdb_id] = {"chains": chains_info, "header_notes": compnd[:25]}
    print(f"\n[{pdb_id}]")
    for cid, info in chains_info.items():
        print(f"  Chain {cid}: {info['n_aa']} AA ({info['aa_range']}), HET: {info['hetatms']}")

with open(REC_DIR / "pdb_inspection.json", "w") as f:
    json.dump(pdb_summary, f, indent=2)

print("\n=== 2. Fetching ligand SMILES & PubChem CIDs ===")
LIGANDS = [
    # Shortlisted small molecules (6)
    ("Loratadine", "candidate_small_molecule"),
    ("Desloratadine", "candidate_small_molecule"),
    ("Candesartan", "candidate_small_molecule"),
    ("Sunitinib", "candidate_small_molecule"),
    ("Domperidone", "candidate_small_molecule"),
    ("Ketoconazole", "candidate_small_molecule"),
    # Reference gepants (5)
    ("Rimegepant", "reference_gepant"),
    ("Ubrogepant", "reference_gepant"),
    ("Atogepant", "reference_gepant"),
    ("Telcagepant", "reference_gepant"),
    ("Olcegepant", "reference_gepant"),
    # Peptide candidate & reference (2)
    ("Octreotide", "candidate_peptide"),
    ("Pentagastrin", "reference_peptide"),
]

ligand_records = []
for name, group in LIGANDS:
    q = urllib.parse.quote(name)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/IsomericSMILES,CanonicalSMILES,MolecularWeight,MolecularFormula,InChIKey/JSON"
    try:
        with urllib.request.urlopen(url, timeout=15) as resp:
            data = json.loads(resp.read().decode())
        props = data["PropertyTable"]["Properties"][0]
        cid = props["CID"]
        smiles = props.get("IsomericSMILES") or props.get("SMILES") or props.get("ConnectivitySMILES") or props.get("CanonicalSMILES")
        rec = {
            "name": name,
            "group": group,
            "cid": cid,
            "formula": props.get("MolecularFormula"),
            "mw": float(props.get("MolecularWeight", 0)),
            "inchikey": props.get("InChIKey"),
            "smiles": smiles,
        }
        # Also try downloading PubChem 3D SDF (if available)
        sdf_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
        sdf_path = LIG_DIR / f"{name}_pubchem3d.sdf"
        try:
            urllib.request.urlretrieve(sdf_url, sdf_path)
            rec["pubchem_3d_sdf"] = str(sdf_path)
        except Exception:
            rec["pubchem_3d_sdf"] = None
        ligand_records.append(rec)
        print(f"  OK  {name:15s} | CID={cid:<9} | MW={rec['mw']:7.2f} | 3D={'yes' if rec['pubchem_3d_sdf'] else 'no '} | {smiles[:60]}")
    except Exception as e:
        print(f"  ERR {name}: {e}")

with open(LIG_DIR / "ligands_metadata.json", "w") as f:
    json.dump(ligand_records, f, indent=2)
print("\nSaved metadata to", LIG_DIR / "ligands_metadata.json")
