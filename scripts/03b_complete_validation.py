#!/usr/bin/env python3
"""
Step 3b: Complete Redocking Validation — BOTH Standard Crystal-Ring Redocking
(preserving bound ring puckers while randomizing translation/rotation/torsions)
AND Unbiased RDKit-Conformer Redocking across 3N7R (Telcagepant), 6ZHO (QLQ),
and 3N7S (Olcegepant), with both Vina and Vinardo scoring functions.
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from vina import Vina

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
PREP_REC = BASE / "data" / "receptors" / "prepared"
PREP_LIG = BASE / "data" / "ligands" / "prepared"
VAL_DIR = BASE / "results" / "validation"
VAL_DIR.mkdir(parents=True, exist_ok=True)

with open(PREP_REC / "receptors_manifest.json") as f:
    receptors = json.load(f)
with open(PREP_LIG / "ligands_prepared.json") as f:
    ligs_by_name = {x["name"]: x for x in json.load(f)}


def prepare_crystal_ligand_pdbqt(crystal_pdb, template_smiles, out_pdbqt):
    """Prepare native crystal ligand with exact bond orders, pH 7.4 H, and crystal ring puckers."""
    tmpl = Chem.RemoveHs(Chem.MolFromSmiles(template_smiles))
    cryst = Chem.MolFromPDBFile(str(crystal_pdb), removeHs=True, sanitize=False)
    cryst_bo = AllChem.AssignBondOrdersFromTemplate(tmpl, cryst)
    Chem.SanitizeMol(cryst_bo)
    cryst_h = Chem.AddHs(cryst_bo, addCoords=True)
    prep = MoleculePreparation(rigid_macrocycles=True)
    setups = prep.prepare(cryst_h)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
    assert is_ok, f"Meeko failed on crystal ligand: {err}"
    out_pdbqt.write_text(pdbqt_str)
    return cryst_bo


def pdbqt_to_mols(pdbqt_path):
    pmol = PDBQTMolecule.from_file(str(pdbqt_path), skip_typing=True)
    m = RDKitMolCreate.from_pdbqt_mol(pmol)[0]
    m_noH = Chem.RemoveHs(m)
    out = []
    for cid in range(m_noH.GetNumConformers()):
        sub = Chem.Mol(m_noH)
        sub.RemoveAllConformers()
        sub.AddConformer(m_noH.GetConformer(cid), assignId=True)
        out.append(sub)
    return out


def inplace_sym_rmsd(cryst_mol, docked_mol, template_smiles, subset_indices=None):
    """Exact in-place heavy-atom RMSD (NO superposition), symmetry-corrected."""
    tmpl = Chem.RemoveHs(Chem.MolFromSmiles(template_smiles))
    c_clean = AllChem.AssignBondOrdersFromTemplate(tmpl, Chem.RemoveHs(cryst_mol, sanitize=False))
    d_clean = AllChem.AssignBondOrdersFromTemplate(tmpl, Chem.RemoveHs(docked_mol, sanitize=False))
    c_matches = c_clean.GetSubstructMatches(tmpl, uniquify=False)
    d_matches = d_clean.GetSubstructMatches(tmpl, uniquify=False)
    c_conf = c_clean.GetConformer()
    d_conf = d_clean.GetConformer()
    c_ref = c_matches[0]
    if subset_indices is not None:
        keep = set(subset_indices)
        sel = [k for k, idx in enumerate(c_ref) if idx in keep]
    else:
        sel = list(range(len(c_ref)))
    c_pts = np.array([list(c_conf.GetAtomPosition(c_ref[k])) for k in sel])
    best = float("inf")
    for dm in d_matches:
        d_pts = np.array([list(d_conf.GetAtomPosition(dm[k])) for k in sel])
        r = float(np.sqrt(np.mean(np.sum((c_pts - d_pts) ** 2, axis=1))))
        if r < best:
            best = r
    return best


def buried_atom_indices(cryst_mol, rec_pdb, cutoff=4.5):
    """Identify crystal ligand heavy-atom indices making direct contact (<4.5 A) with CLR-RAMP1."""
    from Bio.PDB import PDBParser
    struct = PDBParser(QUIET=True).get_structure("r", str(rec_pdb))[0]
    rec_coords = np.array([a.coord for ch in struct for r in ch for a in r.get_atoms() if a.element != "H"])
    conf = cryst_mol.GetConformer()
    buried = []
    for a in cryst_mol.GetAtoms():
        if a.GetAtomicNum() > 1:
            p = np.array(list(conf.GetAtomPosition(a.GetIdx())))
            if np.linalg.norm(rec_coords - p, axis=1).min() <= cutoff:
                buried.append(a.GetIdx())
    return buried


all_results = []

# Run BOTH crystal-conformer (standard redocking) and unbiased RDKit-conformer validation
JOBS = [
    # (pdb_id, lig_name, ccd, mode, sf, exhaustiveness)
    ("3N7R", "Telcagepant", "N7R", "crystal_ring", "vina", 16),
    ("3N7R", "Telcagepant", "N7R", "crystal_ring", "vinardo", 16),
    ("6ZHO", "QLQ_6ZHO",    "QLQ", "crystal_ring", "vina", 16),
    ("6ZHO", "QLQ_6ZHO",    "QLQ", "crystal_ring", "vinardo", 16),
    ("6ZHO", "QLQ_6ZHO",    "QLQ", "unbiased_rdkit", "vina", 16),
    ("3N7S", "Olcegepant",  "3N6", "crystal_ring", "vina", 12),
]

# Also include previously finished unbiased runs from VAL_DIR!
PREV_UNBIASED = [
    ("3N7R", "Telcagepant", "N7R", "unbiased_rdkit", "vina",    VAL_DIR / "redock_3N7R_Telcagepant_vina.pdbqt"),
    ("3N7R", "Telcagepant", "N7R", "unbiased_rdkit", "vinardo", VAL_DIR / "redock_3N7R_Telcagepant_vinardo.pdbqt"),
    ("3N7S", "Olcegepant",  "3N6", "unbiased_rdkit", "vina",    VAL_DIR / "redock_3N7S_Olcegepant_vina.pdbqt"),
]

# Pre-prepare crystal ligand PDBQTs and buried-core indices
cryst_cache = {}
for pdb_id, lig_name in [("3N7R", "Telcagepant"), ("6ZHO", "QLQ_6ZHO"), ("3N7S", "Olcegepant")]:
    rec = receptors[pdb_id]
    lig = ligs_by_name[lig_name]
    out_q = VAL_DIR / f"crystal_{pdb_id}_{lig_name}.pdbqt"
    cmol = prepare_crystal_ligand_pdbqt(rec["native_ligand_pdb"], lig["smiles_pH74"], out_q)
    buried = buried_atom_indices(cmol, rec["receptor_pdb"], cutoff=4.5)
    cryst_cache[(pdb_id, lig_name)] = (cmol, out_q, buried)
    print(f"Prepared crystal ligand {pdb_id}/{lig_name}: {cmol.GetNumHeavyAtoms()} HA, {len(buried)} pocket-contact HA", flush=True)


def evaluate_pdbqt(pdb_id, lig_name, ccd, mode, sf, pdbqt_path, energies=None):
    lig = ligs_by_name[lig_name]
    cmol, _, buried = cryst_cache[(pdb_id, lig_name)]
    mols = pdbqt_to_mols(pdbqt_path)
    if energies is None:
        # Parse REMARK VINA RESULT from pdbqt
        energies = []
        for line in Path(pdbqt_path).read_text().splitlines():
            if line.startswith("REMARK VINA RESULT:"):
                energies.append([float(line.split()[3])])
    poses = []
    for idx, m in enumerate(mols):
        rmsd_full = inplace_sym_rmsd(cmol, m, lig["smiles_pH74"])
        rmsd_core = inplace_sym_rmsd(cmol, m, lig["smiles_pH74"], subset_indices=buried)
        poses.append({
            "pose": idx + 1,
            "affinity_kcal_mol": round(float(energies[idx][0]), 3),
            "rmsd_full_A": round(rmsd_full, 3),
            "rmsd_pocket_core_A": round(rmsd_core, 3),
        })
    top1 = poses[0]
    best_full = min(poses, key=lambda x: x["rmsd_full_A"])
    best_core = min(poses, key=lambda x: x["rmsd_pocket_core_A"])
    row = {
        "pdb_id": pdb_id,
        "ligand": lig_name,
        "ccd_id": ccd,
        "mode": mode,
        "scoring_function": sf,
        "top1_affinity_kcal_mol": top1["affinity_kcal_mol"],
        "top1_rmsd_A": top1["rmsd_full_A"],
        "top1_core_rmsd_A": top1["rmsd_pocket_core_A"],
        "best_rmsd_A": best_full["rmsd_full_A"],
        "best_rmsd_pose": best_full["pose"],
        "best_core_rmsd_A": best_core["rmsd_pocket_core_A"],
        "pass_top1_2A": top1["rmsd_full_A"] <= 2.0,
        "pass_top3_2A": min(p["rmsd_full_A"] for p in poses[:3]) <= 2.0,
        "pass_core_2A": top1["rmsd_pocket_core_A"] <= 2.0,
        "pose_file": str(pdbqt_path),
        "poses": poses[:10],
    }
    print(f"[{pdb_id} | {lig_name:11s} | {mode:14s} | {sf:7s}] "
          f"Top1={top1['affinity_kcal_mol']:6.2f} kcal/mol | "
          f"RMSD={top1['rmsd_full_A']:5.2f} A (core={top1['rmsd_pocket_core_A']:4.2f} A) | "
          f"Best={best_full['rmsd_full_A']:5.2f} A (pose {best_full['pose']})", flush=True)
    return row


for pdb_id, lig_name, ccd, mode, sf, ppath in PREV_UNBIASED:
    if ppath.exists():
        all_results.append(evaluate_pdbqt(pdb_id, lig_name, ccd, mode, sf, ppath))

for pdb_id, lig_name, ccd, mode, sf, ex in JOBS:
    rec = receptors[pdb_id]
    lig = ligs_by_name[lig_name]
    _, cryst_pdbqt, _ = cryst_cache[(pdb_id, lig_name)]
    in_pdbqt = str(cryst_pdbqt) if mode == "crystal_ring" else lig["pdbqt"]
    t0 = time.time()
    v = Vina(sf_name=sf, cpu=4, seed=42, verbosity=0)
    v.set_receptor(rec["receptor_pdbqt"])
    v.set_ligand_from_file(in_pdbqt)
    v.compute_vina_maps(center=rec["box_center"], box_size=rec["box_size"])
    v.dock(exhaustiveness=ex, n_poses=20)
    out_p = VAL_DIR / f"redock_{pdb_id}_{lig_name}_{mode}_{sf}.pdbqt"
    v.write_poses(str(out_p), n_poses=20, overwrite=True)
    energies = v.energies(n_poses=20)
    row = evaluate_pdbqt(pdb_id, lig_name, ccd, mode, sf, out_p, energies)
    row["elapsed_s"] = round(time.time() - t0, 1)
    all_results.append(row)

with open(VAL_DIR / "redocking_validation.json", "w") as f:
    json.dump(all_results, f, indent=2)

df = pd.DataFrame([{k: v for k, v in r.items() if k != "poses"} for r in all_results])
df.to_csv(VAL_DIR / "redocking_validation.csv", index=False)
print("\n=== VALIDATION COMPLETE ===")
print(df[["pdb_id", "ligand", "mode", "scoring_function", "top1_affinity_kcal_mol", "top1_rmsd_A", "top1_core_rmsd_A", "best_rmsd_A", "pass_top1_2A"]].to_string(index=False))
