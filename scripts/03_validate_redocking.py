#!/usr/bin/env python3
"""
Step 3: Unbiased Redocking Validation across 3N7R (Telcagepant), 3N7S (Olcegepant),
and 6ZHO (QLQ) using AutoDock Vina and Vinardo scoring functions.
Computes symmetry-aware IN-PLACE heavy-atom RMSD (no rigid superposition!).
"""
import json
import subprocess
import time
from pathlib import Path
import numpy as np
from rdkit import Chem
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


from meeko import PDBQTMolecule, RDKitMolCreate


def pdbqt_models_to_rdkit_mols(pdbqt_path, template_smiles):
    """Parse multi-model docked PDBQT into RDKit Mol objects using Meeko's native parser."""
    pmol = PDBQTMolecule.from_file(str(pdbqt_path), skip_typing=True)
    rdkit_mols = RDKitMolCreate.from_pdbqt_mol(pmol)
    m = rdkit_mols[0]
    m_noH = Chem.RemoveHs(m)
    out = []
    for cid in range(m_noH.GetNumConformers()):
        sub = Chem.Mol(m_noH)
        sub.RemoveAllConformers()
        sub.AddConformer(m_noH.GetConformer(cid), assignId=True)
        out.append(sub)
    return out


def extract_heavy_coords_by_element(mol):
    """Return list of (atomic_num, np.array([x,y,z]))."""
    conf = mol.GetConformer()
    out = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() > 1:
            p = conf.GetAtomPosition(a.GetIdx())
            out.append((a.GetAtomicNum(), np.array([p.x, p.y, p.z], dtype=float)))
    return out


def inplace_symmetry_rmsd(crystal_pdb, docked_mol, template_smiles):
    """
    Compute exact in-place heavy-atom RMSD (accounting for molecular graph symmetry,
    NO translational/rotational alignment!).
    Assigns bond orders from template_smiles to both crystal PDB and docked Mol
    so graph automorphisms match cleanly.
    """
    tmpl = Chem.RemoveHs(Chem.MolFromSmiles(template_smiles))
    cryst = Chem.MolFromPDBFile(str(crystal_pdb), removeHs=True, sanitize=False)
    dock = Chem.RemoveHs(docked_mol, sanitize=False)

    # Try graph-based symmetry-aware matching via AllChem.AssignBondOrdersFromTemplate
    try:
        from rdkit.Chem import AllChem
        cryst_clean = AllChem.AssignBondOrdersFromTemplate(tmpl, cryst)
        dock_clean = AllChem.AssignBondOrdersFromTemplate(tmpl, dock)
        c_matches = cryst_clean.GetSubstructMatches(tmpl, uniquify=False)
        d_matches = dock_clean.GetSubstructMatches(tmpl, uniquify=False)
        if c_matches and d_matches:
            c_conf = cryst_clean.GetConformer()
            d_conf = dock_clean.GetConformer()
            c_ref = c_matches[0]
            c_pts = np.array([list(c_conf.GetAtomPosition(i)) for i in c_ref])
            best_rmsd = float("inf")
            for dm in d_matches:
                d_pts = np.array([list(d_conf.GetAtomPosition(i)) for i in dm])
                rmsd = float(np.sqrt(np.mean(np.sum((c_pts - d_pts) ** 2, axis=1))))
                if rmsd < best_rmsd:
                    best_rmsd = rmsd
            return best_rmsd, "graph_symmetry"
    except Exception:
        pass

    # Fallback: connectivity-only (single-bond graph) isomorphism match
    try:
        def make_elem_graph(m):
            rw = Chem.RWMol()
            idx_map = {}
            for a in m.GetAtoms():
                if a.GetAtomicNum() > 1:
                    idx_map[a.GetIdx()] = rw.AddAtom(Chem.Atom(a.GetAtomicNum()))
            for b in m.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in idx_map and j in idx_map:
                    rw.AddBond(idx_map[i], idx_map[j], Chem.BondType.SINGLE)
            return rw.GetMol()

        g_c = make_elem_graph(cryst)
        g_d = make_elem_graph(dock)
        matches = g_d.GetSubstructMatches(g_c, uniquify=False)
        if matches:
            c_conf = cryst.GetConformer()
            d_conf = dock.GetConformer()
            c_heavy = [a.GetIdx() for a in cryst.GetAtoms() if a.GetAtomicNum() > 1]
            d_heavy = [a.GetIdx() for a in dock.GetAtoms() if a.GetAtomicNum() > 1]
            c_pts = np.array([list(c_conf.GetAtomPosition(i)) for i in c_heavy])
            best_rmsd = float("inf")
            for m in matches:
                d_pts = np.array([list(d_conf.GetAtomPosition(d_heavy[j])) for j in m])
                rmsd = float(np.sqrt(np.mean(np.sum((c_pts - d_pts) ** 2, axis=1))))
                if rmsd < best_rmsd:
                    best_rmsd = rmsd
            return best_rmsd, "topo_symmetry"
    except Exception:
        pass

    # Final fallback: Hungarian element-wise assignment
    from scipy.optimize import linear_sum_assignment
    c_atoms = extract_heavy_coords_by_element(cryst)
    d_atoms = extract_heavy_coords_by_element(dock)
    assert len(c_atoms) == len(d_atoms), f"Atom count mismatch: {len(c_atoms)} vs {len(d_atoms)}"
    n = len(c_atoms)
    cost = np.full((n, n), 1e6)
    for i, (e1, p1) in enumerate(c_atoms):
        for j, (e2, p2) in enumerate(d_atoms):
            if e1 == e2:
                cost[i, j] = np.sum((p1 - p2) ** 2)
    row_ind, col_ind = linear_sum_assignment(cost)
    rmsd = float(np.sqrt(np.mean(cost[row_ind, col_ind])))
    return rmsd, "hungarian_fallback"


TASKS = [
    ("3N7R", "Telcagepant", "N7R"),
    ("3N7S", "Olcegepant", "3N6"),
    ("6ZHO", "QLQ_6ZHO", "QLQ"),
]

results = []
for pdb_id, lig_name, ccd_id in TASKS:
    rec = receptors[pdb_id]
    lig = ligs_by_name[lig_name]
    for sf in ("vina", "vinardo"):
        t0 = time.time()
        v = Vina(sf_name=sf, cpu=4, seed=42, verbosity=0)
        v.set_receptor(rec["receptor_pdbqt"])
        v.set_ligand_from_file(lig["pdbqt"])
        v.compute_vina_maps(center=rec["box_center"], box_size=rec["box_size"])
        v.dock(exhaustiveness=24, n_poses=20)
        out_pdbqt = VAL_DIR / f"redock_{pdb_id}_{lig_name}_{sf}.pdbqt"
        v.write_poses(str(out_pdbqt), n_poses=20, overwrite=True)
        energies = v.energies(n_poses=20)

        mols = pdbqt_models_to_rdkit_mols(out_pdbqt, lig["smiles_pH74"])
        pose_rmsds = []
        rmsd_method = None
        for idx, m in enumerate(mols):
            rmsd, method = inplace_symmetry_rmsd(rec["native_ligand_pdb"], m, lig["smiles_pH74"])
            rmsd_method = method
            pose_rmsds.append({
                "pose": idx + 1,
                "affinity_kcal_mol": round(float(energies[idx][0]), 3),
                "rmsd_A": round(rmsd, 3),
            })

        top1_rmsd = pose_rmsds[0]["rmsd_A"]
        top1_score = pose_rmsds[0]["affinity_kcal_mol"]
        best_pose = min(pose_rmsds, key=lambda x: x["rmsd_A"])
        elapsed = round(time.time() - t0, 1)
        row = {
            "pdb_id": pdb_id,
            "ligand": lig_name,
            "ccd_id": ccd_id,
            "scoring_function": sf,
            "top1_affinity_kcal_mol": top1_score,
            "top1_rmsd_A": top1_rmsd,
            "best_rmsd_A": best_pose["rmsd_A"],
            "best_rmsd_pose": best_pose["pose"],
            "best_rmsd_affinity_kcal_mol": best_pose["affinity_kcal_mol"],
            "pass_top1_2A": top1_rmsd <= 2.0,
            "pass_top3_2A": min(p["rmsd_A"] for p in pose_rmsds[:3]) <= 2.0,
            "rmsd_method": rmsd_method,
            "elapsed_s": elapsed,
            "poses": pose_rmsds[:10],
        }
        results.append(row)
        status = "PASS (Top-1 <= 2.0 A)" if row["pass_top1_2A"] else (
            "PASS (Top-3 <= 2.0 A)" if row["pass_top3_2A"] else "CHECK"
        )
        print(f"[{pdb_id} | {lig_name:11s} | {sf:7s}] Top-1: {top1_score:6.2f} kcal/mol, "
              f"RMSD={top1_rmsd:5.2f} A | Best RMSD={best_pose['rmsd_A']:5.2f} A (pose {best_pose['pose']}) | "
              f"{status} ({rmsd_method}, {elapsed}s)", flush=True)

with open(VAL_DIR / "redocking_validation.json", "w") as f:
    json.dump(results, f, indent=2)
print("\nSaved redocking validation to", VAL_DIR / "redocking_validation.json")
