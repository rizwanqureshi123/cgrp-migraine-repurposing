#!/usr/bin/env python3
"""
Step 2: Clean and standardize 4 human CLR-RAMP1 crystal structures (3N7R, 3N7S, 6ZHO, 4RWG)
into Chain A (CLR) + Chain B (RAMP1), extract native ligands & grid box coordinates,
protonate at pH 7.4, and prepare 3D minimized PDBQT files for all ligands.
"""
import json
import subprocess
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, PDBIO, Structure, Model, Chain, Residue, Atom
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
REC_DIR = BASE / "data" / "receptors"
LIG_DIR = BASE / "data" / "ligands"
PREP_REC = REC_DIR / "prepared"
PREP_LIG = LIG_DIR / "prepared"
PREP_REC.mkdir(parents=True, exist_ok=True)
PREP_LIG.mkdir(parents=True, exist_ok=True)

parser = PDBParser(QUIET=True)


def copy_residue(res, new_resseq=None):
    res_id = (res.id[0], new_resseq if new_resseq is not None else res.id[1], " ")
    new_res = Residue.Residue(res_id, res.resname, res.segid)
    for atom in res.get_atoms():
        if atom.is_disordered():
            a = atom.selected_child
        else:
            a = atom
        # Skip altlocs other than ' ' or 'A'
        if a.get_altloc() not in (" ", "A", ""):
            continue
        new_atom = Atom.Atom(
            a.get_name(), a.get_coord().copy(), a.get_bfactor(),
            1.0, " ", a.get_fullname(), a.get_serial_number(), element=a.element
        )
        new_res.add(new_atom)
    return new_res


def build_clean_heterodimer(pdb_id, clr_spec, ramp1_spec, lig_spec):
    """
    clr_spec / ramp1_spec: (chain_id, min_res, max_res, offset)
    lig_spec: (chain_id, resname_or_None, resseq_range_or_None)
    Returns dict with receptor paths, native ligand path, and binding box info.
    """
    struct = parser.get_structure(pdb_id, str(REC_DIR / f"{pdb_id}.pdb"))
    model = struct[0]

    out_struct = Structure.Structure(pdb_id)
    out_model = Model.Model(0)
    out_struct.add(out_model)

    ch_clr = Chain.Chain("A")
    ch_ramp1 = Chain.Chain("B")
    out_model.add(ch_clr)
    out_model.add(ch_ramp1)

    c_id, c_min, c_max, c_off = clr_spec
    for res in model[c_id]:
        if res.id[0] == " " and c_min <= res.id[1] <= c_max:
            ch_clr.add(copy_residue(res, res.id[1] - c_off))

    r_id, r_min, r_max, r_off = ramp1_spec
    for res in model[r_id]:
        if res.id[0] == " " and r_min <= res.id[1] <= r_max:
            ch_ramp1.add(copy_residue(res, res.id[1] - r_off))

    rec_pdb = PREP_REC / f"{pdb_id}_clean.pdb"
    io = PDBIO()
    io.set_structure(out_struct)
    io.save(str(rec_pdb))

    # Extract native ligand (or CGRP peptide for 4RWG)
    l_chain, l_resname, l_range = lig_spec
    lig_struct = Structure.Structure(f"{pdb_id}_lig")
    lig_model = Model.Model(0)
    lig_struct.add(lig_model)
    lig_ch = Chain.Chain("L")
    lig_model.add(lig_ch)

    lig_coords = []
    for res in model[l_chain]:
        match = False
        if l_resname is not None and res.resname.strip() == l_resname:
            match = True
        elif l_range is not None and res.id[0] == " " and l_range[0] <= res.id[1] <= l_range[1]:
            match = True
        if match:
            cr = copy_residue(res)
            lig_ch.add(cr)
            for a in cr.get_atoms():
                if a.element != "H":
                    lig_coords.append(a.coord)

    lig_pdb = PREP_REC / f"{pdb_id}_native_ligand.pdb"
    io.set_structure(lig_struct)
    io.save(str(lig_pdb))

    coords = np.array(lig_coords)
    center = coords.mean(axis=0)
    span = coords.max(axis=0) - coords.min(axis=0)

    # Verify key binding-site anchor residues
    clr_check = {r.id[1]: r.resname for r in ch_clr if r.id[1] in (42, 72, 94, 119, 122)}
    ramp1_check = {r.id[1]: r.resname for r in ch_ramp1 if r.id[1] in (67, 70, 71, 74, 84)}

    # Protonate receptor at pH 7.4 and convert to PDBQT via Open Babel (-xr = rigid receptor, no branches)
    rec_h_pdb = PREP_REC / f"{pdb_id}_pH74.pdb"
    rec_pdbqt = PREP_REC / f"{pdb_id}_receptor.pdbqt"
    subprocess.run(
        ["obabel", str(rec_pdb), "-O", str(rec_h_pdb), "-p", "7.4"],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    subprocess.run(
        ["obabel", str(rec_h_pdb), "-O", str(rec_pdbqt), "-xr", "--partialcharge", "gasteiger"],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )

    # Box size: padded around ligand, min 22 A for small-molecule gepant pocket, larger for peptide pocket
    min_box = 28.0 if l_resname is None else 22.0
    box_size = np.maximum(span + 10.0, min_box)
    # Cap at 34 A so search space stays focused on the orthosteric cleft
    box_size = np.minimum(box_size, 34.0)

    info = {
        "pdb_id": pdb_id,
        "receptor_pdb": str(rec_pdb),
        "receptor_pH74_pdb": str(rec_h_pdb),
        "receptor_pdbqt": str(rec_pdbqt),
        "native_ligand_pdb": str(lig_pdb),
        "native_ligand_name": l_resname if l_resname else "CGRP_27-37",
        "native_heavy_atoms": int(len(coords)),
        "n_clr_res": len(list(ch_clr)),
        "n_ramp1_res": len(list(ch_ramp1)),
        "clr_anchors": clr_check,
        "ramp1_anchors": ramp1_check,
        "box_center": [round(float(x), 3) for x in center],
        "ligand_span": [round(float(x), 3) for x in span],
        "box_size": [round(float(x), 2) for x in box_size],
    }
    print(f"[{pdb_id}] CLR={info['n_clr_res']} AA, RAMP1={info['n_ramp1_res']} AA | "
          f"Lig={info['native_ligand_name']} ({info['native_heavy_atoms']} heavy atoms)")
    print(f"  CLR anchors:   {clr_check}")
    print(f"  RAMP1 anchors: {ramp1_check}")
    print(f"  Box center={info['box_center']}, size={info['box_size']} (lig span={info['ligand_span']})")
    return info


print("=== 1. Preparing Standardized Human CLR-RAMP1 Receptors ===")
receptors = {
    # 3N7R Chain B (CLR) + Chain C (RAMP1) bound to Telcagepant (N7R) — 2.90 A (ter Haar et al. 2010)
    "3N7R": build_clean_heterodimer(
        "3N7R",
        clr_spec=("B", 1, 200, 0),
        ramp1_spec=("C", 1, 200, 0),
        lig_spec=("B", "N7R", None),
    ),
    # 3N7S Chain A (CLR) + Chain D (RAMP1) bound to Olcegepant (3N6) — 2.10 A (ter Haar et al. 2010)
    "3N7S": build_clean_heterodimer(
        "3N7S",
        clr_spec=("A", 1, 200, 0),
        ramp1_spec=("D", 1, 200, 0),
        lig_spec=("A", "3N6", None),
    ),
    # 6ZHO Chain A fusion (RAMP1 1022-1109, CLR 2034-2150) bound to QLQ — 1.60 A (Bucknell et al. 2020)
    "6ZHO": build_clean_heterodimer(
        "6ZHO",
        clr_spec=("A", 2000, 2200, 2000),
        ramp1_spec=("A", 1000, 1200, 1000),
        lig_spec=("A", "QLQ", None),
    ),
    # 4RWG Chain A fusion (RAMP1 1024-1110, CLR 2033-2130) bound to CGRP analog Chain D (27-37) — 2.44 A
    "4RWG": build_clean_heterodimer(
        "4RWG",
        clr_spec=("A", 2000, 2200, 2000),
        ramp1_spec=("A", 1000, 1200, 1000),
        lig_spec=("D", None, (27, 37)),
    ),
}

with open(PREP_REC / "receptors_manifest.json", "w") as f:
    json.dump(receptors, f, indent=2)


print("\n=== 2. Preparing Protonated (pH 7.4) 3D Ligands ===")
with open(LIG_DIR / "ligands_metadata.json") as f:
    ligands_meta = json.load(f)

# Also add QLQ (co-crystallized in 6ZHO) by extracting its SMILES from RCSB / OpenBabel
qlq_smi_proc = subprocess.run(
    ["obabel", str(PREP_REC / "6ZHO_native_ligand.pdb"), "-osmi"],
    capture_output=True, text=True, check=True
)
qlq_smi = qlq_smi_proc.stdout.strip().split()[0]
ligands_meta.append({
    "name": "QLQ_6ZHO",
    "group": "cocrystal_control",
    "cid": None,
    "formula": None,
    "mw": 0.0,
    "inchikey": None,
    "smiles": qlq_smi,
})


def prepare_ligand(name, smiles, group):
    # Step A: Protonate SMILES at pH 7.4 using Open Babel (keeps stereo, sets physiological ionization)
    smi_in = PREP_LIG / f"{name}_raw.smi"
    smi_pH = PREP_LIG / f"{name}_pH74.smi"
    smi_in.write_text(f"{smiles} {name}\n")
    subprocess.run(
        ["obabel", str(smi_in), "-O", str(smi_pH), "-p", "7.4"],
        check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )
    pH_smiles = smi_pH.read_text().strip().split()[0]

    # Parse with RDKit; if pH74 fails sanitization, fall back to neutral SMILES
    mol = Chem.MolFromSmiles(pH_smiles)
    if mol is None:
        mol = Chem.MolFromSmiles(smiles)
        pH_smiles = smiles
    formal_charge = Chem.GetFormalCharge(mol)
    mol_h = Chem.AddHs(mol)

    # Generate multi-conformer 3D coordinates with ETKDGv3 + MMFF94s
    n_confs = 80 if group in ("candidate_peptide", "reference_peptide") else 40
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=n_confs, params=params))

    if len(cids) == 0:
        # Fallback: ETKDG with random coords (useful for large cyclic peptides)
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=30, params=params))

    best_cid = cids[0]
    best_e = float("inf")
    if AllChem.MMFFHasAllMoleculeParams(mol_h):
        props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
        for cid in cids:
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
            if ff is not None:
                ff.Minimize(maxIts=500)
                e = ff.CalcEnergy()
                if e < best_e:
                    best_e = e
                    best_cid = cid
    else:
        for cid in cids:
            ff = AllChem.UFFGetMoleculeForceField(mol_h, confId=cid)
            if ff is not None:
                ff.Minimize(maxIts=500)
                e = ff.CalcEnergy()
                if e < best_e:
                    best_e = e
                    best_cid = cid

    # Keep only lowest-energy conformer
    mol_best = Chem.Mol(mol_h)
    mol_best.RemoveAllConformers()
    mol_best.AddConformer(mol_h.GetConformer(best_cid), assignId=True)

    sdf_out = PREP_LIG / f"{name}_pH74_3d.sdf"
    w = Chem.SDWriter(str(sdf_out))
    w.write(mol_best)
    w.close()

    # Convert to PDBQT using Meeko (official Vina 1.2 prep)
    pdbqt_out = PREP_LIG / f"{name}.pdbqt"
    method = "meeko"
    try:
        prep = MoleculePreparation(rigid_macrocycles=False)
        mol_setups = prep.prepare(mol_best)
        pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
        if not is_ok or not pdbqt_str.strip():
            raise RuntimeError(f"Meeko write failed: {err}")
        pdbqt_out.write_text(pdbqt_str)
    except Exception as e:
        method = f"obabel_fallback ({e})"
        subprocess.run(
            ["obabel", str(sdf_out), "-O", str(pdbqt_out), "--partialcharge", "gasteiger"],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )

    # Count rotatable bonds (TORSDOF) in PDBQT
    torsdof = None
    for line in pdbqt_out.read_text().splitlines():
        if line.startswith("TORSDOF"):
            torsdof = int(line.split()[1])
    heavy_atoms = mol.GetNumHeavyAtoms()
    print(f"  {name:15s} | {group:24s} | charge={formal_charge:+d} | HA={heavy_atoms:2d} | TORSDOF={torsdof} | {method}")
    return {
        "name": name,
        "group": group,
        "smiles_raw": smiles,
        "smiles_pH74": pH_smiles,
        "formal_charge_pH74": formal_charge,
        "heavy_atoms": heavy_atoms,
        "torsdof": torsdof,
        "sdf_3d": str(sdf_out),
        "pdbqt": str(pdbqt_out),
        "prep_method": method,
        "mmff_energy": round(best_e, 2) if best_e < 1e9 else None,
    }


prepared_ligands = []
for item in ligands_meta:
    info = prepare_ligand(item["name"], item["smiles"], item["group"])
    info["cid"] = item.get("cid")
    info["formula"] = item.get("formula")
    info["mw"] = item.get("mw")
    prepared_ligands.append(info)

with open(PREP_LIG / "ligands_prepared.json", "w") as f:
    json.dump(prepared_ligands, f, indent=2)

print("\nPreparation complete! Saved manifest to", PREP_LIG / "ligands_prepared.json")
