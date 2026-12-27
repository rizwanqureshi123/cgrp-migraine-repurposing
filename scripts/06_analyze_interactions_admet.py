#!/usr/bin/env python3
"""
Step 6: Detailed 3D Protein-Ligand Interaction Analysis (CLR-RAMP1 interface contacts,
H-bonds, salt bridges, pi-pi stacking, cation-pi, halogen bonds, hydrophobic contacts,
and gepant-pocket overlap), 2D Pharmacophore/Fingerprint Similarity to 2nd-gen Gepants,
and Physicochemical / Drug-likeness / PAINS / Translational Profiling.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, QED, MACCSkeys, AllChem
from rdkit.Chem.Pharm2D import Gobbi_Pharm2D, Generate
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from meeko import PDBQTMolecule, RDKitMolCreate

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
PREP_REC = BASE / "data" / "receptors" / "prepared"
PREP_LIG = BASE / "data" / "ligands" / "prepared"
SM_DIR = BASE / "results" / "small_molecules"
PEP_DIR = BASE / "results" / "peptide"
OUT_DIR = BASE / "results" / "analysis"
OUT_DIR.mkdir(parents=True, exist_ok=True)

with open(PREP_REC / "receptors_manifest.json") as f:
    receptors = json.load(f)
with open(PREP_LIG / "ligands_prepared.json") as f:
    ligs_list = json.load(f)
ligs_by_name = {x["name"]: x for x in ligs_list}

# Key known gepant-binding residues in human CLR (Chain A) and RAMP1 (Chain B)
# From ter Haar et al. 2010 (Structure 18:1083-1093) & Booe et al. 2015
KEY_CLR = {"A:ARG38", "A:ILE41", "A:MET42", "A:ASP70", "A:GLY71", "A:TRP72", "A:PHE92", "A:ASP94", "A:PHE95", "A:ARG119", "A:THR120", "A:TRP121", "A:THR122", "A:TYR124"}
KEY_RAMP1 = {"B:ARG67", "B:ALA70", "B:ASP71", "B:TRP74", "B:PHE83", "B:TRP84", "B:PRO85"}
ALL_KEY_POCKET = KEY_CLR | KEY_RAMP1

# Receptor aromatic ring definitions
AROM_RES = {
    "TRP": [["CG", "CD1", "NE1", "CE2", "CD2"], ["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"]],
    "PHE": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
    "TYR": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
    "HIS": [["CG", "ND1", "CE1", "NE2", "CD2"]],
}
NEG_ATOMS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
POS_ATOMS = {"LYS": {"NZ"}, "ARG": {"NH1", "NH2", "NE"}}
HB_DONOR_ACCEPTOR_REC = {"N", "O", "S"}


def load_receptor_atoms(rec_pdb):
    struct = PDBParser(QUIET=True).get_structure("rec", str(rec_pdb))[0]
    atoms = []
    arom_rings = []
    for ch in struct:
        for res in ch:
            if res.id[0] != " ":
                continue
            rlabel = f"{ch.id}:{res.resname.strip()}{res.id[1]}"
            subunit = "CLR" if ch.id == "A" else "RAMP1"
            res_atoms = {}
            for a in res.get_atoms():
                elem = a.element.strip().upper()
                if elem == "H":
                    continue
                aname = a.get_name().strip()
                res_atoms[aname] = a.coord
                atoms.append({
                    "chain": ch.id,
                    "subunit": subunit,
                    "resname": res.resname.strip(),
                    "resseq": res.id[1],
                    "rlabel": rlabel,
                    "aname": aname,
                    "elem": elem,
                    "coord": a.coord.astype(float),
                })
            rname = res.resname.strip()
            if rname in AROM_RES:
                for ring_names in AROM_RES[rname]:
                    if all(rn in res_atoms for rn in ring_names):
                        pts = np.array([res_atoms[rn] for rn in ring_names], dtype=float)
                        c = pts.mean(axis=0)
                        _, _, vh = np.linalg.svd(pts - c)
                        normal = vh[-1] / np.linalg.norm(vh[-1])
                        arom_rings.append({"rlabel": rlabel, "subunit": subunit, "centroid": c, "normal": normal})
    return atoms, arom_rings


def load_top1_pose_rdkit(pdbqt_path):
    pmol = PDBQTMolecule.from_file(str(pdbqt_path), skip_typing=True)
    m = RDKitMolCreate.from_pdbqt_mol(pmol)[0]
    sub = Chem.Mol(m)
    sub.RemoveAllConformers()
    sub.AddConformer(m.GetConformer(0), assignId=True)
    return sub


def analyze_pose_interactions(rec_atoms, rec_rings, lig_mol):
    """Compute geometric interactions between top-1 docked ligand (with H) and CLR-RAMP1."""
    conf = lig_mol.GetConformer()
    rec_coords = np.array([a["coord"] for a in rec_atoms])

    # Identify ligand atom properties
    lig_heavy = []
    for a in lig_mol.GetAtoms():
        z = a.GetAtomicNum()
        if z == 1:
            continue
        idx = a.GetIdx()
        pos = np.array(list(conf.GetAtomPosition(idx)), dtype=float)
        sym = a.GetSymbol().upper()
        n_h = sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1)
        fchg = a.GetFormalCharge()
        is_polar = sym in ("N", "O")
        is_donor = is_polar and n_h > 0
        is_acceptor = sym in ("N", "O") and (fchg <= 0)
        is_halogen = sym in ("CL", "BR", "I", "F")
        is_hydrophobic = (sym == "C" and not any(nb.GetAtomicNum() in (7, 8) for nb in a.GetNeighbors())) or sym in ("S", "CL", "BR", "F")
        lig_heavy.append({
            "idx": idx, "sym": sym, "pos": pos, "n_h": n_h, "fchg": fchg,
            "is_donor": is_donor, "is_acceptor": is_acceptor,
            "is_halogen": is_halogen, "is_hydrophobic": is_hydrophobic,
        })

    # Ligand aromatic rings
    lig_rings = []
    ri = lig_mol.GetRingInfo()
    for ring in ri.AtomRings():
        if len(ring) in (5, 6) and all(lig_mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            pts = np.array([list(conf.GetAtomPosition(i)) for i in ring], dtype=float)
            c = pts.mean(axis=0)
            _, _, vh = np.linalg.svd(pts - c)
            normal = vh[-1] / np.linalg.norm(vh[-1])
            lig_rings.append({"centroid": c, "normal": normal})

    hbonds = set()
    salt_bridges = set()
    pi_stack = set()
    cation_pi = set()
    halogen_bonds = set()
    hydrophobic = set()
    all_contact_res = set()
    hbond_details = []

    for la in lig_heavy:
        dists = np.linalg.norm(rec_coords - la["pos"], axis=1)
        close_idx = np.where(dists <= 4.5)[0]
        for j in close_idx:
            ra = rec_atoms[j]
            d = float(dists[j])
            rl = ra["rlabel"]
            if d <= 4.0:
                all_contact_res.add(rl)

            # Hydrogen bond (polar N/O - N/O <= 3.5 A)
            if d <= 3.5 and (la["is_donor"] or la["is_acceptor"]) and ra["elem"] in ("N", "O"):
                # Receptor backbone N is donor, O is acceptor; sidechain polar N/O can donate/accept
                rec_can_don = (ra["aname"] == "N") or (ra["resname"] in ("SER", "THR", "TYR", "ASN", "GLN", "HIS", "LYS", "ARG", "TRP") and ra["elem"] in ("N", "O"))
                rec_can_acc = (ra["aname"] == "O") or (ra["resname"] in ("ASP", "GLU", "SER", "THR", "TYR", "ASN", "GLN", "HIS") and ra["elem"] in ("N", "O"))
                if (la["is_donor"] and rec_can_acc) or (la["is_acceptor"] and rec_can_don):
                    hbonds.add(rl)
                    hbond_details.append((rl, ra["aname"], la["sym"], round(d, 2)))

            # Salt bridge (<= 4.0 A)
            if d <= 4.0:
                if la["fchg"] > 0 and ra["resname"] in NEG_ATOMS and ra["aname"] in NEG_ATOMS[ra["resname"]]:
                    salt_bridges.add(rl)
                if la["fchg"] < 0 and ra["resname"] in POS_ATOMS and ra["aname"] in POS_ATOMS[ra["resname"]]:
                    salt_bridges.add(rl)

            # Halogen bond (Cl/Br/F ... O/N <= 3.6 A)
            if d <= 3.6 and la["is_halogen"] and ra["elem"] in ("O", "N"):
                halogen_bonds.add(rl)

            # Hydrophobic (<= 4.0 A)
            if d <= 4.0 and la["is_hydrophobic"] and ra["elem"] in ("C", "S"):
                hydrophobic.add(rl)

    # Pi-pi stacking (centroid <= 5.5 A)
    for lr in lig_rings:
        for rr in rec_rings:
            dc = float(np.linalg.norm(lr["centroid"] - rr["centroid"]))
            if dc <= 5.5:
                cos_ang = abs(float(np.dot(lr["normal"], rr["normal"])))
                ang = np.degrees(np.arccos(np.clip(cos_ang, -1.0, 1.0)))
                style = "parallel" if ang < 35 else ("T-shaped" if ang > 55 else "offset")
                pi_stack.add(f"{rr['rlabel']}({style})")
                all_contact_res.add(rr["rlabel"])

    # Cation-pi (charged atom to aromatic ring centroid <= 5.0 A)
    for la in lig_heavy:
        if la["fchg"] > 0:
            for rr in rec_rings:
                if np.linalg.norm(la["pos"] - rr["centroid"]) <= 5.0:
                    cation_pi.add(rr["rlabel"])
    for ra in rec_atoms:
        if ra["resname"] in POS_ATOMS and ra["aname"] in POS_ATOMS[ra["resname"]]:
            for lr in lig_rings:
                if np.linalg.norm(ra["coord"] - lr["centroid"]) <= 5.0:
                    cation_pi.add(ra["rlabel"])

    clr_res = sorted(r for r in all_contact_res if r.startswith("A:"))
    ramp1_res = sorted(r for r in all_contact_res if r.startswith("B:"))
    key_hits = sorted(all_contact_res & ALL_KEY_POCKET)

    # Deduplicate best H-bond distance per residue
    hb_min = {}
    for rl, raname, lsym, dist in hbond_details:
        if rl not in hb_min or dist < hb_min[rl][2]:
            hb_min[rl] = (raname, lsym, dist)

    return {
        "n_clr_contacts": len(clr_res),
        "n_ramp1_contacts": len(ramp1_res),
        "bridges_heterodimer": (len(clr_res) >= 2 and len(ramp1_res) >= 2),
        "n_key_gepant_residues": len(key_hits),
        "key_gepant_pct": round(100.0 * len(key_hits) / len(ALL_KEY_POCKET), 1),
        "n_hbonds": len(hbonds),
        "n_salt_bridges": len(salt_bridges),
        "n_pi_stack": len(pi_stack),
        "n_cation_pi": len(cation_pi),
        "n_halogen_bonds": len(halogen_bonds),
        "n_hydrophobic_res": len(hydrophobic),
        "hbonds_res": sorted(hbonds),
        "hbond_details": {k: f"{v[0]}-{v[1]} ({v[2]}A)" for k, v in sorted(hb_min.items())},
        "salt_bridges_res": sorted(salt_bridges),
        "pi_stack_res": sorted(pi_stack),
        "cation_pi_res": sorted(cation_pi),
        "halogen_res": sorted(halogen_bonds),
        "hydrophobic_res": sorted(hydrophobic),
        "clr_contacts": clr_res,
        "ramp1_contacts": ramp1_res,
        "all_contacts": sorted(all_contact_res),
    }


print("=== 1. Analyzing 3D Protein-Ligand Interactions (3N7R, 3N7S, 6ZHO + 4RWG peptides) ===")
rec_cache = {pid: load_receptor_atoms(receptors[pid]["receptor_pdb"]) for pid in ("3N7R", "3N7S", "6ZHO", "4RWG")}

# Crystal reference Telcagepant in 3N7R
from rdkit.Chem import AllChem as AC
tmpl_tel = Chem.RemoveHs(Chem.MolFromSmiles(ligs_by_name["Telcagepant"]["smiles_pH74"]))
cryst_tel = AC.AssignBondOrdersFromTemplate(tmpl_tel, Chem.MolFromPDBFile(receptors["3N7R"]["native_ligand_pdb"], removeHs=True, sanitize=False))
cryst_tel = Chem.AddHs(cryst_tel, addCoords=True)
cryst_tel_int = analyze_pose_interactions(*rec_cache["3N7R"], cryst_tel)
tel_ref_contacts = set(cryst_tel_int["all_contacts"])
print(f"Crystal 3N7R Telcagepant: CLR={cryst_tel_int['n_clr_contacts']}, RAMP1={cryst_tel_int['n_ramp1_contacts']}, "
      f"HB={cryst_tel_int['hbonds_res']}, Pi={cryst_tel_int['pi_stack_res']}")

interaction_rows = []
detailed_interactions = {"3N7R_Telcagepant_crystal": cryst_tel_int}

# Small molecules across 3N7R, 3N7S, 6ZHO (Vina top-1 poses)
sm_df = pd.read_csv(SM_DIR / "ensemble_docking_raw.csv")
sm_vina = sm_df[sm_df["scoring_function"] == "vina"]
for _, r in sm_vina.iterrows():
    pid = r["pdb_id"]
    lname = r["ligand"]
    mol = load_top1_pose_rdkit(r["pose_file"])
    res = analyze_pose_interactions(*rec_cache[pid], mol)
    # Jaccard overlap with crystal Telcagepant pocket contacts
    cur_set = set(res["all_contacts"])
    jacc = len(cur_set & tel_ref_contacts) / max(1, len(cur_set | tel_ref_contacts))
    res["telcagepant_pocket_jaccard"] = round(jacc, 3)
    detailed_interactions[f"{pid}_{lname}_vina"] = res
    interaction_rows.append({
        "pdb_id": pid,
        "ligand": lname,
        "group": r["group"],
        "vina_kcal_mol": r["top1_kcal_mol"],
        "n_clr_contacts": res["n_clr_contacts"],
        "n_ramp1_contacts": res["n_ramp1_contacts"],
        "bridges_heterodimer": res["bridges_heterodimer"],
        "n_key_gepant_residues": res["n_key_gepant_residues"],
        "telcagepant_jaccard": res["telcagepant_pocket_jaccard"],
        "n_hbonds": res["n_hbonds"],
        "n_salt_bridges": res["n_salt_bridges"],
        "n_pi_stack": res["n_pi_stack"],
        "n_cation_pi": res["n_cation_pi"],
        "n_halogen_bonds": res["n_halogen_bonds"],
        "n_hydrophobic_res": res["n_hydrophobic_res"],
        "hbonds": "; ".join(res["hbonds_res"]),
        "salt_bridges": "; ".join(res["salt_bridges_res"]),
        "pi_stack": "; ".join(res["pi_stack_res"]),
        "key_clr_ramp1_contacts": "; ".join(sorted(cur_set & ALL_KEY_POCKET)),
    })

# Peptides across 4RWG, 3N7S, 6ZHO (Vina top-1 poses)
pep_csv = PEP_DIR / "peptide_docking_results.csv"
if pep_csv.exists():
    pep_df = pd.read_csv(pep_csv)
    for _, r in pep_df[pep_df["scoring_function"] == "vina"].iterrows():
        pid = r["pdb_id"]
        lname = r["ligand"]
        mol = load_top1_pose_rdkit(r["pose_file"])
        res = analyze_pose_interactions(*rec_cache[pid], mol)
        cur_set = set(res["all_contacts"])
        jacc = len(cur_set & tel_ref_contacts) / max(1, len(cur_set | tel_ref_contacts))
        res["telcagepant_pocket_jaccard"] = round(jacc, 3)
        detailed_interactions[f"{pid}_{lname}_vina"] = res
        interaction_rows.append({
            "pdb_id": pid,
            "ligand": lname,
            "group": r["group"],
            "vina_kcal_mol": r["best_kcal_mol"],
            "n_clr_contacts": res["n_clr_contacts"],
            "n_ramp1_contacts": res["n_ramp1_contacts"],
            "bridges_heterodimer": res["bridges_heterodimer"],
            "n_key_gepant_residues": res["n_key_gepant_residues"],
            "telcagepant_jaccard": res["telcagepant_pocket_jaccard"],
            "n_hbonds": res["n_hbonds"],
            "n_salt_bridges": res["n_salt_bridges"],
            "n_pi_stack": res["n_pi_stack"],
            "n_cation_pi": res["n_cation_pi"],
            "n_halogen_bonds": res["n_halogen_bonds"],
            "n_hydrophobic_res": res["n_hydrophobic_res"],
            "hbonds": "; ".join(res["hbonds_res"]),
            "salt_bridges": "; ".join(res["salt_bridges_res"]),
            "pi_stack": "; ".join(res["pi_stack_res"]),
            "key_clr_ramp1_contacts": "; ".join(sorted(cur_set & ALL_KEY_POCKET)),
        })

df_int = pd.DataFrame(interaction_rows)
df_int.to_csv(OUT_DIR / "protein_ligand_interactions.csv", index=False)
with open(OUT_DIR / "detailed_interactions.json", "w") as f:
    json.dump(detailed_interactions, f, indent=2)
print(df_int[df_int["pdb_id"] == "3N7R"][["ligand", "vina_kcal_mol", "n_clr_contacts", "n_ramp1_contacts", "n_key_gepant_residues", "telcagepant_jaccard", "n_hbonds", "n_pi_stack", "hbonds"]].to_string(index=False))

print("\n=== 2. 2D Fingerprint, MACCS & Gobbi Pharmacophore Similarity to 2nd-Gen Gepants ===")
GEPANT_REFS = ["Rimegepant", "Ubrogepant", "Atogepant", "Telcagepant", "Olcegepant"]
GEN2_REFS = ["Rimegepant", "Ubrogepant", "Atogepant"]

mols_neutral = {}
fps_morgan = {}
fps_maccs = {}
fps_pharm = {}
for item in ligs_list:
    if item["name"] == "QLQ_6ZHO":
        continue
    m = Chem.MolFromSmiles(item["smiles_raw"])
    mols_neutral[item["name"]] = m
    fps_morgan[item["name"]] = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048)
    fps_maccs[item["name"]] = MACCSkeys.GenMACCSKeys(m)
    fps_pharm[item["name"]] = Generate.Gen2DFingerprint(m, Gobbi_Pharm2D.factory)

sim_rows = []
for item in ligs_list:
    name = item["name"]
    if name == "QLQ_6ZHO":
        continue
    row = {"ligand": name, "group": item["group"]}
    morg_g2, maccs_g2, pharm_g2 = [], [], []
    for ref in GEPANT_REFS:
        tm = DataStructs.TanimotoSimilarity(fps_morgan[name], fps_morgan[ref])
        tk = DataStructs.TanimotoSimilarity(fps_maccs[name], fps_maccs[ref])
        tp = DataStructs.TanimotoSimilarity(fps_pharm[name], fps_pharm[ref])
        row[f"morgan_{ref}"] = round(tm, 3)
        row[f"maccs_{ref}"] = round(tk, 3)
        row[f"pharm2d_{ref}"] = round(tp, 3)
        if ref in GEN2_REFS:
            morg_g2.append(tm)
            maccs_g2.append(tk)
            pharm_g2.append(tp)
    row["mean_gen2_morgan"] = round(float(np.mean(morg_g2)), 3)
    row["mean_gen2_maccs"] = round(float(np.mean(maccs_g2)), 3)
    row["mean_gen2_pharm2d"] = round(float(np.mean(pharm_g2)), 3)
    sim_rows.append(row)

df_sim = pd.DataFrame(sim_rows)
df_sim.to_csv(OUT_DIR / "gepant_similarity.csv", index=False)
print(df_sim[["ligand", "group", "mean_gen2_morgan", "mean_gen2_maccs", "mean_gen2_pharm2d", "maccs_Rimegepant", "pharm2d_Rimegepant"]].to_string(index=False))

print("\n=== 3. Physicochemical, Drug-Likeness, PAINS/Brenk & Translational ADMET Profile ===")
params_pains = FilterCatalogParams()
params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
pains_cat = FilterCatalog(params_pains)

params_brenk = FilterCatalogParams()
params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
brenk_cat = FilterCatalog(params_brenk)

CLINICAL_META = {
    "Loratadine": ("H1 antihistamine (2nd-gen)", "Low (peripheral-selective)", "OTC / widely available & inexpensive in Pakistan", "Clean safety; minimal sedation; prodrug -> Desloratadine"),
    "Desloratadine": ("H1 antihistamine (active metabolite)", "Low (peripheral-selective)", "OTC / widely available & inexpensive in Pakistan", "Very clean safety profile; long half-life (27 h); zero QTc risk"),
    "Candesartan": ("ARB (AT1 antagonist)", "Low-Moderate (peripheral vascular + TG)", "Widely available & affordable in Pakistan", "Clinically validated migraine preventive (Level A/B, 16 mg/day); excellent safety; hypotension caution"),
    "Sunitinib": ("Multi-RTK oncology inhibitor", "Low (P-gp substrate)", "Restricted oncology drug; expensive", "HIGH TOXICITY: cardiotoxicity, myelosuppression, hepatotoxicity — unsuitable for benign migraine"),
    "Domperidone": ("Peripheral D2 antagonist (antiemetic)", "Low (peripheral-selective)", "Widely available & inexpensive in Pakistan", "Already used off-label for migraine nausea; CAUTION: dose-dependent QT prolongation / cardiac arrhythmia"),
    "Ketoconazole": ("Azole antifungal (CYP51 inhibitor)", "Low", "Widely available in Pakistan (oral restricted)", "FDA BLACK BOX WARNING: severe hepatotoxicity, adrenal suppression, potent CYP3A4 inhibitor — poor chronic suitability"),
    "Octreotide": ("Somatostatin analog (cyclic octapeptide)", "Very low (injectable peptide)", "Hospital injectable; moderately expensive", "Poor oral bioavailability (SC/IV required, contradicts oral dose table!); GI/biliary side effects"),
    "Rimegepant": ("2nd-gen Gepant (CGRP-R antagonist)", "Low (peripheral TG/dura)", "Unavailable / costly in Pakistan (Positive Control)", "FDA-approved acute + preventive migraine drug (75 mg ODT)"),
    "Ubrogepant": ("2nd-gen Gepant (CGRP-R antagonist)", "Low (peripheral TG/dura)", "Unavailable / costly in Pakistan", "FDA-approved acute migraine drug (50-100 mg)"),
    "Atogepant": ("2nd-gen Gepant (CGRP-R antagonist)", "Low (peripheral TG/dura)", "Unavailable / costly in Pakistan", "FDA-approved preventive migraine drug (10-60 mg)"),
    "Telcagepant": ("1st-gen Gepant (discontinued)", "Low", "Discontinued (hepatotoxicity)", "Co-crystallized in 3N7R; discontinued due to liver transaminase elevations"),
    "Olcegepant": ("1st-gen Gepant (IV, discontinued)", "Very low", "Discontinued (poor oral PK)", "Co-crystallized in 3N7S; picomolar potency but poor oral bioavailability"),
    "Pentagastrin": ("Synthetic gastrin pentapeptide", "Very low (parenteral)", "Diagnostic agent", "Benchmark repurposed CGRP-R peptide from Aksoydan & Durdagi (2022b)"),
}

admet_rows = []
for item in ligs_list:
    name = item["name"]
    if name == "QLQ_6ZHO":
        continue
    m = mols_neutral[name]
    mw = round(Descriptors.MolWt(m), 2)
    logp = round(Crippen.MolLogP(m), 2)
    hbd = Lipinski.NumHDonors(m)
    hba = Lipinski.NumHAcceptors(m)
    tpsa = round(rdMolDescriptors.CalcTPSA(m), 2)
    rotb = Lipinski.NumRotatableBonds(m)
    arom_rings = rdMolDescriptors.CalcNumAromaticRings(m)
    rings = rdMolDescriptors.CalcNumRings(m)
    fsp3 = round(rdMolDescriptors.CalcFractionCSP3(m), 3)
    qed_val = round(QED.qed(m), 3)
    lip_viol = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    veber_ok = (tpsa <= 140) and (rotb <= 10)
    # Peripheral trigeminal ganglion sits OUTSIDE the BBB; evaluate predicted passive BBB
    bbb_pred = "High (CNS-penetrant)" if (tpsa < 60 and mw < 400 and hbd <= 2 and 1.0 <= logp <= 4.5) else (
        "Moderate" if (tpsa < 90 and mw < 450 and hbd <= 3) else "Low (Peripheral-restricted)"
    )
    pains_hits = [e.GetDescription() for e in pains_cat.GetMatches(m)]
    brenk_hits = [e.GetDescription() for e in brenk_cat.GetMatches(m)]
    ind, bbb_lit, avail, safety = CLINICAL_META.get(name, ("", "", "", ""))
    admet_rows.append({
        "ligand": name,
        "group": item["group"],
        "charge_pH74": item["formal_charge_pH74"],
        "MW": mw,
        "cLogP": logp,
        "HBD": hbd,
        "HBA": hba,
        "TPSA": tpsa,
        "RotBonds": rotb,
        "TotalRings": rings,
        "AromRings": arom_rings,
        "Fsp3": fsp3,
        "QED": qed_val,
        "Lipinski_Violations": lip_viol,
        "Veber_Oral_Pass": veber_ok,
        "Predicted_BBB": bbb_pred,
        "PAINS_Alerts": "; ".join(pains_hits) if pains_hits else "None",
        "Brenk_Alerts": "; ".join(brenk_hits) if brenk_hits else "None",
        "Primary_Indication": ind,
        "Pakistan_Availability": avail,
        "Translational_Safety_Notes": safety,
    })

df_admet = pd.DataFrame(admet_rows)
df_admet.to_csv(OUT_DIR / "admet_druglikeness_profile.csv", index=False)
print(df_admet[["ligand", "MW", "cLogP", "TPSA", "HBD", "HBA", "QED", "Lipinski_Violations", "Veber_Oral_Pass", "PAINS_Alerts"]].to_string(index=False))
print("\nAnalysis Step 6 complete!")
