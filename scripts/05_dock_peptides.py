#!/usr/bin/env python3
"""
Step 5: Separate Peptide Evaluation — Octreotide (Candidate #7) vs. Pentagastrin
(Aksoydan & Durdagi, 2022b benchmark) across CGRP peptide-bound (4RWG) and
antagonist-bound (3N7S, 6ZHO) human CLR-RAMP1 ectodomain clefts.
Explicitly separated from small molecules per Synopsis Section 11.2.
Auto-resumes per (pdb_id, sf, ligand, seed) so runs never waste compute.
"""
import argparse
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from vina import Vina

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
PREP_REC = BASE / "data" / "receptors" / "prepared"
PREP_LIG = BASE / "data" / "ligands" / "prepared"
OUT_DIR = BASE / "results" / "peptide"
POSES_DIR = OUT_DIR / "poses"
PART_DIR = OUT_DIR / "parts"
POSES_DIR.mkdir(parents=True, exist_ok=True)
PART_DIR.mkdir(parents=True, exist_ok=True)

with open(PREP_REC / "receptors_manifest.json") as f:
    receptors = json.load(f)
with open(PREP_LIG / "ligands_prepared.json") as f:
    ligs_by_name = {x["name"]: x for x in json.load(f)}

PEPTIDES = [ligs_by_name["Octreotide"], ligs_by_name["Pentagastrin"]]
PEPTIDE_BOXES = {
    "4RWG": (receptors["4RWG"]["box_center"], [30.0, 30.0, 30.0]),  # Native CGRP peptide-binding cleft
    "3N7S": (receptors["3N7S"]["box_center"], [28.0, 28.0, 28.0]),  # Antagonist pocket (Olcegepant state)
    "6ZHO": (receptors["6ZHO"]["box_center"], [28.0, 28.0, 28.0]),  # High-res 1.60 A pocket
}


def parse_top1(pdbqt_path):
    for line in Path(pdbqt_path).read_text().splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            return float(line.split()[3])
    return None


def run_receptor_sf(pdb_id, sf, seeds=(42, 123), cpu=4):
    center, box_size = PEPTIDE_BOXES[pdb_id]
    rec = receptors[pdb_id]
    rows = []
    print(f"\n=== Peptide Grid: {pdb_id} | {sf} (box={box_size}, seeds={seeds}, cpu={cpu}) ===", flush=True)
    for lig in PEPTIDES:
        seed_scores = []
        best_overall = float("inf")
        best_pose_path = POSES_DIR / f"{pdb_id}_{lig['name']}_{sf}.pdbqt"
        best_seed_file = None
        for seed in seeds:
            seed_file = POSES_DIR / f"{pdb_id}_{lig['name']}_{sf}_s{seed}.pdbqt"
            if seed_file.exists() and seed_file.stat().st_size > 200:
                e0 = parse_top1(seed_file)
                tag = "CACHED"
            else:
                t0 = time.time()
                v = Vina(sf_name=sf, cpu=cpu, seed=seed, verbosity=0)
                v.set_receptor(rec["receptor_pdbqt"])
                v.compute_vina_maps(center=center, box_size=box_size)
                v.set_ligand_from_file(lig["pdbqt"])
                v.dock(exhaustiveness=8, n_poses=15)
                energies = v.energies(n_poses=15)
                e0 = float(energies[0][0])
                v.write_poses(str(seed_file), n_poses=10, overwrite=True)
                tag = f"{time.time()-t0:.1f}s"
            seed_scores.append(e0)
            if e0 < best_overall:
                best_overall = e0
                best_seed_file = seed_file
            print(f"  {lig['name']:13s} | seed={seed:<3} | Top1={e0:7.3f} kcal/mol | {tag}", flush=True)

        best_pose_path.write_text(best_seed_file.read_text())
        mean_e = float(np.mean(seed_scores))
        sd_e = float(np.std(seed_scores, ddof=1)) if len(seed_scores) > 1 else 0.0
        le = -best_overall / lig["heavy_atoms"]
        rows.append({
            "pdb_id": pdb_id,
            "scoring_function": sf,
            "ligand": lig["name"],
            "group": lig["group"],
            "heavy_atoms": lig["heavy_atoms"],
            "mw": lig["mw"],
            "torsdof": lig["torsdof"],
            "charge_pH74": lig["formal_charge_pH74"],
            "n_seeds": len(seeds),
            "best_kcal_mol": round(best_overall, 3),
            "mean_seed_kcal_mol": round(mean_e, 3),
            "sd_seed_kcal_mol": round(sd_e, 3),
            "ligand_efficiency": round(le, 4),
            "pose_file": str(best_pose_path),
        })
    df = pd.DataFrame(rows)
    df.to_csv(PART_DIR / f"pep_{pdb_id}_{sf}.csv", index=False)
    print(f"Saved {PART_DIR / f'pep_{pdb_id}_{sf}.csv'}", flush=True)


def merge_all():
    dfs = []
    for p in ("4RWG", "3N7S", "6ZHO"):
        for s in ("vina", "vinardo"):
            f = PART_DIR / f"pep_{p}_{s}.csv"
            if f.exists():
                dfs.append(pd.read_csv(f))
    df = pd.concat(dfs, ignore_index=True)
    df.to_csv(OUT_DIR / "peptide_docking_results.csv", index=False)
    print("\n=== SEPARATE PEPTIDE EVALUATION SUMMARY ===")
    print(df[["pdb_id", "scoring_function", "ligand", "best_kcal_mol", "mean_seed_kcal_mol", "sd_seed_kcal_mol", "ligand_efficiency"]].to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", choices=["4RWG", "3N7S", "6ZHO"])
    ap.add_argument("--sf", choices=["vina", "vinardo"])
    ap.add_argument("--seeds", default="42,123")
    ap.add_argument("--cpu", type=int, default=4)
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    seeds = tuple(int(x) for x in args.seeds.split(","))
    if args.receptor:
        sfs = [args.sf] if args.sf else ["vina", "vinardo"]
        for s in sfs:
            run_receptor_sf(args.receptor, s, seeds=seeds, cpu=args.cpu)
    if args.merge:
        merge_all()
