#!/usr/bin/env python3
"""
Step 4: Ensemble Virtual Screening of the 6 Shortlisted Small-Molecule Candidates
and 5 Reference Gepants across 3 human CLR-RAMP1 crystal structures (3N7R, 3N7S, 6ZHO)
using BOTH AutoDock Vina and Vinardo scoring functions.
Auto-resumes from existing pose PDBQT files so no compute is ever wasted.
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
OUT_DIR = BASE / "results" / "small_molecules"
POSES_DIR = OUT_DIR / "poses"
PART_DIR = OUT_DIR / "parts"
POSES_DIR.mkdir(parents=True, exist_ok=True)
PART_DIR.mkdir(parents=True, exist_ok=True)

with open(PREP_REC / "receptors_manifest.json") as f:
    receptors = json.load(f)
with open(PREP_LIG / "ligands_prepared.json") as f:
    all_ligs = json.load(f)

SMALL_MOLS = [
    x for x in all_ligs
    if x["group"] in ("candidate_small_molecule", "reference_gepant")
]


def parse_pdbqt_energies(pdbqt_path):
    energies = []
    for line in Path(pdbqt_path).read_text().splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            energies.append(float(line.split()[3]))
    return energies


def run_receptor_sf(pdb_id, sf):
    rec = receptors[pdb_id]
    rows = []
    print(f"\n=== Grid: {pdb_id} | {sf} (center={rec['box_center']}, size={rec['box_size']}) ===", flush=True)
    v = None

    for lig in SMALL_MOLS:
        ex = 10 if lig["torsdof"] >= 12 else 16
        pose_file = POSES_DIR / f"{pdb_id}_{lig['name']}_{sf}.pdbqt"
        if pose_file.exists() and pose_file.stat().st_size > 200:
            e_list = parse_pdbqt_energies(pose_file)
            elapsed = 0.0
            tag = "CACHED"
        else:
            if v is None:
                v = Vina(sf_name=sf, cpu=4, seed=42, verbosity=0)
                v.set_receptor(rec["receptor_pdbqt"])
                v.compute_vina_maps(center=rec["box_center"], box_size=rec["box_size"])
            t0 = time.time()
            v.set_ligand_from_file(lig["pdbqt"])
            v.dock(exhaustiveness=ex, n_poses=20)
            energies = v.energies(n_poses=20)
            v.write_poses(str(pose_file), n_poses=10, overwrite=True)
            e_list = [float(e[0]) for e in energies]
            elapsed = round(time.time() - t0, 1)
            tag = f"{elapsed}s"

        top1 = e_list[0]
        top3_mean = float(np.mean(e_list[:min(3, len(e_list))]))
        top5_mean = float(np.mean(e_list[:min(5, len(e_list))]))
        le = -top1 / lig["heavy_atoms"]
        rows.append({
            "pdb_id": pdb_id,
            "scoring_function": sf,
            "exhaustiveness": ex,
            "ligand": lig["name"],
            "group": lig["group"],
            "heavy_atoms": lig["heavy_atoms"],
            "mw": lig["mw"],
            "charge_pH74": lig["formal_charge_pH74"],
            "torsdof": lig["torsdof"],
            "top1_kcal_mol": round(top1, 3),
            "top3_mean_kcal_mol": round(top3_mean, 3),
            "top5_mean_kcal_mol": round(top5_mean, 3),
            "ligand_efficiency": round(le, 4),
            "n_poses": len(e_list),
            "pose_file": str(pose_file),
            "elapsed_s": elapsed,
        })
        print(f"  {lig['name']:15s} ({lig['group'][:4]}) | Top1={top1:7.3f} | Top3={top3_mean:7.3f} | LE={le:.3f} | {tag}", flush=True)

    df = pd.DataFrame(rows)
    out_csv = PART_DIR / f"dock_{pdb_id}_{sf}.csv"
    df.to_csv(out_csv, index=False)
    print(f"Saved {out_csv} ({len(df)} rows)", flush=True)


def run_repro():
    """3 independent seeds (42, 123, 777) on primary receptor 3N7R (Vina) for all 6 candidates + Rimegepant + Telcagepant."""
    print("\n=== Reproducibility Check (3 seeds on 3N7R, Vina, ex=16) ===", flush=True)
    rec = receptors["3N7R"]
    check_names = {"Loratadine", "Desloratadine", "Candesartan", "Sunitinib", "Domperidone", "Ketoconazole", "Rimegepant", "Telcagepant"}
    repro_rows = []
    p3n7r = PART_DIR / "dock_3N7R_vina.csv"
    if p3n7r.exists():
        d42 = pd.read_csv(p3n7r)
        d42 = d42[d42["ligand"].isin(check_names)]
        for _, r in d42.iterrows():
            repro_rows.append({"pdb_id": "3N7R", "ligand": r["ligand"], "seed": 42, "top1_kcal_mol": r["top1_kcal_mol"]})
        seeds_to_run = [123, 777]
    else:
        seeds_to_run = [42, 123, 777]

    for seed in seeds_to_run:
        v = Vina(sf_name="vina", cpu=4, seed=seed, verbosity=0)
        v.set_receptor(rec["receptor_pdbqt"])
        v.compute_vina_maps(center=rec["box_center"], box_size=rec["box_size"])
        for lig in SMALL_MOLS:
            if lig["name"] not in check_names:
                continue
            t0 = time.time()
            v.set_ligand_from_file(lig["pdbqt"])
            v.dock(exhaustiveness=16, n_poses=10)
            e0 = float(v.energies(n_poses=5)[0][0])
            repro_rows.append({"pdb_id": "3N7R", "ligand": lig["name"], "seed": seed, "top1_kcal_mol": round(e0, 3)})
            print(f"  3N7R | seed={seed} | {lig['name']:15s} | {e0:7.3f} kcal/mol | {time.time()-t0:.1f}s", flush=True)

    df_repro = pd.DataFrame(repro_rows)
    df_repro.to_csv(OUT_DIR / "reproducibility_3seeds.csv", index=False)
    summ = df_repro.groupby(["pdb_id", "ligand"])["top1_kcal_mol"].agg(["mean", "std", "min", "max"]).reset_index()
    summ["std"] = summ["std"].round(3)
    summ["mean"] = summ["mean"].round(3)
    summ.to_csv(OUT_DIR / "reproducibility_summary.csv", index=False)
    print(summ.to_string(index=False), flush=True)


def merge_all():
    dfs = []
    for p in ("3N7R", "3N7S", "6ZHO"):
        for s in ("vina", "vinardo"):
            f = PART_DIR / f"dock_{p}_{s}.csv"
            assert f.exists(), f"Missing {f}"
            dfs.append(pd.read_csv(f))
    df = pd.concat(dfs, ignore_index=True)
    df.to_csv(OUT_DIR / "ensemble_docking_raw.csv", index=False)

    piv = df.pivot_table(index=["ligand", "group", "heavy_atoms", "mw", "charge_pH74"],
                         columns=["pdb_id", "scoring_function"], values="top1_kcal_mol")
    piv.columns = [f"{p}_{s}" for p, s in piv.columns]
    piv = piv.reset_index()

    vina_cols = [c for c in piv.columns if c.endswith("_vina")]
    vinardo_cols = [c for c in piv.columns if c.endswith("_vinardo")]
    all_score_cols = vina_cols + vinardo_cols

    piv["vina_mean"] = piv[vina_cols].mean(axis=1).round(3)
    piv["vina_sd"] = piv[vina_cols].std(axis=1).round(3)
    piv["vinardo_mean"] = piv[vinardo_cols].mean(axis=1).round(3)
    piv["vinardo_sd"] = piv[vinardo_cols].std(axis=1).round(3)
    piv["consensus_mean"] = piv[all_score_cols].mean(axis=1).round(3)
    piv["best_affinity"] = piv[all_score_cols].min(axis=1).round(3)
    piv["mean_LE_vina"] = (-piv["vina_mean"] / piv["heavy_atoms"]).round(4)

    z_mat = pd.DataFrame(index=piv.index)
    for c in all_score_cols:
        z_mat[c] = (piv[c] - piv[c].mean()) / piv[c].std(ddof=0)
    piv["consensus_zscore"] = z_mat.mean(axis=1).round(3)

    r_mat = pd.DataFrame(index=piv.index)
    for c in all_score_cols:
        r_mat[c] = piv[c].rank(ascending=True)
    piv["consensus_rank_avg"] = r_mat.mean(axis=1).round(2)

    piv = piv.sort_values("consensus_zscore", ascending=True).reset_index(drop=True)
    piv.to_csv(OUT_DIR / "ensemble_consensus_summary.csv", index=False)
    print("\n=== ENSEMBLE CONSENSUS SUMMARY ===")
    print(piv[["ligand", "group", "3N7R_vina", "3N7S_vina", "6ZHO_vina", "vina_mean", "vinardo_mean", "mean_LE_vina", "consensus_zscore", "consensus_rank_avg"]].to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", choices=["3N7R", "3N7S", "6ZHO"])
    ap.add_argument("--sf", choices=["vina", "vinardo"])
    ap.add_argument("--repro", action="store_true")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.receptor:
        sfs = [args.sf] if args.sf else ["vina", "vinardo"]
        for s in sfs:
            run_receptor_sf(args.receptor, s)
    if args.repro:
        run_repro()
    if args.merge:
        merge_all()
