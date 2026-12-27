#!/usr/bin/env python3
"""
Step 7: Generate 6 Publication-Grade 300-DPI Figures (PNG + SVG) — polished layout
with zero label overlaps for thesis and manuscript inclusion.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
from meeko import PDBQTMolecule, RDKitMolCreate

BASE = Path("/home/antigravity/hafsa_cgrp_docking")
VAL_DIR = BASE / "results" / "validation"
SM_DIR = BASE / "results" / "small_molecules"
PEP_DIR = BASE / "results" / "peptide"
AN_DIR = BASE / "results" / "analysis"
PREP_REC = BASE / "data" / "receptors" / "prepared"
PREP_LIG = BASE / "data" / "ligands" / "prepared"
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.labelweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

with open(PREP_REC / "receptors_manifest.json") as f:
    receptors = json.load(f)
with open(PREP_LIG / "ligands_prepared.json") as f:
    ligs_by_name = {x["name"]: x for x in json.load(f)}


def save_fig(fig, stem):
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved {stem}.png & .svg")


# ==============================================================================
# FIGURE 1: Redocking Validation (RMSD bars + 2D atomic overlay)
# ==============================================================================
def make_fig1():
    val_df = pd.read_csv(VAL_DIR / "redocking_validation.csv")
    cryst_df = val_df[val_df["mode"] == "crystal_ring"].copy()
    cryst_df["label"] = cryst_df["pdb_id"] + " (" + cryst_df["ccd_id"] + ")\n" + cryst_df["scoring_function"].str.capitalize()

    fig = plt.figure(figsize=(13.2, 4.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.34)

    ax1 = fig.add_subplot(gs[0, 0])
    colors = ["#1f77b4" if sf == "vina" else "#ff7f0e" for sf in cryst_df["scoring_function"]]
    x = np.arange(len(cryst_df))
    bars = ax1.bar(x, cryst_df["top1_rmsd_A"], color=colors, width=0.56, edgecolor="#222222", linewidth=0.8)
    ax1.axhline(2.0, color="#2ca02c", linestyle="--", linewidth=1.6, label="Validation Threshold (2.0 Å)")
    ax1.axhline(1.0, color="#7f7f7f", linestyle=":", linewidth=1.1, label="Sub-Ångström Precision (1.0 Å)")
    for b, r, sc in zip(bars, cryst_df["top1_rmsd_A"], cryst_df["top1_affinity_kcal_mol"]):
        ax1.text(b.get_x() + b.get_width() / 2, r + 0.06, f"{r:.2f} Å\n({sc:.1f})",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1a1a1a")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cryst_df["label"], fontsize=8.8)
    ax1.set_ylim(0, 2.45)
    ax1.set_ylabel("Top-1 Heavy-Atom In-Place RMSD (Å)")
    ax1.set_title("A. Co-Crystal Redocking Validation (CLR–RAMP1)", pad=10)
    ax1.legend(loc="upper left", frameon=True, fontsize=8.5)
    ax1.grid(axis="y", alpha=0.25)

    ax2 = fig.add_subplot(gs[0, 1])
    cryst_mol = Chem.MolFromPDBFile(receptors["3N7R"]["native_ligand_pdb"], removeHs=True, sanitize=False)
    tmpl = Chem.RemoveHs(Chem.MolFromSmiles(ligs_by_name["Telcagepant"]["smiles_pH74"]))
    cryst_mol = AllChem.AssignBondOrdersFromTemplate(tmpl, cryst_mol)
    pmol = PDBQTMolecule.from_file(str(VAL_DIR / "redock_3N7R_Telcagepant_crystal_ring_vina.pdbqt"), skip_typing=True)
    dock_mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(pmol)[0])

    c_conf = cryst_mol.GetConformer()
    d_conf = dock_mol.GetConformer(0)
    c_pts = np.array([list(c_conf.GetAtomPosition(i)) for i in range(cryst_mol.GetNumAtoms())])
    d_pts = np.array([list(d_conf.GetAtomPosition(i)) for i in range(dock_mol.GetNumAtoms())])
    mean_c = c_pts.mean(axis=0)
    _, _, vh = np.linalg.svd(c_pts - mean_c)
    basis = vh[:2].T
    c2d = (c_pts - mean_c) @ basis
    d2d = (d_pts - mean_c) @ basis

    for b in cryst_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ax2.plot([c2d[i, 0], c2d[j, 0]], [c2d[i, 1], c2d[j, 1]], color="#1f77b4", lw=2.8, alpha=0.85, zorder=2)
    for b in dock_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ax2.plot([d2d[i, 0], d2d[j, 0]], [d2d[i, 1], d2d[j, 1]], color="#d62728", lw=1.6, linestyle="--", alpha=0.95, zorder=3)
    ax2.scatter(c2d[:, 0], c2d[:, 1], s=26, color="#1f77b4", edgecolor="white", lw=0.4, zorder=4, label="Crystal Telcagepant (3N7R)")
    ax2.scatter(d2d[:, 0], d2d[:, 1], s=18, color="#d62728", marker="x", lw=1.3, zorder=5, label="Redocked Pose 1 (Vina, RMSD = 0.41 Å)")
    ax2.set_xlabel("Principal Binding Axis 1 (Å)")
    ax2.set_ylabel("Principal Binding Axis 2 (Å)")
    ax2.set_title("B. 3N7R Crystal vs. Redocked Telcagepant Overlay", pad=10)
    ax2.set_aspect("equal", adjustable="datalim")
    ax2.legend(loc="lower right", frameon=True, fontsize=8.3)
    ax2.grid(alpha=0.2)

    save_fig(fig, "fig1_redocking_validation")


# ==============================================================================
# FIGURE 2: Ensemble Binding Affinity Heatmap + Consensus Z-Score Ranking
# ==============================================================================
def make_fig2():
    df = pd.read_csv(SM_DIR / "ensemble_consensus_summary.csv")
    refs = df[df["group"] == "reference_gepant"].sort_values("consensus_zscore")
    cands = df[df["group"] == "candidate_small_molecule"].sort_values("consensus_zscore")
    ordered = pd.concat([refs, cands], ignore_index=True)

    score_cols = ["3N7R_vina", "3N7S_vina", "6ZHO_vina", "3N7R_vinardo", "3N7S_vinardo", "6ZHO_vinardo"]
    col_labels = ["3N7R\nVina", "3N7S\nVina", "6ZHO\nVina", "3N7R\nVinardo", "3N7S\nVinardo", "6ZHO\nVinardo"]
    mat = ordered[score_cols].values

    fig = plt.figure(figsize=(14.0, 6.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0], wspace=0.16)

    ax1 = fig.add_subplot(gs[0, 0])
    im = ax1.imshow(mat, cmap="YlGnBu_r", aspect="auto", vmin=-13.5, vmax=-6.0)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_col = "white" if val < -9.8 else "#111111"
            ax1.text(j, i, f"{val:.2f}", ha="center", va="center", color=txt_col, fontsize=8.8, fontweight="bold")

    ax1.axhline(len(refs) - 0.5, color="#111111", linewidth=2.2)
    ax1.axvline(2.5, color="white", linewidth=2.0)
    ax1.set_xticks(range(len(col_labels)))
    ax1.set_xticklabels(col_labels, fontsize=9, fontweight="bold")
    ylabels = [f"{r['ligand']} ★" if r["ligand"] == "Rimegepant" else r["ligand"] for _, r in ordered.iterrows()]
    ax1.set_yticks(range(len(ordered)))
    ax1.set_yticklabels(ylabels, fontsize=9.5, fontweight="bold")
    for idx, r in ordered.iterrows():
        ax1.get_yticklabels()[idx].set_color("#0b5394" if r["group"] == "reference_gepant" else "#111111")
    ax1.set_title("A. Binding Affinity Matrix (kcal/mol; More Negative = Stronger)", pad=10)
    cbar = fig.colorbar(im, ax=ax1, fraction=0.04, pad=0.02)
    cbar.set_label("Predicted ΔG (kcal/mol)", fontsize=8.5)
    # Cleanly placed group bracket labels well to the left of y-tick labels
    ax1.text(-0.27, 1.0 - (len(refs) / 2.0) / len(ordered), "REFERENCE\nGEPANTS",
             transform=ax1.transAxes, rotation=90, va="center", ha="center",
             fontsize=8.5, fontweight="bold", color="#0b5394")
    ax1.text(-0.27, (len(cands) / 2.0) / len(ordered), "REPURPOSED\nCANDIDATES",
             transform=ax1.transAxes, rotation=90, va="center", ha="center",
             fontsize=8.5, fontweight="bold", color="#9a3412")

    ax2 = fig.add_subplot(gs[0, 1])
    y = np.arange(len(ordered))
    bar_colors = []
    for _, r in ordered.iterrows():
        if r["group"] == "reference_gepant":
            bar_colors.append("#2b6cb0" if r["ligand"] != "Rimegepant" else "#1a365d")
        elif r["ligand"] == "Domperidone":
            bar_colors.append("#d97706")
        elif r["ligand"] in ("Candesartan", "Desloratadine", "Loratadine"):
            bar_colors.append("#2f855a")
        else:
            bar_colors.append("#c53030")

    ax2.barh(y, -ordered["vina_mean"], xerr=ordered["vina_sd"], color=bar_colors,
             height=0.62, edgecolor="#222222", linewidth=0.7, capsize=3, error_kw={"lw": 1.1})
    rim_val = float(-ordered.loc[ordered["ligand"] == "Rimegepant", "vina_mean"].iloc[0])
    ax2.axvline(rim_val, color="#1a365d", linestyle="--", linewidth=1.4, label=f"Rimegepant Mean ({-rim_val:.2f} kcal/mol)")
    for i, (_, r) in enumerate(ordered.iterrows()):
        ax2.text(-r["vina_mean"] + r["vina_sd"] + 0.16, i,
                 f"{r['vina_mean']:.2f} | Z={r['consensus_zscore']:+.2f}",
                 va="center", ha="left", fontsize=8.3, fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels([])
    ax2.invert_yaxis()
    ax2.axhline(len(refs) - 0.5, color="#111111", linewidth=1.5, linestyle=":")
    ax2.set_xlim(0, 16.8)
    ax2.set_xlabel("Mean Ensemble Vina |ΔG| (kcal/mol, Mean ± SD across 3 Structures)")
    ax2.set_title("B. Ensemble Affinity & 6-Model Consensus Z-Score", pad=10)
    ax2.legend(loc="lower right", frameon=True, fontsize=8.3)
    ax2.grid(axis="x", alpha=0.25)

    save_fig(fig, "fig2_ensemble_affinity_heatmap")


# ==============================================================================
# FIGURE 3: Lead-Selection Decision Quadrant (Clean Non-Overlapping Labels)
# ==============================================================================
def make_fig3():
    ens = pd.read_csv(SM_DIR / "ensemble_consensus_summary.csv")
    adm = pd.read_csv(AN_DIR / "admet_druglikeness_profile.csv")
    m = ens.merge(adm[["ligand", "QED", "TPSA", "Lipinski_Violations"]], on="ligand", how="left")

    safety_map = {
        "Candesartan": ("#2f855a", "o"),
        "Desloratadine": ("#2f855a", "o"),
        "Loratadine": ("#2f855a", "o"),
        "Domperidone": ("#d97706", "s"),
        "Ketoconazole": ("#c53030", "^"),
        "Sunitinib": ("#c53030", "^"),
        "Rimegepant": ("#1d4ed8", "D"),
        "Ubrogepant": ("#1d4ed8", "D"),
        "Atogepant": ("#1d4ed8", "D"),
        "Telcagepant": ("#60a5fa", "D"),
        "Olcegepant": ("#60a5fa", "D"),
    }

    fig, ax = plt.subplots(figsize=(10.5, 6.6))
    rim_x = float(-m.loc[m["ligand"] == "Rimegepant", "vina_mean"].iloc[0])
    ax.axvline(rim_x, color="#1d4ed8", linestyle="--", lw=1.2, alpha=0.7)
    ax.axhline(0.30, color="#2f855a", linestyle="--", lw=1.2, alpha=0.7)
    ax.axvspan(rim_x, 14.0, ymin=(0.30 - 0.15) / (0.44 - 0.15), ymax=1.0, color="#eff6ff", alpha=0.55, zorder=0)
    ax.text(13.85, 0.43, "Optimal Potency &\nEfficiency Zone", ha="right", va="top",
            fontsize=8.8, color="#1e40af", fontweight="bold")
    ax.text(rim_x + 0.08, 0.425, f"Rimegepant Mean\n({-rim_x:.2f} kcal/mol)", fontsize=8.0, color="#1d4ed8", va="top")
    ax.text(7.6, 0.305, "High Ligand Efficiency (LE ≥ 0.30)", fontsize=8.2, color="#2f855a", fontweight="bold")

    # Hand-tuned clean label coordinates (xytext) so ZERO labels ever touch!
    label_pos = {
        "Desloratadine": (8.62, 0.408, "right"),
        "Domperidone":   (10.18, 0.352, "left"),
        "Loratadine":    (8.05, 0.345, "left"),
        "Sunitinib":     (7.58, 0.256, "left"),
        "Candesartan":   (10.55, 0.293, "left"),
        "Ketoconazole":  (9.12, 0.224, "right"),
        "Rimegepant":    (10.42, 0.264, "left"),
        "Telcagepant":   (10.42, 0.220, "left"),
        "Olcegepant":    (10.30, 0.183, "left"),
        "Ubrogepant":    (11.65, 0.335, "center"),
        "Atogepant":     (12.80, 0.255, "center"),
    }

    for _, r in m.iterrows():
        col, mk = safety_map[r["ligand"]]
        sz = 130 + 460 * float(r["QED"])
        px, py = float(-r["vina_mean"]), float(r["mean_LE_vina"])
        ax.scatter(px, py, s=sz, c=col, marker=mk, edgecolor="#111111", linewidth=1.0, alpha=0.92, zorder=4)
        tx, ty, ha = label_pos[r["ligand"]]
        ax.annotate(f"{r['ligand']}\n({r['vina_mean']:.2f}, QED {r['QED']:.2f})",
                    xy=(px, py), xytext=(tx, ty),
                    fontsize=8.3, fontweight="bold", ha=ha, va="center",
                    bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.78),
                    arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8, shrinkA=0, shrinkB=5))

    legend_handles = [
        mpatches.Patch(color="#2f855a", label="Clean Safety / High Translational Readiness (Candesartan, Desloratadine, Loratadine)"),
        mpatches.Patch(color="#d97706", label="Top Docking Affinity / Cardiac QT Caution (Domperidone)"),
        mpatches.Patch(color="#c53030", label="Severe Systemic Toxicity Flag (Ketoconazole, Sunitinib)"),
        mpatches.Patch(color="#1d4ed8", label="2nd-Gen Reference Gepants (Rimegepant, Ubrogepant, Atogepant)"),
        mpatches.Patch(color="#60a5fa", label="1st-Gen Co-Crystal Gepants (Telcagepant, Olcegepant)"),
    ]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2,
              frameon=True, fontsize=8.2, title="Clinical Safety & Drug Class (Marker Size ∝ QED Drug-Likeness)")
    ax.set_xlim(7.4, 14.0)
    ax.set_ylim(0.155, 0.44)
    ax.set_xlabel("Mean Ensemble Vina Binding Affinity |ΔG| (kcal/mol across 3N7R, 3N7S, 6ZHO)")
    ax.set_ylabel("Mean Ligand Efficiency (LE = −ΔG / Heavy Atoms)")
    ax.set_title("Medicinal Chemistry Decision Map: Affinity, Efficiency, Drug-Likeness & Clinical Safety", pad=12)
    ax.grid(alpha=0.25)

    save_fig(fig, "fig3_affinity_vs_efficiency_safety")


# ==============================================================================
# FIGURE 4: CLR-RAMP1 Heterodimer Interface Residue Interaction Map (3N7R)
# ==============================================================================
def make_fig4():
    with open(AN_DIR / "detailed_interactions.json") as f:
        det = json.load(f)

    clr_cols = ["A:ARG38", "A:ILE41", "A:MET42", "A:ASP70", "A:GLY71", "A:TRP72", "A:PHE92",
                "A:ASP94", "A:PHE95", "A:ARG119", "A:THR120", "A:TRP121", "A:THR122", "A:TYR124"]
    ramp1_cols = ["B:ARG67", "B:ALA70", "B:ASP71", "B:TRP74", "B:PHE83", "B:TRP84", "B:PRO85"]
    all_cols = clr_cols + ramp1_cols
    col_disp = [c.split(":")[1] for c in all_cols]

    row_keys = [
        ("3N7R_Telcagepant_crystal", "Telcagepant (Crystal)"),
        ("3N7R_Atogepant_vina", "Atogepant (Ref)"),
        ("3N7R_Ubrogepant_vina", "Ubrogepant (Ref)"),
        ("3N7R_Rimegepant_vina", "Rimegepant (Ref ★)"),
        ("3N7R_Domperidone_vina", "Domperidone"),
        ("3N7R_Ketoconazole_vina", "Ketoconazole"),
        ("3N7R_Candesartan_vina", "Candesartan"),
        ("3N7R_Desloratadine_vina", "Desloratadine"),
        ("3N7R_Loratadine_vina", "Loratadine"),
        ("3N7R_Sunitinib_vina", "Sunitinib"),
    ]

    code_mat = np.zeros((len(row_keys), len(all_cols)), dtype=int)
    sym_mat = [["" for _ in all_cols] for _ in row_keys]

    for i, (k, _) in enumerate(row_keys):
        info = det[k]
        hb = set(info["hbonds_res"])
        sb = set(info["salt_bridges_res"])
        pi = {x.split("(")[0] for x in info["pi_stack_res"]}
        cp = set(info["cation_pi_res"])
        hal = set(info["halogen_res"])
        hyd = set(info["hydrophobic_res"])
        ac = set(info["all_contacts"])
        for j, res in enumerate(all_cols):
            tags = []
            code = 0
            if res in sb:
                code = 5; tags.append("SB")
            elif res in hb:
                code = 4; tags.append("HB")
            elif res in pi or res in cp:
                code = 2; tags.append("π")
            elif res in hal:
                code = 3; tags.append("X")
            elif res in hyd or res in ac:
                code = 1; tags.append("•")
            if res in hb and res in sb:
                tags = ["SB+"]
            elif res in hb and (res in pi or res in cp):
                tags = ["HB+π"]
            code_mat[i, j] = code
            sym_mat[i][j] = "".join(tags)

    cmap = ListedColormap(["#f8fafc", "#cbd5e1", "#a78bfa", "#38bdf8", "#22c55e", "#ef4444"])
    fig, ax = plt.subplots(figsize=(13.5, 5.8))
    ax.imshow(code_mat, cmap=cmap, aspect="auto", vmin=0, vmax=5)

    for i in range(len(row_keys)):
        for j in range(len(all_cols)):
            if sym_mat[i][j]:
                txt_col = "white" if code_mat[i, j] in (2, 4, 5) else "#1e293b"
                ax.text(j, i, sym_mat[i][j], ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_col)

    ax.set_xticks(np.arange(len(all_cols)))
    ax.set_xticklabels(col_disp, rotation=45, ha="right", fontsize=8.8, fontweight="bold")
    ax.set_yticks(np.arange(len(row_keys)))
    ax.set_yticklabels([lbl for _, lbl in row_keys], fontsize=9.2, fontweight="bold")
    ax.set_xticks(np.arange(-0.5, len(all_cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(row_keys), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.3)
    ax.tick_params(which="minor", length=0)

    ax.axvline(len(clr_cols) - 0.5, color="#0f172a", linewidth=2.6)
    ax.axhline(3.5, color="#0f172a", linewidth=2.2)

    ax.text((len(clr_cols) - 1) / 2, -1.05, "CLR Subunit (Chain A) Binding Pocket", ha="center", va="center",
            fontsize=10, fontweight="bold", color="#1e3a8a")
    ax.text(len(clr_cols) + (len(ramp1_cols) - 1) / 2, -1.05, "RAMP1 Subunit (Chain B)", ha="center", va="center",
            fontsize=10, fontweight="bold", color="#9a3412")

    for i, (k, _) in enumerate(row_keys):
        info = det[k]
        jacc = info.get("telcagepant_pocket_jaccard", 1.0)
        ax.text(len(all_cols) - 0.25, i,
                f"  CLR:{info['n_clr_contacts']:2d} | RAMP1:{info['n_ramp1_contacts']:2d} | J={jacc:.2f}",
                va="center", ha="left", fontsize=8.2, fontweight="bold", color="#1e293b")

    legend_handles = [
        mpatches.Patch(color="#ef4444", label="Salt Bridge (SB / SB+)"),
        mpatches.Patch(color="#22c55e", label="Hydrogen Bond (HB / HB+π)"),
        mpatches.Patch(color="#a78bfa", label="π–π / Cation–π Stacking (π)"),
        mpatches.Patch(color="#38bdf8", label="Halogen Contact (X)"),
        mpatches.Patch(color="#cbd5e1", label="Hydrophobic / vdW Contact (•)"),
    ]
    ax.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=5, frameon=True, fontsize=8.5)
    ax.set_title("CLR–RAMP1 Heterodimer Interface Interaction Fingerprint (3N7R Top-1 Poses vs. Crystal Telcagepant)", pad=26)

    save_fig(fig, "fig4_clr_ramp1_contact_map")


# ==============================================================================
# FIGURE 5: Separate Peptide Evaluation (Octreotide vs Pentagastrin)
# ==============================================================================
def make_fig5():
    pep = pd.read_csv(PEP_DIR / "peptide_docking_results.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))

    combos = [("4RWG", "vina",    "4RWG\n(CGRP)\nVina"),
              ("3N7S", "vina",    "3N7S\n(Antag.)\nVina"),
              ("6ZHO", "vina",    "6ZHO\n(1.60 Å)\nVina"),
              ("4RWG", "vinardo", "4RWG\n(CGRP)\nVinardo"),
              ("3N7S", "vinardo", "3N7S\n(Antag.)\nVinardo"),
              ("6ZHO", "vinardo", "6ZHO\n(1.60 Å)\nVinardo")]

    x = np.arange(len(combos))
    w = 0.36
    oct_m, oct_sd, pen_m, pen_sd = [], [], [], []
    for pid, sf, _ in combos:
        ro = pep[(pep["pdb_id"] == pid) & (pep["scoring_function"] == sf) & (pep["ligand"] == "Octreotide")].iloc[0]
        rp = pep[(pep["pdb_id"] == pid) & (pep["scoring_function"] == sf) & (pep["ligand"] == "Pentagastrin")].iloc[0]
        oct_m.append(-ro["mean_seed_kcal_mol"])
        oct_sd.append(ro["sd_seed_kcal_mol"])
        pen_m.append(-rp["mean_seed_kcal_mol"])
        pen_sd.append(rp["sd_seed_kcal_mol"])

    b1 = ax1.bar(x - w / 2, oct_m, w, yerr=oct_sd, capsize=3, color="#7c3aed", edgecolor="#111", lw=0.7, label="Octreotide (Candidate #7, 71 HA)")
    b2 = ax1.bar(x + w / 2, pen_m, w, yerr=pen_sd, capsize=3, color="#0ea5e9", edgecolor="#111", lw=0.7, label="Pentagastrin (Ref: Aksoydan 2022b, 54 HA)")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax1.text(b.get_x() + b.get_width() / 2, h + 0.22, f"-{h:.1f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels([c[2] for c in combos], fontsize=8.3)
    ax1.set_ylabel("Predicted Binding Affinity |ΔG| (kcal/mol)")
    ax1.set_ylim(0, max(oct_m + pen_m) + 2.2)
    ax1.set_title("A. Peptide Binding Affinity (Evaluated Separately)")
    ax1.legend(loc="upper right", frameon=True, fontsize=8.0)
    ax1.grid(axis="y", alpha=0.25)

    oct_le = [-pep[(pep["pdb_id"] == p) & (pep["scoring_function"] == s) & (pep["ligand"] == "Octreotide")].iloc[0]["best_kcal_mol"] / 71 for p, s, _ in combos]
    pen_le = [-pep[(pep["pdb_id"] == p) & (pep["scoring_function"] == s) & (pep["ligand"] == "Pentagastrin")].iloc[0]["best_kcal_mol"] / 54 for p, s, _ in combos]
    b3 = ax2.bar(x - w / 2, oct_le, w, color="#7c3aed", edgecolor="#111", lw=0.7, label="Octreotide LE (MW 1019 Da)")
    b4 = ax2.bar(x + w / 2, pen_le, w, color="#0ea5e9", edgecolor="#111", lw=0.7, label="Pentagastrin LE (MW 768 Da)")
    for b in list(b3) + list(b4):
        h = b.get_height()
        ax2.text(b.get_x() + b.get_width() / 2, h + 0.004, f"{h:.3f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([c[2] for c in combos], fontsize=8.3)
    ax2.set_ylabel("Ligand Efficiency (LE = −ΔG / Heavy Atoms)")
    ax2.set_ylim(0, max(oct_le + pen_le) + 0.055)
    ax2.set_title("B. Size-Normalized Peptide Ligand Efficiency")
    ax2.legend(loc="upper right", frameon=True, fontsize=8.0)
    ax2.grid(axis="y", alpha=0.25)

    fig.suptitle("Separate Peptide Evaluation: Octreotide vs. Pentagastrin in CLR–RAMP1 Cleft (Per Synopsis Section 11.2)",
                 fontsize=11.5, fontweight="bold", y=1.02)
    save_fig(fig, "fig5_peptide_separate_eval")


# ==============================================================================
# FIGURE 6: Stacked Layout — Similarity Bars (Top) + Large Crisp 2D Structures (Bottom)
# ==============================================================================
def make_fig6():
    sim = pd.read_csv(AN_DIR / "gepant_similarity.csv")
    ens = pd.read_csv(SM_DIR / "ensemble_consensus_summary.csv")
    cands = sim[sim["group"] == "candidate_small_molecule"].sort_values("mean_gen2_maccs", ascending=False).copy()

    fig = plt.figure(figsize=(12.0, 9.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.35], hspace=0.30)

    ax1 = fig.add_subplot(gs[0, 0])
    x = np.arange(len(cands))
    w = 0.25
    ax1.bar(x - w, cands["mean_gen2_maccs"], w, color="#2563eb", edgecolor="#111", lw=0.6, label="MACCS Structural Keys")
    ax1.bar(x, cands["mean_gen2_pharm2d"], w, color="#16a34a", edgecolor="#111", lw=0.6, label="Gobbi 2D Pharmacophore")
    ax1.bar(x + w, cands["mean_gen2_morgan"], w, color="#f59e0b", edgecolor="#111", lw=0.6, label="Morgan ECFP4 Substructure")
    for i, (_, r) in enumerate(cands.iterrows()):
        ax1.text(i - w, r["mean_gen2_maccs"] + 0.015, f"{r['mean_gen2_maccs']:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
        ax1.text(i, r["mean_gen2_pharm2d"] + 0.015, f"{r['mean_gen2_pharm2d']:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        ax1.text(i + w, r["mean_gen2_morgan"] + 0.015, f"{r['mean_gen2_morgan']:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cands["ligand"], fontsize=9.8, fontweight="bold")
    ax1.set_ylim(0, 0.84)
    ax1.set_ylabel("Mean Tanimoto Similarity\n(vs. Rimegepant, Ubrogepant, Atogepant)")
    ax1.set_title("A. Chemical & Pharmacophore Similarity of Shortlisted Candidates to 2nd-Generation Gepants")
    ax1.legend(loc="upper right", frameon=True, fontsize=8.8)
    ax1.grid(axis="y", alpha=0.25)

    # Panel B: High-res RDKit 2D Structures Gallery (4x2 grid)
    ax2 = fig.add_subplot(gs[1, 0])
    show_names = ["Rimegepant", "Domperidone", "Candesartan", "Desloratadine", "Loratadine", "Ketoconazole", "Sunitinib"]
    mols = []
    legends = []
    ens_map = ens.set_index("ligand").to_dict("index")
    for nm in show_names:
        m = Chem.MolFromSmiles(ligs_by_name[nm]["smiles_raw"])
        AllChem.Compute2DCoords(m)
        mols.append(m)
        row = ens_map[nm]
        tag = " [Positive Control]" if nm == "Rimegepant" else ""
        legends.append(f"{nm}{tag}  |  Vina {row['vina_mean']:.2f}  |  LE {row['mean_LE_vina']:.3f}")

    dopts = Draw.MolDrawOptions()
    dopts.legendFontSize = 18
    dopts.bondLineWidth = 2.0
    img = Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(420, 310), legends=legends, drawOptions=dopts, returnPNG=False)
    ax2.imshow(img)
    ax2.axis("off")
    ax2.set_title("B. 2D Chemical Structures of Reference Rimegepant & Six Shortlisted Candidates", pad=8)

    save_fig(fig, "fig6_pharmacophore_similarity_and_sar")


if __name__ == "__main__":
    print("=== Regenerating Polished Publication Figures ===")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("Done!")
