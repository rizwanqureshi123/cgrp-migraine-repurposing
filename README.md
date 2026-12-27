# In Silico Drug Repurposing Against Human CGRP Receptor (CLR–RAMP1) for Migraine

[![Live 3D Pose Viewer](https://img.shields.io/badge/Interactive%203D%20Viewer-Live%20GitHub%20Pages-7c3aed)](https://rizwanqureshi123.github.io/cgrp-migraine-repurposing/)
[![IERB Approved](https://img.shields.io/badge/IERB%20Approved-SHU%2F2026%2FStudy--003%2F11-16a34a)](#ethical-approval)
[![Protocol Validation](https://img.shields.io/badge/Redocking%20RMSD-0.41%E2%80%931.25%20%C3%85-brightgreen)](#2-protocol-validation)
[![Docking Engine](https://img.shields.io/badge/AutoDock%20Vina-1.2.7%20%2B%20Vinardo-blue)](#reproducing-the-pipeline)
[![Target](https://img.shields.io/badge/Target-Human%20CLR%E2%80%93RAMP1%20(3N7R%2C%203N7S%2C%206ZHO%2C%204RWG)-orange)](#1-study-overview)

Computational structural biology and cheminformatics pipeline supporting the MPhil Pharmacology thesis:
***Evaluation of Potential Lead Compound against Migraine: A Drug Repurposing Approach***  
Faculty of Pharmacy, Department of Basic Medical Sciences, **Salim Habib University, Karachi, Pakistan**.

- **Student:** Hafsa Habiba
- **Supervisor:** Dr. Hammad Ahmed
- **Co-Supervisors:** Dr. Rizwan Qureshi & Prof. Dr. Mudassar Azhar
- **Ethical Approval:** Institutional Ethical Review Board (IERB), Salim Habib University — **Ref No: `IERB/SHU/2026/ Study-003/11`** (Nov 19, 2026 – Dec 19, 2027; Chair: Prof. Dr. Noor Kamil; approved for rats only)

---

## 1. Study Overview

CGRP receptor antagonists (gepants) and anti-CGRP monoclonal antibodies are clinically validated migraine therapeutics but remain costly or unavailable in Pakistan. This repository implements a reproducible, multi-structure, dual-scoring consensus virtual screening workflow evaluating **seven FDA-approved commercially available non-gepant drugs**—six small molecules (**Loratadine, Desloratadine, Candesartan, Sunitinib, Domperidone, Ketoconazole**) and one cyclic peptide evaluated separately (**Octreotide**)—against the human **CLR–RAMP1** ectodomain heterodimer, benchmarked against five gepants (**Rimegepant** [planned *in vivo* positive control], **Ubrogepant, Atogepant, Telcagepant, Olcegepant**) and **Pentagastrin** (*Aksoydan & Durdagi, 2022b*).

### Target Crystal Structures (RCSB PDB)
| PDB ID | Resolution | Co-Crystal Ligand | Role in Pipeline | Reference |
| :--- | :---: | :--- | :--- | :--- |
| **`3N7R`** | 2.90 Å | Telcagepant (`N7R`) | Primary small-molecule gepant pocket + redocking validation | ter Haar *et al.* (2010), *Structure* |
| **`3N7S`** | 2.10 Å | Olcegepant (`3N6`) | Ensemble receptor #2 + redocking validation | ter Haar *et al.* (2010), *Structure* |
| **`6ZHO`** | 1.60 Å | Spiro-gepant (`QLQ`) | Highest-resolution ensemble receptor #3 + redocking validation | Bucknell *et al.* (2020), *J. Med. Chem.* |
| **`4RWG`** | 2.44 Å | CGRP analog (27–37) | Native CGRP peptide cleft for separate Octreotide vs. Pentagastrin evaluation | Booe *et al.* (2015), *Mol. Cell* |

---

## 2. Protocol Validation

Co-crystal redocking passed the `≤ 2.0 Å` heavy-atom in-place RMSD threshold across all three human CLR–RAMP1 crystal structures, achieving sub-ångström precision on `3N7R` (**0.41 Å** Vina / **0.58 Å** Vinardo) and `6ZHO` (**0.82 Å** Vina / **0.93 Å** Vinardo), and **1.25 Å** on 14-torsion Olcegepant (`3N7S`). Three-seed stochastic reproducibility on `3N7R` converged tightly (`SD = 0.006–0.225 kcal/mol`).

![Redocking Protocol Validation](figures/fig1_redocking_validation.png)

---

## 3. Multi-Receptor Ensemble Consensus Results

Across all six `(receptor × scoring function)` models, 2nd-generation gepants **Atogepant** (`-12.50 kcal/mol`, `Z = -1.75`) and **Ubrogepant** (`-11.86 kcal/mol`, `Z = -1.44`) ranked #1 and #2 overall. Among the six small-molecule candidates:

| Rank | Compound | Class | 3N7R Vina | 3N7S Vina | 6ZHO Vina | Mean Vina ± SD | Mean Vinardo ± SD | Mean LE | Cons. Z | QED | Lead Tier |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | Atogepant | Ref Gepant | -13.38 | -13.03 | -11.08 | -12.50 ± 1.24 | -9.73 ± 1.94 | 0.291 | -1.75 | 0.348 | Positive Control |
| 2 | Ubrogepant | Ref Gepant | -12.68 | -12.19 | -10.70 | -11.86 ± 1.03 | -9.51 ± 1.68 | 0.296 | -1.44 | 0.518 | Positive Control |
| 3 | **Domperidone** | **Candidate** | **-10.31** | **-10.31** | -8.84 | **-9.82 ± 0.85** | **-8.10 ± 0.63** | 0.327 | **-0.01** | 0.514 | **Tier 1B** (Top Affinity; QTc Caution) |
| 4 | Olcegepant | Ref Gepant | -9.77 | -9.81 | -10.03 | -9.87 ± 0.14 | -7.29 ± 0.98 | 0.183 | +0.02 | 0.167 | Co-Crystal Ref |
| 5 | **Candesartan** | **Candidate** | -8.96 | -9.32 | **-10.17** | **-9.48 ± 0.62** | -7.46 ± 0.52 | 0.287 | **+0.04** | 0.392 | **Tier 1A** (Primary Clinical Lead; #1 in 6ZHO) |
| 6 | Rimegepant ★ | Ref Gepant | -9.87 | -9.67 | -10.01 | -9.85 ± 0.17 | -7.24 ± 0.10 | 0.253 | +0.21 | 0.374 | In Vivo Positive Control |
| 7 | Telcagepant | Ref Gepant | -10.45 | -9.47 | -9.84 | -9.92 ± 0.50 | -7.25 ± 0.28 | 0.248 | +0.27 | 0.471 | Co-Crystal Ref |
| 8 | **Desloratadine** | **Candidate** | -8.77 | -8.92 | -8.97 | -8.89 ± 0.10 | **-7.77 ± 0.10** | **0.404** | +0.33 | **0.795** | **Tier 2** (Highest LE & QED; Clean OTC) |
| 9 | Ketoconazole | Candidate | -9.62 | -9.25 | -9.82 | -9.56 ± 0.29 | -6.91 ± 0.37 | 0.266 | +0.45 | 0.455 | Eliminate (PAINS + Black-Box Hepatotoxicity) |
| 10 | Loratadine | Candidate | -8.45 | -8.87 | -8.56 | -8.63 ± 0.22 | -7.48 ± 0.18 | 0.320 | +0.60 | 0.705 | Inferior to active metabolite Desloratadine |
| 11 | Sunitinib | Candidate | -8.40 | -8.33 | -8.58 | -8.44 ± 0.13 | -6.65 ± 0.37 | 0.291 | +1.28 | 0.626 | Eliminate (Weakest + Oncology Toxicity) |

![Ensemble Affinity Heatmap](figures/fig2_ensemble_affinity_heatmap.png)
![Lead Selection Decision Quadrant](figures/fig3_affinity_vs_efficiency_safety.png)
![CLR-RAMP1 Interface Interaction Map](figures/fig4_clr_ramp1_contact_map.png)

### Separate Peptide Track (Octreotide vs. Pentagastrin)
Per Synopsis Section 11.2, **Octreotide** (MW 1019 Da, 71 HA) was evaluated separately against **Pentagastrin** (MW 768 Da, 54 HA): it matched Pentagastrin in `4RWG` (`-7.54` vs. `-7.55 kcal/mol` Vina) and exceeded it in `3N7S` (`-8.45` vs. `-7.47`) and `6ZHO` (`-9.14` vs. `-7.76`), with lower size-normalized LE (`0.107–0.129` vs. `0.138–0.144`). Because Octreotide has **<1% oral bioavailability** (`TPSA 332 Å²`, 3 Lipinski violations), it cannot be administered orally without switching to a parenteral (SC/IV) route.

![Separate Peptide Evaluation](figures/fig5_peptide_separate_eval.png)

---

## 4. Repository Structure

```text
├── docs/
│   └── index.html                     # Standalone interactive 3D CLR-RAMP1 pose viewer (zero-CDN)
├── figures/                           # Publication-grade 300-DPI PNG & vector SVG figures (Fig 1–6)
├── report/
│   ├── Hafsa_InSilico_Report.md       # Complete thesis-ready Methods, Results & Discussion (Markdown)
│   └── Hafsa_InSilico_Report.docx     # Formatted Microsoft Word report with embedded figures & tables
├── results/
│   ├── validation/                    # Redocking RMSD tables & redocked PDBQT poses (3N7R, 3N7S, 6ZHO)
│   ├── small_molecules/               # 6-model ensemble CSVs, 3-seed reproducibility, & docked PDBQTs
│   ├── peptide/                       # Separate Octreotide vs. Pentagastrin CSVs & docked PDBQTs
│   └── analysis/                      # 3D CLR-RAMP1 contact maps, MACCS/Pharm2D similarity, ADMET CSVs
├── data/
│   ├── receptors/prepared/            # Clean standardized Chain A (CLR) + Chain B (RAMP1) PDBs & PDBQTs
│   └── ligands/prepared/              # pH 7.4 minimized 3D SDFs & Meeko PDBQTs
├── scripts/                           # Numbered end-to-end reproducible Python pipeline (01–09)
├── requirements.txt                   # Python dependencies
├── CITATION.cff                       # Citation metadata
└── LICENSE                            # MIT License
```

---

## Reproducing the Pipeline

### Prerequisites
```bash
sudo apt-get install -y openbabel autodock-vina
pip install -r requirements.txt
```

### Run End-to-End
```bash
python3 scripts/01_fetch_and_inspect.py
python3 scripts/02_prepare_receptors_and_ligands.py
python3 scripts/03b_complete_validation.py

# Ensemble small-molecule docking (3 receptors x Vina/Vinardo)
for rec in 3N7R 3N7S 6ZHO; do
  python3 scripts/04_dock_small_molecules.py --receptor $rec
done
python3 scripts/04_dock_small_molecules.py --repro --merge

# Separate peptide docking (Octreotide vs. Pentagastrin)
python3 scripts/05_dock_peptides.py --receptor 4RWG --seeds 42,123
python3 scripts/05_dock_peptides.py --receptor 3N7S --seeds 42
python3 scripts/05_dock_peptides.py --receptor 6ZHO --seeds 42
python3 scripts/05_dock_peptides.py --merge

# Interaction analysis, figures, interactive 3D viewer, and reports
python3 scripts/06_analyze_interactions_admet.py
python3 scripts/07_generate_figures.py
python3 scripts/08_build_3d_viewer.py
python3 scripts/09_generate_reports.py
```

Open `docs/index.html` directly in any modern browser (or visit the [Live GitHub Pages Viewer](https://rizwanqureshi123.github.io/cgrp-migraine-repurposing/)) to orbit all 13 docked CLR–RAMP1 complexes.

---

## Ethical Approval

The downstream preclinical animal component of this study (*"Evaluation of Potential Lead Compound against Migraine: A Drug Repurposing Approach"*) has been reviewed and approved by the **Institutional Ethical Review Board (IERB), Salim Habib University, Karachi, Pakistan** (**Ref No: `IERB/SHU/2026/ Study-003/11`**, dated November 19, 2026; valid through **December 19, 2027**; Chairperson: Prof. Dr. Noor Kamil; approved for **rats only**, Principal Investigator: Dr. Hammad Ahmed). Any protocol or dosing modification requires prior IERB notification and approval.

