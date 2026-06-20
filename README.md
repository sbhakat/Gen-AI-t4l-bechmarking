# Gen-AI T4 Lysozyme Benchmarking

Benchmarking dataset and analysis scripts for comparing generative AI structural ensemble methods against molecular dynamics simulations on T4 Lysozyme (T4L).

This repository accompanies the manuscript:

> **Accelerated sampling of protein dynamics using BioEmu augmented molecular simulation**  
> Soumendranath Bhakat, Eva-Maria Strauch  
> *Journal of Chemical Information and Modeling* (under review, ms. ID: ci-2026-01000z)

---

## Overview

T4 Lysozyme (T4L) is a well-characterized benchmark system for protein conformational sampling, with experimentally documented open/closed domain motions. This repository provides structural ensembles, analysis scripts, and Jupyter notebooks to reproduce the conformational heterogeneity comparisons reported in the manuscript.

Six generative AI / structure prediction methods are benchmarked against two MD baselines:

| Category | Method |
|---|---|
| **GenAI Ensembles** | BioEmu, AlphaFlow, ESMFlow, rMSA-AF2 (`rmsa`), AF-cluster, ConforFold, Confrover |
| **MD Baselines** | Unbiased MD, GenAI-seeded MD |

---

## Repository Structure

```
Gen-AI-t4l-bechmarking/
├── GenAI-ensemble/          # Structural ensembles from generative AI methods
│   ├── BioEmu/              # BioEmu samples (NPZ batches → XTC)
│   ├── AlphaFlow/           # AlphaFlow ensemble
│   ├── ESMFlow/             # ESMFlow ensemble
│   ├── AF-cluster/          # AlphaFold2 with clustering (AF-cluster)
│   ├── ConforFold/          # ConforFold ensemble
│   ├── Confrover/           # Confrover ensemble
│   └── rmsa/                # rMSA-AF2 (reduced MSA AlphaFold2)
│       ├── msa/             # Raw MSA files (A3M format)
│       ├── pdb/             # Predicted structures and combined trajectory
│       │   └── recycles/    # Per-recycle intermediate structures
│       ├── settings.txt     # ColabFold / AF2 run configuration
│       ├── log.txt          # pLDDT and ptm scores per seed/model/recycle
│       └── msa_feats.png    # MSA feature visualization
│
├── GenAI-seeded-MD/         # MD trajectories seeded from GenAI structures
│   ├── prot-masses.pdb      # Topology (with hydrogens)
│   ├── Distance/
│   │   └── distance.py      # 2D Cα distance featurization + K-means clustering
│   └── Locking-coordinate/
│       └── locking_cord.py  # Locking coordinate (p) calculation
│
├── UnbiasedMD/              # Conventional unbiased MD reference trajectories
│   ├── prot-masses-noh.pdb  # Topology (heavy atoms only)
│   ├── Distance/
│   │   └── distance.py      # 2D Cα distance featurization
│   └── Locking-coordinate/
│       └── locking_cord.py  # Locking coordinate calculation
│
└── Analysis/
    ├── analysis.ipynb       # Main comparative analysis notebook
    └── convergence.ipynb    # Convergence assessment notebook
```

Each `GenAI-ensemble/<Method>/Analysis/` subdirectory follows a uniform layout:

```
Analysis/
├── analysis.py          # Per-method analysis script
├── locking_cord.py      # Locking coordinate calculation
├── combined.xtc         # Combined trajectory (all ensemble frames)
├── prot-masses.pdb      # Topology for this method
├── distances.npy        # Pairwise Cα distances (n_frames × 2)
├── rmsd.npy             # Backbone RMSD vs. first frame (n_frames,)
├── locked.pkl           # Locking coordinate values (pickle)
├── dist_rmsd.png/pdf    # Distance and RMSD time-series plots
└── dist_2d_scatter.png  # 2D distance-space scatter plot
```

---

## Structural Observables

Two collective variables characterize T4L open/closed motion:

**1. Pairwise Cα distances (2D distance space)**

| Pair | Residues |
|---|---|
| Distance 1 | Ser44 Cα – Ile150 Cα |
| Distance 2 | Glu22 Cα – Gln141 Cα |

These distances discriminate open from closed states and are used for 2D K-means clustering (1,000 clusters, 1 sample per cluster) in the seeded-MD pipeline.

**2. Locking coordinate (*p*)**

A scalar projection that quantifies the degree of domain locking:

$$p = \frac{\mathbf{d}_{60,67} \cdot \mathbf{d}_{67,4}}{|\mathbf{d}_{60,67}|^2}$$

where:
- $\mathbf{d}_{60,67}$ = vector from Cα(Lys60) to Cα(Phe67)
- $\mathbf{d}_{67,4}$ = vector from Cα(Phe67) to the geometric center of the Phe4 phenyl ring (CG, CD1, CD2, CE1, CE2, CZ)

---

## Scripts

### `locking_cord.py` (shared across methods)

Calculates the locking coordinate *p* from `.xtc` trajectories.

```bash
python locking_cord.py \
    --xtc_dir /path/to/xtc_files \
    --reference_pdb prot-masses.pdb \
    --output locking_coordinate.pkl \
    --stride 1
```

Optional flags: `--res60`, `--res67`, `--res4` to override default PDB residue numbers if needed (e.g. for non-standard numbering).

### `distance.py` (seeded-MD / unbiased-MD)

Featurizes trajectories with the two Cα distance pairs and performs K-means clustering to select structurally diverse seed frames.

```python
# Configure at the top of the script:
PDB_FILE           = "../../prot-masses.pdb"
TRAJ_PATTERN       = "../../Data/*.xtc"
N_CLUSTERS         = 1000
SAMPLE_PER_CLUSTER = 1
OUTPUT_DIR         = "./Clusters-2d-kmeans"
```

### `analysis.py` (per GenAI method)

Computes distances, backbone RMSD, and generates plots for a single method's ensemble. Outputs `distances.npy`, `rmsd.npy`, and figures.

### `combine.py` (ConforFold, rMSA-AF2)

Merges a directory of individual `.pdb` files into a single `.xtc` trajectory using MDAnalysis.

```bash
python combine.py \
    --input_dir ./pdb_files \
    --output combined.xtc \
    --pattern "*.pdb"
```

---

## Analysis Notebooks

| Notebook | Contents |
|---|---|
| `Analysis/analysis.ipynb` | Cross-method comparison of 2D distance distributions, locking coordinate histograms, RMSD analysis, and publication figures |
| `Analysis/convergence.ipynb` | Convergence assessment of ensemble sampling across methods |

---

## rMSA-AF2 Configuration

The `rmsa/` directory contains the full ColabFold/AF2 run configuration. Key settings (`settings.txt`):

- **Sequence**: T4L full-length (164 residues)
- **MSA method**: MMseqs2 (unpaired + paired)
- **Model**: `alphafold2_ptm`, all 5 models
- **Recycles**: up to 6 per seed, with early stop tolerance 0.5 Å
- **Protocol**: hallucination (dropout enabled, reduced MSA: 8 sequences + 16 extra)
- **Templates**: none

Per-seed pLDDT and ptm scores are logged in `rmsa/log.txt`.

---

## Dependencies

```
mdtraj
MDAnalysis
msmbuilder          # for distance.py K-means featurization
numpy
matplotlib
```

Install with:

```bash
conda install -c conda-forge mdtraj MDAnalysis numpy matplotlib
pip install msmbuilder
```

---

## Data Formats

| Format | Contents |
|---|---|
| `.xtc` | GROMACS compressed trajectory (MDTraj/MDAnalysis readable) |
| `.pdb` | Topology or ensemble frame |
| `.npy` | Pre-computed distance or RMSD arrays |
| `.pkl` | Locking coordinate arrays or cluster assignments (pickle protocol 2) |
| `.npz` | BioEmu raw output batches (3 structures per file) |
| `.a3m` | Multiple sequence alignment (ColabFold format) |
| `.json` | Confrover ensemble metadata |

---

## Citation

If you use this dataset or scripts, please cite:

```
Bhakat S, Strauch EM. Accelerated sampling of protein dynamics using 
BioEmu augmented molecular simulation. 
Journal of Chemical Information and Modeling (2026). 
Manuscript ID: ci-2026-01000z
```
