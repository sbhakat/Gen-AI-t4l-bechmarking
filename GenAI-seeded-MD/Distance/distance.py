import os
import glob
import random
import numpy as np
import matplotlib.pyplot as plt
import mdtraj as md

from msmbuilder.dataset import dataset
from msmbuilder.featurizer import AtomPairsFeaturizer
from msmbuilder import cluster
from msmbuilder.utils import dump

# ── USER SETTINGS ──────────────────────────────────────────────────────────────
PDB_FILE           = "../../prot-masses.pdb"
TRAJ_PATTERN       = "../../Data/*.xtc"
N_CLUSTERS         = 1000
SAMPLE_PER_CLUSTER = 1
OUTPUT_DIR         = "./Clusters-2d-kmeans"
# ──────────────────────────────────────────────────────────────────────────────

# ── 1. Featurize ───────────────────────────────────────────────────────────────
top = md.load(PDB_FILE).topology

def atom_idx(resid_0based, atom_name):
    sel = top.select(f"resid {resid_0based} and name {atom_name}")
    if len(sel) != 1:
        raise ValueError(f"Selection failed for resid {resid_0based}, atom {atom_name}: {sel}")
    return sel[0]

# Zero-indexed residue IDs
SER44  = 44  - 1
ILE150 = 150 - 1
GLU22  = 22  - 1
GLN141 = 141 - 1

atom_pairs = [
    [atom_idx(SER44,  "CA"), atom_idx(ILE150, "CA")],
    [atom_idx(GLU22,  "CA"), atom_idx(GLN141, "CA")],
]
print("Atom pairs (MDTraj indices):", atom_pairs)

ds = dataset(TRAJ_PATTERN, topology=PDB_FILE)

pairs_featurizer = AtomPairsFeaturizer(atom_pairs)
feat_trajs = pairs_featurizer.fit_transform(ds)   # list of (n_frames, 2) arrays

dump(feat_trajs, "distance_2d.pkl")
print(f"Featurized {len(feat_trajs)} trajectories.")
