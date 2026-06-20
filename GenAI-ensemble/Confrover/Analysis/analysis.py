import numpy as np
import matplotlib.pyplot as plt
import mdtraj as md

# ── USER SETTINGS ──────────────────────────────────────────────────────────────
PDB_FILE  = "prot-masses.pdb"
TRAJ_FILE = "combined.xtc"
# ──────────────────────────────────────────────────────────────────────────────

# ── 1. Load trajectory ────────────────────────────────────────────────────────
traj = md.load(TRAJ_FILE, top=PDB_FILE)
print(f"Loaded trajectory: {traj.n_frames} frames, {traj.n_atoms} atoms")
top = traj.topology

# ── Helper ────────────────────────────────────────────────────────────────────
def atom_idx(resid_1based, atom_name):
    """Select a single atom by 1-based residue ID and atom name."""
    sel = top.select(f"resid {resid_1based - 1} and name {atom_name}")
    if len(sel) != 1:
        raise ValueError(
            f"Selection failed for residue {resid_1based}, atom {atom_name}: got {sel}"
        )
    return sel[0]

# ── 2. Pairwise distances ────────────────────────────────────────────────────
#    Adjust residue numbers (1-based) and atom names to match your system
atom_pairs = np.array([
    [atom_idx(44,  "CA"), atom_idx(150, "CA")],   # Ser44-CA ↔ Ile150-CA
    [atom_idx(22,  "CA"), atom_idx(141, "CA")],   # Glu22-CA ↔ Gln141-CA
])

distances = md.compute_distances(traj, atom_pairs)  # shape: (n_frames, n_pairs), in nm
distances_A = distances * 10.0                       # convert nm → Å

print(f"Distance array shape: {distances_A.shape}")
np.save("distances.npy", distances)
print("Saved distances.npy")

# ── 3. RMSD ───────────────────────────────────────────────────────────────────
#    RMSD of backbone atoms relative to the first frame
backbone_idx = top.select("backbone")
rmsd = md.rmsd(traj, traj, frame=0, atom_indices=backbone_idx)  # in nm
rmsd_A = rmsd * 10.0                                             # convert nm → Å

print(f"RMSD array shape: {rmsd.shape}")
np.save("rmsd.npy", rmsd)
print("Saved rmsd.npy")

# ── 4. Time axis ──────────────────────────────────────────────────────────────
time_ns = traj.time / 1000.0  # ps → ns  (adjust if your XTC already stores ns)

# ── 5. Plots ──────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(3, 1, figsize=(10, 10), sharex=True)

# Distance 1
axes[0].plot(time_ns, distances[:, 0], lw=0.4, color="tab:blue")
axes[0].set_ylabel("Ser44–Ile150 CA (Å)")
axes[0].set_title("Pairwise Distances & RMSD")

# Distance 2
axes[1].plot(time_ns, distances[:, 1], lw=0.4, color="tab:orange")
axes[1].set_ylabel("Glu22–Gln141 CA (Å)")

# RMSD
axes[2].plot(time_ns, rmsd, lw=0.4, color="tab:green")
axes[2].set_ylabel("Backbone RMSD (Å)")
axes[2].set_xlabel("Time (ns)")

plt.tight_layout()
plt.savefig("dist_rmsd.png", dpi=300)
plt.savefig("dist_rmsd.pdf")
print("Saved dist_rmsd.png and dist_rmsd.pdf")
plt.show()

# ── 6. 2D distance scatter ───────────────────────────────────────────────────
fig2, ax2 = plt.subplots(figsize=(7, 6))
sc = ax2.scatter(
    distances[:, 0], distances[:, 1],
    c=time_ns, cmap="viridis", s=2, alpha=0.5,
)
cbar = plt.colorbar(sc, ax=ax2)
cbar.set_label("Time (ns)")
ax2.set_xlabel("Ser44–Ile150 CA (Å)")
ax2.set_ylabel("Glu22–Gln141 CA (Å)")
ax2.set_title("2D Distance Space")
plt.tight_layout()
plt.savefig("dist_2d_scatter.png", dpi=300)
print("Saved dist_2d_scatter.png")
plt.show()
