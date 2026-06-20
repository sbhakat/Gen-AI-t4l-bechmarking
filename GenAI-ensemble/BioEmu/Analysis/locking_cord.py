#!/usr/bin/env python3
"""
Calculate the T4 Lysozyme locking coordinate (p) from MD trajectories.

Usage:
    python calculate_locking_coordinate.py --xtc_dir /path/to/xtc_files --reference_pdb /path/to/ref.pdb --output results.pkl

The locking coordinate is defined as:

    p = (d_60,67 · d_67,4) / |d_60,67|²

where:
    d_60,67 = vector from Cα(Lys60) to Cα(Phe67)
    d_67,4  = vector from Cα(Phe67) to center-of-mass of Phe4 phenyl ring

NOTE: topology.pdb uses zero-based resSeq numbering (first residue = 0), so
the PDB resSeq values are offset by 1 from the canonical residue numbers:
    Lys60  -> resSeq 59
    Phe67  -> resSeq 66
    Phe4   -> resSeq 3
"""

import argparse
import glob
import os
import pickle
import sys

import mdtraj as md
import numpy as np


def dump_topology_hint(traj: md.Trajectory, n: int = 15):
    """Print the first n residues to help identify correct indices."""
    print("\n  Topology residue listing (0-based index | PDB resSeq | name):")
    for i, res in enumerate(traj.topology.residues):
        if i >= n:
            print(f"    ... ({traj.topology.n_residues} residues total)")
            break
        print(f"    {res.index:>4d}  resSeq={res.resSeq:>4d}  {res.name}")


def calculate_locking_coordinate(
    traj: md.Trajectory,
    res_60: int = 59,
    res_67: int = 66,
    res_4: int = 3,
) -> np.ndarray:
    """
    Calculate the locking coordinate p for each frame of a trajectory.

    Parameters
    ----------
    traj : md.Trajectory
        MDTraj trajectory object.
    res_60 : int
        PDB residue number (resSeq) for Lys60 (default 59, zero-indexed).
    res_67 : int
        PDB residue number (resSeq) for Phe67 (default 66, zero-indexed).
    res_4 : int
        PDB residue number (resSeq) for Phe4 (default 3, zero-indexed).

    Returns
    -------
    np.ndarray
        Array of p values, one per frame.
    """
    # MDTraj select("residue N") matches PDB resSeq, not 0-based index
    idx_60 = traj.topology.select(f"residue {res_60} and name CA")
    idx_67 = traj.topology.select(f"residue {res_67} and name CA")

    if len(idx_60) == 0 or len(idx_67) == 0:
        dump_topology_hint(traj)
        raise ValueError(
            f"Could not find Cα for resSeq {res_60} (found {len(idx_60)}) "
            f"or resSeq {res_67} (found {len(idx_67)}). "
            "Use --res60 / --res67 to set the correct PDB residue numbers."
        )

    phe4_phenyl_atoms = traj.topology.select(
        f"residue {res_4} and resname PHE and "
        "(name CG or name CD1 or name CD2 or name CE1 or name CE2 or name CZ)"
    )

    if len(phe4_phenyl_atoms) == 0:
        dump_topology_hint(traj)
        all_atoms_at_res = traj.topology.select(f"residue {res_4}")
        if len(all_atoms_at_res) > 0:
            res = traj.topology.atom(all_atoms_at_res[0]).residue
            print(f"\n  Atoms at resSeq {res_4} ({res.name}):")
            for ai in all_atoms_at_res:
                atom = traj.topology.atom(ai)
                print(f"    {atom.index:>5d}  {atom.name:<6s}  element={atom.element}")
        raise ValueError(
            f"Could not find PHE phenyl ring carbons at resSeq {res_4}. "
            "Use --res4 to set the correct PDB residue number."
        )

    # Extract coordinates: shape (n_frames, 3)
    coords_60 = traj.xyz[:, idx_60, :].squeeze(axis=1)
    coords_67 = traj.xyz[:, idx_67, :].squeeze(axis=1)

    # Center of mass of Phe4 phenyl ring (unweighted geometric center)
    coords_phe4 = traj.xyz[:, phe4_phenyl_atoms, :]  # (n_frames, n_atoms, 3)
    com_4 = np.mean(coords_phe4, axis=1)  # (n_frames, 3)

    # Distance vectors
    d_60_67 = coords_67 - coords_60  # (n_frames, 3)
    d_67_4 = com_4 - coords_67        # (n_frames, 3)

    # Locking coordinate: p = (d_60_67 · d_67_4) / |d_60_67|²
    dot_product = np.sum(d_60_67 * d_67_4, axis=1)
    mag_sq = np.sum(d_60_67 ** 2, axis=1)

    p = dot_product / mag_sq

    return p


def main():
    parser = argparse.ArgumentParser(
        description="Calculate T4L locking coordinate from .xtc trajectories.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--xtc_dir",
        required=True,
        help="Path to directory containing .xtc trajectory files.",
    )
    parser.add_argument(
        "--reference_pdb",
        required=True,
        help="Path to the reference PDB file (topology).",
    )
    parser.add_argument(
        "--output",
        default="locking_coordinate.pkl",
        help="Output .pkl file path (default: locking_coordinate.pkl).",
    )
    parser.add_argument(
        "--pattern",
        default="*.xtc",
        help="Glob pattern for trajectory files (default: '*.xtc').",
    )
    parser.add_argument(
        "--stride",
        type=int,
        default=1,
        help="Read every N-th frame from each trajectory (default: 1, i.e. all frames).",
    )
    parser.add_argument(
        "--res60",
        type=int,
        default=59,
        help="PDB residue number (resSeq) for Lys60 (default: 59, zero-indexed).",
    )
    parser.add_argument(
        "--res67",
        type=int,
        default=66,
        help="PDB residue number (resSeq) for Phe67 (default: 66, zero-indexed).",
    )
    parser.add_argument(
        "--res4",
        type=int,
        default=3,
        help="PDB residue number (resSeq) for Phe4 (default: 3, zero-indexed).",
    )
    args = parser.parse_args()

    # Validate inputs
    if not os.path.isdir(args.xtc_dir):
        sys.exit(f"Error: directory not found: {args.xtc_dir}")
    if not os.path.isfile(args.reference_pdb):
        sys.exit(f"Error: PDB file not found: {args.reference_pdb}")

    # Find all .xtc files
    xtc_files = sorted(glob.glob(os.path.join(args.xtc_dir, args.pattern)))
    if not xtc_files:
        sys.exit(f"Error: no files matching '{args.pattern}' in {args.xtc_dir}")

    print(f"Reference PDB : {args.reference_pdb}")
    print(f"XTC directory : {args.xtc_dir}")
    print(f"Trajectories  : {len(xtc_files)} file(s) found")
    print(f"Stride        : {args.stride}")
    print(f"Residue resSeq: Lys60={args.res60} (0-idx), Phe67={args.res67} (0-idx), Phe4={args.res4} (0-idx)")
    print(f"Output        : {args.output}")
    print("-" * 60)

    results = []

    for xtc_path in xtc_files:
        basename = os.path.basename(xtc_path)
        print(f"Processing {basename} ... ", end="", flush=True)

        try:
            traj = md.load(xtc_path, top=args.reference_pdb, stride=args.stride)
            p_values = calculate_locking_coordinate(
                traj, res_60=args.res60, res_67=args.res67, res_4=args.res4
            )

            results.append(p_values.reshape(-1, 1))

            print(
                f"{traj.n_frames} frames | "
                f"p: mean={np.mean(p_values):.4f}, "
                f"std={np.std(p_values):.4f}, "
                f"range=[{np.min(p_values):.4f}, {np.max(p_values):.4f}]"
            )

        except Exception as e:
            print(f"FAILED — {e}")
            results[basename] = {"error": str(e)}

    # Save results
    with open(args.output, "wb") as f:
        pickle.dump(results, f, protocol=2)

    print("-" * 60)
    print(f"Results saved to {args.output}")
    print(
        f"Load with: import pickle; data = pickle.load(open('{args.output}', 'rb'))"
    )


if __name__ == "__main__":
    main()
