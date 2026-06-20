#!/usr/bin/env python3
"""
pdb_to_xtc.py
-------------
Combines all .pdb files in a folder into a single .xtc trajectory file.
Each PDB file becomes one frame in the output XTC.

Requirements:
    pip install MDAnalysis

Usage:
    python pdb_to_xtc.py --input_dir ./pdb_files --output combined.xtc

Arguments:
    --input_dir  : Folder containing .pdb files (default: current directory)
    --output     : Output .xtc filename (default: combined.xtc)
    --sorted     : Sort files alphabetically before combining (default: True)
    --pattern    : Glob pattern to match files (default: *.pdb)
"""

import argparse
import glob
import os
import sys


def combine_pdbs_to_xtc(input_dir: str, output: str, sorted_files: bool, pattern: str):
    try:
        import MDAnalysis as mda
    except ImportError:
        print("ERROR: MDAnalysis is not installed.")
        print("Install it with:  pip install MDAnalysis")
        sys.exit(1)

    # --- Discover PDB files ---
    search_path = os.path.join(input_dir, pattern)
    pdb_files = glob.glob(search_path)

    if not pdb_files:
        print(f"ERROR: No files matching '{pattern}' found in '{input_dir}'")
        sys.exit(1)

    if sorted_files:
        pdb_files = sorted(pdb_files)

    print(f"Found {len(pdb_files)} PDB file(s) to combine:")
    for f in pdb_files:
        print(f"  {f}")

    # --- Load the first PDB to initialise the Universe ---
    first_pdb = pdb_files[0]
    print(f"\nInitialising from: {first_pdb}")
    u = mda.Universe(first_pdb)
    n_atoms = u.atoms.n_atoms
    print(f"  Atoms per frame : {n_atoms}")

    # --- Write all PDB frames into the output XTC ---
    print(f"\nWriting combined trajectory to: {output}\n")
    n_frames_total = 0

    with mda.Writer(output, n_atoms) as writer:
        for pdb_file in pdb_files:
            # Reload universe for each PDB
            u_frame = mda.Universe(pdb_file)

            # Validate atom count consistency
            if u_frame.atoms.n_atoms != n_atoms:
                print(f"  WARNING: '{pdb_file}' has {u_frame.atoms.n_atoms} atoms "
                      f"(expected {n_atoms}) — skipping.")
                continue

            writer.write(u_frame.atoms)
            n_frames_total += 1
            print(f"  [{n_frames_total:>4}] Written: {os.path.basename(pdb_file)}")

    print(f"\nDone! {n_frames_total} frame(s) written to '{output}'")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Combine multiple .pdb files into a single .xtc trajectory.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input_dir", "-i",
        default=".",
        help="Directory containing .pdb files",
    )
    parser.add_argument(
        "--output", "-o",
        default="combined.xtc",
        help="Output .xtc file path",
    )
    parser.add_argument(
        "--no-sort",
        dest="sorted_files",
        action="store_false",
        default=True,
        help="Disable alphabetical sorting of input files",
    )
    parser.add_argument(
        "--pattern", "-p",
        default="*.pdb",
        help="Glob pattern to match PDB files",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    combine_pdbs_to_xtc(
        input_dir=args.input_dir,
        output=args.output,
        sorted_files=args.sorted_files,
        pattern=args.pattern,
    )
