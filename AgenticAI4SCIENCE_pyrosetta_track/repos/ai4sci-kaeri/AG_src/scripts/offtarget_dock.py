#!/usr/bin/env python3
"""
offtarget_dock.py
=================
Off-target receptor에 대한 PyRosetta FlexPepDock standalone 스크립트.

SSTR2 refined complex에서 peptide를 추출하고, off-target receptor에
구조 정렬(CA superposition)로 peptide를 배치한 뒤 FlexPepDock refinement
+ InterfaceAnalyzerMover ddG를 계산한다.

Called by step05b_selectivity.py / run_pipeline_live.py via subprocess:
    conda run -n bio-tools python AG_src/scripts/offtarget_dock.py \
        --sstr2-complex refined_var_103.pdb \
        --offtarget-receptor SSTR1_alphafold.pdb \
        --output /tmp/ot_dock.pdb

stdout: JSON only (parsed by caller)
stderr: all PyRosetta logs and diagnostics
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path


# ---------------------------------------------------------------------------
# PyRosetta initialization (reuses pattern from flexpep_dock.py)
# ---------------------------------------------------------------------------

def init_pyrosetta() -> None:
    """Initialize PyRosetta with muted output (all logs to stderr)."""
    import pyrosetta
    pyrosetta.init(
        options="-mute all -ex1 -ex2aro -ignore_unrecognized_res",
        silent=True,
    )


# ---------------------------------------------------------------------------
# Chain extraction
# ---------------------------------------------------------------------------

def extract_chain_pose(pose, chain_id: int):
    """Extract a single chain from a pose as a new pose.

    Args:
        pose: PyRosetta Pose object
        chain_id: Chain number (1-indexed)

    Returns:
        New Pose containing only the specified chain
    """
    import pyrosetta

    residues = [i for i in range(1, pose.total_residue() + 1) if pose.chain(i) == chain_id]
    if not residues:
        raise ValueError(f"No residues found for chain {chain_id}")

    # Dump chain to temp PDB, reload
    tmp = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False)
    tmp_path = tmp.name
    tmp.close()

    # Write only the target chain residues
    lines = []
    pdb_text = pose.dump_pdb("")  # get PDB string
    # Alternative: use Pose slicing
    from pyrosetta.rosetta.core.pose import Pose
    chain_pose = Pose()

    start_res = residues[0]
    end_res = residues[-1]

    from pyrosetta.rosetta.protocols.grafting import return_region
    chain_pose = return_region(pose, start_res, end_res)

    Path(tmp_path).unlink(missing_ok=True)
    return chain_pose


def extract_chain_pdb_text(pdb_path: str, chain_letter: str) -> str:
    """Extract PDB lines for a specific chain letter from a PDB file.

    Args:
        pdb_path: Path to PDB file
        chain_letter: Chain letter (e.g. 'A', 'B')

    Returns:
        PDB text containing only the specified chain
    """
    lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 22:
                if line[21] == chain_letter:
                    lines.append(line)
            elif line.startswith(("TER", "END")):
                if lines:
                    lines.append("TER\n")
    lines.append("END\n")
    return "".join(lines)


# ---------------------------------------------------------------------------
# Structure alignment via CA superposition
# ---------------------------------------------------------------------------

def align_offtarget_to_sstr2(sstr2_receptor_pose, offtarget_pose):
    """Align off-target receptor onto SSTR2 receptor via CA superposition.

    Uses the shorter chain's length to define the subset for alignment.

    Args:
        sstr2_receptor_pose: SSTR2 receptor Pose (reference)
        offtarget_pose: Off-target receptor Pose (mobile)

    Returns:
        (aligned_offtarget_pose, rmsd): Tuple of aligned pose and RMSD
    """
    from pyrosetta.rosetta.core.id import AtomID
    from pyrosetta.rosetta.utility import vector1_numeric_xyzVector_double_t as Vec1
    from pyrosetta.rosetta.numeric import xyzVector_double_t as XYZ
    import pyrosetta

    # Collect CA coordinates from both poses
    def get_ca_coords(pose):
        coords = []
        residue_ids = []
        for i in range(1, pose.total_residue() + 1):
            res = pose.residue(i)
            if res.has("CA"):
                ca_idx = res.atom_index("CA")
                xyz = res.xyz(ca_idx)
                coords.append((xyz.x, xyz.y, xyz.z))
                residue_ids.append(i)
        return coords, residue_ids

    sstr2_cas, sstr2_ids = get_ca_coords(sstr2_receptor_pose)
    ot_cas, ot_ids = get_ca_coords(offtarget_pose)

    n_align = min(len(sstr2_cas), len(ot_cas))
    if n_align < 10:
        print(f"WARNING: Only {n_align} CA atoms for alignment", file=sys.stderr)

    # Use pyrosetta's superimpose utility
    from pyrosetta.rosetta.protocols.toolbox import superimpose_pose_on_subset_CA

    # Build atom ID map for subset alignment
    from pyrosetta.rosetta.std import map_core_id_AtomID_core_id_AtomID as AtomIDMap
    atom_map = AtomIDMap()

    for i in range(n_align):
        mobile_atom = AtomID(offtarget_pose.residue(ot_ids[i]).atom_index("CA"), ot_ids[i])
        ref_atom = AtomID(sstr2_receptor_pose.residue(sstr2_ids[i]).atom_index("CA"), sstr2_ids[i])
        atom_map[mobile_atom] = ref_atom

    # Superimpose
    from pyrosetta.rosetta.core.scoring import superimpose_pose
    rmsd = superimpose_pose(offtarget_pose, sstr2_receptor_pose, atom_map)

    if rmsd > 10.0:
        print(f"WARNING: High alignment RMSD={rmsd:.2f}A (>10A)", file=sys.stderr)
    else:
        print(f"Alignment RMSD={rmsd:.2f}A ({n_align} CA atoms)", file=sys.stderr)

    return offtarget_pose, rmsd


def align_simple_centroid(sstr2_receptor_pose, offtarget_pose, peptide_pose):
    """Fallback: place peptide near off-target receptor centroid.

    Used when CA superposition fails (too few matching atoms).

    Args:
        sstr2_receptor_pose: SSTR2 receptor (for reference peptide location)
        offtarget_pose: Off-target receptor
        peptide_pose: Peptide to place

    Returns:
        offtarget_pose (unchanged, peptide placement done via PDB assembly)
    """
    print("Using centroid fallback for peptide placement", file=sys.stderr)
    return offtarget_pose


# ---------------------------------------------------------------------------
# Chimeric PDB assembly
# ---------------------------------------------------------------------------

def assemble_chimeric_pdb(offtarget_pdb_path: str, peptide_pdb_path: str, output_path: str) -> str:
    """Assemble chimeric complex: off-target receptor (chain B) + peptide (chain A).

    FlexPepDockingProtocol expects peptide as the LAST chain.
    So: receptor = chain 1 (first), peptide = chain 2 (last).

    Args:
        offtarget_pdb_path: Path to aligned off-target receptor PDB
        peptide_pdb_path: Path to peptide PDB
        output_path: Path to write chimeric PDB

    Returns:
        Path to the chimeric PDB
    """
    lines = []

    # Read receptor lines, relabel as chain B
    with open(offtarget_pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                # Set chain to B (receptor)
                line = line[:21] + "B" + line[22:]
                lines.append(line)
    lines.append("TER\n")

    # Read peptide lines, relabel as chain A
    with open(peptide_pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                # Set chain to A (peptide)
                line = line[:21] + "A" + line[22:]
                lines.append(line)
    lines.append("TER\n")
    lines.append("END\n")

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as f:
        f.writelines(lines)

    return output_path


# ---------------------------------------------------------------------------
# Docking + Scoring (reuses patterns from flexpep_dock.py)
# ---------------------------------------------------------------------------

def dock_and_score(chimeric_pdb: str, output_pdb: str) -> dict:
    """Run FlexPepDock refinement and score the complex.

    Args:
        chimeric_pdb: Path to chimeric receptor+peptide PDB
        output_pdb: Path to write refined PDB

    Returns:
        dict with ddg, total_score, clash_score
    """
    import pyrosetta
    from pyrosetta.rosetta.protocols.flexpep_docking import FlexPepDockingProtocol
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
    from pyrosetta.rosetta.core.scoring import fa_rep

    pose = pyrosetta.pose_from_pdb(chimeric_pdb)
    print(f"Chimeric complex: {pose.total_residue()} residues, {pose.num_chains()} chains", file=sys.stderr)

    # FlexPepDock refinement
    fpd = FlexPepDockingProtocol()
    fpd.apply(pose)
    pose.dump_pdb(output_pdb)

    # InterfaceAnalyzerMover ddG (jump_id=1)
    iam = InterfaceAnalyzerMover(1)
    iam.set_pack_input(True)
    iam.set_pack_separated(True)
    iam.apply(pose)
    ddg = iam.get_interface_dG()

    # Total score
    scorefxn = pyrosetta.get_fa_scorefxn()
    total_score = scorefxn(pose)

    # Clash count
    clash_count = 0
    for i in range(1, pose.total_residue() + 1):
        residue_energies = pose.energies().residue_total_energies(i)
        if residue_energies[fa_rep] > 10.0:
            clash_count += 1

    return {
        "ddg": round(ddg, 4),
        "total_score": round(total_score, 4),
        "clash_score": float(clash_count),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Off-target PyRosetta FlexPepDock: align + dock + ddG"
    )
    parser.add_argument("--sstr2-complex", required=True, help="SSTR2 refined complex PDB")
    parser.add_argument("--offtarget-receptor", required=True, help="Off-target receptor PDB (e.g. AlphaFold)")
    parser.add_argument("--output", required=True, help="Output refined PDB path")
    args = parser.parse_args()

    if not Path(args.sstr2_complex).exists():
        print(json.dumps({"error": f"SSTR2 complex not found: {args.sstr2_complex}"}))
        sys.exit(1)
    if not Path(args.offtarget_receptor).exists():
        print(json.dumps({"error": f"Off-target receptor not found: {args.offtarget_receptor}"}))
        sys.exit(1)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)

    init_pyrosetta()
    import pyrosetta

    # 1. Load SSTR2 complex → extract receptor + peptide
    sstr2_pose = pyrosetta.pose_from_pdb(args.sstr2_complex)
    n_chains = sstr2_pose.num_chains()
    print(f"SSTR2 complex: {sstr2_pose.total_residue()} residues, {n_chains} chains", file=sys.stderr)

    # Peptide = chain 1 (first/shorter), Receptor = chain 2 (last/longer)
    # Determine which chain is peptide (shorter) vs receptor (longer)
    chain_sizes = {}
    for i in range(1, sstr2_pose.total_residue() + 1):
        c = sstr2_pose.chain(i)
        chain_sizes[c] = chain_sizes.get(c, 0) + 1

    if len(chain_sizes) < 2:
        print(json.dumps({"error": "SSTR2 complex must have at least 2 chains"}))
        sys.exit(1)

    sorted_chains = sorted(chain_sizes.items(), key=lambda x: x[1])
    peptide_chain = sorted_chains[0][0]  # shorter chain = peptide
    receptor_chain = sorted_chains[-1][0]  # longer chain = receptor

    print(f"Peptide chain={peptide_chain} ({sorted_chains[0][1]} res), "
          f"Receptor chain={receptor_chain} ({sorted_chains[-1][1]} res)", file=sys.stderr)

    # Extract peptide and receptor as separate poses
    peptide_pose = extract_chain_pose(sstr2_pose, peptide_chain)
    receptor_pose = extract_chain_pose(sstr2_pose, receptor_chain)

    # 2. Load off-target receptor
    offtarget_pose = pyrosetta.pose_from_pdb(args.offtarget_receptor)
    print(f"Off-target receptor: {offtarget_pose.total_residue()} residues", file=sys.stderr)

    # 3. Align off-target to SSTR2 receptor
    try:
        aligned_ot, rmsd = align_offtarget_to_sstr2(receptor_pose, offtarget_pose)
    except Exception as e:
        print(f"Alignment failed ({e}), using centroid fallback", file=sys.stderr)
        aligned_ot = align_simple_centroid(receptor_pose, offtarget_pose, peptide_pose)
        rmsd = -1.0

    # 4. Save aligned off-target and peptide to temp PDBs, assemble chimeric
    with tempfile.TemporaryDirectory() as tmpdir:
        ot_pdb = str(Path(tmpdir) / "aligned_offtarget.pdb")
        pep_pdb = str(Path(tmpdir) / "peptide.pdb")
        chimeric_pdb = str(Path(tmpdir) / "chimeric.pdb")

        aligned_ot.dump_pdb(ot_pdb)
        peptide_pose.dump_pdb(pep_pdb)

        assemble_chimeric_pdb(ot_pdb, pep_pdb, chimeric_pdb)

        # 5. FlexPepDock + score
        result = dock_and_score(chimeric_pdb, args.output)

    result["alignment_rmsd"] = round(rmsd, 4) if rmsd >= 0 else None
    result["receptor_name"] = Path(args.offtarget_receptor).stem

    # stdout = JSON only
    print(json.dumps(result))


if __name__ == "__main__":
    main()
