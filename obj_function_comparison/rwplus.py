import re
import subprocess
from pathlib import Path


def rwplus_from_pdb(pdb_file_path: str, rwplus_dir: str) -> float:
    """
    Compute the RWplus energy of a protein structure with calRWplus.

    J. Zhang and Y. Zhang, "A Novel Side-Chain Orientation Dependent
    Potential Derived from Random-Walk Reference State for Protein Fold
    Selection and Structure Prediction", PLoS ONE, 5(10): e15386, 2010.

    Parameters
    ----------
    pdb_file_path : str
        Path to the PDB file.
    rwplus_dir : str
        Directory containing the calRWplus executable and its data files
        (rw.dat, scb.dat).

    Returns
    -------
    float
        RWplus energy of the structure.
    """
    out = subprocess.run(
        ["./calRWplus", pdb_file_path],
        cwd=rwplus_dir,          # data files are read from the current dir
        capture_output=True, text=True, check=True,
    ).stdout

    # Last number printed in the output = energy
    numbers = re.findall(r"-?\d+\.\d+", out)
    if not numbers:
        raise RuntimeError(f"Could not parse calRWplus output:\n{out}")
    return float(numbers[-1])