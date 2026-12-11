import re
import subprocess
from pathlib import Path


def aace18_from_pdb(
    receptor_pdb: str,
    aace18_dir: str,
    ligand_pdb: str | None = None,
) -> float:
    """
    Compute the AACE18 contact energy of a protein structure or complex.

    The iPot programs calculate inter- and intra-protein contact energies
    using atom-atom statistical contact potentials derived from the Potts
    model. AACE18 uses 18 atom types based on physicochemical properties.

    Source repository (iPot):
        https://github.com/gjoni/iPot

    Reference for AACE18:
        I. Anishchenko, P. J. Kundrotas, I. A. Vakser,
        "Contact Potential for Structure Prediction of Proteins and
        Protein Complexes from Potts Model",
        Biophysical Journal, 115(5): 809-821, 2018.
        https://doi.org/10.1016/j.bpj.2018.07.007

    Parameters
    ----------
    receptor_pdb : str
        Path to the receptor PDB file.
    ipot_dir : str
        Directory containing the aace18 executable and (optionally) the
        contact potential data files.
    ligand_pdb : str, optional
        Path to the ligand PDB file. If provided, the inter-chain energy
        is computed; otherwise the intra-chain energy of the receptor
        is returned.

    Returns
    -------
    float
        AACE18 contact energy.
    """
    cmd = ["./aace18", "-r", receptor_pdb]

    if ligand_pdb is not None:
        cmd.extend(["-l", ligand_pdb])

    result = subprocess.run(
        cmd,
        cwd=aace18_dir,          # potential tables are read from current dir
        capture_output=True,
        text=True,
        check=True,
    )

    out = result.stdout

    # Parse the energy value from the output.
    # aace18 typically prints a line containing the energy as a float.
    numbers = re.findall(r"-?\d+\.\d+", out)
    if not numbers:
        raise RuntimeError(f"Could not parse aace18 output:\n{out}")
    return float(numbers[-1])