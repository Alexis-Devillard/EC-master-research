# Imports and init
import pyrosetta
from pyrosetta.rosetta.core.id import AtomID, AtomID_Map_double_t
from pyrosetta.rosetta.core.pose import initialize_atomid_map
from pyrosetta.rosetta.core.scoring import calc_per_atom_sasa
from pyrosetta.rosetta.utility import vector1_double

import pandas as pd

# Initialize PyRosetta once (-mute all to limit log output)
pyrosetta.init("-mute all -ignore_unrecognized_res")


def sasa_per_atom(pdb_file, probe_radius=1.5, include_hydrogens=False):
    """
    Compute the SASA (Å²) of every atom of a protein from a PDB file.

    Parameters
    ----------
    pdb_file : str
        Path to the PDB file.
    probe_radius : float
        Probe (solvent) radius in Å. Default is 1.5.
    include_hydrogens : bool
        If False, hydrogens (added by Rosetta) are excluded from the output.

    Returns
    -------
    pandas.DataFrame
        One row per atom, with columns:
        - chain (str): chain identifier
        - res_num (int): PDB residue number
        - res_name (str): three-letter residue name
        - atom (str): atom name
        - sasa (float): solvent accessible surface area (Å²)
    """
    pose = pyrosetta.pose_from_pdb(pdb_file)

    atom_sasa = AtomID_Map_double_t()
    rsd_sasa = vector1_double()

    # Per-atom SASA (per-residue SASA is stored in rsd_sasa)
    calc_per_atom_sasa(pose, atom_sasa, rsd_sasa, probe_radius)

    results = []
    info = pose.pdb_info()
    for i in range(1, pose.total_residue() + 1):
        res = pose.residue(i)
        for j in range(1, res.natoms() + 1):
            if not include_hydrogens and res.atom_is_hydrogen(j):
                continue
            results.append({
                "chain": info.chain(i),
                "res_num": info.number(i),
                "res_name": res.name3(),
                "atom": res.atom_name(j).strip(),
                "sasa": atom_sasa.get(AtomID(j, i)),
            })
    return pd.DataFrame(results)


# Atomic solvation parameter
# from D. Eisenberg and A. D. McLachlan, “Solvation energy in protein folding and binding”,
# Nature, vol. 319, no. 6050, pp. 199–203, 1986.
asp = {"C": 16.0, "S": 21.0, "N/O": -6.0, "O-": -24.0, "N+": -50.0}

def pdb_atom_to_asp_atom(res_name, atom, is_nterm=False, is_cterm=False):
    """
    Map a PDB heavy atom to its Eisenberg-McLachlan atomic solvation type.

    Parameters
    ----------
    res_name : str
        Three-letter residue name (e.g. "ASP", "LYS").
    atom : str
        PDB atom name (e.g. "CA", "OD1", "NZ"). Hydrogens are not supported.
    is_nterm : bool
        If True, the residue is the N-terminal residue of its chain, and its
        backbone nitrogen is typed as charged ("N+"). Default is False.
    is_cterm : bool
        If True, the residue is the C-terminal residue of its chain, and its
        backbone oxygen is typed as charged ("O-"). Default is False.

    Returns
    -------
    str
        Atomic solvation type, one of the keys of `asp`:
        - "C": carbon
        - "S": sulfur
        - "N/O": neutral nitrogen or oxygen
        - "O-": charged oxygen (C-terminal O/OXT, ASP OD1/OD2, GLU OE1/OE2)
        - "N+": charged nitrogen (N-terminal N, LYS NZ, ARG NE/NH1/NH2)

    Raises
    ------
    ValueError
        If the atom element is not C, N, O or S (e.g. hydrogen or a
        heteroatom).
    """
    el = atom[0]  # H excluded, so C, N, O or S
    if el == "C":
        return "C"
    if el == "S":
        return "S"
    if el == "O":
        if atom == "OXT" or (is_cterm and atom == "O"):
            return "O-"
        if res_name == "ASP" and atom in ("OD1", "OD2"):
            return "O-"
        if res_name == "GLU" and atom in ("OE1", "OE2"):
            return "O-"
        return "N/O"
    if el == "N":
        if is_nterm and atom == "N":
            return "N+"
        if res_name == "LYS" and atom == "NZ":
            return "N+"
        if res_name == "ARG" and atom in ("NE", "NH1", "NH2"):
            return "N+"
        return "N/O"

    raise ValueError(
        f"Unsupported atom for Eisenberg-McLachlan typing: "
        f"residue={res_name!r}, atom={atom!r}"
    )


def add_asp(sasa_df):
    """
    Add the Eisenberg-McLachlan solvation type and parameter to a per-atom
    DataFrame (e.g. the output of sasa_per_atom). Termini are the first and
    last residues of each chain, in row order.
    """
    df = sasa_df.copy()
    grp = df.groupby("chain", sort=False)["res_num"]
    is_nterm = df["res_num"] == grp.transform("first")
    is_cterm = df["res_num"] == grp.transform("last")

    df["asp_type"] = [
        pdb_atom_to_asp_atom(r, a, is_nterm=n, is_cterm=c)
        for r, a, n, c in zip(df["res_name"], df["atom"], is_nterm, is_cterm)
    ]
    df["asp"] = df["asp_type"].map(asp)
    return df


def sasa_from_pdb(pdb_file_path: str) -> float:
    """
    Compute the Eisenberg-McLachlan solvation free energy of a protein
    from a PDB file.

    The per-atom SASA is computed with PyRosetta and the
    ASP follow D. Eisenberg and A. D. McLachlan, 
    "Solvation energy in protein folding and binding",
    Nature, vol. 319, no. 6050, pp. 199-203, 1986.

    Parameters
    ----------
    pdb_file_path : str
        Path to the PDB file.

    Returns
    -------
    float
        Solvation free energy of the protein (kcal/mol). 
    """
    df_sasa = sasa_per_atom(pdb_file_path)  # SASA in Å²
    df = add_asp(df_sasa)                   # ASP in cal/mol/Å²
    df["dG_solv"] = df["asp"] * df["sasa"]

    return df["dG_solv"].sum() / 1000       # In kcal/mol


if __name__ == "__main__":
    pdb_file = "/home/alexis_devillard/EC-master-research/data/benchmark/structures/1ACB_l_b.pdb"

    g_sol = sasa_from_pdb(pdb_file)
    print(g_sol)