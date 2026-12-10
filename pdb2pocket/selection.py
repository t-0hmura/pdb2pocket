"""
Rule-based residue selection with an atom-count range (``--selection rule``).

The first coordination sphere is every residue with a heavy atom within 3.5 Å
of a center heavy atom plus every water whose O is within 3.2 Å of a center
N/O; the second sphere adds salt-bridge partners of the selected charged
groups and the residues that coordinate selected metal ions. Only the main
chain that touches the centers is kept. The model is then fitted to
``min_atoms``–``max_atoms`` (all output atoms, cap hydrogens included).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Mapping, Sequence, Set, Tuple

import numpy as np
from Bio import PDB
from Bio.PDB import NeighborSearch

from pdb2pocket.residue_data import AMINO_ACIDS, ION, WATER_RES
from pdb2pocket.structure_formats import standard_resname

SHELL_CUTOFF = 3.5          # Å, residue heavy atom to center heavy atom
WATER_CUTOFF = 3.2          # Å, water O to center N/O
HBOND_CUTOFF = 3.2          # Å, N/O/S to N/O
SALT_BRIDGE_CUTOFF = 4.0    # Å, charged N/O to charged N/O of opposite sign
METAL_COORD_CUTOFF = 2.8    # Å, N/O/S to a metal ion

# Charged groups for salt bridges: amino acids with a nonzero charge in the residue
# table whose charged atoms carry standard names (wwPDB CCD / Amber).
_PHOSPHATE = {"O1P", "O2P", "O3P"}
ANIONIC_ATOMS: Dict[str, Set[str]] = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
    "DAS": {"OD1", "OD2"},
    "DGL": {"OE1", "OE2"},
    "CYM": {"SG"},
    "TYM": {"OH"},
    "SEP": _PHOSPHATE,
    "TPO": _PHOSPHATE,
    "PTR": _PHOSPHATE,
    "CSD": {"OD1", "OD2"},
    "OCS": {"OD1", "OD2", "OD3"},
    "KCX": {"OQ1", "OQ2"},
    "CGU": {"OE11", "OE12", "OE21", "OE22"},
}
CATIONIC_ATOMS: Dict[str, Set[str]] = {
    "LYS": {"NZ"},
    "ARG": {"NE", "NH1", "NH2"},
    "HIP": {"ND1", "NE2"},
    "MLY": {"NZ"},
    "DLY": {"NZ"},
    "DAR": {"NE", "NH1", "NH2"},
}
HIS_RING_N = {"ND1", "NE2"}
C_TERMINAL_ATOMS = {"O", "OXT"}
BACKBONE_HEAVY = {"N", "CA", "C", "O", "OXT"}
_NOT_METAL = {"NH4", "H3O+", "H3O", "HE+", "HZ+"}

# Removal order when the model is too large: lowest tier first.
TIER_NAMES = {
    0: "second sphere, nonpolar",
    1: "second sphere, polar",
    2: "first sphere, nonpolar",
    3: "second sphere, chargeable",
    4: "first sphere, polar",
    5: "first sphere, chargeable",
}

# Residues that can carry a charge, whatever their protonation state; amino acids
# with a nonzero charge in the residue table and charged ions also count.
CHARGEABLE_RESNAMES = {"ASP", "ASH", "GLU", "GLH", "LYS", "LYN", "ARG", "ARN",
                       "HIS", "HID", "HIE", "HIP"}


@dataclass
class Unit:
    """A residue or water that the rules can add or remove."""

    sphere: int          # 1 = first coordination sphere, 2 = second
    polar: bool          # polar contact with its partner (see module docstring)
    distance: float      # shortest heavy-atom distance to the centers (Å)
    reason: str
    charged: bool = False  # can carry a charge (see CHARGEABLE_RESNAMES)

    @property
    def tier(self) -> int:
        """Removal order, lowest first (see TIER_NAMES)."""
        if self.charged:
            return 3 if self.sphere == 2 else 5
        if self.sphere == 2:
            return 1 if self.polar else 0
        return 4 if self.polar else 2

    @property
    def removal_key(self) -> Tuple[int, float]:
        """Sort key for removal: by tier, then the farthest from the centers first."""
        return (self.tier, -self.distance)


def _element(atom: PDB.Atom.Atom) -> str:
    element = str(atom.element or "").strip().upper()
    return "H" if element == "D" else element


def _heavy(atoms: Iterable[PDB.Atom.Atom]) -> List[PDB.Atom.Atom]:
    return [a for a in atoms if _element(a) != "H"]


def _polar(atoms: Iterable[PDB.Atom.Atom], elements: Sequence[str] = ("N", "O")) -> List[PDB.Atom.Atom]:
    return [a for a in atoms if _element(a) in elements]


def _his_is_cationic(res: PDB.Residue.Residue) -> bool:
    """HIS is a cation when both ring N carry an H (HD1 and HE2). A HIS without any
    hydrogen atom counts as a cation, as protonation cannot be read from it."""
    names = {a.get_name() for a in res if _element(a) == "H"}
    if not names:
        return True
    return {"HD1", "HE2"} <= names


def _charged_groups(res: PDB.Residue.Residue) -> List[Tuple[int, List[PDB.Atom.Atom]]]:
    """Return the charged groups of a residue as (sign, atoms).

    Side chains of the residues in ANIONIC_ATOMS / CATIONIC_ATOMS, HIP and a HIS with
    H on both ring N (or with no H atoms at all), and the C-terminal carboxylate
    (O and OXT of a residue that has OXT). HID, HIE and a HIS with one ring H are neutral.
    """
    name = standard_resname(res)
    groups: List[Tuple[int, List[PDB.Atom.Atom]]] = []
    if name in ANIONIC_ATOMS:
        groups.append((-1, [a for a in res if a.get_name() in ANIONIC_ATOMS[name]]))
    elif name in CATIONIC_ATOMS:
        groups.append((1, [a for a in res if a.get_name() in CATIONIC_ATOMS[name]]))
    elif name == "HIS" and _his_is_cationic(res):
        groups.append((1, [a for a in res if a.get_name() in HIS_RING_N]))
    if any(a.get_name() == "OXT" for a in res):
        groups.append((-1, [a for a in res if a.get_name() in C_TERMINAL_ATOMS]))
    return [(sign, atoms) for sign, atoms in groups if atoms]


def _is_chargeable(res: PDB.Residue.Residue, amino_acids: Mapping[str, int]) -> bool:
    name = standard_resname(res)
    if name in CHARGEABLE_RESNAMES:
        return True
    if name in amino_acids:
        return amino_acids[name] != 0
    return name in ION and ION[name] != 0


def _is_metal(res: PDB.Residue.Residue) -> bool:
    name = standard_resname(res)
    return name in ION and ION[name] > 0 and name not in _NOT_METAL


def _min_distance(atoms: Sequence[PDB.Atom.Atom], ref_xyz: np.ndarray) -> float:
    if not atoms or ref_xyz.size == 0:
        return float("inf")
    xyz = np.array([a.get_coord() for a in atoms], dtype=float)
    diff = xyz[:, None, :] - ref_xyz[None, :, :]
    return float(np.sqrt((diff * diff).sum(axis=2)).min())


def _within(ns: NeighborSearch, atoms: Iterable[PDB.Atom.Atom], cutoff: float) -> List[PDB.Atom.Atom]:
    found: Dict[int, PDB.Atom.Atom] = {}
    for atom in atoms:
        for other in ns.search(atom.get_coord(), cutoff):
            found[id(other)] = other
    return list(found.values())


def classify_residues(
    structure: PDB.Structure.Structure,
    center_residues: Sequence[PDB.Residue.Residue],
    include_h2o: bool,
    *,
    amino_acids: Mapping[str, int] = AMINO_ACIDS,
) -> Tuple[Dict[Tuple, Unit], Set[Tuple], List[Tuple[Tuple, Unit]]]:
    """
    Apply the rules to one structure.

    Returns
    -------
    units : dict full-id -> Unit
        First- and second-sphere residues and waters chosen by the rules.
    backbone_contact_ids : set of full-ids
        Amino acids in ``units`` with a main-chain heavy atom within 3.5 Å of a center heavy atom.
    fill_candidates : list of (full-id, Unit)
        Residues and waters to add, in order, when the model is below ``min_atoms``:
        hydrogen-bond partners of the selection first, then the residues nearest to the centers.
    """
    center_ids = {r.get_full_id() for r in center_residues}
    center_atoms = [a for r in center_residues for a in r]
    center_heavy = _heavy(center_atoms)
    center_np = _polar(center_atoms)
    center_xyz = np.array([a.get_coord() for a in center_heavy], dtype=float).reshape(-1, 3)

    all_atoms = list(structure.get_atoms())
    ns = NeighborSearch(all_atoms)

    def is_water(res) -> bool:
        return standard_resname(res) in WATER_RES

    def distance(res) -> float:
        return _min_distance(_heavy(res), center_xyz)

    def contacts(res, partner_np: Sequence[PDB.Atom.Atom], partner_heavy: Sequence[PDB.Atom.Atom],
                 partner_metals: Sequence[PDB.Atom.Atom]) -> bool:
        """Polar contact: N/O/S within 3.2 Å of a partner N/O, a charged group within
        4.0 Å of a partner heavy atom, or an N/O/S within 2.8 Å of a partner metal."""
        nos = _polar(res, ("N", "O", "S"))
        if partner_np:
            if _within(NeighborSearch(list(partner_np)), nos, HBOND_CUTOFF):
                return True
        if partner_heavy:
            ns_p = NeighborSearch(list(partner_heavy))
            for _sign, charged in _charged_groups(res):
                if _within(ns_p, charged, SALT_BRIDGE_CUTOFF):
                    return True
        if partner_metals:
            ns_m = NeighborSearch(list(partner_metals))
            if _within(ns_m, nos, METAL_COORD_CUTOFF):
                return True
        return False

    units: Dict[Tuple, Unit] = {}
    backbone_contact_ids: Set[Tuple] = set()

    # First sphere: heavy-atom shell (waters excluded here).
    for atom in _within(ns, center_heavy, SHELL_CUTOFF):
        if _element(atom) == "H":
            continue
        res = atom.get_parent()
        fid = res.get_full_id()
        if fid in center_ids or is_water(res):
            continue
        if fid not in units:
            units[fid] = Unit(sphere=1, polar=False, distance=distance(res), reason="shell",
                              charged=_is_chargeable(res, amino_acids))
        if standard_resname(res) in amino_acids and atom.get_name() in BACKBONE_HEAVY:
            backbone_contact_ids.add(fid)

    # First sphere: waters whose O is within 3.2 Å of a center N/O.
    if include_h2o:
        for atom in _within(ns, center_np, WATER_CUTOFF):
            res = atom.get_parent()
            fid = res.get_full_id()
            if is_water(res) and _element(atom) == "O" and fid not in center_ids:
                units[fid] = Unit(sphere=1, polar=True, distance=distance(res), reason="water")

    center_metals = [a for r in center_residues if _is_metal(r) for a in r]
    for fid, unit in units.items():
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if _is_metal(res) or is_water(res) or contacts(res, center_np, center_heavy, center_metals):
            unit.polar = True

    # Second sphere: salt-bridge partners of selected charged residues.
    for fid in list(units):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        for sign, charged in _charged_groups(res):
            for atom in _within(ns, charged, SALT_BRIDGE_CUTOFF):
                other = atom.get_parent()
                ofid = other.get_full_id()
                if ofid in center_ids or ofid in units:
                    continue
                if any(osign == -sign and any(atom is a for a in ocharged)
                       for osign, ocharged in _charged_groups(other)):
                    units[ofid] = Unit(sphere=2, polar=True, distance=distance(other),
                                       reason="salt bridge", charged=True)

    # Second sphere: residues and waters that coordinate a selected metal ion.
    metals = list(center_metals)
    for fid in list(units):
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if _is_metal(res):
            metals.extend(res)
    for atom in _within(ns, metals, METAL_COORD_CUTOFF):
        if _element(atom) not in ("N", "O", "S"):
            continue
        res = atom.get_parent()
        fid = res.get_full_id()
        if fid in center_ids or (is_water(res) and not include_h2o):
            continue
        if fid in units:
            units[fid].polar = True
        else:
            units[fid] = Unit(sphere=2, polar=True, distance=distance(res), reason="metal coordination",
                              charged=_is_chargeable(res, amino_acids))

    def kept_main_chain(res, atom, main_chain_kept: bool) -> bool:
        """False for a main-chain atom that the model drops."""
        return (main_chain_kept or standard_resname(res) not in amino_acids
                or atom.get_name() not in BACKBONE_HEAVY)

    # Candidates for --min-atoms: hydrogen-bond partners first, then the nearest residues.
    # Only atoms that stay in the model count: side-chain N/O, waters, and the main
    # chain of residues whose main chain touches the centers.
    selected_np = list(center_np)
    for fid in units:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        selected_np.extend(a for a in _polar(res) if kept_main_chain(res, a, fid in backbone_contact_ids))
    hbond: Dict[Tuple, Unit] = {}
    for atom in _within(ns, selected_np, HBOND_CUTOFF):
        if _element(atom) not in ("N", "O"):
            continue
        res = atom.get_parent()
        if not kept_main_chain(res, atom, False):
            continue
        fid = res.get_full_id()
        if fid in center_ids or fid in units or fid in hbond:
            continue
        if is_water(res) and not include_h2o:
            continue
        hbond[fid] = Unit(sphere=2, polar=True, distance=distance(res), reason="hydrogen bond")
    nearest: Dict[Tuple, Unit] = {}
    for res in structure.get_residues():
        fid = res.get_full_id()
        if fid in center_ids or fid in units or fid in hbond or is_water(res):
            continue
        if fid[1] != center_residues[0].get_full_id()[1]:
            continue
        if not any(kept_main_chain(res, a, False) for a in _heavy(res)):
            continue  # GLY: nothing left once the main chain is dropped
        nearest[fid] = Unit(sphere=2, polar=False, distance=distance(res), reason="nearest")
    fill = sorted(hbond.items(), key=lambda kv: (kv[1].distance, kv[0]))
    fill += sorted(nearest.items(), key=lambda kv: (kv[1].distance, kv[0]))
    return units, backbone_contact_ids, fill


def fit_atom_range(
    units: Mapping[Tuple, Unit],
    fill_candidates: Sequence[Tuple[Tuple, Unit]],
    count_atoms: Callable[[Set[Tuple]], int],
    max_atoms: int,
    min_atoms: int,
) -> Tuple[Set[Tuple], int, List[Tuple[Tuple, Unit]], List[Tuple[Tuple, Unit]]]:
    """
    Fit the selection to the atom range.

    ``count_atoms(unit_ids)`` returns the number of output atoms (cap hydrogens
    included) of the model built from the centers, the forced residues and
    ``unit_ids``. Above ``max_atoms``, units are removed by tier
    (second sphere nonpolar → second sphere polar → first sphere nonpolar →
    second sphere chargeable → first sphere polar → first sphere chargeable),
    the farthest from the centers first. Below
    ``min_atoms``, ``fill_candidates`` are added in order until the first one that
    would take the model over ``max_atoms``.

    Returns (unit_ids, n_atoms, removed, added).
    """
    current: Set[Tuple] = set(units)
    n_atoms = count_atoms(current)
    removed: List[Tuple[Tuple, Unit]] = []
    added: List[Tuple[Tuple, Unit]] = []

    if n_atoms > max_atoms:
        order = sorted(units.items(), key=lambda kv: (kv[1].removal_key, kv[0]))
        for fid, unit in order:
            current.discard(fid)
            removed.append((fid, unit))
            n_atoms = count_atoms(current)
            if n_atoms <= max_atoms:
                break
    elif n_atoms < min_atoms:
        for fid, unit in fill_candidates:
            trial = current | {fid}
            n_trial = count_atoms(trial)
            if n_trial > max_atoms:
                break  # stop at the first candidate that does not fit; later ones are farther
            current, n_atoms = trial, n_trial
            added.append((fid, unit))
            if n_atoms >= min_atoms:
                break
    return current, n_atoms, removed, added
