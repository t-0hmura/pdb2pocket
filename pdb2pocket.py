"""
pdb2pocket.py — Automated Binding-Pocket extractor for protein–substrate complexes
============================================================================

Binding-Pocket (Active Site) Extracter for QM/MM and Cluster model calculation, 
for example, for studying enzyme catalytic mechanisms.

Key features
------------
* **Residue selection around the substrate**  
  1. Any residue that has *any* atom within **--radius** Å of a substrate atom  
     is selected.  
  2. Additionally, hetero-atoms (non-C/H) of any residue that fall within  
     **--radius_het2het** Å of a substrate hetero-atom pull in their parent residues.  
  3. Water molecules are included by default; set `--include_H2O false` to drop them.  

* **Side-chain/backbone truncation rules**  
  * **Isolated residues** (segment length = 1) are trimmed to *pure side-chain*:
    backbone atoms {N, CA, C, O, OXT, H/H1-3, HN, HA/HA2/HA3} are deleted  
    (exception – **PRO never loses N, CA, HA, H/H1-3\*** so the five-membered ring stays
    intact).  
  * **Continuous peptide stretches** retain their internal backbone; only
    terminal caps are removed (N-terminal: N/H*, C-terminal: C/O/OXT).  
  * **Cys–Cys disulfides**: if either cysteine of a C–Sγ···Sγ–C pair (≤ 2.5 Å)
    is in the Active Site, its partner cysteine is added automatically.
  * **`--exclude_backbone true`**: for *all* amino-acid residues **except the
    substrate**, the entire main-chain scaffold (N, H*, CA, HA*, C, O) is removed,
    leaving only side-chain atoms. **For PRO, the N, CA, HA, H/H1-3\* atoms are
    retained.**
  * **Proline adjacency rule**: if a selected **PRO** is **not** at the chain N-terminus,
    its **N-side (preceding)** residue is automatically included. When backbone
    exclusion is active, that neighbor’s carbonyl **C** and **O/OXT** are preserved
    so the peptide bond to PRO–N remains intact. **Additionally, the neighbor’s
    CA is *always* preserved (independent of `--exclude_backbone`).**

* **Link-H addition for cut bonds** (optional with `--add_linkH`)  
  * For bonds cut by truncation, add a hydrogen **along the severed bond direction**:
    **1.09 Å** when the **parent atom is Carbon**.  
  * The link-H atoms are appended **after the extracted structure**, separated by a **TER**
    line, and emitted as a contiguous block of `HETATM` records with **atom name `HL`**
    and **residue name `LKH`**.

* **Output**  
  A new PDB (<output_pdb>) that contains only the selected residues, already
  truncated according to the rules above and suitable for downstream ML/MM
  workflows.  If `--add_linkH true` is specified, a `TER` line is followed by a
  block of link-H atoms.

Command-line usage
------------------
    pdb2pocket -i complex.pdb -c substrate.pdb \
        [-o pocket.pdb]
        [-r / --radius 2.6] [--radius_het2het 2.6] \
        [--include_H2O true|false] [--exclude_backbone true|false] \
        [--add_linkH true|false]
        [-v / --verbose]

    # -c also accepts residue-ID lists
    pdb2pocket -i complex.pdb -c '123,124'
    pdb2pocket -i complex.pdb -c 'A:123,B:456'
    # (Insertion codes supported as 123A or A:123A)

Example
    pdb2pocket -i complex.pdb -c substrate.pdb -o pocket.pdb -r 6.0 --radius_het2het 6.0 --include_H2O true --exclude_backbone true --add_linkH true

Arguments
~~~~~~~~~
-i / --input  complex_pdb      Protein–substrate complex PDB file (all atoms).
-c / --center substrate_spec   Either a PDB containing *exactly* the substrate residue(s),
                               or a comma/space-separated list of residue IDs:
                               '123,124' or 'A:123,B:456'. Insertion codes allowed
                               as '123A' or 'A:123A'.
-o / --output output_pdb       Path where the trimmed ML-region PDB will be written.

Options
~~~~~~~
-r / --radius       Distance (Å) from any substrate atom for residue inclusion
                    (default: 2.6 Å).
--radius_het2het    The distance (Å) from substrate hetero-element atoms to protein hetero-element atoms used for additional residue inclusion. 
                    Additional Residues are included when `--radius_het2het` is larger than `--radius`. (default: 2.6)
--include_H2O       Include crystallographic/explicit waters (default: true).
--exclude_backbone  Remove all main-chain atoms (N, H, CA, HA, C, O) from every
                    amino-acid residue except the substrate (default: true).
                    **For PRO, the N, CA, and HA* atoms are retained.**
                    If false, only terminal N and C caps are removed.
--add_linkH         Add link hydrogens for severed bonds and append them after a TER line
                    with atom name HL and residue name LKH. Coordinates are placed along
                    the cut-bond direction at 1.09 Å for **C–H only**. (default: true)
-v / --verbose      Enable verbose logging (INFO level). Default logging level is WARNING.

Dependencies
------------
* Python ≥ 3.9
* Biopython ≥ 1.80 (for `Bio.PDB`)
* NumPy (indirectly via Biopython)
"""

from __future__ import annotations
import argparse
import logging
from typing import Dict, List, Set, Tuple
import io as _io
import numpy as np
import os
import re

from Bio import PDB
from Bio.PDB import NeighborSearch

# ---------------------------------------------------------------------
#   Constants
# ---------------------------------------------------------------------
BACKBONE_ATOMS: Set[str] = {
    "N", "C", "O", "CA", "OXT",
    "H", "H1", "H2", "H3", "HN", "HA", "HA2", "HA3",
}
# When --exclude_backbone true, remove the full main-chain set:
BACKBONE_ALL: Set[str] = BACKBONE_ATOMS

AMINO_ACIDS: Set[str] = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL",

    # Non-standard amino acids (e.g., modified residues)
    "SEP", "TPO", "HIP", "PTR", "ASA", "CIR", "FOR", "MVA", "IIL", "AIB",
    "HTN", "CSO", "CSD", "CSX", "OCS", "KCX", "MLY", "LLP",
    "DLY", "HYP", "DPR", "CGA", "DGL", "PCA", "SAR", "NMC", "PFF", "NFA",
    "MSE", "OMT", "ASH", "HID", "HIE", "CYX"
}

DISULFIDE_CUTOFF = 2.5   # Å Sγ–Sγ
EXACT_EPS = 1e-3         # Å tolerance for exact match
WATER_NAMES = {"HOH", "WAT", "TIP3", "SOL"}

# ---------------------------------------------------------------------
#   Helpers
# ---------------------------------------------------------------------

def str2bool(v: str) -> bool:
    if isinstance(v, bool):
        return v
    return v.lower() in {"true", "1", "yes", "y"}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Extract Binding-Pocket (Active Site) structure around one or more substrate residues from PDB or residue IDs.")

    p.add_argument("-i", "--input",   dest="complex_pdb",   required=True,
                   metavar="complex.pdb",
                   help="Protein–substrate complex PDB file")
    p.add_argument("-c", "--center", dest="substrate_pdb", required=True,
                   metavar="substrate.pdb | '123,124' | 'A:123,B:456'",
                   help=("Substrate spec: (1) PDB path containing the substrate residue(s), "
                         "or (2) comma/space-separated residue IDs, e.g., '123,124' or 'A:123,B:456'. "
                         "Insertion codes allowed as '123A' or 'A:123A'."))

    p.add_argument("-o", "--output",  dest="output_pdb",    required=False,
                   metavar="pocket.pdb", type=str, default='pocket.pdb',
                   help="Output PDB file for the extracted Binding-Pocket (Active Site)")
    p.add_argument("-r", "--radius", type=float, default=2.6,
                   help="Residue cut-off in Å from any substrate atom (default: 2.6)")
    p.add_argument("--radius_het2het", type=float, default=2.6,
                   help="The distance (Å) from substrate hetero-element atoms to protein hetero-element atoms used for additional residue inclusion. Additional Residues are included when `--radius_het2het` is larger than `--radius`. (default: 2.6)")
    p.add_argument("--include_H2O", type=str2bool, default=True,
                   help="Include water molecules (default: true)")
    p.add_argument("--exclude_backbone", type=str2bool, default=True,
                   help=("Delete all main-chain atoms from non-substrate residues. "
                         " For PRO, the N, CA, HA, H/H1-3* atoms are retained. (default: true)"))
    p.add_argument("--add_linkH", type=str2bool, default=True,
                   help=("Append link hydrogens for severed bonds after a TER line. "
                         "HL atom name, LKH residue name. Distance: C–H 1.09 Å (carbon-only). (default: true)"))
    p.add_argument("-v", "--verbose", action="store_true",
                   help="Enable verbose logging (INFO level)")
    return p.parse_args()


def load_structure(path: str, name: str) -> PDB.Structure.Structure:
    parser = PDB.PDBParser(QUIET=True)
    return parser.get_structure(name, path)


# ---------------------------------------------------------------------
#   Substrate matching
# ---------------------------------------------------------------------

def is_exact_match(lig_atoms: Dict[str, PDB.Vector.Vector],
                   cand: PDB.Residue.Residue) -> bool:
    for name, vec in lig_atoms.items():
        if name not in cand:
            return False
        if (vec - cand[name].get_vector()).norm() > EXACT_EPS:
            return False
    return True


def find_substrate_residues(complex_struct, substrate_struct) -> List[PDB.Residue.Residue]:
    substrate_res_list = list(substrate_struct.get_residues())
    matched: List[PDB.Residue.Residue] = []
    for lig in substrate_res_list:
        lig_name = lig.get_resname()
        lig_atoms = {a.get_name(): a.get_vector() for a in lig}
        candidates = [r for r in complex_struct.get_residues()
                      if r.get_resname() == lig_name and len(r) == len(lig_atoms)]
        for cand in candidates:
            if is_exact_match(lig_atoms, cand):
                matched.append(cand)
                break
        else:
            # include chain ID and insertion code for easier debugging
            chain_id = lig.get_full_id()[2] if len(lig.get_full_id()) > 2 else ""
            resseq = lig.id[1]
            icode = lig.id[2] if len(lig.id) > 2 else " "
            icode_str = "" if icode == " " else icode
            raise ValueError(
                f"Exact match not found for substrate residue {lig_name} chain {chain_id} {resseq}{icode_str}")
    return matched


# ---------- New: residue-ID based substrate selection ----------------

_RES_TOKEN_RE = re.compile(r"""
    ^\s*
    (?:(?P<chain>[^:\s,]+)\s*:\s*)?   # optional chain like A or A_long
    (?P<resseq>\d+)                   # residue sequence number
    (?P<icode>[A-Za-z]?)              # optional insertion code (single letter)
    \s*$
""", re.VERBOSE)

def _parse_res_tokens(spec: str) -> List[Tuple[str | None, int, str | None]]:
    """Parse a residue specification string into (chain, resseq, icode) tuples."""
    if not spec or not spec.strip():
        raise ValueError("Empty -c/--center specification.")
    tokens = [t.strip() for t in re.split(r"[,\s]+", spec) if t.strip()]
    parsed: List[Tuple[str | None, int, str | None]] = []
    for tok in tokens:
        m = _RES_TOKEN_RE.match(tok)
        if not m:
            raise ValueError(
                f"Invalid residue specifier '{tok}'. Use '123', '123A', 'A:123', or 'A:123A'."
            )
        chain = m.group("chain")
        resseq = int(m.group("resseq"))
        icode = m.group("icode") or None
        parsed.append((chain, resseq, icode))
    return parsed


def find_substrate_by_idspec(complex_struct, spec: str) -> List[PDB.Residue.Residue]:
    """
    Resolve a comma/space-separated residue list into residues within the complex.
    - Chain may be omitted (matches all chains).
    - Insertion code may be omitted (matches any insertion code for that resseq).
    """
    targets = _parse_res_tokens(spec)
    found: List[PDB.Residue.Residue] = []
    seen: Set[Tuple] = set()

    for chain_req, resseq_req, icode_req in targets:
        matches: List[PDB.Residue.Residue] = []
        for model in complex_struct:
            for chain in model:
                if chain_req is not None and chain.id != chain_req:
                    continue
                for res in chain.get_residues():
                    # res.id: (hetfield, resseq, icode)
                    _, resseq, icode = res.id
                    if resseq != resseq_req:
                        continue
                    if icode_req is not None and icode != icode_req:
                        continue
                    # If icode not specified, accept any icode for that number
                    fid = res.get_full_id()
                    if fid not in seen:
                        seen.add(fid)
                        matches.append(res)
        if not matches:
            chain_txt = f"{chain_req}:" if chain_req is not None else ""
            icode_txt = icode_req or ""
            raise ValueError(f"Residue '{chain_txt}{resseq_req}{icode_txt}' not found in complex.")
        found.extend(matches)

    return found


def resolve_substrate_residues(complex_struct, center_spec: str) -> List[PDB.Residue.Residue]:
    """
    Determine substrate residues from a PDB path or residue-ID list.
    """
    if os.path.exists(center_spec):
        substrate_struct = load_structure(center_spec, "substrate")
        return find_substrate_residues(complex_struct, substrate_struct)
    # Otherwise interpret as residue-ID list
    return find_substrate_by_idspec(complex_struct, center_spec)


# ---------------------------------------------------------------------
#   Residue selection around the substrate
# ---------------------------------------------------------------------

def select_residues(complex_struct, substrate_res_list: List[PDB.Residue.Residue],
                    r_as: float, r_het: float, include_h2o: bool) -> Set[Tuple]:
    substrate_atoms = [a for lig in substrate_res_list for a in lig]
    substrate_het = [a for a in substrate_atoms if a.element not in ("C", "H")]
    ns = NeighborSearch(list(complex_struct.get_atoms()))

    selected_ids: Set[Tuple] = {res.get_full_id() for res in substrate_res_list}

    def maybe_add(atom):
        res = atom.get_parent()
        if not include_h2o and res.get_resname() in WATER_NAMES:
            return
        fid = res.get_full_id()
        selected_ids.add(fid)

    for atom in substrate_atoms:
        for neigh in ns.search(atom.get_coord(), r_as):
            maybe_add(neigh)
    for atom in substrate_het:
        for neigh in ns.search(atom.get_coord(), r_het):
            if neigh.element in ("C", "H"):
                continue
            maybe_add(neigh)

    return selected_ids


# ---------------------------------------------------------------------
#   Disulfide augmentation
# ---------------------------------------------------------------------

def augment_disulfides(structure, selected_ids: Set[Tuple],
                       cutoff: float = DISULFIDE_CUTOFF):
    sg_atoms = [r["SG"] for r in structure.get_residues()
                if r.get_resname() in {"CYS", "CYX"} and "SG" in r]

    if not sg_atoms:
        return

    ns = NeighborSearch(sg_atoms)
    for at in sg_atoms:
        for other in ns.search(at.get_coord(), cutoff):
            if other is at:
                continue
            f1 = at.get_parent().get_full_id()
            f2 = other.get_parent().get_full_id()
            if f1 in selected_ids or f2 in selected_ids:
                selected_ids.update((f1, f2))


# ---------------------------------------------------------------------
#   Proline augmentation (N-side neighbor inclusion)
# ---------------------------------------------------------------------

def augment_proline_prev_neighbor(structure, selected_ids: Set[Tuple]):
    """
    Ensure that if a selected PRO is not at the N-terminus, the immediately
    preceding (N-side) amino-acid residue is also selected.
    """
    added = 0
    # Work on a snapshot since we may mutate selected_ids
    for fid in list(selected_ids):
        model_id, chain_id, res_id = fid[1], fid[2], fid[3]
        res: PDB.Residue.Residue = structure[model_id][chain_id].child_dict[res_id]
        if res.get_resname() != "PRO":
            continue
        chain = structure[model_id][chain_id]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        # Find the index of res within the chain
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue
        # Scan backward for the nearest previous amino-acid residue
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if rj.get_resname() in AMINO_ACIDS:
                prev_res = rj
                break
        if prev_res is None:
            continue  # PRO at N-terminus
        prev_fid = prev_res.get_full_id()
        if prev_fid not in selected_ids:
            selected_ids.add(prev_fid)
            added += 1
    if added:
        logging.info("[pdb2pocket] Added %d N-side neighbor residues for PRO.", added)


# ---------------------------------------------------------------------
#   Backbone trimming / skip-map generation
# ---------------------------------------------------------------------

def continuous_segments(sorted_ids: List[Tuple]):
    segs, cur, prev = [], [], None
    for fid in sorted_ids:
        idx = fid[3][1]
        if prev is None or idx == prev + 1:
            cur.append(fid)
        else:
            segs.append(cur)
            cur = [fid]
        prev = idx
    if cur:
        segs.append(cur)
    return segs


def mark_atoms_to_skip(structure, selected_ids: Set[Tuple], substrate_ids: Set[Tuple],
                       exclude_backbone: bool) -> Dict[Tuple, Set[str]]:
    """Return a mapping full-id → atoms to delete."""

    # start with the original truncation logic (except for substrate residues)
    chain_map: Dict[Tuple[str, str], List[Tuple]] = {}
    for fid in selected_ids:
        if fid in substrate_ids:
            continue  # never delete atoms from substrate residues
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if res.get_resname() in WATER_NAMES:
            continue
        chain_map.setdefault((fid[1], fid[2]), []).append(fid)

    skip: Dict[Tuple, Set[str]] = {}

    for (model, chain), fids in chain_map.items():
        fids.sort(key=lambda x: x[3][1])
        for seg in continuous_segments(fids):
            n_id, c_id = seg[0], seg[-1]
            single = len(seg) == 1

            def add(fid, names):
                skip.setdefault(fid, set()).update(names)

            n_res = structure[model][chain].child_dict[n_id[3]]
            c_res = structure[model][chain].child_dict[c_id[3]]

            # N-terminal cap deletion
            if n_res.get_resname() not in {"PRO", "HYP"}:
                add(n_id, {"N", "H", "H1", "H2", "H3", "HN"})
            # C-terminal cap deletion
            add(c_id, {"C", "O", "OXT"})

            # Isolated stretch – remove CA/HA* (except PRO/HYP)
            if single and n_res.get_resname() not in {"PRO", "HYP"}:
                add(n_id, {"CA", "HA", "HA2", "HA3"})

    # ---------------------------------------------------------------------
    #   Optional: remove *all* backbone atoms from every non-substrate residue
    #             PRO/HYP keep N, CA, and HA* to preserve the ring.
    # ---------------------------------------------------------------------
    if exclude_backbone:
        for fid in selected_ids:
            if fid in substrate_ids:
                continue
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if res.get_resname() in WATER_NAMES:
                continue
            if res.get_resname() in AMINO_ACIDS:
                if res.get_resname() in {"PRO", "HYP"}:
                    to_remove = BACKBONE_ALL - {"N", "CA", "HA", "H", "H1", "H2", "H3"}
                else:
                    to_remove = BACKBONE_ALL
                skip.setdefault(fid, set()).update(to_remove)

        # -------------------------------------------------------------
        # PRO adjacency preservation (backbone-capping side):
        # If a selected PRO has its N-side neighbor also selected,
        # retain that neighbor's carbonyl C and O/OXT so the peptide
        # bond to PRO–N is kept (no N-based link-H needed).
        # -------------------------------------------------------------
        for fid in selected_ids:
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            if res.get_resname() != "PRO":
                continue
            chain = structure[fid[1]][fid[2]]
            residues: List[PDB.Residue.Residue] = list(chain.get_residues())
            try:
                idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
            except StopIteration:
                continue
            # nearest previous amino-acid residue
            prev_res = None
            for j in range(idx - 1, -1, -1):
                rj = residues[j]
                if rj.get_resname() in AMINO_ACIDS:
                    prev_res = rj
                    break
            if prev_res is None:
                continue
            prev_fid = prev_res.get_full_id()
            if prev_fid in selected_ids:
                sk = skip.setdefault(prev_fid, set())
                # Ensure peptide carbonyl stays
                for nm in ("C", "O", "OXT"):
                    if nm in sk:
                        sk.remove(nm)

    # ---------------------------------------------------------------------
    #   PRO adjacency preservation (CA always on N-side neighbor)
    #   This must be independent of --exclude_backbone.
    # ---------------------------------------------------------------------
    for fid in selected_ids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        if res.get_resname() != "PRO":
            continue
        chain = structure[fid[1]][fid[2]]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue
        # nearest previous amino-acid residue
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if rj.get_resname() in AMINO_ACIDS:
                prev_res = rj
                break
        if prev_res is None:
            continue
        prev_fid = prev_res.get_full_id()
        if prev_fid in selected_ids:
            sk = skip.setdefault(prev_fid, set())
            # Always keep CA for the N-side neighbor of PRO
            if "CA" in sk:
                sk.remove("CA")

    return skip


def _atom_present_in_output(res: PDB.Residue.Residue, name: str, skip_set: Set[str]) -> bool:
    """Return True if atom exists in original residue AND is not marked for deletion."""
    return (name in res) and (name not in skip_set)

def _atom_removed_by_truncation(res: PDB.Residue.Residue, name: str, skip_set: Set[str]) -> bool:
    """Return True if atom exists in original residue AND is marked for deletion."""
    return (name in res) and (name in skip_set)

def compute_linkH_atoms(structure,
                        selected_ids: Set[Tuple],
                        skip_map: Dict[Tuple, Set[str]]) -> List[Tuple[float, float, float]]:
    """
    Identify severed bonds created by truncation and compute link-H coordinates.

    Rules (simple, limited cases as requested):
      - Normal residues: CB→CA, CA→N, CA→C
      - PRO/HYP:         CA→C   (carbon-only link-H)
    Parent atom **must be Carbon**; H is placed along (parent → removed_partner)
    at **1.09 Å**.
    """
    link_coords: List[Tuple[float, float, float]] = []

    for fid in selected_ids:
        model_id, chain_id, res_id = fid[1], fid[2], fid[3]
        res: PDB.Residue.Residue = structure[model_id][chain_id].child_dict[res_id]
        if res.get_resname() in WATER_NAMES:
            continue
        skip_set = skip_map.get(fid, set())
        resname = res.get_resname()

        def _add_if_cut(parent_name: str, partner_name: str):
            if not _atom_present_in_output(res, parent_name, skip_set):
                return
            if not _atom_removed_by_truncation(res, partner_name, skip_set):
                return
            parent = res[parent_name]
            partner = res[partner_name]
            parent_elem = (parent.element or parent.get_name()[0]).upper()
            # Restrict to carbon-only link-H placement
            if parent_elem != "C":
                return
            v = np.array(partner.get_coord(), dtype=float) - np.array(parent.get_coord(), dtype=float)
            norm = np.linalg.norm(v)
            if not np.isfinite(norm) or norm < 1e-6:
                return
            v /= norm
            dist = 1.09  # C–H
            h = np.array(parent.get_coord(), dtype=float) + v * dist
            link_coords.append((float(h[0]), float(h[1]), float(h[2])))

        if resname in {"PRO", "HYP"}:
            # For PRO/HYP, only carbon-based placement remains
            _add_if_cut("CA", "C")
        else:
            # Normal residues
            _add_if_cut("CB", "CA")  # side-chain tether when backbone removed
            _add_if_cut("CA", "N")   # N-terminus cap removal
            _add_if_cut("CA", "C")   # C-terminus cap removal

    return link_coords

def _max_serial_from_pdb_text(pdb_text: str) -> int:
    max_serial = 0
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            try:
                serial = int(line[6:11])
                if serial > max_serial:
                    max_serial = serial
            except Exception:
                continue
    return max_serial

def _format_linkH_block(link_coords: List[Tuple[float, float, float]],
                        start_serial: int,
                        chain_id: str = "L") -> str:
    """
    Format a contiguous HETATM block for link-H atoms.
    - Atom name: HL
    - Residue name: LKH
    - Chain: chain_id (default 'L')
    - Residue numbers: 1..N (one pseudo-residue per H, simple & robust)
    """
    lines: List[str] = []
    serial = start_serial
    resseq = 1
    for (x, y, z) in link_coords:
        serial += 1
        # PDB HETATM formatting (simple, widely compatible)
        # Columns: Record(1-6) Serial(7-11) ' ' Name(13-16) ' ' ResName(18-20) ' ' Chain(22) ResSeq(23-26)
        #          x(31-38) y(39-46) z(47-54) Occ(55-60) B(61-66) Element(77-78)
        line = (
            f"HETATM{serial:5d} "
            f"{'HL':>4s} "
            f"{'LKH':>3s} "
            f"{chain_id}"
            f"{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
            f"{1.00:6.2f}{0.00:6.2f}"
            f"          {'H':>2s}"
        )
        lines.append(line)
        resseq += 1
    return ("\n".join(lines) + ("\n" if lines else ""))


# ---------------------------------------------------------------------
#   PDB writer helper
# ---------------------------------------------------------------------
class AS_Select(PDB.Select):
    def __init__(self, selected_ids: Set[Tuple], skip_map: Dict[Tuple, Set[str]]):
        self.ids = selected_ids
        self.skip = skip_map

    def accept_residue(self, residue):
        return residue.get_full_id() in self.ids

    def accept_atom(self, atom):
        fid = atom.get_parent().get_full_id()
        return atom.get_name() not in self.skip.get(fid, set())


# ---------------------------------------------------------------------
#   Main driver
# ---------------------------------------------------------------------

def pdb2pocket():
    args = parse_args()

    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(levelname)s: %(message)s"
    )

    complex_struct = load_structure(args.complex_pdb, "complex")

    # Resolve substrate residues from PDB path or residue-ID list
    substrate_residues = resolve_substrate_residues(complex_struct, args.substrate_pdb)
    substrate_ids = {r.get_full_id() for r in substrate_residues}
    logging.info("[pdb2pocket] Substrate residues matched: resseq %s",
                 [r.id[1] for r in substrate_residues])

    selected_ids = select_residues(complex_struct, substrate_residues,
                                   args.radius, args.radius_het2het,
                                   args.include_H2O)

    augment_disulfides(complex_struct, selected_ids)

    # Ensure PRO's N-side neighbor is included (if any)
    augment_proline_prev_neighbor(complex_struct, selected_ids)

    # count raw atoms
    raw = sum(len(complex_struct[f[1]][f[2]].child_dict[f[3]]) for f in selected_ids)
    logging.info("[pdb2pocket] Raw atoms: %d", raw)

    skip_map = mark_atoms_to_skip(complex_struct, selected_ids, substrate_ids,
                                  args.exclude_backbone)

    kept_atoms = sum(
        1 for fid in selected_ids
        for a in complex_struct[fid[1]][fid[2]].child_dict[fid[3]]
        if a.get_name() not in skip_map.get(fid, set())
    )
    logging.info("[pdb2pocket] Atoms after truncation: %d", kept_atoms)

    # -------------------------------------------------------------
    # Save structure (and optionally append link-H block)
    # -------------------------------------------------------------
    io = PDB.PDBIO()
    io.set_structure(complex_struct)

    # Save to an in-memory buffer first so we can inject TER + link-H + END cleanly.
    buf = _io.StringIO()
    io.save(buf, AS_Select(selected_ids, skip_map))
    main_pdb_text = buf.getvalue()

    if args.add_linkH:
        # Compute link-H coordinates from cut bonds
        link_coords = compute_linkH_atoms(complex_struct, selected_ids, skip_map)
        logging.info("[pdb2pocket] Link-H to add: %d", len(link_coords))

        # Strip any trailing END lines and extra whitespace
        lines = [ln for ln in main_pdb_text.splitlines() if ln.strip() != "END"]
        if lines and lines[-1].strip() == "TER":
            # avoid double TER if Biopython happened to add one (rare)
            pass
        main_no_end = "\n".join(lines)
        if not main_no_end.endswith("\n"):
            main_no_end += "\n"

        final_parts = [main_no_end]
        if link_coords:
            final_parts.append("TER\n")
            start_serial = _max_serial_from_pdb_text(main_no_end)
            final_parts.append(_format_linkH_block(link_coords, start_serial))
        final_parts.append("END\n")

        with open(args.output_pdb, "w") as fh:
            fh.write("".join(final_parts))
        logging.info("[pdb2pocket] Binding-Pocket (Active Site) + link-H saved to %s", args.output_pdb)
    else:
        # No link-H: write exactly what Biopython produced
        with open(args.output_pdb, "w") as fh:
            fh.write(main_pdb_text)
        logging.info("[pdb2pocket] Binding-Pocket (Active Site) saved to %s", args.output_pdb)


if __name__ == "__main__":
    pdb2pocket()
