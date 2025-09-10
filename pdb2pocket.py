"""
pdb2pocket.py — Automated Binding‑Pocket extractor for protein–substrate complexes
=================================================================================

Extracts an ML/QM pocket (active site) around specified substrate residue(s),
applies backbone/side‑chain truncation with biochemical safeguards, and
(optionally) adds link hydrogens for severed bonds. Designed for QM/MM and ML/MM.

Core logic
--------------------
• **Residue inclusion**
  - Any residue with *any atom* within **--radius** Å of a substrate atom is included.
  - **--radius_het2het** adds residues based on **substrate–protein hetero‑atom**
    proximity (**non‑C/H** on both sides); this is **independent** of --radius.
  - Waters are included by default; use `--include_H2O false` to drop them.
  - **Only when `--exclude_backbone false`:** If a selected residue has **any
    backbone atom** (N, H*, CA, HA*, C, O, OXT) within `--radius` or `--radius_het2het`
    of a substrate atom, its **immediate N‑side and C‑side amino‑acid neighbors** are also
    included in the selection **only if peptide‑bond adjacent (C–N ≤ 1.9 Å)**. At true
    **polypeptide termini** (no adjacent neighbor), the terminal **N/H1/H2/H3** (N‑end)
    or **C/O/OXT** (C‑end) is **retained** (no cap deletion).

• **Truncation & special cases**
  - **Isolated residues** → trim to *pure side‑chain*. Backbone atoms
    {N, CA, C, O, OXT, H/H1‑3, HN, HA/HA2/HA3} are removed.
    **Exception:** **PRO/HYP** keep N, CA, HA, H* to preserve the ring.
  - **Continuous peptide stretches** keep their internal backbone; only terminal
    caps are removed (N‑cap: N/H*, C‑cap: C/O/OXT).  
    When `--exclude_backbone true`, main chains are removed for all non‑substrate
    residues **except** the PRO/HYP retention and the PRO‑adjacency preservation below.
  - **Cys–Cys disulfides:** partner CYS within **≤ 2.5 Å (SG–SG)** is auto‑included.
  - **PRO adjacency:** if a selected **PRO** is not N‑terminal, include its
    **immediately preceding amino‑acid** (non‑amino records are skipped).  
    For that neighbor, **CA is always kept** (independent of `--exclude_backbone`);
    and when backbone exclusion is on, **C** and **O/OXT** are also kept so the
    peptide bond to PRO–N remains intact.

• **Link‑H for cut bonds** (`--add_linkH`)
  - Carbon‑only placement along the cut‑bond direction at **1.09 Å** (C–H).
  - Appended **only if present**, preceded by a **TER**, as a contiguous block of
    `HETATM` records with atom name **HL** and residue name **LKH**.

CLI
---
Usage:
    pdb2pocket -i complex.pdb -c substrate.pdb [-o pocket.pdb] \
               [-r 2.6] [--radius_het2het 2.6] \
               [--include_H2O true|false] [--exclude_backbone true|false] \
               [--add_linkH true|false] [-v]

    # -c also accepts residue‑ID lists (insertion codes allowed)
    pdb2pocket -i complex.pdb -c '123,124'
    pdb2pocket -i complex.pdb -c 'A:123,B:456'
    # e.g., '123A' or 'A:123A' for insertion codes

Examples:
    pdb2pocket -i complex.pdb -c substrate.pdb -o pocket.pdb -r 6.0 \
               --radius_het2het 6.0 --include_H2O true \
               --exclude_backbone true --add_linkH true

Arguments
---------
-i / --input   complex_pdb
    Protein–substrate **complex** PDB (all atoms).

-c / --center  substrate_spec
    Either (1) a **PDB path** containing exactly the substrate residue(s),
    or (2) a comma/space‑separated list of residue IDs: `'123,124'` or
    `'A:123,B:456'` (insertion codes: `'123A'` / `'A:123A'`).  
    Note: PDB path mode matches residues by **exact atom coordinates (±1e‑3 Å)** to the
          complex; use a file cut from the same complex. For robustness, residue‑ID
          mode is recommended.

-o / --output  output_pdb
    Output PDB path (default: `pocket.pdb`).

Options
-------
-r / --radius
    Cutoff (Å) from any substrate atom for residue inclusion. Default: **2.6**.

--radius_het2het
    Cutoff (Å) for **substrate–protein hetero‑atom** proximity (**non‑C/H**);
    applied **independently** of --radius. Default: **2.6**.

--include_H2O
    Include crystallographic/explicit waters. Default: **true**.

--exclude_backbone
    Remove all main‑chain atoms (N, H*, CA, HA*, C, O) from every non‑substrate
    amino‑acid. **PRO/HYP** keep N, CA, HA, H*. Default: **true**.

--add_linkH
    Add carbon‑only link‑H at 1.09 Å for cut bonds; if any are added, insert a
    **TER** then a contiguous `HL`/`LKH` HETATM block. Default: **true**.

-v / --verbose
    INFO logging (default is WARNING).

Dependencies
------------
* Python ≥ 3.9
* Biopython ≥ 1.80
* NumPy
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
        description="Extract a binding pocket around substrate residues (from a PDB or residue IDs), with truncation and optional link‑H."
    )

    p.add_argument("-i", "--input",   dest="complex_pdb",   required=True,
                   metavar="complex.pdb",
                   help="Protein–substrate complex PDB (all atoms).")
    p.add_argument("-c", "--center", dest="substrate_pdb", required=True,
                   metavar="substrate.pdb | '123,124' | 'A:123,B:456'",
                   help=("Substrate spec: PDB path containing the substrate residues, "
                         "or a comma/space‑separated list like '123,124' or 'A:123,B:456'. "
                         "Insertion codes allowed as '123A' / 'A:123A'."))
    p.add_argument("-o", "--output",  dest="output_pdb",    required=False,
                   metavar="pocket.pdb", type=str, default='pocket.pdb',
                   help="Output PDB path (default: pocket.pdb).")
    p.add_argument("-r", "--radius", type=float, default=2.6,
                   help="Cutoff (Å) from any substrate atom for residue inclusion. (default: 2.6)")
    p.add_argument("--radius_het2het", type=float, default=2.6,
                   help="Cutoff (Å) for substrate–protein hetero‑atom proximity (non‑C/H); applied independently of --radius. (default: 2.6)")
    p.add_argument("--include_H2O", type=str2bool, default=True,
                   help="Include waters. (default: true)")
    p.add_argument("--exclude_backbone", type=str2bool, default=True,
                   help="Delete main‑chain atoms from non‑substrate residues; PRO/HYP keep N, CA, HA, H*. (default: true)")
    p.add_argument("--add_linkH", type=str2bool, default=True,
                   help="Add carbon‑only link‑H at 1.09 Å and append after a TER as HL/LKH HETATM records. (default: true)")
    p.add_argument("-v", "--verbose", action="store_true",
                   help="Enable INFO logging.")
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
#   Polypeptide adjacency (C–N) helper
# ---------------------------------------------------------------------

def are_peptide_adjacent(prev_res: PDB.Residue.Residue,
                         next_res: PDB.Residue.Residue,
                         max_cn_dist: float = 1.9) -> bool:
    """
    Return True if prev_res—next_res are peptide-bond adjacent based on C(prev)–N(next) distance.
    This guards against TER-crossing when chain IDs are blank (single chain bucket).
    """
    if prev_res.get_resname() not in AMINO_ACIDS or next_res.get_resname() not in AMINO_ACIDS:
        return False
    if ("C" not in prev_res) or ("N" not in next_res):
        return False
    try:
        d = (prev_res["C"].get_vector() - next_res["N"].get_vector()).norm()
    except Exception:
        return False
    return (d == d) and (d <= max_cn_dist)  # d==d to filter NaN


# ---------------------------------------------------------------------
#   Residue selection around the substrate
# ---------------------------------------------------------------------

def select_residues(complex_struct, substrate_res_list: List[PDB.Residue.Residue],
                    r_as: float, r_het: float, include_h2o: bool) -> Tuple[Set[Tuple], Set[Tuple]]:
    """
    Return:
      - selected_ids: Set of residue full-ids to output
      - backbone_contact_ids: Subset whose inclusion had **any backbone atom**
        (N, H*, CA, HA*, C, O, OXT) within r_as or r_het of a substrate atom.
        (Waters ignored)
    """
    substrate_atoms = [a for lig in substrate_res_list for a in lig]
    substrate_het = [a for a in substrate_atoms if a.element not in ("C", "H")]
    ns = NeighborSearch(list(complex_struct.get_atoms()))

    selected_ids: Set[Tuple] = {res.get_full_id() for res in substrate_res_list}
    backbone_contact_ids: Set[Tuple] = set()

    def maybe_add(atom, via_backbone: bool):
        res = atom.get_parent()
        if not include_h2o and res.get_resname() in WATER_NAMES:
            return
        fid = res.get_full_id()
        selected_ids.add(fid)
        if via_backbone and res.get_resname() in AMINO_ACIDS:
            backbone_contact_ids.add(fid)

    # standard radius: any atom within r_as
    for atom in substrate_atoms:
        for neigh in ns.search(atom.get_coord(), r_as):
            via_backbone_neigh = (neigh.get_name() in BACKBONE_ATOMS)
            maybe_add(neigh, via_backbone_neigh)

    # hetero-hetero radius: both sides non-C/H
    for atom in substrate_het:
        for neigh in ns.search(atom.get_coord(), r_het):
            if neigh.element in ("C", "H"):
                continue
            via_backbone_neigh = (neigh.get_name() in BACKBONE_ATOMS)
            maybe_add(neigh, via_backbone_neigh)

    return selected_ids, backbone_contact_ids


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
#   Proline augmentation (N-side neighbor inclusion; TER-aware)
# ---------------------------------------------------------------------

def augment_proline_prev_neighbor(structure, selected_ids: Set[Tuple]):
    """
    Ensure that if a selected PRO is not at the N-terminus, the immediately
    preceding (N-side) amino-acid residue is also selected.
    Uses peptide adjacency (C–N ≤ 1.9 Å) to avoid crossing TER boundaries.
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
        # First previous amino-acid in file order
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if rj.get_resname() in AMINO_ACIDS:
                prev_res = rj
                break
        if prev_res is None:
            continue  # PRO at file-beginning or no previous AA
        if not are_peptide_adjacent(prev_res, res):
            continue  # Not peptide-adjacent → treat as N-terminus
        prev_fid = prev_res.get_full_id()
        if prev_fid not in selected_ids:
            selected_ids.add(prev_fid)
            added += 1
    if added:
        logging.info("[pdb2pocket] Added %d N-side neighbor residues for PRO (TER-aware).", added)


# ---------------------------------------------------------------------
#   Backbone-contact neighbor augmentation (exclude_backbone == False; TER-aware)
# ---------------------------------------------------------------------

def augment_backbone_contact_neighbors(structure,
                                       selected_ids: Set[Tuple],
                                       backbone_contact_ids: Set[Tuple],
                                       substrate_ids: Set[Tuple]) -> Tuple[Set[Tuple], Set[Tuple]]:
    """
    For residues (non-substrate) that had any **backbone atom** within the selection
    radii, include their immediate N- and C-side amino-acid neighbors **only if
    peptide-bond adjacent**. If a side has no peptide-adjacent neighbor (true
    terminus; e.g., separated by TER), mark the residue to **keep** the respective
    terminal atoms (N/H* for N-terminus; C/O/OXT for C-terminus).

    Returns:
      keep_ncap_ids, keep_ccap_ids  (sets of fids whose terminal caps must be preserved)
    """
    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    added = 0
    termini_kept_n = 0
    termini_kept_c = 0

    for fid in list(backbone_contact_ids):
        if fid in substrate_ids:
            continue  # do not augment around substrate residues
        model_id, chain_id, res_id = fid[1], fid[2], fid[3]
        chain = structure[model_id][chain_id]
        residues: List[PDB.Residue.Residue] = list(chain.get_residues())
        try:
            idx = next(i for i, r in enumerate(residues) if r.get_full_id() == fid)
        except StopIteration:
            continue

        cur_res = residues[idx]

        # previous amino-acid (file order first AA) — require peptide adjacency
        prev_res = None
        for j in range(idx - 1, -1, -1):
            rj = residues[j]
            if rj.get_resname() in AMINO_ACIDS:
                prev_res = rj
                break
        if prev_res is not None and are_peptide_adjacent(prev_res, cur_res):
            prev_fid = prev_res.get_full_id()
            if prev_fid not in selected_ids:
                selected_ids.add(prev_fid)
                added += 1
        else:
            keep_ncap_ids.add(fid)
            termini_kept_n += 1

        # next amino-acid — require peptide adjacency
        next_res = None
        for j in range(idx + 1, len(residues)):
            rj = residues[j]
            if rj.get_resname() in AMINO_ACIDS:
                next_res = rj
                break
        if next_res is not None and are_peptide_adjacent(cur_res, next_res):
            next_fid = next_res.get_full_id()
            if next_fid not in selected_ids:
                selected_ids.add(next_fid)
                added += 1
        else:
            keep_ccap_ids.add(fid)
            termini_kept_c += 1

    if added or termini_kept_n or termini_kept_c:
        logging.info("[pdb2pocket] Backbone-contact context (TER-aware): added %d neighbors; kept N-cap on %d, C-cap on %d residues.",
                     added, termini_kept_n, termini_kept_c)
    return keep_ncap_ids, keep_ccap_ids


# ---------------------------------------------------------------------
#   Backbone trimming / skip-map generation
# ---------------------------------------------------------------------

def continuous_segments(sorted_ids: List[Tuple]):
    """(kept for compatibility; unused in TER-aware segmentation below)"""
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
                       exclude_backbone: bool,
                       keep_ncap_ids: Set[Tuple] | None = None,
                       keep_ccap_ids: Set[Tuple] | None = None) -> Dict[Tuple, Set[str]]:
    """Return a mapping full-id → atoms to delete."""
    keep_ncap_ids = keep_ncap_ids or set()
    keep_ccap_ids = keep_ccap_ids or set()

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

    # --- TER-aware segmentation: split by peptide adjacency in file order ---
    for (model, chain), fids in chain_map.items():
        chain_obj = structure[model][chain]
        residues_all: List[PDB.Residue.Residue] = list(chain_obj.get_residues())
        index_map: Dict[Tuple, int] = {r.get_full_id(): i for i, r in enumerate(residues_all)}

        # sort by file order
        fids.sort(key=lambda x: index_map.get(x, 10**9))

        # build segments by peptide-bond adjacency
        segs: List[List[Tuple]] = []
        cur_seg: List[Tuple] = []
        for k, fid in enumerate(fids):
            if not cur_seg:
                cur_seg = [fid]
                continue
            prev_fid = cur_seg[-1]
            prev_res = chain_obj.child_dict[prev_fid[3]]
            cur_res = chain_obj.child_dict[fid[3]]
            if are_peptide_adjacent(prev_res, cur_res):
                cur_seg.append(fid)
            else:
                segs.append(cur_seg)
                cur_seg = [fid]
        if cur_seg:
            segs.append(cur_seg)

        # apply cap deletions on these TER-aware segments
        for seg in segs:
            n_id, c_id = seg[0], seg[-1]
            single = len(seg) == 1

            def add(fid_local, names):
                skip.setdefault(fid_local, set()).update(names)

            n_res = chain_obj.child_dict[n_id[3]]
            c_res = chain_obj.child_dict[c_id[3]]

            # N-terminal cap deletion (skip if PRO/HYP or explicitly kept)
            if (n_res.get_resname() not in {"PRO", "HYP"}) and (n_id not in keep_ncap_ids):
                add(n_id, {"N", "H", "H1", "H2", "H3", "HN"})
            # C-terminal cap deletion (skip if explicitly kept)
            if c_id not in keep_ccap_ids:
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
            # nearest previous amino-acid residue in file order
            prev_res = None
            for j in range(idx - 1, -1, -1):
                rj = residues[j]
                if rj.get_resname() in AMINO_ACIDS:
                    prev_res = rj
                    break
            if prev_res is None:
                continue
            # require peptide adjacency for preservation rule
            if not are_peptide_adjacent(prev_res, res):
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
    #   Also require peptide adjacency to avoid TER crossing.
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
        if not are_peptide_adjacent(prev_res, res):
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

    selected_ids, backbone_contact_ids = select_residues(
        complex_struct, substrate_residues,
        args.radius, args.radius_het2het,
        args.include_H2O
    )

    augment_disulfides(complex_struct, selected_ids)

    # If exclude_backbone is False, provide backbone-contact context (TER-aware)
    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    if not args.exclude_backbone and backbone_contact_ids:
        kn, kc = augment_backbone_contact_neighbors(
            complex_struct, selected_ids, backbone_contact_ids, substrate_ids
        )
        keep_ncap_ids.update(kn)
        keep_ccap_ids.update(kc)

    # Ensure PRO's N-side neighbor is included (if any; TER-aware)
    augment_proline_prev_neighbor(complex_struct, selected_ids)

    # count raw atoms
    raw = sum(len(complex_struct[f[1]][f[2]].child_dict[f[3]]) for f in selected_ids)
    logging.info("[pdb2pocket] Raw atoms: %d", raw)

    skip_map = mark_atoms_to_skip(
        complex_struct, selected_ids, substrate_ids,
        args.exclude_backbone,
        keep_ncap_ids if not args.exclude_backbone else None,
        keep_ccap_ids if not args.exclude_backbone else None
    )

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
