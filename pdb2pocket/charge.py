"""Active-site model charge engine (structure -> charge summary).

It depends only on the canonical residue tables (``residue_data``), the
structure-identity helpers (``structure_formats``) and the console writer
(``output``). Verbosity-gated logging of a summary (``log_charge_summary``)
lives in ``utils``.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Set, Tuple

import click

from pdb2pocket.output import echo
from pdb2pocket.residue_data import (
    AMINO_ACIDS,
    CAP_RESNAMES,
    C_TERMINAL_RESNAMES,
    ION,
    N_TERMINAL_RESNAMES,
    ResidueKey,
    TERMINAL_RESNAME_BASE,
    WATER_RES,
)
from pdb2pocket.selection import LARGE_METAL_CUTOFFS, METAL_COORD_CUTOFF
from pdb2pocket.structure_formats import residue_auth_identity

_NOT_METAL_ELEMENTS = frozenset({
    "", "X", "H", "D", "HE", "B", "C", "N", "O", "F", "NE", "SI", "P", "S", "CL", "AR",
    "AS", "SE", "BR", "KR", "TE", "I", "XE", "AT", "RN",
})


def _format_echo_message(msg: str, *args: Any) -> str:
    if not args:
        return str(msg)
    try:
        return str(msg) % args
    except Exception:
        tail = " ".join(str(x) for x in args)
        return f"{msg} {tail}".strip()


def _echo_warning(msg: str, *args: Any) -> None:
    echo(f"WARNING: {_format_echo_message(msg, *args)}", err=True)


def _fmt_res_id(res) -> str:
    """
    Return a compact residue tag like 'A:123A SER' or '123 SER'.
    """
    chain, resseq, icode_txt, resname = residue_auth_identity(res)
    chain_txt = f"{chain}:" if chain else ""
    return f"{chain_txt}{resseq}{icode_txt} {resname}"


def _fmt_fid(structure, fid: Tuple) -> str:
    """
    Format a full-id into a human-friendly residue tag.
    """
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _fmt_res_id(res)


def _residue_key_from_res(res) -> ResidueKey:
    """
    Build a cross-structure residue key from a residue.
    """
    chain_id, resseq, icode, resname = residue_auth_identity(res)
    hetflag = str(res.id[0])
    # Residues that share these IDs (and differ only by segid, or repeat a number)
    # are told apart by their order, so inputs with and without segids match.
    return (chain_id, hetflag, str(resseq), icode, resname, int(res.xtra.get("p2r_auth_copy", 0)))


def _residue_key_from_fid(structure, fid: Tuple) -> ResidueKey:
    """
    Build a cross-structure residue key from a full-id.
    """
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _residue_key_from_res(res)


def _auth_resseq(res):
    """The input residue number (an int when it is one)."""
    resseq = residue_auth_identity(res)[1]
    try:
        return int(resseq)
    except ValueError:
        return resseq


def _residue_name(res) -> str:
    name = residue_auth_identity(res)[3].upper()
    return TERMINAL_RESNAME_BASE.get(name, name)


def _has_n_terminal_hydrogens(resname: str, atom_names: Set[str]) -> bool:
    """NH3+ has H1-H3 (CHARMM: HT1-HT3; OpenMM and PDBFixer: H, H2, H3); the PRO/HYP/DPR
    ring NH2+ has two of them (Amber: H2, H3; CHARMM: HN1, HN2)."""
    count = max(len(names & atom_names) for names in (
        {"H1", "H2", "H3"}, {"HT1", "HT2", "HT3"}, {"H", "H2", "H3"}))
    if resname in {"PRO", "HYP", "DPR"}:
        return max(count, len({"HN1", "HN2"} & atom_names)) >= 2
    return count == 3


def _is_metal_bound_thiolate(structure, fid: Tuple) -> bool:
    """A residue written with hydrogens but no HG whose SG coordinates a metal (ion, heme, cluster)."""
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    hydrogens = {a.get_name() for a in res if str(a.element or "").strip().upper() in {"H", "D"}}
    if "SG" not in res or not hydrogens or any(name.lstrip("0123456789").startswith(("HG", "DG")) for name in hydrogens):
        return False
    sg = res["SG"]
    for atom in structure[fid[1]].get_atoms():
        element = str(atom.element or "").strip().upper()
        if element not in _NOT_METAL_ELEMENTS and atom - sg <= LARGE_METAL_CUTOFFS.get(element, METAL_COORD_CUTOFF):
            return True
    return False


# ---- helper for parsing --ligand-charge (number or 'RES:Q' mapping) ----
def _parse_ligand_charge_option(ligand_charge: float | str | Dict[str, float] | None
                                ) -> Tuple[Optional[float], Optional[Dict[str, float]]]:
    """
    Returns
    -------
    (total_charge, mapping)
      total_charge : float | None
      mapping      : dict[RESNAME -> float] | None
    """
    if ligand_charge is None:
        return None, None
    if isinstance(ligand_charge, (int, float)):
        return float(ligand_charge), None
    if isinstance(ligand_charge, dict):
        mapping = {str(k).upper(): float(v) for k, v in ligand_charge.items()}
        return None, mapping
    if isinstance(ligand_charge, str):
        s = ligand_charge.strip()
        if not s:
            return None, None
        # try numeric
        try:
            return float(s), None
        except ValueError:
            pass
        # mapping: tokens "RES:Q"
        tokens = [t for t in re.split(r"[,\s]+", s) if t]
        mapping: Dict[str, float] = {}
        for tok in tokens:
            if ":" not in tok:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}'. "
                    "Use 'RES:Q' (e.g., GPP:-3) or a bare number (e.g., -3).",
                    param_hint="-l / --ligand-charge",
                )
            res, qtxt = tok.split(":", 1)
            resname = res.strip().upper()
            if not resname:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': empty residue name.",
                    param_hint="-l / --ligand-charge",
                )
            try:
                qval = float(qtxt.strip())
            except ValueError:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': "
                    f"'{qtxt}' is not a number.",
                    param_hint="-l / --ligand-charge",
                )
            mapping[resname] = qval
        if not mapping:
            raise ValueError("Empty --ligand-charge mapping.")
        return None, mapping
    raise TypeError(f"Unsupported type for ligand_charge: {type(ligand_charge)!r}")


def _sorted_fids_by_file_order(structure, fids) -> List[Tuple]:
    """
    Sort full-ids by file order using a residue index map.
    """
    order: Dict[Tuple, int] = {}
    idx = 0
    for model in structure:
        for chain in model:
            for res in chain.get_residues():
                order[res.get_full_id()] = idx
                idx += 1
    return sorted(set(fids), key=lambda fid: order.get(fid, 10**12))


def infer_present_terminal_cap_ids(
    structure,
    selected_ids: Set[Tuple],
) -> Tuple[Set[Tuple], Set[Tuple]]:
    """Return selected residues whose explicit atoms encode ionized termini.

    This helper is for full/model structures that were not produced by the
    extraction truncation logic.  It deliberately infers only from explicit
    OXT or N-terminal H atoms; it does not guess terminal protonation from
    chain position alone.
    """

    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    for fid in selected_ids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        rn = _residue_name(res)
        if rn not in AMINO_ACIDS:
            continue
        atom_names = {atom.get_name().strip().upper() for atom in res}
        if atom_names & {"OXT", "OT2"}:  # OT2: CHARMM
            keep_ccap_ids.add(fid)
        if _has_n_terminal_hydrogens(rn, atom_names):
            keep_ncap_ids.add(fid)
    return keep_ncap_ids, keep_ccap_ids


def compute_charge_summary(structure,
                           selected_ids: Set[Tuple],
                           substrate_ids: Set[Tuple],
                           ligand_charge: float | str | Dict[str, float] | None = None,
                           keep_ncap_ids: Set[Tuple] | None = None,
                           keep_ccap_ids: Set[Tuple] | None = None,
                           *,
                           neutral_ids: Set[Tuple] | None = None,
                           amino_acids: Mapping[str, int] = AMINO_ACIDS) -> Dict[str, Any]:
    """
    Compute model charge summary.

    Args
    ----
    structure : Bio.PDB.Structure.Structure
        The (first) structure to evaluate.
    selected_ids : set[tuple]
        Residues included in the model.
    substrate_ids : set[tuple]
        Residues designated as substrate.
    neutral_ids : set[tuple] | None
        Amino-acid residues counted as neutral (main-chain fragments without side chain).
    ligand_charge : float | str | dict[str,float] | None
        - float: total charge to assign across **unknown residues** (preferring unknown substrate).
        - str  : numeric string (total) or mapping like 'GPP:-3,SAM:1' (per‑resname).
        - dict : mapping {RESNAME: charge}. In mapping mode, other unknown residues remain 0.

    Returns
    -------
    dict with keys:
      - total_charge : float
      - protein_charge : float
      - ligand_total_charge : float
      - ion_total_charge : float
      - ion_charges : list[(str tag, float)]
      - unknown_residue_charges : dict[str -> float]  # for concise per‑resname log
    """
    keep_ncap_ids = keep_ncap_ids or set()
    keep_ccap_ids = keep_ccap_ids or set()
    neutral_ids = neutral_ids or set()
    terminal_corrections: List[Tuple[str, Any, int]] = []

    per_map: Dict[Tuple, float] = {}  # full-id -> charge
    aa_charge = 0.0
    total = 0.0

    fids_in_order = _sorted_fids_by_file_order(structure, selected_ids)

    # First pass: dictionary/ion/water charges; collect unknowns and ions
    unknown_fids: List[Tuple] = []
    unknown_substrate_fids: List[Tuple] = []
    ion_entries: List[Tuple[str, float]] = []
    selected_ion_charges: Dict[str, float] = {}

    for fid in fids_in_order:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        rn = _residue_name(res)
        if rn in WATER_RES:
            q = 0.0
        elif rn in amino_acids:
            # A main-chain fragment without its side chain (--selection rule) is neutral
            # apart from a kept terminal group.
            q = 0.0 if fid in neutral_ids else float(amino_acids[rn])
            if rn in {"NTER", "CTER"}:
                # The generic names carry only the terminal charge: count it while the
                # terminal group is in the model.
                kept = fid in (keep_ncap_ids if rn == "NTER" else keep_ccap_ids)
                q = float(amino_acids[rn]) if kept else 0.0
            elif (rn in {"HIS", "HID", "HIE", "DHI"} and q == 0 and fid not in neutral_ids
                    and {"HD1", "HE2"} <= {a.get_name() for a in res}):
                _echo_warning(
                    "[extract] %s has HD1 and HE2; counted 0 by its name (%s counts +1).",
                    _fmt_fid(structure, fid),
                    "--modified-residue 'DHI:1'" if rn == "DHI" else "HIP")
            elif rn == "CYS" and q == 0 and fid not in neutral_ids and _is_metal_bound_thiolate(structure, fid):
                _echo_warning(
                    "[extract] %s has no HG and binds a metal; counted 0 by its name (CYM counts -1).",
                    _fmt_fid(structure, fid))
            # Terminal-cap charge: a residue at a true chain terminus whose
            # terminal cap is KEPT (keep_ncap_ids / keep_ccap_ids from the
            # truncation logic) carries an ionized-terminus formal charge that
            # the internal amino_acids value omits. Mirror the cap atoms the
            # truncation preserves (N-cap N/H*; C-cap C/O/OXT):
            #   C-terminus carboxylate (COO-, has OXT or OT2) -> -1
            #   N-terminus ammonium    (NH3+, has H1-H3, HT1-HT3 or H, H2, H3;
            #                           PRO/HYP/DPR NH2+, two) -> +1
            # TER-break caps have neither OXT nor NH3+ Hs, so they stay neutral.
            # ACE, NME and NHE are neutral; the methyl H of ACE can be named H1-H3.
            if (keep_ccap_ids or keep_ncap_ids) and rn not in CAP_RESNAMES:
                atom_names = {a.get_name() for a in res}
                if fid in keep_ccap_ids and atom_names & {"OXT", "OT2"} \
                        and rn not in C_TERMINAL_RESNAMES:
                    q -= 1.0
                    terminal_corrections.append(
                        (residue_auth_identity(res)[3], _auth_resseq(res), -1)
                    )
                if fid in keep_ncap_ids and _has_n_terminal_hydrogens(rn, atom_names) \
                        and rn not in N_TERMINAL_RESNAMES:
                    q += 1.0
                    terminal_corrections.append(
                        (residue_auth_identity(res)[3], _auth_resseq(res), 1)
                    )
            aa_charge += q
        elif rn in ION:
            q = float(ION[rn])
            ion_entries.append((_fmt_fid(structure, fid), q))
            selected_ion_charges[rn] = q
        else:
            q = 0.0
            unknown_fids.append(fid)
            if fid in substrate_ids:
                unknown_substrate_fids.append(fid)
        per_map[fid] = q
        total += q

    # Apply --ligand-charge if provided
    total_spec, mapping_spec = _parse_ligand_charge_option(ligand_charge)
    charged_fids: Set[Tuple] = set()  # residues whose charge -l sets

    if total_spec is not None:
        # Distribute total across unknown substrate if present, else across all unknowns
        targets = unknown_substrate_fids if unknown_substrate_fids else unknown_fids
        if targets:
            per_res_val = float(total_spec) / float(len(targets))
            for fid in targets:
                per_map[fid] = per_res_val
            charged_fids.update(targets)
            # recompute totals
            total = sum(per_map.values())
        else:
            _echo_warning(
                "[extract] --ligand-charge %s was provided but no unknown "
                "(non-dictionary) residues were found to apply it to; the value "
                "is ignored — check the substrate/ligand resname.", total_spec)
    elif mapping_spec is not None:
        # Per‑resname mapping. Unspecified unknown residues remain 0.
        matched_resnames: Set[str] = set()
        for fid in unknown_fids:
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            rn = _residue_name(res)
            if rn in mapping_spec:
                per_map[fid] = float(mapping_spec[rn])
                charged_fids.add(fid)
                matched_resnames.add(rn)
        # The Colab charge editor shows locked, authoritative ion charges in
        # the generated -l mapping so the complete charge choice is visible.
        # An exact table value is therefore an acknowledged no-op, not an
        # unmatched ligand warning.  Conflicting ion values remain unmatched
        # and are reported below; the internal ion table still wins.
        matched_resnames.update(
            rn
            for rn, q in selected_ion_charges.items()
            if rn in mapping_spec and abs(float(mapping_spec[rn]) - q) <= 1e-9
        )
        unmatched_resnames = sorted(set(mapping_spec) - matched_resnames)
        if unmatched_resnames:
            _echo_warning(
                "[extract] --ligand-charge mapping entr%s %s matched no "
                "unknown (non-dictionary) selected residue%s and %s ignored. "
                "Standard/modified amino acids, ions, and water use the "
                "internal charge tables; otherwise check the input and "
                "residue selector.",
                "y" if len(unmatched_resnames) == 1 else "ies",
                ", ".join(unmatched_resnames),
                "" if len(unmatched_resnames) == 1 else "s",
                "was" if len(unmatched_resnames) == 1 else "were",
            )
        # recompute totals
        total = sum(per_map.values())

    unset_names = dict.fromkeys(
        _residue_name(structure[fid[1]][fid[2]].child_dict[fid[3]])
        for fid in unknown_fids if fid not in charged_fids)
    if unset_names:
        _echo_warning("[extract] %s: charge not set with -l; counted 0.", ", ".join(unset_names))

    # Net ligand and ion charges
    ligand_total = sum(per_map[fid] for fid in unknown_fids)
    ion_total = sum(q for _, q in ion_entries)

    # Build per‑resname mapping for unknown residues (after applying any overrides);
    # residues of one name with different charges are listed one by one.
    fids_by_name: Dict[str, List[Tuple]] = {}
    for fid in unknown_fids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        fids_by_name.setdefault(_residue_name(res), []).append(fid)
    unknown_residue_charges: Dict[str, float] = {}
    for rn, fids in fids_by_name.items():
        if len({per_map[fid] for fid in fids}) == 1:
            unknown_residue_charges[rn] = float(per_map[fids[0]])
        else:
            for fid in fids:
                unknown_residue_charges[_fmt_fid(structure, fid)] = float(per_map[fid])

    return {
        "total_charge": float(total),
        "protein_charge": float(aa_charge),
        "ligand_total_charge": float(ligand_total),
        "ion_total_charge": float(ion_total),
        "ion_charges": [(tag, float(q)) for tag, q in ion_entries],
        "unknown_residue_charges": unknown_residue_charges,
        "terminal_corrections": terminal_corrections,
    }
