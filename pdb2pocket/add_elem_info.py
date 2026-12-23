"""Element inference and PDB decimal-overflow helpers from ``pdb2reaction add-elem-info``.

Only the functions the structure bridge (``structure_formats``) uses are kept.
"""

from __future__ import annotations

import re
from typing import Optional

from pdb2pocket.residue_data import AMINO_ACIDS, ION, WATER_RES

# Element symbols (IUPAC, 1–118)
ELEMENTS: set[str] = {
    "H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar",
    "K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr",
    "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe",
    "Cs","Ba","La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Po","At","Rn","Fr","Ra",
    "Ac","Th","Pa","U","Np","Pu","Am","Cm","Bk","Cf","Es","Fm","Md","No","Lr","Rf","Db",
    "Sg","Bh","Hs","Mt","Ds","Rg","Cn","Fl","Lv","Ts","Og"
}

# Common residue classes
# SEC, PYL, CSO, CSX and LLP are amino acids whether or not the charge table lists them.
PROTEIN_RES = set(AMINO_ACIDS.keys()) | {"SEC", "PYL", "CSO", "CSX", "LLP"}
NUCLEIC_RES = {
    "DA","DT","DG","DC","DI",
    "A","U","G","C","I",
}


# Helper: normalize strings to element symbols
_re_letters = re.compile(r"[A-Za-z]+")

def _normalize_symbol(s: str) -> Optional[str]:
    """Remove non-letters; prefer a 2-letter match, then 1-letter, against known elements.
    Returns the correctly cased symbol if matched.
    Treat deuterium 'D' as hydrogen 'H' (PDB often uses D interchangeably with H).
    """
    if not s:
        return None
    m = _re_letters.findall(s)
    if not m:
        return None
    letters = "".join(m)
    if len(letters) >= 2:
        cand2 = (letters[:2][0].upper() + letters[:2][1].lower())
        if cand2 in ELEMENTS:
            return cand2
    cand1 = letters[0].upper()
    if cand1 in ELEMENTS:
        return cand1
    if letters[0].upper() == "D":
        return "H"
    return None

def _symbol_from_resname(resname: str) -> Optional[str]:
    """Extract an element symbol from an ion residue name (e.g., CA, FE2, Cl-, YB2)."""
    res = resname.strip()
    return _normalize_symbol(res)


def _symbol_from_aligned_atom_name(atom_name: str) -> Optional[str]:
    """Infer an element from the four-column PDB atom-name alignment."""
    if len(atom_name) < 4:
        return None
    raw = atom_name[:4]
    if raw[0].isspace():
        # LEaP writes GAFF chlorine and bromine (" CL1", " BR1") and heme iron (" FE ")
        # from column 14.
        if raw[1:3].upper() in {"CL", "BR"} or raw.strip().upper() == "FE":
            return raw[1:3].capitalize()
        return _normalize_symbol(raw.lstrip()[:1])
    if raw[0].isdigit():
        return _normalize_symbol(raw.lstrip("0123456789")[:1])
    name = raw.rstrip()
    # Four-character names start in column 13 whatever the element: CAA1 is C, not Ca,
    # and HG11 is H, not Hg; CL12 and BR12 stay halogens.  A left-aligned
    # three-character H name (HO1) is H too.
    if len(name) == 4 and not any(ch.isspace() for ch in name):
        if name[:2].upper() in {"CL", "BR"}:
            return name[:2].capitalize()
        if name[0].upper() in "CNOHSP":
            return name[0].upper()
    if len(name) == 3 and name[0] in "Hh" and not any(ch.isspace() for ch in name):
        return "H"
    return _normalize_symbol(raw[:2])


# Element inference (use residue to disambiguate)
def guess_element(atom_name: str, resname: str, _is_het: bool = False) -> Optional[str]:
    """
    Infer the element from atom name + residue name.
    Pass the raw four-character PDB atom-name field (columns 13-16): its column
    alignment tells `` NA `` (N) from ``NA  `` (Na).
    Priority:
      1) Ion residues: prefer the residue name (NH4 / H3O+ handled per-atom as H/N/O)
      2) Polymers (protein/nucleic acid) and water: follow convention (H/C/N/O/S/P/Se)
      3) Other ligands: PDB column alignment; shorter names use H/C/P prefixes, then normalization
      4) Unresolved → None
    """
    name_u = atom_name.strip().upper()
    res_u = resname.strip().upper()
    is_protein = res_u in PROTEIN_RES
    is_nucl = res_u in NUCLEIC_RES
    is_water = res_u in WATER_RES

    # Residue I is inosine, not iodide.
    if res_u in {k.upper() for k in ION.keys()} and not is_nucl:
        # Genuinely polyatomic ions (NH4, H3O+) contain more than one element,
        # so decide per atom name (treat D* as H). Monatomic metal/halogen ions
        # fall through to residue-name resolution below, so an ion whose symbol
        # starts with H/N/O (Na, Ni, Hg, Nd, Hf, He, …) is not mislabelled.
        if res_u in {"NH4", "H3O+", "H3O"}:
            if name_u.startswith(("H", "D")):
                return "H"
            if name_u.startswith("N"):
                return "N"
            if name_u.startswith("O"):
                return "O"
        # Monatomic metals/halogens: from residue name
        sym = _symbol_from_resname(res_u)
        if sym:
            return sym

    if is_protein or is_nucl or is_water:
        # Water: O and H (D* is H; leading digits as in 1HW are skipped); virtual sites are EP
        if is_water:
            water_name = name_u.lstrip("0123456789")
            if water_name.startswith(("EP", "LP")) or water_name in {"M", "MW"}:
                return "EP"
            if water_name.startswith(("H", "D")):
                return "H"
            return "O"

        # Hydrogen (including D*; old-style names such as 1HG2 lead with a digit)
        if name_u.lstrip("0123456789").startswith(("H", "D")):
            return "H"

        # Selenium (e.g., selenomethionine/selenocysteine)
        if name_u.startswith("SE"):
            return "Se"

        # P, N, O, S map directly by first letter
        if name_u.startswith("P"):
            return "P"
        if name_u.startswith("N"):
            return "N"
        if name_u.startswith("O"):
            return "O"
        if name_u.startswith("S"):
            return "S"

        # Carbon for Cα/sidechain labels (CA, CB, CG, CD, CE, CZ, CH*, etc.)
        if name_u.startswith("C"):
            return "C"

        # Fallback to normalization (rare halogens or atypical labels)
        sym = _normalize_symbol(name_u)
        if sym:
            return sym

    aligned = _symbol_from_aligned_atom_name(atom_name)
    if aligned is not None:
        return aligned

    # Names shorter than four characters carry no column alignment.
    if name_u.startswith(("H", "D")):
        return "H"
    if name_u.startswith("C") and not name_u.startswith("CL"):
        return "C"
    if name_u.startswith("P"):
        return "P"

    # Metals and halogens often appear as the atom name (FE, ZN, MG, CL, BR, I, F, ...)
    sym = _normalize_symbol(name_u)
    if sym:
        return sym

    return None


def pdb_decimal_overflow_shifts(line: str) -> tuple[int, int]:
    """Return atom-serial and residue-number decimal overflow widths."""

    def residue_shift_for(serial_shift: int) -> int:
        overflow_end = 26 + serial_shift
        if overflow_end < len(line) and line[overflow_end].isdigit():
            while overflow_end < len(line) and line[overflow_end].isdigit():
                overflow_end += 1
            overflow_value = line[22 + serial_shift : overflow_end].strip()
            # More than four characters, sign included (-1000 overflows too).
            if re.fullmatch(r"[-+]?\d+", overflow_value) and len(overflow_value) > 4:
                return overflow_end - (26 + serial_shift)
        return 0

    def coordinates_at(shift: int) -> bool:
        return all(len(line) > 34 + k + shift and line[34 + k + shift] == "." for k in (0, 8, 16))

    serial_shift = 0
    while 11 + serial_shift < len(line) and line[11 + serial_shift].isdigit():
        serial_shift += 1
    residue_shift = residue_shift_for(serial_shift)
    # A six-digit serial may also fill column 12 without shifting the rest, or be
    # followed by a digit-led atom name (1HH1): the coordinates' decimal points
    # tell how far the columns really moved.
    if serial_shift and not coordinates_at(serial_shift + residue_shift):
        for shift in range(serial_shift - 1, -1, -1):
            if coordinates_at(shift + residue_shift_for(shift)):
                return shift, residue_shift_for(shift)
    return serial_shift, residue_shift

