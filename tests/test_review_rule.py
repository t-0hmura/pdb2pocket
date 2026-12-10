"""Regression tests for the rule-selection defects found in the review of 1.0.0."""

from __future__ import annotations

import numpy as np
from Bio import PDB

from pdb2pocket.extract import extract_api
from pdb2pocket.selection import PeptideUnit, classify_residues
from test_selection_rule import (ACE_SITE, BACKBONE_SITE, PRO_SITE, _heavy_names, _peptide_rows,
                                 _residues, _write_rows)


def _xyz():
    return {(resseq, name): pos for _, name, _, resseq, pos in _peptide_rows()}


def _units(path, centers=("LIG",)):
    structure = PDB.PDBParser(QUIET=True).get_structure("s", str(path))
    residues = [r for r in structure.get_residues() if r.get_resname() in centers]
    units, fill = classify_residues(structure, residues, True)
    return structure, units, fill


def _log(capsys):
    captured = capsys.readouterr()
    return captured.out + captured.err


def test_proline_neighbor_that_is_the_c_side_of_a_peptide_unit_keeps_its_carbonyl(tmp_path):
    # The ALA 2 O touches the center (unit ALA 2 - ASP 3); PRO 4 touches it too and needs
    # ASP 3 C and O for the peptide bond into its ring N.
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 200, BACKBONE_SITE), ("HETATM", "C2", "LIG", 200, PRO_SITE)]
    output = tmp_path / "model.pdb"
    result = extract_api([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)])

    assert _heavy_names(_residues(output), ("ASP", 3)) == {"N", "CA", "C", "O"}
    assert result["uncapped_boundaries"] == []


def test_end_cap_before_a_selected_proline_is_kept_whole(tmp_path):
    xyz = _xyz()
    rows = [("ATOM", "CH3", "ACE", 3, xyz[(3, "CA")]), ("ATOM", "H1", "ACE", 3, xyz[(3, "HA")]),
            ("ATOM", "C", "ACE", 3, xyz[(3, "C")]), ("ATOM", "O", "ACE", 3, xyz[(3, "O")])]
    rows += [r for r in _peptide_rows() if r[3] >= 4] + [("HETATM", "C1", "LIG", 200, PRO_SITE)]
    output = tmp_path / "model.pdb"
    result = extract_api([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)])

    assert set(_residues(output)[("ACE", 3)]) == {"CH3", "H1", "C", "O"}
    assert result["uncapped_boundaries"] == []


# A second center carbon 3.45 Å from the ALA 13 CB and at least 3.6 Å from every other heavy atom.
ALA13_SITE = (20.95, -0.575, 25.069)


def test_end_cap_methyl_counts_for_the_distance_of_its_unit(tmp_path):
    xyz = _xyz()
    rows = [("ATOM", "CH3", "ACE", 1, xyz[(1, "CA")]), ("ATOM", "C", "ACE", 1, xyz[(1, "C")]),
            ("ATOM", "O", "ACE", 1, xyz[(1, "O")]), ("ATOM", "H1", "ACE", 1, xyz[(1, "HA")])]
    rows += [r for r in _peptide_rows() if r[3] >= 2]
    rows += [("HETATM", "C1", "LIG", 200, ACE_SITE), ("HETATM", "C2", "LIG", 200, ALA13_SITE)]
    source = _write_rows(tmp_path / "in.pdb", rows)
    _, units, _ = _units(source)
    ace_unit = next(u for uid, u in units.items() if isinstance(uid, PeptideUnit))
    assert round(ace_unit.distance, 2) == 3.30

    # Both are first sphere, nonpolar: the farther ALA 13 (3.45 Å) is removed first.
    output = tmp_path / "model.pdb"
    extract_api([str(source)], "LIG", [str(output)], max_atoms=16)
    residues = _residues(output)
    assert ("ACE", 1) in residues and ("ALA", 13) not in residues


def _c_terminal_pair(path, resname, oxt_nz, site):
    """C-terminal residue 14 (N, CA, C, O, OXT, CB for ALA) and a LYS 5 whose NZ is ``oxt_nz`` Å
    from its OXT; LIG C2 is 3.4 Å from LYS 5 CE and C1 is at ``site``."""
    res = {"N": (0.0, 0.0, 0.0), "CA": (1.45, 0.0, 0.0), "C": (2.0, 1.42, 0.0), "O": (1.3, 2.42, 0.0),
           "OXT": (3.25, 1.55, 0.0)}
    if resname == "ALA":
        res["CB"] = (1.95, -0.75, -1.2)
    nz = np.array(res["OXT"]) + (oxt_nz, 0.0, 0.0)
    lys = {"NZ": nz, "CE": nz + (1.45, 0, 0), "CD": nz + (2.25, 1.25, 0), "CG": nz + (3.75, 1.25, 0),
           "CB": nz + (4.55, 2.45, 0), "CA": nz + (6.05, 2.45, 0), "N": nz + (6.75, 3.65, 0),
           "C": nz + (6.75, 1.15, 0), "O": nz + (6.15, 0.15, 0)}
    rows = [("ATOM", n, resname, 14, v) for n, v in res.items()]
    rows += [("ATOM", n, "LYS", 5, tuple(map(float, v))) for n, v in lys.items()]
    rows += [("HETATM", "C1", "LIG", 200, site),
             ("HETATM", "C2", "LIG", 200, tuple(map(float, lys["CE"] + (0, 0, 3.4))))]
    return _write_rows(path, rows)


def test_salt_bridging_c_terminal_group_that_touches_a_center_stays_chargeable(tmp_path):
    # GLY 14 OXT is 2.9 Å from the first-sphere LYS 5 NZ, and its C is 3.4 Å from a center carbon.
    source = _c_terminal_pair(tmp_path / "in.pdb", "GLY", 2.9, (2.0, 1.42, -3.4))
    _, units, _ = _units(source)
    unit = next(u for uid, u in units.items() if isinstance(uid, PeptideUnit))
    assert (unit.sphere, unit.charged, unit.tier) == (1, True, 5)  # first sphere, chargeable


def test_c_terminal_carboxylate_of_a_chosen_side_chain_is_a_salt_bridge_partner(tmp_path):
    # ALA 14 touches the center with CB only; its OXT is 3.6 Å from the first-sphere LYS 5 NZ.
    source = _c_terminal_pair(tmp_path / "in.pdb", "ALA", 3.6, (1.95, -0.75, -4.6))
    _, units, _ = _units(source)
    terminal = [u for uid, u in units.items() if isinstance(uid, PeptideUnit) and uid.c_side is None]
    assert [(u.sphere, u.charged, u.reason) for u in terminal] == [(2, True, "salt bridge")]

    output = tmp_path / "model.pdb"
    extract_api([str(source)], "LIG", [str(output)])
    assert {"C", "O", "OXT"} <= set(_residues(output)[("ALA", 14)])


def test_d_histidine_is_chargeable_and_forms_salt_bridges(tmp_path):
    his = {"N": (0, 0, 0), "CA": (1.45, 0, 0), "C": (2.0, 1.42, 0), "O": (1.3, 2.42, 0), "CB": (2.0, -0.8, 1.2),
           "CG": (3.5, -0.8, 1.2), "ND1": (4.2, -1.9, 1.2), "CE1": (5.5, -1.5, 1.2), "NE2": (5.6, -0.2, 1.2),
           "CD2": (4.3, 0.3, 1.2)}
    ne2 = np.array(his["NE2"])
    asp = {"OD1": ne2 + (3.6, 0, 0), "OD2": ne2 + (4.2, 1.1, 0), "CG": ne2 + (4.5, -0.6, 0),
           "CB": ne2 + (5.9, -0.6, 0), "CA": ne2 + (6.6, 0.7, 0), "N": ne2 + (8.0, 0.7, 0),
           "C": ne2 + (6.0, 1.9, 0), "O": ne2 + (5.0, 1.9, 0.5)}
    rows = [("ATOM", n, "DHI", 5, tuple(map(float, v))) for n, v in his.items()]
    rows += [("ATOM", n, "ASP", 10, tuple(map(float, v))) for n, v in asp.items()]
    rows.append(("HETATM", "C1", "LIG", 200, (3.5, -0.8, 4.5)))  # 3.3 Å from DHI 5 CG only
    structure, units, _ = _units(_write_rows(tmp_path / "in.pdb", rows))
    by_name = {structure[f[1]][f[2]].child_dict[f[3]].get_resname(): u for f, u in units.items()}

    assert by_name["DHI"].tier == 5                      # first sphere, chargeable
    assert (by_name["ASP"].reason, by_name["ASP"].tier) == ("salt bridge", 3)


def test_removed_side_chain_does_not_come_back_through_its_cap_hydrogen(tmp_path):
    # No hydrogens: removing the ALA 2 side chain (CB) adds a cap H on CA, so the atom count
    # does not change; the water is removed next.
    rows = [r for r in _peptide_rows() if not r[1].startswith("H")]
    rows += [("HETATM", "O1", "LIG", 200, (12.95, 4.159, -3.375)),     # 3.0 Å from ALA 2 O
             ("HETATM", "C1", "LIG", 200, (9.21, -0.595, -4.129)),     # 3.4 Å from ALA 2 CB
             ("HETATM", "O", "HOH", 301, (14.869, 1.756, -2.982))]     # 3.1 Å from O1
    output = tmp_path / "model.pdb"
    extract_api([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(output)], max_atoms=11)

    residues = _residues(output)
    assert _heavy_names(residues, ("ALA", 2)) == {"CA", "C", "O"}
    assert ("HOH", 301) not in residues


def _min_atoms_rows():
    """No hydrogens. W301 binds the center O1, ASN 20 binds W301 (second sphere), W303 binds only
    ASN 20 OD1, ALA 50 is 4.5 Å from O1, THR 61 OG1 is 2.9 Å from SER 60 OG (9.6 Å away)."""
    rows = [("HETATM", "O1", "LIG", 200, (0.0, 0.0, 0.0)), ("HETATM", "C1", "LIG", 200, (-1.4, 0.0, 0.0)),
            ("HETATM", "O", "HOH", 301, (3.0, 0.0, 0.0)), ("HETATM", "O", "HOH", 303, (6.2, 2.6, 3.0))]
    groups = {
        ("ASN", 20): {"ND2": (5.95, 0.4, 0), "CG": (6.7, 1.5, 0), "OD1": (6.2, 2.6, 0), "CB": (8.2, 1.4, 0),
                      "CA": (9.0, 2.6, -1.0), "N": (10.4, 2.4, -1.0), "C": (8.6, 3.9, -1.8), "O": (8.0, 4.0, -2.9)},
        ("ALA", 50): {"N": (1.2, -6.8, 0), "CA": (0, -6.0, 0), "C": (-1.3, -6.8, 0), "O": (-1.3, -8.0, 0),
                      "CB": (0, -4.5, 0)},
        ("SER", 60): {"N": (0, 14.0, 0), "CA": (0, 12.5, 0), "C": (1.3, 14.8, 0), "O": (1.3, 16.0, 0),
                      "CB": (0, 11.0, 0), "OG": (0, 9.6, 0)},
        ("THR", 61): {"OG1": (0, 9.6, -2.9), "CB": (0, 9.0, -4.2), "CG2": (1.2, 8.2, -4.6), "CA": (-1.2, 9.6, -5.0),
                      "N": (-2.4, 9.0, -4.5), "C": (-1.2, 11.1, -5.0), "O": (-1.2, 11.9, -5.9)},
    }
    for (resname, resseq), atoms in groups.items():
        rows += [("ATOM", n, resname, resseq, tuple(float(c) for c in v)) for n, v in atoms.items()]
    return rows


def test_min_atoms_does_not_prefer_partners_of_removed_units(tmp_path):
    # ASN 20 is removed for --max-atoms; W303 bonds only to it, so the nearest residue comes first.
    source = str(_write_rows(tmp_path / "in.pdb", _min_atoms_rows()))
    output = tmp_path / "model.pdb"
    extract_api([source], "LIG", [str(output)], max_atoms=7, min_atoms=4)
    residues = _residues(output)
    assert ("ALA", 50) in residues and ("HOH", 303) not in residues

    # The same with two inputs.
    outputs = [str(tmp_path / "m1.pdb"), str(tmp_path / "m2.pdb")]
    extract_api([source, source], "LIG", outputs, max_atoms=7, min_atoms=4)
    residues = _residues(tmp_path / "m1.pdb")
    assert ("ALA", 50) in residues and ("HOH", 303) not in residues


def test_min_atoms_counts_selected_residues_as_hydrogen_bond_partners(tmp_path):
    # 11 atoms; W303 (bound to ASN 20) and THR 61 (bound to the kept SER 60) come before ALA 50.
    output = tmp_path / "model.pdb"
    extract_api([str(_write_rows(tmp_path / "in.pdb", _min_atoms_rows()))], "LIG", [str(output)],
                selected_resn="A:SER:60", min_atoms=13)
    residues = _residues(output)
    assert ("THR", 61) in residues and ("ALA", 50) not in residues


def test_min_atoms_does_not_report_residues_already_in_the_model(tmp_path, capsys):
    # SER 60 is a --selected-resn residue; CYS 50 and CYS 9 form a disulfide, so the second of
    # them adds no atoms.
    pep = _peptide_rows()
    xyz = {k: np.array(v) for k, v in _xyz().items()}
    sg, cb = xyz[(9, "SG")], xyz[(9, "CB")]
    m = sg + 1.02 * (sg - cb) / np.linalg.norm(sg - cb)
    rows = pep + [("ATOM", n, "CYS", 50, tuple(2 * m - np.array(v))) for _, n, _, rs, v in pep if rs == 9]
    rows.append(("HETATM", "C1", "LIG", 200, BACKBONE_SITE))
    extract_api([str(_write_rows(tmp_path / "in.pdb", rows))], "LIG", [str(tmp_path / "model.pdb")],
                selected_resn="A:SER:8", min_atoms=300)
    log = _log(capsys)
    assert "added A:8 SER" not in log
    assert ("added A:9 CYS" in log) != ("added A:50 CYS" in log)


def _two_inputs(tmp_path, rows_a, rows_b):
    return [str(_write_rows(tmp_path / "in1.pdb", rows_a)), str(_write_rows(tmp_path / "in2.pdb", rows_b))]


def test_several_inputs_keep_a_proline_neighbor_bonded_in_one_input(tmp_path):
    # ASP 3 C - PRO 4 N is 1.35 Å in input 1 and 1.95 Å in input 2.
    xyz = _xyz()
    site = (13.813, 12.06, -0.169)  # 3.0 Å from PRO 4 CG, at least 4 Å from other residues
    shift = np.array(xyz[(4, "N")]) - np.array(xyz[(3, "C")])
    shift = 0.6 * shift / np.linalg.norm(shift)
    rows_a = _peptide_rows() + [("HETATM", "C1", "LIG", 200, site)]
    rows_b = [(rec, n, rn, rs, tuple(np.array(v) + shift) if rs >= 4 else v) for rec, n, rn, rs, v in rows_a]
    outputs = [str(tmp_path / "m1.pdb"), str(tmp_path / "m2.pdb")]
    extract_api(_two_inputs(tmp_path, rows_a, rows_b), "LIG", outputs)

    for output in outputs:
        assert _heavy_names(_residues(tmp_path / output), ("ASP", 3)) == {"CA", "C", "O"}


def test_several_inputs_fit_the_disulfide_partner_of_another_input_in_max_atoms(tmp_path):
    # CYS 50 is CYS 9 reflected through a point beyond its SG: SG-SG 3.3 Å in input 1, 2.04 Å in input 2.
    pep = _peptide_rows()
    xyz = {k: np.array(v) for k, v in _xyz().items()}
    sg, cb = xyz[(9, "SG")], xyz[(9, "CB")]
    u = (sg - cb) / np.linalg.norm(sg - cb)

    def cys50(ss):
        m = sg + 0.5 * ss * u
        return [("ATOM", n, "CYS", 50, tuple(2 * m - np.array(v))) for _, n, _, rs, v in pep if rs == 9]

    site = ("HETATM", "C1", "LIG", 200, (22.342, 1.672, 13.526))  # 3.4 Å from CYS 9 CA, 3.4+ Å from the rest
    outputs = [tmp_path / "m1.pdb", tmp_path / "m2.pdb"]
    single = extract_api([str(_write_rows(tmp_path / "one.pdb", pep + cys50(3.3) + [site]))], "LIG",
                         [str(tmp_path / "one_model.pdb")])
    n_one = sum(1 for line in (tmp_path / "one_model.pdb").read_text().splitlines()
                if line.startswith(("ATOM", "HETATM")))
    extract_api(_two_inputs(tmp_path, pep + cys50(3.3) + [site], pep + cys50(2.04) + [site]), "LIG",
                [str(p) for p in outputs], max_atoms=n_one)

    assert single["uncapped_boundaries"] == []
    for output in outputs:
        n_atoms = sum(1 for line in output.read_text().splitlines() if line.startswith(("ATOM", "HETATM")))
        assert n_atoms <= n_one


def test_several_inputs_merge_a_first_sphere_contact_without_its_second_sphere_polarity(tmp_path, capsys):
    # SER 8 is a second-sphere polar partner of W301 in input 1 and touches the center with CB
    # only (first sphere, nonpolar) in input 2.
    ser = {"OG": (5.7, 0.6, 0.0), "CB": (6.6, 1.6, 0.4), "CA": (8.0, 1.2, 0.0), "N": (8.9, 2.3, 0.2),
           "C": (8.5, 0.0, 0.8), "O": (8.0, -1.1, 0.6)}
    base = [("HETATM", "O1", "LIG", 200, (0.0, 0.0, 0.0)), ("HETATM", "C1", "LIG", 200, (-1.4, 0.0, 0.0)),
            ("HETATM", "O", "HOH", 301, (2.9, 0.0, 0.0))]
    shift = np.array([-7.446, -2.222, -3.696])  # CB 3.4 Å from C1, the other atoms at least 3.8 Å from the center
    rows_a = base + [("ATOM", n, "SER", 8, v) for n, v in ser.items()]
    rows_b = base + [("ATOM", n, "SER", 8, tuple(np.array(v) + shift)) for n, v in ser.items()]
    sources = _two_inputs(tmp_path, rows_a, rows_b)
    _, units_b, _ = _units(sources[1])
    assert [u.tier for uid, u in units_b.items() if not isinstance(uid, PeptideUnit) and uid[3][1] == 8] == [2]

    capsys.readouterr()
    extract_api(sources, "LIG", [str(tmp_path / "m.pdb")], max_atoms=2)
    assert "removed A:8 SER (first sphere, nonpolar" in _log(capsys)
