"""Regression tests for the PDB/mmCIF bridge, the CLI, output paths and --out-json (review of 1.0.0)."""

from __future__ import annotations

import json
import sys

import pytest
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from click.testing import CliRunner

from pdb2pocket import __version__
from pdb2pocket.extract import cli, extract_api
from pdb2pocket.output import echo, set_base_dir, set_console_gating
from test_selection_rule import _peptide_rows, _write_rows

LIG_NEAR_ALA2 = (8.282, 4.971, -2.101)


@pytest.fixture(autouse=True)
def _full_console_output():
    set_console_gating(False)
    yield
    set_console_gating(False)


def _line(record, serial, name, resname, resseq, xyz, element="", chain="A", altloc=" ", bfac=0.0):
    x, y, z = xyz
    return (
        f"{record:<6}{serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{bfac:>6.2f}          {element:>2}\n"
    )


def _cif(path, rows, bfac=None):
    """mmCIF atom_site loop; rows are (group, name, resname, resseq, xyz[, element[, chain]])."""
    cols = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
            "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x",
            "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id", "auth_comp_id",
            "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num"]
    out = ["data_test\n", "loop_\n"] + [f"_atom_site.{c}\n" for c in cols]
    for i, row in enumerate(rows, start=1):
        rec, name, resname, resseq, (x, y, z) = row[:5]
        element = row[5] if len(row) > 5 and row[5] else name[0]
        chain = row[6] if len(row) > 6 else "A"
        seq = resseq if rec == "ATOM" else "."
        b = (bfac or {}).get(i, 0.0)
        out.append(f"{rec} {i} {element} {name} . {resname} {chain} 1 {seq} ? {x:.3f} {y:.3f} {z:.3f} "
                   f"1.00 {b:.2f} {resseq} {resname} {chain} {name} 1\n")
    path.write_text("".join(out) + "#\n", encoding="utf-8")
    return path


def _peptide_lig(path):
    return _write_rows(path, _peptide_rows() + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)])


def _waters(n, start=1, chain="W"):
    return [("HETATM", "O", "HOH", start + i,
             (500.0 + (i % 50) * 3.0, 500.0 + ((i // 50) % 50) * 3.0, 500.0 + (i // 2500) * 3.0), "O", chain)
            for i in range(n)]


# ---------------------------------------------------------------- output files


def test_output_named_cif_holds_the_model(tmp_path):
    out = tmp_path / "model.cif"
    result = extract_api([str(_peptide_lig(tmp_path / "in.pdb"))], "LIG", [str(out)])
    assert result["outputs"] == [str(out)]
    text = out.read_text(encoding="utf-8")
    assert text.startswith("data_") and " LIG " in text


def test_output_named_cif_for_cif_input_is_listed_once(tmp_path):
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)]
    out = tmp_path / "model.cif"
    result = extract_api([str(_cif(tmp_path / "in.cif", rows))], "LIG", [str(out)])
    assert result["outputs"] == [str(out)]
    assert out.read_text(encoding="utf-8").startswith("data_")


def test_an_existing_cif_next_to_a_pdb_output_is_kept(tmp_path):
    (tmp_path / "foo.cif").write_text("data_mine\n", encoding="utf-8")
    extract_api([str(_peptide_lig(tmp_path / "in.pdb"))], "LIG", [str(tmp_path / "foo.pdb")])
    assert (tmp_path / "foo.cif").read_text(encoding="utf-8") == "data_mine\n"


def test_tilde_paths_are_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    _peptide_lig(tmp_path / "in.pdb")
    extract_api(["~/in.pdb"], "LIG", ["~/out/model.pdb"])
    assert (tmp_path / "out" / "model.pdb").exists()


def test_link_h_serials_stay_within_five_columns(tmp_path):
    rows = _peptide_rows()
    start = 99_999 - len(rows) + 1  # the last peptide atom has serial 99999
    lines = [_line("HETATM", 1, "C1", "LIG", 200, (-30.0, -30.0, -30.0), "C")]
    lines += [_line(rec, start + k, name, resname, resseq, xyz, name[0])
              for k, (rec, name, resname, resseq, xyz) in enumerate(rows)]
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    result = extract_api([str(src)], "A:14", [str(out)])
    assert result["n_link_hydrogens"] > 0
    caps = [line for line in out.read_text(encoding="utf-8").splitlines() if "LKH" in line]
    assert caps and all(line[17:20] == "LKH" and line[21] == "L" and line[34] == "." for line in caps)
    PDBParser(QUIET=True).get_structure("m", str(out))


def test_link_h_serial_overflow_in_mmcif_writes_the_companion(tmp_path):
    pep = [(rec, name, resname, resseq, (x - 123.0, y - 234.0, z))
           for rec, name, resname, resseq, (x, y, z) in _peptide_rows()]
    fill = _waters(99_999 - len(pep))  # the last peptide atom gets internal serial 99999
    src = _cif(tmp_path / "big.cif", fill + pep + [("HETATM", "C1", "LIG", 1, (-900.0, -900.0, -900.0), "C", "B")])
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "A:14", [str(out)])
    data = MMCIF2Dict(str(tmp_path / "model.cif"))
    caps = [float(y) for y, comp in zip(data["_atom_site.Cartn_y"], data["_atom_site.label_comp_id"]) if comp == "LKH"]
    assert caps and all(-240.0 < y < -228.0 for y in caps)


def test_cif_companions_of_distinct_outputs_do_not_collide(tmp_path):
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)]
    a = _cif(tmp_path / "a.cif", rows)
    b = _cif(tmp_path / "b.cif", rows)
    extract_api([str(a), str(b)], "LIG", [str(tmp_path / "out.pdb1"), str(tmp_path / "out.pdb2")])
    assert (tmp_path / "out.pdb1.cif").exists() and (tmp_path / "out.pdb2.cif").exists()


# ---------------------------------------------------------------- reading PDB and mmCIF

_NO_AUTH_CIF = """data_test
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM C C1  SAM B . 0.0 0.0 0.0
HETATM N N1  SAM B . 1.4 0.0 0.0
HETATM O O1  SAM B . 2.4 1.0 0.0
HETATM O O   HOH C . 2.4 4.0 0.0
HETATM H H1  HOH C . 2.4 4.9 0.0
HETATM H H2  HOH C . 3.3 4.0 0.0
"""


def test_mmcif_without_auth_seq_id_keeps_ligands_and_waters_whole(tmp_path):
    src = tmp_path / "in.cif"
    src.write_text(_NO_AUTH_CIF, encoding="utf-8")
    out = tmp_path / "model.pdb"
    result = extract_api([str(src)], "SAM", [str(out)], ligand_charge="SAM:1")
    assert result["charge_summary"]["ligand_total_charge"] == 1
    water = [line[12:16].strip() for line in out.read_text(encoding="utf-8").splitlines()
             if line.startswith(("ATOM", "HETATM")) and line[17:20] == "HOH"]
    assert water == ["O", "H1", "H2"]


def test_mmcif_label_placeholders_are_not_kept(tmp_path):
    from pdb2pocket.structure_formats import read_mmcif_atom_sites

    src = tmp_path / "in.cif"
    src.write_text("data_t\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
                   "_atom_site.auth_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
                   "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
                   "_atom_site.Cartn_z\nHETATM C ? C1 LIG ? B 1 0.0 0.0 0.0\n", encoding="utf-8")
    record = read_mmcif_atom_sites(src)[0]
    assert (record.label_atom_id, record.label_asym_id) == ("C1", "B")


def test_large_b_factor_keeps_the_element(tmp_path):
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 300, LIG_NEAR_ALA2, "C", "B"),
                              ("HETATM", "FE", "FE", 301, (8.282, 1.971, 1.0), "Fe", "B")]
    src = _cif(tmp_path / "in.cif", rows, bfac={len(rows): 1000.0})
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG,FE", [str(out)])
    fe = [line for line in out.read_text(encoding="utf-8").splitlines() if line[17:20] == " FE"]
    assert fe and fe[0][76:78] == "FE"
    atoms = PDBParser(QUIET=True).get_structure("m", str(out)).get_atoms()
    assert [a.element for a in atoms if a.get_parent().get_resname() == "FE"] == ["FE"]


def test_peptide_bond_at_the_internal_chain_boundary_is_kept(tmp_path):
    # ASP 3 and PRO 4 fall at residue indices 9998 and 9999 of the internal PDB.
    rows = [r[:5] + ("", "A") for r in _peptide_rows()]
    lig = [("HETATM", "C1", "LIG", 1, (14.5, 12.4, -1.0), "C", "B")]
    src = _cif(tmp_path / "in.cif", _waters(9996) + rows + lig)
    out = tmp_path / "model.pdb"
    result = extract_api([str(src)], "LIG", [str(out)])
    assert result["uncapped_boundaries"] == []
    kept = {(line[17:20], line[12:16].strip()) for line in out.read_text(encoding="utf-8").splitlines()}
    assert ("ASP", "C") in kept and ("PRO", "N") in kept


def _altloc_pair(line, dx=0.3):
    a = line[:16] + "A" + line[17:54] + "  0.60" + line[60:]
    x = float(line[30:38]) + dx
    b = line[:16] + "B" + line[17:30] + f"{x:8.3f}" + line[38:54] + "  0.40" + line[60:]
    return [a, b]


def test_altloc_does_not_delete_a_water_with_the_same_residue_number(tmp_path):
    lines = []
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 200, (30.0, 30.0, 30.0)),
                              ("HETATM", "O1", "LIG", 200, (30.0, 31.4, 30.0)),
                              ("HETATM", "O", "HOH", 2, (30.0, 34.2, 30.0))]
    for i, (rec, name, resname, resseq, xyz) in enumerate(rows, start=1):
        line = _line(rec, i, name, resname, resseq, xyz, name[0])
        lines += _altloc_pair(line) if (resname, resseq, name) == ("ALA", 2, "O") else [line]
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    water = [line for line in out.read_text(encoding="utf-8").splitlines()
             if line.startswith("HETATM") and line[17:20] == "HOH"]
    assert len(water) == 1 and water[0][22:26] == "   2"


def _wrapped_water_pdb(tmp_path):
    # Residue numbers written modulo 10000 (MDAnalysis): water 10001 reads as water 1.
    lines, serial = [], 1
    for rec, name, resname, resseq, xyz in _peptide_rows():
        lines.append(_line(rec, serial, name, resname, resseq, xyz, name[0]))
        serial += 1
    lines.append(_line("HETATM", serial, "O1", "LIG", 200, (30.0, 30.0, 30.0), "O"))
    serial += 1
    for resseq, (x, y, z) in ((1, (30.0, 32.8, 30.0)), (2, (60.0, 60.0, 60.0)), (1, (90.0, 90.0, 90.0))):
        for name, xyz in (("OW", (x, y, z)), ("HW1", (x, y + 0.95, z)), ("HW2", (x + 0.9, y - 0.3, z))):
            lines.append(_line("ATOM", serial, name, "SOL", resseq, xyz, name[0], chain="W"))
            serial += 1
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    return src


def test_wrapped_residue_numbers_do_not_merge_a_far_water(tmp_path):
    src = _wrapped_water_pdb(tmp_path)
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    sol = [line for line in out.read_text(encoding="utf-8").splitlines() if line[17:20] == "SOL"
           and line.startswith("ATOM")]
    assert len(sol) == 3 and all(abs(float(line[30:38]) - 30.0) < 1.0 for line in sol)
    assert {line[21:27] for line in sol} == {"W   1 "}
    data = MMCIF2Dict(str(tmp_path / "model.cif"))
    numbers = [n for n, comp in zip(data["_atom_site.auth_seq_id"], data["_atom_site.auth_comp_id"]) if comp == "SOL"]
    assert numbers == ["1", "1", "1"]


def test_wrapped_residue_numbers_keep_the_near_water_with_two_inputs(tmp_path):
    src = _wrapped_water_pdb(tmp_path)
    outs = [tmp_path / "m1.pdb", tmp_path / "m2.pdb"]
    extract_api([str(src), str(src)], "LIG", [str(o) for o in outs])
    for out in outs:
        sol = [line for line in out.read_text(encoding="utf-8").splitlines() if line[17:20] == "SOL"
               and line.startswith("ATOM")]
        assert len(sol) == 3 and all(abs(float(line[30:38]) - 30.0) < 1.0 for line in sol)


def _two_waters(near, far):
    x, y, z = near
    return [("O", near), ("H1", (x, y + 0.95, z)), ("H2", (x + 0.9, y - 0.3, z))], \
        [("O", far), ("H1", (far[0], far[1] + 0.95, far[2])), ("H2", (far[0] + 0.9, far[1] - 0.3, far[2]))]


def test_waters_with_one_number_split_by_ter_stay_apart(tmp_path):
    near, far = _two_waters((30.0, 32.8, 30.0), (90.0, 90.0, 90.0))
    lines = [_line("ATOM", i, name, resname, resseq, xyz, name[0], chain=" ")
             for i, (_r, name, resname, resseq, xyz) in enumerate(_peptide_rows(), start=1)]
    lines += ["TER\n", _line("HETATM", 200, "O1", "LIG", 200, (30.0, 30.0, 30.0), "O", chain=" "), "TER\n"]
    for block in (near, far):
        lines += [_line("ATOM", 300, name, "WAT", 1, xyz, name[0], chain=" ") for name, xyz in block] + ["TER\n"]
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    wat = [line for line in out.read_text(encoding="utf-8").splitlines()
           if line.startswith("ATOM") and line[17:20] == "WAT"]
    assert len(wat) == 3 and all(abs(float(line[30:38]) - 30.0) < 1.0 for line in wat)


def test_consecutive_waters_with_one_number_stay_apart(tmp_path):
    near, far = _two_waters((30.0, 32.8, 30.0), (90.0, 90.0, 90.0))
    lines = [_line("HETATM", 1, "O1", "LIG", 200, (30.0, 30.0, 30.0), "O", chain="B")]
    lines += [_line("HETATM", 2, name, "HOH", 0, xyz, name[0], chain="W") for name, xyz in near + far]
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    water = [line for line in out.read_text(encoding="utf-8").splitlines()
             if line.startswith("HETATM") and line[17:20] == "HOH"]
    assert len(water) == 3 and all(abs(float(line[30:38]) - 30.0) < 1.0 for line in water)


def test_mmcif_waters_with_one_auth_number_but_two_label_asym_ids_stay_apart(tmp_path):
    near, far = _two_waters((30.0, 32.8, 30.0), (90.0, 90.0, 90.0))
    rows = ["HETATM 1 O O1 . LIG B 1 . ? 30.000 30.000 30.000 1.00 0.00 1 LIG B O1 1\n"]
    for asym, block in (("C", near), ("D", far)):
        rows += [f"HETATM {len(rows) + 1} {name[0]} {name} . HOH {asym} 2 . ? {x:.3f} {y:.3f} {z:.3f} "
                 f"1.00 0.00 5 HOH W {name} 1\n" for name, (x, y, z) in block]
    src = _cif(tmp_path / "in.cif", [])
    src.write_text(src.read_text(encoding="utf-8").replace("#\n", "".join(rows) + "#\n"), encoding="utf-8")
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    water = [line for line in out.read_text(encoding="utf-8").splitlines() if line[17:20] == "HOH"
             and line.startswith("HETATM")]
    assert len(water) == 3 and all(abs(float(line[30:38]) - 30.0) < 1.0 for line in water)


def test_a_chain_that_reappears_keeps_its_atom_metadata(tmp_path):
    from pdb2pocket.extract import load_structure

    lines = [_line("ATOM", 1, "N", "ALA", 1, (0.0, 0.0, 0.0), "N"),
             _line("ATOM", 2, "CA", "ALA", 1, (1.5, 0.0, 0.0), "C")]
    lines += _altloc_pair(_line("ATOM", 3, "CB", "ALA", 1, (2.0, 1.0, 0.0), "C"))
    lines += ["TER\n",
              _line("ATOM", 5, "N", "GLY", 1, (10.0, 0.0, 0.0), "N", chain="B"),
              _line("ATOM", 6, "CA", "GLY", 1, (11.5, 0.0, 0.0), "C", chain="B"),
              "TER\n",
              _line("HETATM", 7, "O", "HOH", 101, (3.0, 3.0, 3.0), "O")]
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    structure = load_structure(str(src), "s")
    pairs = [(a.get_parent().get_resname(), a.get_name(),
              a.xtra["p2r_atom_site"].resname, a.xtra["p2r_atom_site"].atom_name) for a in structure.get_atoms()]
    assert all(res == rec_res and name == rec_name for res, name, rec_res, rec_name in pairs)


def test_four_character_ligand_names_give_organic_elements():
    from pdb2pocket.add_elem_info import guess_element

    names = {"CAA1": "C", "NB1A": "N", "ND1A": "N", "OS12": "O", "CM12": "C",
             "HO1 ": "H", "HG1 ": "H", "HF1 ": "H", "HE1 ": "H"}
    assert {name: guess_element(name, "LIG", True) for name in names} == names
    assert guess_element("CL12", "LIG", True) == "Cl"
    assert guess_element("FE  ", "LIG", True) == "Fe"
    assert guess_element(" CA ", "CA", True) == "Ca"
    assert guess_element("1HG2", "ILE", False) == guess_element("1HE2", "GLN", False) == "H"


def test_unreadable_atom_names_get_an_element_or_a_warning(tmp_path, capsys):
    lines = [_line("ATOM", i, name, resname, resseq, xyz, name[0])
             for i, (_r, name, resname, resseq, xyz) in enumerate(_peptide_rows(), start=1)]
    lines.append(_line("HETATM", 200, "CAA1", "LIG", 200, LIG_NEAR_ALA2))  # no element column
    lines.append(_line("HETATM", 201, "EP1", "LIG", 200, (8.282, 4.971, -0.6), "X"))  # a dummy atom
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    extract_api([str(src)], "LIG", [str(out)])
    elements = {line[12:16].strip(): line[76:78].strip() for line in out.read_text(encoding="utf-8").splitlines()
                if line[17:20] == "LIG"}
    assert (elements["CAA1"], elements["EP1"]) == ("C", "X")
    assert "1 atom(s) have no element symbol" in capsys.readouterr().err


def test_negative_residue_number_overflow_is_read(tmp_path):
    from pdb2pocket.structure_formats import read_pdb_atom_sites

    src = tmp_path / "in.pdb"
    src.write_text(
        "HETATM    1  C1  LIG B   1       5.000   5.000   5.000  1.00  0.00           C\n"
        "ATOM      2  CA  ALA A-1000       1.000   2.000   3.000  1.00  0.00           C\n",
        encoding="utf-8",
    )
    record = read_pdb_atom_sites(src)[0][1]
    assert (record.resseq, record.icode, record.x, record.y, record.z) == ("-1000", "", 1.0, 2.0, 3.0)


def test_six_digit_serial_without_shifted_columns_is_read(tmp_path):
    from pdb2pocket.structure_formats import read_pdb_atom_sites

    src = tmp_path / "in.pdb"
    src.write_text(
        "HETATM100000 O   HOH A   1       1.000   2.000   3.000  1.00  0.00           O\n"
        "HETATM100001  O   HOH A   2       4.000   5.000   6.000  1.00  0.00           O\n",
        encoding="utf-8",
    )
    records = read_pdb_atom_sites(src)[0]
    assert [(r.resname, r.chain_id, r.resseq, r.x) for r in records] == [("HOH", "A", "1", 1.0), ("HOH", "A", "2", 4.0)]


def _blank_chain_lines(with_altloc):
    rows = _peptide_rows() + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)]
    lines = []
    for i, (rec, name, resname, resseq, xyz) in enumerate(rows, start=1):
        line = _line(rec, i, name, resname, resseq, xyz, name[0], chain=" ")
        lines += _altloc_pair(line) if with_altloc and (resseq, name) == (5, "NZ") else [line]
    return lines


def test_blank_chain_frames_with_and_without_altloc_extract_together(tmp_path):
    a = tmp_path / "a.pdb"
    b = tmp_path / "b.pdb"
    a.write_text("".join(_blank_chain_lines(False)) + "END\n", encoding="utf-8")
    b.write_text("".join(_blank_chain_lines(True)) + "END\n", encoding="utf-8")
    result = extract_api([str(a), str(b)], "LIG", [str(tmp_path / "model.pdb")])
    assert result["outputs"][0] == str(tmp_path / "model.pdb")


def test_blank_chain_ion_tag_has_no_chain_separator(tmp_path):
    lines = _blank_chain_lines(False)
    lines.append(_line("HETATM", 300, "MG", " MG", 201, (8.282, 1.971, 1.0), "MG", chain=" "))
    src = tmp_path / "in.pdb"
    src.write_text("".join(lines) + "END\n", encoding="utf-8")
    result = extract_api([str(src)], "LIG,MG", [str(tmp_path / "model.pdb")])
    assert [tag for tag, _q in result["charge_summary"]["ion_charges"]] == ["201 MG"]


def _frame_cif(path, atoms, charges=()):
    """mmCIF of one ligand; atoms are (name, element, x), charges their formal charges."""
    cols = ["group_PDB", "type_symbol", "label_atom_id", "label_comp_id", "label_asym_id", "label_seq_id",
            "Cartn_x", "Cartn_y", "Cartn_z", "pdbx_formal_charge", "auth_seq_id", "auth_asym_id"]
    rows = [f"HETATM {el} {name} LIG B . {x:.3f} 0.0 0.0 {q} 1 B\n"
            for (name, el, x), q in zip(atoms, charges or ["?"] * len(atoms))]
    path.write_text("data_t\nloop_\n" + "".join(f"_atom_site.{c}\n" for c in cols) + "".join(rows), encoding="utf-8")
    return str(path)


def test_frames_that_swap_atoms_with_long_names_are_rejected(tmp_path):
    a = _frame_cif(tmp_path / "a.cif", [("CARB1", "C", 0.0), ("CARB2", "C", 1.5)])
    b = _frame_cif(tmp_path / "b.cif", [("CARB2", "C", 1.6), ("CARB1", "C", 0.1)])
    with pytest.raises(ValueError, match="Atom order mismatch"):
        extract_api([a, b], "LIG", [str(tmp_path / "model.cif")])
    same = _frame_cif(tmp_path / "c.cif", [("CARB1", "C", 0.1), ("CARB2", "C", 1.6)])
    assert extract_api([a, same], "LIG", [str(tmp_path / "model.cif")])["counts"][1]["kept_atoms"] == 2
    # A PDB input holds only four characters of a name.
    pdb = tmp_path / "d.pdb"
    pdb.write_text(_line("HETATM", 1, "CARB", "LIG", 1, (0.1, 0.0, 0.0), "C", chain="B")
                   + _line("HETATM", 2, "CARC", "LIG", 1, (1.6, 0.0, 0.0), "C", chain="B") + "END\n", encoding="utf-8")
    long = _frame_cif(tmp_path / "e.cif", [("CARB1", "C", 0.1), ("CARC1", "C", 1.6)])
    assert extract_api([long, str(pdb)], "LIG", [str(tmp_path / "model.pdb")])["counts"][1]["kept_atoms"] == 2


@pytest.mark.parametrize("name", ["model.pdb", "model.cif"])
def test_each_frame_of_a_combined_mmcif_has_its_own_formal_charges(tmp_path, name):
    a = _frame_cif(tmp_path / "a.cif", [("N1", "N", 0.0), ("O1", "O", 1.4)], ["0", "-1"])
    b = _frame_cif(tmp_path / "b.cif", [("N1", "N", 0.0), ("O1", "O", 1.4)], ["1", "?"])
    extract_api([a, b], "LIG", [str(tmp_path / name)])
    data = MMCIF2Dict(str(tmp_path / "model.cif"))
    assert data["_atom_site.pdbx_PDB_model_num"] == ["1", "1", "2", "2"]
    assert data["_atom_site.pdbx_formal_charge"] == ["0", "-1", "1", "."]


def test_a_cif_output_is_read_again_in_the_same_process(tmp_path):
    first = tmp_path / "first.cif"
    for source in (_peptide_lig(tmp_path / "in.pdb"),
                   _cif(tmp_path / "in.cif", _peptide_rows() + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)])):
        kept = extract_api([str(source)], "LIG", [str(first)])["counts"][0]["kept_atoms"]
        again = extract_api([str(first)], "LIG", [str(tmp_path / "again.pdb")], selection="radius", radius=100.0)
        assert again["counts"][0]["raw_atoms"] >= kept > 1


@pytest.mark.parametrize("selection", ["rule", "radius"])
def test_mmcif_residue_order_does_not_change_the_model(tmp_path, selection):
    rows = _peptide_rows()
    lig = [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)]
    blocks = [[r for r in rows if r[3] == n] for n in range(1, 15)]
    models = []
    for i, order in enumerate((blocks, blocks[::-1], blocks[7:] + blocks[:7])):
        src = _cif(tmp_path / f"{i}.cif", [r for block in order for r in block] + lig)
        out = tmp_path / f"model{i}.pdb"
        extract_api([str(src)], "LIG", [str(out)], selection=selection, radius=3.5)
        models.append(out.read_text(encoding="utf-8").splitlines())
    kept = [sorted(line[12:20] + line[30:54] for line in model) for model in models]
    assert kept[1] == kept[0] and kept[2] == kept[0]
    assert models[1] == models[0] and models[2] == models[0]


def test_mmcif_rows_keep_their_order_when_the_numbers_restart(tmp_path):
    from pdb2pocket.structure_formats import read_mmcif_atom_sites

    # A tag numbered 901-903 before residue 1, and two chains under one label_asym_id.
    tagged = [r[:3] + ((900 + r[3] if r[3] < 4 else r[3] - 3),) + r[4:] for r in _peptide_rows()]
    far = [r[:4] + (tuple(c + 50.0 for c in r[4]),) for r in _peptide_rows()]
    for name, rows in (("tag", tagged), ("two", _peptide_rows() + far)):
        records = read_mmcif_atom_sites(_cif(tmp_path / f"{name}.cif", rows))
        assert [(r.atom_name, r.x) for r in records] == [(r[1], pytest.approx(r[4][0])) for r in rows]


def _no_elements(path, lines):
    path.write_text("".join(line[:76].rstrip() + "\n" for line in lines) + "END\n", encoding="utf-8")
    return str(path)


def test_blank_element_columns_are_read_from_leap_names(tmp_path):
    # LEaP starts atom names in column 14 and writes no element.
    atoms = [("C1", "LIG", 1, (0.0, 0.0, 0.0)), ("CL1", "LIG", 1, (1.74, 0.0, 0.0)),
             ("BR1", "LIG", 1, (-1.2, 1.5, 0.0)), ("F1", "LIG", 1, (-0.6, -1.2, 0.0)),
             ("FE", "HEM", 2, (0.0, 0.0, 3.2)), ("NA", "HEM", 2, (0.0, 2.0, 3.2)),
             ("CA", "CA", 3, (0.0, 0.0, -3.0)), ("ZN", "ZN", 4, (0.0, -3.0, -1.0))]
    lines = [_line("ATOM", i, f" {name}", resname, resseq, xyz) for i, (name, resname, resseq, xyz) in
             enumerate(atoms, start=1)]
    out = tmp_path / "model.pdb"
    extract_api([_no_elements(tmp_path / "in.pdb", lines)], "LIG,HEM,CA,ZN", [str(out)])
    elements = [line[76:78].strip() for line in out.read_text(encoding="utf-8").splitlines() if line.startswith("ATOM")]
    assert elements == ["C", "CL", "BR", "F", "FE", "N", "CA", "ZN"]


def test_blank_element_columns_give_the_model_of_the_file_with_elements(tmp_path):
    source = _peptide_lig(tmp_path / "in.pdb")
    blank = _no_elements(tmp_path / "blank.pdb", [line for line in source.read_text(encoding="utf-8").splitlines(True)
                                                  if line.startswith(("ATOM", "HETATM"))])
    models = []
    for name, path in (("a.pdb", source), ("b.pdb", blank)):
        extract_api([str(path)], "LIG", [str(tmp_path / name)])
        models.append((tmp_path / name).read_text(encoding="utf-8"))
    assert models[0] == models[1]


def test_a_lone_altloc_label_is_normalized(tmp_path):
    line = _line("HETATM", 1, "C1", "LIG", 200, (0.0, 0.0, 0.0), "C", altloc="A")
    src = tmp_path / "in.pdb"
    src.write_text(line + _line("HETATM", 2, "O1", "LIG", 200, (1.4, 0.0, 0.0), "O") + "END\n", encoding="utf-8")
    out = tmp_path / "model.pdb"
    result = extract_api([str(src)], "LIG", [str(out)])
    assert [text[16] for text in out.read_text(encoding="utf-8").splitlines() if text.startswith("HETATM")] == [" ", " "]
    assert result["outputs"] == [str(out), str(tmp_path / "model.cif")]


_WATER_SITES = {"EPW": ["EPW"], "MW": ["MW"], "LP": ["LP1", "LP2"]}


@pytest.mark.parametrize("sites", _WATER_SITES.values(), ids=_WATER_SITES)
@pytest.mark.parametrize("form", ["pdb", "blank", "altloc", "cif"])
@pytest.mark.parametrize("selection", ["rule", "radius"])
def test_massless_water_sites_are_left_out(tmp_path, capsys, sites, form, selection):
    atoms = [("O1", "LIG", 1, (0.0, 0.0, 0.0), "O"), ("C1", "LIG", 1, (-1.4, 0.0, 0.0), "C"),
             ("O", "WAT", 2, (2.5, 0.0, 0.0), "O"), ("H1", "WAT", 2, (3.0, 0.8, 0.0), "H"),
             ("H2", "WAT", 2, (3.0, -0.8, 0.0), "H")]
    atoms += [(name, "WAT", 2, (2.6 + 0.1 * i, 0.0, 0.0), "EP") for i, name in enumerate(sites)]
    if form == "cif":
        src = _cif(tmp_path / "in.cif", [("HETATM", n, r, i, xyz, el) for n, r, i, xyz, el in atoms])
    else:
        lines = [_line("HETATM", i, f" {n}" if len(n) < 4 else n, r, num, xyz, el)
                 for i, (n, r, num, xyz, el) in enumerate(atoms, start=1)]
        if form == "altloc":
            lines[1:2] = _altloc_pair(lines[1])
        src = tmp_path / "in.pdb"
        src.write_text("".join(lines) + "END\n", encoding="utf-8")
        if form == "blank":
            _no_elements(src, lines)
    out = tmp_path / "model.pdb"
    result = extract_api([str(src)], "LIG", [str(out)], selection=selection)
    assert _coordinate_names(out) == ["O1", "C1", "O", "H1", "H2"]
    assert result["counts"] == [{"raw_atoms": 5, "kept_atoms": 5}]
    assert capsys.readouterr().out.count("massless site(s)") == 1


def _coordinate_names(path):
    return [line[12:16].strip() for line in path.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM"))]


# ---------------------------------------------------------------- reporting


def test_mmcif_frames_with_one_row_order_are_read_in_one_order(tmp_path):
    # Residues 2, 1, 3 in both files; the C-N distance is a peptide bond only in the first.
    paths = []
    for tag, shift in (("a", 0.0), ("b", 1.07)):
        rows = [("ATOM", "N", "ALA", 2, (1.33 + shift, 0.0, 0.0), "N", "A"),
                ("ATOM", "CA", "ALA", 2, (2.1 + shift, 1.2, 0.0), "C", "A"),
                ("ATOM", "CA", "ALA", 1, (-0.8, 1.2, 0.0), "C", "A"),
                ("ATOM", "C", "ALA", 1, (0.0, 0.0, 0.0), "C", "A"),
                ("ATOM", "CA", "ALA", 3, (9.0, 9.0, 9.0), "C", "A")]
        paths.append(str(_cif(tmp_path / f"{tag}.cif", rows)))
    result = extract_api(paths, "A:1,A:2,A:3", [str(tmp_path / "m.pdb")], radius=0.0, selection="radius", add_linkh=False)
    assert len(result["counts"]) == 2


def test_ent_files_and_other_encodings_are_read_like_pdb(tmp_path):
    src = _peptide_lig(tmp_path / "in.pdb")
    ent = tmp_path / "in.ent"
    ent.write_bytes(b"REMARK 1 C:\\\x91\xe5\x91\xba\n" + src.read_bytes())
    for path in (src, ent):
        extract_api([str(path)], "LIG", [str(tmp_path / f"{path.suffix[1:]}_model.pdb")])
    assert (tmp_path / "ent_model.pdb").read_text() == (tmp_path / "pdb_model.pdb").read_text()
    center = tmp_path / "ligand.ent"
    center.write_text("".join(line for line in src.read_text().splitlines(True) if " LIG " in line))
    extract_api([str(src)], str(center), [str(tmp_path / "center_model.pdb")])
    assert (tmp_path / "center_model.pdb").read_text() == (tmp_path / "pdb_model.pdb").read_text()


def test_labels_use_the_input_chain_and_numbers_for_mmcif(tmp_path, capsys):
    # The kept atom is N, so the cut stays uncapped and is reported (a kept C would get a cap H).
    src = _cif(tmp_path / "in.cif", [("HETATM", "N1", "ONE", 500, (0.0, 0.0, 0.0), "N", "B"),
                                     ("HETATM", "C2", "TWO", 501, (1.45, 0.0, 0.0), "C", "B")])
    result = extract_api([str(src)], "B:ONE:500", [str(tmp_path / "model.pdb")], radius=0.0, selection="radius")
    assert result["uncapped_boundaries"] == [{"kept": "B:ONE:500:N1", "removed": "B:TWO:501:C2", "distance": 1.45}]
    assert "Center residues matched: resseq [500]" in capsys.readouterr().out


def test_terminal_charge_log_uses_the_input_numbers_for_mmcif(tmp_path):
    rows = [(rec, name, resname, resseq + 100, xyz) for rec, name, resname, resseq, xyz in _peptide_rows()]
    src = _cif(tmp_path / "in.cif", rows)
    result = CliRunner().invoke(cli, ["-i", str(src), "-c", "A:101", "-o", str(tmp_path / "m.pdb"), "-v", "3"])
    assert result.exit_code == 0, result.output
    assert "N-terminal ammonium MET 101: +1" in result.output


def test_multi_input_warns_about_unrecognized_amino_acids(tmp_path, capsys):
    rows = _peptide_rows(rename={2: "UNL"}) + [("HETATM", "C1", "LIG", 200, LIG_NEAR_ALA2)]
    a = _write_rows(tmp_path / "a.pdb", rows)
    b = _write_rows(tmp_path / "b.pdb", rows)
    extract_api([str(a), str(b)], "LIG", [str(tmp_path / "model.pdb")])
    assert "[extract:multi] WARNING: Residue UNL 2 may be an amino acid" in capsys.readouterr().out


def test_rule_selection_count_names_its_units(tmp_path, capsys):
    extract_api([str(_peptide_lig(tmp_path / "in.pdb"))], "LIG", [str(tmp_path / "model.pdb")])
    assert "second-sphere units (residues, waters and peptide units)." in capsys.readouterr().out


def test_path_shortening_keeps_sibling_directories(tmp_path, capsys):
    base = tmp_path.resolve()
    try:
        set_base_dir(base / "job")
        echo(f"saved to {base}/job_out/model.pdb and {base}/job/model.pdb")
        set_base_dir("/")
        echo("read /data/in.pdb")
    finally:
        set_base_dir(None)
    out = capsys.readouterr().out
    assert f"saved to {base}/job_out/model.pdb and model.pdb" in out
    assert "read /data/in.pdb" in out


# ---------------------------------------------------------------- CLI


@pytest.mark.parametrize("args, code", [([], 0), (["--help"], 0), (["--version"], 0), (["--no-such-option"], 2)])
def test_api_warnings_print_after_a_silent_cli_run(tmp_path, capsys, args, code):
    src = _peptide_lig(tmp_path / "in.pdb")
    silent = ["-v", "0", *args, "-i", str(src), "-c", "LIG", "-o", str(tmp_path / "a.pdb")]
    assert CliRunner().invoke(cli, silent).exit_code == code
    extract_api([str(src)], "LIG", [str(tmp_path / "b.pdb")])
    assert "LIG: charge not set with -l" in capsys.readouterr().err


def test_version_option_prints_the_version():
    result = CliRunner().invoke(cli, ["--version"])
    assert result.exit_code == 0 and result.output == f"pdb2pocket, version {__version__}\n"


@pytest.mark.parametrize("args, reason", [
    (["-i", "in.pdb", "-c", "GPX"], "Error: Residue name 'GPX' not found in complex."),
    (["-i", "missing.pdb", "-c", "LIG"], "Error: No such file or directory: 'missing.pdb'"),
])
def test_input_errors_print_the_reason_without_a_traceback(tmp_path, monkeypatch, args, reason):
    _peptide_lig(tmp_path / "in.pdb")
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit)
    assert result.output.rstrip().splitlines()[-1] == reason
    # -v 3 keeps the exception for a traceback.
    result = CliRunner().invoke(cli, [*args, "-v", "3"])
    assert result.exit_code == 1 and isinstance(result.exception, (ValueError, OSError))


def test_max_and_min_are_short_names_of_max_atoms_and_min_atoms(tmp_path):
    src = str(_peptide_lig(tmp_path / "in.pdb"))
    for tag, names in (("long", ("--max-atoms", "--min-atoms")), ("short", ("--max", "--min"))):
        result = CliRunner().invoke(cli, ["-i", src, "-c", "LIG", "-o", str(tmp_path / f"{tag}.pdb"),
                                          names[0], "60", names[1], "40"])
        assert result.exit_code == 0 and "(range 40-60)" in result.output, result.output
    assert (tmp_path / "long.pdb").read_text() == (tmp_path / "short.pdb").read_text()


def test_help_advanced_prints_with_verbosity_zero():
    result = CliRunner().invoke(cli, ["-v", "0", "--help-advanced"])
    assert result.exit_code == 0 and result.output.startswith("Usage:")


def test_mixed_case_help_prints_no_start_header():
    result = CliRunner().invoke(cli, ["-v", "2", "--HELP"])
    assert result.exit_code == 0 and result.output.startswith("Usage:")


def test_programmatic_cli_header_shows_its_own_arguments(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["host_app.py", "--host-flag"])
    src = _peptide_lig(tmp_path / "in.pdb")
    result = CliRunner().invoke(cli, ["-i", str(src), "-c", "LIG", "-o", str(tmp_path / "m.pdb")])
    assert result.exit_code == 0
    assert "[command] pdb2pocket -i" in result.output and "host_app.py" not in result.output


def test_one_input_with_two_outputs_is_a_usage_error(tmp_path):
    src = _peptide_lig(tmp_path / "in.pdb")
    result = CliRunner().invoke(cli, ["-i", str(src), "-c", "LIG", "-o", str(tmp_path / "a.pdb"),
                                      "-o", str(tmp_path / "b.pdb")])
    assert result.exit_code == 2 and "One input takes one -o/--output path" in result.output
    assert not (tmp_path / "a.pdb").exists()


def test_default_outputs_for_inputs_with_the_same_name_do_not_collide(tmp_path, monkeypatch):
    for sub in ("reactant", "product"):
        (tmp_path / sub).mkdir()
        _peptide_lig(tmp_path / sub / "complex.pdb")
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(cli, ["-i", "reactant/complex.pdb", "product/complex.pdb", "-c", "LIG"])
    assert result.exit_code == 0, result.output
    assert (tmp_path / "model_complex_1.pdb").exists() and (tmp_path / "model_complex_2.pdb").exists()


def test_result_json_lists_every_output(tmp_path):
    outs = []
    for sub in ("r", "p"):
        (tmp_path / sub).mkdir()
        _peptide_lig(tmp_path / sub / "in.pdb")
        outs.append(str(tmp_path / sub / "model.pdb"))
    result = CliRunner().invoke(cli, ["-i", str(tmp_path / "r" / "in.pdb"), str(tmp_path / "p" / "in.pdb"),
                                      "-c", "LIG", "-o", outs[0], "-o", outs[1], "--out-json"])
    assert result.exit_code == 0, result.output
    files = json.loads((tmp_path / "r" / "result.json").read_text(encoding="utf-8"))["files"]
    assert sorted(files.values()) == sorted(outs)


def test_extract_api_rejects_an_empty_input_list(tmp_path):
    with pytest.raises(ValueError, match="at least one input"):
        extract_api([], "LIG", [str(tmp_path / "model.pdb")])
