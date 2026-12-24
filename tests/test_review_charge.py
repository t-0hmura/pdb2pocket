"""Regression tests for the v1.0.0 review: selectors, residue names and charge."""

from __future__ import annotations

import click
import pytest
from Bio import PDB
from click.testing import CliRunner

from pdb2pocket import charge as charge_module
from pdb2pocket.extract import cli, extract_api, load_structure, resolve_substrate_residues
from pdb2pocket.structure_formats import residue_auth_identity
from test_extract_boundary import _PEPTIDE, _PRO_TERMINI


# ---------------------------------------------------------------- input builders

def _rows(text=_PEPTIDE, rename=None, max_resseq=None, chain="A", segid="", dz=0.0, atom_rename=None):
    """(record, name, resname, chain, resseq, icode, xyz, element, segid) rows."""
    rows = []
    for line in text.splitlines():
        resseq, resname, name, x, y, z = line.split()
        resseq = int(resseq)
        if max_resseq is not None and resseq > max_resseq:
            continue
        name = (atom_rename or {}).get((resseq, name), name)
        rows.append(("ATOM", name, (rename or {}).get(resseq, resname), chain, resseq, "",
                     (float(x), float(y), float(z) + dz), name[0], segid))
    return rows


def _het(resname, resseq, atoms, chain="A", segid=""):
    return [("HETATM", n, resname, chain, resseq, "", xyz, el, segid) for n, el, xyz in atoms]


def _xyz(rows, resseq, name):
    return next(r[6] for r in rows if r[4] == resseq and r[1] == name)


def _write_pdb(path, rows, models=1):
    out = []
    for model in range(1, models + 1):
        if models > 1:
            out.append(f"MODEL     {model:4d}\n")
        for serial, (rec, name, resname, chain, resseq, icode, (x, y, z), el, segid) in enumerate(rows, 1):
            field = f" {name:<3}" if len(name) < 4 and len(el) == 1 else f"{name:<4}"
            out.append(f"{rec:<6}{serial:>5} {field} {resname:<4}{chain:1}{resseq:>4}{icode:1}   "
                       f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}      {segid:<4}{el:>2}  \n")
        if models > 1:
            out.append("ENDMDL\n")
    out.append("END\n")
    path.write_text("".join(out))
    return str(path)


def _write_cif(path, rows):
    cols = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
            "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x",
            "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id", "auth_comp_id",
            "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num"]
    out = ["data_test\n", "loop_\n"] + [f"_atom_site.{c}\n" for c in cols]
    for i, (rec, name, resname, chain, resseq, icode, (x, y, z), el, _) in enumerate(rows, 1):
        out.append(f"{rec} {i} {el} {name} . {resname} {chain} 1 {resseq} {icode or '?'} "
                   f"{x:.3f} {y:.3f} {z:.3f} 1.00 0.00 {resseq} {resname} {chain} {name} 1\n")
    path.write_text("".join(out) + "#\n")
    return str(path)


def _residues(path):
    """{(resname cols 18-21, resseq): [atom names]} of a model PDB."""
    out = {}
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            out.setdefault((line[17:21].strip(), int(line[22:26])), []).append(line[12:16].strip())
    return out


def _complex(tmp_path):
    """Peptide 1-14 (chain A) with SAM 200, MG 201 near ASP 3."""
    rows = _rows()
    od = _xyz(rows, 3, "OD1")
    rows += _het("SAM", 200, [("C1", "C", (od[0] - 3.0, od[1], od[2])), ("O1", "O", (od[0] - 2.8, od[1] + 0.5, od[2]))])
    rows += _het("MG", 201, [("MG", "Mg", (od[0] - 2.0, od[1] - 1.0, od[2]))])
    return rows, od


def _ids(residues):
    return [":".join(residue_auth_identity(r)) for r in residues]


# ---------------------------------------------------------------- selectors

def test_selector_lists_mix_ids_names_and_chain_names(tmp_path):
    rows, _ = _complex(tmp_path)
    path = _write_pdb(tmp_path / "c.pdb", rows)
    st = load_structure(path, "c")
    assert _ids(resolve_substrate_residues(st, "SAM,A:3")) == ["A:200::SAM", "A:3::ASP"]
    assert _ids(resolve_substrate_residues(st, "A:SAM,MG")) == ["A:200::SAM", "A:201::MG"]
    assert _ids(resolve_substrate_residues(st, "A:3,A:SAM")) == ["A:3::ASP", "A:200::SAM"]
    # Multi-input runs resolve the list the same way.
    result = extract_api([path, path], "SAM,A:3", [str(tmp_path / "m.pdb")], selection="radius")
    assert result["outputs"]


def test_digit_names_use_the_reading_that_matches_and_stop_when_both_match(tmp_path):
    rows, od = _complex(tmp_path)
    rows += _het("12A", 502, [("C1", "C", (od[0] + 6.0, od[1], od[2] + 5.0))])
    rows += _het("004", 503, [("C1", "C", (od[0] + 7.0, od[1], od[2] + 6.0))])
    st = load_structure(_write_pdb(tmp_path / "c.pdb", rows), "c")
    assert _ids(resolve_substrate_residues(st, "12A")) == ["A:502::12A"]
    assert _ids(resolve_substrate_residues(st, "A:12A")) == ["A:502::12A"]
    with pytest.raises(ValueError, match="chain:name:number.*A:004:503"):
        resolve_substrate_residues(st, "004")  # residue 4 (PRO) and residue name 004
    assert _ids(resolve_substrate_residues(st, "A:004:503")) == ["A:503::004"]


def test_selector_errors_give_examples_that_work_without_a_chain_id(tmp_path):
    rows, od = _complex(tmp_path)
    rows += _het("004", 503, [("C1", "C", (od[0] + 7.0, od[1], od[2] + 6.0))])
    rows += [r[:5] + ("A",) + r[6:] for r in _het("LIG", 100, [("C1", "C", (od[0] + 8.0, od[1], od[2] + 7.0))])]
    rows = [r[:3] + (" ",) + r[4:] for r in rows]
    st = load_structure(_write_pdb(tmp_path / "c.pdb", rows), "c")
    with pytest.raises(ValueError, match="for example '503'"):
        resolve_substrate_residues(st, "004")
    with pytest.raises(ValueError, match="for example '100A'"):
        resolve_substrate_residues(st, "100")
    assert [residue_auth_identity(r)[3] for r in resolve_substrate_residues(st, "503")] == ["004"]
    assert [residue_auth_identity(r)[3] for r in resolve_substrate_residues(st, "100A")] == ["LIG"]


def test_selector_without_insertion_code_selects_the_residue_without_one(tmp_path):
    ser = [r for r in _rows() if r[4] == 8]
    rows = [r[:2] + ("SER", "A", 60, "") + r[6:] for r in ser]
    rows += [r[:2] + ("SER", "A", 60, "A", (r[6][0] + 6, r[6][1], r[6][2])) + r[7:] for r in ser]
    rows += [r[:2] + ("SER", "A", 61, "B", (r[6][0] + 12, r[6][1], r[6][2])) + r[7:] for r in ser]
    st = load_structure(_write_pdb(tmp_path / "c.pdb", rows), "c")
    assert _ids(resolve_substrate_residues(st, "A:SER:60")) == ["A:60::SER"]
    assert _ids(resolve_substrate_residues(st, "A:60")) == ["A:60::SER"]
    assert _ids(resolve_substrate_residues(st, "A:60A")) == ["A:60:A:SER"]
    with pytest.raises(ValueError, match="A:61B SER"):
        resolve_substrate_residues(st, "A:61")


def test_selector_warning_names_the_residue_number(tmp_path, monkeypatch):
    from pdb2pocket import extract as extract_module

    warnings = []
    monkeypatch.setattr(extract_module, "_echo_warning",
                        lambda msg, *args: warnings.append(extract_module._format_echo_message(msg, *args)))
    rows = _het("SAM", 10, [("C1", "C", (0.0, 0.0, 0.0))]) + [("ATOM", "C1", "SAM", "A", 10, "", (5.0, 0.0, 0.0), "C", "")]
    st = load_structure(_write_pdb(tmp_path / "c.pdb", rows), "c")
    assert len(resolve_substrate_residues(st, "A:SAM:10")) == 2
    assert any("'A:SAM:10' matched 2 residues" in w for w in warnings)


def test_empty_selector_list_is_a_usage_error(tmp_path):
    rows, _ = _complex(tmp_path)
    path = _write_pdb(tmp_path / "c.pdb", rows)
    with pytest.raises(click.UsageError):
        resolve_substrate_residues(load_structure(path, "c"), ",")
    result = CliRunner().invoke(cli, ["-i", path, "-c", ",", "-o", str(tmp_path / "m.pdb")])
    assert result.exit_code == 2 and "names no residue" in result.output


# ---------------------------------------------------------------- charge

def _summary(path, center, tmp_path, tag, **options):
    return extract_api([path], center, [str(tmp_path / f"out_{tag}.pdb")], **options)["charge_summary"]


def test_ligand_charge_keeps_the_charge_of_mixed_case_amino_acids(tmp_path):
    rows = _rows(rename={3: "Asp"}, max_resseq=5)
    od = _xyz(rows, 3, "OD1")
    rows += _het("LIG", 200, [("C1", "C", (od[0] - 3.3, od[1], od[2])), ("O1", "O", (od[0] - 2.8, od[1] + 0.6, od[2]))])
    path = _write_pdb(tmp_path / "c.pdb", rows)
    plain = _summary(path, "LIG", tmp_path, "a")
    mapped = _summary(path, "LIG", tmp_path, "b", ligand_charge="LIG:-2")
    assert mapped["protein_charge"] == plain["protein_charge"]
    assert mapped["total_charge"] == plain["total_charge"] - 2


def _asp_ids(path):
    """Chain, number and insertion code of each ASP in a model PDB; the second segment's
    residues keep their numbers with a free insertion code."""
    return {line[21:27] for line in open(path) if line.startswith("ATOM") and line[17:20] == "ASP"}


def _two_segments(tmp_path, models):
    seg_a = _rows(max_resseq=5, chain=" ", segid="PROA")
    seg_b = _rows(max_resseq=5, chain=" ", segid="PROB", dz=6.0)
    od = _xyz(seg_a, 3, "OD1")
    lig = _het("LIG", 200, [("O1", "O", (od[0], od[1], od[2] + 3.0)), ("C1", "C", (od[0] + 1.2, od[1] + 0.6, od[2] + 3.0))],
               chain=" ", segid="LIG")
    return _write_pdb(tmp_path / f"seg{models}.pdb", seg_a + seg_b + lig, models=models)


@pytest.mark.parametrize("models", [1, 2])
def test_residues_that_differ_only_by_segid_are_kept_and_counted_apart(tmp_path, models):
    path = _two_segments(tmp_path, models)
    plain = extract_api([path], "LIG", [str(tmp_path / "a.pdb")])
    mapped = _summary(path, "LIG", tmp_path, "b", ligand_charge="LIG:0")
    assert len(_asp_ids(tmp_path / "a.pdb")) == 2
    assert plain["charge_summary"]["total_charge"] == mapped["total_charge"] == -2.0
    multi = extract_api([path, path], "LIG", [str(tmp_path / "m1.pdb"), str(tmp_path / "m2.pdb")])
    assert len(_asp_ids(tmp_path / "m1.pdb")) == 2
    assert multi["charge_summary"]["total_charge"] == -2.0


@pytest.mark.parametrize("order", ["pdb-first", "cif-first"])
def test_inputs_with_and_without_segids_select_the_same_residues(tmp_path, order):
    seg_a = _rows(max_resseq=5, segid="PROA")
    seg_b = _rows(max_resseq=5, segid="PROB", dz=6.0)
    od = _xyz(seg_a, 3, "OD1")
    lig = _het("LIG", 200, [("O1", "O", (od[0], od[1], od[2] + 3.0)), ("C1", "C", (od[0] + 1.2, od[1] + 0.6, od[2] + 3.0))],
               segid="LIG")
    pdb = _write_pdb(tmp_path / "s.pdb", seg_a + seg_b + lig)
    cif = _write_cif(tmp_path / "s.cif", seg_a + seg_b + lig)
    inputs = [pdb, cif] if order == "pdb-first" else [cif, pdb]
    result = extract_api(inputs, "LIG", [str(tmp_path / "m1.pdb"), str(tmp_path / "m2.pdb")])
    assert len(_asp_ids(tmp_path / "m1.pdb")) == len(_asp_ids(tmp_path / "m2.pdb")) == 2
    assert result["charge_summary"]["total_charge"] == -2.0


def test_per_resname_charges_list_residues_whose_charges_differ(tmp_path):
    rows = _rows(max_resseq=5)
    od = _xyz(rows, 3, "OD1")
    rows += _het("SAM", 10, [("C1", "C", (od[0] - 3.3, od[1], od[2])), ("O1", "O", (od[0] - 2.9, od[1] + 0.6, od[2]))])
    rows += _het("SAM", 20, [("C1", "C", (od[0] - 6.0, od[1], od[2])), ("O1", "O", (od[0] - 5.6, od[1] + 0.6, od[2] + 0.5))])
    summary = _summary(_write_pdb(tmp_path / "c.pdb", rows), "A:SAM:10", tmp_path, "m", ligand_charge="1")
    assert summary["ligand_total_charge"] == 1.0
    assert summary["unknown_residue_charges"] == {"A:10 SAM": 1.0, "A:20 SAM": 0.0}


def test_messages_name_only_what_pdb2pocket_offers(tmp_path, monkeypatch):
    warnings = []
    monkeypatch.setattr(charge_module, "_echo_warning",
                        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)))
    rows, _ = _complex(tmp_path)
    path = _write_pdb(tmp_path / "c.pdb", rows)
    _summary(path, "A:SAM", tmp_path, "m", ligand_charge="FOO:-1")
    assert warnings and not any("-q" in w for w in warnings)
    # An atom whose element Bio.PDB cannot assign.
    monkeypatch.setattr(PDB.Atom.Atom, "_assign_element", lambda self, element: "")
    with pytest.raises(ValueError, match="Element symbols are missing") as err:
        load_structure(path, "c")
    assert "pdb2reaction" not in str(err.value)


def _pro_rows(rename=None, atom_rename=None):
    return _rows(_PRO_TERMINI, rename=rename, atom_rename=atom_rename)


def _with_od1(rows):  # residue-1 PRO -> HYP ring
    cg = _xyz(rows, 1, "CG")
    i = next(k for k, r in enumerate(rows) if r[4] == 1 and r[1] == "CG")
    rows.insert(i + 1, rows[i][:1] + ("OD1",) + rows[i][2:6] + ((cg[0] + 0.9, cg[1] - 0.2, cg[2] + 1.1), "O", ""))
    return rows


def test_nhyp_counts_its_n_terminal_charge(tmp_path):
    hyp = _summary(_write_pdb(tmp_path / "h.pdb", _with_od1(_pro_rows({1: "HYP"}))), "A:1", tmp_path, "h")
    nhyp = _summary(_write_pdb(tmp_path / "n.pdb", _with_od1(_pro_rows({1: "NHYP"}))), "A:1", tmp_path, "n")
    assert hyp["total_charge"] == nhyp["total_charge"] == 1.0


@pytest.mark.parametrize("selection", ["rule", "radius"])
def test_generic_terminal_names_read_the_same_from_pdb_and_mmcif(tmp_path, selection):
    rows = _pro_rows({1: "NTER", 3: "CTER"})
    pdb = _summary(_write_pdb(tmp_path / "t.pdb", rows), "A:3", tmp_path, "p", selection=selection)
    cif = _summary(_write_cif(tmp_path / "t.cif", rows), "A:3", tmp_path, "c", selection=selection)
    assert pdb["total_charge"] == cif["total_charge"] == -1.0  # CTER center keeps its carboxylate
    assert "OXT" in _residues(tmp_path / "out_p.pdb")[("CTER", 3)]
    # A CTER kept only for its side chain loses the carboxylate and its charge.
    cg = _xyz(rows, 3, "CG")
    rows += _het("LIG", 200, [("C1", "C", (cg[0] + 2.0, cg[1] - 1.5, cg[2] - 1.0))])
    pdb = _summary(_write_pdb(tmp_path / "s.pdb", rows), "LIG", tmp_path, "sp", selection=selection)
    cif = _summary(_write_cif(tmp_path / "s.cif", rows), "LIG", tmp_path, "sc", selection=selection)
    assert "OXT" not in _residues(tmp_path / "out_sp.pdb")[("CTER", 3)]
    assert pdb["total_charge"] == cif["total_charge"] == 0.0


def test_amber_terminal_names_are_written_as_the_input_had_them(tmp_path):
    path = _write_pdb(tmp_path / "t.pdb", _pro_rows({1: "NPRO", 3: "CPRO"}))
    extract_api([path], "A:1,A:3", [str(tmp_path / "m.pdb")], selection="radius", radius=0.0)
    names = {line[17:21] for line in open(tmp_path / "m.pdb") if line.startswith("ATOM")}
    assert names == {"NPRO", "ALA ", "CPRO"}


def test_charmm_n_terminal_hydrogens_count_the_terminal_charge(tmp_path):
    amber = _summary(_write_pdb(tmp_path / "a.pdb", _rows(max_resseq=3)), "A:MET:1", tmp_path, "a")
    ht = {(1, "H1"): "HT1", (1, "H2"): "HT2", (1, "H3"): "HT3"}
    charmm = _summary(_write_pdb(tmp_path / "c.pdb", _rows(max_resseq=3, atom_rename=ht)), "A:MET:1", tmp_path, "c")
    assert charmm["total_charge"] == amber["total_charge"] == 0.0  # MET NH3+ (+1), ASP 3 (-1)
    pro = _summary(_write_pdb(tmp_path / "p.pdb", _pro_rows(atom_rename={(1, "H2"): "HN1", (1, "H3"): "HN2"})),
                   "A:1", tmp_path, "p")
    assert pro["total_charge"] == 1.0


def _coords(path):
    return [line[30:54] for line in open(path) if line.startswith(("ATOM", "HETATM"))]


@pytest.mark.parametrize("selection", ["rule", "radius"])
@pytest.mark.parametrize("center", ["A:1,A:14", "A:2", "A:13"])
def test_charmm_terminal_names_give_the_amber_model(tmp_path, selection, center):
    charmm_names = {(1, "H1"): "HT1", (1, "H2"): "HT2", (1, "H3"): "HT3", (14, "O"): "OT1", (14, "OXT"): "OT2"}
    amber = _summary(_write_pdb(tmp_path / "a.pdb", _rows()), center, tmp_path, "a", selection=selection)
    charmm = _summary(_write_pdb(tmp_path / "c.pdb", _rows(atom_rename=charmm_names)), center, tmp_path, "c",
                      selection=selection)
    assert charmm["total_charge"] == amber["total_charge"]
    assert _coords(tmp_path / "out_c.pdb") == _coords(tmp_path / "out_a.pdb")


@pytest.mark.parametrize("selection", ["rule", "radius"])
@pytest.mark.parametrize("center", ["A:1,A:14", "A:1"])
def test_openmm_n_terminal_hydrogen_names_give_the_amber_model(tmp_path, selection, center):
    # OpenMM and PDBFixer name the three hydrogens of NH3+ H, H2 and H3.
    amber = _summary(_write_pdb(tmp_path / "a.pdb", _rows()), center, tmp_path, "a", selection=selection)
    openmm = _summary(_write_pdb(tmp_path / "o.pdb", _rows(atom_rename={(1, "H1"): "H"})), center, tmp_path, "o",
                      selection=selection)
    assert openmm["total_charge"] == amber["total_charge"]
    assert (("MET", 1, 1) in openmm["terminal_corrections"]) == (("MET", 1, 1) in amber["terminal_corrections"])
    assert _coords(tmp_path / "out_o.pdb") == _coords(tmp_path / "out_a.pdb")


@pytest.mark.parametrize("selection", ["rule", "radius"])
@pytest.mark.parametrize("n_inputs", [1, 2])
def test_a_residue_without_atoms_in_the_model_carries_no_charge(tmp_path, selection, n_inputs):
    # GLU 12 has main-chain atoms only (unresolved side chain); truncation removes them all.
    rows = [r for r in _rows() if r[4] != 12 or r[1] in {"N", "CA", "C", "O"}]
    rows += _het("LIG", 200, [("C1", "C", (60.0, 60.0, 60.0))])
    paths = [_write_pdb(tmp_path / f"{i}.pdb", rows) for i in range(n_inputs)]
    out = tmp_path / "model.pdb"
    result = extract_api(paths, "LIG", [str(out)], selected_resn="A:12", selection=selection)
    assert set(_residues(out)) == {("LIG", 200)}
    assert result["charge_summary"]["total_charge"] == 0.0


_HIS = [("N", "N", (0.0, 1.4, 0.0)), ("H", "H", (-0.9, 1.8, 0.0)), ("CA", "C", (0.0, 0.0, 0.0)),
        ("HA", "H", (-0.5, -0.4, -0.9)), ("CB", "C", (1.5, -0.4, 0.0)), ("CG", "C", (2.0, -1.8, 0.0)),
        ("ND1", "N", (1.3, -2.9, 0.0)), ("HD1", "H", (0.3, -2.9, 0.0)), ("CD2", "C", (3.3, -2.2, 0.0)),
        ("HD2", "H", (4.2, -1.6, 0.0)), ("CE1", "C", (2.1, -4.0, 0.0)), ("HE1", "H", (1.8, -5.0, 0.0)),
        ("NE2", "N", (3.3, -3.6, 0.0)), ("HE2", "H", (4.1, -4.2, 0.0)), ("C", "C", (-0.7, -0.5, 1.2)),
        ("O", "O", (-1.5, 0.2, 1.8))]


def test_his_with_h_on_both_ring_n_warns_and_counts_by_name(tmp_path, monkeypatch):
    warnings = []
    monkeypatch.setattr(charge_module, "_echo_warning",
                        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)))
    rows = [("ATOM", n, "HIS", "A", 50, "", xyz, el, "") for n, el, xyz in _HIS]
    summary = _summary(_write_pdb(tmp_path / "h.pdb", rows), "A:50", tmp_path, "h")
    assert summary["total_charge"] == 0.0
    assert warnings == ["[extract] A:50 HIS has HD1 and HE2; counted 0 by its name (HIP counts +1)."]


def test_d_his_with_h_on_both_ring_n_warns(tmp_path, monkeypatch):
    warnings = []
    monkeypatch.setattr(charge_module, "_echo_warning",
                        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)))
    rows = [("ATOM", n, "DHI", "A", 50, "", xyz, el, "") for n, el, xyz in _HIS]
    path = _write_pdb(tmp_path / "h.pdb", rows)
    assert _summary(path, "A:50", tmp_path, "h")["total_charge"] == 0.0
    assert warnings == ["[extract] A:50 DHI has HD1 and HE2; counted 0 by its name "
                        "(--modified-residue 'DHI:1' counts +1)."]
    warnings.clear()
    assert _summary(path, "A:50", tmp_path, "m", modified_residue="DHI:1")["total_charge"] == 1.0
    assert not any("HD1 and HE2" in w for w in warnings)


_CYS_THIOLATE = [("N", "N", (-0.5, 1.4, 0.0)), ("H", "H", (-1.5, 1.5, 0.0)), ("CA", "C", (0.0, 0.0, 0.0)),
                 ("HA", "H", (-0.5, -0.4, -0.9)), ("CB", "C", (1.5, -0.4, 0.0)), ("HB2", "H", (1.6, -1.5, 0.0)),
                 ("HB3", "H", (2.0, 0.0, -0.9)), ("SG", "S", (2.3, 0.2, 1.5)), ("C", "C", (-0.7, -0.5, 1.2)),
                 ("O", "O", (-1.5, 0.2, 1.8))]


def _charge_warnings(monkeypatch):
    warnings = []
    monkeypatch.setattr(charge_module, "_echo_warning",
                        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)))
    return warnings


@pytest.mark.parametrize("change, warned", [
    ({}, True),                                        # thiolate on a zinc ion
    ({"metal": ("HEM", "FE", "FE")}, True),            # on a heme Fe
    ({"extra": [("HG", "H", (3.5, 0.0, 1.4))]}, False),  # thiol
    ({"extra": [("1HG", "H", (3.5, 0.0, 1.4))]}, False),
    ({"resname": "CYM"}, False),
    ({"shift": 1.0}, False),                           # 3.3 angstrom from the metal
    ({"shift": 0.6}, False),                           # 2.9 angstrom: a bond to Pb, not to Zn
    ({"shift": 0.6, "metal": ("PB", "PB", "PB")}, True),
    ({"no_h": True}, False),                           # a structure without hydrogens
])
def test_cys_without_hg_on_a_metal_warns_and_counts_by_name(tmp_path, monkeypatch, change, warned):
    warnings = _charge_warnings(monkeypatch)
    resname = change.get("resname", "CYS")
    atoms = [a for a in _CYS_THIOLATE + change.get("extra", []) if not (change.get("no_h") and a[1] == "H")]
    metal_resname, metal, element = change.get("metal", ("ZN", "ZN", "ZN"))
    rows = [("ATOM", n, resname, "A", 50, "", xyz, el, "") for n, el, xyz in atoms]
    rows += _het(metal_resname, 90, [(metal, element, (2.3, 0.2, 3.8 + change.get("shift", 0.0)))])
    summary = _summary(_write_pdb(tmp_path / "c.pdb", rows), "A:50", tmp_path, "c")
    assert summary["protein_charge"] == (-1.0 if resname == "CYM" else 0.0)
    message = "[extract] A:50 CYS has no HG and binds a metal; counted 0 by its name (CYM counts -1)."
    assert (message in warnings) is warned


def test_ace_with_methyl_hydrogens_named_like_an_n_terminus_is_neutral(tmp_path):
    first = _rows(max_resseq=1)
    n = _xyz(first, 1, "N")
    cap = [("CH3", "C", (-1.5, 0.6, 0.0)), ("C", "C", (-1.33, 0.0, 0.0)), ("O", "O", (-1.7, -1.1, 0.0)),
           ("H1", "H", (-2.5, 0.3, 0.0)), ("H2", "H", (-1.4, 1.2, 0.9)), ("H3", "H", (-1.4, 1.2, -0.9))]
    rows = [("ATOM", name, "ACE", "A", 0, "", tuple(a + b for a, b in zip(n, xyz)), el, "") for name, el, xyz in cap]
    rows += _rows(max_resseq=3)
    path = _write_pdb(tmp_path / "ace.pdb", rows)
    for selection in ({}, {"selection": "radius", "radius": 0.0}):
        summary = _summary(path, "A:0,A:1", tmp_path, "ace", **selection)
        assert not [c for c in summary["terminal_corrections"] if c[0] == "ACE"], selection


@pytest.mark.parametrize("ligand_charge, unset", [
    (None, "SAM, GPP"), ("SAM:1", "GPP"), ("SAM:1,GPP:0", None), ("-2", None)])
def test_ligands_without_a_charge_are_named_in_a_warning(tmp_path, monkeypatch, ligand_charge, unset):
    warnings = _charge_warnings(monkeypatch)
    rows = _het("SAM", 1, [("C1", "C", (0.0, 0.0, 0.0))]) + _het("GPP", 2, [("C1", "C", (3.0, 0.0, 0.0))])
    rows += _het("ZN", 3, [("ZN", "ZN", (0.0, 5.0, 0.0))]) + _het("HOH", 4, [("O", "O", (0.0, 0.0, 5.0))])
    _summary(_write_pdb(tmp_path / "c.pdb", rows), "SAM,GPP,ZN,A:4", tmp_path, "c", ligand_charge=ligand_charge)
    assert warnings == ([f"[extract] {unset}: charge not set with -l; counted 0."] if unset else [])


# ---------------------------------------------------------------- residue names

def test_long_and_mixed_case_residue_names_are_read_in_full(tmp_path):
    base = _rows(max_resseq=5)
    od = _xyz(base, 3, "OD1")
    lig = _het("LIG", 200, [("C1", "C", (od[0] - 3.3, od[1], od[2])), ("O1", "O", (od[0] - 2.9, od[1] + 0.6, od[2]))])
    # A 5-character modified amino acid is truncated like any amino acid and keeps its charge.
    rows = [r[:2] + (("A1AAA" if r[4] == 3 else r[2]),) + r[3:] for r in base]
    path = _write_cif(tmp_path / "mod.cif", rows + lig)
    summary = _summary(path, "LIG", tmp_path, "mod", modified_residue="A1AAA:-1")
    assert "N" not in _residues(tmp_path / "out_mod.pdb")[("A1A", 3)]
    assert summary["protein_charge"] == 0.0  # MET NH3+ (+1), A1AAA (-1)
    # 5-character ligands that start like ALA / HOH are ligands.
    near = [("N", "N", (od[0] - 5.5, od[1] - 1.0, od[2] + 1.5)), ("CA", "C", (od[0] - 6.0, od[1], od[2])),
            ("C", "C", (od[0] - 7.4, od[1], od[2] + 0.5)), ("O", "O", (od[0] - 8.0, od[1] + 1.0, od[2] + 0.5))]
    path = _write_cif(tmp_path / "lig.cif", base + lig + _het("ALA01", 210, near) +
                      _het("HOH01", 211, [("C1", "C", (od[0] - 3.0, od[1] - 2.5, od[2]))]))
    extract_api([path], "LIG", [str(tmp_path / "lig_model.pdb")], include_h2o=False)
    model = _residues(tmp_path / "lig_model.pdb")
    assert set(model[("ALA", 7)]) == {"N", "CA", "C", "O"} and ("HOH", 8) in model
    # A mixed-case metal center is a metal: a water 2.5 A away is selected.
    rows = base + _het("Mg", 300, [("MG", "Mg", (40.0, 40.0, 40.0))]) + _het("HOH", 400, [("O", "O", (42.5, 40.0, 40.0))])
    extract_api([_write_pdb(tmp_path / "mg.pdb", rows)], "Mg", [str(tmp_path / "mg_model.pdb")])
    assert ("HOH", 400) in _residues(tmp_path / "mg_model.pdb")
