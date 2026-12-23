"""Regression tests for the cap-hydrogen, truncation and radius-selection review findings (1.0.1)."""

from __future__ import annotations

import argparse

import numpy as np
import pytest
from Bio import PDB
from Bio.PDB.mmcifio import MMCIFIO

from pdb2pocket.extract import extract, extract_api
from test_extract_boundary import _PEPTIDE, _atom_line


def _rows(rename=None, skip=(), keep=None):
    """[record, name, resname, resseq, xyz, element] rows of the test peptide."""
    rows = []
    for row in _PEPTIDE.splitlines():
        resseq, resname, name, x, y, z = row.split()
        resseq = int(resseq)
        if (keep is not None and resseq not in keep) or (resseq, name) in skip:
            continue
        rows.append(["ATOM", name, (rename or {}).get(resseq, resname), resseq,
                     np.array([float(x), float(y), float(z)]), name[0]])
    return rows


def _xyz(rows, resseq, name):
    return next(r[4] for r in rows if r[3] == resseq and r[1] == name)


def _beyond(origin, start, dist):
    """The point ``dist`` from ``origin`` on the line from ``start`` through ``origin``."""
    v = origin - start
    return origin + v / np.linalg.norm(v) * dist


def _write(path, rows):
    path.write_text("".join(_atom_line(rec, i, name, resname, resseq, tuple(xyz), el)
                            for i, (rec, name, resname, resseq, xyz, el) in enumerate(rows, start=1))
                    + "END\n", encoding="utf-8")
    return path


def _lig(xyz, name="C1", element="C"):
    return ["HETATM", name, "LIG", 200, np.asarray(xyz, dtype=float), element]


def _model(path):
    """{(resname, resseq): {atom names}} without cap hydrogens."""
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() != "LKH":
            out.setdefault((line[17:20].strip(), int(line[22:26])), set()).add(line[12:16].strip())
    return out


def _run(tmp_path, rows, center, n_inputs=1, **options):
    paths = [_write(tmp_path / f"in{i}.pdb", rows) for i in range(n_inputs)]
    output = tmp_path / "model.pdb"
    result = extract_api([str(p) for p in paths], center, [str(output)], **options)
    return _model(output), result


# --- every kept carbon bonded to a removed atom gets a cap hydrogen -------------------

def _aib():
    rows = _rows(rename={2: "AIB"}, keep={1, 2, 3, 4, 5}, skip={(2, "HA")})
    ca, ha = _xyz(rows, 2, "CA"), _xyz(_rows(keep={2}), 2, "HA")
    for r in rows:
        if r[3] == 2 and r[1] == "CB":
            r[1] = "CB1"
    cb2 = ca + (ha - ca) / np.linalg.norm(ha - ca) * 1.53
    rows.append(["ATOM", "CB2", "AIB", 2, cb2, "C"])
    return rows + [_lig(_beyond(cb2, ca, 3.0))], {}


def _pca():
    rows = _rows(rename={4: "PCA"}, keep={4, 5, 6, 7}, skip={(4, "HD2"), (4, "HD3")})
    ring = np.mean([_xyz(rows, 4, n) for n in ("N", "CA", "CB", "CG", "CD")], axis=0)
    rows.insert(2, ["ATOM", "OE", "PCA", 4, _beyond(_xyz(rows, 4, "CD"), ring, 1.23), "O"])
    return rows + [_lig(_beyond(_xyz(rows, 4, "CG"), _xyz(rows, 4, "CA"), 3.0))], {}


def _sar():
    gly = {r[1]: r[4] for r in _rows(keep={6})}
    rows = _rows(rename={6: "SAR"}, keep={4, 5, 6, 7, 8}, skip={(6, "H")})
    cn = gly["N"] + (gly["H"] - gly["N"]) / np.linalg.norm(gly["H"] - gly["N"]) * 1.46
    rows.append(["ATOM", "CN", "SAR", 6, cn, "C"])
    return rows + [_lig(_beyond(cn, gly["N"], 3.0))], {}


def _nme():
    lys = {r[1]: r[4] for r in _rows(keep={14})}
    c3 = lys["CA"]

    def h(direction):
        return c3 + (direction - c3) / np.linalg.norm(direction - c3) * 1.09

    rows = _rows(keep={10, 11, 12, 13}) + [
        ["ATOM", "N", "NME", 14, lys["N"], "N"], ["ATOM", "H", "NME", 14, lys["H"], "H"],
        ["ATOM", "CH3", "NME", 14, c3, "C"], ["ATOM", "HH31", "NME", 14, lys["HA"], "H"],
        ["ATOM", "HH32", "NME", 14, h(lys["CB"]), "H"], ["ATOM", "HH33", "NME", 14, h(lys["C"]), "H"],
    ]
    return rows + [_lig(_beyond(c3, lys["N"], 2.2))], {"selection": "radius"}


def _chain(selection):
    def chain():
        rows = [["HETATM", "C1", f"SB{i + 1}", 300 + i,
                 np.array([i * 1.26, (i % 2) * 0.86, 0.0]) + 30.0, "C"] for i in range(4)]
        return rows, {"selection": selection}
    return chain


@pytest.mark.parametrize(
    ("build", "center", "n_caps"),
    [(_aib, "LIG", 2), (_pca, "LIG", 2), (_sar, "LIG", 1), (_nme, "LIG", 1),
     (_chain("radius"), "SB1", 1), (_chain("rule"), "SB1", 1)],
    ids=["AIB", "PCA", "SAR", "NME-radius", "between-residues-radius", "between-residues-rule"],
)
def test_kept_carbon_bonded_to_a_removed_atom_gets_a_cap_hydrogen(tmp_path, build, center, n_caps):
    rows, options = build()
    _, result = _run(tmp_path, rows, center, **options)
    assert result["uncapped_boundaries"] == []
    assert result["n_link_hydrogens"] == n_caps


@pytest.mark.parametrize("options", [{}, {"selection": "radius", "radius": 3.2, "exclude_backbone": True}],
                         ids=["rule", "radius"])
@pytest.mark.parametrize("n_inputs", [1, 2])
def test_aib_keeps_the_ca_between_its_two_methyl_carbons(tmp_path, options, n_inputs):
    model, result = _run(tmp_path, _aib()[0], "LIG", n_inputs=n_inputs, **options)
    assert {a for a in model[("AIB", 2)] if not a.startswith("H")} == {"CA", "CB1", "CB2"}
    text = (tmp_path / "model.pdb").read_text(encoding="utf-8").split("ENDMDL")[0]
    caps = [np.array([float(line[k:k + 8]) for k in (30, 38, 46)])
            for line in text.splitlines() if line[17:20] == "LKH"]
    assert len(caps) == result["n_link_hydrogens"] == 2
    assert np.linalg.norm(caps[0] - caps[1]) > 1.5


def test_frames_with_different_cut_bonds_are_written_without_caps(tmp_path):
    paths = [str(_write(tmp_path / f"{i}.pdb", [_lig((0.0, 0.0, 0.0)),
                                                ["HETATM", "S1", "FRA", 2, np.array([x, 0.0, 0.0]), "S"]]))
             for i, x in enumerate((1.82, 2.20))]
    options = dict(selection="radius", radius=0.0)
    result = extract_api(paths, "LIG", [str(tmp_path / "model.pdb")], add_linkh=False, **options)
    assert result["n_link_hydrogens"] == 0 and [c["kept_atoms"] for c in result["counts"]] == [1, 1]
    with pytest.raises(RuntimeError, match="link-H targets/order differ"):
        extract_api(paths, "LIG", [str(tmp_path / "model.pdb")], **options)


def test_d_proline_keeps_its_ring_and_brings_the_residue_before_it(tmp_path):
    rows = _rows(rename={4: "DPR"}, keep={2, 3, 4, 5, 6})
    rows.append(_lig(_beyond(_xyz(rows, 4, "CG"), _xyz(rows, 4, "CA"), 3.0)))
    model, result = _run(tmp_path, rows, "LIG")
    assert {"N", "CA", "CB", "CG", "CD"} <= model[("DPR", 4)]
    assert {"CA", "C", "O"} <= model[("ASP", 3)]
    assert result["uncapped_boundaries"] == []


# --- an ACE cap keeps its carbonyl -----------------------------------------------------

def _ace_rows(site):
    met = {r[1]: r[4] for r in _rows(keep={1})}
    ch3 = met["CA"]

    def h(direction):
        return ch3 + (direction - ch3) / np.linalg.norm(direction - ch3) * 1.09

    ace = [["ATOM", "CH3", "ACE", 1, ch3, "C"], ["ATOM", "HH31", "ACE", 1, met["HA"], "H"],
           ["ATOM", "HH32", "ACE", 1, h(met["N"]), "H"], ["ATOM", "HH33", "ACE", 1, h(met["CB"]), "H"],
           ["ATOM", "C", "ACE", 1, met["C"], "C"], ["ATOM", "O", "ACE", 1, met["O"], "O"]]
    lig = _beyond(ch3, met["C"], 2.2) if site == "methyl" else np.array([40.0, 40.0, 40.0])
    return ace + _rows(keep={2, 3, 4, 5}) + [_lig(lig)]


@pytest.mark.parametrize(
    ("site", "options"),
    [("methyl", {"selection": "radius"}), ("far", {"selected_resn": "A:ACE:1"})],
    ids=["radius-contact", "rule-selected-resn"],
)
def test_ace_cap_keeps_its_carbonyl(tmp_path, site, options):
    model, result = _run(tmp_path, _ace_rows(site), "LIG", **options)
    assert model[("ACE", 1)] == {"CH3", "HH31", "HH32", "HH33", "C", "O"}
    assert result["uncapped_boundaries"] == []


# --- residues that truncation empties ----------------------------------------------------

@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize("selection", ["rule", "radius"])
def test_selected_residue_left_without_atoms_is_named(tmp_path, capsys, selection, n_inputs):
    rows = _rows() + [_lig((40.0, 40.0, 40.0))]
    _run(tmp_path, rows, "A:LIG", n_inputs=n_inputs, selected_resn="A:GLY:6", selection=selection)
    err = capsys.readouterr().err
    assert "--selected-resn residue(s) A:GLY:6 keep no atoms" in err


@pytest.mark.parametrize(
    "options",
    [{"max_atoms": 10}, {"selection": "radius", "radius": 0.0}],
    ids=["rule-max-atoms", "radius-r0"],
)
def test_emptied_glycine_center_with_mmcif_input_does_not_crash(tmp_path, capsys, options):
    pdb = _write(tmp_path / "in.pdb", _rows())
    io = MMCIFIO()
    io.set_structure(PDB.PDBParser(QUIET=True).get_structure("s", str(pdb)))
    cif = tmp_path / "in.cif"
    io.save(str(cif))
    output = tmp_path / "model.pdb"
    result = extract_api([str(cif)], "A:GLY:6", [str(output)], **options)
    assert result["counts"][0]["kept_atoms"] == 0
    assert output.exists() and not (tmp_path / "model.cif").exists()
    assert "A:GLY:6" in capsys.readouterr().err


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_emptied_model_written_as_mmcif_is_an_mmcif_file(tmp_path, n_inputs):
    paths = [str(_write(tmp_path / f"in{i}.pdb", _rows())) for i in range(n_inputs)]
    output = tmp_path / "model.cif"
    result = extract_api(paths, "A:GLY:6", [str(output)], max_atoms=10)
    assert result["counts"][0]["kept_atoms"] == 0
    assert output.read_text(encoding="utf-8").startswith("data_")


# --- radius selection ----------------------------------------------------------------------

@pytest.mark.parametrize("n_inputs", [1, 2])
def test_radius_het2het_counts_deuterium_as_hydrogen(tmp_path, n_inputs):
    ow = np.array([3.8, 0.0, 0.0])
    rows = [_lig((-1.43, 0.0, 0.0)), _lig((0.0, 0.0, 0.0), "O1", "O"),
            ["HETATM", "O", "DOD", 301, ow, "O"],
            ["HETATM", "D1", "DOD", 301, np.array([2.84, 0.0, 0.0]), "D"],
            ["HETATM", "D2", "DOD", 301, ow + np.array([0.24, 0.93, 0.0]), "D"]]
    model, _ = _run(tmp_path, rows, "LIG", n_inputs=n_inputs, selection="radius",
                    radius=2.0, radius_het2het=3.2)
    assert ("DOD", 301) not in model


def test_exclude_backbone_selects_proline_touched_at_its_ring_ca_hydrogen(tmp_path):
    rows = _rows()
    ca, ha = _xyz(rows, 4, "CA"), _xyz(rows, 4, "HA")
    rows.append(_lig(ca + (ha - ca) / np.linalg.norm(ha - ca) * 2.9))
    model, _ = _run(tmp_path, rows, "LIG", selection="radius", exclude_backbone=True)
    assert {"N", "CA", "CB", "CG", "CD"} <= model[("PRO", 4)]


def test_zero_radius_disables_radius_selection_and_keeps_the_namespace(tmp_path):
    rows = [["HETATM", "C1", "ONE", 1, np.zeros(3), "C"],
            ["HETATM", "O1", "ONE", 1, np.array([1.2, 0.0, 0.0]), "O"],
            ["HETATM", "C2", "TWO", 2, np.zeros(3), "C"]]
    source = _write(tmp_path / "in.pdb", rows)
    ns = argparse.Namespace(
        complex_pdb=[str(source)], substrate_pdb="A:ONE:1", output_pdb=[str(tmp_path / "model.pdb")],
        radius=0.0, radius_het2het=0.0, include_h2o=True, exclude_backbone=False, add_linkh=True,
        selected_resn="", modified_residue="", ligand_charge=None, verbose=False, selection="radius",
    )
    extract(ns, api=True)
    assert set(_model(tmp_path / "model.pdb")) == {("ONE", 1)}
    assert (ns.radius, ns.radius_het2het) == (0.0, 0.0)


@pytest.mark.parametrize("selection", ["rule", "radius"])
def test_carbonyl_carbon_before_an_unlisted_residue_gets_a_cap_hydrogen(tmp_path, selection):
    # CSO is not in the residue table (its charge needs --modified-residue), so ALA 2 ends
    # at its C; the cut ALA 2 C - CSO 3 N gets a cap H on the carbon.
    rows = _rows(rename={3: "CSO"})
    rows.append(_lig(_beyond(_xyz(rows, 2, "O"), _xyz(rows, 2, "C"), 2.4)))
    model, result = _run(tmp_path, rows, "LIG", selection=selection)
    assert ("CSO", 3) not in model and {"C", "O"} <= model[("ALA", 2)]
    assert result["uncapped_boundaries"] == []


def _cyx_rows():
    """ASP 3 -> CYX 3 (CG -> SG) and a CYX 20 whose SG is 2.04 A from it; center at PRO 4."""
    rows = _rows(rename={3: "CYX"}, skip={(3, "OD1"), (3, "OD2")})
    cb3 = _xyz(rows, 3, "CB")
    for r in rows:
        if r[3] == 3 and r[1] == "CG":
            r[1], r[5], r[4] = "SG", "S", cb3 + (r[4] - cb3) / np.linalg.norm(r[4] - cb3) * 1.82
    sg3 = _xyz(rows, 3, "SG")
    others = np.array([r[4] for r in rows if (r[3], r[1]) != (3, "SG")])
    # SG-SG direction at about 105 degrees to CB-SG, as far from every other atom as possible
    k = np.arange(400) + 0.5
    phi, theta = np.arccos(1 - 2 * k / 400), np.pi * (1 + 5 ** 0.5) * k
    dirs = np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)
    to_cb = (cb3 - sg3) / np.linalg.norm(cb3 - sg3)
    dirs = dirs[np.abs(dirs @ to_cb - np.cos(np.radians(105))) < 0.1]
    clearance = [np.linalg.norm(others - (sg3 + d * 3.0), axis=1).min() for d in dirs]
    u = dirs[int(np.argmax(clearance))]
    sg20 = sg3 + u * 2.04
    ca20 = sg20 + u * 3.35
    rows += [["ATOM", "N", "CYX", 20, ca20 + np.array([-1.46, 0.0, 0.0]), "N"],
             ["ATOM", "CA", "CYX", 20, ca20, "C"], ["ATOM", "CB", "CYX", 20, sg20 + u * 1.82, "C"],
             ["ATOM", "SG", "CYX", 20, sg20, "S"], ["ATOM", "C", "CYX", 20, ca20 + u * 1.52, "C"],
             ["ATOM", "O", "CYX", 20, ca20 + u * 2.75, "O"]]
    return rows + [_lig(_beyond(_xyz(rows, 4, "CG"), _xyz(rows, 4, "CA"), 3.0))]


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_disulfide_partner_of_a_proline_neighbor_is_added(tmp_path, n_inputs):
    model, result = _run(tmp_path, _cyx_rows(), "LIG", n_inputs=n_inputs, selection="radius")
    assert "SG" in model[("CYX", 3)] and "SG" in model[("CYX", 20)]
    assert result["uncapped_boundaries"] == []


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_proline_after_proline_brings_the_residue_before_both(tmp_path, n_inputs):
    rows = _rows(rename={3: "PRO"}, skip={(3, "OD1"), (3, "OD2"), (3, "H")})
    n3, h3 = _xyz(rows, 3, "N"), _xyz(_rows(keep={3}), 3, "H")
    rows.append(["ATOM", "CD", "PRO", 3, n3 + (h3 - n3) / np.linalg.norm(h3 - n3) * 1.47, "C"])
    rows.sort(key=lambda r: r[3])
    rows.append(_lig(_beyond(_xyz(rows, 4, "CG"), _xyz(rows, 4, "CA"), 3.0)))
    model, result = _run(tmp_path, rows, "LIG", n_inputs=n_inputs, selection="radius")
    assert {"CA", "C", "O"} <= model[("ALA", 2)]
    assert result["uncapped_boundaries"] == []
