"""CPU regressions for structure preparation and extraction."""

import os
from concurrent.futures import ThreadPoolExecutor
from threading import Event, current_thread

import numpy as np
import pytest
from click import UsageError
from click.testing import CliRunner

from pdb2pocket import extract
from pdb2pocket.extract import cli


def _atom(serial, name, x, *, residue="LIG", element="C"):
    return (
        f"HETATM{serial:5d} {name:^4s} {residue:>3s} A   1    "
        f"{x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {element:>2s}\n"
    )


def test_parallel_extract_residue_charges_are_local(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0, residue="ZZZ") + "END\n")
    select = extract.select_residues
    first_entered, second_entered, first_done = Event(), Event(), Event()

    def synchronized_select(*args, **kwargs):
        if current_thread().name.startswith("first"):
            first_entered.set()
            assert second_entered.wait(5)
        else:
            second_entered.set()
            assert first_done.wait(5)
        return select(*args, **kwargs)

    def charge(name, value):
        result = extract.extract_api(
            [str(source)], "ZZZ", [str(tmp_path / f"{name}.pdb")],
            modified_residue=f"ZZZ:{value}", add_linkh=False, selection="radius",
        )
        return result["charge_summary"]["total_charge"]

    monkeypatch.setattr(extract, "select_residues", synchronized_select)
    # Isolate the baseline leak from the rest of the suite.
    from pdb2pocket import charge as charge_mod

    table = extract.AMINO_ACIDS.copy()
    monkeypatch.setattr(extract, "AMINO_ACIDS", table)
    monkeypatch.setattr(charge_mod, "AMINO_ACIDS", table)
    with ThreadPoolExecutor(1, thread_name_prefix="first") as first, ThreadPoolExecutor(
        1, thread_name_prefix="second"
    ) as second:
        first_task = first.submit(charge, "first", 1)
        assert first_entered.wait(5)
        second_task = second.submit(charge, "second", 2)
        try:
            first_charge = first_task.result(timeout=8)
        finally:
            first_done.set()
        second_charge = second_task.result(timeout=8)

    assert (first_charge, second_charge, extract.AMINO_ACIDS.get("ZZZ")) == (1, 2, None)


@pytest.mark.parametrize("input_count", [1, 2])
def test_bad_extract_charge_preserves_outputs(tmp_path, input_count):
    sources = [tmp_path / f"input{i}.pdb" for i in range(input_count)]
    outputs = [tmp_path / f"out{i}.pdb" for i in range(input_count)]
    for source in sources:
        source.write_text(_atom(1, "C1", 1.0) + "END\n")
    for output in outputs:
        output.write_bytes(b"previous PDB\n")
        output.with_suffix(".cif").write_bytes(b"previous CIF\n")

    args = ["-c", "LIG", "-l", "LIG:bad", "--selection", "radius"]
    for source in sources:
        args.extend(["-i", str(source)])
    for output in outputs:
        args.extend(["-o", str(output)])
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2, result.output
    for output in outputs:
        assert output.read_bytes() == b"previous PDB\n"
        assert output.with_suffix(".cif").read_bytes() == b"previous CIF\n"


@pytest.mark.parametrize("alias", ["same", "symlink", "hardlink"])
@pytest.mark.parametrize("protected", ["input", "center"])
def test_extract_rejects_output_aliases(tmp_path, alias, protected):
    content = _atom(1, "C1", 1.0) + "END\n"
    source = tmp_path / "input.pdb"
    source.write_text(content)
    center = tmp_path / "center.pdb"
    center.write_text(content)
    original = source if protected == "input" else center
    destination = tmp_path / "out.pdb"
    if alias == "same":
        destination = original
    elif alias == "symlink":
        destination.symlink_to(original)
    else:
        os.link(original, destination)

    args = ["-i", str(source), "-c", str(center), "-o", str(destination)]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2
    assert "aliases extract output" in result.output
    with pytest.raises(UsageError, match="aliases extract output"):
        extract.extract_api([str(source)], str(center), [str(destination)])
    assert original.read_text() == content


def test_extract_protects_cif_companion_input(tmp_path):
    from pdb2pocket.structure_formats import (
        CoordinateTemplate, read_pdb_atom_sites, write_mmcif_frames,
    )

    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    records, _ = read_pdb_atom_sites(source)
    template = CoordinateTemplate(tuple(records), source, "pdb", "center")
    center = tmp_path / "center.cif"
    write_mmcif_frames([np.array([[1., 0., 0.]])], template, center)
    previous = center.read_bytes()

    with pytest.raises(UsageError, match="aliases extract output"):
        extract.extract_api([str(source)], str(center), [str(center.with_suffix(".pdb"))])
    assert center.read_bytes() == previous
    assert not center.with_suffix(".pdb").exists()
