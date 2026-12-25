# pdb2pocket

pdb2pocket cuts an active-site model out of a protein–substrate complex in PDB or mmCIF format, for use as the QM or ML region of a cluster-model, QM/MM or ML/MM calculation. It chooses residues by contact rules within an atom budget (300 atoms by default), trims each residue to the atoms that take part, caps the cut bonds with hydrogens and reports the charge of the model.

![overview](https://github.com/user-attachments/assets/d539741a-fc74-4639-8cde-121349025d52)

## Quick start

```bash
pip install pdb2pocket
pdb2pocket -i complex.pdb -c 'SAM,GPP,MG' -l 'SAM:1,GPP:-3' -o model.pdb
```

`-c` names the centers: the substrate, cofactors, metal ions and any residue that must be in the model. `-l` gives the charges of residues that are neither amino acids nor ions. The run writes `model.pdb` and prints the number of atoms, the total charge and the residues it removed or added to fit the atom budget.

> **Note:** The default 300-atom limit keeps the model small enough for QM or QM/MM re-optimization after an MLIP or ML/MM calculation. With a large substrate, this limit can remove first-sphere residues (listed in the log). For MLIP- or ML/MM-only calculations, increase it to `--max 500` or `--max 800` (or `--max 1000` if computing resources allow).

pdb2pocket needs Python 3.11 or later; `pip` also installs NumPy, Biopython and Click.

## How residues are chosen

### `--selection rule` (default)

1. The first sphere holds the residues with a heavy atom within 3.5 Å of a heavy atom of a center, and the waters whose O is within 3.2 Å of an N or O of a center or coordinates a metal center.
2. The second sphere adds the residues that form a salt bridge (charged groups within 4.0 Å) with the side chain of a first-sphere residue, residues and waters that coordinate a selected metal ion (N, O or S within 2.8 Å, or within the distance in the table below), and then the residues and waters hydrogen-bonded to the centers or to the side chains and waters chosen so far (an N, O or S within 3.2 Å of their N or O). The charged groups are the side chains of Asp, Glu, Lys and Arg (L and D), of CYM, TYM, SEP, TPO, PTR, CSD, OCS, KCX, CGU and MLY, and of His (L and D) with H on both ring N (or with no H atoms), and, for the partner, a C-terminal carboxylate.
3. Asp, Glu, Lys, Arg and His (L and D) in any protonation state, other amino acids with a nonzero charge (for example CYM or SEP), charged ions and a C-terminal group that forms a salt bridge are chargeable. Any other first-sphere residue is polar when its side chain has an N, O or S within 3.2 Å of an N or O of a center, or an N, O or S coordinating a metal center or another selected metal ion, and nonpolar otherwise. Waters and the other second-sphere residues are polar.
4. Amino acids keep the side chain from CB on; PRO and HYP keep their ring, and AIB keeps its CA, which carries two methyl groups. The main chain is kept only as peptide units, CA, C and O of one residue with N, H and CA of the next. A main-chain atom within 3.5 Å of a center keeps the unit on its side (N the unit with the residue before, C and O the unit with the residue after, CA the side of the nearer of its N and C); these units are first sphere, polar when one of their N or O is within 3.2 Å of an N or O of a center or coordinates a metal center. A main-chain N or O among the hydrogen-bond partners of step 2 keeps the unit that holds it, as a second-sphere polar unit. At a chain end the residue keeps its terminal group instead. A residue kept only for a peptide unit has no side chain and counts as neutral, apart from a kept terminal group; ACE, NME and NHE caps count as main chain, and a unit that reaches one keeps it whole. An amino-acid center keeps its main chain through the peptide units of its neighbors, whose main chain touches it; these are first-sphere units, and when the atom budget removes them the log names the center whose main chain was cut.
5. The model, cap hydrogens included, has at most `--max-atoms` atoms. Above that, residues, waters and peptide units are removed in this order: second-sphere nonpolar, second-sphere polar, first-sphere nonpolar, second-sphere chargeable, first-sphere polar, first-sphere chargeable; within each group the one farthest from the centers goes first. A removed unit that a kept residue brings back (a disulfide partner or a `--selected-resn` residue) stays in the model and is not listed as removed. The centers and `--selected-resn` are never removed, and the run stops with an error when they alone exceed `--max-atoms`.
6. With `--min-atoms`, residues are added, also after removals, until the model reaches that size without exceeding `--max-atoms`: first residues and waters hydrogen-bonded to the selection (a side-chain or water N or O within 3.2 Å of a kept N or O), nearest to the centers first, then the residues nearest to the centers. Adding stops at the first residue that would take the model over `--max-atoms`.

The log lists every residue, water or peptide unit removed or added, with its group and its distance from the centers.

These metals form longer bonds and use a longer coordination distance than 2.8 Å:

| Metal | Distance (Å) |
|---|---|
| Sr²⁺, Pb²⁺ | 3.0 |
| K⁺, Ba²⁺, Ra²⁺ | 3.2 |
| Rb⁺, Cs⁺, Tl⁺ | 3.5 |

### `--selection radius`

Residues with any atom within `-r` (default 2.6 Å; `-r 0` turns this off) of a center atom are selected, and a residue selected through a main-chain atom brings the residues peptide-bonded to it; `--radius-het2het` adds residues with an atom other than C or H (deuterium counts as H) within that distance of a center atom other than C or H. Selected residues joined by peptide bonds keep the main chain between them and are cut at CA at both ends; a residue without a selected neighbor keeps its side chain from CB on. `--exclude-backbone` removes the main chain of every amino acid (AIB keeps its CA) except between centers joined by peptide bonds; a main-chain atom within `-r` then does not select its residue, except the ring N, CA and HA of PRO, HYP and DPR. This selection is based on that of `pdb2reaction extract` 0.10.0. `-r`, `--radius-het2het` and `--exclude-backbone` are rejected with `--selection rule`, and `--max-atoms` and `--min-atoms` with `--selection radius`.

### In both selections

- A selected CYS whose SG is within 2.5 Å of another SG brings its partner.
- A selected PRO, HYP or DPR brings the residue before it, which keeps CA, C and O for the peptide bond into the ring N, and with `--selection radius` also its side chain (an ACE cap is kept whole); a PRO, HYP or DPR brought this way brings the residue before it too.
- Each carbon whose bonded partner was removed gets a hydrogen at 1.09 Å along the cut bond. The caps follow a `TER` line as `HETATM` records with atom name `HL`, residue name `LKH` and chain `L`. `--no-add-linkh` leaves them out.
- Waters (`HOH`, `WAT`, `H2O`, `DOD`, `TIP`, `TIP3`, `SOL`) are selected unless `--no-include-h2o` is given. The massless sites of four- and five-point waters are left out.

## Centers

`-c` accepts:

- a PDB or mmCIF file that contains only the center residues, with the coordinates of the complex (matched to 0.001 Å);
- residue IDs: `'123'`, `'123A'`, `'A:123'`, `'A:123A'` (without a chain, every chain matches; without an insertion code, only the residue without one);
- residue names: `'GPP,SAM'` (every match);
- residue names in one chain: `'A:SAM'`, or one residue: `'A:SAM:123'`.

One list can mix these forms, for example `'SAM,A:123'`. A token that is both a residue number and a residue name, such as `004`, selects the one that exists; when both exist, write it as `'A:004:503'`.

`--selected-resn` takes the same IDs and names and adds those residues to the model without selecting around them. They are cut like other residues, so a GLY without a selected neighbor keeps no atoms; a warning names it.

## Inputs and outputs

- Inputs can be PDB or mmCIF (`.cif`, `.mmcif`). For mmCIF input, and for PDB input with numbers that overflow the PDB columns or repeat (as in MD numbering wrapped at 10000), residues that differ only by segid, altlocs, several MODELs or repeated atom names, a `.cif` file with the original chain and residue IDs is written next to each output PDB (`model.pdb` gives `model.cif`, other names get `.cif` appended; none for a model without atoms). An `-o` path ending in `.cif` or `.mmcif` is written as mmCIF.
- Several inputs (for example frames of one trajectory, or a reactant and a product) must have the same atoms in the same order, and they share one selection. With `--selection rule`, the rules are applied to every input and the results are merged (a residue that is first sphere in any input takes its first-sphere group); the atom budget is checked on the first input, with the disulfide partners and the residues before PRO or HYP that any input brings. One `-o` path writes a multi-model PDB; one path per input writes one file each. Without `-o`, inputs `x.pdb` and `y.pdb` give `model_x.pdb` and `model_y.pdb`, and inputs that share a file name are numbered (`model_x_1.pdb`, `model_x_2.pdb`). One input takes one `-o` path.
- `--out-json` writes `result.json`, and a copy named `summary.json`, next to the first output.

## Charge

Amino acids take their usual charges (e.g., ASP −1, LYS +1, HIP +1), ions their formal charges, and all other residues default to 0 with a warning unless `-l` sets them. A total charge such as `-l -2` is distributed over the residues that are neither amino acids nor ions (over the centers among them, if any), whereas `-l 'GPP:-3,SAM:1'` assigns charges by residue name. `--modified-residue 'SEP:-2,HD1'` treats the listed residues as amino acids with the given charges (0 when omitted). A residue named HIS, HID, HIE or DHI with hydrogens on both ring nitrogens (HD1 and HE2) counts as 0 by its name, with a warning; HIP counts as +1, and `--modified-residue 'DHI:1'` sets DHI to +1. A metal-binding CYS without HG counts as 0 by its name, with a warning; CYM counts as −1. The charge is summed over the first input.

## Options

| Option | Default | Meaning |
|---|---|---|
| `-i`, `--input` | required | Complex PDB or mmCIF file(s) |
| `-c`, `--center` | required | Centers (see [Centers](#centers)) |
| `-o`, `--output` | `model.pdb` (one input), `model_<input name>.pdb` (several) | Output path(s); `.cif` or `.mmcif` writes mmCIF |
| `--selection` | `rule` | `rule` or `radius` |
| `--max-atoms`, `--max` | `300` | Maximum atoms in the model, including cap hydrogens (`rule`) |
| `--min-atoms`, `--min` | `0` | Minimum atoms in the model (`rule`) |
| `-r`, `--radius` | `2.6` | Cutoff in Å around center atoms (`radius`) |
| `--radius-het2het` | `0` (off) | Cutoff in Å between atoms other than C and H (`radius`) |
| `--exclude-backbone` | off | Remove the main chain of amino acids (`radius`) |
| `--include-h2o` / `--no-include-h2o` | include | Waters |
| `--add-linkh` / `--no-add-linkh` | add | Cap hydrogens |
| `--selected-resn` | none | Residues to add without selecting around them |
| `--modified-residue` | none | Residue names to treat as amino acids, with charges |
| `-l`, `--ligand-charge` | none | Total charge or per-name charges of the other residues |
| `--out-json` | off | Write `result.json` |
| `-v`, `--verbose` | `2` | Console output, 0 (silent) to 3 (everything) |

`pdb2pocket --help-advanced` shows every option.

## Python API

```python
from pdb2pocket import extract_api

result = extract_api(["complex.pdb"], "SAM,GPP,MG", ["model.pdb"],
                     ligand_charge="SAM:1,GPP:-3", max_atoms=300)
print(result["charge_summary"]["total_charge"])
```

`extract_api` takes the options above as keyword arguments (`selection`, `max_atoms`, `min_atoms`, `radius`, `radius_het2het`, `include_h2o`, `exclude_backbone`, `add_linkh`, `selected_resn`, `modified_residue`, `ligand_charge`) and returns a dict with `outputs`, `counts` (atoms before and after truncation, per model), `charge_summary`, `n_link_hydrogens` and `uncapped_boundaries`.

## Citation

If you find this work helpful for your research, please cite:

```bibtex
@software{pdb2pocket,
  title        = {pdb2pocket: Automated binding‑pocket (active site) extractor for QM/MM and Cluster model for protein–substrate complexes.},
  author       = {Ohmura, T.},
  year         = {2025},
  url          = {https://github.com/t-0hmura/pdb2pocket}
}
```

## License

pdb2pocket is available under the MIT License.
