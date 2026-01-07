# pdb2pocket
## Automated binding‑pocket (active site) extractor for QM/MM and Cluster model for protein–substrate complexes.
![overview](https://github.com/user-attachments/assets/d539741a-fc74-4639-8cde-121349025d52)

It selects residues around a given substrate, applies **biochemically aware truncation** (side‑chain or backbone removal with special handling for **PRO** and **Cys–Cys disulfides**), and can **add link hydrogens** for severed bonds. Designed for **QM/MM**, **ML/MM**, and **Cluster model** generation.

---

## Features

- **Radius‑based residue inclusion** around a substrate (atom‑wise within `--radius` Å).
- Optional **hetero‑atom–to–hetero‑atom** proximity rule (`--radius_het2het`) to capture likely electrostatics/H‑bond partners while ignoring C/H contacts.
- **Biochemically sensible truncation**:
  - Isolated residues → pure **side‑chain** (remove N/CA/C/O and their H\*).
  - Continuous peptide stretches keep **internal backbone**, remove **terminal caps** only.
  - Global `--exclude_backbone` option to delete the main chain for all **non‑substrate** amino acids (with PRO/HYP safeguards).
- **Proline safeguards**:
  - If a selected **PRO** is not N‑terminal, the **immediately preceding amino acid** is auto‑included.
  - For that neighbor, **CA is always kept**; with backbone exclusion on, **C and O/OXT** are kept to preserve the peptide bond into **PRO–N**.
- **Disulfide bridges**: if any selected **CYS/CYX** has an **SG** within ≤ **2.5 Å** of another, the **partner Cys** is auto‑included.
- **Water handling**: include waters by default; `--include_H2O false` to drop.
- **Link hydrogens** (`--add_linkH`): carbon‑only link‑H placed along cut‑bond directions at **1.09 Å** (C–H), appended as a contiguous `HETATM` block after a **TER**.  
  *Multi‑structure:* link‑H **targets & ordering** are enforced to be identical across models (coordinates remain model‑specific).
- **Charge summary logging**: computes and logs total **protein**, **ligand/unknown**, and **ion** charges for the pocket; supports `--ligand_charge` to assign a net charge to unknown residues.

## Quick start

```bash
# 1) Install (from GitHub)
pip install git+https://github.com/t-0hmura/pdb2pocket.git

# 2) Extract an active site around the substrate (PDB file)
pdb2pocket -i complex.pdb -c substrate.pdb -o pocket.pdb \
           -r 6.0 --radius_het2het 6.0 \
           --include_H2O true --exclude_backbone true --add_linkH true
```

## Installation

```bash
pip install git+https://github.com/t-0hmura/pdb2pocket.git
```
This installs the `pdb2pocket` CLI entry point.

## Requirements

- Python **≥ 3.10**
- **Biopython ≥ 1.80**
- **NumPy**

`pip install` will resolve these automatically from the package metadata.

## CLI usage

```
Usage:
    # Single structure
    pdb2pocket -i complex.pdb -c substrate.pdb [-o pocket.pdb] \
               [-r 2.6] [--radius_het2het 2.6] \
               [--include_H2O true|false] [--exclude_backbone true|false] \
               [--add_linkH true|false] [--selected_resn '123,124'] \
               [--ligand_charge Q_OR_MAP] [-v]

    # -c also accepts residue‑ID lists (insertion codes allowed)
    pdb2pocket -i complex.pdb -c '123,124'
    pdb2pocket -i complex.pdb -c 'A:123,B:456'
    # e.g., '123A' or 'A:123A' for insertion codes
    # Residue-name list (selects all matches, with a warning)
    pdb2pocket -i complex.pdb -c 'GPP,SAM'

    # Multiple structures → single multi‑MODEL output
    pdb2pocket -i complex1.pdb complex2.pdb [complex3.pdb ...] -c substrate_spec \
               -o pocket_multi.pdb [other options...] [--ligand_charge Q_OR_MAP]

    # Multiple structures → per‑structure single‑model outputs
    pdb2pocket -i complex1.pdb complex2.pdb [complex3.pdb ...] -c substrate_spec \
               -o out1.pdb out2.pdb [out3.pdb ...] [other options...] [--ligand_charge Q_OR_MAP]

**Note:** Hyphenated flag aliases such as `--radius-het2het`, `--include-H2O`, and `--add-linkH` are accepted.
```

**Arguments**

| Flag | Name | Type | Default | Description |
|---|---|---|---|---|
| `-i`, `--input` | `complex_pdb` | path(s) | **required** | Protein–substrate **complex** PDB(s). If multiple are given, they must have identical atom counts and ordering. |
| `-c`, `--center` | `substrate_spec` | path or string | **required** | Either a **PDB path** containing exactly the substrate residue(s), or a comma/space‑separated list of residue IDs (see [Substrate specification](#substrate-specification)). |
| `-o`, `--output` | `output_pdb` | path(s) | `pocket.pdb` | Provide **one** path to write a **multi‑MODEL** PDB; or provide **N** paths where **N == number of inputs** to write **N single‑model PDBs** (one per input, in order). |

**Options**

| Flag | Type | Default | Effect |
|---|---:|---:|---|
| `-r`, `--radius` | float (Å) | `2.6` | Include any residue with **any atom** within this cutoff from a substrate atom. |
| `--radius_het2het` | float (Å) | `0` (off; independent of `--radius`) | Additional inclusion based on **substrate–protein hetero‑atom** proximity (non‑C/H on both sides). |
| `--include_H2O` | bool | `true` | Include explicit waters (`HOH`, `WAT`, `TIP3`, `SOL`). |
| `--exclude_backbone` | bool | `true` | Delete main‑chain atoms (N, H\*, CA, HA\*, C, O) from every **non‑substrate** amino‑acid. **PRO/HYP** keep N, CA, HA, H\*. |
| `--add_linkH` | bool | `true` | Add **carbon‑only** link hydrogens at 1.09 Å for cut bonds; if any are added, insert a `TER` and then a contiguous `HL`/`LKH` HETATM block. |
| `--selected_resn` | string | *(none)* | Comma/space‑separated residue IDs to **force‑include** (chain/insertion allowed, e.g., `'123,124'`, `'A:123,B:456'`, `'123A'`, `'A:123A'`). In multi‑structure mode, these are **OR‑unified** across models. |
| `--ligand_charge` | number or map | *(none)* | Either a **total** charge for unknown residues (preferring unknown substrate), or a per‑resname mapping like `GPP:-3,SAM:1`. (Affects the **charge summary**; does not modify the structure.) |
| `-v`, `--verbose` | flag | off | INFO‑level logging (default WARNING). |

## Substrate specification

You can provide the substrate **either** as (1) a **PDB file**, (2) a **residue‑ID list**, or (3) a **residue‑name list**.

1) **PDB path mode** (`-c substrate.pdb`)

- The file must contain **only** the substrate residue(s) with **exact atom coordinates** as in the complex (tolerance ± **1e‑3 Å**).
- Coordinates are matched atom‑wise; this is robust if you cut the substrate directly out of the same `complex.pdb` you pass with `-i`.
- If a residue fails to match, you will see:  
  `Exact match not found for substrate residue <...>`

2) **Residue‑ID list mode** (`-c 'A:123, B:456A, 789'`)

- Accepts comma and/or space separation.
- **Format:** `123` | `123A` | `A:123` | `A:123A` (insertion codes allowed).
- If the **chain** is omitted, the residue number is matched **across all chains**.
- If the **insertion code** is omitted, any insertion code for that number is accepted.
- When a pattern matches **multiple residues** (e.g., same resseq in multiple chains), **all** are treated as substrate centers.

3) **Residue‑name list mode** (`-c 'GPP,SAM'`)

- Accepts comma and/or space separation.
- All residues whose `resname` matches any listed token are treated as substrate centers.
- If a name matches multiple residues, a warning is logged and **all** matches are used.

## Selection & truncation rules (algorithm)

### Residue inclusion
- **Atom‑centric radius**: Any residue with **any atom** within `--radius` Å of **any substrate atom** is included.
- **Hetero‑to‑hetero radius**: Apply `--radius_het2het` to **substrate hetero atoms** (non‑C/H) against **protein hetero atoms** (non‑C/H) only. This is **independent** of `--radius` and helps include functional partners even when the overall atom cloud is farther away.
- **Waters**: `--include_H2O true` (default) includes crystallographic/explicit waters. Set to `false` to exclude.
- **Backbone‑contact context (when `--exclude_backbone false`)**: if a selected residue’s **backbone atom** (N, H\*, CA, HA\*, C, O, OXT) contacts the substrate within either cutoff, include its **peptide‑adjacent** N‑side and C‑side neighbors (C–N ≤ 1.9 Å). If a true terminus, keep the respective cap atoms (N/H\* or C/O/OXT).

### Disulfide augmentation
- For any selected **CYS/CYX** with **SG–SG ≤ 2.5 Å**, the **partner cysteine** is auto‑included to preserve disulfide chemistry.

### Proline adjacency (N‑side neighbor inclusion)
- If a selected **PRO** is not N‑terminal, the **immediately preceding amino acid** is auto‑included (non‑amino records are skipped).
- For that neighbor:
  - **CA is always kept** (independent of `--exclude_backbone`).
  - When `--exclude_backbone true`, **C** and **O/OXT** are also kept to **preserve the peptide bond** into PRO–N.

### Truncation strategy
- **Isolated residues** (no neighboring selected residues in the same chain): trim to **pure side‑chain**. Delete backbone atoms `{N, CA, C, O, OXT, H/H1‑3, HN, HA/HA2/HA3}`.  
  **Exception:** **PRO/HYP** keep `N`, `CA`, `HA`, `H*` to preserve the ring.
- **Continuous peptide stretches** keep their **internal backbone**; only **terminal caps** are removed (N‑cap: `N`/`H*`; C‑cap: `C`/`O`/`OXT`).  
  With `--exclude_backbone true` (default), remove main‑chain atoms for all **non‑substrate** amino acids, except the **PRO/HYP** retention and the **PRO‑adjacency preservation** above.

### Link‑H placement for cut bonds (`--add_linkH`)
- Carbon‑only link hydrogens are placed along the **cut bond direction** at **1.09 Å**:
  - Normal residues: check cuts **CB→CA**, **CA→N**, **CA→C**.
  - **PRO/HYP**: **CA→C** only.
- A link‑H is created **only if** the **parent atom is Carbon** and is **present** in the output while the partner is **removed** by truncation.
- If any link‑H are added, they are appended **after a TER** as a contiguous `HETATM` block with atom name **`HL`** and residue name **`LKH`**.

## Multi‑structure mode

- Accept **multiple input PDBs** (they must have **identical atom counts and ordering**). Residue selection is performed per structure, then the **union** of selected residues is applied to all models.
- Disulfides, PRO‑adjacency, and (when enabled) backbone‑contact neighbor augmentation are also **OR‑unified** so that the **pocket topology** is consistent across the ensemble.
- **Outputs**:
  - Provide **one** output path → a **single multi‑MODEL PDB** is written (one MODEL per input).
  - Provide **N** output paths where **N == number of inputs** → **N single‑model PDBs** are written, one per input (in the corresponding order).
- **Link‑H across models:** link‑H **targets and ordering** are enforced to be **identical across models**; coordinates are model‑specific.

## Output format

- The pocket is written as a standard **PDB** file.
- If `--add_linkH true` and any link‑H were created:
  1. The main structure is written (without trailing `END`),
  2. A single `TER` line is inserted,
  3. A contiguous `HETATM` block is appended for **HL/LKH** atoms,
  4. A terminal `END` line is written.
- Link‑H **serials** continue from the maximum serial in the main block. Each `HL` is put in chain `L`, one pseudo‑residue per H (resseq `1..N`).

## Charge summary & `--ligand_charge`

- The tool computes a concise **charge summary** for the pocket on the **first input structure** (in multi‑structure runs) and logs:
  - Net **protein** charge (amino‑acids),
  - Net **ligand/unknown** charge (non‑amino, non‑ion residues) determined by `--ligand_charge Q`,
  - Per‑ion charges and **net ion** charge,
  - **Total** pocket charge.

## Python API

Programmatic access is available via a convenience wrapper that builds the argument namespace for you.

```python
from pdb2pocket import pdb2pocket_api

result = pdb2pocket_api(
    complex_pdb=['complex.pdb'],          # one or more PDBs
    center='A:123, A:124',                # or a substrate PDB path
    output=['pocket.pdb'],                # one path -> multi-MODEL if multiple inputs
    radius=2.6,
    radius_het2het=0.0,
    include_H2O=True,
    exclude_backbone=True,
    add_linkH=True,
    selected_resn='',
    ligand_charge=None,
    verbose=False,
)
print(result.keys())  # -> dict with 'outputs', 'counts', 'charge_summary'
```

The lower‑level entry point `pdb2pocket(args: argparse.Namespace | None = None, api=False)` is also available. When `api=True`, both functions return:

```python
{
  "outputs": [".../pocket.pdb", ...],
  "counts": [{"raw_atoms": int, "kept_atoms": int}, ...],  # per model
  "charge_summary": {
      "total_charge": float,
      "protein_charge": float,
      "ligand_total_charge": float,
      "ion_total_charge": float,
      "ion_charges": [(str_tag, float), ...]
  }
}
```

## Examples

**Minimal (residue IDs):**
```bash
pdb2pocket -i complex.pdb -c '123'
```

**Using a substrate PDB file (exact atom coordinates):**
```bash
pdb2pocket -i complex.pdb -c substrate_only.pdb
```

**Larger pocket:**
```bash
pdb2pocket -i complex.pdb -c '450' -r 10.0
```

**Larger pocket with electrostatic partners (keep waters, add link‑H):**
```bash
pdb2pocket -i complex.pdb -c 'B:450' -o pocket_6A.pdb \
           -r 6.0 --radius_het2het 6.0 \
           --include_H2O true --add_linkH true
```

**Backbone‑free side‑chain model (except PRO/HYP safeguards):**
```bash
pdb2pocket -i complex.pdb -c '123' -o pocket_sidechain_only.pdb \
           --exclude_backbone true --add_linkH true
```

**Exclude waters entirely:**
```bash
pdb2pocket -i complex.pdb -c 'A:123A' --include_H2O false
```

**Multi‑structure → multi‑MODEL output:**
```bash
pdb2pocket -i complex1.pdb complex2.pdb -c 'A:123' -o pocket_multi.pdb \
           -r 4.0 --radius_het2het 3.0 --include_H2O true
```

**Multi‑structure → per‑structure outputs:**
```bash
pdb2pocket -i complex1.pdb complex2.pdb complex3.pdb -c substrate.pdb \
           -o pocket1.pdb pocket2.pdb pocket3.pdb --add_linkH true
```

**Assign a total charge to unknown residues (affects only the charge summary):**
```bash
pdb2pocket -i complex.pdb -c 'A:450' --ligand_charge -1
```

## Tips, gotchas & troubleshooting

- **“Exact match not found …”**  
  When using `-c substrate.pdb`, the coordinates must match the complex **exactly (±1e‑3 Å)**. Make sure the substrate is cut **from the same complex** you pass as `-i`. Otherwise, prefer the **residue‑ID mode**.
- **Multiple matches in residue‑ID mode**  
  If you omit the chain (e.g. `-c '123'`) and multiple chains have residue 123, **all** such residues become centers. Specify `A:123` to target a single chain.
- **AltLocs / occupancies**  
  The current implementation does not resolve alternate locations; Biopython will parse them as separate atom states. If your structure has extensive altlocs, pre‑clean to a single state (e.g. highest occupancy) before running.
- **Insertion codes**  
  Use `123A` or `A:123A` as needed. Continuous‑segment detection for truncation uses **integer residue numbers**; the presence of insertion codes does not fragment segments with the same integer index.
- **Non‑standard residue names**  
  Amino‑acid detection uses an extended set (see code `AMINO_ACIDS`). If your modified residue isn’t recognized, it will be treated as a **hetero**. Add the name in code if you need amino‑acid behavior.
- **Disulfide distance**  
  The disulfide partner search uses **SG–SG ≤ 2.5 Å**. Adjust in code (`DISULFIDE_CUTOFF`) if your dataset uses different conventions.
- **Coordinate chemistry sanity**  
  Link‑H are added **only from carbon parents**. If you disable link‑H, ensure your downstream QM/MM setup uses appropriate capping.
- **Defaults note**  
  `--radius_het2het` is **off** by default (`0`). Passing `0` is interpreted internally as a minimal non‑zero radius (0.001 Å) to allow stable searches; functionally it behaves as “off” for practical selection.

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
`pdb2pocket` is available under a MIT License.
