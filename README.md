# Dipole calculation from XSF charge density (water example)

MATLAB code for computing the electronic, ionic, and total electric dipole moments of a periodic cell from an XSF charge-density grid. The sample is a PWmat calculation of water in a vacuum box.

> **Status:** research code accompanying a manuscript in preparation. Please keep the repository private until the manuscript/group IP review is complete. No license has been chosen yet; add a `LICENSE` before making the repository public.

## Repository layout

```text
.
├── isolated_dipole.m       # main function: reads XSF and computes dipoles
├── testdip.m               # example driver for the water_scf sample
├── z_valence_sg15.txt      # SG15 valence-electron counts (element Z → count)
├── .gitignore
└── water_scf/
    ├── etot.input          # PWmat SCF input (example)
    ├── final.config        # final atomic geometry (example)
    ├── slurm.sh            # PWmat job submission template
    ├── OUT.FERMI
    ├── OUT.QDIV
    ├── REPORT
    └── OUT.RHO.xsf         # 3D charge density on a grid; 17.3 MB; sample input
```

`OUT.RHO` (raw PWmat density, 11.3 MB) is intentionally **not** included; it is a generated binary output and is listed in `.gitignore`. The XSF file is included because `testdip.m` needs it to reproduce the example.

## Quick start

Requirements: MATLAB (base; uses `textscan`, `isosurface`, `patch`, `nexttile`). No Python or external MATLAB toolbox is required for the example.

1. Open MATLAB and change the current folder to the repository root (the folder containing `isolated_dipole.m` and `testdip.m`).
2. Run:

```matlab
testdip
```

The sample calls:

```matlab
[dip_value,dip_tot,dip_e,dip_Z,Ne] = isolated_dipole( ...
    './water_scf/OUT.RHO.xsf', [0 0.8 0.16331], 1, 2457.12357817531, 1, 0.5);
```

For a headless/numerical-only run, set `plot_set = 0` in `testdip.m`:

```matlab
[dip_value,dip_tot,dip_e,dip_Z,Ne] = isolated_dipole( ...
    './water_scf/OUT.RHO.xsf', [0 0.8 0.16331], 1, 0, 0, 0.5);
```

## Function interface

```matlab
[dip_value,dip_tot,dip_e,dip_Z,Ne] = isolated_dipole(File,r_0,neutral,charge_fix,plot_set,isovalue)
```

| Input | Meaning |
|---|---|
| `File` | XSF file containing `PRIMCOORD` and `BEGIN_DATAGRID_3D_XSF_FILE` blocks; density in e/bohr³, coordinates in Å |
| `r_0` | 1×3 reference origin in Å (for neutral cells the total dipole is origin-independent; electronic and ionic parts individually are not) |
| `neutral` | `1`: rescale the integrated electron density to the sum of neutral valence charges; `0`: rescale to `charge_fix` |
| `charge_fix` | Target total electron count when `neutral=0`; ignored when `neutral=1` |
| `plot_set` | `0`: no plot; `1`: charge-density visualization (isosurface; sample uses `1`); `2` is accepted by the interface but the current code only branches on `1` |
| `isovalue` | Isosurface threshold in e/Å³ (used only for plotting) |

Outputs: `dip_value` (norm, Debye), `dip_tot`/`dip_e`/`dip_Z` (3-vectors, Debye), `Ne` (raw integrated electron count before neutral rescaling).

## Method outline

1. Read the XSF `PRIMCOORD` coordinates and the 3D charge-density grid.
2. Map atoms to SG15 valence-electron counts using `z_valence_sg15.txt`.
3. Compute the electronic dipole from the density grid and the ionic contribution from atomic positions minus valence charges.
4. Convert from e·Å to Debye with the factor 4.8032.
5. Optionally rescale the integrated density to enforce the desired total electron count.
6. The code always excludes duplicated boundary grid points (`na~=1 & nb~=1 & nc~=1`). There is **no separate EDL switch** in this version, despite the historical EDL discussion in the function header; `edl` in `testdip.m` is unused.

## Notes and caveats

- The function header’s **example calls use the historical name `mat_dipole`**. The actual function in this repository is `isolated_dipole`; use the name above.
- The code is written for **finite grids**; always check `Ne` before/after neutral rescaling. Origin-dependent partial dipoles (electronic vs ionic) become comparable only when the total cell is neutral.
- `etot.input` is a PWmat example and refers to `atom.config`; only `final.config` is included here. To rerun PWmat from the final geometry, copy `final.config` to `atom.config` (or update `in.atom`) and adjust the pseudopotential path `~/NCPP/SG15.PBE/...` and `slurm.sh` to your local environment.
- `OUT.RHO.xsf` is a sample output included for the MATLAB demo; it is not needed to read or edit the code. Large production outputs should be stored on Zenodo/OSF or GitHub LFS, not committed to this repository.
- This repository is a working research example, not a general-purpose DFT solver. Check the function header and code comments for assumptions before applying it to a new system.

## Citation and license

Manuscript in preparation. Citation and license will be added once the paper is submitted/accepted and the group has approved public release.
