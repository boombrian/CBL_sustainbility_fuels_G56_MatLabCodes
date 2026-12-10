# OME12.5 (OME-125) data

Two separate spaces. Do not mix files between them.

| Folder | Test | Test points |
|---|---|---|
| `Group56/` | 2026-11-30 | IMEP 1.35 bar, SOI 14 to 21 (plus 3.5 bar emissions) |
| `Group48/` | 2026-12-04 | IMEP 1.5 bar (SOI 12/14/17/19/21), 3 bar (SOI 12/14/17), 4.5 bar (SOI 12/14) |

## Group56/
- `raw_data/`: fdaq/sdaq files
- `data/`: emissions CSVs, test points, processed results
- `scripts/`: MATLAB post-processing (paths are relative to `scripts/`)
- `figures/`: exported figures

## Group48/
Same layout as `../OME92_8` (see `Group48/README.md`). Run `Group48/scripts/run_all_OME12_5.m` for the results CSV and all figures.
