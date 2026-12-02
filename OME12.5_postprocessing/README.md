# OME12.5 SOI sweep post-processing (test 2026-11-30)

- `figures/`: 6 report figures (PNG 300 dpi + PDF), made by `scripts/final_figures_OME12p5.m`
- `data/`: emissions transcribed from photos + KPI results per SOI
- `scripts/injection_sweep_OME12p5.m`: fixed version of `MATLAB/injection_sweep.m`
  (air flow = sdaq column 5, not column 2; CO in vol%; pegging to measured p_int; SOI from mean injector current)
- `raw_data/`: fdaq/sdaq of the 1.35 bar sweep (IDs 7, 8, 10-15). 3.5 bar: no datasets recorded.
- `data/OME12.5_test_points.xlsx`: workbook with all test points, photo readings and README sheet.
  Run `injection_sweep_OME12p5.m` first, then `final_figures_OME12p5.m`. Needs `MATLAB/cylinder_volume.m` on the path.

Caveats: eta_i uses LHV 44 MJ/kg (HVO, assumed, OME12.5 unknown); HC not multiplied by the analyzer "x10";
1.35 bar SOI14 gas = purge reading (excluded); LabVIEW CA50 at SOI17 replaced by linear fit.
