# OME12.5 engine test — 2026-12-04

Fuel: OME12.5, 1500 rpm, SOI sweep at three loads. 10 test points, each with fdaq + sdaq and recorded emissions.

| IMEP group (data folder) | measured IMEP [bar] | SOI [°bTDC] | experiment IDs |
|---|---|---|---|
| 1.5 bar | 1.49–1.59 | 12, 14, 17, 19, 21 | 0, 2, 3, 4, 5 |
| 3 bar | 3.03–3.07 | 12, 14, 17 | 6, 8, 7 |
| 4.5 bar | 4.49–4.51 | 12, 14 | 9, 10 |

## Folders (same layout as ../../OME92_8)
- data: OME12.5_test_points.xlsx (workbook with README sheet), emissions_OME12.5_IMEP{1.5,3,4.5}.csv (input format of injection_sweep)
- data/others: OME12.5_recorded_raw.csv (recorded emissions per test point), OME12.5_kpis_from_raw.csv (sdaq means + KPIs from fdaq),
  OME12.5_recorded_plus_calculated.csv (both combined), injection_sweep_OME12.5_results.csv (all KPIs per test point, all loads; written by run_all_OME12_5.m)
- raw_data/{1.5 bar, 3 bar, 4.5 bar}: fdaq = CA [deg] | p_cyl [bar, unpegged] | injector current [A]; sdaq = fuel g/s | T_int C | T_exh C | p_int bar | air g/s
- figures (scripts/run_all_OME12_5.m): 1 combustion traces (p + aROHR, per load), 2 CA50 vs SOI (fits), 2b ignition delay & burn duration,
  3 NOx & soot vs CA50, 4 NOx-soot trade-off, 5 isNOx & isCO2 vs CA50, 6 efficiency & stability vs CA50,
  A MFB & injector current, C performance, D emissions, E KPI overview (all vs SOI), F1 p-CA all cycles, F2 pV (1.5 bar sweep), F4 per-cycle KPI boxes
- scripts: run_all_OME12_5.m -> injection_sweep (results CSV + A, C, D), kpi_cycles (F1, F2, F4), kpi_overview (E), final_figures (1-6).
  Shared: kpi_cycle_data_OME12_5.m (all per-cycle KPIs), load_loads_OME12_5.m (three loads + labels), small plot helpers.
  calc_kpis_OME12.5.py recomputes OME12.5_kpis_from_raw.csv.

Figures: loads labelled as aimed IMEP ± largest deviation. Error bars = ±1 std over the 200 cycles.
All emissions in g/kWh; soot from FSN with the AVL 415S correlation (C [mg/m3] = 4.95/0.405·FSN·exp(0.38·FSN), exhaust density at 25 °C, 1 bar).
CA50 from the measured pressure (mean cycle).

## Caveats
- No photos for this test: emissions are the values delivered with the data files (one value per test point, FSN as a single value).
- eta_i uses LHV 44 MJ/kg, same as the OME92_8 scripts (the OME12.5 blend is about 39.3 MJ/kg, so eta_i is underestimated by about 11 %).
- HC shown as delivered, not multiplied by 10.
- Experiment IDs at 3 bar are not in SOI order (SOI 17 = ID 7, SOI 14 = ID 8); the SOI detected from the injector current matches the file names.
- Same fixes as the other OME scripts apply: air flow from sdaq column 5, CO in vol%, pegging to measured p_int.
