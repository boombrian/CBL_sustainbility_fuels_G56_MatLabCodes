# OME 92/8 engine test — 2026-12-09, Group 56

Fuel: OME92/8, 1500 rpm, SOI sweep. 13 test points, each with fdaq + sdaq and two photos (LabVIEW screen; gas analyzer + smoke meter).

| IMEP group (data folder) | measured IMEP [bar] | SOI [°bTDC] | experiment IDs |
|---|---|---|---|
| 1 bar | 1.30–1.89 (load held by hand) | 14–21 (8 points) | 1–8 (order 14,16,18,20,21,19,17,15) |
| 3 bar | 2.96–3.09 | 14, 15, 17 | 3, 4, 5 |
| 4.5 bar | 4.55–4.58 | 14, 15 | 1, 2 |

Note: the Obsidian note calls the 4.5 bar points "IMEP 1bar" and the 1 bar points "IMEP 1.5bar". The screen file comments and the computed IMEP both match the folder names, so the folder names are used.
3 bar: SOI ≥ 19 not possible (engine kept stopping). 4.5 bar: SOI 16 was the limit.

## Folders (same layout as ../OME12.5)
- data: OME92-8_test_points.xlsx (workbook with README sheet), emissions_OME92-8_IMEP{1,3,4.5}.csv (input format of injection_sweep)
- data/others: OME92-8_photo_readings.csv (one row per photo), OME92-8_recorded_raw.csv (photo readings per test point),
  OME92-8_kpis_from_raw.csv (sdaq means + KPIs from fdaq), OME92-8_recorded_plus_calculated.csv (both combined),
  injection_sweep_OME92-8_results.csv (all KPIs per test point, all loads)
- raw_data/{1 bar, 3 bar, 4.5 bar}: fdaq = CA [deg] | p_cyl [bar, unpegged] | injector current [A]; sdaq = fuel g/s | T_int C | T_exh C | p_int bar | air g/s
- figures (scripts/run_all_OME92_8.m): 1 combustion traces (p + aROHR, per load), 2 CA50 vs SOI (fits), 2b ignition delay & burn duration,
  3 NOx & soot vs CA50, 4 NOx-soot trade-off, 5 isNOx & isCO2 vs CA50, 6 efficiency & stability vs CA50,
  A MFB & injector current, C performance, D emissions, E KPI overview (all vs SOI), F1 p-CA all cycles, F2 pV (1.5 bar sweep), F4 per-cycle KPI boxes
- scripts: run_all_OME92_8.m -> injection_sweep (results CSV + A, C, D), kpi_cycles (F1, F2, F4), kpi_overview (E), final_figures (1-6).
  Shared: kpi_cycle_data_OME92_8.m (all per-cycle KPIs), load_loads_OME92_8.m (three loads + labels), small plot helpers.
  calc_kpis_OME92-8.py recomputes OME92-8_kpis_from_raw.csv.
- Photos, Obsidian note and the source zips: Test/OME92-8_test_package (not in the repo)

Figures: loads labelled as aimed IMEP ± largest deviation (1.5 ± 0.4, 3 ± 0.1, 4.5 ± 0.1 bar); the "1 bar" data folder is the 1.5 bar target.
Error bars = ±1 std over the 200 cycles. All emissions in g/kWh; soot from FSN with the AVL 415S correlation
(C [mg/m3] = 4.95/0.405·FSN·exp(0.38·FSN), exhaust density at 25 °C, 1 bar). CA50 from the measured pressure (mean cycle).

## Caveats
- Photos read twice independently (two AI models); all 7 disagreements checked by hand.
- HC shown as displayed (panel says "x10"), not multiplied. eta_i uses LHV 44 MJ/kg (as for OME12.5).
- 3 bar screens show data dir "...\1bar"; files are in the 3 bar folder. 3 bar SOI15 screen shows experiment ID 2, the file is ID 4.
- 3 bar SOI15 screen T_exh 166.9 vs sdaq 176.4 (probably misread); sdaq values are used for calculations.
- 1 bar SOI18/19 screen photos are cropped (fuel/air flow not visible); sdaq has them. SOI18 status light was green (the "engine stopped by safety" caption in the note is legend text).
- 1 bar SOI18: FSN shown 0.090 although samples are 0.090 / 0.100 (copied as displayed).
- Same fixes as OME12.5 apply: air flow from sdaq column 5, CO in vol%, pegging to measured p_int.
