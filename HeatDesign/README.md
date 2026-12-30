# HeatDesign — Shell-and-Tube Heat Exchanger Design

A preliminary Python thermal-hydraulic screening project for a water-to-water exchanger with one shell pass and two tube passes. The goal is to identify a geometry requiring the least outer heat-transfer area while meeting a minimum duty and tube-side pressure-drop/velocity constraints.

The project is a computational exercise, not a fabricated industrial heat exchanger, experimental validation or complete mechanical equipment design.

## Run on Windows (PowerShell)

Extract the ZIP, open the extracted HeatDesign directory in VS Code, and open its terminal. Python 3.10 or later is recommended.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

If your PC uses the Python launcher, use `py -3 -m venv .venv` for the first command. On Linux/macOS, replace subsequent Python paths with `.venv/bin/python`.

Open **outputs/report.html** in your browser to see the completed report. The plots and outputs are included and can be read without installing Python. Edit `config.json` and rerun to change the design requirements.

## Problem basis

- Hot water flows inside the tubes, 2.0 kg/s at 70°C
- Cold water flows on the shell side, 2.3 kg/s at 24°C
- Constant heat capacity: 4,180 J/(kg·K)
- Hot-water density, viscosity and conductivity are illustrative fixed values near typical liquid-water conditions; no temperature-dependent property package is used
- Assumed shell-side film coefficient: 900 W/(m²·K)
- Assumed wall conductivity: 16 W/(m·K); tube wall thickness: 1.5 mm
- Assumed inside and outside fouling resistances and aggregate minor-loss coefficient are in config.json
- Required heat duty: at least 140 kW
- Allowed tube-side pressure drop: at most 35 kPa
- Allowed mean tube velocity: 0.5 to 2.5 m/s
- Candidate dimensions: 20 even tube counts, 17 tube lengths and 3 inside diameters

## Calculations

1. **Parallel tube flow area:** for two equal passes, A_flow = (N/2) pi Di²/4. This is the flow area of one pass.
2. **Velocity & Reynolds number:** v = m_dot/(rho A_flow); Re = rho v Di/mu.
3. **Gnielinski correlation:** for turbulent smooth-tube flow, calculate Darcy friction factor f = [0.79 ln(Re) - 1.64]^-2 and Nusselt number Nu = [(f/8)(Re - 1000)Pr]/[1 + 12.7 sqrt(f/8)(Pr^(2/3)-1)]. The model rejects conditions outside its selected applicability bounds. Tube h = Nu k/Di.
4. **Overall coefficient based on outer area:** include tube-side film, internal/external fouling, cylindrical wall conduction and assumed shell-side film resistances.
5. **Outer heat transfer area:** A_o = N pi Do L.
6. **Effectiveness–NTU:** C_h = m_h cp, C_c = m_c cp, C_r = C_min/C_max and NTU = U_o A_o/C_min. For one shell pass and an even number of tube passes use the standard one-shell-pass effectiveness expression in the source code. Calculate Q = epsilon C_min (T_h,in - T_c,in).
7. **Outlet temperatures:** use Q = C_h(T_h,in - T_h,out) = C_c(T_c,out - T_c,in).
8. **Tube-side pressure drop:** Darcy–Weisbach with a two-pass flow length 2L, plus the assumed aggregate minor-loss coefficient. This excludes shell-side, nozzle and detailed return-bend hydraulics.
9. **LMTD cross-check:** calculate countercurrent terminal differences and the effective LMTD correction factor Q/(UA LMTD). The effectiveness-NTU model calculates duty directly.
10. **Minimum area selection:** among the discrete geometries meeting duty, velocity and modeled tube-side pressure-drop limits, select the one with minimum outer area and use lower pressure drop to break ties.

## Actual model results

| Result | Baseline | Selected |
|---|---:|---:|
| Total tubes | 32 | 26 |
| Tube length | 6.00 m | 5.75 m |
| Inside diameter | 16 mm | 16 mm |
| Outer area | 11.46 m² | 8.92 m² |
| Modeled heat duty | 160.66 kW | 141.97 kW |
| Tube-side pressure drop | 4.78 kPa | 6.67 kPa |
| Tube velocity | 0.627 m/s | 0.771 m/s |

The model evaluated 1,020 candidate geometries and identified 61 feasible cases. The selected geometry uses **22.14% less area than the deliberately conservative baseline** while still meeting the minimum duty (140 kW). This does not mean equal heat duty or a reduction in plant costs: the baseline transfers more heat and the selected case has higher modeled pressure drop. Both cases meet the stated screening requirements.

The four automated tests check hot/cold energy balances, behavior as tube length increases, applicability/geometry and effectiveness bounds.

The report also shows how sensitive the selected geometry is to the assumed shell coefficient. It is close to the duty limit, so a reduced shell coefficient may cause it to fail the target; a detailed design needs margin and rigorous shell-side rating.

## Files

- `config.json`: editable design inputs and candidate geometries
- `src/exchanger.py`: engineering calculations
- `run.py`: geometry sweep, sensitivity analysis, plotting and report creation
- `outputs/results.json`: complete numerical output, basis and limitations
- `outputs/geometry_sweep.csv`: all candidates and feasibility flags
- `outputs/shell_coefficient_sensitivity.csv`: selected geometry as assumed shell h varies
- `outputs/report.html`: standalone visual report
- `outputs/*.png`: plots
- `tests/test_exchanger.py`: tests

## Study and make it your own

1. Solve the baseline tube velocity, Re and tube coefficient by hand.
2. Recalculate heat duty and verify both stream energy balances.
3. Add a 150 kW minimum duty scenario and compare feasible geometry counts.
4. Change the maximum pressure-drop constraint and explain why design choices change.
5. Add a conservative lower-shell-coefficient design constraint or a duty margin; report the result of your own robustness study.
6. For greater technical depth, implement a justified shell-side thermal and hydraulic method for specified shell diameter, tube pitch and baffle layout. Validate it against a trusted design calculation.
7. Keep a record of your experiments and personal changes so that you can accurately describe your contributions.

## Interview questions

- Why use shell-and-tube exchangers? What changes in 1–2 versus countercurrent flow?
- What are the differences between LMTD and effectiveness-NTU methods?
- Explain Reynolds, Prandtl and Nusselt numbers and when a heat-transfer correlation is valid.
- How do tube count and diameter influence velocity, convection and pressure drop?
- Why does the overall coefficient depend on both sides and fouling?
- Why is the shell coefficient not calculated here? What geometry would be needed?
- What are the trade-offs between minimum area, pumping energy, reliability and costs?

## Future placement improvements

Add temperature-dependent physical properties, validated shell-side rating (e.g., a suitable Kern or Bell–Delaware approach), shell-side pressure drop, design margin, pumping/equipment cost or lifecycle optimization, and comparison with licensed exchanger design software. A real equipment design also needs mechanical design, corrosion allowance, materials selection, vibration, applicable standards, safety and engineering review. This project is not suitable as a construction specification.

## Provenance

Original educational scaffold generated with ChatGPT assistance. Assumed example inputs were used, not actual plant data or measurements. Before including this project on your CV, understand and run it yourself, perform substantive independent modifications, document your contribution, and comply with CDC verification requirements.
