# AC-to-DC Rectifier + Buck Converter Simulation

A low-voltage power-electronics simulation project by Rija Miah:
12 V RMS AC is rectified by a full-wave bridge, smoothed on a DC bus,
and stepped down to ~5 V DC by a PWM buck converter. The project is
built three ways so the results can be cross-checked: **LTspice
schematics (actually run in LTspice 26.2.1, with screenshots)**,
a **MATLAB switching simulation with analysis**, and a verified
Python mirror of the MATLAB model.

> **Safety:** low-voltage educational simulation only (12 V RMS input).
> This is not a mains power supply design and no hardware was built.

## Circuit

```
12 V RMS 60 Hz AC (16.97 V peak), Rs = 0.5 ohm
  -> full-wave bridge rectifier (1N4007 x4, ~0.7 V drop each)
  -> 2200 uF smoothing capacitor        DC bus ~14.8 V
  -> PWM buck converter                 20 kHz, 34% nominal duty
       controlled switch (Ron = 0.05 ohm), Schottky freewheel diode
       L = 1 mH, Cout = 470 uF
  -> ~5 V DC into 10 ohm load (~0.48 A)
```

## Key results (nominal, steady state 150–200 ms)

Cross-validated two ways: the verified switching simulation (RK4,
1 us timestep; `Results/results_summary.txt`) and **real LTspice
26.2.1 runs** of all three schematics (`Results/ltspice_results_summary.txt`,
logs in `Results/LTspice_Logs/`, screenshots below). The two agree
within ~2 %; LTspice is slightly lower because it uses the real
1N4007/1N5819 device models instead of fixed diode drops.

| Quantity | LTspice 26.2.1 | MATLAB/Python model |
|---|---|---|
| DC bus average | **14.549 V** | 14.842 V |
| DC bus ripple | 0.483 V pp | 0.520 V pp |
| Output voltage average | **4.701 V** | 4.801 V |
| Output ripple, total | 353 mV pp | 496 mV pp |
| Inductor current average | 0.470 A | 0.480 A |
| Pin / Pout | 2.682 / 2.211 W | 2.755 / 2.307 W |
| **Efficiency** | **82.43 %** | 83.74 % |

Buck stage alone (stiff 15 V bus, LTspice): Vout 4.852 V, switching
ripple 5.83 mV pp, IL ripple 0.175 A pp, stage efficiency 95.0 %.
Rectifier alone (10 ohm directly on bus, LTspice): bus 11.917 V avg,
2.869 V pp ripple under that heavy direct load.

### LTspice screenshots (real LTspice 26.2.1 GUI captures)

![Complete system schematic](Results/LTspice_Screenshots/complete_system_schematic.png)
![Complete system waveforms](Results/LTspice_Screenshots/complete_system_waveforms.png)
![Complete system steady-state zoom](Results/LTspice_Screenshots/complete_system_waveforms_zoom.png)
![Rectifier schematic](Results/LTspice_Screenshots/rectifier_schematic.png)
![Rectifier waveforms](Results/LTspice_Screenshots/rectifier_waveforms.png)
![Buck schematic](Results/LTspice_Screenshots/buck_schematic.png)
![Buck waveforms](Results/LTspice_Screenshots/buck_waveforms.png)
![Buck switching zoom](Results/LTspice_Screenshots/buck_waveforms_zoom.png)

Model values in detail:

| Quantity | Value |
|---|---|
| DC bus average | **14.842 V** |
| DC bus ripple | **0.520 V pp** (14.588–15.108 V, 120 Hz) |
| Output voltage average | **4.801 V** (target ~5 V, open loop) |
| Output ripple, total | 496 mV pp (dominated by 120 Hz bus feedthrough) |
| Output ripple, switching | **8.51 mV pp** (median per switching period) |
| Inductor current average | **0.480 A** |
| Inductor ripple, switching | **0.170 A pp** (theory: 0.171 A) |
| Load current | 0.480 A |
| Output power | 2.307 W |
| Input power | 2.755 W |
| **Efficiency** | **83.7 %** |

The headline engineering finding: with fixed (open-loop) duty, the
120 Hz bus ripple feeds through the buck LC filter — whose resonance
(~232 Hz) sits near the ripple harmonics — so total output ripple
(~0.50 V pp) is ~60× the switching ripple (8.5 mV pp). Closing a
voltage feedback loop, enlarging the smoothing capacitor, or adding
filter damping are the fixes; the sweeps below quantify two of them.

## Experiments (all actually simulated, `Results/experiments.csv`)

- **Duty sweep** 0.25 / 0.34 / 0.45 / 0.50 → Vout 3.56 / 4.80 / 6.39 /
  6.94 V: output tracks duty × Vbus minus switch/diode drops.
- **Load sweep** 5 / 10 / 20 ohm at duty 0.34 → Iout 0.93 / 0.48 /
  0.24 A, efficiency 81.7 / 83.7 / 85.0 %.
- **Frequency sweep** 10 / 20 / 40 kHz → inductor switching ripple
  falls ~1/f (0.34 / 0.17 / 0.085 A pp); total output ripple barely
  moves because it is 120 Hz feedthrough, not switching ripple.
- **Smoothing-capacitor sweep** 470 / 1000 / 2200 uF → bus ripple
  2.07 / 1.11 / 0.52 V pp and total output ripple 1.69 / 1.08 /
  0.50 V pp: input capacitance is the strongest ripple lever here.

The same 13-case sweep was also run in LTspice
(`Results/ltspice_experiments.csv`): duty → Vout 3.450/4.701/6.150/
6.778 V; load efficiency 79.6/82.4/84.4 %; frequency IL ripple
0.569/0.402/0.318 A pp; Cbus bus ripple 1.942/1.032/0.483 V pp —
every trend matches the model sweep.

Validation: 11/11 checks pass (output in range, efficiency < 100 %,
Pin > Pout, all four sweep trends in the correct direction, inductor
current never negative, bus below the 15.57 V rectified peak).
Inductor switching ripple matches theory (0.170 vs 0.171 A).

## Repository layout

```
LTspice/    Rectifier.asc, BuckConverter.asc, CompleteSystem.asc
            (+ .plt plot settings, equivalent .cir netlists,
             README_LTspice.md)
MATLAB/     PowerConverterSimulation.m  (switching simulation, CSV + graphs)
            AnalyzeResults.m            (averages/ripple/power/efficiency)
Python/     power_converter_simulation.py (mirror that generated Results/)
Results/    complete_system_data.csv, experiments.csv,
            ltspice_complete_system_data.csv (LTspice export),
            ltspice_experiments.csv, ltspice_results_summary.txt,
            results_summary.txt, fig1..fig6 PNG graphs,
            LTspice_Screenshots/ (8 GUI captures),
            LTspice_Logs/ (.meas logs)
Report/     AC_DC_Power_Converter_Report.pdf
```

## How to run

**LTspice (how to reproduce):** install LTspice (free, Analog
Devices), open `LTspice/CompleteSystem.asc`, press Run — the `.tran`
and `.meas` directives are on the schematic and the `.plt` file
pre-loads V(vout)/V(bus)/I(L1) traces. `.meas` results (Vbus, Vout,
IL, Pin, Pout, Efficiency) appear in View → SPICE Error Log.
Same for `Rectifier.asc` and `BuckConverter.asc`. Details and the
measured values to expect: `LTspice/README_LTspice.md` and
`Results/ltspice_results_summary.txt`.

**MATLAB:** run `MATLAB/PowerConverterSimulation.m` (no toolboxes) —
it simulates at 1 us, prints metrics, exports
`Results/complete_system_data.csv` and saves graphs. Then run
`MATLAB/AnalyzeResults.m` to recompute averages, ripple, power and
efficiency from the exported data.

**Python:** `python3 Python/power_converter_simulation.py`
(needs numpy + matplotlib) regenerates every CSV, graph and the
results summary in `Results/`.

## Design choices / spec reconciliation

Two instruction versions were merged (LTspice-first latest + MATLAB
simulation/analysis from the earlier version). Where they conflicted,
the LTspice version won: 0.5 ohm source resistance, voltage-controlled
switch model, and the input-capacitor experiment. The 45% duty point
from the later version is included in the duty sweep; nominal duty
stays 34% because 0.34 × ~14.8 V bus is what meets the ~5 V output
spec (45% gives 6.39 V, as the sweep shows).

## Limitations

- Idealised switch (fixed Ron, instant transitions) and fixed diode
  drops (0.7 V bridge / 0.4 V Schottky); no reverse recovery.
- No capacitor ESR, inductor winding resistance/saturation, layout
  parasitics, temperature dependence, or component tolerances.
- Open-loop duty: no feedback regulation, so output moves with bus
  voltage and load (see sweeps).
- Low-voltage simulation only; not a mains design, no isolation,
  no hardware validation.

## Resume bullets

- Designed and simulated a two-stage AC–DC converter (1N4007 bridge
  rectifier + 2200 uF smoothing + 20 kHz PWM buck) delivering ~4.7 V
  at 0.47 A from 12 V RMS, 82.4 % efficiency measured in LTspice.
- Built and cross-validated the converter three ways: LTspice
  schematics with `.meas` instrumentation run in LTspice 26.2.1
  (screenshots, logs, 13-case sweep), a MATLAB RK4 switching
  simulation (1 us step), and a Python mirror generating CSV data,
  graphs and an 11-check validation suite — models agree within ~2 %.
- Ran duty/load/frequency/capacitor sweeps and identified 120 Hz
  bus-ripple feedthrough through the open-loop LC filter (~0.50 V pp)
  as the dominant output-ripple mechanism vs 8.5 mV pp switching
  ripple, quantifying mitigation via input capacitance.
