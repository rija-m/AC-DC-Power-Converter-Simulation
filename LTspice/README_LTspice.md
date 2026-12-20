# LTspice schematics

Three LTspice schematics (plus `.plt` plot settings and equivalent
`.cir` netlists), **actually run in LTspice 26.2.1** on 2026-12-20.
Measured `.meas` values: Rectifier bus 11.917 V avg / 2.869 V pp
ripple (10 ohm direct load); Buck Vout 4.852 V, 5.83 mV pp switching
ripple, 95.0 % stage efficiency; Complete system Vbus 14.549 V,
Vout 4.701 V, Pin 2.682 W, Pout 2.211 W, efficiency 82.43 %.
Full logs: `../Results/LTspice_Logs/`; screenshots:
`../Results/LTspice_Screenshots/`; summary and comparison with the
MATLAB/Python model: `../Results/ltspice_results_summary.txt`.
Running them first exposed three unconnected pins in the hand-written
schematics (bus = 0 V); the wires were fixed with no component-value
changes — a good reminder to always check the netlist for NC nodes.

## How to run

1. Install LTspice (free, Analog Devices) and open a `.asc` file
   (File → Open). The `.cir` files can be opened as netlists instead.
2. Press the Run button (running-man icon). The `.tran` directive is
   already on each schematic.
3. Click a labelled net (BUS, SW, VOUT, PWM) or component to plot its
   voltage/current. Measurement results appear in the SPICE Error Log
   (View → SPICE Error Log) after the run.

## Rectifier.asc — bridge + smoothing capacitor

- `V1`: `SINE(0 16.97 60)` (12 V RMS), source resistance `Rs = 0.5` ohm
- `D1`–`D4`: 1N4007 full-wave bridge, `Cbus = 2200u`, `Rload = 10` ohm
- `.tran 0 120m 0 50u`; `.meas` bus avg/min/max/ripple over 100–120 ms
- Plot: `V(AC_IN)`, `V(BUS)`, `I(Cbus)`. Expect a ~15 V bus with
  120 Hz ripple (heavier ripple than the complete system, because the
  10 ohm resistor loads the bus directly here).

## BuckConverter.asc — PWM buck from a stiff 15 V bus

- `Vbus = 15` V DC, `S1` voltage-controlled switch,
  `.model SWMOD SW(Ron=0.05 Roff=1Meg Vt=2.5 Vh=0)`
- `Vpwm`: `PULSE(0 5 0 10n 10n 17u 50u)` = 20 kHz, 34% duty
- `Dfw` Schottky freewheel diode (1N5819), `L1 = 1m`, `Cout = 470u`,
  `Rload = 10` ohm
- `.tran 0 50m 0 1u`; `.meas` Vout avg/ripple and IL avg/ripple
  over 40–50 ms
- Plot: `V(PWM)`, `V(SW)`, `V(VOUT)`, `I(L1)`. With a stiff bus the
  output ripple is the small switching component only.

## CompleteSystem.asc — rectifier bus feeding the buck

- Rectifier stage as above (no direct bus load) feeding the buck stage
- `.tran 0 200m 0 1u` (long enough for startup to settle; metrics are
  measured over the last 50 ms, 150–200 ms = 6 full 120 Hz cycles)
- `.meas` bus and output avg/min/max/ripple and inductor current
- Plot: `V(BUS)`, `V(VOUT)`, `I(L1)`, `I(V1)`. Note the 120 Hz ripple
  visible on VOUT — open-loop feedthrough from the bus, discussed in
  the report. Zoom to a 100 us window to see the 20 kHz switching
  ripple underneath it.

## Experiments to try in LTspice

- Duty: change `Vpwm` on-time 17u → 12.5u / 22.5u / 25u
  (duty 0.25 / 0.45 / 0.50) and watch Vout track duty × Vbus.
- Load: `Rload` 5 / 10 / 20 ohm.
- Frequency: `Vpwm` period 100u / 50u / 25u with on-time scaled to
  keep 34% duty (34u / 17u / 8.5u).
- Input capacitor: `Cbus` 470u / 1000u / 2200u — bus ripple falls
  roughly in inverse proportion to capacitance.

These sweeps were run in LTspice and are tabulated in
`../Results/ltspice_experiments.csv` (model version:
`../Results/experiments.csv`).
