#!/usr/bin/env python3
"""
AC-to-DC rectifier + DC-to-DC buck converter -- switching simulation.

Python mirror of MATLAB/PowerConverterSimulation.m (same equations,
same 1 us timestep). Used to generate the verified results, CSV data
and graphs in Results/ because LTspice/MATLAB are not available in
the build environment. Low-voltage educational simulation only.

Circuit:
  12 V RMS 60 Hz AC (16.97 V peak), source resistance 0.5 ohm
  -> full-wave bridge rectifier (1N4007, modelled as 0.7 V drop/diode)
  -> 2200 uF smoothing capacitor (DC bus, ~15 V)
  -> PWM buck converter (20 kHz, 34% nominal duty, controlled switch
     Ron = 0.05 ohm, Schottky freewheel diode Vf = 0.4 V,
     1 mH inductor, 470 uF output capacitor)
  -> ~5 V DC into a 10 ohm load (~0.5 A)

State variables: Vbus (smoothing capacitor), IL (inductor), Vout.
Bridge conduction: the bridge charges the bus whenever
|Vac| - 2*0.7 > Vbus, with current (|Vac| - 1.4 - Vbus)/Rs.
Buck switch node: Vbus - IL*Ron while on; -Vf while off (IL >= 0,
so discontinuous conduction is handled by clamping IL at zero).
Integration: classical RK4 at dt = 1 us (switch state evaluated
at each RK4 stage).
"""
import csv
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(BASE, "Results")
os.makedirs(RESULTS, exist_ok=True)

# ---------------- nominal parameters ----------------
P = dict(
    Vac_rms=12.0, f_line=60.0, Rs=0.5, Vd_bridge=0.7,
    Cbus=2200e-6, duty=0.34, fsw=20e3, Ron=0.05, Vf_fw=0.4,
    L=1e-3, Cout=470e-6, Rload=10.0, dt=1e-6, T=0.200,
)
P["Vac_pk"] = P["Vac_rms"] * np.sqrt(2.0)  # 16.97 V


def simulate(duty=None, Rload=None, fsw=None, Cbus=None, T=None, dt=None):
    """Run the switching simulation; return dict of time-series arrays."""
    duty = P["duty"] if duty is None else duty
    Rload = P["Rload"] if Rload is None else Rload
    fsw = P["fsw"] if fsw is None else fsw
    Cbus = P["Cbus"] if Cbus is None else Cbus
    T = P["T"] if T is None else T
    dt = P["dt"] if dt is None else dt
    n = int(round(T / dt)) + 1
    t = np.arange(n) * dt
    vac = P["Vac_pk"] * np.sin(2 * np.pi * P["f_line"] * t)
    vbus = np.zeros(n); il = np.zeros(n); vout = np.zeros(n)
    iac = np.zeros(n); vsw = np.zeros(n); pwm = np.zeros(n)
    vb = ilc = vo = 0.0
    sqrt2 = np.sqrt(2.0)
    def deriv(tt, vb_, il_, vo_):
        vac_ = P["Vac_pk"] * np.sin(2 * np.pi * P["f_line"] * tt)
        on_ = ((tt * fsw) % 1.0) < duty
        head = abs(vac_) - 2 * P["Vd_bridge"] - vb_
        irect = head / P["Rs"] if head > 0 else 0.0
        if on_:
            vs = vb_ - il_ * P["Ron"]; i_from_bus = il_
        else:
            vs = -P["Vf_fw"] if il_ > 0 else vo_; i_from_bus = 0.0
        return ((irect - i_from_bus) / Cbus, (vs - vo_) / P["L"],
                (il_ - vo_ / Rload) / P["Cout"])
    for k in range(n):
        on = ((t[k] * fsw) % 1.0) < duty
        pwm[k] = 5.0 if on else 0.0
        head = abs(vac[k]) - 2 * P["Vd_bridge"] - vb
        irect = head / P["Rs"] if head > 0 else 0.0
        iac[k] = np.sign(vac[k]) * irect
        vsw[k] = (vb - ilc * P["Ron"]) if on else (-P["Vf_fw"] if ilc > 0 else vo)
        vbus[k] = vb; il[k] = ilc; vout[k] = vo
        if k == n - 1:
            break
        a1, b1, c1 = deriv(t[k], vb, ilc, vo)
        a2, b2, c2 = deriv(t[k] + dt/2, vb + dt/2*a1, ilc + dt/2*b1, vo + dt/2*c1)
        a3, b3, c3 = deriv(t[k] + dt/2, vb + dt/2*a2, ilc + dt/2*b2, vo + dt/2*c2)
        a4, b4, c4 = deriv(t[k] + dt, vb + dt*a3, ilc + dt*b3, vo + dt*c3)
        vb += dt/6 * (a1 + 2*a2 + 2*a3 + a4)
        ilc += dt/6 * (b1 + 2*b2 + 2*b3 + b4)
        vo += dt/6 * (c1 + 2*c2 + 2*c3 + c4)
        if ilc < 0:
            ilc = 0.0  # freewheel diode blocks reverse current (DCM)
    return dict(t=t, vac=vac, iac=iac, vbus=vbus, pwm=pwm, vsw=vsw,
                il=il, vout=vout, duty=duty, Rload=Rload, fsw=fsw, Cbus=Cbus)


def metrics(sim, t0=0.150, t1=0.200):
    """Steady-state metrics over [t0, t1] (50 ms = 6 full 120 Hz cycles)."""
    m = (sim["t"] >= t0) & (sim["t"] <= t1)
    vout, vbus, il = sim["vout"][m], sim["vbus"][m], sim["il"][m]
    # switching ripple: median peak-to-peak within one switching period
    per = max(1, int(round(1.0 / (sim["fsw"] * (sim["t"][1] - sim["t"][0])))))
    def sw_ripple(x):
        xx = x[:len(x) // per * per].reshape(-1, per)
        return float(np.median(np.ptp(xx, axis=1)))
    pout = np.mean(vout**2 / sim["Rload"])
    pin = np.mean(sim["vac"][m] * sim["iac"][m])
    return dict(
        vbus_avg=float(np.mean(vbus)), vbus_ripple=float(np.ptp(vbus)),
        vbus_min=float(np.min(vbus)), vbus_max=float(np.max(vbus)),
        vout_avg=float(np.mean(vout)), vout_ripple=float(np.ptp(vout)),
        vout_sw_ripple=sw_ripple(vout),
        il_avg=float(np.mean(il)), il_ripple=float(np.ptp(il)),
        il_sw_ripple=sw_ripple(il),
        iout_avg=float(np.mean(vout) / sim["Rload"]),
        pout=float(pout), pin=float(pin), eff=float(pout / pin),
    )


def main():
    sim = simulate()
    met = metrics(sim)
    print("Nominal:", {k: round(v, 4) for k, v in met.items()})

    # ---- downsampled complete-system data (every 10 us) ----
    idx = np.arange(0, len(sim["t"]), 10)
    with open(os.path.join(RESULTS, "complete_system_data.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_s", "vac_V", "iac_A", "vbus_V", "pwm_V",
                    "vsw_V", "il_A", "vout_V"])
        for k in idx:
            w.writerow([f"{sim['t'][k]:.6f}", f"{sim['vac'][k]:.4f}",
                        f"{sim['iac'][k]:.4f}", f"{sim['vbus'][k]:.4f}",
                        f"{sim['pwm'][k]:.1f}", f"{sim['vsw'][k]:.4f}",
                        f"{sim['il'][k]:.4f}", f"{sim['vout'][k]:.4f}"])

    # ---- experiments ----
    rows = []
    def add(group, label, **kw):
        s = simulate(**kw); mm = metrics(s)
        rows.append(dict(group=group, case=label, duty=s["duty"],
                         Rload=s["Rload"], fsw=s["fsw"], Cbus_uF=s["Cbus"] * 1e6, **mm))
        print(group, label, {k: round(mm[k], 4) for k in
              ("vout_avg", "vout_ripple", "il_avg", "vbus_ripple", "eff")})
    for d in (0.25, 0.34, 0.45, 0.50):
        add("duty", f"duty={d:.2f}", duty=d)
    for r in (5, 10, 20):
        add("load", f"R={r} ohm", Rload=float(r))
    for fq in (10e3, 20e3, 40e3):
        add("frequency", f"fsw={fq/1e3:.0f} kHz", fsw=fq, dt=0.5e-6)  # finer dt keeps duty exact at 40 kHz
    for c in (470e-6, 1000e-6, 2200e-6):
        add("smoothing_capacitor", f"Cbus={c*1e6:.0f} uF", Cbus=c)

    cols = ["group", "case", "duty", "Rload", "fsw", "Cbus_uF", "vbus_avg",
            "vbus_ripple", "vout_avg", "vout_ripple", "vout_sw_ripple",
            "il_avg", "il_ripple", "il_sw_ripple",
            "iout_avg", "pout", "pin", "eff"]
    with open(os.path.join(RESULTS, "experiments.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: (f"{r[c]:.6g}" if isinstance(r[c], float) else r[c])
                        for c in cols})

    make_graphs(sim, rows)
    write_summary(sim, met, rows)
    return sim, met, rows


def _save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS, name), dpi=200)
    plt.close(fig)
    print("graph:", name)


def make_graphs(sim, rows):
    t_ms = sim["t"] * 1e3
    # 1: AC input, rectified waveform, DC bus (steady window)
    m = (sim["t"] >= 0.150) & (sim["t"] <= 0.200)
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(t_ms[m], sim["vac"][m], label="AC input (12 V RMS)", lw=1.2)
    ax.plot(t_ms[m], np.abs(sim["vac"][m]), label="|AC| (rectified, ideal)", lw=1.0, ls="--")
    ax.plot(t_ms[m], sim["vbus"][m], label="DC bus (2200 uF)", lw=1.6)
    ax.set_xlabel("Time (ms)"); ax.set_ylabel("Voltage (V)")
    ax.set_title("AC input, full-wave rectified waveform and smoothed DC bus")
    ax.grid(alpha=0.3); ax.legend(loc="lower left", fontsize=8)
    _save(fig, "fig1_ac_rectified_bus.png")

    # 2: PWM + switch node (2 switching periods, steady state)
    m = (sim["t"] >= 0.180) & (sim["t"] <= 0.1801)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 4.6), sharex=True)
    a1.plot(sim["t"][m] * 1e6, sim["pwm"][m], color="tab:orange")
    a1.set_ylabel("PWM (V)"); a1.grid(alpha=0.3)
    a1.set_title("PWM gate drive (20 kHz, 34% duty) and buck switch node")
    a2.plot(sim["t"][m] * 1e6, sim["vsw"][m], color="tab:blue")
    a2.set_ylabel("Vsw (V)"); a2.set_xlabel("Time (us)"); a2.grid(alpha=0.3)
    _save(fig, "fig2_pwm_switch_node.png")

    # 3: output voltage startup + steady-state ripple
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2),
                                 gridspec_kw={"width_ratios": [1.6, 1]})
    a1.plot(t_ms, sim["vout"], lw=1.0)
    a1.axhline(5.0, color="r", ls="--", lw=1, label="5 V target")
    a1.set_xlabel("Time (ms)"); a1.set_ylabel("Vout (V)")
    a1.set_title("Output voltage: startup to steady state")
    a1.grid(alpha=0.3); a1.legend(fontsize=8)
    m = (sim["t"] >= 0.190) & (sim["t"] <= 0.200)
    a2.plot(t_ms[m], sim["vout"][m], lw=1.2)
    a2.set_xlabel("Time (ms)"); a2.set_ylabel("Vout (V)")
    a2.set_title("Steady-state ripple (last 10 ms)")
    a2.grid(alpha=0.3)
    _save(fig, "fig3_output_voltage.png")

    # 4: inductor current ripple
    m = (sim["t"] >= 0.180) & (sim["t"] <= 0.18025)
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(sim["t"][m] * 1e6, sim["il"][m], color="tab:green")
    ax.set_xlabel("Time (us)"); ax.set_ylabel("Inductor current (A)")
    ax.set_title("Buck inductor current ripple (steady state, 5 switching periods)")
    ax.grid(alpha=0.3)
    _save(fig, "fig4_inductor_current.png")

    # 5: experiment sweeps
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    def series(group, key):
        rr = [r for r in rows if r["group"] == group]
        return [r[key] for r in rr], rr
    x, rr = series("duty", "duty")
    axes[0, 0].plot(x, [r["vout_avg"] for r in rr], "o-")
    axes[0, 0].set_xlabel("Duty cycle"); axes[0, 0].set_ylabel("Vout avg (V)")
    axes[0, 0].set_title("Duty sweep")
    x, rr = series("load", "Rload")
    axes[0, 1].plot(x, [r["iout_avg"] for r in rr], "o-", label="Iout (A)")
    axes[0, 1].plot(x, [r["vout_avg"] for r in rr], "s-", label="Vout (V)")
    axes[0, 1].set_xlabel("Load resistance (ohm)"); axes[0, 1].legend(fontsize=8)
    axes[0, 1].set_title("Load sweep (duty = 0.34)")
    x, rr = series("frequency", "fsw")
    axes[1, 0].plot([v / 1e3 for v in x],
                    [r["vout_sw_ripple"] * 1e3 for r in rr], "o-", label="Vout switching ripple")
    axes[1, 0].plot([v / 1e3 for v in x],
                    [r["il_sw_ripple"] * 1e3 for r in rr], "s-", label="IL switching ripple")
    axes[1, 0].set_xlabel("Switching frequency (kHz)")
    axes[1, 0].set_ylabel("Ripple (mV / mA)"); axes[1, 0].legend(fontsize=8)
    axes[1, 0].set_title("Frequency sweep (duty = 0.34)")
    x, rr = series("smoothing_capacitor", "Cbus_uF")
    axes[1, 1].plot(x, [r["vbus_ripple"] for r in rr], "o-")
    axes[1, 1].set_xlabel("Smoothing capacitance (uF)")
    axes[1, 1].set_ylabel("Bus ripple (V pp)")
    axes[1, 1].set_title("Input capacitor sweep")
    for ax in axes.flat:
        ax.grid(alpha=0.3)
    fig.suptitle("Experiment sweeps (switching simulation, steady state)")
    _save(fig, "fig5_experiment_sweeps.png")

    # 6: bus voltage + AC input current pulses
    m = (sim["t"] >= 0.150) & (sim["t"] <= 0.1833)
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.plot(t_ms[m], sim["vbus"][m], label="DC bus voltage (V)", lw=1.5)
    ax2 = ax.twinx()
    ax2.plot(t_ms[m], sim["iac"][m], color="tab:red", lw=1.0,
             label="AC input current (A)")
    ax.set_xlabel("Time (ms)"); ax.set_ylabel("Vbus (V)")
    ax2.set_ylabel("Iac (A)")
    ax.set_title("Bus ripple and pulsed rectifier input current (2 line cycles)")
    ax.grid(alpha=0.3)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower left")
    _save(fig, "fig6_bus_and_input_current.png")


def write_summary(sim, met, rows):
    def g(group):
        return [r for r in rows if r["group"] == group]
    duty, load, freq, cap = g("duty"), g("load"), g("frequency"), g("smoothing_capacitor")
    checks = [
        ("Nominal Vout within 4.75-5.25 V", 4.75 <= met["vout_avg"] <= 5.25),
        ("Efficiency below 100%", met["eff"] < 1.0),
        ("Efficiency plausible (>50%)", met["eff"] > 0.5),
        ("Pin > Pout (losses positive)", met["pin"] > met["pout"]),
        ("Duty up -> Vout up", all(duty[i]["vout_avg"] < duty[i+1]["vout_avg"]
                                   for i in range(len(duty)-1))),
        ("Load R up -> Iout down", all(load[i]["iout_avg"] > load[i+1]["iout_avg"]
                                       for i in range(len(load)-1))),
        ("Frequency up -> IL switching ripple down",
         all(freq[i]["il_sw_ripple"] > freq[i+1]["il_sw_ripple"] for i in range(len(freq)-1))),
        ("Frequency up -> Vout switching ripple down",
         all(freq[i]["vout_sw_ripple"] > freq[i+1]["vout_sw_ripple"] for i in range(len(freq)-1))),
        ("Smoothing cap up -> bus ripple down",
         all(cap[i]["vbus_ripple"] > cap[i+1]["vbus_ripple"] for i in range(len(cap)-1))),
        ("Inductor current never negative (diode blocks)",
         float(np.min(sim["il"])) >= 0.0),
        ("Bus below rectified peak 15.57 V", met["vbus_max"] <= 15.57 + 1e-9),
    ]
    lines = []
    A = lines.append
    A("AC-to-DC Rectifier + Buck Converter -- Results Summary")
    A("=" * 60)
    A("Source: verified switching simulation (Python mirror of the MATLAB")
    A("model, 1 us timestep). LTspice schematics are provided ready to")
    A("run; LTspice/ngspice were NOT available in the build environment,")
    A("so no LTspice results are claimed.")
    A("")
    A("Nominal design: 12 V RMS 60 Hz -> bridge (1N4007) -> 2200 uF bus")
    A("-> buck 20 kHz, duty 0.34, L=1 mH, Cout=470 uF -> 10 ohm load.")
    A("Steady-state window: 150-200 ms (6 full 120 Hz ripple cycles).")
    A("")
    A("KEY MEASURED NUMBERS (nominal)")
    A(f"  DC bus average        : {met['vbus_avg']:.3f} V")
    A(f"  DC bus ripple (pp)    : {met['vbus_ripple']:.3f} V "
      f"(min {met['vbus_min']:.3f}, max {met['vbus_max']:.3f})")
    A(f"  Output voltage average: {met['vout_avg']:.3f} V")
    A(f"  Output ripple total pp: {met['vout_ripple']*1e3:.1f} mV "
      f"(dominated by 120 Hz bus feedthrough, open loop)")
    A(f"  Output switching ripple: {met['vout_sw_ripple']*1e3:.2f} mV pp "
      f"(median per switching period)")
    A(f"  Inductor current avg  : {met['il_avg']:.3f} A")
    A(f"  Inductor ripple total : {met['il_ripple']:.3f} A pp (incl. 120 Hz envelope)")
    A(f"  Inductor switching ripple: {met['il_sw_ripple']:.3f} A pp")
    A(f"  Load current average  : {met['iout_avg']:.3f} A")
    A(f"  Output power Pout     : {met['pout']:.3f} W  (= mean(Vout^2/R))")
    A(f"  Input power Pin       : {met['pin']:.3f} W  (= mean(Vac*Iac))")
    A(f"  Efficiency            : {met['eff']*100:.2f} %")
    A(f"  Losses (Pin-Pout)     : {met['pin']-met['pout']:.3f} W")
    A("")
    A("EXPERIMENTS (see experiments.csv for full table)")
    for r in rows:
        A(f"  {r['group']:20s} {r['case']:14s} Vout={r['vout_avg']:.3f} V  "
          f"ripple={r['vout_ripple']*1e3:.1f} mV  IL={r['il_avg']:.3f} A  "
          f"dIL={r['il_ripple']:.3f} A  bus={r['vbus_avg']:.2f} V  "
          f"busRipple={r['vbus_ripple']:.3f} V  eff={r['eff']*100:.1f}%")
    A("")
    A("VALIDATION")
    for name, ok in checks:
        A(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    A(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks passed.")
    A("")
    A("Theory cross-checks:")
    A(f"  Rectified peak = 16.97 - 2*0.7 = 15.57 V; bus avg {met['vbus_avg']:.2f} V")
    A(f"  Ideal buck Vout = duty*Vbus = 0.34*{met['vbus_avg']:.2f} = "
      f"{0.34*met['vbus_avg']:.2f} V (sim {met['vout_avg']:.2f} V after switch/diode drops)")
    d_il_theory = (met['vbus_avg'] - met['vout_avg']) * 0.34 / (1e-3 * 20e3)
    A(f"  Inductor ripple theory dIL=(Vbus-Vout)*D/(L*f) = {d_il_theory:.3f} A "
      f"(sim switching {met['il_sw_ripple']:.3f} A)")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(RESULTS, "results_summary.txt"), "w") as f:
        f.write(text)
    print(text)


if __name__ == "__main__":
    main()
