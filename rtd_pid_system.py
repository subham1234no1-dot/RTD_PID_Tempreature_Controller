"""
Smart Temperature Measurement & PID Control System (simulation)
================================================================
Full instrumentation chain for an electrically heated process:

  Heater (FOPDT plant) -> Pt100 RTD in thermowell -> quarter Wheatstone bridge
  -> instrumentation amplifier (INA128-style) -> 12-bit ADC (with noise + 50 Hz pickup)
  -> mains-rejecting averaging filter -> RTD linearisation (Callendar-Van Dusen)
  -> two-point calibration -> discrete PID with anti-windup -> SSR heater drive

Steps performed by this script:
  1. Characterise the sensor chain and quantify accuracy before/after 2-point calibration
  2. Run an open-loop step test and identify a FOPDT model (Smith's two-point method)
  3. Tune PID with Ziegler-Nichols (reaction curve) and PI with Skogestad SIMC
  4. Compare closed-loop setpoint tracking + disturbance rejection (overshoot, settling, IAE)

Outputs: plots + summary in ./results
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(42)

# ------------------------------------------------------------------ sensor chain
R0, A, B = 100.0, 3.9083e-3, -5.775e-7          # IEC 60751 Pt100 coefficients (T >= 0 C)
V_EX = 2.5                                       # bridge excitation [V]
R_REF = 100.0                                    # bridge completion resistors [ohm]
RG = 5_000.0                                     # INA gain resistor
G_IDEAL = 1 + 49_400 / RG                        # INA128 gain equation -> 10.88
ADC_BITS, V_REF = 12, 3.3
LSB = V_REF / 2**ADC_BITS

# "Real hardware" imperfections (unknown to the firmware, removed by calibration)
G_ERR = 1.015          # +1.5 % amplifier gain error / resistor tolerance
V_OFF = 0.004          # +4 mV output offset
NOISE_RMS = 0.002      # 2 mV rms wideband noise
MAINS_AMP = 0.010      # 10 mV 50 Hz pickup on the leads


def rtd_resistance(t):
    return R0 * (1 + A * t + B * t**2)


def rtd_temperature(r):
    """Inverse Callendar-Van Dusen (closed-form quadratic, T >= 0 C)."""
    return (-A + np.sqrt(A**2 - 4 * B * (1 - r / R0))) / (2 * B)


def bridge_voltage(r):
    return V_EX * (r / (r + R_REF) - 0.5)


def bridge_to_resistance(v):
    k = v / V_EX + 0.5
    return k * R_REF / (1 - k)


def adc(v):
    return np.clip(np.round(v / LSB), 0, 2**ADC_BITS - 1).astype(int)


def analog_front_end(t_sensor, time_s, noisy=True):
    """Sensor temperature -> ADC counts, including real-world errors."""
    v = G_IDEAL * G_ERR * bridge_voltage(rtd_resistance(t_sensor)) + V_OFF
    if noisy:
        v = v + rng.normal(0, NOISE_RMS, np.shape(t_sensor)) \
              + MAINS_AMP * np.sin(2 * np.pi * 50 * time_s + 0.3)
    return adc(v)


class Calibration:
    """Firmware conversion counts -> temperature with optional 2-point gain/offset correction."""
    def __init__(self):
        self.gain, self.offset = 1.0, 0.0

    def counts_to_temp(self, counts):
        v = counts * LSB * self.gain + self.offset
        return rtd_temperature(bridge_to_resistance(v / G_IDEAL))

    def two_point(self, t_low, counts_low, t_high, counts_high):
        v_lo_ideal = G_IDEAL * bridge_voltage(rtd_resistance(t_low))
        v_hi_ideal = G_IDEAL * bridge_voltage(rtd_resistance(t_high))
        v_lo, v_hi = counts_low * LSB, counts_high * LSB
        self.gain = (v_hi_ideal - v_lo_ideal) / (v_hi - v_lo)
        self.offset = v_lo_ideal - self.gain * v_lo


# ------------------------------------------------------------------ process model
FS = 200          # ADC sample rate [Hz]
N_AVG = 20        # 20 samples @200 Hz = 100 ms = exactly 5 mains cycles -> 50 Hz null
TS = N_AVG / FS   # control period 0.1 s


class ThermalProcess:
    """Heater + vessel (first order + transport delay) and RTD thermowell lag."""
    K, TAU, THETA, TAU_SENSOR = 1.5, 120.0, 8.0, 6.0   # C/%, s, s, s

    def __init__(self, t_amb=25.0):
        self.t_amb = t_amb
        self.temp = t_amb
        self.t_sensor = t_amb
        self.delay = [0.0] * int(self.THETA * FS)

    def step(self, u, dt=1 / FS, disturbance=0.0):
        self.delay.append(u)
        u_d = self.delay.pop(0)
        self.temp += dt / self.TAU * (-(self.temp - self.t_amb) + self.K * u_d + disturbance)
        self.t_sensor += dt / self.TAU_SENSOR * (self.temp - self.t_sensor)
        return self.t_sensor


class PID:
    """Parallel-ISA PID, derivative on measurement with filter, clamping anti-windup."""
    def __init__(self, kp, ti, td, ts, u_min=0.0, u_max=100.0, n_filt=10):
        self.kp, self.ti, self.td, self.ts = kp, ti, td, ts
        self.u_min, self.u_max, self.n = u_min, u_max, n_filt
        self.i = 0.0
        self.d = 0.0
        self.y_prev = None

    def update(self, sp, y):
        e = sp - y
        if self.y_prev is None:
            self.y_prev = y
        if self.td > 0:
            tf = self.td / self.n
            self.d = tf / (tf + self.ts) * self.d - self.kp * self.td / (tf + self.ts) * (y - self.y_prev)
        self.y_prev = y
        p = self.kp * e
        u_unsat = p + self.i + self.d
        u = min(max(u_unsat, self.u_min), self.u_max)
        # integrate only if not pushing further into saturation (clamping anti-windup)
        if self.ti > 0 and (u == u_unsat or np.sign(e) != np.sign(u_unsat - u)):
            self.i += self.kp * self.ts / self.ti * e
        return u


def run_loop(cal, controller=None, u_open=None, t_end=1500.0, sp_profile=None, dist_profile=None):
    proc = ThermalProcess()
    n = int(t_end * FS)
    buf, log = [], {"t": [], "pv": [], "true": [], "u": [], "sp": []}
    u = 0.0
    for k in range(n):
        t = k / FS
        dist = dist_profile(t) if dist_profile else 0.0
        if u_open is not None:
            u = u_open(t)
        t_sens = proc.step(u, disturbance=dist)
        buf.append(analog_front_end(t_sens, t))
        if len(buf) == N_AVG:                         # 10 Hz control tick
            pv = cal.counts_to_temp(np.mean(buf))
            buf.clear()
            sp = sp_profile(t) if sp_profile else np.nan
            if controller is not None:
                u = controller.update(sp, pv)
            for key, val in zip(log, (t, pv, proc.temp, u, sp)):
                log[key].append(val)
    return {k: np.array(v) for k, v in log.items()}


def step_metrics(t, y, sp, t0, t1, sp_old):
    m = (t >= t0) & (t < t1)
    tt, yy = t[m] - t0, y[m]
    span = sp - sp_old
    r = (yy - sp_old) / span
    i10, i90 = np.argmax(r >= 0.1), np.argmax(r >= 0.9)
    overshoot = max(0.0, (yy.max() - sp) / span * 100)
    outside = np.where(np.abs(yy - sp) > 0.02 * abs(span))[0]
    settling = tt[outside[-1]] if len(outside) else 0.0
    iae = np.sum(np.abs(sp - yy)) * TS
    return dict(rise=tt[i90] - tt[i10], overshoot=overshoot, settling=settling, iae=iae)


def main():
    lines = []
    log = lambda s="": (print(s), lines.append(s))

    # ---------------- 1. sensor chain characterisation & calibration
    cal = Calibration()
    temps = np.linspace(0, 150, 151)
    clean = lambda T: analog_front_end(T, 0, noisy=False)
    err_raw = cal.counts_to_temp(clean(temps)) - temps
    cal.two_point(0.0, clean(0.0), 100.0, clean(100.0))    # ice point & boiling point
    err_cal = cal.counts_to_temp(clean(temps)) - temps
    bridge_v = bridge_voltage(rtd_resistance(temps))
    lin = bridge_v[0] + (bridge_v[-1] - bridge_v[0]) * temps / 150
    nonlin_pct = np.max(np.abs(bridge_v - lin)) / (bridge_v[-1] - bridge_v[0]) * 100
    res_c = LSB / (G_IDEAL * V_EX * R0 * A / (4 * R_REF))   # bridge sensitivity near 0 C

    log("=== 1. SENSOR CHAIN ===")
    log(f"INA gain (ideal)            : {G_IDEAL:.2f}")
    log(f"ADC resolution              : {LSB*1e3:.3f} mV/LSB  ~ {res_c:.3f} C/LSB")
    log(f"Bridge non-linearity (0-150): {nonlin_pct:.2f} % FS  (corrected by CVD linearisation)")
    log(f"Max error BEFORE calibration: {np.max(np.abs(err_raw)):.2f} C")
    log(f"Max error AFTER  2-pt cal.  : {np.max(np.abs(err_cal)):.3f} C")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    ax[0].plot(temps, rtd_resistance(temps)); ax[0].set(title="Pt100 R(T)", xlabel="T [C]", ylabel="R [ohm]")
    ax[1].plot(temps, bridge_v * 1e3, label="bridge"); ax[1].plot(temps, lin * 1e3, "--", label="ideal line")
    ax[1].set(title=f"Bridge output (non-linearity {nonlin_pct:.1f}% FS)", xlabel="T [C]", ylabel="mV"); ax[1].legend()
    ax[2].plot(temps, err_raw, label="uncalibrated"); ax[2].plot(temps, err_cal, label="2-point calibrated")
    ax[2].set(title="Measurement error", xlabel="T [C]", ylabel="error [C]"); ax[2].legend()
    for a in ax: a.grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "1_sensor_chain.png"), dpi=130); plt.close(fig)

    # noise / filter demo at constant 80 C
    tt = np.arange(0, 1, 1 / FS)
    raw = cal.counts_to_temp(analog_front_end(np.full_like(tt, 80.0), tt))
    filt = raw.reshape(-1, N_AVG).mean(axis=1)
    log(f"Noise std raw / filtered    : {raw.std():.3f} C / {filt.std():.3f} C "
        f"({20*np.log10(raw.std()/filt.std()):.1f} dB reduction)")
    fig, ax = plt.subplots(figsize=(9, 3.5))
    ax.plot(tt, raw, lw=.8, label="raw ADC samples (200 Hz, 50 Hz pickup + noise)")
    ax.step(tt[::N_AVG] + TS, filt, where="pre", lw=2, label="100 ms mains-synchronous average")
    ax.axhline(80, color="k", ls=":", label="true 80 C"); ax.set(xlabel="time [s]", ylabel="T [C]")
    ax.legend(fontsize=8); ax.grid(alpha=.3); fig.tight_layout()
    fig.savefig(os.path.join(OUT, "2_noise_filtering.png"), dpi=130); plt.close(fig)

    # ---------------- 2. open-loop step test + FOPDT identification
    u0, t_step = 40.0, 20.0
    ol = run_loop(cal, u_open=lambda t: u0 if t >= t_step else 0.0, t_end=900)
    y0, yinf = ol["pv"][:int(t_step / TS)].mean(), ol["pv"][-100:].mean()
    K = (yinf - y0) / u0
    r = (ol["pv"] - y0) / (yinf - y0)
    t28 = ol["t"][np.argmax(r >= 0.283)] - t_step
    t63 = ol["t"][np.argmax(r >= 0.632)] - t_step
    tau = 1.5 * (t63 - t28)
    theta = t63 - tau
    log("\n=== 2. SYSTEM IDENTIFICATION (Smith two-point) ===")
    log(f"Identified FOPDT: K = {K:.3f} C/%, tau = {tau:.1f} s, theta = {theta:.1f} s")
    log(f"(true plant: K = 1.5, tau = 120 s, delay 8 s + 6 s sensor lag)")

    fig, ax = plt.subplots(figsize=(9, 3.5))
    ax.plot(ol["t"], ol["pv"], label="measured PV")
    tm = ol["t"] - t_step
    model = y0 + K * u0 * (1 - np.exp(-np.clip(tm - theta, 0, None) / tau))
    ax.plot(ol["t"], model, "--", label=f"FOPDT fit K={K:.2f}, tau={tau:.0f}s, theta={theta:.1f}s")
    ax.set(title=f"Open-loop step test (u: 0 -> {u0:.0f}%)", xlabel="time [s]", ylabel="T [C]")
    ax.legend(); ax.grid(alpha=.3); fig.tight_layout()
    fig.savefig(os.path.join(OUT, "3_step_test_identification.png"), dpi=130); plt.close(fig)

    # ---------------- 3. tuning
    zn = dict(kp=1.2 * tau / (K * theta), ti=2 * theta, td=0.5 * theta)
    tc = theta                                           # SIMC "tight" tuning
    simc = dict(kp=tau / (K * (tc + theta)), ti=min(tau, 4 * (tc + theta)), td=0.0)
    log("\n=== 3. TUNING ===")
    log(f"Ziegler-Nichols PID : Kp={zn['kp']:.2f} %/C  Ti={zn['ti']:.1f}s  Td={zn['td']:.1f}s")
    log(f"SIMC PI (tc=theta)  : Kp={simc['kp']:.2f} %/C  Ti={simc['ti']:.1f}s")

    # ---------------- 4. closed loop comparison
    sp = lambda t: 25.0 if t < 10 else (100.0 if t < 700 else 120.0)
    dist = lambda t: -20.0 if t >= 1300 else 0.0         # e.g. cold feed / lid opened
    results = {}
    for name, par in (("Ziegler-Nichols PID", zn), ("SIMC PI", simc)):
        results[name] = run_loop(cal, controller=PID(**par, ts=TS), t_end=1900, sp_profile=sp, dist_profile=dist)

    log("\n=== 4. CLOSED-LOOP PERFORMANCE ===")
    log(f"{'controller':22s}{'step':>12s}{'rise[s]':>9s}{'OS[%]':>8s}{'settle[s]':>11s}{'IAE':>9s}")
    for name, d in results.items():
        for label, t0, t1, s_new, s_old in (("25->100C", 10, 700, 100, 25), ("100->120C", 700, 1300, 120, 100)):
            m = step_metrics(d["t"], d["pv"], s_new, t0, t1, s_old)
            log(f"{name:22s}{label:>12s}{m['rise']:9.1f}{m['overshoot']:8.1f}{m['settling']:11.1f}{m['iae']:9.0f}")
        md = (d["t"] >= 1300)
        log(f"{name:22s}{'disturbance':>12s}  max deviation {np.max(np.abs(d['pv'][md]-120)):.2f} C")

    fig, ax = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    ax[0].plot(results["SIMC PI"]["t"], results["SIMC PI"]["sp"], "k--", label="setpoint")
    for name, d in results.items():
        ax[0].plot(d["t"], d["pv"], label=name)
        ax[1].plot(d["t"], d["u"], label=name)
    ax[0].axvline(1300, color="gray", ls=":"); ax[0].text(1310, 60, "load disturbance", color="gray")
    ax[0].set(ylabel="PV [C]", title="Closed-loop temperature control"); ax[0].legend(); ax[0].grid(alpha=.3)
    ax[1].set(ylabel="heater power [%]", xlabel="time [s]"); ax[1].legend(); ax[1].grid(alpha=.3)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "4_closed_loop_comparison.png"), dpi=130); plt.close(fig)

    with open(os.path.join(OUT, "summary.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"\nPlots and summary written to {OUT}")


if __name__ == "__main__":
    main()
