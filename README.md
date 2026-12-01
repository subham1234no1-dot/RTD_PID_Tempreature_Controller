# Smart Temperature Measurement & PID Control System

A Python simulation of a complete temperature-measurement and control system. It covers the sensor, signal conditioning, ADC, filtering, linearisation, calibration, system identification and PID control.

```
Heater ─► Process (FOPDT) ─► Pt100 RTD in thermowell ─► ¼ Wheatstone bridge ─► Instrumentation amp (G=10.9)
   ▲                                                                                         │
   └── SSR / PWM ◄── PID (anti-windup) ◄── 2-pt calibration ◄── CVD linearisation ◄── 50 Hz-null filter ◄── 12-bit ADC
```

## What it does
| Stage | Implementation |
|---|---|
| Sensor | Pt100 with IEC 60751 Callendar–Van Dusen model, 6 s thermowell lag |
| Signal conditioning | Quarter bridge (2.5 V excitation) + INA128-style amp, with injected gain error (+1.5 %), offset (+4 mV), noise and 50 Hz mains pickup |
| Data acquisition | 12-bit, 3.3 V ADC at 200 S/s |
| Filtering | 100 ms mains-synchronous averaging (an exact null at 50 Hz and its harmonics) |
| Linearisation | Closed-form inverse of the Callendar–Van Dusen equation |
| Calibration | Two-point (ice point 0 °C / boiling point 100 °C) gain-and-offset correction |
| System ID | Open-loop step test with a FOPDT fit by Smith's two-point method |
| Control | Discrete PID: derivative on measurement, derivative filter, clamping anti-windup, 0–100 % output |
| Tuning | Ziegler–Nichols reaction-curve PID compared with Skogestad SIMC PI |

## Key results
- Bridge non-linearity is **6.9 % FS**. Software linearisation removes it.
- Measurement error drops from **3.25 °C to 0.033 °C** after two-point calibration (resolution 0.03 °C/LSB).
- Mains-synchronous filtering gives a **26 dB noise reduction** (0.36 °C to 0.017 °C std).
- Identified model: K = 1.50 °C/%, τ = 120 s, θ = 14.1 s. The true values are 1.5, 120 s and 8 s delay + 6 s sensor lag, so the fit is within 1 %.
- Controller comparison:

| Controller | Step | Rise time | Overshoot | Settling (2 %) | Disturbance peak |
|---|---|---|---|---|---|
| ZN PID | 25 → 100 °C | 67 s | 3.2 % | 140 s | 1.9 °C |
| SIMC PI | 25 → 100 °C | 104 s | 0 % | 315 s | 3.9 °C |

  ZN responds faster and rejects disturbances better. Its derivative term amplifies sensor noise into the heater drive, which wears actuators. SIMC is smooth with no overshoot but is slower.

## Plots
![Closed-loop control](results/4_closed_loop_comparison.png)
![Sensor chain and calibration](results/1_sensor_chain.png)
![Noise filtering](results/2_noise_filtering.png)
![Step test and model identification](results/3_step_test_identification.png)

## Run
```
pip install -r requirements.txt
python rtd_pid_system.py
```
Plots and `summary.txt` are written to `results/`.

## CV bullet points
- Designed and simulated an end-to-end **Pt100 RTD temperature measurement chain** (Wheatstone bridge, instrumentation amplifier, 12-bit ADC). Applied Callendar–Van Dusen linearisation and two-point calibration, which reduced measurement error from 3.25 °C to 0.03 °C.
- Implemented a **mains-synchronous digital filter** that rejected 50 Hz interference and cut measurement noise by 26 dB.
- Identified a FOPDT process model from open-loop step-test data within 1 % of the true model. Tuned **PID controllers (Ziegler–Nichols and SIMC)** with anti-windup and compared overshoot, settling time, IAE and disturbance rejection.

## Possible hardware extension
ESP32/Arduino + MAX31865 (RTD-to-digital) + SSR + 100 W cartridge heater in an aluminium block. The PID class ports directly to C.
