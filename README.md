# KIE2004 Electronic Circuits II — Group 8 ECG Holter Amplifier (LTspice)

Standalone LTspice schematics using built-in components (`UniversalOpAmp2`, `res`, `cap`, `voltage`). No external `.lib` files required.

## Files
1. `ecg_rectified_group8.asc` — Rectified 8-op-amp ECG Holter front-end (differential AC sweep & transient testbench).
   - Default AC sweep: `V(vo1) = 40.83 dB`, `V(vo2) = 48.31 dB` peak (`47.31 Hz` to `211.42 Hz` `-3 dB` passband).
2. `ecg_faulty_group8.asc` — Faulty Figure 2 baseline (Fault 1 positive feedback at `U4A`, Fault 2 `R9` at `C2-C3` junction, and `R8` load).
   - Transient response: `V(vo1)` latches at `+10.44 V`, `V(vo2)` decays to `0 V` across coupling capacitor `C2`.
3. `ecg_cmrr_group8.asc` — Closed-loop body-model common-mode testbench (`V_CM = 1 V AC`, `R_body_cm = 10 kOhm`, `R_rl_skin = 1 kOhm`, `0.1%` bridge mismatch).
   - Plot `110/V(vo1)` or open **View -> SPICE Error Log (`Ctrl+L`)** to inspect `.meas AC` (`cmrr_50hz = 121.61 dB` at `50 Hz`).
