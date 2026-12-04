# KIE2004 Electronic Circuits II — Group 8 ECG Holter Amplifier (LTspice)

Standalone LTspice schematics, closed-loop SPICE batch netlists, and reproduction script for the KIE2004 Group 8 ECG Holter Amplifier assignment.

## Files Included

### 1. Standalone LTspice GUI Schematics (`.asc` — Built-in `UniversalOpAmp2`)
- `ecg_rectified_group8.asc` — Rectified 8-op-amp ECG Holter front-end (differential AC sweep & transient testbench, `COMMON` open; Figures 3, 5–8, 11, 13, and `.op` readout in §4.1).
- `ecg_faulty_group8.asc` — Faulty Figure 2 baseline (Fault 1 positive feedback at `U4A`, Fault 2 `R9` at `C2-C3` junction, and `R8` load; Figure 4 middle plot).
- `ecg_cmrr_group8.asc` — Closed-loop body-model common-mode testbench (`V_CM = 1 V AC`, `R_body_cm = 10 kOhm`, `R_rl_skin = 1 kOhm`, `0.1%` bridge mismatch; Figures 14a, 14b bottom plot, and 14c `.meas AC cmrr_50hz = 121.61 dB`).

### 2. Closed-Loop Batch SPICE Netlists (`.cir` — Includes `1.4 mA/ch` Supply Current Sources)
- `ecg_rectified_ac.cir` — AC sweep netlist (`1 Hz–100 kHz`; generates stage-by-stage and composite Bode curves for Figures 9–10).
- `ecg_rectified_cmrr.cir` — Closed-loop `1 V AC` common-mode body-model netlist (`1 Hz–1 kHz`; generates Figure 14b top curve, `121.60 dB` at `50 Hz`).
- `ecg_rectified_tran.cir` — Closed-loop body-model transient netlist (`2.0 mVp-p` 100 Hz differential + `500 mV` 50 Hz CM hum; generates Figure 4 top rectified trace, Figure 12, and §4.3 steady-state numbers).
- `ecg_faulty_tran.cir` — Faulty Figure 2 closed-loop transient netlist (generates Figure 4 top faulty `VO1`/`VO2` traces).

### 3. Automated Batch Runner & Plotter
- `run_full_simulation.py` — Invokes LTspice in batch mode on the `.cir` netlists, prints `.op`/AC/CMRR/transient metrics, and regenerates the Matplotlib verification plots (`fig_bode_*.png`, `fig_cmrr.png`, `fig_transient_stages.png`, `fig_fault_vs_rectified.png`).

> **Note on Quiescent Supply Current:** LTspice's generic `UniversalOpAmp2` macromodel draws zero DC supply current (`0 mA`) in the `.asc` `.op` analysis; the `11.20 mA` (`268.8 mW`) quiescent baseline is derived from the TI TL072 datasheet (`8 × 1.4 mA`) and modeled explicitly via supply current sources in the `.cir` batch netlists.
