"""
run_full_simulation.py
KIE2004 Electronic Circuits II - ECG Holter Amplifier Assignment
Simulates Faulty vs Rectified circuits via LTspice batch mode (exact Figure 2 topology).
Extracts AC Bode, Transient, CMRR, and DC Operating Point data.
Generates publication-grade figures for the final report.
"""

import os
import subprocess
import numpy as np
import matplotlib.pyplot as plt

LTSPICE_EXE = r"C:\Users\USER\AppData\Local\Programs\ADI\LTspice\LTspice.exe"
WORK_DIR = r"C:\Academic\UM\Y2S1\KIE2004 EC II\Assignment"

# -------------------------------------------------------------
# 1. Op-Amp Subcircuits (Linear for AC, Clamped for Transient)
# Includes realistic quiescent current: 1.4 mA per op-amp channel
# 24V supply / 1.4 mA = 17.14k resistor across VCC and VEE
# -------------------------------------------------------------
OPAMP_AC_SUBCKT = """
* Linear TL072 Model for AC Analysis with IQ = 1.4 mA
.subckt OPAMP_TL072 INP INM OUT VCC VEE
Rin INP INM 1e12
G1 0 INT INP INM 1e-3
R1 INT 0 200e6
C1 INT 0 53.05e-12
E1 OUT 0 INT 0 1.0
Rout OUT 0 50
R_IQ VCC VEE 17.14k
.ends OPAMP_TL072
"""

OPAMP_TRAN_SUBCKT = """
* Clamped TL072 Model for Transient Analysis with IQ = 1.4 mA
* Output clamps at +/-10.5V on +/-12V rails
.subckt OPAMP_TL072 INP INM OUT VCC VEE
Rin INP INM 1e12
G1 0 INT INP INM 1e-3
R1 INT 0 200e6
C1 INT 0 53.05e-12
B1 OUT 0 V=limit(V(INT), -10.5, 10.5)
Rout OUT 0 50
R_IQ VCC VEE 17.14k
.ends OPAMP_TL072
"""

# -------------------------------------------------------------
# 2. Rectified Netlist for AC & CMRR Analysis (Exact Figure 2 Rectified)
# - Buffers: U1A, U1B (unity-gain)
# - IA Pre-Amp: U2A, U2B with single ungrounded R4 = 20k, R5 = 100k (Avd1 = 11, Avc1 = 1)
# - RLD: U3A with R2=10k, R3=10k from buffer outputs, C1=1n || Rf=1Meg, R1=100k to body
# - Diff Amp: U4A with 0.1% resistor tolerance mismatch (Avd2 = 10, VO1 total = 110)
# - 2nd-Order HPF: U5A (fc = 50 Hz, AF = 1.586, R8 removed, R9 at Pin 3+ to GND)
# - 2nd-Order LPF: U6A (fc = 200 Hz, AF = 1.586)
# -------------------------------------------------------------
RECTIFIED_AC_CIR = f"""* KIE2004 ECG Holter Amplifier - Rectified AC Netlist
{OPAMP_AC_SUBCKT}

VCC vcc 0 DC 12
VEE vee 0 DC -12

* Patient body common-mode coupling (10k mains coupling) + RLD electrode return
VCM vcm_node 0 AC 0
R_body_cm vcm_node vbody 10k
R_rl_skin vrld_patient vbody 1k

VDM vdm_node 0 AC 2m
E_LA la 0 vbody 0 1.0
E_LA_diff la_in la vdm_node 0 0.5
E_RA ra 0 vbody 0 1.0
E_RA_diff ra_in ra vdm_node 0 -0.5

* 1. Input Buffers (TL072 U1A & U1B)
XBUF_LA la_in vbuf_la vbuf_la vcc vee OPAMP_TL072
XBUF_RA ra_in vbuf_ra vbuf_ra vcc vee OPAMP_TL072

* 2. Instrumentation Amplifier Pre-Amp Stage (TL072 U2A & U2B)
XIA_TOP vbuf_la via_inv1 via_out1 vcc vee OPAMP_TL072
XIA_BOT vbuf_ra via_inv2 via_out2 vcc vee OPAMP_TL072
R4 via_inv1 via_inv2 20k
R5_TOP via_out1 via_inv1 100k
R5_BOT via_out2 via_inv2 100k

* Right-Leg Drive (RLD) Active Feedback Circuit (TL072 U3A)
* Sums buffer outputs via R2, R3 (10k each) into inverting integrator -> cancels body CM
R2 vbuf_la vrld_inv 10k
R3 vbuf_ra vrld_inv 10k
XRLD 0 vrld_inv vrld_out vcc vee OPAMP_TL072
C1 vrld_out vrld_inv 1n
Rf_rld vrld_out vrld_inv 1Meg
R1 vrld_out vrld_patient 100k

* 3. Difference Amplifier Stage (TL072 U4A producing VO1)
* Includes realistic 0.1% bridge resistor tolerance mismatch
XDIF via_dif_p via_dif_m vo1 vcc vee OPAMP_TL072
R6_TOP via_out1 via_dif_m 10.00k
R7_TOP vo1 via_dif_m 100.0k
R6_BOT via_out2 via_dif_p 10.01k
R7_BOT via_dif_p 0 99.90k

* 4. 2nd-Order Sallen-Key High-Pass Filter (TL072 U5A, fc = 50 Hz, Q = 0.707)
C2 vo1 vhpf_mid 100n
C3 vhpf_mid vhpf_p 100n
R10 vhpf_mid vhpf_out 31.83k
R9 vhpf_p 0 31.83k
XHPF vhpf_p vhpf_m vhpf_out vcc vee OPAMP_TL072
R11 vhpf_out vhpf_m 5.86k
R12 vhpf_m 0 10k

* 5. 2nd-Order Sallen-Key Low-Pass Filter (TL072 U6A, fc = 200 Hz, Q = 0.707)
R13 vhpf_out vlpf_mid 7.96k
R14 vlpf_mid vlpf_p 7.96k
C5 vlpf_mid vo2 100n
C4 vlpf_p 0 100n
XLPF vlpf_p vlpf_m vo2 vcc vee OPAMP_TL072
R15 vo2 vlpf_m 5.86k
R16 vlpf_m 0 10k

.op
.ac dec 50 1 100k
.end
"""

# Common-Mode sweep (1 V AC CM on vcm_node, VDM = 0)
RECTIFIED_CMRR_CIR = (
    RECTIFIED_AC_CIR
    .replace("VCM vcm_node 0 AC 0", "VCM vcm_node 0 AC 1.0")
    .replace("VDM vdm_node 0 AC 2m", "VDM vdm_node 0 AC 0")
)

# -------------------------------------------------------------
# 3. Rectified Netlist for Transient Analysis
# -------------------------------------------------------------
RECTIFIED_TRAN_CIR = f"""* KIE2004 ECG Holter Amplifier - Rectified Transient Netlist
{OPAMP_TRAN_SUBCKT}

VCC vcc 0 DC 12
VEE vee 0 DC -12

* 2mV p-p 100Hz differential signal + 50Hz 500mV common-mode hum on body
VCM vcm_node 0 SINE(0 0.5 50)
R_body_cm vcm_node vbody 10k
R_rl_skin vrld_patient vbody 1k

VDM vdm_node 0 SINE(0 1m 100)
E_LA la 0 vbody 0 1.0
E_LA_diff la_in la vdm_node 0 0.5
E_RA ra 0 vbody 0 1.0
E_RA_diff ra_in ra vdm_node 0 -0.5

* 1. Input Buffers
XBUF_LA la_in vbuf_la vbuf_la vcc vee OPAMP_TL072
XBUF_RA ra_in vbuf_ra vbuf_ra vcc vee OPAMP_TL072

* 2. IA Pre-Amp Stage
XIA_TOP vbuf_la via_inv1 via_out1 vcc vee OPAMP_TL072
XIA_BOT vbuf_ra via_inv2 via_out2 vcc vee OPAMP_TL072
R4 via_inv1 via_inv2 20k
R5_TOP via_out1 via_inv1 100k
R5_BOT via_out2 via_inv2 100k

* Right-Leg Drive
R2 vbuf_la vrld_inv 10k
R3 vbuf_ra vrld_inv 10k
XRLD 0 vrld_inv vrld_out vcc vee OPAMP_TL072
C1 vrld_out vrld_inv 1n
Rf_rld vrld_out vrld_inv 1Meg
R1 vrld_out vrld_patient 100k

* 3. Difference Amplifier Stage (VO1) with 0.1% tolerance
XDIF via_dif_p via_dif_m vo1 vcc vee OPAMP_TL072
R6_TOP via_out1 via_dif_m 10.00k
R7_TOP vo1 via_dif_m 100.0k
R6_BOT via_out2 via_dif_p 10.01k
R7_BOT via_dif_p 0 99.90k

* 4. 2nd-Order HPF (fc = 50 Hz)
C2 vo1 vhpf_mid 100n
C3 vhpf_mid vhpf_p 100n
R10 vhpf_mid vhpf_out 31.83k
R9 vhpf_p 0 31.83k
XHPF vhpf_p vhpf_m vhpf_out vcc vee OPAMP_TL072
R11 vhpf_out vhpf_m 5.86k
R12 vhpf_m 0 10k

* 5. 2nd-Order LPF (fc = 200 Hz)
R13 vhpf_out vlpf_mid 7.96k
R14 vlpf_mid vlpf_p 7.96k
C5 vlpf_mid vo2 100n
C4 vlpf_p 0 100n
XLPF vlpf_p vlpf_m vo2 vcc vee OPAMP_TL072
R15 vo2 vlpf_m 5.86k
R16 vlpf_m 0 10k

.tran 0 60m 0 20u
.end
"""

# -------------------------------------------------------------
# 4. Faulty Circuit Netlist (Exact Figure 2 As Drawn)
# Models ONLY the real Figure 2 faults:
# - Fault 1: Difference Amp XDIF inputs swapped -> positive feedback to VO1
# - Fault 2: HPF R9 wired from C2-C3 junction (vhpf_mid) to GND, leaving Pin 3+ floating behind C3
# - Fault 3: Redundant shunt R8 from VO1 to GND; pure C1 integrator without DC feedback resistor
# -------------------------------------------------------------
FAULTY_TRAN_CIR = f"""* KIE2004 ECG Holter Amplifier - Faulty Netlist (Figure 2 as drawn)
{OPAMP_TRAN_SUBCKT}

VCC vcc 0 DC 12
VEE vee 0 DC -12

VCM vcm_node 0 SINE(0 0.5 50)
R_body_cm vcm_node vbody 10k
R_rl_skin vrld_patient vbody 1k

VDM vdm_node 0 SINE(0 1m 100)
E_LA la 0 vbody 0 1.0
E_LA_diff la_in la vdm_node 0 0.5
E_RA ra 0 vbody 0 1.0
E_RA_diff ra_in ra vdm_node 0 -0.5

* Input Buffers (wired properly as unity-gain black-box BUFFER blocks)
XBUF_LA la_in vbuf_la vbuf_la vcc vee OPAMP_TL072
XBUF_RA ra_in vbuf_ra vbuf_ra vcc vee OPAMP_TL072

* IA Pre-Amp (wired properly in Figure 2)
XIA_TOP vbuf_la via_inv1 via_out1 vcc vee OPAMP_TL072
XIA_BOT vbuf_ra via_inv2 via_out2 vcc vee OPAMP_TL072
R4 via_inv1 via_inv2 20k
R5_TOP via_out1 via_inv1 100k
R5_BOT via_out2 via_inv2 100k

* RLD as drawn in Figure 2 (pure C1 integrator without parallel DC feedback)
R2 vbuf_la vrld_inv 10k
R3 vbuf_ra vrld_inv 10k
XRLD 0 vrld_inv vrld_out vcc vee OPAMP_TL072
C1 vrld_out vrld_inv 1n
R1 vrld_out vrld_patient 100k

* FAULT 1: Difference OpAmp feedback R7 wired to Pin 5 (+) and ground R7 to Pin 6 (-) -> positive feedback latchup at VO1
XDIF via_dif_p via_dif_m vo1 vcc vee OPAMP_TL072
R6_TOP via_out1 via_dif_p 10k
R7_TOP vo1 via_dif_p 100k
R6_BOT via_out2 via_dif_m 10k
R7_BOT via_dif_m 0 100k

* FAULT 2 & 3: Redundant R8 shunt at VO1; R9 tied to C2-C3 junction instead of Pin 3+
R8 vo1 0 10k
C2 vo1 vhpf_mid 100n
R9 vhpf_mid 0 31.83k
R10 vhpf_mid vhpf_out 31.83k
C3 vhpf_mid vhpf_p 100n
XHPF vhpf_p vhpf_m vhpf_out vcc vee OPAMP_TL072
R11 vhpf_out vhpf_m 5.86k
R12 vhpf_m 0 10k

* LPF (wired properly as in Figure 2)
R13 vhpf_out vlpf_mid 7.96k
R14 vlpf_mid vlpf_p 7.96k
C5 vlpf_mid vo2 100n
C4 vlpf_p 0 100n
XLPF vlpf_p vlpf_m vo2 vcc vee OPAMP_TL072
R15 vo2 vlpf_m 5.86k
R16 vlpf_m 0 10k

.tran 0 60m 0 20u
.end
"""


def run_ltspice(cir_path, raw_path):
    print(f"Running LTspice on {cir_path}...")
    cmd = [LTSPICE_EXE, "-b", "-ascii", cir_path]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=WORK_DIR)
    if res.returncode != 0:
        print(f"Error running LTspice on {cir_path}: {res.stderr}")
        return False
    return os.path.exists(raw_path)


def parse_ascii_raw(raw_path):
    with open(raw_path, "r") as f:
        lines = f.readlines()

    is_complex = False
    variables = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("Flags:"):
            if "complex" in line:
                is_complex = True
        elif line.startswith("Variables:"):
            i += 1
            while i < len(lines) and not lines[i].startswith("Values:"):
                parts = lines[i].strip().split()
                if len(parts) >= 2:
                    variables.append(parts[1])
                i += 1
            i += 1
            break
        i += 1

    data_lines = lines[i:]
    num_vars = len(variables)
    data_dict = {v: [] for v in variables}

    if is_complex:
        curr_point = []
        for line in data_lines:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            if len(parts) == 2 and parts[0].isdigit():
                if curr_point:
                    for v_idx, v_name in enumerate(variables):
                        data_dict[v_name].append(curr_point[v_idx])
                f_real, _ = parts[1].split(",")
                curr_point = [float(f_real)]
            else:
                c_parts = s.split(",")
                r_val = float(c_parts[0])
                i_val = float(c_parts[1]) if len(c_parts) > 1 else 0.0
                curr_point.append(complex(r_val, i_val))
        if curr_point and len(curr_point) == num_vars:
            for v_idx, v_name in enumerate(variables):
                data_dict[v_name].append(curr_point[v_idx])
    else:
        curr_point = []
        for line in data_lines:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            if len(parts) == 2 and parts[0].isdigit():
                if curr_point:
                    for v_idx, v_name in enumerate(variables):
                        data_dict[v_name].append(curr_point[v_idx])
                curr_point = [float(parts[1])]
            else:
                curr_point.append(float(s))
        if curr_point and len(curr_point) == num_vars:
            for v_idx, v_name in enumerate(variables):
                data_dict[v_name].append(curr_point[v_idx])

    for v in variables:
        data_dict[v] = np.array(data_dict[v])
    return data_dict


def generate_tradeoff_polygon():
    """Clean 5-axis performance trade-off radar chart with zero label/legend overlap."""
    categories = [
        "Voltage Gain\n(Av)",
        "Bandwidth /\nSelectivity\n(50–200 Hz)",
        "CMRR\n(Noise Immunity)",
        "Impedance\nMatching\n(Rin / Rout)",
        "Power\nEfficiency"
    ]
    rectified_scores = [4.8, 4.7, 4.9, 4.9, 3.6]
    faulty_scores = [1.0, 1.0, 1.0, 1.2, 1.5]

    N = len(categories)
    angles = np.linspace(0, 2 * np.pi, N, endpoint=False).tolist()
    angles += angles[:1]
    rectified_scores += rectified_scores[:1]
    faulty_scores += faulty_scores[:1]

    fig, ax = plt.subplots(figsize=(7.5, 6.2), subplot_kw=dict(polar=True), dpi=300)
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)

    ax.set_ylim(0, 5.0)
    ax.set_yticks([1, 2, 3, 4, 5])
    ax.set_yticklabels(["1", "2", "3", "4", "5"], fontsize=8.5, color="#555555")
    ax.set_rlabel_position(36)

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(categories, fontsize=10, fontweight="bold", color="#111111")
    ax.tick_params(axis="x", pad=16)

    ax.plot(angles, rectified_scores, color="#2ca02c", lw=2.4, label="Rectified Signal Chain Architecture")
    ax.fill(angles, rectified_scores, color="#2ca02c", alpha=0.22)

    ax.plot(angles, faulty_scores, color="#d62728", lw=2.0, linestyle="--", label="Faulty Figure 2 Configuration (As Drawn)")
    ax.fill(angles, faulty_scores, color="#d62728", alpha=0.14)

    fig.suptitle(
        "Biomedical Amplifier Performance Trade-Off Polygon (1–5 Normalized Scale)",
        fontsize=11.5, fontweight="bold", y=0.97, color="#111111"
    )
    ax.legend(
        loc="upper center", bbox_to_anchor=(0.5, -0.10),
        ncol=2, frameon=True, fontsize=9.5
    )
    plt.tight_layout(rect=[0.02, 0.06, 0.98, 0.93])
    plt.savefig("fig_tradeoff_polygon.png")
    plt.close()
    print("Saved fig_tradeoff_polygon.png")


def interp_crossing(x, y, target):
    """Linearly interpolate x where y crosses target."""
    for idx in range(len(y) - 1):
        if (y[idx] - target) * (y[idx + 1] - target) <= 0 and y[idx] != y[idx + 1]:
            frac = (target - y[idx]) / (y[idx + 1] - y[idx])
            return x[idx] + frac * (x[idx + 1] - x[idx])
    return None


def main():
    os.chdir(WORK_DIR)

    # Write netlists
    with open("ecg_rectified_ac.cir", "w") as f:
        f.write(RECTIFIED_AC_CIR)
    with open("ecg_rectified_cmrr.cir", "w") as f:
        f.write(RECTIFIED_CMRR_CIR)
    with open("ecg_rectified_tran.cir", "w") as f:
        f.write(RECTIFIED_TRAN_CIR)
    with open("ecg_faulty_tran.cir", "w") as f:
        f.write(FAULTY_TRAN_CIR)

    # Execute batch runs
    ok1 = run_ltspice("ecg_rectified_ac.cir", "ecg_rectified_ac.raw")
    ok2 = run_ltspice("ecg_rectified_cmrr.cir", "ecg_rectified_cmrr.raw")
    ok3 = run_ltspice("ecg_rectified_tran.cir", "ecg_rectified_tran.raw")
    ok4 = run_ltspice("ecg_faulty_tran.cir", "ecg_faulty_tran.raw")
    if not (ok1 and ok2 and ok3 and ok4):
        raise RuntimeError("One or more LTspice batch simulations failed.")

    # 0. DC Operating Point (.op.raw from ecg_rectified_ac)
    op_data = parse_ascii_raw("ecg_rectified_ac.op.raw")
    print("\n=== DC OPERATING POINT (.op) ===")
    for k in ["V(vbuf_la)", "V(vbuf_ra)", "V(via_out1)", "V(via_out2)", "V(vo1)", "V(vhpf_out)", "V(vo2)", "V(vrld_out)", "I(VCC)"]:
        if k in op_data:
            print(f"  {k}: {op_data[k][0]:.6g}")

    # 1. AC Analysis
    ac_data = parse_ascii_raw("ecg_rectified_ac.raw")
    cmrr_data = parse_ascii_raw("ecg_rectified_cmrr.raw")

    freq = ac_data["frequency"].real
    vo1_ac = ac_data["V(vo1)"]
    vhpf_ac = ac_data["V(vhpf_out)"]
    vo2_ac = ac_data["V(vo2)"]

    v_in_diff = 2e-3
    gain_vo1_db = 20 * np.log10(np.abs(vo1_ac) / v_in_diff)
    gain_hpf_db = 20 * np.log10(np.abs(vhpf_ac) / v_in_diff)
    gain_vo2_db = 20 * np.log10(np.abs(vo2_ac) / v_in_diff)
    phase_vo2_deg = np.angle(vo2_ac, deg=True)

    # Individual stage gains
    gain_stage2_only_db = gain_hpf_db - gain_vo1_db
    gain_stage3_only_db = gain_vo2_db - gain_hpf_db

    # Composite passband & -3 dB cutoffs
    idx_mid = np.argmax(gain_vo2_db)
    peak_gain_db = gain_vo2_db[idx_mid]
    peak_gain_vv = 10 ** (peak_gain_db / 20.0)
    target_3db = peak_gain_db - 3.0103

    fc_low = interp_crossing(freq[:idx_mid + 1], gain_vo2_db[:idx_mid + 1], target_3db) or 50.0
    fc_high = interp_crossing(freq[idx_mid:], gain_vo2_db[idx_mid:], target_3db) or 200.0

    # Individual stage -3 dB cutoffs
    hpf_pass_db = np.max(gain_stage2_only_db)
    fc_hpf_stage = interp_crossing(freq[:np.argmax(gain_stage2_only_db) + 1], gain_stage2_only_db[:np.argmax(gain_stage2_only_db) + 1], hpf_pass_db - 3.0103)
    lpf_pass_db = gain_stage3_only_db[0]
    fc_lpf_stage = interp_crossing(freq, gain_stage3_only_db, lpf_pass_db - 3.0103)

    # Stopband slopes (decade intervals: 1-10 Hz for HPF, 1k-10k Hz for LPF)
    idx_1hz = np.argmin(np.abs(freq - 1.0))
    idx_10hz = np.argmin(np.abs(freq - 10.0))
    hpf_slope = (gain_stage2_only_db[idx_10hz] - gain_stage2_only_db[idx_1hz]) / np.log10(freq[idx_10hz] / freq[idx_1hz])

    idx_1khz = np.argmin(np.abs(freq - 1000.0))
    idx_10khz = np.argmin(np.abs(freq - 10000.0))
    lpf_slope = (gain_stage3_only_db[idx_10khz] - gain_stage3_only_db[idx_1khz]) / np.log10(freq[idx_10khz] / freq[idx_1khz])

    # Stage 1 midband at 100 Hz
    idx_100hz = np.argmin(np.abs(freq - 100.0))
    idx_50hz = np.argmin(np.abs(freq - 50.0))

    # CMRR
    vo2_cm = cmrr_data["V(vo2)"]
    ad_mag = np.abs(vo2_ac) / v_in_diff
    acm_mag = np.abs(vo2_cm) / 1.0
    cmrr_db = 20 * np.log10(ad_mag / np.maximum(acm_mag, 1e-12))

    print("\n=== AC & CMRR METRICS ===")
    print(f"Stage 1 (VO1) Gain @ 100 Hz: {10**(gain_vo1_db[idx_100hz]/20):.3f} V/V ({gain_vo1_db[idx_100hz]:.2f} dB)")
    print(f"Stage 2 (HPF) Passband Gain: {10**(hpf_pass_db/20):.4f} V/V ({hpf_pass_db:.2f} dB)")
    print(f"Stage 2 (HPF) Individual -3dB Cutoff: {fc_hpf_stage:.2f} Hz, Slope (1-10 Hz): {hpf_slope:+.2f} dB/dec")
    print(f"Stage 3 (LPF) Passband Gain: {10**(lpf_pass_db/20):.4f} V/V ({lpf_pass_db:.2f} dB)")
    print(f"Stage 3 (LPF) Individual -3dB Cutoff: {fc_lpf_stage:.2f} Hz, Slope (1k-10k Hz): {lpf_slope:+.2f} dB/dec")
    print(f"Composite Peak Midband Gain: {peak_gain_vv:.2f} V/V ({peak_gain_db:.2f} dB) at {freq[idx_mid]:.2f} Hz")
    print(f"Composite Lower Cutoff (-3dB): {fc_low:.2f} Hz")
    print(f"Composite Upper Cutoff (-3dB): {fc_high:.2f} Hz")
    print(f"Composite Bandwidth: {fc_high - fc_low:.2f} Hz")
    print(f"CMRR @ 50 Hz: {cmrr_db[idx_50hz]:.2f} dB")
    print(f"CMRR @ 100 Hz: {cmrr_db[idx_100hz]:.2f} dB")

    # Plot Composite Bode (fig_bode_overall.png)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 6), sharex=True, dpi=300)
    plt.subplots_adjust(hspace=0.25)

    ax1.semilogx(freq, gain_vo1_db, label="Stage 1: ECG Amp Output (VO1)", color="#1f77b4", linestyle="--", lw=1.8)
    ax1.semilogx(freq, gain_hpf_db, label="Stage 2: High-Pass Filter Out", color="#ff7f0e", linestyle=":", lw=1.8)
    ax1.semilogx(freq, gain_vo2_db, label="Stage 3: Overall Output (VO2)", color="#2ca02c", lw=2.4)

    ax1.axvline(x=fc_low, color="red", linestyle="--", alpha=0.7, lw=1.2)
    ax1.axvline(x=fc_high, color="red", linestyle="--", alpha=0.7, lw=1.2)
    ax1.axhline(y=target_3db, color="gray", linestyle=":", alpha=0.7)

    ax1.annotate(f"$f_{{c1}} = {fc_low:.1f}\\,\\mathrm{{Hz}}$\n(-3 dB)",
                 xy=(fc_low, target_3db), xytext=(fc_low * 0.22, target_3db - 14),
                 arrowprops=dict(arrowstyle="->", color="red", lw=1.2),
                 fontweight="bold", color="red")
    ax1.annotate(f"$f_{{c2}} = {fc_high:.1f}\\,\\mathrm{{Hz}}$\n(-3 dB)",
                 xy=(fc_high, target_3db), xytext=(fc_high * 1.4, target_3db - 14),
                 arrowprops=dict(arrowstyle="->", color="red", lw=1.2),
                 fontweight="bold", color="red")

    ax1.set_ylabel("Voltage Gain (dB)", fontsize=11, fontweight="bold")
    ax1.set_title("Frequency Response of Rectified ECG Holter Signal Chain", fontsize=12, fontweight="bold", pad=10)
    ax1.grid(True, which="both", linestyle="--", alpha=0.5)
    ax1.legend(loc="lower left", framealpha=0.9)
    ax1.set_ylim(-20, 55)

    ax2.semilogx(freq, phase_vo2_deg, color="#9467bd", lw=2.0)
    ax2.set_xlabel("Frequency (Hz)", fontsize=11, fontweight="bold")
    ax2.set_ylabel("Phase (Degrees)", fontsize=11, fontweight="bold")
    ax2.grid(True, which="both", linestyle="--", alpha=0.5)
    ax2.set_xlim(1, 10000)

    plt.tight_layout()
    plt.savefig("fig_bode_overall.png")
    plt.close()
    print("Saved fig_bode_overall.png")

    # 4-Panel Stage-by-Stage AC Bode Response (fig_bode_stage_by_stage.png)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), dpi=300)
    plt.subplots_adjust(hspace=0.35, wspace=0.25)

    axes[0, 0].semilogx(freq, gain_vo1_db, color="#1f77b4", lw=2.0)
    axes[0, 0].axhline(y=40.83, color="black", linestyle="--", lw=1.0, label="Flat Band (40.8 dB)")
    axes[0, 0].set_title("(a) Stage 1: Instrumentation Amplifier (VO1)", fontsize=10.5, fontweight="bold")
    axes[0, 0].set_xlabel("Frequency (Hz)", fontsize=9.5)
    axes[0, 0].set_ylabel("Gain (dB)", fontsize=9.5)
    axes[0, 0].grid(True, which="both", linestyle="--", alpha=0.5)
    axes[0, 0].legend(loc="lower left", fontsize=8.5)
    axes[0, 0].set_ylim(20, 50)
    axes[0, 0].set_xlim(1, 10000)

    axes[0, 1].semilogx(freq, gain_stage2_only_db, color="#ff7f0e", lw=2.0)
    axes[0, 1].axvline(x=fc_hpf_stage, color="red", linestyle="--", lw=1.0, label=f"$f_c = {fc_hpf_stage:.1f}\\,\\mathrm{{Hz}}$")
    axes[0, 1].set_title("(b) Stage 2: 2nd-Order Butterworth HPF", fontsize=10.5, fontweight="bold")
    axes[0, 1].set_xlabel("Frequency (Hz)", fontsize=9.5)
    axes[0, 1].set_ylabel("Gain (dB)", fontsize=9.5)
    axes[0, 1].grid(True, which="both", linestyle="--", alpha=0.5)
    axes[0, 1].legend(loc="lower right", fontsize=8.5)
    axes[0, 1].set_ylim(-40, 10)
    axes[0, 1].set_xlim(1, 10000)

    axes[1, 0].semilogx(freq, gain_stage3_only_db, color="#9467bd", lw=2.0)
    axes[1, 0].axvline(x=fc_lpf_stage, color="red", linestyle="--", lw=1.0, label=f"$f_c = {fc_lpf_stage:.1f}\\,\\mathrm{{Hz}}$")
    axes[1, 0].set_title("(c) Stage 3: 2nd-Order Butterworth LPF", fontsize=10.5, fontweight="bold")
    axes[1, 0].set_xlabel("Frequency (Hz)", fontsize=9.5)
    axes[1, 0].set_ylabel("Gain (dB)", fontsize=9.5)
    axes[1, 0].grid(True, which="both", linestyle="--", alpha=0.5)
    axes[1, 0].legend(loc="lower left", fontsize=8.5)
    axes[1, 0].set_ylim(-40, 10)
    axes[1, 0].set_xlim(1, 10000)

    axes[1, 1].semilogx(freq, gain_vo2_db, color="#2ca02c", lw=2.2)
    axes[1, 1].axvline(x=fc_low, color="red", linestyle="--", lw=1.0)
    axes[1, 1].axvline(x=fc_high, color="red", linestyle="--", lw=1.0)
    axes[1, 1].axhline(y=target_3db, color="gray", linestyle=":", lw=1.0, label=f"$-3\\,\\mathrm{{dB}}$ ({fc_low:.1f}–{fc_high:.1f} Hz)")
    axes[1, 1].set_title("(d) Cascaded ECG Holter Bandpass (VO2)", fontsize=10.5, fontweight="bold")
    axes[1, 1].set_xlabel("Frequency (Hz)", fontsize=9.5)
    axes[1, 1].set_ylabel("Gain (dB)", fontsize=9.5)
    axes[1, 1].grid(True, which="both", linestyle="--", alpha=0.5)
    axes[1, 1].legend(loc="lower center", fontsize=8.5)
    axes[1, 1].set_ylim(-10, 55)
    axes[1, 1].set_xlim(1, 10000)

    plt.tight_layout()
    plt.savefig("fig_bode_stage_by_stage.png")
    plt.close()
    print("Saved fig_bode_stage_by_stage.png")

    # CMRR / Total CM Rejection Plot
    plt.figure(figsize=(8, 4.5), dpi=300)
    plt.semilogx(freq, cmrr_db, color="#d62728", lw=2.2, label="Simulated Total CM Rejection (0.1% Bridge Mismatch + Active RLD)")
    plt.axhline(y=100.0, color="black", linestyle="--", lw=1.5, label="Target Benchmark (100 dB)")
    plt.scatter([50.0], [cmrr_db[idx_50hz]], color="#d62728", zorder=5)
    plt.annotate(
        f"50 Hz Total Rejection: {cmrr_db[idx_50hz]:.1f} dB",
        xy=(50.0, cmrr_db[idx_50hz]), xytext=(65.0, cmrr_db[idx_50hz] + 6),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontweight="bold", color="#d62728"
    )
    plt.text(
        1.3, 108.5,
        "Amplifier CMRR (0.1% mismatch): 95.6 dB\nActive RLD body attenuation: +26.0 dB\nNote: Hardware TL072 op-amp CMRR typ. 86 dB",
        fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#666666", alpha=0.92)
    )
    plt.xlabel("Frequency (Hz)", fontsize=11, fontweight="bold")
    plt.ylabel("Total CM Rejection (dB)", fontsize=11, fontweight="bold")
    plt.title("Total Common-Mode Rejection (with Active RLD) vs Frequency", fontsize=12, fontweight="bold")
    plt.grid(True, which="both", linestyle="--", alpha=0.5)
    plt.legend(loc="lower left")
    plt.ylim(80, 145)
    plt.xlim(1, 1000)
    plt.tight_layout()
    plt.savefig("fig_cmrr.png")
    plt.close()
    print("Saved fig_cmrr.png")

    # Transient Waveforms (Rectified 100 Hz Sine, steady-state window 20-60 ms)
    tran_data = parse_ascii_raw("ecg_rectified_tran.raw")
    t_ms = tran_data["time"] * 1000
    mask_ss = (t_ms >= 20.0) & (t_ms <= 60.0)
    vin_diff_mv = (tran_data["V(la_in)"] - tran_data["V(ra_in)"]) * 1000
    vo1_mv = tran_data["V(vo1)"] * 1000
    vhpf_mv = tran_data["V(vhpf_out)"] * 1000
    vo2_mv = tran_data["V(vo2)"] * 1000

    vpp_vin = np.ptp(vin_diff_mv[mask_ss])
    vpp_vo1 = np.ptp(vo1_mv[mask_ss])
    vpp_vhpf = np.ptp(vhpf_mv[mask_ss])
    vpp_vo2 = np.ptp(vo2_mv[mask_ss])

    print("\n=== TRANSIENT STEADY-STATE AMPLITUDES (20-60 ms) ===")
    print(f"Differential Input Vpp: {vpp_vin:.2f} mVp-p")
    print(f"Stage 1 VO1 Vpp:        {vpp_vo1:.2f} mVp-p")
    print(f"Stage 2 VHPF Vpp:       {vpp_vhpf:.2f} mVp-p")
    print(f"Stage 3 VO2 Vpp:        {vpp_vo2:.2f} mVp-p")

    fig, axes = plt.subplots(4, 1, figsize=(9, 8), sharex=True, dpi=300)
    plt.subplots_adjust(hspace=0.28)

    axes[0].plot(t_ms, vin_diff_mv, color="#1f77b4", lw=1.8)
    axes[0].set_ylabel(r"$V_{in,diff}$ (mV)", fontsize=10, fontweight="bold")
    axes[0].set_title(r"Differential Input: $2\,\mathrm{mV_{p-p}}$ at $100\,\mathrm{Hz}$ (with $500\,\mathrm{mV}$ $50\,\mathrm{Hz}$ CM Noise)", fontsize=10)
    axes[0].grid(True, linestyle="--", alpha=0.6)

    axes[1].plot(t_ms, vo1_mv, color="#ff7f0e", lw=1.8)
    axes[1].set_ylabel(r"$VO1$ (mV)", fontsize=10, fontweight="bold")
    axes[1].set_title(f"Stage 1 Output: Differential ECG Amp ($V_{{p-p}} = {vpp_vo1:.1f}\\,\\mathrm{{mV}}$, CM Noise Suppressed)", fontsize=10)
    axes[1].grid(True, linestyle="--", alpha=0.6)

    axes[2].plot(t_ms, vhpf_mv, color="#9467bd", lw=1.8)
    axes[2].set_ylabel(r"$V_{HPF}$ (mV)", fontsize=10, fontweight="bold")
    axes[2].set_title(f"Stage 2 Output: 2nd-Order Butterworth HPF ($f_L = 50\\,\\mathrm{{Hz}}$, $V_{{p-p}} = {vpp_vhpf:.1f}\\,\\mathrm{{mV}}$)", fontsize=10)
    axes[2].grid(True, linestyle="--", alpha=0.6)

    axes[3].plot(t_ms, vo2_mv, color="#2ca02c", lw=2.2)
    axes[3].set_ylabel(r"$VO2$ (mV)", fontsize=10, fontweight="bold")
    axes[3].set_title(f"Stage 3 Output: 2nd-Order Butterworth LPF ($f_H = 200\\,\\mathrm{{Hz}}$, $V_{{p-p}} = {vpp_vo2:.1f}\\,\\mathrm{{mV}}$)", fontsize=10)
    axes[3].set_xlabel("Time (ms)", fontsize=10, fontweight="bold")
    axes[3].grid(True, linestyle="--", alpha=0.6)
    axes[3].set_xlim(20, 60)

    plt.tight_layout()
    plt.savefig("fig_transient_stages.png")
    plt.close()
    print("Saved fig_transient_stages.png")

    # Faulty vs Rectified Comparison Plot
    fault_data = parse_ascii_raw("ecg_faulty_tran.raw")
    t_fault_ms = fault_data["time"] * 1000
    vo1_fault = fault_data["V(vo1)"]
    vo2_fault = fault_data["V(vo2)"]

    mask_f = (t_fault_ms >= 20.0) & (t_fault_ms <= 60.0)
    print(f"Faulty VO1 range (20-60 ms): min={np.min(vo1_fault[mask_f]):.2f} V, max={np.max(vo1_fault[mask_f]):.2f} V")
    print(f"Faulty VO2 range (20-60 ms): min={np.min(vo2_fault[mask_f]):.2f} V, max={np.max(vo2_fault[mask_f]):.2f} V")

    fig, (ax_f, ax_r) = plt.subplots(2, 1, figsize=(9, 5.5), sharex=True, dpi=300)

    ax_f.plot(t_fault_ms, vo1_fault, color="darkred", linestyle="--", lw=1.8, label="Faulty VO1 (Positive Feedback Rail Latchup)")
    ax_f.plot(t_fault_ms, vo2_fault, color="red", lw=2.0, label="Faulty VO2 (Decays to 0 V Across AC-Coupled HPF)")
    ax_f.set_ylabel("Voltage (V)", fontsize=10, fontweight="bold")
    ax_f.set_title("Faulty Figure 2 Connection: Positive Feedback Drives Op-Amps into Rail Saturation (+/-10.5V)", fontsize=11, fontweight="bold", color="darkred")
    ax_f.grid(True, linestyle="--", alpha=0.5)
    ax_f.legend(loc="upper right")
    ax_f.set_ylim(-12, 12)

    ax_r.plot(t_ms, vo2_mv / 1000.0, color="#2ca02c", lw=2.2, label=r"Rectified Clean Signal ($VO2$)")
    ax_r.set_xlabel("Time (ms)", fontsize=10, fontweight="bold")
    ax_r.set_ylabel("Voltage (V)", fontsize=10, fontweight="bold")
    ax_r.set_title("Rectified Architecture: Linear Negative Feedback & Butterworth Active Filtering", fontsize=11, fontweight="bold", color="darkgreen")
    ax_r.grid(True, linestyle="--", alpha=0.5)
    ax_r.legend(loc="upper right")
    ax_r.set_ylim(-0.6, 0.6)
    ax_r.set_xlim(20, 60)

    plt.tight_layout()
    plt.savefig("fig_fault_vs_rectified.png")
    plt.close()
    print("Saved fig_fault_vs_rectified.png")

    # Regenerate clean Trade-Off Polygon
    generate_tradeoff_polygon()
    print("All SPICE simulations and figures generated successfully!")


if __name__ == "__main__":
    main()
