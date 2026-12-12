# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "matplotlib"]
# ///
"""Interactive quadrotor PID tuning simulator (X-frame). Python port of drone_pid_sim.m.

Sliders: roll / pitch setpoints, throttle (ArduPilot AltHold style:
50% = hold altitude, above/below = climb/descend), and Kp/Ki/Kd for
the roll, pitch and climb-rate loops. Runs in real time.

Run:  uv run drone_pid_sim.py
"""
import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
from matplotlib.widgets import Button, CheckButtons, Slider

# ---------------- Parameters ----------------
P = dict(
    m=1.5,              # kg
    g=9.81,
    Ixx=0.02,           # kg*m^2
    Iyy=0.02,
    Ipm=0.02 / 1.5,     # inertia per kg (scales with mass)
    L=0.25,             # arm length, m
    Fmax=8.0,           # max thrust per motor, N
    tauM=0.04,          # motor/ESC time constant, s
    dt=0.002,           # physics + control step (500 Hz)
    tick=0.03,          # GUI period, s
    logDiv=10,          # log every 10 steps (50 Hz)
    Tview=10.0,         # seconds shown on plots
    maxVz=3.0,          # m/s at full stick
    kickTorque=0.5,     # N*m disturbance
    kickTime=0.05,      # s
)
P["d"] = P["L"] / math.sqrt(2)  # moment arm in X frame

# motor order: 1 FR, 2 FL, 3 RL, 4 RR
sR = np.array([-1, 1, 1, -1])  # +1 = left side  (raises roll torque)
sP = np.array([1, 1, -1, -1])  # +1 = front      (raises pitch torque)

# ---------------- Settings ----------------
gains = {"roll": [40.0, 5.0, 8.0], "pitch": [40.0, 5.0, 8.0], "alt": [4.0, 2.0, 0.2]}
GAIN_NAMES = ["Kp", "Ki", "Kd"]
sp = {"roll": 0.0, "pitch": 0.0, "thr": 50.0}
flags = {"link": True, "noise": False, "step": False, "paused": False}

N = round(P["Tview"] / (P["dt"] * P["logDiv"]))
rng = np.random.default_rng()


def clamp(x, a, b):
    return np.minimum(np.maximum(x, a), b)


def init_state():
    f = np.full(4, P["m"] * P["g"] / 4)
    return dict(t=0.0, phi=0.0, th=0.0, p=0.0, q=0.0, z=2.0, vz=0.0, f=f,
                iR=0.0, iP=0.0, iV=0.0, vzPrev=0.0, accF=0.0,
                kickT=0.0, kickAxis=0, phiSp=0.0, thSp=0.0, vzSp=0.0,
                u=f / P["Fmax"], logCnt=0)


def init_log():
    nv = lambda: np.full(N, np.nan)
    return dict(t=np.linspace(-P["Tview"], 0, N), phi=nv(), phiSp=nv(), th=nv(), thSp=nv(),
                vz=nv(), vzSp=nv(), z=nv(), u=np.full((4, N), np.nan))


S = init_state()
L = init_log()


def thr_to_vz(t):
    x = (t - 50) / 50
    if abs(x) < 0.1:
        x = 0.0
    else:
        x = (x - math.copysign(0.1, x)) / 0.9
    return x * P["maxVz"]


def pid_angle(e, rate, I, k):
    I = float(clamp(I + k[1] * e * P["dt"], -20, 20))
    return k[0] * e + I - k[2] * rate, I


def step():
    dt = P["dt"]
    # --- sensors ---
    nz = flags["noise"]
    nA, nW, nV = nz * math.radians(0.3), nz * math.radians(2), nz * 0.05
    phiM = S["phi"] + nA * rng.standard_normal()
    thM = S["th"] + nA * rng.standard_normal()
    pM = S["p"] + nW * rng.standard_normal()
    qM = S["q"] + nW * rng.standard_normal()
    vzM = S["vz"] + nV * rng.standard_normal()

    # --- setpoints ---
    S["phiSp"] = math.radians(sp["roll"])
    if flags["step"]:
        S["phiSp"] = math.radians(15) * ((S["t"] % 4) < 2)
    S["thSp"] = math.radians(sp["pitch"])
    S["vzSp"] = thr_to_vz(sp["thr"])

    # --- attitude PIDs (output = angular accel, D on gyro rate) ---
    aR, S["iR"] = pid_angle(S["phiSp"] - phiM, pM, S["iR"], gains["roll"])
    aP, S["iP"] = pid_angle(S["thSp"] - thM, qM, S["iP"], gains["pitch"])

    # --- climb-rate PID (D on measured accel, filtered) ---
    ka = gains["alt"]
    e = S["vzSp"] - vzM
    if not (S["z"] <= 0 and e < 0):
        S["iV"] = float(clamp(S["iV"] + ka[1] * e * dt, -5, 5))
    acc = (vzM - S["vzPrev"]) / dt
    S["vzPrev"] = vzM
    S["accF"] += (dt / 0.02) * (acc - S["accF"])
    aZ = ka[0] * e + S["iV"] - ka[2] * S["accF"]
    T = P["m"] * (P["g"] + aZ) / max(math.cos(phiM) * math.cos(thM), 0.5)

    # --- mixer ---
    fCmd = T / 4 + sR * (P["Ixx"] * aR) / (4 * P["d"]) + sP * (P["Iyy"] * aP) / (4 * P["d"])
    S["u"] = clamp(fCmd / P["Fmax"], 0, 1)

    # --- motors ---
    S["f"] = S["f"] + dt / P["tauM"] * (S["u"] * P["Fmax"] - S["f"])

    # --- rigid body (decoupled small-angle attitude) ---
    tR = P["d"] * np.sum(sR * S["f"]) - 0.005 * S["p"]
    tP = P["d"] * np.sum(sP * S["f"]) - 0.005 * S["q"]
    if S["kickT"] > 0:
        if S["kickAxis"] == 1:
            tR += P["kickTorque"]
        else:
            tP += P["kickTorque"]
        S["kickT"] -= dt
    S["p"] += dt * tR / P["Ixx"]
    S["phi"] += dt * S["p"]
    S["q"] += dt * tP / P["Iyy"]
    S["th"] += dt * S["q"]

    Fz = np.sum(S["f"]) * math.cos(S["phi"]) * math.cos(S["th"]) - P["m"] * P["g"] - 0.3 * S["vz"]
    S["vz"] += dt * Fz / P["m"]
    S["z"] += dt * S["vz"]
    if S["z"] <= 0:
        S["z"] = 0.0
        S["vz"] = max(S["vz"], 0.0)
    S["t"] += dt


def log_sample():
    def sh(k, v):
        L[k] = np.roll(L[k], -1, axis=-1)
        L[k][..., -1] = v
    sh("t", S["t"])
    sh("phi", math.degrees(S["phi"])); sh("phiSp", math.degrees(S["phiSp"]))
    sh("th", math.degrees(S["th"])); sh("thSp", math.degrees(S["thSp"]))
    sh("vz", S["vz"]); sh("vzSp", S["vzSp"]); sh("z", S["z"])
    sh("u", 100 * S["u"])


# ---------------- UI ----------------
fig = plt.figure("Drone PID simulator", figsize=(15, 9.5))
CTL_X, LBL_W, SL_W, ROW_H = 0.01, 0.11, 0.12, 0.031
row_y = [0.97]
sliders = {}


def next_row():
    y = row_y[0]
    row_y[0] -= ROW_H
    return y


def heading(txt):
    fig.text(CTL_X, next_row() - 0.01, txt, fontweight="bold", fontsize=10)


def add_slider(key, name, lims, val, cb):
    y = next_row()
    ax = fig.add_axes([CTL_X + LBL_W, y - 0.012, SL_W, 0.02])
    s = Slider(ax, name, lims[0], lims[1], valinit=val, valfmt="%.2f")
    s.label.set_fontsize(9)
    s.valtext.set_fontsize(9)
    s.on_changed(cb)
    sliders[key] = s
    return s


heading("Setpoints")
add_slider("sp_roll", "Roll, deg", (-35, 35), 0, lambda v: sp.__setitem__("roll", v))
add_slider("sp_pitch", "Pitch, deg", (-35, 35), 0, lambda v: sp.__setitem__("pitch", v))
add_slider("sp_thr", "Throttle, %", (0, 100), 50, lambda v: sp.__setitem__("thr", v))

heading("Airframe")
info_txt = None


def update_info():
    tw = 4 * P["Fmax"] / (P["m"] * P["g"])
    info_txt.set_text(f"T/W = {tw:.2f}   hover thr = {100 * P['m'] * P['g'] / (4 * P['Fmax']):.0f}%"
                      f"   I = {P['Ixx']:.3f} kg*m^2")
    info_txt.set_color((0.85, 0, 0) if tw < 1.2 else "black")


def set_mass(v):
    P["m"] = v
    P["Ixx"] = P["Iyy"] = P["Ipm"] * v
    update_info()


def set_thrust(v):
    P["Fmax"] = v
    update_info()


add_slider("mass", "Mass, kg", (0.3, 5), P["m"], set_mass)
add_slider("fmax", "Thrust/motor, N", (1, 40), P["Fmax"], set_thrust)
info_txt = fig.text(CTL_X, next_row() - 0.008, "", fontsize=9)
update_info()

_syncing = [False]


def set_gain(ax, i, v):
    gains[ax][i] = v
    if flags["link"] and ax in ("roll", "pitch") and not _syncing[0]:
        other = "pitch" if ax == "roll" else "roll"
        _syncing[0] = True
        try:
            sliders[f"{other}{i}"].set_val(v)  # its callback updates gains[other]
        finally:
            _syncing[0] = False


def gain_block(ax, title, maxv):
    heading(title)
    for i in range(3):
        add_slider(f"{ax}{i}", GAIN_NAMES[i], (0, maxv[i]), gains[ax][i],
                   lambda v, ax=ax, i=i: set_gain(ax, i, v))


gain_block("roll", "Roll PID (angle)", [150, 50, 20])
gain_block("pitch", "Pitch PID (angle)", [150, 50, 20])
gain_block("alt", "Climb-rate PID", [20, 10, 2])

y = next_row(); next_row(); next_row()
chk_ax = fig.add_axes([CTL_X, y - 0.075, LBL_W + SL_W, 0.09], frameon=False)
chk_labels = ["Link roll = pitch gains", "Sensor noise", "Step test (roll 0/15 deg)"]
chk_keys = ["link", "noise", "step"]
checks = CheckButtons(chk_ax, chk_labels, [flags[k] for k in chk_keys])
checks.on_clicked(lambda lbl: flags.__setitem__(chk_keys[chk_labels.index(lbl)],
                                                not flags[chk_keys[chk_labels.index(lbl)]]))


def add_buttons(t1, f1, t2, f2):
    y = next_row() - 0.02
    w = (LBL_W + SL_W) / 2 - 0.005
    b1 = Button(fig.add_axes([CTL_X, y, w, 0.026]), t1)
    b2 = Button(fig.add_axes([CTL_X + w + 0.01, y, w, 0.026]), t2)
    b1.on_clicked(f1)
    b2.on_clicked(f2)
    return b1, b2


def do_kick(axis):
    S["kickAxis"] = axis
    S["kickT"] = P["kickTime"]


def do_reset(_):
    global S, L
    S = init_state()
    L = init_log()


def toggle_pause(_):
    flags["paused"] = not flags["paused"]
    btn_pause.label.set_text("Resume" if flags["paused"] else "Pause")


kick_btns = add_buttons("Kick roll", lambda _: do_kick(1), "Kick pitch", lambda _: do_kick(2))
_, btn_pause = add_buttons("Reset", do_reset, "Pause", toggle_pause)

# ---------------- Plots ----------------
gs = fig.add_gridspec(3, 2, left=0.32, right=0.98, top=0.96, bottom=0.06, hspace=0.35, wspace=0.18)


def mk_ax(r, c, ttl, yl):
    ax = fig.add_subplot(gs[r, c])
    ax.set_title(ttl, fontsize=10)
    ax.grid(True)
    ax.set_xlabel("t, s", fontsize=8)
    if yl:
        ax.set_ylim(*yl)
    return ax


axR = mk_ax(0, 0, "Roll, deg", (-45, 45))
axP = mk_ax(0, 1, "Pitch, deg", (-45, 45))
axV = mk_ax(1, 0, "Climb rate, m/s", (-4, 4))
axZ = mk_ax(1, 1, "Altitude, m", None)
axU = mk_ax(2, slice(0, 2), "Motor output, %", (0, 105))

hR, = axR.plot(L["t"], L["phi"], lw=1.5, label="actual")
hRs, = axR.plot(L["t"], L["phiSp"], "--k", label="setpoint")
hP, = axP.plot(L["t"], L["th"], lw=1.5)
hPs, = axP.plot(L["t"], L["thSp"], "--k")
hV, = axV.plot(L["t"], L["vz"], lw=1.5)
hVs, = axV.plot(L["t"], L["vzSp"], "--k")
hZ, = axZ.plot(L["t"], L["z"], lw=1.5)
hU = [axU.plot(L["t"], L["u"][k], lw=1.2, label=n)[0]
      for k, n in enumerate(["M1 FR", "M2 FL", "M3 RL", "M4 RR"])]
axR.legend(loc="upper left", fontsize=8)
axU.legend(loc="upper left", ncol=4, fontsize=8)

pairs = [(hR, "phi"), (hRs, "phiSp"), (hP, "th"), (hPs, "thSp"),
         (hV, "vz"), (hVs, "vzSp"), (hZ, "z")]
all_axes = [axR, axP, axV, axZ, axU]


def tick(_frame):
    if flags["paused"]:
        return
    for _ in range(round(P["tick"] / P["dt"])):
        step()
        S["logCnt"] += 1
        if S["logCnt"] >= P["logDiv"]:
            S["logCnt"] = 0
            log_sample()
    for h, k in pairs:
        h.set_data(L["t"], L[k])
    for k in range(4):
        hU[k].set_data(L["t"], L["u"][k])
    t_end = L["t"][-1]
    for ax in all_axes:
        ax.set_xlim(t_end - P["Tview"], t_end)
    z = L["z"][~np.isnan(L["z"])]
    if z.size:
        lo, hi = z.min(), z.max()
        pad = max(0.5, 0.1 * (hi - lo))
        axZ.set_ylim(lo - pad, hi + pad)


anim = FuncAnimation(fig, tick, interval=int(P["tick"] * 1000), cache_frame_data=False)
plt.show()
