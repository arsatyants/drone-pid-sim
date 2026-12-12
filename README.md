# drone-pid-sim

Interactive MATLAB simulator for tuning a quadrotor PID (X-frame).

- Sliders: roll / pitch setpoints, throttle (AltHold style: 50% = hold, above/below = climb/descend)
- Kp / Ki / Kd for roll angle, pitch angle and climb-rate loops
- Real-time plots: roll, pitch, climb rate, altitude, 4 motor outputs
- Mass and per-motor thrust sliders (shows T/W and hover throttle)
- Step test, disturbance kicks, sensor noise, link roll=pitch gains

Run in MATLAB (R2020b+):

```matlab
drone_pid_sim
```

Or run the Python port (no MATLAB needed; `uv` installs numpy + matplotlib):

```bash
uv run drone_pid_sim.py
```

Model: 1.5 kg, Ixx=Iyy=0.02 kg·m², 250 mm arms, 8 N/motor, 40 ms motor lag, 500 Hz loop.
D-term on gyro rate (no derivative kick), integrator clamped.
