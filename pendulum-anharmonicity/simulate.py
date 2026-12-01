"""
Large-angle pendulum and two spring-coupled pendulums.
Every number on the NUPC 2026 poster comes from this script.

Run:  python simulate.py      (about 2 minutes)
Writes CSV files to data/ and a summary to data/summary.txt.
"""
import numpy as np

g, L = 9.81, 1.0                 # m/s^2, m
w0 = np.sqrt(g / L)              # small-angle angular frequency (rad/s)
T0 = 2 * np.pi / w0              # small-angle period (s)

summary = []
def report(line):
    print(line)
    summary.append(line)


# ----------------------------------------------------------------- RK4
def rk4_step(f, y, h):
    k1 = f(y)
    k2 = f(y + h / 2 * k1)
    k3 = f(y + h / 2 * k2)
    k4 = f(y + h * k3)
    return y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


# ======================================================= 1. ONE PENDULUM
def pendulum(y):                 # y = (theta, omega)
    return np.array([y[1], -w0**2 * np.sin(y[0])])

def energy(theta, omega):        # per unit m L^2
    return 0.5 * omega**2 + w0**2 * (1 - np.cos(theta))

def exact_period(theta0):
    """Exact period from Gauss's arithmetic-geometric mean: T = T0 / AGM(1, cos(theta0/2))."""
    a, b = 1.0, np.cos(theta0 / 2)
    for _ in range(30):
        a, b = (a + b) / 2, np.sqrt(a * b)
    return T0 / a

def rk4_period(theta0, steps_per_period=2000):
    """Release from rest; the first crossing of theta = 0 happens at exactly T/4."""
    h = exact_period(theta0) / steps_per_period
    y, t = np.array([theta0, 0.0]), 0.0
    while True:
        y_new = rk4_step(pendulum, y, h)
        if y_new[0] <= 0:        # crossed theta = 0 inside this step: find it by bisection
            lo, hi = 0.0, h
            for _ in range(60):
                mid = (lo + hi) / 2
                if rk4_step(pendulum, y, mid)[0] > 0:
                    lo = mid
                else:
                    hi = mid
            return 4 * (t + (lo + hi) / 2)
        y, t = y_new, t + h

def harmonics(theta0, periods=8, samples=2048):
    """FFT of theta(t) over a whole number of periods -> a3/a1, a5/a1."""
    T = exact_period(theta0)
    h = T / samples
    y = np.array([theta0, 0.0])
    theta = np.empty(periods * samples)
    for i in range(theta.size):
        theta[i] = y[0]
        y = rk4_step(pendulum, y, h)
    A = np.abs(np.fft.rfft(theta))
    return A[3 * periods] / A[periods], A[5 * periods] / A[periods]

def exact_a3_over_a1(theta0):
    """Exact Fourier series of the pendulum: a3/a1 = q(1+q) / (3(1+q^3)), q = elliptic nome."""
    k2 = np.sin(theta0 / 2) ** 2
    from scipy.special import ellipk
    q = np.exp(-np.pi * ellipk(1 - k2) / ellipk(k2))
    return q * (1 + q) / (3 * (1 + q**3))

report("== One pendulum (L = 1 m, g = 9.81 m/s^2, T0 = %.4f s)" % T0)
rows = []
for deg in [5, 10, 20, 23, 30, 45, 60, 75, 90, 105, 120, 135, 150, 160, 170, 175, 179]:
    th = np.radians(deg)
    Te, Tn = exact_period(th), rk4_period(th)
    a3, a5 = harmonics(th)
    rows.append([deg, Tn / T0, Te / T0, abs(Tn - Te) / Te, a3, exact_a3_over_a1(th), a5])
rows = np.array(rows)
np.savetxt("data/single_pendulum.csv", rows, delimiter=",", fmt="%.12g",
           header="amplitude_deg,T_over_T0_rk4,T_over_T0_exact,rel_error,a3_over_a1_fft,a3_over_a1_exact,a5_over_a1_fft",
           comments="")
for r in rows:
    if r[0] in (10, 30, 60, 90, 120, 160, 179):
        report(f"  {r[0]:5.0f} deg  T/T0 = {r[1]:.3f}   RK4 vs exact: {r[3]:.1e}   a3/a1 = {100*r[4]:.3g}%")
report(f"  worst RK4 period error (2000 steps/period): {rows[:, 3].max():.1e}")
report(f"  FFT vs exact Fourier series, a3/a1: worst relative difference {np.max(abs(rows[:,4]/rows[:,5]-1)):.1e}")
report(f"  measuring g with a 20 deg swing and T0 = 2 pi sqrt(L/g): "
       f"{g / (exact_period(np.radians(20)) / T0)**2:.2f} m/s^2")

# convergence: halving the step should cut the error by 2^4 = 16
errs = []
for n in [20, 40, 80, 160, 320, 640]:
    th = np.radians(90)
    errs.append(abs(rk4_period(th, n) - exact_period(th)) / exact_period(th))
report("  RK4 convergence at 90 deg, error ratio per halving: " +
       ", ".join(f"{errs[i] / errs[i + 1]:.1f}" for i in range(len(errs) - 1)))

# Euler vs RK4: energy drift at 90 deg
def euler_step(f, y, h):
    return y + h * f(y)

# one "swing" = T0 (the time axis of the poster figure is t/T0)
th = np.radians(90); E0 = energy(th, 0.0)
y = np.array([th, 0.0])
for _ in range(10 * 1000):
    y = euler_step(pendulum, y, T0 / 1000)
report(f"  Euler, 1000 steps per T0, after 10 T0: energy {100 * (energy(*y) / E0 - 1):+.0f}%")
y = np.array([th, 0.0])
for _ in range(100 * 100):
    y = rk4_step(pendulum, y, T0 / 100)
report(f"  RK4, 100 steps per T0, after 100 T0: energy {100 * (energy(*y) / E0 - 1):+.4f}%")


# ================================================ 2. TWO COUPLED PENDULUMS
def coupled(kappa):
    def f(y):                    # y = (theta1, theta2, omega1, omega2); works on arrays too
        a, b, va, vb = y
        return np.array([va, vb,
                         -w0**2 * np.sin(a) - kappa * (a - b),
                         -w0**2 * np.sin(b) - kappa * (b - a)])
    return f

def run_coupled(theta0_deg, kappa, t_end, steps_per_T0=400):
    """Pendulum 1 released from rest at theta0, pendulum 2 at rest at 0.
    theta0_deg may be an array: all angles are integrated at once.
    Returns time and the share of total energy held by pendulum 2."""
    th = np.radians(np.atleast_1d(theta0_deg).astype(float))
    y = np.array([th, 0 * th, 0 * th, 0 * th])
    f, h = coupled(kappa), T0 / steps_per_T0
    n = int(t_end / h)
    share = np.empty((n + 1, th.size)); total = np.empty((n + 1, th.size))
    for i in range(n + 1):
        a, b, va, vb = y
        E1, E2 = energy(a, va), energy(b, vb)
        Es = 0.5 * kappa * (a - b)**2
        share[i], total[i] = E2 / (E1 + E2 + Es), E1 + E2 + Es
        y = rk4_step(f, y, h)
    return np.arange(n + 1) * h, share, total

kappa = 0.05 * w0**2
w2 = np.sqrt(w0**2 + 2 * kappa)
t_swap = np.pi / (w2 - w0)
report(f"\n== Two coupled pendulums, kappa = 0.05 w0^2   (theory: t_swap = pi/(w2-w1) = {t_swap:.2f} s)")

t, share, total = run_coupled(5.0, kappa, 90.0, steps_per_T0=2000)
first = t < 1.5 * t_swap
report(f"  start 5 deg: max share reaching pendulum 2 = {100 * share[first, 0].max():.2f}% "
       f"at t = {t[first][np.argmax(share[first, 0])]:.2f} s")
report(f"  total energy drift over 90 s: {np.max(abs(total[:, 0] / total[0, 0] - 1)):.1e}")
np.savetxt("data/beats_5deg.csv", np.column_stack([t[::100], share[::100, 0]]), delimiter=",",
           fmt="%.6g", header="time_s,energy_share_pendulum2", comments="")

def max_share(theta0_deg, kappa):
    """Largest share of energy that ever reaches pendulum 2 (window = 8 linear swap times)."""
    ts = np.pi / (np.sqrt(w0**2 + 2 * kappa) - w0)
    _, share, _ = run_coupled(theta0_deg, kappa, 8 * ts, steps_per_T0=200)
    return share.max(axis=0)

def threshold(kappa, lo=5.0, hi=170.0):
    """Starting angle where the max share first drops below 50% (grid search, refined 3 times)."""
    for _ in range(3):
        grid = np.linspace(lo, hi, 21)
        m = max_share(grid, kappa)
        i = np.argmax(m < 0.5)
        lo, hi = grid[i - 1], grid[i]
    return (lo + hi) / 2

angles = np.arange(5, 151, 1.0)
ms = max_share(angles, kappa)
np.savetxt("data/max_transfer_vs_angle.csv", np.column_stack([angles, ms]), delimiter=",",
           fmt="%.6g", header="theta0_deg,max_share_pendulum2", comments="")
for a in (75, 80, 90, 120):
    report(f"  start {a:3d} deg: max share reaching pendulum 2 = {100 * ms[angles == a][0]:.1f}%")

thc = threshold(kappa)
est = np.degrees(np.sqrt(32 * (w2 - w0) / w0))
report(f"  threshold theta_c = {thc:.1f} deg   simple estimate sqrt(32(w2-w1)/w0) = {est:.1f} deg "
       f"({100 * abs(est - thc) / thc:.1f}% off)")

def first_swap_time(t, s):
    """Time of the first peak of pendulum 2's share (the first near-complete transfer)."""
    i = np.argmax(s > 0.98 * s.max())
    j = i + np.argmax(s[i:i + int(T0 / (t[1] - t[0]))])
    return t[j]

for a in (5.0, 75.0, 75.5, 75.7, 75.75):
    t, share, _ = run_coupled(a, kappa, 150.0, steps_per_T0=400)
    report(f"  start {a} deg: swap time (first full transfer) = {first_swap_time(t, share[:, 0]):.1f} s")

# threshold for ten coupling strengths
rows = []
for kr in [0.005, 0.0075, 0.01, 0.015, 0.02, 0.025, 0.035, 0.05, 0.07, 0.10]:
    k_ = kr * w0**2
    dw = np.sqrt(w0**2 + 2 * k_) - w0
    sim, est = threshold(k_), np.degrees(np.sqrt(32 * dw / w0))
    rows.append([kr, sim, est, abs(est - sim) / sim])
    report(f"  kappa = {kr:6.4f} w0^2: simulated {sim:6.1f} deg, estimate {est:6.1f} deg, off by {100*rows[-1][3]:.1f}%")
np.savetxt("data/threshold_vs_coupling.csv", np.array(rows), delimiter=",", fmt="%.6g",
           header="kappa_over_w0sq,theta_c_sim_deg,theta_c_estimate_deg,rel_difference", comments="")

open("data/summary.txt", "w").write("\n".join(summary) + "\n")
