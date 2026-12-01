"""Make the figures from the CSV files written by simulate.py.

Run:  python plots.py
"""
import numpy as np
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#8a8984"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e5e1"})

def load(name):
    return np.genfromtxt(f"data/{name}", delimiter=",", names=True)

# ---- Figure 1: period vs amplitude
d = load("single_pendulum.csv")
th = np.linspace(0, 179.5, 400)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.axhline(1, color=GREY, ls="--", lw=1.3, label=r"small-angle formula, $T=T_0$")
ax.plot(th, 1 + np.radians(th)**2 / 16, color=GREEN, ls="--", lw=1.5, label=r"two-term series, $1+\theta_0^2/16$")
ax.plot(d["amplitude_deg"], d["T_over_T0_exact"], color=BLUE, lw=2, label="exact theory (AGM / elliptic integral)")
ax.plot(d["amplitude_deg"], d["T_over_T0_rk4"], "o", color=ORANGE, ms=5, label="RK4 simulation")
ax.set_xlabel(r"amplitude $\theta_0$ (degrees)"); ax.set_ylabel(r"period ratio $T/T_0$")
ax.set_xlim(0, 180); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig("figures/period_vs_amplitude.png", dpi=200)

# ---- Figure 2: energy trapping (kappa = 0.05 w0^2) and threshold vs coupling
m = load("max_transfer_vs_angle.csv")
t = load("threshold_vs_coupling.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2))
a.plot(m["theta0_deg"], 100 * m["max_share_pendulum2"], color=ORANGE, lw=2)
a.axvline(75.9, color="k", ls="--", lw=1); a.text(78, 80, r"$\theta_c \approx 76°$")
a.set_xlabel(r"starting amplitude $\theta_0$ (degrees)"); a.set_ylabel("max energy reaching pendulum 2 (%)")
a.set_title(r"(a) transfer collapses above a threshold ($\kappa=0.05\,\omega_0^2$)", loc="left")
k = np.linspace(0.001, 0.105, 200)
b.plot(k, np.degrees(np.sqrt(32 * (np.sqrt(1 + 2 * k) - 1))), color=BLUE, lw=2,
       label=r"estimate $\theta_c \approx \sqrt{32(\omega_2-\omega_1)/\omega_0}$")
b.plot(t["kappa_over_w0sq"], t["theta_c_sim_deg"], "o", color=ORANGE, ms=6, label="RK4 simulation")
b.set_xlabel(r"coupling $\kappa/\omega_0^2$"); b.set_ylabel(r"threshold $\theta_c$ (degrees)")
b.set_title("(b) threshold vs coupling strength", loc="left"); b.legend(frameon=False)
fig.tight_layout(); fig.savefig("figures/energy_trapping.png", dpi=200)
print("saved figures/period_vs_amplitude.png and figures/energy_trapping.png")
