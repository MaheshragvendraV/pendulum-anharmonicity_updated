# Energy self-trapping in two coupled pendulums

**When does energy stop flowing between two coupled pendulums?** For small swings, two spring-coupled pendulums swap their energy back and forth completely. Release the first one above a critical angle and the energy stays *trapped* in it. This repo finds that threshold numerically, maps how it moves with coupling strength, and tests a simple formula that predicts it.

Poster to be presented at **NUPC 2026, IISER Tirupati** (9–11 Dec 2026).

![Energy self-trapping: transfer collapses above a threshold, and the threshold vs coupling](pendulum-anharmonicity/figures/energy_trapping.png)

## Key results

- **Sharp threshold.** At coupling κ = 0.05 ω₀², a pendulum released from 75° passes 99.9% of its energy to its partner. From 80° only 30% gets across. The threshold is **θc = 75.9°**.
- **A simple estimate works.** The tuning argument θc ≈ √(32(ω₂ − ω₁)/ω₀) is within **0.5–3%** of the simulation for weak coupling (κ ≤ 0.025 ω₀²) and **5.6%** off at κ = 0.05 ω₀². The gap grows with coupling (12% at κ = 0.1 ω₀²).
- **Critical slowing near the threshold.** The time for the first full energy swap grows from 20.6 s (5° start) to 47.7 s (75.75° start) as θc is approached.
- **Accurate numerics.** RK4 matches the exact elliptic-integral period to ~10⁻¹². Total energy is conserved to ~10⁻¹² over 90 s.

### Threshold vs coupling

| κ / ω₀² | θc simulated | θc estimate | difference |
|---|---|---|---|
| 0.005 | 23.0° | 22.9° | 0.5% |
| 0.010 | 32.7° | 32.3° | 1.1% |
| 0.020 | 46.6° | 45.6° | 2.2% |
| 0.035 | 62.6° | 60.1° | 3.9% |
| 0.050 | 75.9° | 71.6° | 5.6% |
| 0.070 | 91.7° | 84.3° | 8.1% |
| 0.100 | 113.8° | 100.1° | 12.0% |

Full table: [`data/threshold_vs_coupling.csv`](pendulum-anharmonicity/data/threshold_vs_coupling.csv)

## Why it happens: one pendulum gets slower at large angles

A pendulum's period grows with amplitude: 7% longer at 60°, 18% at 90°, and 3.9× at 179°. A large-amplitude pendulum is therefore out of tune with its small-amplitude partner, and the energy can't resonate across. Self-trapping is this detuning beating the coupling.

![Period vs amplitude: RK4 vs exact theory](pendulum-anharmonicity/figures/period_vs_amplitude.png)

## Run it

```bash
cd pendulum-anharmonicity
pip install -r requirements.txt
python simulate.py   # ~2 minutes; writes data/*.csv and data/summary.txt
python plots.py      # writes figures/*.png
```

Parameters: L = 1 m, g = 9.81 m/s² (T₀ = 2.006 s), both pendulums released from rest, linear spring coupling κ.

## What's in the repo

| File | What it is |
|---|---|
| `simulate.py` | RK4 solver: single pendulum (period, harmonics, Euler vs RK4) and coupled pendulums (energy transfer, threshold, coupling sweep) |
| `plots.py` | Makes the figures from the CSV files |
| `data/summary.txt` | Every number quoted on the poster |
| `data/single_pendulum.csv` | Period and harmonics vs amplitude (RK4 vs exact theory) |
| `data/max_transfer_vs_angle.csv` | Largest share of energy reaching pendulum 2, κ = 0.05 ω₀² |
| `data/threshold_vs_coupling.csv` | Simulated θc vs the estimate for ten couplings |
| `data/beats_5deg.csv` | Energy exchange for a 5° start |

## Checks

- RK4 period vs the exact elliptic-integral (AGM) result: error ~10⁻¹² at 2000 steps per period, with fourth-order convergence (error ÷16 each time the step is halved).
- FFT harmonics vs the exact Fourier series: agree to 8 digits.
- Euler vs RK4: Euler gains 27% energy in 10 periods. RK4 loses 0.0005% in 100.

## Context and next steps

Energy localisation in coupled pendulums is known (see arXiv:1508.01148, and Kenkre & Campbell 1986 for the discrete self-trapping picture). It is the classical cousin of self-trapping in Bose–Einstein condensates (Smerzi et al. 1997, Albiez et al. 2005). What this repo adds is a clean threshold-vs-coupling map and a test of where the simple estimate breaks down.

Next: explain why the estimate falls short at strong coupling, measure the critical-slowing law, and study hysteresis when damping is added.

## References

1. G. L. Baker and J. A. Blackburn, *The Pendulum: A Case Study in Physics* (OUP, 2005)
2. F. M. S. Lima and P. Arun, Am. J. Phys. 74, 892 (2006)
3. S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed. (2015)
4. A. Smerzi et al., Phys. Rev. Lett. 79, 4950 (1997)
5. M. Albiez et al., Phys. Rev. Lett. 95, 010402 (2005)
6. V. M. Kenkre and D. K. Campbell, Phys. Rev. B 34, 4959(R) (1986)

---
**Maheshragavendra V** · B.Sc. Applied Science, PSG College of Technology, Coimbatore · [LinkedIn](https://www.linkedin.com/in/maheshragavendra-v)
Code written with help from AI tools (Claude). I ran and checked every result.
