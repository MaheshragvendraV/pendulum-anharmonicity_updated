# Large-Angle Anharmonicity and Energy Self-Trapping in Coupled Pendulums

Code and data for my poster at **NUPC 2026, IISER Tirupati**.

![Energy self-trapping](figures/energy_trapping.png)

Two spring-coupled pendulums swap their energy completely for small swings. Released above **θc ≈ 76°** (coupling κ = 0.05 ω₀²), the energy stays trapped in the first pendulum. A simple tuning argument, θc ≈ √(32(ω₂ − ω₁)/ω₀), predicts the threshold within 3% for weak coupling and 6% at κ = 0.05 ω₀².

## Run it

```bash
pip install -r requirements.txt
python simulate.py   # about 2 minutes; writes data/*.csv and data/summary.txt
python plots.py      # writes figures/*.png
```

Parameters: L = 1 m, g = 9.81 m/s² (T₀ = 2.006 s). Both pendulums are released from rest.

## Files

| File | What it is |
|---|---|
| `simulate.py` | RK4 solver; single pendulum (period, harmonics, Euler vs RK4) and coupled pendulums (energy transfer, threshold, coupling sweep) |
| `plots.py` | Figures from the CSV files |
| `data/summary.txt` | Every number quoted on the poster |
| `data/single_pendulum.csv` | Period and harmonics vs amplitude (RK4 vs exact theory) |
| `data/max_transfer_vs_angle.csv` | Largest share of energy reaching pendulum 2, κ = 0.05 ω₀² |
| `data/threshold_vs_coupling.csv` | Simulated θc vs the estimate for ten couplings |
| `data/beats_5deg.csv` | Energy exchange for a 5° start |

## Checks

RK4 period vs the exact elliptic-integral/AGM result: ~10⁻¹² at 2000 steps per period, with fourth-order convergence (error ÷16 per halved step). FFT harmonics vs the exact Fourier series: 8 digits. Total energy of the coupled system: conserved to ~10⁻¹² over 90 s.

Some runs were also done in **Open Bench Physics Lab**, a browser-based physics simulation lab I built, and agree with these scripts.

## References

1. G. L. Baker and J. A. Blackburn, *The Pendulum: A Case Study in Physics* (OUP, 2005)
2. F. M. S. Lima and P. Arun, Am. J. Phys. 74, 892 (2006)
3. S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed. (2015)
4. A. Smerzi et al., Phys. Rev. Lett. 79, 4950 (1997)
5. M. Albiez et al., Phys. Rev. Lett. 95, 010402 (2005)
6. V. M. Kenkre and D. K. Campbell, Phys. Rev. B 34, 4959(R) (1986)

---
Maheshragavendra V · B.Sc. Applied Science, PSG College of Technology, Coimbatore · 26s025@psgtech.ac.in
Code written with help from AI tools (Claude); I ran and checked every result.
