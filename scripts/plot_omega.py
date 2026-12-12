from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt

summary = Path("results/statistics/LRT_results.txt").read_text(encoding="utf-8")
results = dict(line.split(": ", 1) for line in summary.splitlines())
ratios = [float(results["Background omega"]), float(results["Diving omega"])]

fig, ax = plt.subplots(figsize=(6.4, 4.8))
bars = ax.bar(["Terrestrial", "Diving"], ratios, color=["seagreen", "steelblue"])
ax.bar_label(bars, fmt="%.5f", padding=3)
ax.set_title("Selective Pressure on COX1")
ax.set_ylabel("dN/dS ratio (omega)")
ax.set_ylim(0, 0.012)
fig.tight_layout()
fig.savefig("misc/omega_comparison.png", dpi=300)