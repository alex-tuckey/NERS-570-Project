"""Plots for task A3. Run from the folder holding A3_cost_accuracy.csv:
    python plot_A3.py
"""
import csv
import matplotlib.pyplot as plt

COLORS = {"rk4": "#257de0", "bdf2": "#f47230", "sdc": "#00b894"}
MARKERS = {"rk4": "o", "bdf2": "s", "sdc": "^"}
LABELS = {"rk4": "RK4", "bdf2": "BDF2", "sdc": "SDC (3 sweeps)"}

rows = list(csv.DictReader(open("A3_cost_accuracy.csv")))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))
for name in ["rk4", "bdf2", "sdc"]:
    r = [x for x in rows if x["integrator"] == name]
    dN = [float(x["dN"]) for x in r]
    err = [float(x["mean_rel_err"]) for x in r]
    us = [float(x["us_per_solve"]) for x in r]
    kw = dict(color=COLORS[name], marker=MARKERS[name], lw=2, ms=7, label=LABELS[name])
    ax1.loglog(dN, err, **kw)
    ax2.loglog(us, err, **kw)

for ax in (ax1, ax2):
    ax.grid(True, which="major", color="#dddddd", lw=0.8)
    ax.set_ylabel("mean relative error in $N_f$")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
ax1.set_xlabel("step size dN [cycles]")
ax1.set_title("Error vs step size")
ax2.set_xlabel("wall time per solve [µs]")
ax2.set_title("Cost vs accuracy")
ax1.axvline(100, color="#999999", ls="--", lw=1)
ax1.text(100, 1e-12, " dN = 100", color="#666666", fontsize=9)
ax2.legend(frameon=False)
fig.tight_layout()
fig.savefig("A3_cost_accuracy.png", dpi=200)
