"""Reads results/timings.csv and draws run time, speedup and efficiency.

Run:  python plot.py
Uses the most recent run for each process count, ignoring the
fault tolerance runs (where a worker was lost on purpose).
"""

import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = {}
with open("results/timings.csv") as f:
    for row in csv.DictReader(f):
        if int(row["lost_workers"]) == 0:
            runs[int(row["processes"])] = float(row["t_total"])

if 1 not in runs:
    raise SystemExit("Run 'mpiexec -n 1 python main.py' first, it is the baseline.")

procs = sorted(runs)
times = [runs[n] for n in procs]
speedup = [runs[1] / runs[n] for n in procs]
efficiency = [s / n for s, n in zip(speedup, procs)]

print("processes  time(s)  speedup  efficiency")
for n, t, s, e in zip(procs, times, speedup, efficiency):
    print(f"{n:9d}  {t:7.2f}  {s:7.2f}  {e:10.2f}")

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))

ax[0].plot(procs, times, marker="o")
ax[0].set_title("Run time")
ax[0].set_ylabel("seconds")

ax[1].plot(procs, speedup, marker="o", label="measured")
ax[1].plot(procs, procs, linestyle="--", color="gray", label="ideal")
ax[1].set_title("Speedup = T1 / TN")
ax[1].legend()

ax[2].plot(procs, efficiency, marker="o")
ax[2].set_ylim(0, 1.1)
ax[2].set_title("Efficiency = Speedup / N")

for a in ax:
    a.set_xlabel("number of processes")
    a.set_xticks(procs)
    a.grid(alpha=0.3)

fig.tight_layout()
fig.savefig("results/speedup.png", dpi=150)
print("\nsaved results/speedup.png")
