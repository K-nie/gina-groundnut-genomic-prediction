"""Supplementary Figure S1: 2021 monthly rainfall and humidity at Fumesua against 2001-2020.
Usage: ~/miniconda3/bin/python -I 02_figure_S1.py raw/Fumesua_2021_2022.csv raw/Fumesua_2001_2020.csv figures/FigS2
"""
import sys, csv, datetime as dt, statistics as st
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def monthly(path):
    body = open(path).read().split("-END HEADER-\n")[1].splitlines()
    rain, rh = defaultdict(float), defaultdict(list)
    for x in csv.DictReader(body):
        d = dt.date(int(x["YEAR"]), 1, 1) + dt.timedelta(int(x["DOY"]) - 1)
        rain[(d.year, d.month)] += float(x["PRECTOTCORR"])
        rh[(d.year, d.month)].append(float(x["RH2M"]))
    return rain, {k: st.mean(v) for k, v in rh.items()}

r21, h21 = monthly(sys.argv[1])
rref, href = monthly(sys.argv[2])
months = range(1, 13)
years = range(2001, 2021)
lab = list("JFMAMJJASOND")

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
fig, axes = plt.subplots(1, 2, figsize=(183 / 25.4, 62 / 25.4))
BLUE, GREY, ORANGE, SKY = "#0072B2", "#999999", "#E69F00", "#56B4E9"
for ax, cur, ref, ylab, letter in ((axes[0], r21, rref, "Monthly rainfall (mm)", "a"),
                                   (axes[1], h21, href, "Mean relative humidity (%)", "b")):
    ax.axvspan(3.5, 8.5, color=ORANGE, alpha=0.15, lw=0)   # S1, major season
    ax.axvspan(8.5, 12.5, color=SKY, alpha=0.15, lw=0)     # S2, minor season
    ax.axvline(8.5, color="0.4", lw=0.6, ls=":")
    mean = [st.mean(ref[(y, m)] for y in years) for m in months]
    lo = [min(ref[(y, m)] for y in years) for m in months]
    hi = [max(ref[(y, m)] for y in years) for m in months]
    ax.fill_between(months, lo, hi, color=GREY, alpha=0.35, lw=0, label="2001–2020 range")
    ax.plot(months, mean, color="black", lw=0.9, ls="--", label="2001–2020 mean")
    ax.plot(months, [cur[(2021, m)] for m in months], color=BLUE, lw=1.4, marker="o", ms=3, label="2021")
    ax.set_xticks(list(months)); ax.set_xticklabels(lab); ax.set_xlim(0.5, 12.5)
    ax.set_ylabel(ylab); ax.set_xlabel("Month")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.16, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    top = ax.get_ylim()[1]
    ax.text(6, top, "S1", ha="center", va="top", fontsize=7)
    ax.text(10.5, top, "S2", ha="center", va="top", fontsize=7)
axes[0].legend(frameon=False, loc="upper left", fontsize=6)
fig.tight_layout()
out = sys.argv[3]
fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=300)
print("wrote", out)
