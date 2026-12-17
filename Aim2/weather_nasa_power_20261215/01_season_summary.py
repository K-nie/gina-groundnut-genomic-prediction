"""Season weather summary for the Fumesua trials from NASA POWER daily data.
Usage: python3 -I 01_season_summary.py raw/Fumesua_2021_2022.csv raw/Fumesua_2001_2020.csv season_weather.tsv
"""
import sys, csv, datetime as dt, statistics as st

SEASONS = {"S1": ((4, 1), (8, 31)), "S2": ((9, 1), (12, 31))}  # major, minor season windows
TRIAL_YEAR = 2021

def read(path):
    body = open(path).read().split("-END HEADER-\n")[1].splitlines()
    out = []
    for x in csv.DictReader(body):
        d = dt.date(int(x["YEAR"]), 1, 1) + dt.timedelta(int(x["DOY"]) - 1)
        out.append((d, {k: float(v) for k, v in x.items() if k not in ("YEAR", "DOY")}))
    return out

def summarise(days):
    rain = [v["PRECTOTCORR"] for _, v in days]
    spell = best = 0
    for r in rain:  # longest run of days with < 1 mm
        spell = spell + 1 if r < 1 else 0
        best = max(best, spell)
    return {
        "rain_mm": sum(rain),
        "rain_days": sum(r >= 1 for r in rain),
        "max_dry_spell_d": best,
        "rain_last30_mm": sum(rain[-30:]),
        "tmean_C": st.mean(v["T2M"] for _, v in days),
        "tmax_C": st.mean(v["T2M_MAX"] for _, v in days),
        "tmin_C": st.mean(v["T2M_MIN"] for _, v in days),
        "rh_pct": st.mean(v["RH2M"] for _, v in days),
        "srad_MJ": st.mean(v["ALLSKY_SFC_SW_DWN"] for _, v in days),
    }

def window(data, year, s):
    (m0, d0), (m1, d1) = SEASONS[s]
    a, b = dt.date(year, m0, d0), dt.date(year, m1, d1)
    return [x for x in data if a <= x[0] <= b]

trial, ref = read(sys.argv[1]), read(sys.argv[2])
rows = []
for s in SEASONS:
    t = summarise(window(trial, TRIAL_YEAR, s))
    clim = [summarise(window(ref, y, s)) for y in range(2001, 2021)]
    for k, v in t.items():
        ref_mean = st.mean(c[k] for c in clim)
        ref_sd = st.stdev(c[k] for c in clim)
        rows.append([s, k, f"{v:.1f}", f"{ref_mean:.1f}", f"{ref_sd:.1f}"])
with open(sys.argv[3], "w") as fh:
    fh.write("season\tvariable\ttrial_2021\tmean_2001_2020\tsd_2001_2020\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
for r in rows:
    print("\t".join(r))
