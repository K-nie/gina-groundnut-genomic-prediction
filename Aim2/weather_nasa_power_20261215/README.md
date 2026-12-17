# Season weather for the Ghana trials (NASA POWER), 15 December 2026

## Question
What weather did the two trial seasons (S1, S2) have, and how does each compare with the 2001–2020 average for the same months? No weather was recorded on station. The two trial workbooks also record no site, sowing date or harvest date.

## Site and season windows (decision by Benjamin Narh-Madey, 15 Dec 2026)
- **Site:** CSIR-Crops Research Institute, Fumesua, Kumasi, Ghana. Coordinates 6.71° N, 1.52° W. Semi-deciduous forest zone with two rainy seasons.
- **Evidence for the site:**
  - The S1 workbook was created on 2021-10-11 and the S2 workbook on 2022-03-04.
  - A second rain-fed season that ended by March 2022 is possible only in the bimodal south. NASA POWER gives Nyankpala (9.40° N, 0.98° W) 46 mm of rain from November 2021 to March 2022.
  - Benjamin chose Fumesua over Kpong.
- **Season windows:** fixed calendar windows, because the real dates were not recorded.
  - S1 is the 2021 major season, 1 April – 31 August.
  - S2 is the 2021 minor season, 1 September – 31 December.
  - These windows are approximate, and the manuscript says so.

## Inputs
NASA POWER daily point API (v2, community AG, local solar time), queried 15 Dec 2026. The parameters were:
- PRECTOTCORR: MERRA-2 bias-corrected precipitation, mm/day;
- T2M, T2M_MAX and T2M_MIN: MERRA-2 temperature at 2 m, °C;
- RH2M: MERRA-2 relative humidity at 2 m, %;
- ALLSKY_SFC_SW_DWN: CERES SYN1deg shortwave radiation, MJ/m²/day.

The grid cell is 0.5° × 0.625°, so these are gridded reanalysis values, not station observations.

```
curl -s -o raw/Fumesua_2021_2022.csv "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=PRECTOTCORR,T2M,T2M_MAX,T2M_MIN,RH2M,ALLSKY_SFC_SW_DWN&community=AG&longitude=-1.52&latitude=6.71&start=20210101&end=20221231&format=CSV&time-standard=LST"
curl -s -o raw/Fumesua_2001_2020.csv "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=PRECTOTCORR,T2M,T2M_MAX,T2M_MIN,RH2M,ALLSKY_SFC_SW_DWN&community=AG&longitude=-1.52&latitude=6.71&start=20010101&end=20201231&format=CSV&time-standard=LST"
```

## Run
```
python3 -I 01_season_summary.py raw/Fumesua_2021_2022.csv raw/Fumesua_2001_2020.csv season_weather.tsv
```
The script uses only the Python standard library and was run with Python 3.14.3.

## Output
`season_weather.tsv` has one row per season and variable. Its columns are the 2021 value, the 2001–2020 mean and the 2001–2020 SD for the same window. The variables are:
- total rain;
- rain days (≥ 1 mm);
- longest run of days with < 1 mm;
- rain in the last 30 days of the window;
- mean daily mean, maximum and minimum temperature;
- mean relative humidity;
- mean radiation.

| | S1 2021 | S1 2001–2020 | S2 2021 | S2 2001–2020 |
|---|---|---|---|---|
| Rain (mm) | 674.2 | 718.3 ± 118.3 | 803.9 | 495.7 ± 115.1 |
| Rain days | 110 | 124.4 ± 8.7 | 89 | 84.3 ± 7.6 |
| Mean T (°C) | 25.6 | 25.3 | 25.3 | 25.4 |
| Mean Tmax / Tmin (°C) | 29.9 / 22.2 | 29.6 / 22.1 | 29.1 / 22.0 | 30.0 / 21.6 |
| RH (%) | 84.6 | 85.2 ± 2.0 | 86.5 | 82.4 ± 2.9 |

S2 2021 had 62% more rain than its 20-year mean, about 2.7 SD above it, and it was more humid.

## Caveats
- **End-of-window statistics.** The 26-day dry spell in S2 runs from 2 to 27 December, and the last-30-day rain is 9.7 mm. Both fall at the end of an assumed window and may come after harvest. The manuscript does not cite them.
- **Gridded data.** Reanalysis rainfall at one point is uncertain, so only seasonal totals and means are used.
- **Interpretation.** The wet, humid S2 is consistent with the heavy late-leaf-spot pressure recorded in S2. This is an interpretation, made only in the Discussion.

## Supplementary Figure S1
Built by `02_figure_S1.py`, which needs matplotlib. It was run with miniconda Python 3.12.3:
```
~/miniconda3/bin/python -I 02_figure_S1.py raw/Fumesua_2021_2022.csv raw/Fumesua_2001_2020.csv figures/FigS1
```
- **Panels.** (a) monthly rainfall totals and (b) monthly mean RH2M for 2021. Each is plotted against the 2001–2020 monthly mean and the 2001–2020 minimum–maximum band.
- **Shading.** The S1 window (April–August) and the S2 window (September–December) are shaded in different colours, with a dotted line between them.
- **Style.** Sans-serif text, lowercase panel letters, a colourblind-safe palette, 183 mm wide, and no in-figure title.
- **Outputs.** `figures/FigS1.pdf` and `figures/FigS1.png` (300 dpi). Both are copied to `Manuscript/rewrite_20261126/figures/`.
