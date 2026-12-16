# Aerosols from the GISP2 ice core

This note documents the aerosol option built on 2026-11-23. It replaces an
assumed aerosol history with one read from the sulfate measured in the
Greenland summit ice core, GISP2.

The assumed histories it replaces are:

- **Oard's:** a 25 % cut in sunlight, held for 500 years.
- **This project's default:** a 25 % cut fading with a 200-year e-folding time.

It covers:

- where the data come from;
- the timescale assumption that turns depth into years after the Flood;
- each step from a sulfate reading to a cut in sunlight, with its source;
- what the box model does with the result;
- what PlaSim does at Greenland's summit with Oard's aerosol held, for
  comparison;
- the PlaSim run with the ice-core aerosol.

**Status:**

- **Box model:** done (`python cli.py --profile core`).
- **PlaSim, Oard's 25 % held:** stopped at year 325 of 500 (section 9).
- **PlaSim, ice-core aerosol:** done, 700 years (section 10).
- **Code:** `core_aerosol.py`. The figure `core_aerosol.png` comes from
  `python core_aerosol.py --plot core_aerosol.png`.

The figure puts both panels on one time axis, years after the Flood. Each
sulfate sample sits at the year its depth maps to (depth is marked along the
top), directly above the aerosol it gives in the lower panel.

[![Sulfate in the GISP2 core, each sample placed at the year its depth gives, above the aerosol it implies if the bottom 80 % formed in 700 years](core_aerosol.png)](core_aerosol.png)

## 1. The idea

If the deep Greenland ice formed in a few centuries after the Flood, the
sulfate it holds was deposited in those centuries too, at many times today's
rate. Sulfate in polar ice is the standard record of the aerosol in the
atmosphere: volcanic eruptions are reconstructed from it. Read on the
young-earth timescale, the core therefore gives an aerosol history directly,
instead of an assumed one.

## 2. The data

**GISP2 deep-core major ions** (Mayewski et al. 1997):

- **File:** `data/gisp2/iond.txt`, from NOAA NCEI study 17805, downloaded
  2026-11-23 (880,856 bytes).
- **Coverage:** 12,188 samples from 2.59 m to 3,040.32 m. Each sample has its
  top and bottom depth and its sodium, sulfate and six other ions, in µg/kg
  (ppb). Samples are about 0.2 m long below 1,500 m and cover 82–99 % of each
  depth range.
- **Dating:** the samples carry the ages archived with the data down to 2,808 m
  (110,977 years before 1950). The ice below that is folded, so it has no
  published age, but it was measured.
- **The bottom of the core:** the core reaches bedrock at about 3,053.4 m
  (University of Maine GISP2 pages). The ion record stops at 3,040.3 m, where
  clear glacial ice gives way to about 13 m of silty basal ice (Annals of
  Glaciology study of GISP2 basal debris). That silty ice has no samples.
- **Site:** Summit, 72.6° N, 38.5° W.

**GISP2 volcanic sulfate** (Zielinski et al. 1996):

- **File:** `data/gisp2/volcano.txt`, from the same NOAA directory.
- **Contents:** total and volcanic sulfate by age, back to 110,345 years.
  Volcanic sulfate here is EOF 5 of the whole chemical series.
- **Use:** only as a check on our own volcanic series (section 5).

`data/gisp2/detiond.txt` (the detailed ion file) was downloaded too, but is not
used.

## 3. The timescale assumption

**Switches** (box model, `python cli.py`; the same names without `core-` in
`core_aerosol.py`):

| Switch | Default | Meaning |
|---|---|---|
| `--core-fraction` | 0.8 | bottom share of the core, by depth, laid down first |
| `--core-years` | 700 | years after the Flood that share took |
| `--core-flood-age` | 4,350 | years from the Flood to today; the rest of the core formed evenly over this time |

**How depth becomes years:** each model year lays down an equal slice of
depth, with bedrock as year 0. With the defaults the bottom 80 % (3,053–611 m)
covers years 1–700. That is 3.49 m of ice a year, 13–18 samples per year. The
top 20 % (611–0 m) covers years 701–4,350, at 0.17 m a year.

On that mapping the bottom of the core reads:

| Ice | Depth | Years after the Flood |
|---|---|---|
| silty basal ice (not sampled) | 3,053–3,040 m | 1–3 |
| folded basal ice (sampled, undated) | 3,040–2,808 m | 4–73 |
| glacial-period ice | 2,808–1,678 m | 73–394 |
| Holocene ice | 1,678–611 m | 394–700 |

**Concentration for each year:** the mean of its samples, weighted by length.
Gaps between samples are filled by interpolating between the neighbouring
sample midpoints. Only years 1–3, the silty ice, have no sample of their own;
they take the deepest sample's value.

## 4. From sulfate to a cut in sunlight

Five steps, each from a published source:

| Step | Formula | Value | Source |
|---|---|---|---|
| 1. Deposition | D = C × ρ × Δz | C in ppb (10⁻⁹ kg/kg); ρ = 917 kg/m³; Δz = 3.49 m/yr | the flux method used by Gao et al. 2007 |
| 2. Global load | L = D × k | k = 2 × 10⁹ km² | Gao et al. 2007, ¶[21] |
| 3. Optical depth | τ = L / 150 Tg | | Stothers 1984, as used by Gao et al. 2008 |
| 4. Forcing | F = −20 W/m² × τ | | Wigley et al. 2005, as used by Gao et al. 2008 |
| 5. Cut in sunlight | cut = −F / 240 W/m², capped at 95 % | 240 W/m² absorbed today | Trenberth, Fasullo & Kiehl 2009 |

**Step 1, deposition.** Sulfate concentration times the mass of ice laid down
that year gives deposition in kg per km² per year. One ppb in 3.49 m of ice is
3.20 kg/km².

**Step 2, global load.** Gao et al. (2007) calibrated ice-core deposition
against known loads three ways:

- fallout from nuclear bomb tests;
- satellite measurements of Pinatubo;
- model simulations of Laki, Tambora, Katmai and Pinatubo.

Their summary is "a mean calibration factor (L) of about 2 × 10⁹ km² ± 1 × 10⁹ km²
to be applied to deposition in each ice sheet to estimate the global aerosol
loading for tropical eruptions". The factor depends on where the aerosol came
from:

- **Tropical eruptions:** 1.1–3.6 × 10⁹ km², depending on how the cloud split
  between the hemispheres.
- **High-latitude eruptions:** 0.55–0.58 × 10⁹ km² (their Katmai and Laki
  simulations).

`--core-factor` sets it.

A year's deposit is taken as that year's mean load. The calibrating eruptions
cleared from the stratosphere in about a year.

**Step 3, optical depth.** Gao et al. (2008) divide the load by
1.5 × 10¹⁴ g (150 Tg), after Stothers (1984).

**Step 4, forcing.** Gao et al. (2008) multiply the optical depth by 20 W/m²,
after Wigley et al. (2005).

**Step 5, cut.** About 341 W/m² of sunlight arrives at the top of the
atmosphere, averaged over the globe, and about 30 % is reflected (Trenberth,
Fasullo & Kiehl 2009). That leaves about 240 W/m² absorbed. A forcing of
−24 W/m² is therefore a 10 % cut.

**Rule of thumb:** with the default settings, each ppb of sulfate in the ice
becomes a 0.36 % cut in sunlight.

**Worked examples** (non-sea-salt sulfate, typical concentrations):

| Ice | Sulfate | Deposition | Load | Optical depth | Forcing | Cut | Cut, damped (Crowley) |
|---|---|---|---|---|---|---|---|
| Holocene | 33 ppb | 106 kg/km² | 211 Tg | 1.41 | −28 W/m² | 11.7 % | 4.9 % |
| glacial | 104 ppb | 333 kg/km² | 666 Tg | 4.44 | −89 W/m² | 37.0 % | 10.4 % |

**Scale.** Gao et al. (2007, Table 2) give these stratospheric loads:

- Pinatubo (1991): 30 Tg.
- Tambora (1815): 108 Tg.
- The unknown eruption of 1259, the largest of the last millennium: 258 Tg.

On this timescale, the glacial-period ice implies 700–1,000 Tg every year for
three centuries.

**Damping very large loads** (`--core-large crowley`). Crowley (2000) reduced
loads above 15 Tg by the power 2/3. The reason is that aerosol in very large
clouds grows into bigger particles, which reflect less per gram (Pinto, Turco
& Toon 1989); Gao et al. (2008) describe this. It applies:

L_eff = 15 Tg × (L / 15 Tg)^(2/3), for L > 15 Tg.

The default is `linear`, the conversion as Gao et al. (2008) apply it.

## 5. Which sulfate counts

`--core-sulfate` chooses which share of the sulfate counts:

| Option | What counts | Holocene / glacial ice, mean |
|---|---|---|
| `total` | everything measured | 45 / 145 ppb |
| `nss` (default) | non-sea-salt sulfate: total − 0.252 × sodium | 44 / 136 ppb |
| `volcanic` | spikes of non-sea-salt sulfate only | 7.9 / 10.3 ppb |

- **Non-sea-salt sulfate.** Sea water at salinity 35 holds 10.78 g/kg sodium
  and 2.71 g/kg sulfate (Millero et al. 2008 reference composition), a ratio
  of 0.252. Ice-core studies use 0.25. Sea salt is a small share of the
  sulfate at Summit.
- **Volcanic spikes.** A sample counts when its non-sea-salt sulfate is more
  than two median absolute deviations above the running median of 31 samples
  around it. Only the excess over that median counts. This is the criterion of
  Gao et al. (2008), "31pts+2MAD", applied here to samples instead of years.
  The spikes are 18 % of the non-sea-salt sulfate in the Holocene ice and 8 %
  in the glacial ice. 1,835 samples are flagged, 128 of them in the folded
  basal ice.
- **Check against Zielinski's volcanic sulfate:** our means agree with
  Zielinski et al.'s EOF-5 series within about 25 % in each age range:

  | Age, by the core's dating | Zielinski | Ours |
  |---|---|---|
  | 0–2,000 years | 4.6 ppb | 5.5 ppb |
  | 2,000–5,000 years | 4.8 ppb | 5.8 ppb |
  | 5,000–11,650 years | 11.7 ppb | 9.7 ppb |
  | 11,650–30,000 years | 16.5 ppb | 13.1 ppb |
  | 30,000–60,000 years | 9.5 ppb | 9.4 ppb |
  | 60,000–110,000 years | 10.4 ppb | 8.3 ppb |

  On 500-year bins, though, the two series correlate only weakly (r = 0.16):
  the two methods flag different events. The total sulfate in the two files
  agrees, which confirms the data are read the same way.

## 6. The aerosol history

Cut in sunlight, mean over each block of years (the worst single year in
brackets for the first two columns):

| Years | Ice | All sulfate | Non-sea-salt | Non-sea-salt, damped | Volcanic only |
|---|---|---|---|---|---|
| 1–100 | folded basal and glacial | 30 % (87 %) | 28 % (82 %) | 8 % | 1.9 % |
| 101–200 | glacial | 41 % (95 %) | 39 % (95 %) | 10 % | 3.4 % |
| 201–400 | glacial (Holocene from year 394) | 58 % (95 %) | 55 % (95 %) | 13 % | 4.0 % |
| 401–500 | Holocene | 19 % (44 %) | 19 % (44 %) | 6.5 % | 3.9 % |
| 501–700 | Holocene | 14 % (40 %) | 13 % (40 %) | 5 % | 2.2 % |
| 701–1,000 | top 20 % of the core | 0.7 % | 0.6 % | 0.6 % | 0.1 % |

Mean cut over years 1–700:

| History | Mean cut |
|---|---|
| All sulfate | 33 % |
| Non-sea-salt | 32 % |
| Non-sea-salt, damped | 9 % |
| Volcanic only | 3 % |
| Oard (held) | 25 % |
| This project's fading default | 7 % |

## 7. How the models use it

- **Box model:**
  - `python cli.py --profile core [--core-sulfate nss] [--core-large linear]`.
  - The cut applies worldwide, over land and sea, and changes once a year.
  - Any nonzero `--dimming` is replaced by the core's cut. Zero dimming stays
    zero, so calibration and the present-day control are untouched.
  - The aerosol sweep and the aerosol-history comparison are skipped, because
    both scale a peak dimming the core does not have.
- **PlaSim:**
  - `python core_aerosol.py --sulfate nss --large crowley --n-years 1000 --write cuts.txt`
    writes one `year cut` line per year.
  - `python analysis/run_years.py RUNDIR --years 700 --cut-file cuts.txt` sets
    the solar constant each year to 1365 × (1 − cut) W/m².
  - A copy of the cut file is kept in the run directory as `cuts.txt`.

## 8. Results so far: the box model

30 °C ocean; the other settings are the defaults. Ice depths are for Mode B
unless marked A. The summit is the transect at 72.6° N on 981 m of ground,
PlaSim's summit height with the ice sheet lowered.

| Aerosol | Mean cut, years 1–700 | Ice from year | Ice at 500 / 700 / 1,000, A | Ice at 500 / 700 / 1,000 | Sea frozen over | Summit keeps snow from year | Summit ice at 500 / 700 / 1,000 |
|---|---|---|---|---|---|---|---|
| Fading 25 % (default) | 7 % | 42 | 99 / 91 / 81 m | 163 / 237 / 354 m | no | 39 | 94 / 135 / 207 m |
| Oard: 25 % held | 25 % | 33 | 107 / 107 / 107 m | 71 / 71 / 71 m | year 237 | 34 | 40 / 40 / 40 m |
| Core, all sulfate | 33 % | 24 | 75 / 64 / 0 m | 54 / 54 / 54 m | year 155 | 31 | 29 / 29 / 29 m |
| Core, non-sea-salt | 32 % | 25 | 78 / 65 / 0 m | 56 / 56 / 56 m | year 161 | 31 | 31 / 31 / 31 m |
| Core, non-sea-salt, damped | 9 % | 126 | 125 / 126 / 106 m | 121 / 175 / 281 m | no | 98 | 81 / 108 / 166 m |
| Core, volcanic only | 3 % | 169 | 80 / 77 / 64 m | 72 / 155 / 264 m | no | 196 | 94 / 140 / 215 m |

- **More aerosol gives less ice.** With all or non-sea-salt sulfate the sea
  freezes over by year 155–161. Snowfall then stops and the ice stalls at
  about 55 m.
- **The assumption is not reproduced.** It puts 2,443 m of ice at the summit by
  year 700, 3.49 m a year. The box model's summit holds 29–140 m by then, 1–6 %
  of that, and the weakest aerosol gives the most.
- **The strongest histories are outside the box model's range.** With all or
  non-sea-salt sulfate the summit's warmest days fall to between −71 and
  −147 °C. Those runs show only that this much aerosol freezes the sea and
  stops the snow.

## 9. PlaSim with Oard's 25 % held

Before the ice-core run, PlaSim was run with Oard's aerosol: a 25 % cut held
every year, with no fading (`run_years.py runs/flood_held25 --dimming 0.25
--efold 0`). The year-0 set-up is the one in section 10. It was stopped at
year 325 of 500, when the planet had grown far colder than anything PlaSim is
built for.

[![PlaSim's Greenland summit: ice from snow that survived the summer, and snowfall, with Oard's 25 % held, the fading default and the ice-core aerosol](plasim_summit_ice.png)](plasim_summit_ice.png)

The figure comes from
`python analysis/greenland_summit.py runs/flood_held25 runs/flood_b1 runs/flood_core_nss_crowley --plot plasim_summit_ice.png`,
run in `~/flood_gcm`. "Ice at the summit" is the snow left at its lowest point
in the year, the part that survived the summer, as metres of ice.

The summit is the T21 grid cell at 74.7° N, 320.6° E, on 981 m of ground:

| Year | Summit annual mean / warmest 5 days | Snowfall (water) | Ice at the summit | Greenland cells keeping snow all year | Deepest Greenland snow, as ice | Global mean | Sea ice north of 40° N |
|---|---|---|---|---|---|---|---|
| 40 | 5 / 12 °C | 297 mm | none | 0 of 25 | 0.0 m | 18.1 °C | 0 % |
| 60 | −1 / 9 °C | 518 mm | none | 0 of 25 | 0.2 m | 14.8 °C | 0 % |
| 80 | −6 / 2 °C | 645 mm | 0.1 m | 3 of 25 | 0.3 m | 11.9 °C | 1 % |
| 90 | −10 / 0 °C | 607 mm | 2.3 m | 16 of 25 | 2.8 m | 10.4 °C | 4 % |
| 100 | −17 / −3 °C | 447 mm | 6.9 m | 22 of 25 | 7.4 m | 8.7 °C | 11 % |
| 120 | −47 / −19 °C | 80 mm | 11.8 m | 25 of 25 | 14.5 m | 3.4 °C | 47 % |
| 140 | −50 / −24 °C | 38 mm | 13.1 m | 25 of 25 | 18.0 m | −1.1 °C | 76 % |
| 161 | −62 / −39 °C | 7 mm | 13.4 m | 25 of 25 | 19.6 m | −7.0 °C | 99 % |
| 200 | −68 / −56 °C | 4 mm | 13.7 m | 25 of 25 | 20.7 m | −17.2 °C | 100 % |
| 250 | −74 / −57 °C | 3 mm | 13.9 m | 25 of 25 | 20.9 m | −29.8 °C | 100 % |
| 300 | −77 / −64 °C | 1 mm | 14.0 m | 25 of 25 | 21.1 m | −49.4 °C | 100 % |
| 325 | −88 / −64 °C | 0 mm | 14.1 m | 25 of 25 | 21.3 m | −71.5 °C | 100 % |

- **The snow survives the summers, from year 83 on.** With the aerosol faded
  (`runs/flood_b1`), the summit kept snow through the summer in only 74 of 534
  years and never held more than 0.7 m of ice (year 123). Held at 25 %, it
  keeps snow every year from year 83, and from year 90 its warmest days stay
  below freezing.
- **Nearly all the ice forms in 40 years.** The summit gains 0.40 m of ice a
  year in years 83–103 and 0.19 m a year in years 103–123. After that the
  gain drops to 0.04 m a year until year 160, then 0.004 m a year.
- **Then the snowfall stops.** It peaks near 600 mm a year around year 85,
  falls to 80 mm by year 120, and averages under 4 mm a year after year 160.
  By year 161 the sea north of 40° N is frozen over, and the cold air carries
  almost no moisture.
- **The planet does not stop cooling.** Without the fading, the global mean
  falls through 0 °C near year 135 and reaches −72 °C by year 325, still
  falling about 1 °C a year. Those temperatures are far outside anything
  PlaSim was built for, so the run was stopped there.
- **Against the yardstick:** the assumption needs 3.49 m of ice a year at the
  summit, 1,134 m by year 325. PlaSim's summit holds 14.1 m, about 1 %. Its best
  20 years reach 0.4 m a year, about a ninth of the yardstick.
- **The box model agrees on direction.** With 25 % held its sea freezes over by
  year 237, and its summit ice stops growing at 40 m (section 8).

## 10. The PlaSim run with the ice-core aerosol

**Purpose:** see what a weather model does at Greenland's summit, and
worldwide, under the aerosol history the core implies:

- Does the snow survive the summers?
- How fast does ice build?
- Does the sea freeze over?

**Option chosen:** non-sea-salt sulfate with very large loads damped (`nss`,
`crowley`), in `runs/flood_core_nss_crowley`. Run 2026-11-23 to 24, all 700 years.

- **Why this one:** it is the middle case. Its cut averages 9 % over years
  1–700, 8 % in the first century, and peaks near 20 % in the
  glacial-ice centuries. In the box model it keeps the sea open.
- **Undamped non-sea-salt** (not run): a 32 % mean cut, with years at 95 %. It
  is stronger than Oard's 25 %, which already froze PlaSim's northern sea by
  year 161 (section 9).
- **Volcanic spikes only** (not run): a 3 % mean cut, close to the fading
  default already run (flood_b1).

**Commands:**

```bash
cd ~/post_flood_ice_age_sim
python core_aerosol.py --sulfate nss --large crowley --n-years 1000 \
       --write ~/flood_gcm/runs/cuts_nss_crowley.txt
cd ~/flood_gcm
python3 analysis/make_year0.py runs/flood_core_nss_crowley
python3 analysis/run_years.py runs/flood_core_nss_crowley --years 700 \
       --cut-file runs/cuts_nss_crowley.txt
python3 analysis/greenland_summit.py runs/flood_core_nss_crowley runs/flood_held25 runs/flood_b1 \
       --plot plasim_summit_ice.png
```

**Set-up:** the same year-0 conditions as the other runs:

- uniform 30 °C sea;
- ice sheets removed and their ground lowered to a third;
- a 3,700 m mixed-layer ocean with no currents;
- 8 processes.

700 years take about 5.5 hours at about 28 s a year.

**Compared with:**

- `runs/flood_b1`: fading 25 %, 534 years;
- `runs/flood_held25`: Oard's 25 % held, stopped at year 325 (section 9).

**Measured:** with `analysis/greenland_summit.py`, the regional ice table in
the README, and sea ice north of 40° N.

- **Summit:** temperature, snowfall, snow left at its lowest point each year
  and on the last day.
- **Greenland:** how many cells keep snow all year.
- **Worldwide:** global mean temperature, sea ice north of 40° N, and
  year-round snow by region.

The yardstick is the 3.49 m of ice a year the assumption needs at the summit.

### Results

The summit figure in section 9 includes this run.

| Year | Cut | Summit annual mean / warmest 5 days | Snowfall (water) | Ice at the summit | Greenland cells keeping snow all year | Deepest Greenland snow, as ice | Global mean | Sea ice north of 40° N |
|---|---|---|---|---|---|---|---|---|
| 100 | 7 % | 3 / 17 °C | 401 mm | none | 0 of 25 | 0.2 m | 20.1 °C | 0 % |
| 150 | 14 % | −5 / 12 °C | 465 mm | none | 0 of 25 | 0.2 m | 16.3 °C | 3 % |
| 200 | 7 % | −20 / 8 °C | 243 mm | none | 0 of 25 | 0.2 m | 12.3 °C | 36 % |
| 250 | 18 % | −38 / −6 °C | 110 mm | 0.3 m | 25 of 25 | 1.0 m | 6.7 °C | 65 % |
| 300 | 19 % | −50 / −20 °C | 43 mm | 2.0 m | 25 of 25 | 7.6 m | −0.6 °C | 96 % |
| 350 | 18 % | −61 / −38 °C | 11 mm | 3.3 m | 25 of 25 | 12.0 m | −7.4 °C | 100 % |
| 400 | 9 % | −48 / −5 °C | 58 mm | 5.0 m | 23 of 25 | 17.2 m | −5.7 °C | 100 % |
| 450 | 7 % | −44 / 1 °C | 100 mm | 6.3 m | 23 of 25 | 22.6 m | −5.5 °C | 99 % |
| 500 | 5 % | −40 / 2 °C | 110 mm | none | 6 of 25 | 26.4 m | −5.2 °C | 98 % |
| 600 | 5 % | −37 / 3 °C | 94 mm | none | 6 of 25 | 31.8 m | −5.7 °C | 97 % |
| 700 | 6 % | −38 / 3 °C | 110 mm | none | 6 of 25 | 26.6 m | −5.8 °C | 96 % |

- **For two centuries the snow melts every summer.** The cut averages about
  9 % over years 1–200, against Oard's 25 %. The summit's snowfall rises to
  about 500 mm a year, but its warmest days reach 8–28 °C. It keeps snow
  through the summer in 29 scattered years before year 263, and every year
  from then until year 498.
- **The glacial-ice centuries freeze the north.** In years 230–390 the cut
  averages 14 % (mostly 8–19 %, at most 26 %). The global mean falls below 0 °C in year 296 and reaches its low,
  −7.8 °C, in year 387. The sea north of 40° N is 99 % frozen from year 320.
- **The ice grows slowly and the snow dries up again.** The summit gains
  0.05 m of ice a year in years 263–300 and about 0.03 m a year in years
  300–400. Snowfall drops to 11–40 mm a year in years 300–390, as in the held
  run. The ice peaks at 6.4 m in year 449.
- **When the cut eases, the summit loses it all.** From about year 400 the cut
  settles at 4–7 % (mean 5.7 %), read from the Holocene ice. The climate holds steady:
  global mean about −5.6 °C, the northern sea 96–98 % frozen, about 100 mm of
  snow a year at the summit. But the summit's warmest 5 days now reach about
  +3 °C in a typical year and up to +9 °C, and melt outruns snowfall. The ice
  shrinks after year 449, fast from year 472, and is gone by year 499. In the 201 years after that the summit keeps snow through 41
  summers, never more than 0.4 m.
- **Most of Greenland melts too.** All 25 cells keep snow in 114 years
  between years 250 and 395. After year 500 only 5–6 do. The deepest of those
  keeps growing, to 32 m of ice by year 600.
- **Against the yardstick:** at its most the summit holds 6.4 m of ice, against
  1,567 m the assumption needs by year 449 and 2,443 m by year 700.
- **Against the other runs:** this history avoids the runaway of Oard's held
  25 %, which reached −72 °C by year 325. It builds less summit ice than that
  run (14.1 m) and loses it, while the fading run never held more than 0.7 m.

### All runs compared with the box model

`python compare_summit.py` draws the summit's ice in both models under each
aerosol history, with the cut that drove them. The box model is its transect at
72.6° N on 981 m of ground; PlaSim is its summit cell at 74.7° N on the same
ground. The box runs are cached in `results/summit_box_cache.npz`.

[![Greenland's summit in the box model (Modes A and B) and PlaSim under Oard's 25 % held, the fading 25 %, and the ice-core aerosol, against the ice-core assumption](summit_comparison.png)](summit_comparison.png)

| Aerosol | Mean cut, years 1–700 | Box Mode A, years 100 / 300 / 700 | Box Mode B, years 100 / 300 / 700 | PlaSim |
|---|---|---|---|---|
| Oard: 25 % held | 25 % | 62 / 85 / 85 m | 23 / 40 / 40 m | 6.9 m at year 100, 14.1 m at 325 (stopped) |
| Fading 25 % | 7 % | 65 / 104 / 194 m | 23 / 61 / 135 m | never above 0.7 m (534 years) |
| Ice-core, non-sea-salt, damped | 9 % | 88 / 137 / 203 m | 0.4 / 56 / 108 m | none at 100, 2.0 m at 300, 6.4 m at most (year 449), none at 700 |

- **The box model always keeps more ice at the summit than PlaSim.** Where
  PlaSim has any ice, the box model has 3 to 70 times as much, and often
  PlaSim has none. The box model's summers stay colder at that height, and it
  has no weather to bring warm air north.
- **In both models, more aerosol does not mean more ice.** Under Oard's 25 %
  held, the sea freezes and the ice stops growing: at 40 m in box Mode B, 14 m
  in PlaSim. The weaker histories give the box model more ice by year 700.
- **Nothing comes close to the yardstick.** The most ice at the summit in any
  run is 203 m at year 700 (box Mode A, ice-core aerosol), 8 % of the 2,443 m
  needed.

## 11. Limits

- **Most of the sulfate is not volcanic.** Only 8–18 % of the non-sea-salt
  sulfate is in spikes. The rest is background sulfate from marine and
  continental sources, which stays in the lower atmosphere for days to weeks
  and falls out nearer its source. Gao et al.'s factor was calibrated on
  stratospheric aerosol from single eruptions. Applied to background sulfate,
  it overstates the global load, probably by a lot. The `volcanic` option
  avoids this; `total` and `nss` do not.
- **The factor depends on the source.** A high-latitude source would use
  0.55–0.58 × 10⁹ km² instead of 2 × 10⁹, cutting every load by about 3.5.
- **One core, not an ice-sheet mean.** Gao et al. (2007) apply the factor to
  the mean deposition over Greenland. Single sites differ from it "as large as
  a factor of four", and cores north of 72° N "usually have less than average
  volcanic deposition". GISP2 is at 72.6° N.
- **Far outside the calibration.** The factors were calibrated on loads up to
  about 110 Tg (Tambora, optical depth about 0.7). Here the loads reach about
  1,000 Tg and the optical depth 3–7 in the glacial-ice years. A linear forcing
  at those depths overstates the cut; the Crowley damping is one correction.
- **Equal depth per year is a simplification.** Vardiman's and Hebert's
  accumulation curves fall off with time. They would put fewer years into the
  deep ice and more into the upper core.
- **Today's thickness, not the thickness laid down.** Deep ice has thinned as
  it flowed. On the young-earth reading it was laid down thicker, so the yearly
  deposition used here is the least the assumption implies.
- **No geography in the aerosol.** The cut is the same at every latitude and
  season. In PlaSim it is a lower solar constant.
- **Small simplifications:** the 95 % cap on the cut. Ice is counted at
  917 kg/m³ throughout; the firn in the top 80 m affects only years after
  about 4,000.

## 12. Sources

**Data:**

- Mayewski, P. A., L. D. Meeker, M. S. Twickler, S. I. Whitlow, Q. Yang,
  W. B. Lyons and M. Prentice (1997). Major features and forcing of
  high-latitude northern hemisphere atmospheric circulation using a
  110,000-year-long glaciochemical series. *J. Geophys. Res.* 102,
  26345–26366.
  - Data: [NOAA NCEI study 17805](https://data.commerce.gov/node/176758);
    file [iond.txt](https://www.ncei.noaa.gov/pub/data/paleo/icecore/greenland/summit/gisp2/chem/iond.txt).
  - Also at [PANGAEA](https://doi.pangaea.de/10.1594/PANGAEA.55533).
- Zielinski, G. A., P. A. Mayewski, L. D. Meeker, S. Whitlow and M. S. Twickler
  (1996). A 110,000-yr record of explosive volcanism from the GISP2 (Greenland)
  ice core. *Quaternary Research* 45, 109–118, doi:10.1006/qres.1996.0013.
  - [Article](https://www.cambridge.org/core/journals/quaternary-research/article/110000yr-record-of-explosive-volcanism-from-the-gisp2-greenland-ice-core/8B4088C6D45DD27D0435CBC3F25C34E0).
  - Data: [volcano.txt](https://www.ncei.noaa.gov/pub/data/paleo/icecore/greenland/summit/gisp2/chem/volcano.txt);
    [PANGAEA](https://doi.pangaea.de/10.1594/PANGAEA.56074).
- GISP2 depth to bedrock: [University of Maine GISP2 pages](https://climatechange.umaine.edu/gisp2/).
- GISP2 silty basal ice: [GISP2 and Byrd basal debris, *Annals of Glaciology*](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DA08BBEC007B7ABDC2ED1347DF36D689/S0260305500015329a.pdf/nature_of_basal_debris_in_the_gisp2_and_byrd_ice_cores_and_its_relevance_to_bed_processes.pdf).

**Conversion:**

- Gao, C., L. Oman, A. Robock and G. L. Stenchikov (2007). Atmospheric volcanic
  loading derived from bipolar ice cores: Accounting for the spatial
  distribution of volcanic deposition. *J. Geophys. Res.* 112, D09109,
  [doi:10.1029/2006JD007461](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2006JD007461).
  - Calibration factors: ¶[18]–[23].
  - Spatial variation: ¶[9]–[10].
  - Loads of past eruptions: Table 2.
- Gao, C., A. Robock and C. Ammann (2008). Volcanic forcing of climate over the
  past 1500 years: An improved ice core-based index for climate models.
  *J. Geophys. Res.* 113, D23111,
  [doi:10.1029/2008JD010239](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2008JD010239)
  ([PDF](https://climate.envsci.rutgers.edu/pdf/Gao2008JD010239.pdf)).
  - Load to optical depth to forcing: ¶[17].
  - The 31pts+2MAD criterion: section 6.1.
  - Crowley's damping: ¶[3].
- Stothers, R. B. (1984). The great Tambora eruption in 1815 and its aftermath.
  *Science* 224, 1191–1198, doi:10.1126/science.224.4654.1191.
- Wigley, T. M. L., C. M. Ammann, B. D. Santer and S. C. B. Raper (2005).
  Effect of climate sensitivity on the response to volcanic forcing.
  *J. Geophys. Res.* 110, D09107, doi:10.1029/2004JD005557.
- Crowley, T. J. (2000). Causes of climate change over the past 1000 years.
  *Science* 289, 270–277, doi:10.1126/science.289.5477.270.
- Pinto, J. P., R. P. Turco and O. B. Toon (1989). Self-limiting physical and
  chemical effects in volcanic eruption clouds. *J. Geophys. Res.* 94(D8),
  11165–11174, doi:10.1029/JD094iD08p11165.
- Trenberth, K. E., J. T. Fasullo and J. Kiehl (2009). Earth's global energy
  budget. *Bull. Amer. Meteor. Soc.* 90, 311–324, doi:10.1175/2008BAMS2634.1.
- Millero, F. J., R. Feistel, D. G. Wright and T. J. McDougall (2008). The
  composition of Standard Seawater and the definition of the
  Reference-Composition Salinity Scale. *Deep-Sea Research I* 55, 50–72.
  - Sodium and sulfate values as tabulated in
    [Stanford ocean-chemistry lecture 4](https://ocean.stanford.edu/courses/bomc/chem/lecture_04.pdf).
