# post_flood_ice_age_sim

A coupled box / energy-balance model that tests the Young-Earth-Creationist
"post-Flood rapid ice age" hypothesis (Michael Oard's heat-balance argument,
Larry Vardiman's warm-ocean experiments): a uniformly warm ocean (~30 °C) plus
volcanic shading is said to build the continental ice sheets in ~500 years and
melt them by ~700.

The model runs the same scenario twice:

| | Mode A: "uncoupled boundary" | Mode B: "coupled conservation of energy" |
|---|---|---|
| Moisture reaching the continent | from the real, warm ocean | from the real, warm ocean |
| Heat the continental air receives | only what **present-day** marine air would deliver | what the moisture actually carries: sensible heat, `L_v` on condensation, `L_f` on freezing |
| Water-vapour greenhouse over land | present-day marine humidity | actual marine humidity |
| Energy conserved? | no (the ocean pays for heat that is never delivered) | yes, to round-off (tested) |

Three switches change what is assumed:

| Switch | Default | Alternative |
|---|---|---|
| Where the aerosol dims sunlight | worldwide | `--land-only` (the original brief) |
| Latent heat of the extra precipitation, Mode B | delivered to the land air | `--latent-heat off` |
| Aerosol history | fading from year 0 with a 200-year e-folding time | `--decay N`; `--profile sustained`, `periodic`, `constant`; `--duration` |

`--original-brief` selects the first specification in one step: dimming over
land only, held at full strength for 500 years, then a 50-year fade.

It also tracks a third, diagnostic box: **eastern Anatolia (the Ararat
region)**, where the post-Flood population is said to have restarted; maps the
**growing season by latitude and elevation** (up to the Ararat-area elevation);
and **reproduces Oard's published heat-balance table** from his own inputs.

The same year-0 conditions were then run in a real climate model, **PlaSim**
(`~/flood_gcm`), which has geography, weather, seasons and sea ice. See
"Weather model check (PlaSim)" below.

## Findings

The hypothesis as published (Oard 1990, *An Ice Age Caused by the Genesis
Flood*): a 30 °C ocean plus volcanic dimming builds ice sheets averaging 700 m
deep in the Northern Hemisphere and 1,200 m in Antarctica in about 500 years.
The ocean cools to 10 °C, and the ice melts in the following two centuries.
Two models were run from those conditions:

- **This box model:** default settings, with 25 % of sunlight cut worldwide at
  year 0 and the cut fading on a 200-year e-folding time.
- **PlaSim:** 534 of a planned 1,000 years, with the same fading aerosol. The
  run was stopped there. A second run held Oard's 25 % every year with no
  fading. It was stopped at year 325, with the world mean at −72 °C.
  The table's PlaSim column is the fading run unless marked "held".

| Claim | Source | Box model | PlaSim |
|---|---|---|---|
| 492 years to glacial maximum (his best case) | Oard 1990, Appendix 1 | **reproduced**: all 16 entries of his table within 1.1 %, from his own fluxes | not applicable |
| 813 m mean ice depth on his ice-sheet area at year 500 | Oard 1990 | **short**: 238 m (Mode A), 392 m (Mode B); 780 / 490 m under the original brief | **no ice sheets** outside Tibet and the Himalaya; snow on land holds 1.1 m of sea level at year 534 |
| Ocean cools from 30 °C to 10 °C by the maximum | Oard 1990 | 12.9 / 10.2 °C at year 500 | about 6 °C by year 450 (no currents, ocean mixed to 3,700 m) |
| Ice gone about 200 years after the maximum | Oard 1990 | **no**: Mode B is still growing at year 1,000; it melts only at snow albedo 0.55 or lower | nothing to melt |
| Arctic Ocean largely open, feeding the snow | Oard (Sultan & Gollmer report disagreeing with him on this) | the ocean box never freezes over under the fading aerosol | **frozen**: 100 % ice-covered by year 200, for the rest of the run (held 25 %: north of 40° N frozen by year 161) |
| Greenland's deep core layers formed in a few centuries | Hebert 2021–2023 | **far short**: at the summit's latitude on 981 m of ground, Mode B keeps its snow through every summer from year 39 and has 94 m of ice by year 500, 207 m by year 1,000; the cores hold about 3,000 m | the summit keeps snow through the whole year in 74 of 534 years, in spells between years 117 and 291, but never more than about 1 m of ice before a warm summer removes it all. **Held 25 %:** it keeps snow every summer from year 83, but once the northern sea freezes (year 161) the snowfall stops; 14.1 m of ice at year 325. **Ice-core aerosol:** snow kept every summer in years 263–498, at most 6.4 m of ice, all melted by year 499 |
| Glaciers in the Himalaya and Andes; Laurentide and Cordilleran outlines; Siberia and Greenland ice-free; Arctic Ocean frozen | Sultan & Gollmer 2023 (NASA ModelE) | not testable (no geography) | agrees on the Himalaya, Siberia, Greenland and the Arctic Ocean; **no** Laurentide, Cordilleran or Andean ice |
| Ararat region habitable soon after the landing | Genesis 8–11 | Mode B: year-round snow from year 96 | 125–175 growing days at 1,700 m; no year-round snow |
| Babel about 100 years after the Flood, in the plain of Shinar | Ussher; Hodge; Snelling & Matthews | **Babylon under water**: 18–23 m deep at years 101–130, dry from year 269 | **Babylon under water**: 32–33 m deep through year 534 |

In short:

1. **Oard's arithmetic reproduces; his outcome does not survive energy
   conservation.** With the heat the moisture carries delivered to the land
   (Mode B), the box model gets about half his ice. It never reaches his 10 °C ocean or his
   meltdown.
2. **Adding weather removes the ice sheets.** In PlaSim, thin snow on
   North America, Scandinavia and Siberia melts every summer. Greenland keeps
   a few patches for a century or two. Only the high Tibetan plateau keeps
   its snow for good. The box model keeps snow reflective all
   year, which is what lets it build ice.
3. **No model here builds Greenland's ice core in a few centuries.** PlaSim's
   summit keeps snow through some summers between years 117 and 291, but
   never more than about 1 m of ice before a warm summer removes it. With
   Oard's 25 % held, it keeps its snow every summer from year 83, but builds
   only 14 m of ice before the frozen sea shuts off its snowfall. The box model's
   summit keeps all its snow but gains only about 0.2 m of ice a year: 94 m
   by year 500. Hebert's ice
   models come close to the observed thickness with snowfall tuned by trial,
   and they lay down one layer per year. The deep GISP2 ice would need 400–550
   counted layers for each year of his model.
4. **Babylon cannot have been the site of Babel at the usual dates.** On this
   project's sea level, which starts 65 m above today's because no ice is on
   land at year 0, Babylon (32 m) is under water about 100 years after the
   Flood in both models. In the box model it emerges only at year 269. In
   PlaSim it is still 32 m under water at year 534. The conclusion rests on
   that starting sea level; see "Mesopotamia and the Tower of Babel" below.

## Quick start

```bash
pip install -r requirements.txt
python cli.py          # ~4 min: every section below; --no-sweep, --no-histories etc. skip parts
python cli.py --original-brief       # land-only dimming held 500 years (the first specification)
python cli.py --latent-heat off      # Mode B without the latent heat of the extra precipitation
pytest                 # 76 tests, ~40 s
```

`python cli.py --help` lists the options (`--t-ocean`, `--dimming`, `--tau`,
`--stratified`, `--profile` (including `core`, the aerosol from the GISP2 sulfate), `--duration`, `--land-only`, `--latent-heat`, `--ararat-elevation`,
`--years`, `--no-sweep`, `--no-transect`, `--no-sensitivity`, `--no-gcm-check`, ...).
Outputs: a terminal report, `simulation_results.png`, `growing_season.png`,
`sweep_results.png`, `simulation_results.csv` (every annual series for both modes). The full reports
are kept in `results/report_default.txt` and
`results/report_original_brief.txt`.

| File | Contents |
|---|---|
| `physics.py` | constants, Clausius-Clapeyron, bulk fluxes, radiation, phase and ice helpers, `Params` |
| `simulator.py` | vectorised time stepper, present-day calibration, comparison / sweep / summary helpers |
| `oard.py` | Oard's Appendix 1 tables, his time-to-glacial-maximum formula, comparison with a model run |
| `transect.py` | growing-season diagnostic on a latitude × elevation grid of land sites |
| `landarea.py` | farmable land area from real hypsometry, with sea level |
| `greenland_summit.py` | snow and ice at the latitude of Greenland's summit (`python greenland_summit.py`) |
| `core_aerosol.py` | aerosol year by year from the GISP2 sulfate on a young-earth timescale (`--profile core`) |
| `compare_summit.py` | Greenland's summit in the box model and PlaSim under three aerosol histories (`summit_comparison.png`) |
| `summit_storms.py` | snow storms a year at PlaSim's summit against one storm per GISP2 layer (`summit_storms.png`) |
| `aerosols.md` | how the aerosol is derived from the sulfate, with sources; PlaSim with Oard's 25 % held, and the PlaSim run with the ice-core aerosol |
| `data/gisp2/` | GISP2 ion and volcanic-sulfate files from NOAA NCEI (Mayewski et al. 1997; Zielinski et al.) |
| `data/hypsometry.npz` | area of the Earth's surface by 5° latitude band and 10 m elevation bin |
| `tools/build_hypsometry.py` | rebuilds that table from the GMT 10-arc-minute relief grid (needs `h5py`) |
| `animate.py` | map animation of growing days on real terrain (`python animate.py --mode B`; `--profile constant` holds the aerosol) |
| `data/relief_10m.npz` | the 10-arc-minute relief grid as a plain array (built by `tools/build_relief.py`) |
| `visualize.py` | the three figures |
| `cli.py` | default comparison and report |
| `tests/` | unit tests for the physics and integration tests for the solver |

## Results with the default settings

30 °C ocean mixed to 3,700 m; a worldwide aerosol layer cutting sunlight by 25 %
at year 0 and fading with a 200-year e-folding time; 1,000 years at 5-day steps.
Full output: `results/report_default.txt`.

| | Mode A | Mode B |
|---|---|---|
| Continental air, annual mean, year 10 | −12.4 °C | +5.8 °C |
| Continental warmest 5 days, year 10 | −1.7 °C | +23.2 °C |
| First year with perennial ice | 1 | 42 |
| Ocean freezes over | never | never |
| Ocean, year 200 / 500 / 1,000 | 10.4 / 12.9 / 16.0 °C | 9.7 / 10.2 / 14.7 °C |
| Ice thickness at year 500 / 700 / 1,000 | 99 / 91 / 81 m | 163 / 237 / 354 m |
| Mean depth on Oard's ice-sheet area at year 500 (he publishes 813 m) | 238 m | 392 m |
| Sea level vs. today at year 1 / 500 / 1,000 | +65 / +28 / +35 m | +65 / +5 / −66 m |
| Anatolia under year-round snow | years 2–91 | year 96 onward |
| Anatolia growing days, years 351–450 (180 today) | 175 | 0 |
| Babylon above the sea and farmable | years 158–730 | from year 269 |
| Land with ≥ 90 growing days, years 351–450 (101 million km² today) | 84 | 61 |
| Heat ignored by the land budget, year 1 | 84 W m⁻² of land | 0 |

![summary](simulation_results.png)

1. **The ocean stays open.** It bottoms out near 8–10 °C around year 300 and
   recovers. Holding the same layer at full strength for 500 years freezes it
   over in year 237 (Mode B) instead, and a frozen sea supplies no snow.
2. **Mode B ends up with more ice than Mode A.** Mode A's land is calculated
   as if the sea air were today's, so it never feels the ocean cooling; as the
   aerosol fades its summers creep above freezing and its ice peaks at 104 m
   in year 332. Mode B's land cools with the ocean and keeps its ice.
3. **Mode B's ice does not melt off.** It is still growing at year 1,000,
   held by its own reflectivity after the aerosol has gone.
4. **Against Oard's figures:** 29 % (Mode A) and 48 % (Mode B) of his ice
   volume at year 500; the ocean is at 12.9 / 10.2 °C against his 10 °C.
5. **The Ararat region:** Mode A thaws it after year 91 and returns it to
   near today's growing season. Mode B puts it under year-round snow from
   year 96 for the rest of the run.

### Latent heat switch

`--latent-heat off` removes, from Mode B, the latent heat of the precipitation
that actually falls (2.83 MJ per kg condensed and frozen), leaving only today's.
The report runs all four combinations:

| What the land air receives | Continent, yr 10 | Warmest days | Ice starts | Ice yr 500 | Ice yr 700 | Energy error |
|---|---|---|---|---|---|---|
| A: nothing extra | −12.4 °C | −1.7 °C | year 1 | 99 m | 91 m | 24.6 W m⁻² |
| A + latent heat | −3.1 °C | 7.1 °C | year 12 | 173 m | 221 m | 7.2 W m⁻² |
| B without latent heat | −7.3 °C | 0.8 °C | year 1 | 186 m | 234 m | 16.9 W m⁻² |
| B: everything | +5.8 °C | 23.2 °C | year 42 | 163 m | 237 m | 0.0 W m⁻² |

Latent heat is worth 9–13 °C on the continent in the first decade and is what
keeps Mode B ice-free for 42 years; without it ice starts in year 1 even with
the warm air delivered. By year 700 the totals converge, because the fading
layer and cooling ocean leave little extra heat to deliver.

Bookkeeping: in Mode B the precipitation releases 6.1 × 10²⁵ J over land in
years 1–360, 36 W m⁻² of land on average (55 in the first century), for
18 million km³ of ice kept. Building 50 million km³ in 360 years would release
1.3 × 10²⁶ J: 22 W m⁻² averaged over the globe, 77 over all land, or 184 over
the ice-sheet area alone.

### Aerosol history

25 % peak dimming, worldwide. Every entry is Mode A / Mode B.

| History | Mean cut, yr 1–500 | Ice starts | Ocean freezes | Ice yr 500 (m) | Ice yr 1,000 (m) |
|---|---|---|---|---|---|
| Fading, 50-yr e-folding | 2.5 % | 1 / never | never | 61 / 0 | 50 / 0 |
| Fading, 100-yr e-folding | 5.0 % | 1 / 62 | never | 73 / 175 | 59 / 329 |
| **Fading, 200-yr e-folding (default)** | 9.2 % | 1 / 42 | never | 99 / 163 | 81 / 354 |
| Fading, 400-yr e-folding | 14.3 % | 1 / 37 | never | 127 / 133 | 122 / 274 |
| Held 100 yr, then 50-yr fade | 7.5 % | 1 / 33 | never | 58 / 178 | 44 / 342 |
| Held 500 yr, then 50-yr fade | 25.0 % | 1 / 33 | 303 / 237 | 107 / 71 | 0 / 71 |
| Eruption every 2 yr, 1-yr clearing | 10.8 % | 1 / 93 | never | 125 / 130 | 163 / 233 |
| Eruption every 10 yr, 1-yr clearing | 2.5 % | 1 / 241 | never | 68 / 39 | 68 / 240 |

The ocean freezes once the layer fades more slowly than a 600–700 year
e-folding time (a mean cut near 18 % over the first 500 years). The fastest
fade builds no ice at all in Mode B; the most ice comes at a mean cut of 5–10 %.
The 200-year default is a choice, made to fade over the 500-year build-up Oard
describes. Real aerosol clears in a year or two, so any history longer than
that stands for continuing eruptions.

### Aerosol from the GISP2 ice core (`--profile core`)

[![Sulfate in the GISP2 core, each sample placed at the year its depth gives, above the aerosol it implies if the bottom 80 % formed in 700 years](core_aerosol.png)](core_aerosol.png)

The full method, every source, and the PlaSim run with it (700 years; results
below under "Greenland and the ice cores") are in
[`aerosols.md`](aerosols.md). In short:

`--profile core` takes the cut in sunlight year by year from the sulfate
measured in the GISP2 core at Greenland's summit: 12,188 samples from 2.6 m to
3,040 m (Mayewski et al. 1997, *J. Geophys. Res.* 102:26345; `data/gisp2/iond.txt`,
from NOAA NCEI). Bedrock is at 3,053 m. Samples below 2,808 m have no published
age because the ice there is folded, but they were measured and are used.
`core_aerosol.py` does the conversion, and `python core_aerosol.py --plot
core_aerosol.png` draws the figure. PlaSim can take the same history:
`python core_aerosol.py --write cuts.txt`, then `run_years.py --cut-file cuts.txt`.

**Assumption** (switches in brackets):

- The bottom 80 % of the core by depth (`--core-fraction`) formed in the first
  700 years after the Flood (`--core-years`). Each year laid down an equal
  slice of depth: 3.5 m of ice. Bedrock is year 0.
- The top 20 % formed evenly from then until today, 4,350 years after the
  Flood (`--core-flood-age`).

**From sulfate to sunlight:**

1. **Concentration:** each year's slice of ice takes the mean of its samples. A
   slice that falls in a gap between samples takes the value interpolated
   between its neighbours, and the bottom 13 m takes the deepest sample's value.
2. **Deposition:** concentration × the ice laid down that year.
3. **Global load:** deposition × 2 × 10⁹ km² (Gao et al. 2007, calibrated on
   bomb tests, Pinatubo and Tambora; range 1–3 × 10⁹, `--core-factor`). Those
   eruptions cleared in about a year, so each year's deposit counts as that
   year's mean load.
4. **Optical depth and forcing:** load ÷ 150 Tg (Stothers 1984), then −20 W m⁻²
   per unit of optical depth (Wigley et al. 2005), both as used by Gao et al.
   (2008).
5. **Cut:** forcing as a share of the 240 W m⁻² of sunlight absorbed today,
   capped at 95 %.

**Which sulfate counts** (`--core-sulfate`):

- `total`: everything measured.
- `nss` (default): non-sea-salt sulfate, the total minus 0.252 × sodium (sea
  water's ratio).
- `volcanic`: spikes of non-sea-salt sulfate more than two median absolute
  deviations above a 31-sample running median (Gao et al. 2008's criterion);
  only the excess counts.

`--core-large crowley` damps loads above 15 Tg by the power 2/3 (Crowley 2000),
for aerosol that grows into larger, less reflective particles in very large
clouds.

Cut in sunlight:

| Years | Ice | All sulfate | Non-sea-salt | Non-sea-salt, Crowley | Volcanic only |
|---|---|---|---|---|---|
| 1–100 | 3,053–2,704 m, folded basal and glacial | 30 % | 28 % | 8 % | 1.9 % |
| 101–200 | 2,704–2,356 m, glacial | 41 % | 39 % | 10 % | 3.4 % |
| 201–400 | 2,356–1,658 m, glacial (Holocene from year 394) | 58 % | 55 % | 13 % | 4.0 % |
| 401–500 | 1,658–1,309 m, Holocene | 19 % | 19 % | 6.5 % | 3.9 % |
| 501–700 | 1,309–611 m, Holocene | 14 % | 13 % | 5 % | 2.2 % |
| 701–1,000 | 611–560 m | 0.7 % | 0.6 % | 0.6 % | 0.1 % |

In the box model (30 °C ocean, the defaults otherwise):

| Aerosol | Mean cut, years 1–700 | Ice from year (Mode B) | Ice at 500 / 700 / 1,000, Mode A | Ice at 500 / 700 / 1,000, Mode B | Sea frozen over (Mode B) | Greenland summit, 981 m: snow kept from year (Mode B) | Summit ice at 500 / 700 / 1,000 (Mode B) |
|---|---|---|---|---|---|---|---|
| Fading 25 % (default) | 7 % | 42 | 99 / 91 / 81 m | 163 / 237 / 354 m | no | 39 | 94 / 135 / 207 m |
| Oard: 25 % held | 25 % | 33 | 107 / 107 / 107 m | 71 / 71 / 71 m | year 237 | 34 | 40 / 40 / 40 m |
| Core, all sulfate | 33 % | 24 | 75 / 64 / 0 m | 54 / 54 / 54 m | year 155 | 31 | 29 / 29 / 29 m |
| Core, non-sea-salt | 32 % | 25 | 78 / 65 / 0 m | 56 / 56 / 56 m | year 161 | 31 | 31 / 31 / 31 m |
| Core, non-sea-salt, Crowley | 9 % | 126 | 125 / 126 / 106 m | 121 / 175 / 281 m | no | 98 | 81 / 108 / 166 m |
| Core, volcanic only | 3 % | 169 | 80 / 77 / 64 m | 72 / 155 / 264 m | no | 196 | 94 / 140 / 215 m |

What this shows:

- **Read as aerosol, the glacial-period ice is extreme.** It holds about three
  times the Holocene sulfate. At 3.5 m of ice a year, the published conversion
  turns it into a 40–60 % cut. That is far beyond Oard's 25 % and far outside
  what the factors were calibrated on (Tambora, about 110 Tg, an optical depth
  near 0.7, against 3–7 here).
- **More aerosol gives less ice, not more.** With all or non-sea-salt sulfate
  the sea freezes over in year 155–161, snowfall stops, and Mode B's ice stalls
  at 54–56 m. The damped and volcanic-only histories keep the sea open and reach
  264–281 m by year 1,000, less than the default's 354 m.
- **Greenland's summit stays far short of the assumption.** The assumption puts
  2,443 m of ice there by year 700, 3.5 m a year. The box model's summit holds
  29–140 m by year 700, 1–6 % of that. The most ice comes from the weakest
  aerosol.
- **The two strongest histories are outside the model's range.** With all or
  non-sea-salt sulfate, the cut reaches 95 % in some years and the summit's
  warmest days fall to between −71 and −147 °C. Those rows show only that this
  much aerosol would freeze the sea and stop the snow, not a climate to read
  in detail.

### Other sensitivities

Every entry is Mode A / Mode B.

| Snow albedo | Ice yr 500 (m) | Ice yr 700 (m) | Ice yr 1,000 (m) | Anatolia: years of year-round snow | Anatolia: growing days, yr 351–450 |
|---|---|---|---|---|---|
| 0.65 (default) | 99 / 163 | 91 / 237 | 81 / 354 | 90 / 905 | 175 / 0 |
| 0.55 | 0 / 93 | 0 / 96 | 0 / 45 | 0 / 368 | 185 / 0 |
| 0.45 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 185 / 121 |

- **Snow albedo** still decides the outcome: at 0.55 only Mode B builds ice
  and it is melting by year 1,000; at 0.45 neither does.
- **Ocean mixing:** with a 100 m mixed layer instead of a fully mixed ocean,
  the surface freezes within a century and Mode B builds 3 m of ice. The open
  ocean in the default run depends on the whole 3,700 m column giving up heat.
- **Starting temperature and peak dimming** (Mode B ice at year 500, m):

| Ocean T₀ | 0 % | 10 % | 25 % | 40 % | 50 % |
|---|---|---|---|---|---|
| 20 °C | 0 | 200 | 156 | 57 | 36 |
| 25 °C | 0 | 159 | 166 | 129 | 53 |
| 30 °C | 0 | 91 | 163 | 135 | 65 |
| 35 °C | 0 | 21 | 157 | 137 | 76 |

More dimming is not more ice: past about 25 % the ocean cools so fast that
the snow supply falls.

### Growing season, sea level and Babylon

Days per year above 5 °C at 0 / 850 / 1,700 m (height above the sea of the time):

| Latitude | Today | Mode A, yr 351–450 | Mode B, yr 26–75 | Mode B, yr 351–450 |
|---|---|---|---|---|
| 0° | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 354 |
| 10° | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 265 |
| 20° | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 294 | 365 / 305 / 0 |
| 30° | 365 / 325 / 250 | 365 / 310 / 0 | 365 / 307 / 80 | 274 / 0 / 0 |
| 40° | 270 / 180 / 125 | 265 / 180 / 0 | 299 / 256 / 158 | 0 / 0 / 0 |
| 50° | 150 / 95 / 0 | 152 / 0 / 0 | 249 / 178 / 148 | 0 / 0 / 0 |
| 60° | 90 / 0 / 0 | 0 / 0 / 0 | 166 / 131 / 45 | 0 / 0 / 0 |
| 70° | 0 / 0 / 0 | 0 / 0 / 0 | 78 / 25 / 0 | 0 / 0 / 0 |

In years 351–450 the highest latitude with at least 90 growing days is 55°
(Mode A) or 30° (Mode B) at sea level, 45° or 20° at 850 m, and 20° or 10° at
1,700 m. Equatorial lowlands average 25 °C in Mode A and 18 °C in Mode B,
against 26 °C today.

| Sea level vs. today (m), year | 1 | 100 | 200 | 500 | 700 | 1,000 |
|---|---|---|---|---|---|---|
| Mode A | +65 | +38 | +29 | +28 | +32 | +35 |
| Mode B | +65 | +55 | +40 | +5 | −22 | −66 |

Land at or below 1,700 m with at least 90 growing days, with that sea level
(million km²; 101 today): Mode A 65 in years 1–25, 84 in years 351–450, 89 in
years 601–700; Mode B 106 in years 26–75, 61 in years 351–450, 65 in years
601–700. Holding the sea at today's level instead changes these by 2–11.

Babylon (32.5°N, 32 m) always has a growing season; the sea decides. It is
above water in years 158–730 in Mode A and from year 269 in Mode B. At snow
albedo 0.55 it never emerges in Mode A and is dry only in years 473–770 in
Mode B; at 0.45 it never emerges.

![growing season](growing_season.png)

## Results under the original brief (`--original-brief`)

Everything from here to "Weather model check (PlaSim)" was computed under the first
specification: dimming over land only, held at full strength for 500 years.
Those numbers reproduce with `python cli.py --original-brief` and are kept in
`results/report_original_brief.txt`. The default results above supersede them.

30 °C ocean mixed to 3,700 m; 25 % dimming over land held for 500 years, then a
50-year decay; 1,000 years at 5-day steps.

| | Mode A | Mode B |
|---|---|---|
| Continental air, annual mean, year 10 | −12.6 °C | +8.0 °C |
| Continental warmest 5 days, year 10 | −2.1 °C | +24.7 °C |
| Share of precipitation falling as snow, years 1–500 | 100 % | 82 % |
| First year with perennial ice | 1 | 122 |
| Ice thickness at year 500 / 700 | 325 / 356 m | 204 / 285 m |
| Mean depth on Oard's ice-sheet area at year 500 (he publishes 813 m) | 780 m | 490 m |
| Sea-level drop at year 500 / 700 | 120 / 131 m | 75 / 105 m |
| Ice still present at year 1,000 | 349 m | 373 m (still growing) |
| Anatolia annual mean, year 10 / 100 / 500 | −2.9 / −2.9 / −2.9 °C | +19.4 / +13.2 / −5.7 °C |
| Anatolia: years with year-round snow (snow albedo 0.65) | 598 (years 2–599) | 512 (years 315–826) |
| Heat ignored by the land budget, year 1 | 85 W m⁻² of land | 0 |
| Energy-budget error, years 1–100 | −14 W m⁻² global mean | ~10⁻¹² |

### What the model shows

1. **Mode A breaks conservation of energy, and it matters at first.** In the
   first decade the moisture flux carries ~190 W m⁻² of sensible and latent heat
   onto the continent; Mode A's land budget counts ~110 and drops the rest.
   With the heat delivered (Mode B) the continent is ~21 °C warmer, summers
   reach 25 °C, 60 % of precipitation is rain, and no snow survives a summer
   for 122 years.
2. **Coupling delays the ice age; in this model it does not prevent it.** Once
   the ocean has cooled to ~24 °C its heat export no longer offsets a 25 % loss
   of sunlight, snow persists, and snow-albedo feedback locks the continent
   cold. Mode B ends up with 37 % less ice at year 500 and 20 % less at year 700.
3. **The volcanic dimming does the work.** With no dimming Mode B builds no ice
   at any starting ocean temperature from 20 to 35 °C; at 10 % dimming and a
   30 °C ocean it builds 48 m in 500 years. A 25 % reduction held for five
   centuries is roughly −20 to −40 W m⁻² over the continents, an order of magnitude
   beyond the ~1 % global dimming that followed Pinatubo (1991) for about two
   years.
4. **3,000 m is not Oard's claim; against his own figures Mode A matches.**
   3,000 m is the summit scale of today's ice sheets. Oard's published mean
   depths are 700 m (Northern Hemisphere) and 1,200 m (Antarctica). Put on that
   footprint, the model's ice at year 500 averages 780 m in Mode A and 490 m in
   Mode B, against 813 m published (see "Reproducing Oard" below).
5. **Whether the ice melts by year 700 depends on the snow albedo.** At the
   default 0.65 the ice sustains itself after the dimming ends. At 0.55 it
   halves by year 700 and is gone (Mode A) or nearly gone (Mode B) by year
   1,000. At 0.45 it is gone by year 700, but only 67 / 28 m ever formed.
6. **Whether the Ararat region freezes also depends on the snow albedo.** At
   0.65 eastern Anatolia is under year-round snow for five to six centuries in
   both modes. At 0.55 it is never under year-round snow in Mode A (96 growing
   days against 180 today) and for 82 years in Mode B. At 0.45 it keeps 105 /
   89 growing days.
7. **A stratified ocean removes most of the difference between the modes.**
   With a 100 m mixed layer the surface cools to 17 °C within a century, Mode B
   glaciates in year 5, and both modes build 270–340 m.
8. **Low latitudes at low elevation keep a growing season throughout** (see
   "Growing season" below).

### Sensitivity to snow albedo

Every entry is Mode A / Mode B. Each row is recalibrated to today's climate.

| Snow albedo | Ice yr 500 (m) | Ice yr 700 (m) | Ice yr 1,000 (m) | Anatolia: years of year-round snow | Anatolia: growing days, yr 351–450 |
|---|---|---|---|---|---|
| 0.65 (default) | 325 / 204 | 356 / 285 | 349 / 373 | 598 / 512 | 0 / 0 |
| 0.55 | 236 / 135 | 157 / 121 | 0 / 22 | 0 / 82 | 96 / 34 |
| 0.45 | 67 / 28 | 0 / 0 | 0 / 0 | 0 / 0 | 105 / 89 |

0.65 is a planetary albedo typical of an ice sheet; 0.45–0.55 is closer to
seasonal snow over ordinary land seen through cloud. The model uses one value
for both, which is its largest single uncertainty. The closest match to Oard's
whole timeline (build to year 500, gone a few centuries later) is near 0.55,
where the ice volume is 70 % (Mode A) or 40 % (Mode B) of his.

## Reproducing Oard

*Model numbers in this section are for the original brief; see `results/report_default.txt` for the default run.*

`oard.py` transcribes Tables A1.1–A1.3 of Oard's *An Ice Age Caused by the
Genesis Flood* (1990), Appendix 1, and recomputes Table A1.4. His calculation
is a static budget: the ocean must lose `Q = 3.0e25 cal` to cool from 30 to
10 °C, and that heat leaves through the top of the atmosphere poleward of 40°N
and 60°S:

```
T = Q / ( |F_RE| - (F_A + F_O) )
F_RE      = sum over latitude bands of (absorbed solar - outgoing infrared) x area
F_A + F_O = heat imported from lower latitudes by atmosphere and ocean
```

Years to glacial maximum, published / recomputed:

| Heat transport | −10 % sunlight | −25 % | −50 % | −75 % |
|---|---|---|---|---|
| zero | 297 / 297 | 256 / 256 | 207 / 207 | 174 / 174 |
| best | 746 / 749 | **492 / 489** | 309 / 310 | 227 / 227 |
| present | 811 / 814 | 566 / 562 | 370 / 371 | 278 / 277 |
| maximum | 1765 / 1780 | 909 / 899 | 492 / 493 | 341 / 339 |

All 16 entries reproduce within 1.1 %. In this model's units his best case is
a 124 W m⁻² radiative deficit over those bands, 59 W m⁻² imported, and the
ocean losing 22.5 W m⁻².

His published results beside the default run:

| | Oard | Mode A | Mode B |
|---|---|---|---|
| Ocean temperature at year 500 | 10 °C | 15.6 °C | 15.4 °C |
| Ocean heat loss, years 1–500 (W m⁻² of ocean) | 22.5 | 13.7 | 14.0 |
| Snowfall on his ice-sheet area (m ice yr⁻¹) | 1.63 | 1.56 | 1.30 |
| Mean ice depth on that area at year 500 | 813 m | 780 m | 490 m |
| Ice volume at year 500, share of published | 100 % | 96 % | 60 % |
| Ice left at year 700, share of year 500 | 0 % | 110 % | 140 % |

What reproduces and what does not:

- **His timing table: yes, exactly.** It is arithmetic on his tabulated fluxes.
  The fluxes themselves are assumptions (a 25 % cut in sunlight, infrared
  raised 20 % poleward of 60°), not outputs.
- **His ice volume: yes in Mode A, 60 % in Mode B.** "His ice-sheet area" is
  land north of 40°N plus Antarctica, taken here as 48 and 14 million km²; his
  Appendix 2 was not available, so those two areas are this project's estimate.
- **His ocean end state: no.** The model's ocean settles near 15.5 °C, its
  equilibrium under these conditions, and never reaches 10 °C.
- **His deglaciation by year 700: not at the default snow albedo**, partly at
  0.55 (see above).

## Growing season

*Model numbers in this section are for the original brief; see `results/report_default.txt` for the default run.*

`transect.py` runs one small land energy balance per site on a latitude ×
elevation grid, driven by the ocean history of the main run. Elevation (height
above the sea of the time) stops at the Ararat-area mean (1,700 m by default,
`--ararat-elevation`): higher ground is colder still. A growing-season day is a day with mean temperature above 5 °C.

Days per year, default run:

| Latitude | Today: 0 / 850 / 1,700 m | Mode A, yr 351–450 | Mode B, yr 26–75 | Mode B, yr 351–450 |
|---|---|---|---|---|
| 0° | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 365 | 365 / 365 / 332 |
| 10° | 365 / 365 / 365 | 365 / 365 / 320 | 365 / 365 / 365 | 365 / 365 / 265 |
| 20° | 365 / 365 / 365 | 365 / 365 / 240 | 365 / 365 / 320 | 365 / 358 / 56 |
| 30° | 365 / 325 / 250 | 365 / 235 / 0 | 365 / 365 / 280 | 313 / 0 / 0 |
| 40° | 270 / 180 / 125 | 130 / 0 / 0 | 365 / 365 / 365 | 40 / 0 / 0 |
| 50° | 150 / 95 / 0 | 0 / 0 / 0 | 365 / 365 / 365 | 0 / 0 / 0 |
| 60° | 90 / 0 / 0 | 0 / 0 / 0 | 365 / 365 / 329 | 0 / 0 / 0 |
| 70° | 0 / 0 / 0 | 0 / 0 / 0 | 348 / 256 / 144 | 0 / 0 / 0 |

Highest latitude with at least 90 growing days in years 351–450 (range for the
land–sea ventilation at 0.7× to 1.4× its fitted value):

| Elevation | Mode A | Mode B |
|---|---|---|
| sea level | 45° (30–45°) | 35° (30–40°) |
| 850 m | 30° (20–35°) | 25° (20–30°) |
| 1,700 m | 20° (10–25°) | 15° (10–20°) |

- Lowlands equatorward of about 20° keep a year-round season in both modes,
  though 8–9 °C cooler than today (equatorial lowlands 18 °C in Mode A, 17 °C
  in Mode B, against 26 °C). At 30° the lowland season is 365 days in Mode A
  and 313 in Mode B.
- Mode A is the same for all 500 years of dimming, because its land never
  feels the ocean.
- Mode B has a growing season almost everywhere for the first century, then
  ends up slightly worse than Mode A once the ocean has cooled below today's.
- A lower snow albedo moves the sea-level limit to 50° / 45–50° and leaves the
  1,700 m limit at 20–30° / 15–25°.

Site equation:

```
C dT/dt = S(lat,t) (1 - albedo) (1 - d(t)) - eps(q) sigma T^4
          + k (T_marine,seen - Gamma z - T) + (L_v + L_f [snow]) P_seen + R(lat,z) - Q_melt
```

- `S` is daily-mean insolation from orbital geometry.
- `k = 7.0 W m⁻² K⁻¹` is one number, fitted so the control run reproduces
  today's seasonal temperature range over land at 30–60°N. The seasons are a
  measured response of land to changing sunlight, which is the response the
  dimming question needs.
- `R` is a constant per site that holds all unresolved present-day heat
  transport; it is solved so each site has today's annual-mean temperature
  (sea-level zonal mean minus 6.5 K km⁻¹).
- Mode A sites see today's local marine air and latent heating; Mode B sites
  see the actual sea.
- Where `R` is negative the site exports heat (the tropics). It cannot export
  more than it is supplied, so a loss of latent heating below today's first
  reduces that export and only the remainder cools the site. Without this,
  tropical land came out about 15 °C colder than the sea beside it.
- The model has one ocean box, so local sea temperature needs a closure: the
  ocean starts uniform and regains today's latitudinal gradient in proportion
  to how far its mean has cooled back toward today's. Mode B's first two
  centuries depend on this; later years do not.

Limits: sites are zonal means with no geography; today's climate by latitude
is entered as round numbers; the Southern Hemisphere is assumed symmetric; the
control already under-predicts the season on high ground poleward of ~50°. The
40°N / 1,700 m site (3 °C today) is colder than the Anatolia box in the main
model (8 °C today), because the real plateau is warmer than a zonal-mean lapse
rate gives.

## Sea level and growable land

*Model numbers in this section are for the original brief; see `results/report_default.txt` for the default run.*

The energy model gives the ocean today's area and depth from year 0, with no
ice anywhere. That puts the water at today's level at year 0, which
double-counts the 65 m of sea level now locked in Greenland and Antarctica.
Keeping the water budget instead, the sea starts 65 m above today's shoreline
and falls as ice builds (`sea_level_vs_today` in the output):

| Sea level vs. today (m), year | 1 | 100 | 200 | 500 | 700 | 1,000 |
|---|---|---|---|---|---|---|
| Mode A | +65 | +29 | +4 | −55 | −66 | −64 |
| Mode B | +65 | +65 | +52 | −10 | −40 | −73 |

To end at today's level the run must keep exactly today's ice (65 m of sea
level). At snow albedo 0.65 it overshoots to about −65 to −75 m and stays
there; at 0.55 the ice melts away and the sea returns toward +65 m.

`landarea.py` combines the growing-season grid with real hypsometry (GMT
10-arc-minute relief). Land at or below 1,700 m with at least 90 growing days,
in million km² (today: 101 of 129):

| | Sea level | Sea held at today's | Sea from the ice budget | Change | Coastline | Height above sea |
|---|---|---|---|---|---|---|
| Mode A, yr 1–25 | +59 m | 71.1 | 64.4 | −6.8 | −7.5 | +0.7 |
| Mode A, yr 351–450 | −37 m | 71.6 | 76.1 | +4.5 | +5.1 | −0.7 |
| Mode A, yr 601–700 | −66 m | 77.9 | 85.6 | +7.7 | +9.4 | −1.7 |
| Mode B, yr 26–75 | +65 m | 121.7 | 108.5 | −13.1 | −13.1 | 0.0 |
| Mode B, yr 351–450 | +9 m | 67.8 | 66.4 | −1.4 | −1.5 | +0.2 |
| Mode B, yr 601–700 | −34 m | 70.1 | 73.1 | +3.1 | +3.9 | −0.8 |

- Sea level moves the farmable area by about ±10 %, almost all of it through
  the coastline: 15 million km² of today's land lies below +65 m, and a 120 m
  fall would expose 20 million km² of shelf.
- The temperature effect of sitting lower or higher above the sea is under
  2 million km² (65 m is 0.4 °C at 6.5 K km⁻¹).
- The land lost early and gained late is the warmest land there is: low and
  coastal.
- The bigger number is the climate itself: farmable land falls from 101 to
  about 66–76 million km² in the late dimming era in both modes.

The flood fill is a plain "bathtub" (no check that low ground connects to the
ocean), ice-sheet surfaces count as ground, land poleward of 70° is not
counted, and the energy budget still uses today's ocean area.

### Map animation

[![Growing days on real terrain, Mode B (click for the full video)](growing_days_mode_B.webp)](growing_days_mode_B.webm)

*Mode B. Click it for the full video (lossless WebM).*

`python animate.py --mode B` (or `--mode A`) writes `growing_days_mode_B.webm`:
growing days drawn on real terrain, one frame per two model years. Sea level is
used twice in every frame: ground below the sea of the time is drawn as sea
(today's land in a darker blue, with today's coastline kept as a line), and
each land cell takes the transect's value for its latitude and its height
above that sea. `--original-brief`, `--land-only`, `--decay` and
`--snow-albedo` select other scenarios. The climate model has no
geography, so two places at the same latitude and height always match; the
map shows sea level, snow line and latitude bands, not regional climate. The
file is the relief grid's native 2160 × 1080 cells in a 2400 × 1350 frame,
encoded as lossless VP9 in RGB. (Lossless RGB H.264 was used at first; Chrome
decodes it with badly wrong colours, while lossless VP9 and AV1 decode exactly.)
A lossless animated WebP (`growing_days_mode_B.webp`, about 2 MB) is written
beside it. It has the same frames, pixel for pixel, and the same timing.
`--no-webp` skips it.

**With Oard's 25 % held** (`python animate.py --profile constant --out
growing_days_mode_B_held25.webm`):

[![Growing days on real terrain, Mode B, 25 % held (click for the full video)](growing_days_mode_B_held25.webp)](growing_days_mode_B_held25.webm)

Land with at least 90 growing days falls from 108 million km² in year 1 to 52
by year 100 and 4 by year 200, and is gone from year 213. The ocean freezes
over (−1.8 °C) in year 237 and never recovers; sea level settles at +39 m.
`--profile core` uses the GISP2 sulfate instead (non-sea-salt, large loads
damped).

### Named places

`--site NAME,LAT,ELEV` (repeatable; default `Babylon,32.5,32`) reports when a
place is above the sea and has at least 90 growing days. Babylon, taken as
32.5°N and 32 m above today's sea level:

| Snow albedo | Mode | Above the sea (years) | Growing season | Both |
|---|---|---|---|---|
| 0.65 | A | 89–1,000 | always | from year 89 |
| 0.65 | B | 289–1,000 | always | from year 289 |
| 0.55 | A | 132–796 | always | years 132–796 |
| 0.55 | B | 376–799 | always | years 376–799 |
| 0.45 | A / B | never | always | never |

- The site always has a growing season; the sea decides. It is dry only while
  the ice holds at least 33 m of sea level (65 − 32).
- When it first emerges the model has it at about 12 °C annual mean, 20 °C in
  the warmest days and 4 °C in the coldest, with ~315 growing days. The control
  run gives 19 / 29 / 8 °C today at that latitude; the real site is hotter than
  that zonal mean.
- ±5 m in the site's elevation moves the date by about 15–25 years.
- Starting the ocean at 24 °C instead of 30 °C gives year 124 (Mode A) and
  year 175 (Mode B) at snow albedo 0.65.
- These rows are for the original brief; the default run's dates are in the
  default results section above.
- "Farmable" here means dry land and enough warm days. Soil, salt left by the
  sea and river flow are outside the model.
- **Interpolation error (found 2026-11-22, not yet fixed in the code):** a
  place's climate is interpolated between transect latitudes 5° apart. In Mode
  B the 30° and 35° sites end up in different states: 30° stays free of snow
  and 35° is buried under year-round snow. Babylon at 32.5° then gets their
  average, which neither state produces. For the default run at year 269 the
  report gives 130 growing days and a 10 °C warmest stretch; a transect run at
  32.5°N itself gives about 95 days and 13 °C. The dates do not move, because
  sea level sets them. The temperatures and growing days here and in the
  report should be read with this in mind. The fix is to run the transect at
  each place's own latitude.

## Sultan & Gollmer (2023)

Sultan and Gollmer ran NASA's ModelE2.1.2 coupled model under Oard-style
conditions for 360 years: ocean at 24 °C, aerosol optical depth 2.0, earlier
ice sheets lowered to a third of their height. Only the abstract, methods
summary and figure captions could be read for this project; the paper's
numbers (temperatures, snow depth, forcing) were not available. So the
comparison is qualitative, and the mapping from optical depth 2.0 to a
fraction of sunlight is this project's assumption (25 %, Oard's own figure).

The model under those conditions, Mode B:

| | Dimming worldwide | Dimming over land only |
|---|---|---|
| Ocean, year 1 → 360 | 24 °C → frozen over in year 206 | 24 → 16 °C |
| High-latitude continent | perennial ice from year 3; 70 m by year 360 | perennial ice from year 7; 191 m |
| Year-round snow at sea level | at every latitude | poleward of 40°N |
| Snow line at 0° / 30°N (control today: 4,500 / 3,500 m) | sea level | 2,500 / 1,000 m |
| Sea at 70°N, year 360 | frozen | about −0.4 °C (implied) |

Against what their abstract reports:

| Their finding | This model |
|---|---|
| Glaciation in the Himalayas and Andes | agrees: with land-only dimming snow lines fall 2,000–2,500 m |
| Laurentide and Cordilleran outlines visible | consistent: year-round snow poleward of 40°N, perennial ice on the continent within a decade |
| Siberia and part of the North American corridor ice-free | cannot be tested: the model has no longitude, and puts snow at all longitudes |
| Greenland and northern Canada mostly ice-free (an artefact, they say) | differs: snow-covered here |
| Arctic Ocean fully ice-covered | cannot be tested directly (no sea ice); the implied 70°N sea temperature reaches about −0.4 °C |

With a constant worldwide layer, this model's ocean freezes over in year 206
and the snow line reaches sea level at the equator. Their run evidently did not do that, so
either their aerosol removes much less than 25 % of sunlight or a circulation
model holds the tropics open in a way three boxes cannot. `--tau` in this
project uses the direct-beam law `1 − exp(−τ)`, which would make τ = 2.0 an
86 % loss; a scattering aerosol layer removes far less than that.

## Weather model check (PlaSim)

The box model has no geography, weather or seasons beyond a fitted cycle. To
see what the same start does with them, the Planet Simulator (PlaSim,
Universität Hamburg) was run from this project's year 0. The build, run scripts
and data are in `~/flood_gcm` (see its README).

**Setup:**

- **Grid:** T21 (64 × 32 points, about 5.6°), 10 levels in the air.
- **Ocean:**
  - starts at a uniform 30 °C;
  - one 3,700 m mixed layer with no currents;
  - sea ice that freezes and melts.
- **Existing ice sheets:** lowered to a third of their height.
- **Aerosol:** sunlight cut 25 % at year 0, fading on a 200-year e-folding time,
  the same as the box model's default (`runs/flood_b1`).
  - A second run holds the cut at 25 % every year, Oard's level
    (`runs/flood_held25`, stopped at year 325). Its Greenland results are under
    "Greenland and the ice cores" below.
  - A third takes the cut from the GISP2 sulfate
    (`runs/flood_core_nss_crowley`, 700 years; see `aerosols.md`).
- **Length:** 534 years were run, then the run was stopped. It can be resumed
  with `python analysis/run_years.py runs/flood_b1 --years 1000`.
- **Output:** daily maps of snowfall, rain, temperature, snow depth, sea ice and
  winds, one file per year.

[![The Arctic in PlaSim, every 10th year from 0 to 534 (6 fps preview; click for the full video)](../flood_gcm/runs/flood_b1/arctic_climate_v2_6fps.webp)](../flood_gcm/runs/flood_b1/arctic_climate_v2.webm)

*The Arctic in PlaSim, every 10th year, as a 6 fps preview. Click it for the
full 24 fps video.*

### Ice

Share of each region's land cells keeping snow all year (deepest cell, metres
of water, in brackets):

| Year | Arctic Ocean sea ice | Laurentide | Cordillera | Scandinavia | Siberia | Andes | Greenland | Tibet / Himalaya | Antarctica |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 7 % | 0 | 0 | 0 | 0 | 0 | 0 | 70 % (64 m) | 0 |
| 200 | 100 % | 0 | 0 | 0 | 0 | 0 | 24 % (5.6 m) | 90 % (209 m) | 0 |
| 300 | 100 % | 0 | 0 | 0 | 0 | 0 | 12 % (4.4 m) | 90 % (332 m) | 0 |
| 360 | 100 % | 0 | 0 | 0 | 0 | 0 | 8 % (0.1 m) | 90 % (400 m) | 1 % (0.1 m) |
| 500 | 100 % | 0 | 0 | 0 | 0 | 0 | 0 | 60 % (535 m) | 1 % |

- **Ocean:** cools from 29.9 °C to about 6 °C by year 450, colder than Oard's
  10 °C, and the Arctic Ocean freezes over by year 200.
- **Land:** no ice sheet forms on North America, Europe or Siberia. Greenland
  has patches on lower ground around year 200 that are gone by year 500.
  Antarctica holds almost nothing.
- **Sea level:** snow on land holds only 1.1 m by year 534, so the sea stays
  about 64 m above today's.

### Why the box model builds ice and PlaSim does not

1. **Summer thaw.** The box model's snow reflects 65 % of sunlight all year.
   In PlaSim a thin snow cover melts in summer, the ground's reflectivity
   drops to about 15 %, and the next winter starts from bare ground.
2. **Seasons.** PlaSim's high-latitude land swings about 70 °C between winter and summer.
   Summer days above freezing remove a winter's snow.
3. **Moisture.** Once the Arctic Ocean freezes it stops supplying snow to the
   lands around it.
4. **Height.** The old ice sheets were lowered to a third, and the coarse grid
   flattens mountains. Only Tibet stays high enough to keep its snow.

### Greenland and the ice cores

PlaSim's Greenland summit averages about −35 °C over a year: about −65 °C in
winter, with summers reaching +1 to +7 °C. Today's Summit Camp is −28.5 °C over
the year, −39 °C in January and −12 °C in July. Warm summers remove the snow
in most years, so PlaSim builds no core. The summit keeps snow through the
whole year in 74 of the 534 years, in spells between years 117 and 291 (the
longest is years 139–159). The most it holds is about 1 m of ice, in year 124,
and each spell ends with a summer that removes it all.
`python analysis/greenland_summit.py runs/flood_b1` (in `~/flood_gcm`) lists the
summit year by year.

**With Oard's 25 % held** (`runs/flood_held25`), the summit's snow survives
every summer from year 83 on, but the ice soon stops growing:

[![PlaSim's Greenland summit: ice from snow that survived the summer, and snowfall, with Oard's 25 % held and with the fading default](plasim_summit_ice.png)](plasim_summit_ice.png)

- **Fast at first.** The summit gains 0.40 m of ice a year in years 83–103 and
  0.19 m a year in years 103–123. That is about a ninth of the 3.49 m a year
  the ice-core assumption needs.
- **Then the snow stops.** Snowfall peaks near 600 mm of water a year around
  year 85 and falls to 80 mm by year 120. By year 161 the sea north of 40° N is
  frozen over, and after that the summit gets under 4 mm a year.
- **Result:** 13.4 m of ice by year 161 and 14.1 m at year 325. All 25
  Greenland cells keep snow from about year 110; the deepest holds 21 m of ice.
- **The planet keeps cooling.** The world mean falls through 0 °C at year 136
  and reaches −72 °C at year 325, still falling about 1 °C a year. The run was
  stopped there, far outside anything PlaSim was built for.

**With the aerosol from the ice core** (`runs/flood_core_nss_crowley`;
non-sea-salt sulfate, large loads damped; mean cut 9 %), the summit builds
ice later and then loses it:

- **Years 1–262:** the cut averages about 10 %, and the snow melts in all but
  29 summers.
- **Years 263–449:** the cut averages 15 % until year 394, the end of the
  core's glacial ice, and 12.5 % over the whole stretch. The northern sea freezes over (99 % by year 320), and the summit
  keeps its snow every summer. Snowfall falls to 11–40 mm a year, and the ice
  grows only to 6.4 m (year 449).
- **Years 450–700:** the cut settles at about 5 % (Holocene ice). The global mean holds near
  −5.6 °C with the northern sea still 96–98 % frozen, but the summit's summers
  reach about +3 °C. It loses all its ice by year 499 and holds at most 0.4 m
  afterwards.

Year-by-year numbers for both runs are in [`aerosols.md`](aerosols.md),
sections 9 and 10. The figure above comes from `python
analysis/greenland_summit.py runs/flood_held25 runs/flood_b1
runs/flood_core_nss_crowley --plot plasim_summit_ice.png` (in `~/flood_gcm`).

**The two models side by side** (`python compare_summit.py`):

[![Greenland's summit in the box model (Modes A and B) and PlaSim under Oard's 25 % held, the fading 25 %, and the ice-core aerosol, against the ice-core assumption](summit_comparison.png)](summit_comparison.png)

Where PlaSim has any ice at the summit, the box model has 3 to 70 times as
much. The most in any run is 203 m at year 700 (box Mode A, ice-core aerosol),
8 % of the 2,443 m the young-earth reading of the core needs.

In year 180 the summit had 21 snowfalls (6 of at least 5 mm), 167 mm of water
in all, mostly June to October, plus about 50 mm of rain.

The box model gives the opposite result: at the summit its snow never melts.
`python greenland_summit.py` runs the default settings at the summit's
latitude (72.6 N) on three kinds of ground. In Mode B:

| Ground height | Snow survives every summer from year | Ice at year 100 | Ice at year 300 | Ice at year 500 | Ice at year 1,000 |
|---|---|---|---|---|---|
| Sea level | 58 | 13 m | 50 m | 84 m | 196 m |
| 981 m (the summit's ground in PlaSim, ice sheet lowered) | 39 | 23 m | 61 m | 94 m | 207 m |
| 3,216 m (today's ice surface) | 9 | 54 m | 91 m | 125 m | 237 m |

Ice is in metres of ice, as left at the end of each summer.

- **Why the snow stays:** at 981 m the warmest 5 days of the year reach only
  −15 °C in years 200–400 and −9 °C by year 1,000. The model's present-day
  control gives −5 °C at that height. The site takes its summer air from a
  cold, partly frozen sea and keeps its snow as reflective in summer as in
  winter. PlaSim's summit is colder over the year (−35 °C, against −21 to
  −27 °C here), but weather systems bring warmer air north and its summers
  reach +1 to +7 °C.
- **Rate:** about 0.2 m of ice a year (0.19 m in years 100–300, 0.24 m in
  years 700–1,000), close to the snowfall at Summit today. Snow arrives at the
  same rate at every height; height only sets when it starts to stay.
- **Mode A** keeps snow from year 1: 145 m by year 500 and 276 m by year 1,000
  at 981 m.
- **Against the cores:** 207 m by year 1,000, against about 3,000 m of ice at
  GISP2 and GRIP. Carried on at 0.24 m a year to about 4,350 years after the
  Flood, it would reach roughly 1,000 m. That is an extrapolation; the run
  stops at year 1,000. The pile never flows outward, so these are the most ice
  the site could hold. With one seasonal cycle a year, the model says nothing
  about how many layers would form.
- **Limits:** the model's record of today's climate ends at 70 N, so 72.6 N
  uses 70 N's present-day temperatures with 72.6 N's sunlight. The model has no
  geography, so any land at that latitude and height gives the same answer.

For comparison:

- **Alley (1988, *J. Glaciology* 34) and Alley & Koci (1988, *Annals of
  Glaciology* 10):** at Site A, about 15 storm layers a year sit inside one
  yearly cycle of coarse autumn firn. That yearly reading was checked against
  the Laki eruption of 1783 and fallout from nuclear tests.
- **Hebert's young-earth ice models** (*CRSQ* 2021, 57:175; 2022, 58:262;
  2023, 59:241):
  - Snowfall follows Vardiman's curve, which falls off exponentially, tuned
    by trial.
  - Each model year leaves one layer.
  - A dome reaches 3,277 m and a ridge 2,480 m, about 500 m short of GISP2.
  - None is compared with the counted layers of GISP2 or GRIP.
- **What his timescale needs:** GISP2 has about 11,600 counted years to
  1,678 m and about 110,000 to 2,800 m. In his timescale that is about 3 layers
  per model year in the upper core and 400–550 per year in the deep core. His
  models would make the deep layers metres thick where about 1 cm is observed.

**Storms against layers** (`python summit_storms.py`). If each counted layer
in the bottom 80 % of GISP2 were one storm, not one year, the summit would need
every layer in its 3.49 m slice of the core each model year:

[![Snow storms a year at PlaSim's Greenland summit against one storm per GISP2 layer](summit_storms.png)](summit_storms.png)

- **What the core needs:** 108,279 counted layers between 611 m and 2,808 m,
  155 a year on average. That ranges from about 19 a year at year 700 (layers
  18 cm thick) to 400–800 near year 70 (under 1 cm). The folded basal ice
  below 2,808 m (years 0–70) has no count.
- **What PlaSim gives:** a storm here is a spell of snow days (each ≥ 1 mm of
  water) adding up to ≥ 5 mm of water. The summit gets 5.5–7.3 a year on
  average and at most 31–33 in any year. Today's run gives 11 a year on the
  real ice sheet.
- **Share of the layers:**

  | Run | Storms, years 71 to the end | Snow days (every snow day a layer) |
  |---|---|---|
  | Oard: 25 % held (325 years) | 1.2 % | 9.1 % |
  | Fading 25 % (534 years) | 3.1 % | 25.4 % |
  | Ice-core sulfate, damped (700 years) | 4.2 % | 33.2 % |

- **Where it comes closest:** only after about year 450, where the layers are
  thick, does counting every snow day reach the layer count. In the deep core,
  where the young-earth reading needs hundreds a year, PlaSim gives tens at
  most, and nothing once the held run's world freezes.
- **Limit:** the summit is one 5.6° grid cell, which smooths out single
  storms. The T42 run (`~/flood_gcm/runs/t42_held25`, 2.8°) will show whether
  a finer grid changes the count.

### Against Sultan & Gollmer (2023)

| Their finding (abstract) | PlaSim |
|---|---|
| Glaciers in the Himalaya and Andes | Himalaya yes (70–90 % of high Tibetan cells from year 100); Andes no, too narrow for this grid |
| Laurentide and Cordilleran outlines | no year-round snow in either region in 534 years |
| Siberia ice-free | same |
| Greenland and northern Canada mostly ice-free, which they call an artefact | same, for a physical reason here: low ground and summer thaw |
| Arctic Ocean fully ice-covered | same, from year 200 |

Their run differs in several ways:

- **Ocean:** 24 °C with full ocean circulation.
- **Aerosol:** optical depth 2.0, applied in a way their abstract does not give.
- **Grid:** finer than PlaSim's.
- **Length:** 360 years.

Which of these accounts for their North American ice cannot be told from the
abstract.

### Mesopotamia and the Tower of Babel

`python analysis/mesopotamia.py` in `~/flood_gcm` produces the tables below.

**How the PlaSim numbers were made:**

- **Grid cell:** the one holding Babylon (30.5°N 45°E, model ground 263 m),
  moved to Babylon's 32 m with a 6.5 K km⁻¹ lapse rate.
- **Bias correction:** the model's error there was measured with a present-day
  run (`runs/control_present`, years 2–6) against an approximate Baghdad
  climate curve, and removed day by day. PlaSim is 2–5 °C too cold there from
  December to June and 1–3 °C too hot from August to October.
- **Box-model numbers:** from the transect run at 32.5°N itself. The usual
  report interpolates between 30° and 35°; see "Named places" below.

| Years | Growing days, box / PlaSim | Warmest / coldest 5 days, box (°C) | Warmest / coldest 5 days, PlaSim (°C) | Degree-days above 5 °C, box / PlaSim | PlaSim days below 0 °C |
|---|---|---|---|---|---|
| 1–50 | 365 / 362 | 28 / 11 | 30 / 7 | 5,352 / 5,205 | 0 |
| 51–100 | 337 / 313 | 23 / 5 | 25 / −1 | 3,392 / 3,316 | 11 |
| 101–200 | 220 / 246 | 19 / −1 | 25 / −7 | 1,966 / 2,846 | 59 |
| 201–300 | 101 / 211 | 14 / −6 | 25 / −9 | 571 / 2,443 | 112 |
| 301–400 | 113 / 215 | 15 / −6 | 27 / −9 | 825 / 2,802 | 108 |
| 401–500 | 182 / 238 | 18 / −3 | 30 / −7 | 1,808 / 3,431 | 73 |
| 501–534 | 220 / 257 | 18 / −1 | 31 / −5 | 2,330 / 3,862 | 45 |

What the comparison shows:

- **Babylon's climate gets better with weather, not worse.** In the coldest
  centuries PlaSim gives about twice the box model's growing days and three
  to four times its degree-days. Its worst single year still had 192 growing days.
- **The season changes character.** PlaSim has hot summers and hard winters,
  with about 110 frost days a year in years 200–400. The box model ties
  Babylon to air off a cold sea, so its summers are cool.
- **Rain can't be judged.** PlaSim gives 5–15 mm a year here after year 200,
  but it is far too dry here even today, and over the Tigris and Euphrates
  headwaters. It cannot say whether the rivers ran.

**Sea level is what decides.** Babylon at the proposed dates of Babel:

| Years after the Flood | Reading | Box model: sea vs today / Babylon | PlaSim: sea vs today / Babylon |
|---|---|---|---|
| 101 | Peleg born, Hebrew text (Genesis 10:25, 11:10–16) | +55 m / 23 m under water | +65 m / 33 m under water |
| 106 | Ussher (2242 BC) | +54 m / 22 m under water | +65 m / 33 m under water |
| 130 | Hodge, upper end | +50 m / 18 m under water | +65 m / 33 m under water |
| 340 | Peleg dies, Hebrew text (Seder Olam) | +24 m / 8 m above the sea | +64 m / 32 m under water |
| 531 | Peleg born, Greek (Septuagint) ages | +1 m / 31 m above the sea | +64 m / 32 m under water |

**Under these assumptions Babylon cannot be the site of the Tower of Babel at
the usual dates of about 100–130 years after the Flood.** The "plain in the
land of Shinar" (Genesis 11:2) has to be dry, and at those dates Babylon is
under 18–33 m of sea in both models. Only the late readings put it on dry land,
and only in the box model, which builds far more ice than the weather model.

The result depends on:

- **The starting sea level.** The sea starts 65 m above today's because no ice
  is on land at year 0. It would start lower if ice was already on land, or if
  the ocean basins kept sinking after the Flood. Neither is modelled here.
- **The ground height.** Babylon is taken at today's 32 m. Much of the southern
  plain is river mud laid down since, so its height then is unknown.
- **The location of Babel.** It is assumed to be at Babylon.

### Ararat region

For eastern Anatolia, the two PlaSim cells nearest Ararat, lowered to the
Ararat-area mean of 1,700 m, keep 125–175 growing days a year in years
100–534 and never keep snow all year. These cells have only the lapse-rate
adjustment, no bias correction. The box model's Mode B has the region under
year-round snow from year 96 onward.

## What it does not show

This is a box energy-balance model, not a climate model. It has no ice-sheet
flow, no elevation or cloud feedback, no geography, no ocean circulation and
no orbital forcing. The sharp 0 °C snow/rain threshold makes the ice state
sticky. Sensitivity to the snow albedo is shown above; the degree-day factor
and the fixed air-mass exchange were not varied. Read the numbers as
bookkeeping under stated assumptions: which terms the hypothesis must account
for, and how big they are.

PlaSim adds geography, weather and seasons, but it is still a coarse model:

- **Grid:** about 5.6°, so narrow mountain ranges such as the Andes are
  flattened.
- **Ocean:** one mixed layer with no currents.
- **Ice:** no ice-sheet flow and no rise of the ground as ice builds.
- **Rain:** too dry over Mesopotamia and its river headwaters even today.
- **Coastline:** today's, kept fixed while sea level changes.
- **Length:** only 534 of the planned 1,000 years were run.

Mode A is the idealisation requested for this project (cold continent, warm
ocean moisture, no heat feedback). It is not Oard's calculation; `oard.py` is.
Oard's own budget does send the ocean's heat out through the high-latitude
atmosphere (his 20 % infrared increase), so the "ignores latent heat" framing
of Mode A is stricter than what he published.

## Equations

Temperatures in K, fluxes in W m⁻², water fluxes in kg m⁻² s⁻¹. Subscripts:
`s` ocean surface layer, `d` deep ocean, `ma` marine air, `L` continent,
`R` regional box. `A_o = 3.61e14`, `A_L = 1.49e14`, `A_E = 5.10e14` m².

**Moist thermodynamics** (Magnus-form integrals of Clausius-Clapeyron; Bolton
1980 over water, Alduchov & Eskridge 1996 over ice)

```
e_s(T) = 611.2 exp(17.67 Tc / (Tc + 243.5))      Tc >= 0 °C
e_s(T) = 611.2 exp(22.46 Tc / (Tc + 272.62))     Tc <  0 °C
q      = 0.622 e / (p - 0.378 e)
T_ma   = T_s - 1 K,   q_ma = 0.8 q_s(T_ma),   q_L = 0.8 q_s(T_L)
```

**Surface fluxes (bulk aerodynamic)**

```
E  = rho_a C_E U (q_s(T_s) - q_ma)          LH = L_v E
SH = rho_a c_p C_H U (T_s - T_ma)           C_E = C_H = 1.2e-3,  U = 7 m/s
```

`E` is 1.0 m yr⁻¹ at 18 °C and 2.1 m yr⁻¹ at 30 °C. Most of it rains back onto
the ocean and returns its latent heat to the marine air, so the ocean *column*
budget below contains only what leaves the column. `E` caps the moisture
export.

**Transport.** One air-mass exchange `M` (kg s⁻¹) carries both moisture and heat:

```
P_L   = min( M max(q_ma - q_L, 0), E A_o ) / A_L       precipitation on the continent
snow  if T_L <= 0 °C, otherwise rain
F_sens = M c_p (T_ma - T_L) / A_L
F_lat  = P_L (L_v + L_f [snow])                         L_v = 2.5e6, L_f = 3.34e5 J/kg
```

**Radiation**

```
OLR   = eps(q) sigma T^4,    eps(q) = 0.61 - 0.07 ln(q / q_ref),  clipped to [0.35, 0.95]
SW    = S (1 - albedo) (1 - d(t))                        d = 1 - exp(-tau_volcanic)
```

`eps = 0.61` reproduces today's 239 W m⁻² at 288 K; the logarithmic term gives
a water-vapour feedback of about 1.8 W m⁻² K⁻¹. Over land the greenhouse
humidity is `0.7 q_L + 0.3 q_ma`. Insolation: ocean box 378.6 W m⁻² (constant),
continent `250 − 230 cos(2πt)`, Anatolia `305 − 165 cos(2πt)`. Land albedo
rises from 0.35 to 0.65 as snow reaches 0.05 m ice-equivalent. `d(t)` is the
peak dimming times a profile: `decay` (default, `exp(−t / 200 yr)`),
`sustained`, `periodic`, `constant`. By default it applies worldwide
(`--land-only` restricts it).

**Ocean** (column budget: top-of-atmosphere radiation minus export to land)

```
C_s dT_s/dt = SW_o - OLR_o - [M c_p (T_ma - T_L) + L_v P_L A_L] / A_o - gamma (T_s - T_d)
C_d dT_d/dt = gamma (T_s - T_d)
```

Well mixed (default): one 3,700 m layer, `gamma = 0`. Stratified: 100 m mixed
layer, `gamma = 0.7 W m⁻² K⁻¹`.

**Sea ice.** The surface cannot cool below −1.8 °C. Heat it would have lost
freezes water instead (`L_f` per kg), and a later surplus melts that ice before
the water warms. Ice cover `f` rises to 1 as the mean thickness reaches 1 m.
Under ice the surface has its own temperature `T_i`, from

```
S_o (1 - d)(1 - albedo_snow) - eps sigma T_i^4 - export + k_ice (T_freeze - T_i) / h = 0     (T_i <= -1.8 °C)
```

and the box's sunlight, infrared and the air above it (`T_ma`) are area-weighted
between open water and ice. Evaporation scales with `1 − f`, so a frozen ocean
feeds no snow. One ocean box cannot hold partial ice cover: there is none until
the *mean* reaches −1.8 °C, although real polar seas would freeze much earlier.

**Continent**

```
C_L dT_L/dt = SW_L - OLR_L + F_adv - Q_melt
Mode B:  F_adv = F_sens + F_lat                                  (actual marine air)
Mode A:  F_adv = same expressions with T_ma, q_ma frozen at present-day values
latent-heat switch:  F_lat taken from the actual precipitation (on) or from today's (off),
                     independently of F_sens and the greenhouse humidity
Q_melt = rho_w L_f DDF max(T_L - 0 °C, 0)    while ice is present   (DDF = 5 mm w.e./day/K)
dm_L/dt = P_L [snow] - Q_melt / L_f          ice thickness = m_L / 917
sea-level drop = m_L A_L / (rho_sw A_o)
```

Reported ice thickness is each year's late-summer minimum, so seasonal snow
does not count.

**Eastern Anatolia** has the same equations with two exchanges per unit area,
marine air (heat and moisture) and continental air from the north (heat only).
It has no area, so it does not feed back on the other boxes.

**Diagnostics**

```
Net planetary imbalance = [A_o (SW_o - OLR_o) + A_L (SW_L - OLR_L)] / A_E
Mode A ignored heat     = (F_sens + F_lat)_actual - F_adv,A
Energy residual         = d/dt[ocean heat + land heat - L_f m_L A_L] - imbalance     (zero in Mode B)
```

**Numerics.** Forward Euler, 73 steps per year (5 days); the melt term is
implicit because it is stiff. Halving the step changes ice thickness by < 3 %
(tested over 30 years).

## Calibration and control

Three coefficients are not free: they are solved so that the coupled model
reproduces today when run with an 18 °C ocean and no dimming.

| Target | Fixes | Value |
|---|---|---|
| high-latitude continents −5 °C annual mean | air exchange `M` | 3.06e11 kg s⁻¹ |
| 18 °C ocean in equilibrium | ocean-box albedo | 0.266 |
| eastern Anatolia 8 °C and 0.45 m yr⁻¹ | its two exchange coefficients | 3.6e-3, 1.8e-3 kg m⁻² s⁻¹ |

The control run then gives a continent ranging from −21 to +15 °C and Anatolia
from −5 to +23 °C over the year, with no perennial ice, and Modes A and B
agree (there is no extra heat to ignore). The tests check all of this.

## Sweep (original brief)

*The table and figure description below are for the original brief; the default
run's sweep is in the default results section and in `sweep_results.png`.*

`run_sweep` integrates 16 initial ocean temperatures (20–35 °C) × 11 dimming
levels (0–50 %) × 2 modes as one vectorised ensemble (~12 s).

Ice thickness at year 500 (m):

| Ocean T₀ | A: 0 % | A: 10 % | A: 25 % | A: 50 % | B: 0 % | B: 10 % | B: 25 % | B: 50 % |
|---|---|---|---|---|---|---|---|---|
| 20 °C | 0 | 173 | 265 | 263 | 0 | 217 | 265 | 259 |
| 25 °C | 26 | 198 | 293 | 291 | 0 | 110 | 250 | 293 |
| 30 °C | 51 | 225 | 325 | 322 | 0 | 48 | 204 | 295 |
| 35 °C | 78 | 254 | 359 | 356 | 0 | 12 | 166 | 270 |

In Mode A a warmer ocean always means more ice. In Mode B a warmer ocean means
*less* ice at a given dimming, because the heat arrives with the moisture.

The current `sweep_results.png` shows the default run's sweep:

![sweep](sweep_results.png)

## License

MIT. See [LICENSE](LICENSE).
