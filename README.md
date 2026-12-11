# ilorin-ves-resistivity

**Project 2 of a series that rebuilds geophysics methods one at a time in public.** An open 1D inversion of
**85 real Schlumberger vertical electrical soundings (VES)** from a groundwater survey in Ilorin, Nigeria
(basement complex), done with [pyGIMLi](https://www.pygimli.org/), a free Python library.
Project 1 covered magnetics on the NGSA Ilorin–Share airborne survey.

The inversion results are compared with the original authors' published interpretation and with other
published resistivity studies in Ilorin. They are reported as **agreement with published work**, not as new findings.

![Six soundings with smooth and layered fits](figures/fig01_sounding_fits.png)

## What is here

| Path | What it is |
|---|---|
| `ves_inversion.py` | Loads the data, merges repeated AB/2 readings, runs a smooth (many thin layers) inversion and layered 2–5 layer inversions, and picks the layer count by parsimony |
| `make_figures.py` | Summary tables, figs 01–06, and the equivalence analysis for one station |
| `METHODS.md` | Full method, numbers, literature check and caveats |
| `WRITEUP.md` | Plain-language writeup |
| `data/` | Raw VES data (CC BY-NC 3.0, see `data/README.md`) |
| `results/` | Layer models per station (`layer_models.csv`), interpreted summary, summary statistics, segment-overlap jumps, equivalence summary, full per-station results (`inversion_results.json`) |
| `figures/` | fig01 sounding fits · fig02 all 85 smooth models · fig03 comparison with published ranges · fig04 curve types · fig05 equivalence · fig06 misfit |

## Results in brief

* 3–5 layers per station: a thin top layer (median 0.9 m), a conductive layer (median 17 Ωm, 7.2 m thick), then a more resistive bottom layer.
* 98% of curves contain an H; the most common types are H, QH, KH and HA.
* Median relative RMS misfit 8.0%; 63 of 85 stations within 10%.
* The layer counts, curve-type mix and thickness ranges agree with the published Ilorin studies (see `METHODS.md`).
* Equivalence: at VES30, 200 refits were run on noisy copies of the data and 199 fit equally well. Thickness varied by about ±14%, but the conductance (thickness ÷ resistivity) by only about ±4%.

![Equivalence at VES30](figures/fig05_equivalence.png)

## Data credit

The data are not mine. They were collected and shared by:

> Raji, W.O. & Abdulkadir, K.A. (2020). Geo-resistivity data set for groundwater aquifer exploration in the basement
> complex terrain of Nigeria, West Africa. *Data in Brief* 31, 105975. https://doi.org/10.1016/j.dib.2020.105975
>
> Raji, W.O. (2021). Data for: Geo-Resistivity Data Set for Groundwater Aquifer Exploration in the Basement Complex
> Terrain of North-Central Nigeria. Mendeley Data, V1. https://doi.org/10.17632/mph6p2f2xn.1

Please cite them if you reuse the data.

## Licences

* **Code** (`*.py`): MIT, see `LICENSE`.
* **Data** (`data/vesdata.xlsx`, `data/vesdata.mat`): **CC BY-NC 3.0**, as set by the dataset authors: attribution required, **non-commercial use only**. The MIT licence does not apply to the data.
* Figures and derived results are built from the CC BY-NC 3.0 data; if you reuse them, credit Raji & Abdulkadir (2020) and respect the non-commercial terms.

## Reproduce

```bash
git clone https://github.com/Baheet18/ilorin-ves-resistivity.git
cd ilorin-ves-resistivity
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Python 3.11
.venv/bin/python ves_inversion.py     # ~8 min on 6 cores
.venv/bin/python make_figures.py      # ~30 s (includes the equivalence refits)
```
Paths are relative to the repository folder, so the scripts can be run from anywhere.

## Caveats

* The dataset does not give the MN spacing or measurement errors, so I assumed MN/2 = AB/2 ÷ 10 and 5% relative error plus 0.5 Ωm.
* The repeated readings at AB/2 = 6, 10, 40 and 80 m (where MN was changed) are merged with a geometric mean, not shift-corrected.
* The models are 1D, and there are no borehole logs, so the layer names (topsoil, weathered, fresher rock) are interpretive.
* AB/2 reaches only 100 m, so results are reliable to roughly 33 m. Most curves are still rising at the last spacing, so the resistivity of the bottom layer is generally not resolved.
* No station coordinates or maps are used or produced.

## Author

Baheet (BSc Applied Geophysics, University of Ilorin).
