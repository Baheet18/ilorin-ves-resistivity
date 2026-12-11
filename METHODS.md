# Project 2: open 1D inversion of 85 Ilorin VES soundings (pyGIMLi)

Series: rebuilding geophysics methods one at a time in public. Project 1 was magnetics on the
NGSA Ilorin–Share airborne survey. This one is electrical resistivity: vertical electrical
sounding (VES), a standard groundwater method in Nigeria's basement complex.

## Data (real, open, not mine)

| | |
|---|---|
| Dataset | Raji, W.O. (2021). *Data for: Geo-Resistivity Data Set for Groundwater Aquifer Exploration in the Basement Complex Terrain of North-Central Nigeria.* Mendeley Data, V1. doi:10.17632/mph6p2f2xn.1 |
| Licence | **CC BY-NC 3.0** (attribution, non-commercial). Fine for a portfolio. Credit every figure; no commercial reuse. |
| Paper | Raji, W.O. & Abdulkadir, K.A. (2020). Geo-resistivity data set for groundwater aquifer exploration in the basement complex terrain of Nigeria, West Africa. *Data in Brief* 31:105975. doi:10.1016/j.dib.2020.105975 (open access; PMC7358263) |
| Survey | 85 Schlumberger VES stations, ABEM SAS 3000, March 2018 (dry season), about 110 km² of Ilorin, approximately 8°28′–8°33′N, 4°27′–4°33′E. AB/2 = 1–100 m in 24 readings (20 unique spacings). |
| Files used | `data/vesdata.xlsx` (column 1 = AB/2, columns 2–86 = apparent resistivity, Ωm). `vesdata.mat` is identical. Station coordinates (`raji2020_coordinates.xlsx`) are **not used**. No maps are made. |

Things the dataset does not give: MN spacing, measurement errors, or the authors' per-station layer models
(the paper shows only two contour maps: weathered-aquifer thickness and depth to borehole bottom).

## Processing (`ves_inversion.py`, then `make_figures.py`)

1. **Segment overlaps.** The AB/2 values 6, 10, 40 and 80 m are each read twice (the MN was changed).
   I merged each pair with a geometric mean. Across 340 pairs the readings differ by a median of 3.0% (mean 6.8%).
   Five pairs jump by more than 45%; the worst is VES60 at AB/2 = 10 m (226%). These are typical
   MN-shift or electrode-contact effects, and they are kept, not edited.
2. **Error model.** No errors were published, so I assume 5% relative error plus 0.5 Ωm absolute
   (the values are integers). MN/2 is unknown, so I use AB/2 ÷ 10 (near-ideal Schlumberger).
   Both are assumptions.
3. **Smooth inversion.** 23 fixed thin layers (log-spaced to 45 m) plus a half-space,
   `pygimli.physics.ves.VESRhoModelling` + `pg.Inversion`, log data and model transforms, λ = 20.
   This makes no assumption about the number of layers.
4. **Layered inversion.** The pyGIMLi `VESModelling` forward operator, solved for 2, 3, 4 and 5 layers
   with bounded least squares in log space (scipy TRF). There are 8 starts per layer count: one blocked from the smooth
   model and 7 random. Weak damping (σ = 1.5 log units) pulls toward the blocked smooth model.
   Bounds are thickness 0.3–60 m and resistivity 3–10,000 Ωm.
5. **Choosing the layer count (parsimony).** I take the fewest layers whose χ² is within 25% of the best χ² over 2–5 layers.
6. **Labels are geoelectric only.** "Top layer" is layer 1. The "conductive layer" is the least-resistive layer
   between the top layer and the half-space (read as the weathered zone, as in the papers below). The "half-space" is the
   bottom layer (read as a more resistive substratum: partly weathered, fractured or fresh basement).
   No boreholes were available to tie these to lithology.
7. **Equivalence.** For VES30 (H-type, 3 layers) I ran 200 refits on noisy copies of the data with perturbed starts.
   199 of those models fell within 1.25× of the best χ² and were kept.
8. **Depth of investigation** ≈ AB/2max / 3 ≈ 33 m (a rule of thumb). Below that, the models are poorly constrained.

## Results (85 stations)

| Quantity | min | p10 | median | p90 | max |
|---|---|---|---|---|---|
| layers chosen | 3 (29 stations) | | 4 (40) | | 5 (16) |
| relative RMS misfit, % | 3.4 | 4.5 | 8.0 | 13.1 | 21.3 |
| top layer resistivity, Ωm | 14 | 45 | 120 | 444 | 2,326 |
| top layer thickness, m | 0.3 | 0.33 | 0.93 | 2.1 | 4.0 |
| conductive (weathered) layer resistivity, Ωm | 3.9 | 5.7 | 17 | 61 | 3,012* |
| conductive (weathered) layer thickness, m | 1.0 | 1.8 | 7.2 | 19.4 | 52.5 |
| depth to top of half-space, m | 2.5 | 5.9 | 15.2 | 47.1 | 63.6 |
| half-space resistivity, Ωm | 11 | 78 | 320 | 7,500 | 10,000 (bound) |

\*An A-type station with no real conductive layer.

* 63 of 85 stations fit within 10% RMS, the acceptance level the original authors used; 7 exceed 15%.
* Curve types: H 27, QH 15, KH 11, HA 11, HKH 5, KHK 4, others ≤3. 98% contain an H (conductive layer between two resistive ones).
* For 92% of soundings the apparent resistivity is still rising at AB/2 = 100 m. The half-space is more resistive than the layer
  above it at 87% of stations. Its resistivity is only weakly constrained, and 8 stations hit the 10,000 Ωm bound.
  In 14 stations (16%) the top of the half-space sits deeper than ~33 m, below the reliable depth.
* Equivalence (VES30): layer 2 ranges 4.0–5.5 m thick and 12–17 Ωm (p10–p90), but its conductance h/ρ stays at 0.31–0.35 S
  (spread 4% vs 14% for thickness). Depth to half-space ranges 4.9–6.3 m. This is classic H-type equivalence:
  the sounding pins down h/ρ better than h or ρ alone.

## Literature check (every source opened on 10 Dec 2026)

| Source | What it reports | How this inversion compares |
|---|---|---|
| Raji & Abdulkadir 2020, *Data in Brief* 31:105975 (same data) | Curve matching then IPI2win; RMS mostly <10%. Supplementary map of weathered-aquifer thickness, colour scale 1.2–58.2 m (read visually from a 359-px image) | Conductive-layer thickness 1.0–52.5 m, median 7 m. Same range, and most stations are thin, as on their map. Median misfit is 8%. |
| Raji & Abdulkadir 2020, *Applied Water Science* 10:220, doi:10.1007/s13201-020-01303-2 (same team, **adjacent** area just south, 8°24.5′–8°28′N, 110 VES, WinResist) | 3–5 layers (topsoil, laterite, weathered, fractured, fresh basement); weathered aquifer 1.4–49.2 m and 10.1–421 Ωm; overburden 0.4–16.2 m; QQH/QHK/QHA >70% | Layer count (3–5) and thickness range agree. My weathered-layer resistivities run **lower** (median 17 Ωm vs their 10–421 Ωm). |
| Olawuyi 2022, *Nigerian Res. J. Eng. Environ. Sci.* 7(1):288–297, doi:10.5281/zenodo.6725838 (Kwara Polytechnic, 14 VES) | QH 35.7%, H 28.6%, KH 21.4%, HA 7.1%, HKH 7.1%; depth to fresh bedrock 5.6–17.2 m (mean 11.1) | Same curve-type family (here H 32%, QH 18%, KH 13%, HA 13%). Depth to half-space median 15 m. |
| Olawuyi & Oluwole 2025, *Sultan Qaboos Univ. J. Sci.* 30(3):211–221, doi:10.53539/2414-536X.1416 (Ga-Gata, Ilorin, 25 VES) | 3–5 layers; depth to bedrock 0.8–46.1 m | Same order (2.5–63.6 m, mostly <33 m) |
| Oyebanji et al. 2025, *Asian J. Environ. Ecol.* 24(4):149–160, doi:10.9734/ajee/2025/v24i4686 (Unilorin, 5 VES) | weathered basement 50.4–120.5 Ωm, 6.4–34.2 m; fresh basement >337 Ωm | Thickness agrees. Resistivity again sits at the top end of my range. |
| Omolaiye et al. 2025, *Modeling Earth Syst. Environ.* 11(3):205, doi:10.1007/s40808-025-02383-2 (Unilorin, 40 VES; paywalled) | 3–4 geoelectric layers (abstract). The full text, seen only as a ResearchGate preview, gives weathered basement 55–767 Ωm, 3.6–33.3 m | Layer count agrees. The numbers are from the preview only, so treat them as unverified. |

**Reading.** The layer sequence, layer counts, curve-type mix and thicknesses agree with the published Ilorin work. This is agreement with published work,
not a new finding. The one consistent difference is that my free inversion puts the weathered layer at lower resistivity
(and therefore often thinner) than hand-guided curve matching does. That is exactly the h/ρ trade-off shown in fig05: the data constrain
the conductance, not the two numbers separately. The rising tail at 100 m means fresh-basement resistivity is generally not resolved.

## Caveats

* Assumed MN/2 and errors (not published). The repeated readings at segment overlaps are merged, not shift-corrected.
* 1D assumption. Basement terrain is laterally variable, so H/K patterns can include 2D effects.
* No borehole control, so layer names are interpretive.
* AB/2max = 100 m limits depth (~33 m). Deep "half-space" tops (>33 m, 14 stations) are weak.
* The AWS paper says WinResist and the Data-in-Brief paper says IPI2win; the software differs between the two papers.
* No station coordinates, maps or ranking of sites are produced. This is a method exercise, not a groundwater-siting study.

## Reproduce

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python ves_inversion.py     # ~8 min on 6 cores (pyGIMLi 1.6.1)
.venv/bin/python make_figures.py      # ~30 s
```
Outputs: `results/layer_models.csv`, `results/interpreted_summary.csv`, `results/summary_stats.json`,
`results/equivalence_summary.json`, `results/segment_overlap_jumps.csv`, `figures/fig01–fig06`.
