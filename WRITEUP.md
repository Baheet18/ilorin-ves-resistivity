# Re-inverting 85 Ilorin resistivity soundings with free Python

Project 2 in my series of rebuilding geophysics methods in public. Project 1 was magnetics. This one is
resistivity, the method behind most borehole surveys in Nigeria's basement areas.

**The data.** In 2020, Dr W.O. Raji and K.A. Abdulkadir of the University of Ilorin published the raw readings from 85
vertical electrical soundings (VES) in Ilorin. That's Schlumberger array, current-electrode half-spacing from 1 to 100 m,
recorded in March 2018 (Data in Brief 31:105975; data on Mendeley, CC BY-NC 3.0). Raw field data from Nigerian groundwater
work is rarely shared, so this is a gift to anyone learning the method.

**What I did.** I inverted every sounding twice with pyGIMLi, a free Python library. First a smooth model with many thin
layers, which makes no assumption about the number of layers. Then a classic layered model with 2 to 5 layers, keeping the simplest
one that fits about as well as the best. No curve-matching sheets, no paid software, and every step is in a script.

**What came out.**
- 3 to 5 layers at every station: a thin top layer (median 0.9 m), then a conductive zone (median 17 Ωm, 7 m thick),
  then a more resistive substratum. That's the topsoil → weathered basement → fresher rock picture every Ilorin study describes.
- 98% of curves contain an H (a low between two highs). The most common types are H, QH, KH and HA.
- Median fit error is 8%. 63 of 85 stations fit within 10%, the threshold the original authors used.
- Depth to the resistive layer is mostly 6–47 m (median 15 m).

**How it compares.** The layer count, curve types and thicknesses line up with the original authors' map for this
dataset (weathered thickness up to ~58 m) and with their 110-station study just south of it (1.4–49.2 m). They also match other Ilorin studies:
Kwara Poly (Olawuyi 2022), Ga-Gata (Olawuyi & Oluwole 2025) and a Unilorin hostel site (Oyebanji et al. 2025). So this is agreement, not a new finding.

**The useful lesson: equivalence.** My weathered-layer resistivities come out lower than the published ones. That's not
a contradiction. At one station I ran 200 refits on noisy copies of the data, and 199 models fit it equally well. Thickness moved by about ±14% and resistivity moved with it,
but their ratio (the layer's conductance) barely moved (±4%). A sounding tells you thickness ÷ resistivity well,
and each one alone less well. Two interpreters can draw different layers from the same curve and both be "right".

**Caveats.** MN spacing and errors weren't published, so I assumed them. Everything is 1D. There are no borehole logs to tie layers to rock.
With 100 m spreads the reliable depth is only ~30 m, and fresh-basement resistivity is mostly unresolved. No maps or sites:
this is a method exercise, not a groundwater-siting study.

Code, figures and full method: `ves_inversion.py`, `make_figures.py`, `METHODS.md`.
