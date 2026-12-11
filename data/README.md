# Data: 85 Schlumberger VES soundings, Ilorin, Nigeria

These are the raw field readings, redistributed unchanged.

| File | Contents |
|---|---|
| `vesdata.xlsx` | Sheet `vesdata`: column 1 `Half AB` = AB/2 (m, 1–100, with repeated values where MN was changed); columns 2–86 = apparent resistivity (Ωm) at VES1…VES85. Two header labels are duplicated in the original file (`VES31`, `VES58`); the columns are used in order. |
| `vesdata.mat` | The same table as a MATLAB v5 file (variable `vesdata`, 24 × 86, no header row). |

**No station coordinates are included.** The dataset's separate coordinates file (`Appendix_II_coordinates XY.xlsx`) is not
redistributed here, and this project does not use it.

## Source and citation

* Paper: Raji, W.O. & Abdulkadir, K.A. (2020). Geo-resistivity data set for groundwater aquifer exploration in the
  basement complex terrain of Nigeria, West Africa. *Data in Brief* 31: 105975. https://doi.org/10.1016/j.dib.2020.105975
* Dataset: Raji, W.O. (2021). *Data for: Geo-Resistivity Data Set for Groundwater Aquifer Exploration in the Basement
  Complex Terrain of North-Central Nigeria.* Mendeley Data, V1. https://doi.org/10.17632/mph6p2f2xn.1

## Licence for these files

The data files in this folder are licensed under **Creative Commons Attribution-NonCommercial 3.0 Unported
(CC BY-NC 3.0)**, https://creativecommons.org/licenses/by-nc/3.0/, as stated by the dataset authors on Mendeley Data.
You may copy, redistribute and adapt them with attribution, but **not for commercial purposes**.
The MIT licence in the repository root covers the code only and does **not** apply to these data files.
