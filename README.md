# Rotary-cutting drilling of sandstone

Data, code and model files for the article **"Response effect sizes and resolvability limits of control parameters in rotary-cutting drilling of rock"** (working title; Jingqi Cui, Shunchuan Wu, et al., in preparation).

![Torque, weight on bit and specific energy of the 44 holes](figures/drilling_data.png)

*Torque, weight on bit (WOB) and specific energy of the 44 holes against depth of cut.*

## Files

| Path | Content |
|---|---|
| `data/hole_statistics.csv` | Drilling responses of the 44 holes |
| `code/stable_section.py` | Identification of the stable drilling section |
| `dem_model/` | PFC2D input files of the outer- and inner-cutter models |
| `Supplementary_Material.pdf` | Sensitivity tests and fragmentation statistics of the single-cutter model |

## Drilling data

The holes were drilled in one batch of homogeneous sandstone with a 60 mm PDC bit, at constant rate of penetration (ROP) and rotary speed (RPM). There are 23 ROP–RPM combinations. Each row of the table is one hole, averaged over its stable drilling section.

| Column | Meaning |
|---|---|
| `hole_id` | Hole number |
| `ROP_set_mm_min`, `RPM_set_r_min` | Set ROP and RPM |
| `ROP_mm_min`, `RPM_r_min` | Measured ROP and RPM |
| `DoC_mm_rev` | Depth of cut, ROP/RPM |
| `torque_Nm`, `WOB_kN` | Mean torque and WOB |
| `SE_MPa` | Specific energy (Teale 1965) |
| `stable_length_mm`, `stable_duration_s` | Length and duration of the stable section |
| `n_subsections` | Number of sub-sections in the stable section |

Scheme values in Table 6 of the article are geometric means of the holes.

## Stable-section code

Requires Python 3.9 or later with numpy, pandas and ruptures. The input is a 10 Hz record with the columns `depth_mm`, `rpm`, `wob_kN` and `torque_Nm`, followed by the set ROP and RPM:

```
python code/stable_section.py record.csv 40 100
```

The sections used for the data table were also checked and adjusted by hand, so the code alone may give different values for some holes.

## Single-cutter models

<img src="figures/single_cutter_models.png" alt="Outer- and inner-cutter models" width="620">

*Outer- and inner-cutter models at DoC = 0.6 mm/rev; δ is the depth of cut of a single cutter.*

The models run in PFC2D 6.0. Set the depth of cut per revolution (`g_DoC`) and the random seed (`g_seed`) near the top of the file, then call it:

```
program call 'outer_cutter.p2dat'
```

The default values give the two cases shown above. One run takes several hours.

## Notes

The raw drilling records are not included; please contact the corresponding author. The license and citation will be added on publication. Until then, please ask the authors before reusing the files.
