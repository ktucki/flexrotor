# Validation and checks (FlexRotor 1.1.0)

All numbers below are produced by `run_examples.sh` and `run_checks.sh` from the records in `examples/data`; the files are in `examples/out` and `examples/out/checks`.

## 1. Virtual soil bin test of runs not used in calibration

Each run of setting N2 is predicted without its own record: the mean-load model is fitted to the other operating variants, the standard deviation and correlation time of the load fluctuation are taken from the other runs, and with `--refit` the disc model (k, β, μ, Mc) is refitted to the other eight runs. The 5 % and 95 % values are the means, over 40 realisations of the synthetic load, of the percentiles of each realisation. A sample within 0.5° of a stop counts as resting on it.

| run | M meas / pred (N·m) | mean α meas / pred (°) | SD α meas / pred (°) | end stop meas / pred (%) | k refitted (N·mm/°) | M* refitted (N·m) | Mc refitted (N·m) |
|---|---|---|---|---|---|---|---|
| N2-W1 | 18.59 / 19.24 | 55.0 / 56.2 | 3.1 / 4.0 | 0.0 / 0.0 | 131.5 | 11.85 | 1.47 |
| N2-W2 | 20.69 / 21.20 | 68.2 / 71.5 | 4.9 / 4.1 | 0.0 / 0.1 | 131.8 | 11.81 | 1.41 |
| N2-W3 | 24.20 / 24.08 | 89.9 / 89.0 | 1.6 / 1.5 | 48.9 / 68.9 | 132.3 | 11.77 | 1.43 |
| N2-W4 | 17.50 / 18.16 | 48.3 / 47.2 | 6.3 / 4.4 | 0.0 / 0.0 | 127.0 | 12.14 | 1.42 |
| N2-W5 | 21.82 / 19.46 | 74.6 / 58.6 | 6.0 / 4.4 | 0.0 / 0.0 | 127.7 | 12.00 | 1.37 |
| N2-W6 | 22.53 / 22.15 | 80.4 / 79.0 | 3.0 / 4.6 | 4.4 / 1.9 | 129.9 | 11.89 | 1.40 |
| N2-W7 | 17.32 / 16.86 | 35.1 / 40.8 | 4.2 / 4.2 | 0.0 / 0.0 | 141.9 | 11.05 | 1.53 |
| N2-W8 | 18.06 / 18.34 | 47.5 / 49.6 | 6.7 / 4.1 | 0.0 / 0.0 | 131.2 | 11.84 | 1.43 |
| N2-W9 | 19.92 / 20.46 | 64.2 / 65.1 | 5.7 / 4.2 | 0.0 / 0.0 | 131.8 | 11.85 | 1.39 |

| quantity | MAE | RMSE | maximum |
|---|---|---|---|
| mean disc angle (°) | 3.63 | 5.85 | 15.92 |
| standard deviation of the disc angle (°) | 1.21 | 1.45 | 2.55 |
| time on the end stop (percentage points) | 2.50 | 6.70 | 19.94 |
| time on the initial stop (percentage points) | 0.00 | 0.00 | 0.00 |

The time on the end stop depends on the band that counts as contact. In the records the disc angle at the end stop scatters between about 88° and 92.5° (compliance of the stop, encoder), while the model stop is stiff at 90°. With a band of 1.5° (`--stop-band 1.5`) run W3 rests on the end stop for 75.3 % of the time measured and 81.9 % predicted (48.9 % and 68.9 % with 0.5°), and the error of the time on the end stop over all runs is MAE 0.81, maximum 6.6 percentage points.

## 2. Calibration checks (`sensitivity`)

**Inertia term.** The torque sensor is between the hydraulic motor and the spur gear train; the drive-train loss torque measured in air removes the losses of the gear train. The soil torque on the tines is Mg = Md − Ms + Jα̈ at constant shaft speed; Eq. (1) neglects Jα̈. Columns: SD of the slow soil torque, RMS and maximum of Jα̈ (N·m) from the disc angle low-pass filtered like the torque, RMS of Jα̈ from the unfiltered angle, RMS of the low-pass filtered shaft angular acceleration (rad/s²) and the ratio of the RMS of Jα̈ to the SD of the soil torque. Then: identification with the inertia term added to the soil torque, identification for other cut-off frequencies of the low-pass filter (tine-passing frequencies 5–8.33 Hz), and the profile over the stiffness (section 3).

```
inertia term J*alpha'' (J = 0.023 kg*m2) against the slow soil torque, soil phase:
run           SD Mg   RMS Ja''    max|Ja''|  RMS Ja''raw     RMS th''        ratio
N2-W1         1.389     0.0401       0.2638       0.2783        0.147         2.9%
N2-W2         1.766     0.0530       0.2981       0.3229        0.179         3.0%
N2-W3         2.296     0.0659       0.4096       0.2914        0.269         2.9%
N2-W4         1.295     0.0290       0.2075       0.1787        0.160         2.2%
N2-W5         1.919     0.0404       0.2490       0.2118        0.153         2.1%
N2-W6         2.067     0.0494       0.2748       0.2595        0.224         2.4%
N2-W7         1.481     0.0347       0.2226       0.3114        0.134         2.3%
N2-W8         1.412     0.0293       0.1892       0.1960        0.320         2.1%
N2-W9         1.903     0.0467       0.2603       0.2671        0.160         2.5%
largest RMS of the inertia term: 3.0 % of the SD of the slow soil torque
identification without / with the inertia term: M* 11.80 / 11.83 N*m, k 131.8 / 131.1 N*mm/deg, Mc 1.422 / 1.403 N*m, mu 0.462 / 0.473, RMSE 3.93 / 3.90 deg
low-pass cut-off of the soil torque:
 fc (Hz)        k  preload      mu      Mc       M*    RMSE      R2    SD Mg     tau
    0.75    130.2     90.9   0.717   1.058    11.83    4.29   0.949     0.92    0.64
    1.00    130.4     90.7   0.619   1.146    11.83    4.06   0.954     0.98    0.49
    1.50    131.8     89.6   0.462   1.422    11.80    3.93   0.957     1.06    0.42
    2.00    131.8     89.4   0.458   1.561    11.79    3.94   0.957     1.11    0.39
    3.00    127.1     94.5   0.846   1.571    12.01    4.89   0.934     1.47    0.17
    4.00    128.7     92.6   1.013   1.707    11.91    5.47   0.917     1.84    0.09
profile over the stiffness (preload, damping and dry friction refitted; spring rate of the configured spring 137.3 N*mm/deg):
  k  100.0  preload  135.3 deg  mu 0.467  Mc 1.300  M* 13.53 N*m  RMSE 5.36 deg  R2 0.920  -> params_k100.0.txt
  k  115.0  preload  110.6 deg  mu 0.482  Mc 1.321  M* 12.72 N*m  RMSE 4.30 deg  R2 0.949  -> params_k115.0.txt
  k  125.0  preload   97.4 deg  mu 0.461  Mc 1.392  M* 12.18 N*m  RMSE 3.99 deg  R2 0.956  -> params_k125.0.txt
  k  137.3  preload   83.7 deg  mu 0.455  Mc 1.440  M* 11.49 N*m  RMSE 3.97 deg  R2 0.956  -> params_k137.3.txt
  k  150.0  preload   71.7 deg  mu 0.445  Mc 1.497  M* 10.75 N*m  RMSE 4.33 deg  R2 0.948  -> params_k150.0.txt
  k  170.0  preload   56.3 deg  mu 0.453  Mc 1.596  M* 9.57 N*m  RMSE 5.29 deg  R2 0.922  -> params_k170.0.txt
```

## 3. Profile over the stiffness

The stiffness is fixed and the preload, damping and dry friction are refitted; each parameter set is then used in the virtual soil bin test (disc model fitted to all runs, so the predictions are conditional on it; load model and fluctuation without the predicted run). The predictions change little along the profile, while the identified threshold torque M* moves with the stiffness: the records fix the combination of stiffness and preload that reproduces the disc angle, and the slope of the characteristic is constrained more weakly.

| k (N·mm/°) | β (°) | M* (N·m) | Mc (N·m) | fit RMSE (°) | prediction RMSE / MAE / max (°) |
|---|---|---|---|---|---|
| 100.0 | 135.3 | 13.53 | 1.30 | 5.36 | 6.33 / 4.49 / 15.0 |
| 115.0 | 110.6 | 12.72 | 1.32 | 4.30 | 5.77 / 3.48 / 15.7 |
| 125.0 | 97.4 | 12.18 | 1.39 | 3.99 | 5.71 / 3.29 / 16.1 |
| 137.3 | 83.7 | 11.49 | 1.44 | 3.97 | 5.84 / 3.56 / 16.3 |
| 150.0 | 71.7 | 10.75 | 1.50 | 4.33 | 6.13 / 4.03 / 16.4 |
| 170.0 | 56.3 | 9.57 | 1.60 | 5.29 | 6.76 / 4.89 / 16.2 |

The rate of the prototype spring from Eq. (7) is 137.3 N·mm/° (E = 206 000 N/mm²), its design value 137.95 N·mm/° and the rate measured on the test bench 138.77 N·mm/° (Gruz 2026); the stiffness identified in soil, 131.8 N·mm/°, is 4–5 % lower.

## 4. Numerical settings (`convergence`)

```
RK4 sub-steps per 2 ms sample, measured soil torque of all runs:
  nsub   2  RMSE 3.9279 deg  R2 0.95708
  nsub   5  RMSE 3.9279 deg  R2 0.95708
  nsub  10  RMSE 3.9279 deg  R2 0.95708
  nsub  20  RMSE 3.9279 deg  R2 0.95708
  nsub  40  RMSE 3.9279 deg  R2 0.95708
  nsub  80  RMSE 3.9279 deg  R2 0.95708
synthetic load, disc model of --params (mean, SD, 5-95 %, time on the stops) against the RK4 sub-steps:
  N2-W1    nsub  5  mean  56.955  SD  4.808   48.80- 64.53 deg  stops  0.00%  0.00%
  N2-W1    nsub 80  mean  56.955  SD  4.808   48.80- 64.53 deg  stops  0.00%  0.00%
  N2-W1    minimum tip distance against the points per sample:  1: 128.30 mm  2: 128.30 mm  4: 128.29 mm  8: 128.29 mm  16: 128.29 mm  32: 128.29 mm
  N2-W1    largest uncut element against the raster:  2.0 mm: 32.98 mm  1.0 mm: 34.00 mm  0.5 mm: 34.00 mm
  N2-W2    nsub  5  mean  70.003  SD  4.802   63.63- 79.14 deg  stops  0.00%  0.00%
  N2-W2    nsub 80  mean  70.003  SD  4.802   63.63- 79.14 deg  stops  0.00%  0.00%
  N2-W2    minimum tip distance against the points per sample:  1: 123.93 mm  2: 123.92 mm  4: 123.91 mm  8: 123.91 mm  16: 123.91 mm  32: 123.91 mm
  N2-W2    largest uncut element against the raster:  2.0 mm: 42.52 mm  1.0 mm: 42.94 mm  0.5 mm: 43.46 mm
  N2-W3    nsub  5  mean  89.701  SD  0.702   87.94- 90.01 deg  stops  0.00% 84.58%
  N2-W3    nsub 80  mean  89.701  SD  0.702   87.94- 90.01 deg  stops  0.00% 84.58%
  N2-W3    minimum tip distance against the points per sample:  1: 139.15 mm  2: 139.15 mm  4: 139.14 mm  8: 139.14 mm  16: 139.14 mm  32: 139.14 mm
  N2-W3    largest uncut element against the raster:  2.0 mm: 56.85 mm  1.0 mm: 57.72 mm  0.5 mm: 58.52 mm
  N2-W4    nsub  5  mean  46.923  SD  4.098   38.62- 53.84 deg  stops  0.00%  0.00%
  N2-W4    nsub 80  mean  46.923  SD  4.098   38.62- 53.84 deg  stops  0.00%  0.00%
  N2-W4    minimum tip distance against the points per sample:  1: 121.51 mm  2: 121.51 mm  4: 121.51 mm  8: 121.51 mm  16: 121.51 mm  32: 121.51 mm
  N2-W4    largest uncut element against the raster:  2.0 mm: 28.84 mm  1.0 mm: 28.64 mm  0.5 mm: 29.55 mm
  N2-W5    nsub  5  mean  59.290  SD  4.107   52.92- 65.86 deg  stops  0.00%  0.00%
  N2-W5    nsub 80  mean  59.290  SD  4.107   52.92- 65.86 deg  stops  0.00%  0.00%
  N2-W5    minimum tip distance against the points per sample:  1: 136.12 mm  2: 136.12 mm  4: 136.12 mm  8: 136.12 mm  16: 136.12 mm  32: 136.12 mm
  N2-W5    largest uncut element against the raster:  2.0 mm: 37.74 mm  1.0 mm: 38.47 mm  0.5 mm: 38.90 mm
  N2-W6    nsub  5  mean  78.304  SD  4.530   71.27- 86.06 deg  stops  0.00%  1.14%
  N2-W6    nsub 80  mean  78.304  SD  4.530   71.27- 86.06 deg  stops  0.00%  1.14%
  N2-W6    minimum tip distance against the points per sample:  1: 129.01 mm  2: 129.01 mm  4: 129.00 mm  8: 129.00 mm  16: 129.00 mm  32: 129.00 mm
  N2-W6    largest uncut element against the raster:  2.0 mm: 56.00 mm  1.0 mm: 54.00 mm  0.5 mm: 55.00 mm
  N2-W7    nsub  5  mean  37.938  SD  4.676   29.82- 45.47 deg  stops  0.00%  0.00%
  N2-W7    nsub 80  mean  37.938  SD  4.676   29.82- 45.47 deg  stops  0.00%  0.00%
  N2-W7    minimum tip distance against the points per sample:  1: 136.02 mm  2: 136.01 mm  4: 136.00 mm  8: 136.00 mm  16: 136.00 mm  32: 136.00 mm
  N2-W7    largest uncut element against the raster:  2.0 mm: 28.00 mm  1.0 mm: 26.08 mm  0.5 mm: 26.68 mm
  N2-W8    nsub  5  mean  50.282  SD  5.347   42.29- 63.16 deg  stops  0.00%  0.00%
  N2-W8    nsub 80  mean  50.282  SD  5.347   42.29- 63.16 deg  stops  0.00%  0.00%
  N2-W8    minimum tip distance against the points per sample:  1: 124.45 mm  2: 124.44 mm  4: 124.44 mm  8: 124.44 mm  16: 124.44 mm  32: 124.44 mm
  N2-W8    largest uncut element against the raster:  2.0 mm: 30.46 mm  1.0 mm: 31.05 mm  0.5 mm: 31.62 mm
  N2-W9    nsub  5  mean  68.124  SD  4.954   59.89- 76.87 deg  stops  0.00%  0.00%
  N2-W9    nsub 80  mean  68.124  SD  4.954   59.89- 76.87 deg  stops  0.00%  0.00%
  N2-W9    minimum tip distance against the points per sample:  1: 123.73 mm  2: 123.73 mm  4: 123.73 mm  8: 123.73 mm  16: 123.73 mm  32: 123.73 mm
  N2-W9    largest uncut element against the raster:  2.0 mm: 44.00 mm  1.0 mm: 44.00 mm  0.5 mm: 44.00 mm
```

## 5. Designed spring (36°): sensitivity to the synthetic load

| case | α 5 % (min over runs) (°) | α 95 % (max over runs) (°) | end stop (max, %) | initial stop (max, %) |
|---|---|---|---|---|
| reference (σM = 1.06 N·m, τ = 0.42 s) | 1.4 | 27.8 | 0.0 | 3.5 |
| σM × 0.5 | 3.3 | 25.9 | 0.0 | 0.0 |
| σM × 1.5 | 0.2 | 30.2 | 0.0 | 13.3 |
| σM × 2 | 0.0 | 32.6 | 1.6 | 22.6 |
| τ × 0.5 | 1.4 | 27.8 | 0.0 | 3.0 |
| τ × 2 | 1.3 | 27.5 | 0.0 | 3.7 |
| other random numbers (4 seeds) | 1.1–1.5 | 27.7–28.0 | 0.0 | 2.2–4.3 |

## 6. Rotor row: correlation of the loads and worst case

Under a linear approximation Var(α₁ − α₂) = 2σ²(1 − ρ), so negatively correlated loads give the largest relative disc angle. The `row` command was run for ρ = −1 … 1 (prototype spring) and ρ = −1, 0, 1 (designed spring).

| spring | ρ | SD of α₁ − α₂ (°) | smallest tip-to-tip distance at φ = 90° (mm) |
|---|---|---|---|
| prototype | -1 | 1.5–10.7 | 97.4 |
| prototype | -0.5 | 2.6–10.2 | 109.3 |
| prototype | 0 | 2.4–8.4 | 121.5 |
| prototype | 0.5 | 2.4–6.4 | 128.2 |
| prototype | 1 | 0.0–0.0 | 153.4 |
| designed, 36° | -1 | 3.0–4.6 | 132.9 |
| designed, 36° | 0 | 2.4–3.7 | 140.3 |
| designed, 36° | 1 | 0.0–0.0 | 153.4 |

Worst case over all load histories (`row_worst.csv`): phase offsets that keep a tip-to-tip distance of at least 20 mm

| case | phase offsets |
|---|---|
| rigid tines | 11–169° |
| prototype spring, any disc angles 0–90° | none |
| prototype spring, simulated disc angles 28.2–90.0° | 73–107° |
| designed spring, any disc angles 0–36° | 47–133° |
| tine blades 70 × 7 mm, rigid tines | 50–130° |
| tine blades, prototype spring, any disc angles 0–90° | none |
| tine blades, designed spring, any disc angles 0–36° | 86–94° |

The tine blades are flat segments tangential to the tip circle, 70 mm wide and 7 mm thick (LXG 135 tines, read from the assembly drawing of the prototype rotor, scale 1:2). At φ = 90° the designed spring keeps the tips 98.5 mm and the blades 28.3 mm apart whatever the loads.

## 7. Static check with the correction factor q, and another coupling

EN 13906-3 checks the static bending stress without the correction factor q; q enters the fatigue check. With `static_q = 1` the largest rotation range in the space of the prototype is given below (`checks/static_q`).

```
acceptance: static stress at the end stop with q <= 0.70 Rm (EN 13906-3, static loading) [static_q = 1]; fatigue safety factors reported, not enforced (fatigue_nf_min = 0)
prototype spring d 5.00 mm  D 46.5 mm  n 5.50: rate 137.3 N*mm/deg (identified in soil 131.8)
  measured mean soil torque 17.2-24.1 N*m: static bending stress 1404-1967 N/mm2
  end stop (M* 11.8 N*m): torque 24.2 N*m, stress 1968 N/mm2; permissible 0.70 Rm = 1162 N/mm2 (Rm 1660)  -> EXCEEDED
  with the correction factor q = 1.096 the stress at the end stop is 2157 N/mm2
  inner diameter at the end stop 37.7 mm, outer diameter 51.5 mm, body length 35.0 mm
  fatigue (Gerber): fluctuation 2156 +- 220 N/mm2, safety factor 0.64 (1e6 cycles); operating range 1318-2377 N/mm2, 0.55 (1e5 cycles)
soil scale 1.0: rotation range 90 deg -> k >= 134 N*mm/deg, M*d = 15.3 N*m, torque up to 27.4 N*m
  full      d 7.0  D 63.0  n 15.75  k 135.9  beta 112 deg  range 90 deg  M_end 27.5  stress 817/1078  Di(end) 53.8  Do 70.0  L 121 mm  0.94 kg
            fatigue (Gerber): fluctuation 813 +- 81 N/mm2, safety factor 1.57 (1e6); operating range 499-894 N/mm2, 1.37 (1e5)
            stress at the end stop with q = 1.099: 898 N/mm2
  envelope Do <= 70, Di(end) >= 37.7, L <= 40 mm: largest rotation range 23 deg (k >= 526 N*mm/deg)
  envelope  d 7.0  D 60.7  n 4.00  k 555.5  beta 28 deg  range 23 deg  M_end 28.1  stress 833/1078  Di(end) 51.6  Do 67.7  L 38 mm  0.23 kg
            fatigue (Gerber): fluctuation 816 +- 81 N/mm2, safety factor 1.57 (1e6); operating range 501-897 N/mm2, 1.37 (1e5)
            stress at the end stop with q = 1.104: 919 N/mm2
soil scale 1.5: rotation range 90 deg -> k >= 174 N*mm/deg, M*d = 24.2 N*m, torque up to 39.8 N*m
  full      d 8.0  D 62.0  n 21.25  k 174.7  beta 138 deg  range 90 deg  M_end 39.9  stress 793/1043  Di(end) 52.2  Do 70.0  L 182 mm  1.63 kg
            fatigue (Gerber): fluctuation 830 +- 55 N/mm2, safety factor 1.59 (1e6); operating range 537-885 N/mm2, 1.38 (1e5)
            stress at the end stop with q = 1.117: 886 N/mm2
  envelope Do <= 70, Di(end) >= 37.7, L <= 40 mm: largest rotation range 15 deg (k >= 1045 N*mm/deg)
  envelope  d 8.0  D 59.2  n 3.50  k 1110.5  beta 22 deg  range 15 deg  M_end 40.8  stress 812/1043  Di(end) 49.5  Do 67.2  L 40 mm  0.26 kg
            fatigue (Gerber): fluctuation 835 +- 55 N/mm2, safety factor 1.58 (1e6); operating range 540-890 N/mm2, 1.37 (1e5)
            stress at the end stop with q = 1.123: 912 N/mm2
```

`examples/rig_alt.cfg` (tip radius 125 mm, axis distance 240 mm, rotation range 60°, spring space 80 × 90 mm, minimum fatigue safety factor 1.1):

```
acceptance: static stress at the end stop without q <= 0.70 Rm (EN 13906-3, static loading); fatigue safety factors >= 1.10
prototype spring d 5.00 mm  D 46.5 mm  n 5.50: rate 137.3 N*mm/deg (identified in soil 131.8)
  measured mean soil torque 17.2-24.1 N*m: static bending stress 1404-1967 N/mm2
  end stop (M* 11.8 N*m): torque 20.0 N*m, stress 1633 N/mm2; permissible 0.70 Rm = 1162 N/mm2 (Rm 1660)  -> EXCEEDED
  with the correction factor q = 1.096 the stress at the end stop is 1789 N/mm2
  inner diameter at the end stop 38.3 mm, outer diameter 51.5 mm, body length 35.0 mm
  fatigue (Gerber): fluctuation 2156 +- 220 N/mm2, safety factor 0.64 (1e6 cycles); operating range 1318-2377 N/mm2, 0.55 (1e5 cycles)
soil scale 1.0: rotation range 60 deg -> k >= 202 N*mm/deg, M*d = 15.3 N*m, torque up to 27.4 N*m
  full      d 6.5  D 73.5  n 6.75  k 202.1  beta 76 deg  range 60 deg  M_end 27.4  stress 1017/1092  Di(end) 63.1  Do 80.0  L 54 mm  0.41 kg
            fatigue (Gerber): fluctuation 995 +- 99 N/mm2, safety factor 1.30 (1e6); operating range 611-1094 N/mm2, 1.13 (1e5)
            stress at the end stop with q = 1.078: 1096 N/mm2
  envelope Do <= 80, Di(end) >= 37.7, L <= 90 mm: largest rotation range 60 deg (k >= 202 N*mm/deg)
  envelope  d 6.5  D 53.2  n 9.25  k 203.8  beta 75 deg  range 60 deg  M_end 27.5  stress 1020/1092  Di(end) 44.6  Do 59.7  L 70 mm  0.40 kg
            fatigue (Gerber): fluctuation 1026 +- 102 N/mm2, safety factor 1.26 (1e6); operating range 629-1127 N/mm2, 1.10 (1e5)
            stress at the end stop with q = 1.110: 1133 N/mm2
soil scale 1.5: rotation range 60 deg -> k >= 261 N*mm/deg, M*d = 24.2 N*m, torque up to 39.8 N*m
  full      d 7.5  D 72.5  n 9.25  k 265.1  beta 91 deg  range 60 deg  M_end 40.1  stress 967/1057  Di(end) 61.9  Do 80.0  L 81 mm  0.73 kg
            fatigue (Gerber): fluctuation 985 +- 65 N/mm2, safety factor 1.35 (1e6); operating range 637-1050 N/mm2, 1.18 (1e5)
            stress at the end stop with q = 1.092: 1056 N/mm2
  envelope Do <= 80, Di(end) >= 37.7, L <= 90 mm: largest rotation range 60 deg (k >= 261 N*mm/deg)
  envelope  d 7.5  D 63.7  n 10.50  k 265.8  beta 91 deg  range 60 deg  M_end 40.1  stress 968/1057  Di(end) 53.8  Do 71.2  L 90 mm  0.73 kg
            fatigue (Gerber): fluctuation 998 +- 66 N/mm2, safety factor 1.34 (1e6); operating range 645-1063 N/mm2, 1.16 (1e5)
            stress at the end stop with q = 1.106: 1071 N/mm2
virtual soil bin test (40 realisations per run; each run predicted without its own record; disc model from --params)
run       M meas  M pred |  alpha mean m/p |  alpha SD m/p |  end stop m/p
N2-W1      18.59   19.24 |   55.0    19.5 |   3.1    2.9 |   7.3%   0.0%
N2-W2      20.69   21.20 |   68.2    29.2 |   4.9    2.9 |  91.7%   0.0%
N2-W3      24.20   24.08 |   89.9    43.1 |   1.6    2.8 | 100.0%   0.0%
N2-W4      17.50   18.16 |   48.3    14.0 |   6.3    3.0 |   6.4%   0.0%
N2-W5      21.83   19.46 |   74.6    20.7 |   6.0    2.9 | 100.0%   0.0%
N2-W6      22.53   22.15 |   80.4    33.8 |   3.0    3.2 | 100.0%   0.0%
N2-W7      17.32   16.86 |   35.1     7.6 |   4.2    3.2 |   0.0%   0.0%
N2-W8      18.06   18.34 |   47.5    15.0 |   6.7    2.9 |   0.0%   0.0%
N2-W9      19.92   20.46 |   64.2    25.3 |   5.7    2.9 |  72.4%   0.0%
mean disc angle against the records: RMSE 40.20 deg  R2 -4.848  (another coupling or soil than in the records: not a validation)
row of rotors: r 0.125 m, z 2, spacing 0.240 m (tine path overlap 10.0 mm), phase offset 90.0 deg,
load fluctuation SD 1.06 N*m, tau 0.42 s, correlation 0.00
N2-W1      251 rpm 0.325 m/s  bite 38.8 mm  dalpha SD  5.6 deg (-11.3..10.1)  tip distance 151.7 mm (between samples 151.6; rigid 169.7)  uncut 35.4 mm (rigid 35.4)
N2-W2      199 rpm 0.325 m/s  bite 48.9 mm  dalpha SD  4.9 deg (-6.4..11.5)  tip distance 146.8 mm (between samples 146.8; rigid 169.7)  uncut 46.7 mm (rigid 48.0)
N2-W3      151 rpm 0.325 m/s  bite 64.6 mm  dalpha SD  4.6 deg (-7.7..10.3)  tip distance 151.7 mm (between samples 151.7; rigid 169.7)  uncut 60.0 mm (rigid 60.0)
N2-W4      251 rpm 0.276 m/s  bite 32.9 mm  dalpha SD  5.7 deg (-9.5..13.7)  tip distance 146.5 mm (between samples 146.5; rigid 169.7)  uncut 29.7 mm (rigid 29.1)
N2-W5      199 rpm 0.276 m/s  bite 41.5 mm  dalpha SD  3.7 deg (-7.6..5.8)  tip distance 157.1 mm (between samples 157.1; rigid 169.7)  uncut 41.2 mm (rigid 40.2)
N2-W6      151 rpm 0.276 m/s  bite 54.8 mm  dalpha SD  4.2 deg (-9.2..9.2)  tip distance 150.1 mm (between samples 150.1; rigid 169.7)  uncut 48.1 mm (rigid 47.5)
N2-W7      251 rpm 0.228 m/s  bite 27.2 mm  dalpha SD  3.8 deg (-6.2..7.8)  tip distance 155.5 mm (between samples 155.4; rigid 169.7)  uncut 26.0 mm (rigid 26.0)
N2-W8      199 rpm 0.227 m/s  bite 34.2 mm  dalpha SD  4.5 deg (-9.5..12.2)  tip distance 149.5 mm (between samples 149.4; rigid 169.7)  uncut 32.2 mm (rigid 32.2)
N2-W9      151 rpm 0.228 m/s  bite 45.2 mm  dalpha SD  5.9 deg (-10.9..13.1)  tip distance 147.4 mm (between samples 147.4; rigid 169.7)  uncut 40.2 mm (rigid 39.8)
worst case over all load histories, phase offsets that keep 20 mm:
  tip-to-tip distance:  rigid tines 10-170 deg;  any disc angles 0-60 deg 70-110 deg;  disc angles of the simulation 0.7-50.2 deg 60-120 deg
  blade clearance (width 70 mm, thickness 7 mm):  rigid tines 45-135 deg;  any disc angles 0-60 deg none;  simulated angles none
```

