# Changelog

## 1.1.0 (2026-12-18)
Revision after the review of the SoftwareX submission.
* `virtual --refit`: strict hold-out validation; the disc model (stiffness, preload, damping, dry friction) is
  refitted without the predicted run, in addition to the mean-load model and the load fluctuation, which were
  already estimated without it. The example uses it. Summary of the errors of the mean disc angle, its standard
  deviation and the time on both stops (MAE, RMSE, maximum, bias); spread of the realisations in virtual.csv.
* `virtual --sd-scale --tau-scale --seed --nsub`: sensitivity of the virtual soil bin test to the synthetic load.
* `sensitivity`: size of the inertia term J*alpha'' neglected in the soil torque and identification with it;
  shaft acceleration; identified parameters for low-pass cut-off frequencies of 0.75-4 Hz; profile of the fit
  over the stiffness (preload, damping and friction refitted), written as parameter files for `virtual`.
* `convergence`: RK4 sub-steps, time resolution of the minimum tip distance and raster of the uncut element.
* Spring selection: `SpringCriteria`; `fatigue_nf_min` makes the Gerber safety factors an acceptance criterion;
  `static_q = 1` applies the correction factor q also in the static check; the stress at the end stop with q
  is reported for every spring.
* Rotor row: deterministic worst case of the tip-to-tip distance over all disc angles in a range
  (`worst_tip_distance`, row_worst.csv) and the phase offsets that keep a given tine clearance whatever the loads;
  `--corr` sets the correlation of the loads of adjacent rotors (-1..1); `tine_thickness`; minimum tip distance
  including the instants between the samples (`min_tip_distance`).
* `examples/rig_alt.cfg`: another coupling and row; `run_checks.sh`/`.bat` and `docs/validation.md`.
* Clearance between the tine blades (`tine_width`, `tine_thickness`; `tine_distance`, `worst_tine_distance`).
* Tests: 57 checks.

## 1.0.0 (2026-11-21)
First release: reading soil bin records, soil resistance torque, disc model with dry
friction and end stops, identification with parameter correlation, cross-validation, order
analysis, tine kinematics, coupling characteristic in soil, mean-load model, selection rule
and spring selection maps; SVG figures; tests against SciPy and the published results.
Rig and rotor description in a configuration file (`--config`, `examples/rig_sggw.cfg`), so
that records of another logger, rotor or coupling are processed without recompiling.
Rotor pair prediction (`pair`): relative disc angle, tine-order torque and tip distance of two
adjacent rotors from records of a single rotor.
Per-revolution minimum tip distance of a rotor pair (pair_distance.csv); specific work of cutting for any number of tines.
Design path: torsion spring dimensioning after EN 13906-3 (`spring`), virtual soil bin test with
a synthetic soil load (`virtual`) and tine paths, clearance and uncut element of a rotor row (`row`).
Fatigue check of the spring by the Gerber criterion (keys `fatigue_r6`, `fatigue_r5`).
