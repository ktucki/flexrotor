#!/bin/sh
# Checks of the calibration, the numerical settings and the design results (FlexRotor 1.1.0).
# Run after run_examples.sh; the results are summarised in docs/validation.md.
set -e
B=${1:-build}
O=examples/out/checks
C="--config examples/rig_sggw.cfg"
S="examples/runs.csv $C --setting N2"
mkdir -p $O $O/static_q $O/alt $O/row_design
# calibration: inertia term, low-pass cut-off, profile over the stiffness and the predictions of each profile point
$B/flexrotor sensitivity $S --params examples/out/params.txt --out $O
for f in $O/params_k*.txt; do
  t=$(basename $f .txt)
  $B/flexrotor virtual $S --params $f --tag $t --out $O
done
# end-stop occupancy when a sample within 1.5 deg of a stop counts as resting on it (stop compliance, encoder)
$B/flexrotor virtual $S --params examples/out/params.txt --refit --stop-band 1.5 --tag refit_band1.5 --out $O
# numerical settings: RK4 sub-steps, time resolution of the tip distance, raster of the uncut element
$B/flexrotor convergence $S --params examples/out/params.txt --out $O
# designed spring (36 deg): sensitivity of the virtual soil bin test to the synthetic load
for s in 0.5 1.5 2.0; do $B/flexrotor virtual $S --params examples/out/spring_params_1.0.txt --sd-scale $s --tag design_sd$s --out $O; done
for t in 0.5 2.0; do $B/flexrotor virtual $S --params examples/out/spring_params_1.0.txt --tau-scale $t --tag design_tau$t --out $O; done
for k in 1 2 3 4; do $B/flexrotor virtual $S --params examples/out/spring_params_1.0.txt --seed $k --tag design_seed$k --out $O; done
# rotor row: correlation of the loads of adjacent rotors, prototype and designed spring
for c in -1 -0.5 0.5 1; do mkdir -p $O/row_corr$c; $B/flexrotor row $S --params examples/out/params.txt --corr $c --out $O/row_corr$c; done
$B/flexrotor row $S --params examples/out/spring_params_1.0.txt --out $O/row_design
for c in -1 1; do mkdir -p $O/row_design_corr$c; $B/flexrotor row $S --params examples/out/spring_params_1.0.txt --corr $c --out $O/row_design_corr$c; done
# static stress check with the correction factor q
cat examples/rig_sggw.cfg > $O/rig_static_q.cfg; echo "static_q = 1" >> $O/rig_static_q.cfg
$B/flexrotor spring examples/runs.csv --config $O/rig_static_q.cfg --setting N2 --params examples/out/params.txt --out $O/static_q
# another coupling and row from a configuration file
A="examples/runs.csv --config examples/rig_alt.cfg --setting N2"
$B/flexrotor spring $A --params examples/out/params.txt --out $O/alt
$B/flexrotor virtual $A --params $O/alt/spring_params_1.0.txt --tag alt --out $O/alt
$B/flexrotor row $A --params $O/alt/spring_params_1.0.txt --out $O/alt
