@echo off
rem Checks of the calibration, the numerical settings and the design results (FlexRotor 1.1.0).
rem Run after run_examples.bat; the results are summarised in docs\validation.md.
set B=%1
if "%B%"=="" set B=build\Release
set O=examples\out\checks
set C=--config examples\rig_sggw.cfg
set S=examples\runs.csv %C% --setting N2
for %%d in (%O% %O%\static_q %O%\alt %O%\row_design) do if not exist %%d mkdir %%d
%B%\flexrotor sensitivity %S% --params examples\out\params.txt --out %O%
for %%f in (%O%\params_k*.txt) do %B%\flexrotor virtual %S% --params %%f --tag %%~nf --out %O%
%B%\flexrotor virtual %S% --params examples\out\params.txt --refit --stop-band 1.5 --tag refit_band1.5 --out %O%
%B%\flexrotor convergence %S% --params examples\out\params.txt --out %O%
for %%s in (0.5 1.5 2.0) do %B%\flexrotor virtual %S% --params examples\out\spring_params_1.0.txt --sd-scale %%s --tag design_sd%%s --out %O%
for %%t in (0.5 2.0) do %B%\flexrotor virtual %S% --params examples\out\spring_params_1.0.txt --tau-scale %%t --tag design_tau%%t --out %O%
for %%k in (1 2 3 4) do %B%\flexrotor virtual %S% --params examples\out\spring_params_1.0.txt --seed %%k --tag design_seed%%k --out %O%
for %%c in (-1 -0.5 0.5 1) do (if not exist %O%\row_corr%%c mkdir %O%\row_corr%%c) & %B%\flexrotor row %S% --params examples\out\params.txt --corr %%c --out %O%\row_corr%%c
%B%\flexrotor row %S% --params examples\out\spring_params_1.0.txt --out %O%\row_design
for %%c in (-1 1) do (if not exist %O%\row_design_corr%%c mkdir %O%\row_design_corr%%c) & %B%\flexrotor row %S% --params examples\out\spring_params_1.0.txt --corr %%c --out %O%\row_design_corr%%c
copy /y examples\rig_sggw.cfg %O%\rig_static_q.cfg > nul
echo static_q = 1>> %O%\rig_static_q.cfg
%B%\flexrotor spring examples\runs.csv --config %O%\rig_static_q.cfg --setting N2 --params examples\out\params.txt --out %O%\static_q
set A=examples\runs.csv --config examples\rig_alt.cfg --setting N2
%B%\flexrotor spring %A% --params examples\out\params.txt --out %O%\alt
%B%\flexrotor virtual %A% --params %O%\alt\spring_params_1.0.txt --tag alt --out %O%\alt
%B%\flexrotor row %A% --params %O%\alt\spring_params_1.0.txt --out %O%\alt
