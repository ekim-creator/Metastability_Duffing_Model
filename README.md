# CMOS R-S flip-flop metastability — Rev17 supplementary materials

Companion to **Nonlinear Dynamics of CMOS R-S Flip-Flop Metastability: Transistor-Level Analysis and Physically Constrained Duffing Modeling** (Ernest M. Kim, I. Nicole Ramirez and Patrick McDermott).

Prepared as a private, GitHub-ready deposit for the shortened Electronics manuscript (Rev17). **Not published or assigned a DOI.** The authors should inspect unpublished data, model provenance and any third-party redistribution terms before upload; no blanket license is asserted.

## Repository contents

|Location|Contents and purpose|
|-|-|
|`extended\_analysis/` (DOCX and PDF)|Supplement S1–S7. Archived detailed material from Rev16: optimizer settings, convergence table, forcing bifurcation, parameter grid interpretation, waveform baselines, bounded observation, generic latch simulations, parameter extraction, full-circuit setup/plots and prospective validation. Original Rev16 figure/table/equation labels are retained in this archival document; Rev17 main labels are renumbered.|
|`circuit/`|Exact supplied Multisim SPICE netlist (not corrected or re-simulated), original CD4007 inverter model project, revised schematic, oscillator and input/output plots, transient settings image.|
|`rev11\_p1\_p2\_p3/`|Supplied P1–P3 CSV acquisitions, previously executed C++/Python programs, 2576-point parameter grid, fit parameters, model metrics, waveform-level predictions, plots and provenance README. This is the primary numerical waveform comparison used by Rev17.|
|`historical\_rev10/`|Earlier computational archive with 601-point forcing sweep, long-duration Lyapunov convergence table, C++/Python code and original MATLAB reference. Contains P4-specific material for historical reproduction; P4 is **not** an additional scored record in Rev17.|
|`full\_circuit\_fit/`|Supplied 97,768-pair workbook, original Python analysis, reconstructed result figure and reproduction log (when generated).|
|`isolated\_latch/`|Earlier illustrative transistor-current integration, source illustration and generated timing/phase plots; generic ideal MOS assumptions, not a CD4007 SPICE run.|
|`matlab/`|Additional P1–P3 fixed-calibration reference MATLAB function, prepared for Rev17 from the reported model. Not executed in MATLAB in this revision. The earlier P4 MATLAB implementation remains at `historical\_rev10/Duffing\_Rev10\_reference.m`.|

## Reproduction

Suggested environment: Python 3 with numpy, scipy, pandas, matplotlib, openpyxl; C++ with OpenMP. Earlier numerical archives include their original READMEs. Preserve the archived files before regenerating results; scripts overwrite their own output files.

From the root:

```sh
# P1–P3 fixed calibration, baseline fits and grid: primary waveform workflow
cd rev11\_p1\_p2\_p3/analysis
g++ -O3 -fopenmp lyap.cpp -o lyap
./lyap > lyap\_grid.csv
python analyze.py
python figure1.py
cd ../..

# Full-circuit effective regeneration estimate from the supplied workbook
cd full\_circuit\_fit
python analysis\_data.py
cd ..

# Earlier illustrative isolated-latch analysis
cd isolated\_latch
python work/sim.py
cd ..

# Historical one-dimensional sweep and long integration (can be slow)
cd historical\_rev10
g++ -O3 -fopenmp -o work/sweep work/sweep.cpp
OMP\_NUM\_THREADS=4 ./work/sweep
python work/analyze.py
python work/cubic.py
cd ..
```

In MATLAB, run `addpath('matlab'); Duffing\_Rev17\_P1\_P2\_P3()` from the repository root. This is a reference implementation only; the published estimates are from the executed Python/C++ archives. Numerical differences are expected on finite-time chaotic trajectories. Do not present the MATLAB results as independently tested unless they have been run.

The transistor-informed local coefficients are documented by the equations, model parameters, chosen lumped capacitances and section-based cubic estimate in Supplement S5 and the manuscript. The original standalone local-coefficient extraction script was not recovered; this archive preserves its documented calculation, not a claim of a newly reproduced full transistor-level SPICE simulation.

## Simulation and measurement limitations

* The `.cir` file is the unmodified supplied mixed-signal export including simulator-specific bridge models, mismatched CD4007 subcircuit terminator label, and no explicit transient directive/options. Re-run in the source Multisim workflow with verified settings; do not treat this file as immediately portable to other SPICE engines.
* The Level 1 CD4007 model is educational, not a manufacturer-validated or measured individual-chip model.
* Input timing and the bench identities of P1–P3 are not verified. Their nominal 0–8 V observation map is distinct from the simulated 5 V latch supply.
* The full-circuit 35.21 ns regeneration estimate is an effective slope from three retrospectively selected samples, not a statistically established physical time constant.
* Positive conditional Lyapunov exponents apply to the specified numerical Duffing model. The archived waveforms do not independently establish physical deterministic chaos.
* ## 

