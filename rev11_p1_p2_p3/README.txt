Revision 11 calculation supplement
==================================
Data: the supplied P1, P2 and P3 CSV captures, with scoring on P1 CH1,
P2 CH2 and P3 CH1 respectively. The first voltage-empty row is excluded.
All three captures comprise 1999 complete samples at 1 ns intervals;
elapsed time is expressed on the verified integer-nanosecond grid.

Reproduction (Python with NumPy, pandas, SciPy and Matplotlib; C++ compiler
with OpenMP support):
  cd analysis
  g++ -O3 -fopenmp lyap.cpp -o lyap
  ./lyap > lyap_grid.csv
  python analyze.py
  python figure1.py

The C++ program integrates the state and two tangent columns using RK4
with 128 steps per forcing period, discards 300 complete periods, and
accumulates QR-normalized growth over the next 300. The phase-zero forcing
is evaluated periodically; tiny floating-point differences affect
finite-time values on chaotic trajectories. The nominal fixed-calibration
waveform is independently integrated with adaptive RK45 at rtol 1e-10,
atol 1e-12, without refitting phase, time scale or Duffing coefficients.
The grid waveform error calculation uses fourth-order RK with 1 ns steps;
the minimum in each record is checked against the adaptive integration.

Each nonchaotic baseline is fitted independently for each scored channel,
using the definitions and bounds stated in the manuscript. The sigmoid
least-squares calculation uses multiple deterministic starts. The gate
uses the 5 ns coarse/1 ns refinement protocol. The hard step changes to
0 V at the selected sample; the prior affine and bounded Duffing maps
use the same state trajectory. R2 is 1-SSE/SST about the measured
record mean. Intermediate-band membership is based on measured voltage
only: strictly greater than 0.8 V and strictly less than 7.2 V.
The other channel in CH1/CH2 is tested only as an unassigned companion;
no channel identity is inferred.

Outputs:
- model_metrics.csv: RMSE, R2, MAE, maximum absolute error and region RMSE
- fit_parameters.csv: sample counts, fitted baseline parameters and level medians
- companion_metrics.csv: direct and complementary prediction scores
- waveforms_P1.csv, waveforms_P2.csv, waveforms_P3.csv: measured channels,
  model predictions and band classification on the physical sample grid
- parameter_grid.csv: damping/forcing, both conditional exponents, and
  three waveform RMSE maps
- lyap_grid.csv: independent C++ conditional exponent sweep
- figure1.png, figure4.png, figure5.png, figure6.png: replacement graphics
- results.txt: numeric execution output

Prior one-dimensional bifurcation sweep and long-duration Lyapunov table
are retained from the supplied manuscript, not independently recomputed.
The circuit topology, probe assignments, actual rails, clock/data offsets,
and author declarations cannot be inferred from the three captures.
