# Phase-based spatial ordinal patterns for characterizing oscillatory dynamics

Code accompanying *Phase-based spatial ordinal patterns for characterizing oscillatory dynamics*
(R. J. Santos-Silva, B. R. R. Boaretto, T. L. Prado and R. C. Budzinski).

The method characterizes the spatiotemporal dynamics of oscillatory systems by classifying, at each time
step, windows of three neighboring nodes into **13 circular ordinal patterns** built from the phases, and
summarizing them with a normalized **spatial permutation entropy**. The repository has two parts:

| Folder | Content |
|---|---|
| [`framework/`](framework) | Stand-alone implementation of the method in MATLAB and Python, with example data. Start here to apply the method to your own phase data. |
| [`manuscript_results/`](manuscript_results) | MATLAB scripts that generate the figures of the manuscript (Figs. 1-5). |

## The method

Given a snapshot of the phases of N nodes ordered by position, windows of three nodes `(x1, x2, x3)` are
taken **along the node index** (not along time), with spacing `tau` between the nodes of a window
(`tau = 1`: consecutive nodes). Because phases live on a circle, each window is anchored at its central node:
the outer phases are measured relative to `x2` and wrapped to a half-open interval of length 2*pi,
`Delta- = W(x1 - x2)` and `Delta+ = W(x3 - x2)`. Only phase differences enter, so the pattern is invariant under
a global rotation `theta -> theta + c` and does not depend on the interval used to represent the phases (the
code wraps on `[(N0-2)*pi, N0*pi)` with `N0 = 0.76`; any other `N0` gives the same patterns).

Two phases are near-equal when their circular distance is below a threshold `sigma` (in radians). This relation
is not transitive, so the three flags `e12 = |x1 - x2| < sigma`, `e23 = |x2 - x3| < sigma` and
`e13 = |x1 - x3| < sigma` are resolved explicitly:

| Flags true | Pattern |
|---|---|
| two or more | 7: `x1 = x2 = x3` |
| only `e12` | 8 / 9: `x1 = x2 < x3` / `x1 = x2 > x3` (sign of `Delta+`) |
| only `e23` | 10 / 11: `x2 = x3 > x1` / `x2 = x3 < x1` (sign of `Delta-`) |
| only `e13` | 12 / 13: `x1 = x3 < x2` / `x1 = x3 > x2` (sign of `Delta-`) |
| none | 1-6: strict order of `(Delta-, 0, Delta+)`: `x1<x2<x3`, `x1<x3<x2`, `x2<x1<x3`, `x2<x3<x1`, `x3<x1<x2`, `x3<x2<x1` |

Every window receives exactly one pattern, so the 13 patterns are exhaustive and mutually exclusive. From the
pattern probabilities `P_j` of a snapshot, the normalized entropy is `H = -sum_j P_j ln P_j / ln 13`.

## Framework (`framework/`)

| File | Description |
|---|---|
| `phase_based_ordinal_analysis.m` | Reference implementation (MATLAB). |
| `phase_based_ordinal_analysis.py` | Python translation, numerically equivalent to the MATLAB version. |
| `data_example/example_1.txt`, `example_2.txt`, `example_3.txt` | Example phase matrices (tab-delimited, T rows x N columns, radians). |

Both scripts implement the same two routines: `ordinal_patterns_circular_m3` (probabilities, counts and the
pattern of each window for one snapshot) and `order_parameter` (Kuramoto order parameter per time step). For
each time step they compute the pattern probabilities, the normalized entropy and the order parameter, and
produce figures with the entropy time series, snapshots of the phases and of the pattern distribution at two
selected times, the space-time heatmap of the phases, and the order parameter.

**Input.** A plain-text, tab- or whitespace-delimited matrix with T rows (time steps) and N columns
(nodes), containing phases in radians, without header.

**Parameters** (edit at the top of either script):

| Parameter | Meaning |
|---|---|
| `tau` | Spacing between the nodes of a window. |
| `sigma` | Circular equality threshold, in radians. |
| `nPatterns` | Number of patterns (13, fixed for windows of three nodes). |
| `fs` | Sampling frequency of the data or integration step, used for the time axis. |
| `trim_start` | Number of initial rows discarded to remove transients. |
| `T_snapshot_1`, `T_snapshot_2` | Time steps (rows) used for the snapshot figures. |
| `filename` | Path to the input data file (see `data_example/`). |

**MATLAB.** Requires only base MATLAB. Open `framework/phase_based_ordinal_analysis.m`, set `filename`, and run.

**Python.** Requires Python 3 with `numpy` and `matplotlib` (`pip install numpy matplotlib`). Edit the
parameters at the top of `main()` and run:

```bash
python3 phase_based_ordinal_analysis.py
```

Notes on the Python translation: the angle wrap uses `numpy.mod`, which follows the convention of MATLAB's `mod`
for a positive modulus; LaTeX-style labels use Matplotlib's mathtext (no LaTeX installation needed); figure
sizes are approximate conversions of MATLAB's pixel-based positions. Both implementations give the same
patterns, entropy and order parameter on the example datasets.

## Manuscript results (`manuscript_results/`)

Each script is self-contained: run it from MATLAB (the functions in `manuscript_results/functions/` are added
to the path automatically) and the panels of the figure open as MATLAB figures. Simulations use fixed random
seeds, so the figures are reproducible. For the ring networks (Figs. 2, 4b and 4c) the windows wrap around the
ring (periodic boundary), which gives N windows per snapshot.

| Script | Figure | Content |
|---|---|---|
| `figure_1.m` | 1b-c | Spatiotemporal dynamics and phase snapshot of a Kuramoto ring network |
| `figure_2.m` | 2 | Transition to phase synchronization in a globally connected network |
| `figure_3.m` | 3 | Spatial permutation entropy of asynchronous and chimera-like configurations |
| `figure_4.m` | 4 | Transition to synchronization in a random, a distance-dependent and a k-ring network |
| `figure_5.m` | 5 | Resting-state EEG, eyes open vs. eyes closed (needs the EEG phase files, see below) |

`manuscript_results/functions/` contains `analysis/` (`ordinal_patterns_circular_m3`, the same function as in
the framework, and `order_parameter`), `simulation/` (`simulate_KM_phase_lag`, Euler integration of the
Kuramoto model), `graphs/` (ring, random Watts-Strogatz and distance-dependent networks, phase-lag matrices)
and `eeg/` (`eeg_phase_extraction`, alpha-band phase of EDF recordings).

**Requirements:** MATLAB R2022a or later (the scripts use `clim`; `eeg_preprocessing.m` also needs `edfread`,
R2020b+), the Statistics and Machine Learning Toolbox (`ksdensity`, `ttest`, `signrank`), and for
`eeg_preprocessing.m` the Signal Processing Toolbox (`butter`, `filtfilt`, `hilbert`). The Parallel Computing
Toolbox is optional (`figure_3.m` uses `parfor`, which runs serially without it).

### EEG data (Fig. 5)

The EEG recordings are not included in this repository. They are part of the
[EEG Motor Movement/Imagery Dataset](https://physionet.org/content/eegmmidb/1.0.0/) (PhysioNet, open access):
`S###R01.edf` is the eyes-open and `S###R02.edf` the eyes-closed baseline recording of participant `###`
(109 participants, 64 channels, 160 Hz).

1. Download the dataset into `manuscript_results/eeg_raw/` (any sub-folder layout works, e.g.
   `eeg_raw/S001/S001R01.edf`):

   ```bash
   wget -r -N -c -np -P eeg_raw https://physionet.org/files/eegmmidb/1.0.0/
   ```

2. Run `eeg_preprocessing.m`. For each recording it band-pass filters the 64 channels in the alpha band
   (8-12 Hz, 4th-order Butterworth, zero phase), takes the phase of the Hilbert analytic signal, and writes
   `eeg_phase_data/open/*.txt` and `eeg_phase_data/closed/*.txt` (channels in the order of the dataset).

3. Run `figure_5.m`. The first 29 samples of each recording are discarded and the next 9,410 are analyzed.

`eeg_raw/` and `eeg_phase_data/` are listed in `manuscript_results/.gitignore`.

## Testing

The MATLAB code was tested on MATLAB R2025a and the Python code on Python 3.14, both under macOS.
