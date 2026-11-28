# toolkit_eHEP — effective heartbeat-evoked potentials in MATLAB

The toolkit takes **one time series** (for example one iEEG or EEG channel) and the **R-peaks** of the ECG recorded at the same time. It then does three things:

- finds the single heartbeats that are followed by a clear neural response, the *effective* HEP (eHEP);
- averages those responses;
- optionally repeats the whole analysis at **surrogate R-peaks** placed at quasi-random times, not locked to the heart.

No filtering, normalisation or channel grouping is done. The toolkit works on the series exactly as you give it, so any preprocessing (filtering, re-referencing, artefact removal) is up to you and should be done before.

## Quick start

1. Put the folder `toolkit_eHEP` (with its subfolder `external`) anywhere on your computer.
2. Open `ehep_example.m`, set the parameters (section A) and load your data (section B).
3. Run it. The results are in the structure `res`, saved in `ehep_results.mat`, and shown in a quick-look figure.

With `dataFile = ''` the script builds a synthetic 300-s recording, so it runs as it is. In that recording, 30% of the heartbeats are followed by a 40 µV bump at 250 ms.

From your own code the whole analysis is a single call:

```matlab
addpath('toolkit_eHEP', 'toolkit_eHEP/external');
P.fs = 1000;                         % only mandatory parameter (Hz); every other one has a default
res  = ehep_run(signal, rpeaks, P);  % signal: vector; rpeaks: samples (or seconds, P.rpeakUnit)
ehep_plot(res);
```

## Requirements

- MATLAB R2018b or later
- Signal Processing Toolbox (`findpeaks`)

## Pipeline

Everything is run by `ehep_run`, which calls one function per step:

| Step | What | Function |
|---|---|---|
| **1** | **Preliminary** | |
| 1.1 | Parameters: defaults and checks | `ehep_check_params` |
| 1.2 | Keep the R-peaks whose whole epoch is inside the signal and contains no NaN | `ehep_select_rpeaks` |
| **2** | **eHEP at the real R-peaks** | |
| 2.1 | Epoching: one epoch per usable R-peak | `ehep_epoching` |
| 2.2 | Baseline correction and outlier rejection (Citi et al. 2010) | `external/erp_reject` |
| 2.3 | eHEP detection in every kept epoch | `ehep_detect` |
| 2.4 | eHEP trace (mean or median of the eHEP epochs) and features | `ehep_average` |
| **3** | **Surrogate analysis** (optional) | |
| 3.1 | Surrogate R-peak series at quasi-random times, saved to file | `ehep_surrogate_rpeaks` |
| 3.2 | Steps 1.2 and 2.1–2.4 at every surrogate series | the same code (`steps_2` in `ehep_run`) |
| — | Quick-look figure | `ehep_plot` |

Steps 1, 2 and 3 run one after the other and are independent: the surrogate analysis starts only once the real R-peaks have been fully analysed, and it needs only their usable R-peaks (step 1.2). Steps 2.1–2.4 are written once, in the local function `steps_2` at the end of `ehep_run.m`. Step 2 calls it for the real R-peaks and step 3.2 calls it for every surrogate series, so both are analysed by exactly the same code.

All times are in ms, with 0 at the R-peak.

### Step 2.2: outlier rejection

1. Each epoch is baseline-corrected: the mean of its samples in `baselineWin` is subtracted.
2. At every time sample, the first and third quartiles (Q1, Q3) of all the epochs are computed.
3. An epoch is rejected if it lies outside `[Q1 − G·IQR, Q3 + G·IQR]` for more than a fraction `Q` of its samples. The defaults are G = 1.5 and Q = 0.1.

### Step 2.3: eHEP detection

The threshold unit `th` is the standard deviation of each epoch's **un-smoothed** baseline. Alternatively, you can give a fixed value in `P.detect.thr`. The peak is then searched in the epoch smoothed with a centred moving average of `P.detect.smoothMs`, inside `analysisWin`. An epoch contains an eHEP if:

1. the mean in the window satisfies |mean| ≥ `meanK`·th;
2. the largest local maximum exceeds `peakK`·th, or the deepest local minimum falls below −`peakK`·th;
3. if both happen, the peak with the sign of the mean is kept.

The flag of every epoch says why it was or was not classified as an eHEP: `"ok"`, `"void"` (criterion 1 failed, or no local extremum), `"no-significant-peaks"` (criterion 2 failed), or `"rejected"` (removed in step 2.2).

### Step 2.4: averaging

`P.average.stat` (`'mean'` or `'median'`) is applied to the eHEP epochs. Which epochs enter the average, and how, is set by `P.average.signMode`:

| `signMode` | Epochs in the eHEP trace |
|---|---|
| `'asis'` | All eHEP epochs as they are. Positive and negative eHEP **cancel each other**. |
| `'positive'` | Only the positive eHEP epochs. |
| `'negative'` | Only the negative eHEP epochs. |

### Steps 3.1–3.2: surrogates

Each surrogate series is built at **quasi-random times**:

1. candidate events are drawn at uniformly random samples between the first and the last usable R-peak, so every surrogate event has a complete epoch, like every real one;
2. candidates closer than `minDistMs` to **any** real R-peak (before or after it) are discarded;
3. new candidates are drawn, for at most `maxRedraw` rounds, until the series contains **exactly as many events as real R-peaks**.

Each surrogate series therefore matches the real series in number of events and recording interval, but has neither the cardiac rhythm nor a fixed relation to the heartbeat. If the heart rate is so high that little room is left between real R-peaks, a series can stay shorter than the real one; `ehep_run` then shows a warning (reduce `minDistMs` or raise `maxRedraw`).

The random generator is seeded with `P.surrogate.seed`, so the same seed gives the same surrogates.

## Parameters

See the header of `ehep_check_params.m` for the full list with the defaults. The main ones are:

| Parameter | Meaning | Default |
|---|---|---|
| `P.fs` | Sampling frequency (Hz) | **mandatory** |
| `P.rpeakUnit` | `'samples'` (1 = first sample) or `'seconds'` (0 = first sample) | `'samples'` |
| `P.epochWin` | Epoch around each R-peak (ms) | `[-200 900]` |
| `P.baselineWin` | Baseline window (ms) | `[-110 -10]` |
| `P.analysisWin` | Window of the eHEP peak (ms) | `[200 600]` |
| `P.reject.do`, `.G`, `.Q` | Outlier rejection | `true`, `1.5`, `0.1` |
| `P.detect.smoothMs` | Smoothing before the peak search (ms) | `100` |
| `P.detect.thr` | Fixed threshold unit (`[]` = baseline SD of each epoch) | `[]` |
| `P.detect.meanK`, `.peakK` | Detection thresholds (multiples of th) | `3`, `5` |
| `P.average.stat` | `'mean'` or `'median'` | `'mean'` |
| `P.average.signMode` | `'asis'`, `'positive'` or `'negative'` | `'asis'` |
| `P.surrogate.do` | Run the surrogate analysis | `false` |
| `P.surrogate.nSur` | Number of surrogate series | `100` |
| `P.surrogate.minDistMs` | Minimum distance of a surrogate event from any real R-peak (ms) | `25` |
| `P.surrogate.maxRedraw` | Maximum rounds of new candidates | `100` |
| `P.surrogate.file` | File for the surrogate R-peaks | `''` (not saved) |
| `P.output.keepTrials` | Return the single kept epochs | `false` |
| `P.output.file` | File for the results | `''` (not saved) |

## Output (`res`)

**`res.real`**, the results at the real R-peaks:

- **R-peaks and epochs:**
  - `tm`: time axis (ms);
  - `select`: what step 1.2 discarded;
  - `rpeaksUsed`, `keep`, `nUsed`, `nKept`.
- **Single epochs:** `flag`, `isHEP`, `latency`, `amplitude`, `sign`, one value per epoch.
- **eHEP traces:**
  - `trace`: the eHEP trace;
  - `traceAll`: the mean of all kept epochs, i.e. the classic HEP.
- **Features:**
  - `nHEP`, `nPos`, `nNeg`;
  - `rate`: % of kept epochs with an eHEP;
  - `latencyMean`;
  - `ampAbs`: mean |peak|;
  - `ampSigned`: mean signed peak.
- **`trials`:** the kept epochs, only if `keepTrials` is true.

**`res.surrogate`** (if requested):

- `rpeaks`;
- `info`: for every series, `nEvents`, `minDistMs` (smallest distance from a real R-peak) and `medianDistMs`;
- `trace` and `traceAll`, one row per surrogate series;
- the same features, one value per surrogate series;
- `pRate`: the right-tailed p-value of the real eHEP rate, `(1 + #{surrogate rate ≥ real rate}) / (nSur + 1)`.

`res.P` holds the full set of parameters used and `res.date` the date of the analysis.

## Notes on interpretation

- **Selection creates structure.** Averaging only the epochs that pass a peak criterion produces a peaked trace even in pure noise; this is selection circularity (Kriegeskorte et al. 2009, *Nat Neurosci* 12:535). An eHEP trace or rate is therefore only meaningful when compared with the **same** analysis at surrogate R-peaks, which is what step 3 does.
- **`'asis'` averaging** lets positive and negative eHEPs cancel. With a monopolar reference, the polarity can depend on the reference; check `nPos` and `nNeg` before interpreting the sign of the trace.
- **What the surrogates control.** Quasi-random surrogates remove both the cardiac rhythm and the phase relation to the heartbeat. A difference from them shows locking to the heartbeat; it does not separate locking to the single beat from a response to the cardiac rhythm in general.
- **Smallest p-value.** With `nSur` surrogates the smallest possible p-value is `1/(nSur+1)`. Fix `nSur` before the analysis; do not add surrogates afterwards.
- **Cardiac field artefact.** A heartbeat-locked deflection can also come from the cardiac field (CFA) rather than from neural activity (Park & Blanke 2019, *NeuroImage* 197:502). Surrogates test locking to the heartbeat, not its neural origin.

## Files

| File | Content |
|---|---|
| `ehep_example.m` | Main script: parameters, data, analysis, figure (start here) |
| `ehep_run.m` | Whole analysis: steps 1, 2 and 3 in order; steps 2.1–2.4 (including the call to `erp_reject`) in its local function `steps_2` |
| `ehep_check_params.m` | Step 1.1 |
| `ehep_select_rpeaks.m` | Step 1.2 |
| `ehep_epoching.m` | Step 2.1 |
| `ehep_detect.m` | Step 2.3 |
| `ehep_average.m` | Step 2.4 |
| `ehep_surrogate_rpeaks.m` | Step 3.1 (quasi-random surrogate R-peaks) |
| `ehep_plot.m` | Quick-look figure |
| `external/erp_reject.m` | Step 2.2: outlier rejection of Citi et al. (2010), unchanged |

## How to cite

- *[Your paper: authors, title, journal, year, DOI]*
- Citi L, Poli R, Cinel C (2010). Documenting, modelling and exploiting P300 amplitude changes due to variable target delays in Donchin's speller. *J Neural Eng* 7:056006 (outlier rejection, `erp_reject.m`).
