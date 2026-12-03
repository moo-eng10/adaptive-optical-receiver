# Adaptive Receiver for a Fiber Link with Drifting Dispersion and Noise

Optical Communication Project 1, Electronics and Communications Engineering, Canadian International College (CIC), Fall 2026/2027.

A single-channel 10 Gb/s NRZ-OOK fiber link simulated in MATLAB. Channel conditions drift over time, and the receiver measures its own signal quality and retunes its filter bandwidth, decision threshold and sampling phase to keep the BER low. A fixed receiver, a manually tuned receiver, a rule-based controller and a PSO controller are compared on identical scenarios.

![Block diagram](block_diagram.png)

## What the simulation does

| Block | Implementation |
|---|---|
| Source | PRBS-15 generator (repeatable start state) |
| Transmitter | NRZ-OOK, 10 dB extinction ratio, finite rise time |
| Fiber | Attenuation (0.2 dB/km + 6 dB fixed loss) and chromatic dispersion (D = 17 ps/nm/km, applied as exp(j beta2 L w^2 / 2) in the frequency domain) |
| Photodetector | PIN, 0.9 A/W, signal-dependent shot noise + thermal noise (10 pA/sqrt(Hz)) + dark current |
| Receiver filter | Gaussian low-pass, adjustable 3 dB bandwidth |
| Decision | Sampler with adjustable phase, adjustable threshold |
| Monitor | Counted BER, Q-factor, eye opening, SNR, received power |
| Controllers | Rule-based coordinate search (baseline) and Particle Swarm Optimization (PSO) |

**Controlled parameters and hard limits** (enforced by clamping in every controller):

| Parameter | Range |
|---|---|
| Filter bandwidth | 4.0 - 10.0 GHz |
| Threshold (fraction between 0- and 1-level) | 0.20 - 0.80 |
| Sampling phase | 0.25 - 0.75 of a bit period |

**Controller objective:** minimise the Gaussian-estimated log10(BER) of the last received block. PSO starts one particle at the current setting and the rest at random, and stops after the iteration limit or when the best value stops improving. It re-optimises only when the monitor shows the link has degraded.

**Scenarios** (fixed seeds, identical for every receiver): noise step, dispersion ramp, combined drift (length + attenuation + noise + clock skew) as the training set, and three unseen scenarios used only for testing.

## How to run

1. Open `optical_adaptive_receiver.m` in MATLAB (R2016b or newer, no extra toolboxes).
2. Press Run. The switches at the top: `FAST = true` for a quick run (4096 bits per window), `FAST = false` for the full run, `PLOTS` for figures, `DEMO = true` for the interactive live demo.
3. Results are printed and saved to `results_log.txt` and `results.mat`.

## Results

Run with `FAST = true`: 4096 bits per window, 20 blocks per scenario. With this window size one error corresponds to a BER of about 2.4e-4, so small differences are within the counting resolution. BER target: 1e-3 (counted per window).

**Counted BER over each scenario** (lower is better):

| Scenario | Fixed | Manual | Rule-based | PSO |
|---|---|---|---|---|
| S1 Noise step (train) | 3.00e-3 | 4.41e-3 | 3.30e-4 | 2.56e-4 |
| S2 Dispersion ramp (train) | 1.00e-3 | 1.31e-3 | 2.32e-4 | 1.95e-4 |
| S3 Combined (train) | 1.76e-2 | 1.81e-2 | 6.36e-3 | 7.18e-3 |
| S4 Noise step (unseen) | 1.13e-2 | 2.45e-2 | 5.33e-3 | 4.94e-3 |
| S5 Ramp down (unseen) | 7.46e-3 | 7.80e-3 | 4.30e-3 | 3.87e-3 |
| S6 Oscillation (unseen) | 9.52e-4 | 2.84e-3 | 8.30e-4 | 9.89e-4 |

**Computational effort** (objective evaluations over the whole scenario): rule-based used 56 to 110, PSO used 92 to 428 (S1: 104 vs 164, S6: 92 vs 428).

**Noise step (S1), recovery:** the fixed and manual receivers never returned below the target BER. The rule-based controller recovered after 1 block and PSO within the same block.

**Fiber length sweep** (clock skew 0.15 Tb, settled blocks):

| L (km) | Fixed | Manual | Rule-based | PSO |
|---|---|---|---|---|
| 40 | <2.4e-4 | <2.4e-4 | <2.4e-4 | <2.4e-4 |
| 60 | <2.4e-4 | <2.4e-4 | <2.4e-4 | <2.4e-4 |
| 70 | 8.14e-5 | 8.14e-5 | <2.4e-4 | <2.4e-4 |
| 80 | 1.95e-3 | 4.48e-3 | 1.63e-4 | 8.14e-5 |
| 90 | 2.87e-2 | 3.04e-2 | 7.81e-3 | 8.87e-3 |
| 100 | 1.07e-1 | 9.77e-2 | 5.30e-2 | 4.98e-2 |

`<x` means zero errors were counted, so x is the 95% upper bound (3/N), not a measured BER.

**Generalization** (mean log10 BER, controllers tuned on the training scenarios only):

| Receiver | Train | Unseen test |
|---|---|---|
| Fixed | -3.078 | -3.012 |
| Manual | -3.019 | -2.717 |
| Rule-based | -3.443 | -3.205 |
| PSO | -3.452 | -3.207 |

### What the results show

- Adaptation clearly helps when the channel drifts: BER dropped by about 12x in the noise step (S1) and about 5x in the dispersion ramp (S2). At 80 km the BER fell from 1.95e-3 (fixed) to 8e-5 (PSO).
- The advantage carries over to unseen scenarios but shrinks (about 0.37 decades on the training set, about 0.20 on the test set).
- The manually tuned receiver is optimal only at its commissioning point and can be worse than the fixed one when conditions move.
- PSO and the rule-based controller end up very close, but PSO needs more evaluations. For a problem with only three parameters the simple rule-based controller is already enough.
- In S6 (small, fast oscillations) adaptation brought no gain, and PSO spent 428 evaluations for nothing.

## Limitations

- In S3 and S4 no receiver returned below the BER target. The link is limited by received power and noise there, which retuning cannot fix.
- Only second-order dispersion, a chirp-free source and no nonlinearity or PMD are modelled.
- Monitoring is training-aided: the receiver knows the PRBS pattern (like a BERT). BER is counted; the Q-based BER is only an estimate.
- Sampling-clock offset (skew) was added as a modelled effect (a fractional delay of the received signal). Without it the fixed receiver was already near the optimum and there was little for the controller to gain.
- PSO optimises on the last received block, so its result is slightly optimistic. The runs use a single noise realisation per scenario; repeating over several seeds would give the variability.
- Results above are from the quick run; the full run (`FAST = false`) uses twice the bits per window.

## Files

- `optical_adaptive_receiver.m` - the whole simulation (script + local functions)
- `results_log.txt` - printed output of the run
- `block_diagram.png` - system block diagram
- `figures/` - plots produced by the script
