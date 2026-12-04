# FMCW Radar Simulation: Range and Velocity Estimation in MATLAB

MATLAB simulation of a 77 GHz FMCW (frequency-modulated continuous-wave) automotive radar. The radar parameters are **derived from system requirements** rather than taken from a table. The simulation then estimates the range and velocity of point targets with FFT processing and checks every result against the analytical formulas.

The project builds on my Digital Signal Processing coursework (DFT/FFT, spectral leakage, zero padding, windowing, aliasing) and applies it to a real sensing problem.

| What is checked | Expected (theory) | Simulated |
|---|---|---|
| Target at 50 m → beat frequency / FFT bin | 2.5 MHz / bin 50 | bin 50 → **50.00 m** |
| Target between bins (50.5 m), N = 240 | error ≤ 0.5 m, 3.9 dB loss | 50 m, **3.9 dB** loss |
| Same target, zero padded to 4096 | sub-bin accuracy | **50.51 m** |
| Target beyond R<sub>max</sub> (130 m) | false target at 2R<sub>max</sub> − R = 110 m | **110 m** |
| Three moving targets (R, v) | (30, +10), (60, −25), (85, 0) | (30, +9.9), (60, −25.1), (85, 0.0) |
| Target faster than v<sub>max</sub> (+60 m/s) | aliases to 60 − 2v<sub>max</sub> = −37.4 m/s | **−37.3 m/s** |

---

## 1. Parameters from requirements

| Requirement | Relation | Result |
|---|---|---|
| (design choice) | 76–81 GHz automotive band | f<sub>c</sub> = 77 GHz, λ = 3.9 mm |
| Range resolution ΔR ≤ 1 m | ΔR = c / 2B | **B = 150 MHz** |
| Max. velocity \|v\| ≤ 45 m/s | v<sub>max</sub> = λ / 4T<sub>c</sub> → T<sub>c</sub> ≤ 21.6 µs | **T<sub>c</sub> = 20 µs** |
| — | S = B / T<sub>c</sub> | **S = 7.5 MHz/µs** |
| Max. range R<sub>max</sub> ≥ 100 m | R<sub>max</sub> = f<sub>s</sub>c / 4S → f<sub>s</sub> ≥ 10 MHz | **f<sub>s</sub> = 12 MHz** |
| — | N = f<sub>s</sub>T<sub>c</sub> | **N = 240** samples per chirp |

Resulting performance: ΔR = 1 m, R<sub>max</sub> = 120 m, v<sub>max</sub> = ±48.7 m/s. The margins in T<sub>c</sub> and f<sub>s</sub> are deliberate; `radar_params.m` asserts that every requirement is met.

## 2. Signal model

The transmitted chirp is $\cos\big(2\pi(f_c t + \tfrac{S}{2}t^2)\big)$. The echo from a target at range $R$ is the same chirp delayed by $\tau = 2R/c$. Mixing the two and low-pass filtering leaves only the difference term, the **IF (beat) signal**:

$$x(t) = a\cos\big(2\pi S\tau\, t + 2\pi f_c\tau - \pi S\tau^2\big), \qquad f_b = S\tau = \frac{2SR}{c}$$

Range is therefore converted into a frequency: **every metre adds 50 kHz**, which is exactly one FFT bin. The simulation generates this IF signal directly at f<sub>s</sub> = 12 MHz. Sampling the 77 GHz carrier itself would need more than 150 GS/s and would not change what the ADC of a real radar sees. Target motion is included through R(t) = R<sub>0</sub> + vt, which produces the chirp-to-chirp phase rotation used for velocity estimation.

## 3. Stage 1: single target, range FFT

`stage1_range_single_target.m`

![Signal chain](results/01_signal_chain.png)

(a) The echo is a delayed copy of the chirp. The horizontal gap is the delay τ and the vertical gap is the beat frequency (the delay is exaggerated here for visibility). (b) For a 50 m target the IF signal is a pure 2.5 MHz tone. (c) A 240-point FFT puts the peak in bin 50 = 50 m.

![Edge cases](results/01_edge_cases.png)

- **(a) Between bins:** a target at 50.5 m spreads over bins 50 and 51 and loses 3.9 dB (scalloping, |sinc(0.5)|).
- **(b) Zero padding** to 4096 points locates the peak at 50.51 m. It interpolates the spectrum; it does **not** improve resolution (the main lobe width stays the same).
- **(c) Beyond R<sub>max</sub>:** a 130 m target gives a 6.5 MHz beat tone, above f<sub>s</sub>/2 = 6 MHz. It folds to 5.5 MHz and appears as a **false target at 110 m** with no warning. A real radar needs an anti-aliasing filter before the ADC.
- **(d) Accuracy:** the error is a ±0.5 m sawtooth with N = 240 and below 0.05 m with zero padding.

## 4. Stage 2: two targets, resolution and windowing

`stage2_resolution_windowing.m`

![Resolution and windowing](results/02_resolution_windowing.png)

Two echoes add **coherently**, so whether they appear as two peaks also depends on their relative phase, which is unknown in practice. The stage therefore uses random phases instead of one hand-picked example:

- **(a, b)** Averaged over 500 random phases: targets 1.2 m apart are separated with the rectangular window (≈3 dB dip) but merge with Hann. At 0.7 m they merge with both.
- **(c)** Single-shot probability of seeing two peaks: **always resolved from 1.6 m (rectangular) and 2.5 m (Hann)**. So c/2B = 1 m is the bin spacing, not a guarantee for every measurement.
- **(d)** The window trade-off works the other way for targets of very different strength. A −40 dB target 14.5 m from a strong one is **hidden** under the rectangular side lobes (−39 dB) but clearly **visible** with Hann (side lobes around −71 dB).

| Window | Always resolved from | Weak target | Surroundings |
|---|---|---|---|
| Rectangular | 1.6 m | −41.7 dB | −39.3 dB → hidden |
| Hann | 2.5 m | −40.1 dB | −70.8 dB → visible |

## 5. Stage 3: velocity, range–Doppler map

`stage3_range_doppler.m`

A frame of M = 128 chirps (2.56 ms) is processed with a **2-D FFT**: a range FFT inside each chirp (fast time), then a Doppler FFT across chirps (slow time). A moving target changes its range by vT<sub>c</sub> between chirps, so its phase rotates by 4πvT<sub>c</sub>/λ per chirp, and the Doppler FFT turns that rotation into a peak. Velocity resolution is λ/(2MT<sub>c</sub>) = 0.76 m/s.

![Range-Doppler](results/03_range_doppler.png)

- **(a)** Three targets (moving away, approaching, stationary) are detected at the correct range and within about 0.1 m/s of the true velocity, well inside one velocity bin (0.76 m/s).
- **(b)** A target at +60 m/s exceeds v<sub>max</sub> = 48.7 m/s. The phase rotation per chirp is more than π, so the target appears at **−37.3 m/s**, i.e. approaching instead of receding. This is the same aliasing as in Stage 1, in the slow-time dimension. Its range also reads 41 m instead of 40 m, because the Doppler shift 2v/λ = 31 kHz adds to the beat frequency (range–Doppler coupling).

| | True R | True v | Est. R | Est. v |
|---|---|---|---|---|
| Target 1 | 30 m | +10 m/s | 30 m | +9.89 m/s |
| Target 2 | 60 m | −25 m/s | 60 m | −25.11 m/s |
| Target 3 | 85 m | 0 m/s | 85 m | 0.00 m/s |
| Beyond v<sub>max</sub> | 40 m | +60 m/s | 41 m | −37.29 m/s |

## 6. Assumptions and limitations

This is a signal-processing simulation, not a full radar system model:

- **No radar equation:** received power, path loss, antenna gain and RCS are not modelled. Amplitudes are set directly and noise is white Gaussian with a chosen level, so no SNR or detection-range claims are made.
- Point targets with constant velocity, an ideal linear chirp, a single TX/RX channel (no angle estimation) and no idle time between chirps.
- The mixer and low-pass filter are ideal, and the anti-aliasing filter is left out on purpose to show the aliasing effect. ADC quantisation is not modelled.
- Detection uses a simple peak search instead of CFAR.

Possible extensions: CFAR detection, multiple RX antennas for angle-of-arrival, SNR from the radar equation, and chirp parameters for a longer-range mode.

## 7. How to run

```matlab
run_all            % runs stages 1-3, writes figures and CSV tables to results/
```

Tested with MATLAB R2024b. No toolboxes are required: the Hann window is written out in `window_vec.m`.

## Repository structure

```
radar_params.m                  requirements -> parameters (with checks)
fmcw_if.m                       IF signal model (any number of targets / chirps)
range_spectrum.m                range FFT with scaling and range axis
window_vec.m                    rectangular / Hann window
stage1_range_single_target.m    single target, edge cases
stage2_resolution_windowing.m   two targets, resolution, windowing
stage3_range_doppler.m          range-Doppler map, velocity aliasing
run_all.m
results/                        figures (.png) and result tables (.csv)
```

## Author

Yusuf Aydın, Control and Automation Engineering, Yıldız Technical University
