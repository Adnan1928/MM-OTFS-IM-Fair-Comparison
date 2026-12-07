# OTFS vs. DM-OTFS-IM vs. MM-OTFS-IM at Equal Spectral Efficiency

MATLAB Live Script that compares three delay-Doppler (DD) schemes with all resources active:

- **OTFS**: one symbol on every DD resource block (DDRB).
- **DM-OTFS-IM**: dual-mode index modulation; two disjoint constellations (modes), the mode pattern carries index bits.
- **MM-OTFS-IM**: multi-mode index modulation; three modes.

The comparison is made at the **same spectral efficiency (SE)**, the **same energy per bit** and with the **same receiver**. It reports the SE, the minimum Euclidean distance (including index errors), the number of nearest neighbours and the BER over a realistic 3GPP TDL channel at 500 km/h.

## Why a fair comparison?

Index-modulation schemes are often compared with baselines that carry a different number of bits, or with baselines whose constellations are not well designed. Part of the reported gain then comes from the comparison conditions, not from the scheme. Here:

| Condition | How it is matched |
|---|---|
| Rate | Same number of bits per group of n = 16 DDRBs (fixed-length LUT, floor of the index bits) |
| Energy | Unit average energy per DDRB for every codebook, so E_b = 1/SE is equal |
| Channel | Same TDL realization for all schemes in every frame |
| Receiver | Same full-frame LMMSE equalizer and the same exact LUT minimum-distance detector |
| Design | Every scheme in the strongest design found for it (see below) |

## Spectral efficiency

A group of n DDRBs carries b = b_I + b_S bits (index plus symbol bits):

$$\eta = \frac{b_{\rm I} + b_{\rm S}}{n}\ \ \textrm{bit/DDRB}$$

$$\eta_{\rm OTFS,RM} = \frac{1}{n}\sum_k c_k \log_2 M_k$$

$$\eta_{\rm DM} = \frac{1}{n}\left(\left\lfloor \log_2 \binom{n}{n_1} \right\rfloor + n_1\log_2 M_1 + (n-n_1)\log_2 M_2\right)$$

$$\eta_{\rm MM} = \frac{1}{n}\left(\left\lfloor \log_2 \frac{n!}{\prod_\kappa n_\kappa!} \right\rfloor + \sum_\kappa n_\kappa \log_2 M_\kappa\right)$$

Rate-matched OTFS (RM) mixes two constellations in fixed positions to reach a non-integer SE. IM schemes use L = 2^b_I of the valid patterns to match the SE.

## Design rules

**Max-min power allocation** (rate-matched OTFS and mixed-order MM): every constellation gets the same intra-mode minimum distance,

$$E_k \propto \frac{1}{d_{{\rm intra},k}},\qquad \frac{1}{n}\sum_k c_k E_k = 1$$

**Minimum distance including index errors**:

$$d_{\min}^2 = \min\left( \min_\kappa d_{{\rm intra},\kappa},\ \min_{\lambda\neq\lambda'} \sum_i d_{\rm inter}\big(p_i^{(\lambda)}, p_i^{(\lambda')}\big) \right)$$

**Pattern selection**

- DM: greedy max-min pattern distance.
- MM: distance-based selection (lexicode); any two selected patterns satisfy

$$\sum_i d_{\rm inter}\big(p_i^{(\lambda)}, p_i^{(\lambda')}\big) \ge \min_\kappa d_{{\rm intra},\kappa}$$

so an index error is never closer than a symbol error. This works for MM because the number of valid patterns, n!/∏n_κ! (2–5 million for n = 16), is far larger than the number used. With two modes, DM has at most 12,870 patterns, and the same rule cannot keep enough of them.

**Nearest neighbours**: at equal d_min, the average number K of codewords at d_min decides; the group error rate at high SNR is about

$$P_{\rm g} \approx K\, Q\!\left(\sqrt{d_{\min}^2/(2N_0)}\right)$$

## Fair points and codebooks (n = 16)

### SE = 1.8125 bit/DDRB (29 bits per group)

| Scheme | Modes (order, rotation, energy per DDRB, DDRBs) | b_I | L | d_min² | K |
|---|---|:-:|:-:|:-:|:-:|
| OTFS, rate-matched, power-allocated | QPSK, E = 1.103, ×13; BPSK 0°, E = 0.552, ×3 | 0 | 1 | 2.21 | 29 |
| DM-OTFS-IM [8 8] | BPSK 0°, ×8; BPSK 90°, ×8 | 13 | 8192 | 4.00 | 234 |
| MM-OTFS-IM [6 5 5] | BPSK 0°, ×6; BPSK 60°, ×5; BPSK 120°, ×5 | 13 | 8192 | 4.00 | 53 |

### SE = 2.25 bit/DDRB (36 bits per group)

| Scheme | Modes (order, rotation, energy per DDRB, DDRBs) | b_I | L | d_min² | K |
|---|---|:-:|:-:|:-:|:-:|
| OTFS, rate-matched, power-allocated | 16QAM, E = 3.333, ×2; QPSK, E = 0.667, ×14 | 0 | 1 | 1.33 | 34 |
| DM-OTFS-IM [8 8] | QPSK 0°, ×8; QPSK 45°, ×8 | 4 | 16 | 2.00 | 32 |
| MM-OTFS-IM [4 6 6] | QPSK, E = 1.6, ×4; BPSK 0°, E = 0.8, ×6; BPSK 90°, E = 0.8, ×6 | 16 | 65536 | 3.20 | 319 |

QPSK points lie at 45° + k·90°. The MM codebook at 2.25 bit/DDRB has the largest d_min but also ten times more nearest neighbours than DM. Its detector searches 65,536 patterns (about L·n additions per group) and needs a stored pattern table, against 16 patterns for DM.

![SE versus group size](figures/se.png)

![Minimum distance and nearest neighbours](figures/dmin_K.png)

## Simulation setup

| Parameter | Value |
|---|---|
| Frame | M = N = 16, Δf = 15 kHz, zero padding |
| Channel | 3GPP TR 38.901 TDL-C (TDL-A/B selectable), DS = 300 ns, Rayleigh taps, Jakes Doppler (sum of sinusoids), fractional delays, new realization per frame |
| Mobility | 500 km/h at 5 GHz |
| CSI | Perfect |
| Equalizer | Full-frame LMMSE, z = (H^H H + N_0 I)^{-1} H^H r |
| Detector | Exact LUT minimum distance on each equalized group (equals exhaustive LUT search) |
| SNR | E_b/N_0 |
| Monte Carlo | Adaptive: at least 200 bit errors per scheme and SNR (100 to 4000 frames) |

## BER results

![BER at the fair points](figures/ber.png)

E_b/N_0 needed for a given BER (log-linear interpolation; points with fewer than 20 bit errors are not used):

| SE | Scheme | d_min² | K | BER 10⁻³ | BER 10⁻⁴ |
|---|---|:-:|:-:|:-:|:-:|
| 1.8125 | OTFS, power-allocated | 2.21 | 29 | **13.5 dB** | 16.8 dB |
| 1.8125 | DM-OTFS-IM [8 8] | 4.00 | 234 | 14.0 dB | 16.8 dB |
| 1.8125 | MM-OTFS-IM [6 5 5] | 4.00 | 53 | 13.6 dB | **15.9 dB** |
| 2.25 | OTFS, power-allocated | 1.33 | 34 | 16.2 dB | > 20 dB |
| 2.25 | DM-OTFS-IM [8 8] | 2.00 | 32 | **14.1 dB** | **16.9 dB** |
| 2.25 | MM-OTFS-IM [4 6 6] | 3.20 | 319 | 15.1 dB | 17.3 dB |

**SE = 1.8125 bit/DDRB.** OTFS has the lowest BER below about 12 dB, because an index error flips several index bits. At 10⁻³ the three schemes are within 0.5 dB. At 10⁻⁴, MM-OTFS-IM needs about 0.9 dB less than OTFS and DM-OTFS-IM: it has the same d_min as DM but 4.4 times fewer nearest neighbours, and a larger d_min than OTFS.

**SE = 2.25 bit/DDRB.** DM-OTFS-IM is best. MM-OTFS-IM is about 1 dB behind at 10⁻³ and 0.5 dB behind at 10⁻⁴: its larger d_min (3.2 against 2.0) does not yet compensate for its ten times larger K in the simulated range. Both IM schemes clearly outperform power-allocated OTFS at high SNR.

**Summary.** With distance-based pattern selection, MM-OTFS-IM matches or beats the best OTFS and DM designs at 1.8125 bit/DDRB, but at 2.25 bit/DDRB a well-designed DM-OTFS-IM remains better. Equal SE alone does not decide the comparison: the minimum distance including index errors and the number of nearest neighbours do.

Run: TDL-C, 500 km/h, 100 to 4000 frames per SNR (at least 200 bit errors per scheme where possible).

## How to run

1. Open MATLAB (R2021a or later, Communications Toolbox) in this folder.
2. Open `OTFS_DM_MM_FairComparison.mlx` and run it. `OTFS_DM_MM_FairComparison_source.m` is the same code as plain text.
3. Settings are in Section 1 (fair points, channel, SNR range, Monte Carlo limits). Set `P.runBER = false` for the SE and distance analysis only (about one minute), and `P.exportFigs = true` to save the figures in `figures/`.

## Files

| File | Purpose |
|---|---|
| `OTFS_DM_MM_FairComparison.mlx` | Live Script: SE, codebook design, d_min and K, BER |
| `mm_functions/mm_buildStructCB.m` | Codebook builder (power allocation, pattern selection, d_min) |
| `mm_functions/mm_selectPatternsDist.m` | Distance-based pattern selection (lexicode) |
| `mm_functions/mm_neighbors.m` | Average number of nearest neighbours |
| `mm_functions/mm_detectStruct.m` | Exact LUT minimum-distance detector |
| `mm_functions/mm_genTDLChannel.m`, `mm_tdlProfile.m`, `mm_guardLength.m` | Time-varying TDL channel |
| `mm_functions/mm_otfsModMatrix.m` | OTFS modulator with zero padding |
| other `mm_functions` | Bit mapping, pattern ranking, noise variance |
