# FM Modulation and Demodulation Using MATLAB (TE222)

Software simulation (Route A) of a single-tone Frequency Modulation (FM) transmitter, ideal channel, and numerical frequency-discriminator receiver in MATLAB / MATLAB Mobile, including a controlled comparison between Narrowband FM (NBFM) and Wideband FM (WBFM).

## Course & Team
- **Course:** TE222 – Introduction to Communication Engineering (Taibah University)
- **Instructor:** Dr. Abdullah Zaman
- **Authors:** Ahmed Mohammed Alhusayni (4405582), Malik Aloufi (4502165)

## Key Parameters
- Message: $f_m = 1\text{ kHz}$, $A_m = 1\text{ V}$
- Carrier: $f_c = 20\text{ kHz}$, $A_c = 1\text{ V}$
- Sampling: $F_s = 1\text{ MHz}$, duration $T = 10\text{ ms}$ ($N = 10{,}000$ samples)

## Summary of Results
| Metric | NBFM ($k_f = 250\text{ Hz/V}$) | WBFM ($k_f = 6000\text{ Hz/V}$) |
| :--- | :---: | :---: |
| Modulation Index ($\beta$) | 0.25 | 6.00 |
| Frequency Deviation ($\Delta f$) | 250 Hz | 6,000 Hz |
| Carson Bandwidth ($B_T$) | 2.5 kHz | 14 kHz |
| Power in Carson Band | 99.99% | 99.26% |
| Demodulation RMSE | 0.005581 V | 0.005766 V |
| Average Power ($R = 1\,\Omega$) | 0.500 W | 0.500 W |

- WBFM carrier spectral line matches the Bessel prediction $A_c|J_0(\beta)|/2 = 0.075323\text{ V}$.

## Repository Files
- `FM_Step_1.m` — MATLAB simulation script (time-domain, demodulation, FFT spectrum, NBFM vs. WBFM comparison)
- `FM_Project_Report.pdf` — Full technical report
- Presentation slides (`FM_Presentation_Unsplash_Backgrou...`)
