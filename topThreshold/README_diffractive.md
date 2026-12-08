# Hard-Diffractive $t\bar{t}$ Production (`gg` & `qg` Channels) with `TopThreshold`

Studies single hard-diffractive top-pair production ($p + p \to p' + X$, $\mathbb{P} + p \to t\bar{t} + X'$) in **stock PYTHIA 8.318** (`Diffraction:doHard = on`, H1 2006 Fit B LO Pomeron flux & PDF) combined with `TopThreshold` (`model = 0, 1, 2, 3`, `ggSingletFrac = 2/7`, `qqSingletFrac = 0`, `TopThreshold:pseudoscalar = on`).

## Physics Highlights (`13 TeV pp`, $\hat{m}_{t\bar{t}} \in [300, 400]\text{ GeV}$)

- **Dynamical Rapidity-Gap Survival ($S^2_{\text{MPI}}$)**: Comparing `Diffraction:sampleType = 4` (MPI-checked, `nMPI == 1` in $pp$) against `sampleType = 3` (PDF-only) gives $S^2_{\text{MPI}} \approx 5.6\%$, yielding $\sigma_{\text{diff}}(gg \to t\bar{t}, \text{Model 3}) \approx 922\text{ fb}$ ($+22\%$ over Born's $757\text{ fb}$; $2.03\times$ Born inside $335\text{--}355\text{ GeV}$) and $\sigma_{\text{diff}}(q\bar{q} \to t\bar{t}, \text{Model 3}) \approx 120\text{ fb}$ ($-13\%$ repulsive octet suppression).
- **Gluon–Gluon (`gg`) vs Quark–Gluon (`qg`) Initiators**: With backward ISR active inside the $\mathbb{P}p$ subsystem (`PartonLevel:ISR = on`):
  - **`Top:gg2ttbar` (`601`)**: `53.2%` $g(\mathbb{P}) + g(p)$ and **`40.7%` quark–gluon** (`31.2%` $g(\mathbb{P}) + q(p)$ and `9.5%` $q(\mathbb{P}) + g(p)$ via $t$-channel $q \to q g^*$), which **inherits the $2/7$ colour-singlet $^1S_0$ $\eta_t(1S)$ resonance peak** at $\approx 343.5\text{ GeV}$.
  - **`Top:qqbar2ttbar` (`602`)**: **`54.2%` quark–gluon** (`42.8%` $g(\mathbb{P}) + q(p)$ and `11.3%` $q(\mathbb{P}) + g(p)$ via $g \to q\bar{q}^*$) in a **pure colour-octet** state (`qqSingletFrac = 0`).
- **LHEF & `Info` Fixes in `main_diffractive_topThreshold_lhe.cc`**:
  - Reads `QRen(iDS)`, `alphaS(iDS)`, `mHat(iDS)`, and `#pdf` from subsystem `iDS = 1` (`DiffA`) or `2` (`DiffB`) after `Info::reassignDiffSystem(0, iDS)` clears slot `0`.
  - Exports standard hard-subprocess LHEF records starting from the `status == -21` partons so Delphes and `analysis/spin_corr.C` can ingest them directly.

## Build, Validate & Generate LHE Samples

```bash
# Run the 5-part automated validation suite:
make -j2 PYTHIA8=/path/to/pythia8318 test-diffractive

# Build LHE generator:
make -j2 PYTHIA8=/path/to/pythia8318 main_diffractive_topThreshold_lhe

# MPI-checked (sampleType=4) hard-diffractive gg+qqbar sample with Model 3 + 1S0 spin correlations:
./main_diffractive_topThreshold_lhe both 3 4 10000 1

# Fast PDF-only (sampleType=3) high-statistics sample:
./main_diffractive_topThreshold_lhe gg 3 3 50000 1
```
