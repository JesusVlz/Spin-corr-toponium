# Photon-Induced $t\bar{t}$ Production with `TopThreshold` (PYTHIA 8.318)

Extends PYTHIA 8.318's `TopThreshold` non-relativistic QCD Coulomb / Green's function framework (`model = 0, 1, 2, 3` and `TopThreshold:pseudoscalar`) to photon-induced top-pair processes:

- **`Top:ggm2ttbar` (codes `607` / `617`, $g\gamma / \gamma g \to t\bar{t}$)**: Pure colour-octet ($\mathbf{1} \otimes \mathbf{8} = \mathbf{8}$, `singletFrac = 0.0`). Forms no bound states and exhibits repulsive threshold suppression ($\approx -9\%$ across $300\text{--}400\text{ GeV}$ at 13 TeV $pp$).
- **`Top:gmgm2ttbar` (code `606`, $\gamma\gamma \to t\bar{t}$)**: Pure colour-singlet ($\mathbf{1} \otimes \mathbf{1} = \mathbf{1}$, `singletFrac = 1.0`) and $S$-wave $J^{PC} = 0^{-+}$ ($^1S_0$ $\eta_t$ by Landau–Yang). Exhibits a $2.14\times$ cross-section enhancement in $300\text{--}400\text{ GeV}$, a sharp $\eta_t(1S)$ peak at $\hat{m}_{t\bar{t}} \approx 343.2\text{ GeV}$ ($E_1 \approx -1.8\text{ GeV}$), and maximally entangled dilepton correlations ($\langle \cos\theta_{\ell^+\ell^-} \rangle \approx +1/3$).

## 1. Patch & Build PYTHIA 8.318

Apply [`patches/pythia8318-photon-topthreshold.patch`](patches/pythia8318-photon-topthreshold.patch) to a clean PYTHIA `8.318` source tree and recompile:

```bash
git -C /path/to/pythia8318 apply /path/to/Spin-corr-toponium/topThreshold/patches/pythia8318-photon-topthreshold.patch
make -C /path/to/pythia8318 -j4
```

## 2. Compile & Run Automated Validation Suite

```bash
make PYTHIA8=/path/to/pythia8318 test-photon
```

Runs 5 automated regimes (9 assertions): `pp` $g\gamma \to t\bar{t}$ (`607`), direct $\gamma p \to t\bar{t}$ (`617`), `pp` $\gamma\gamma \to t\bar{t}$ (`606`, including `PhaseSpace:mHatMin = 0`), monochromatic $\gamma\gamma$ below-threshold $\eta_t(1S)$ production at $\sqrt{s_{\gamma\gamma}} = 343.2\text{ GeV}$, and $^1S_0$ dilepton spin correlations.

## 3. Generate Dileptonic LHE Samples for `spin_corr.C`

```bash
make PYTHIA8=/path/to/pythia8318 main_photon_topThreshold_lhe

# Pure-singlet gamma gamma -> ttbar with Model 3 + 1S0 spin entanglement:
./main_photon_topThreshold_lhe gmgm 3 100000 1

# Pure-octet g gamma -> ttbar with Model 3:
./main_photon_topThreshold_lhe ggm 3 100000 0
```
