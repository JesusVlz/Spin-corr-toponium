// Automated validation suite for TopThreshold models (0, 1, 2, 3) in
// photon-induced t-tbar production (requires patched PYTHIA 8.318):
//   1. pp: g gamma -> t tbar (code 607, pure colour octet suppression)
//   2. gamma p: direct gamma g -> t tbar (code 617, pure colour octet)
//   3. pp: gamma gamma -> t tbar (code 606, pure colour singlet, incl. mHatMin=0)
//   4. gamma gamma collider: monochromatic below-threshold eta_t(1S) at 343.2 GeV
//   5. 1S0 pseudoscalar dilepton spin entanglement (<cos theta_ll> -> +1/3)

#include "Pythia8/Pythia.h"
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

using namespace Pythia8;

static string resolveXmlDir() {
  const char* env = std::getenv("PYTHIA8DATA");
  if (env && std::string(env).size() > 0) return std::string(env);
#ifdef PYTHIA8_XMLDIR
  return std::string(PYTHIA8_XMLDIR);
#else
  return "../share/Pythia8/xmldoc";
#endif
}

static void configureQuietFast(Pythia& pythia, int seed) {
  pythia.readString("PartonLevel:ISR = off");
  pythia.readString("PartonLevel:FSR = off");
  pythia.readString("PartonLevel:MPI = off");
  pythia.readString("HadronLevel:all = off");
  pythia.readString("Init:showProcesses = off");
  pythia.readString("Init:showChangedSettings = off");
  pythia.readString("Init:showChangedParticleData = off");
  pythia.readString("Next:numberCount = 0");
  pythia.readString("Next:numberShowInfo = 0");
  pythia.readString("Next:numberShowProcess = 0");
  pythia.readString("Next:numberShowEvent = 0");
  pythia.readString("Print:quiet = on");
  pythia.readString("Random:setSeed = on");
  pythia.settings.mode("Random:seed", seed);
}

static void configureTopThreshold(Pythia& pythia, int model,
  double gammaG = 0.10, bool pseudoscalar = false) {
  pythia.settings.mode("TopThreshold:model", model);
  pythia.particleData.m0(6, 172.5);
  pythia.readString("6:doForceWidth = true");
  pythia.particleData.mWidth(6, 1.34);
  pythia.settings.parm("TopThreshold:tWidthGreen", gammaG);
  pythia.readString("TopThreshold:thrRegion = 10.");
  pythia.readString("TopThreshold:alphasOrder = 2");
  pythia.readString("TopThreshold:alphasValue = 0.118");
  pythia.settings.flag("TopThreshold:pseudoscalar", pseudoscalar);
}

int main() {
  const string xmlDir = resolveXmlDir();
  int nFail = 0;
  auto check = [&](bool cond, const string& msg) {
    cout << (cond ? " [PASS] " : " [FAIL] ") << msg << endl;
    if (!cond) ++nFail;
  };

  cout << "====================================================================\n"
       << " PYTHIA 8.318 Photon-Induced TopThreshold Validation Suite\n"
       << "====================================================================\n";

  // 1. pp -> g gamma -> t tbar (code 607, pure octet)
  cout << "\n--- Test 1: pp g gamma -> t tbar (code 607, models 0..3) ---\n";
  double sig607[4] = {}, sig607ENeg[4] = {};
  bool col607Ok = true;
  for (int m = 0; m < 4; ++m) {
    Pythia pythia(xmlDir, false);
    pythia.readString("PDF:pSet = 13");
    pythia.readString("Top:ggm2ttbar = on");
    pythia.readString("Beams:eCM = 13000.");
    pythia.readString("PhaseSpace:mHatMin = 300.");
    pythia.readString("PhaseSpace:mHatMax = 400.");
    configureTopThreshold(pythia, m, (m == 2) ? 1.34 : 0.10);
    configureQuietFast(pythia, 10 + m);
    if (!pythia.init()) { col607Ok = false; continue; }

    double wtSum = 0., wtENeg = 0.;
    for (int i = 0; i < 12000; ++i) {
      if (!pythia.next()) continue;
      if (pythia.info.code() != 607 || pythia.info.toponiumSingletFrac != 0.)
        col607Ok = false;
      int col5 = pythia.process[5].col(), acol6 = pythia.process[6].acol();
      if (col5 == 0 || col5 == acol6) col607Ok = false;
      double wt = pythia.info.weight();
      wtSum += wt;
      if (pythia.info.toponiumE < 0.) wtENeg += wt;
    }
    sig607[m] = 1e12 * pythia.info.sigmaGen();
    sig607ENeg[m] = (wtSum > 0.) ? sig607[m] * (wtENeg / wtSum) : 0.;
    cout << "   model = " << m << " : sigma(300-400) = " << fixed
         << setprecision(2) << sig607[m] << " fb, sigma(E<0) = "
         << sig607ENeg[m] << " fb\n";
  }
  check(col607Ok, "Code 607 colour-octet topology and singletFrac == 0");
  check(sig607[1] < 0.95 * sig607[0] && sig607[3] < 0.95 * sig607[0],
    "Repulsive octet threshold suppression in models 1 & 3 (< 0.95 * Born)");
  check(sig607ENeg[0] == 0. && sig607ENeg[1] == 0. && sig607ENeg[3] > 0.,
    "Below-threshold (E < 0) off-shell events populated only in models >= 2");

  // 2. Direct gamma + p -> t tbar (code 617)
  cout << "\n--- Test 2: direct gamma p -> t tbar (code 617, sqrt(s) = 2 TeV) ---\n";
  double sig617[2] = {};
  bool code617Ok = true;
  for (int idx = 0; idx < 2; ++idx) {
    int m = (idx == 0) ? 0 : 3;
    Pythia pythia(xmlDir, false);
    pythia.readString("Beams:idA = 22");
    pythia.readString("Beams:idB = 2212");
    pythia.readString("Beams:eCM = 2000.");
    pythia.readString("Photon:ProcessType = 3");
    pythia.readString("Top:ggm2ttbar = on");
    pythia.readString("PhaseSpace:mHatMin = 300.");
    pythia.readString("PhaseSpace:mHatMax = 400.");
    configureTopThreshold(pythia, m, 0.10);
    configureQuietFast(pythia, 20 + m);
    if (!pythia.init()) { code617Ok = false; continue; }
    for (int i = 0; i < 8000; ++i) {
      if (!pythia.next()) continue;
      if (pythia.info.code() != 617) code617Ok = false;
    }
    sig617[idx] = 1e9 * pythia.info.sigmaGen();
    cout << "   model = " << m << " : sigma(300-400) = " << setprecision(4)
         << sig617[idx] << " pb\n";
  }
  check(code617Ok && sig617[1] < 0.95 * sig617[0],
    "Code 617 (direct gamma g -> t tbar) initialized and suppressed near threshold");

  // 3. pp -> gamma gamma -> t tbar (code 606, pure singlet, incl. mHatMin = 0)
  cout << "\n--- Test 3: pp gamma gamma -> t tbar (code 606, models 0..3) ---\n";
  double sig606[4] = {}, sig606ENeg[4] = {};
  bool col606Ok = true;
  for (int m = 0; m < 4; ++m) {
    Pythia pythia(xmlDir, false);
    pythia.readString("PDF:pSet = 13");
    pythia.readString("Top:gmgm2ttbar = on");
    pythia.readString("Beams:eCM = 13000.");
    if (m == 3) pythia.readString("PhaseSpace:mHatMin = 0.");
    else        pythia.readString("PhaseSpace:mHatMin = 300.");
    pythia.readString("PhaseSpace:mHatMax = 400.");
    configureTopThreshold(pythia, m, (m == 2) ? 1.34 : 0.10);
    configureQuietFast(pythia, 30 + m);
    if (!pythia.init()) { col606Ok = false; continue; }

    double wtSum = 0., wtENeg = 0.;
    for (int i = 0; i < 12000; ++i) {
      if (!pythia.next()) continue;
      if (pythia.info.code() != 606 || pythia.info.toponiumSingletFrac != 1.)
        col606Ok = false;
      int col5 = pythia.process[5].col(), acol6 = pythia.process[6].acol();
      if (col5 == 0 || col5 != acol6) col606Ok = false;
      double wt = pythia.info.weight();
      wtSum += wt;
      if (pythia.info.toponiumE < 0.) wtENeg += wt;
    }
    sig606[m] = 1e12 * pythia.info.sigmaGen();
    sig606ENeg[m] = (wtSum > 0.) ? sig606[m] * (wtENeg / wtSum) : 0.;
    cout << "   model = " << m << " : sigma(<=400) = " << setprecision(4)
         << sig606[m] << " fb, sigma(E<0) = " << sig606ENeg[m] << " fb\n";
  }
  check(col606Ok, "Code 606 colour-singlet topology and singletFrac == 1");
  check(sig606[1] > 1.8 * sig606[0] && sig606[3] > 2.0 * sig606[0]
    && sig606ENeg[3] > 0.05,
    "Strong attractive singlet enhancement (> 2x Born) and eta_t(1S) E<0 yield with mHatMin=0");

  // 4. Pointlike gamma gamma collider below threshold at sqrt(s) = 343.2 GeV
  cout << "\n--- Test 4: pointlike gamma gamma collider at sqrt(s) = 343.2 GeV ---\n";
  {
    Pythia pythia(xmlDir, false);
    pythia.readString("Beams:idA = 22");
    pythia.readString("Beams:idB = 22");
    pythia.readString("Beams:eCM = 343.2");
    pythia.readString("Photon:ProcessType = 4");
    pythia.readString("Top:gmgm2ttbar = on");
    configureTopThreshold(pythia, 3, 0.10, true);
    configureQuietFast(pythia, 40);
    bool ok = pythia.init();
    int nAcc = 0;
    bool offShellOk = true;
    for (int i = 0; ok && i < 2000; ++i) {
      if (!pythia.next()) continue;
      ++nAcc;
      if (pythia.process[5].m() + pythia.process[6].m() >= 343.2)
        offShellOk = false;
    }
    double sigPb = ok ? 1e9 * pythia.info.sigmaGen() : 0.;
    cout << "   sqrt(s_gmgm) = 343.2 GeV : accepted = " << nAcc
         << ", sigma = " << setprecision(4) << sigPb << " pb\n";
    check(ok && nAcc == 2000 && offShellOk && sigPb > 0.5,
      "Monochromatic gamma gamma below nominal 2*m_t produces off-shell eta_t(1S)");
  }

  // 5. 1S0 pseudoscalar dilepton spin entanglement in gamma gamma -> t tbar
  cout << "\n--- Test 5: 1S0 pseudoscalar dilepton spin correlations ---\n";
  double meanCos[2] = {};
  for (int iPS = 0; iPS < 2; ++iPS) {
    Pythia pythia(xmlDir, false);
    pythia.readString("PDF:pSet = 13");
    pythia.readString("Top:gmgm2ttbar = on");
    pythia.readString("Beams:eCM = 13000.");
    pythia.readString("PhaseSpace:mHatMin = 338.");
    pythia.readString("PhaseSpace:mHatMax = 350.");
    pythia.readString("6:onMode = off");
    pythia.readString("6:onIfAll = 24 5");
    pythia.readString("24:onMode = off");
    pythia.readString("24:onIfAny = 11 13");
    configureTopThreshold(pythia, 3, 0.10, iPS == 1);
    configureQuietFast(pythia, 50 + iPS);
    if (!pythia.init()) continue;

    double cSum = 0., wSum = 0.;
    for (int i = 0; i < 6000; ++i) {
      if (!pythia.next()) continue;
      int iT = (pythia.process[5].id() == 6) ? 5 : 6;
      int iTb = 11 - iT, iLp = 0, iLm = 0;
      for (int k = 7; k < pythia.process.size(); ++k) {
        int id = pythia.process[k].id();
        if (id == -11 || id == -13) iLp = k;
        if (id ==  11 || id ==  13) iLm = k;
      }
      if (!iLp || !iLm) continue;
      Vec4 pTT = pythia.process[iT].p() + pythia.process[iTb].p();
      Vec4 pT = pythia.process[iT].p(), pTb = pythia.process[iTb].p();
      Vec4 pLp = pythia.process[iLp].p(), pLm = pythia.process[iLm].p();
      RotBstMatrix toTT;
      toTT.bstback(pTT);
      pT.rotbst(toTT);  pTb.rotbst(toTT);
      pLp.rotbst(toTT); pLm.rotbst(toTT);
      pLp.bstback(pT);  pLm.bstback(pTb);
      double c = (pLp.px()*pLm.px() + pLp.py()*pLm.py() + pLp.pz()*pLm.pz())
               / (pLp.pAbs() * pLm.pAbs());
      double wt = pythia.info.weight();
      cSum += wt * c;
      wSum += wt;
    }
    meanCos[iPS] = (wSum > 0.) ? cSum / wSum : 0.;
    cout << "   pseudoscalar = " << (iPS ? "on " : "off")
         << " : <cos(theta_l+l-)> = " << setprecision(4) << meanCos[iPS] << "\n";
  }
  check(std::abs(meanCos[0]) < 0.06 && meanCos[1] > 0.24,
    "1S0 pseudoscalar entanglement shifts <cos(theta_l+l-)> from ~0 to ~+1/3");

  cout << "\n====================================================================\n";
  if (nFail == 0) {
    cout << " ALL PHOTON-INDUCED TOPTHRESHOLD TESTS PASSED.\n";
    return 0;
  }
  cout << " FAILED TESTS: " << nFail << "\n";
  return 1;
}
