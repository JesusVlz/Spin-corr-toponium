// Automated validation suite for single hard-diffractive ttbar production
// (Diffraction:doHard = on) with PYTHIA 8.318 TopThreshold models:
//   1. Subsystem kinematics & shifted process record (mHat(iDS), process[9,10])
//   2. Hard-diffractive gg -> ttbar (601, ggSingletFrac = 2/7 vs 0 pitfall)
//   3. Post-ISR quark-gluon (qg) vs gluon-gluon (gg) (Pomeron, proton) initiators
//   4. Hard-diffractive qqbar -> ttbar (602, pure colour-octet suppression & qg split)
//   5. Dynamical pp MPI rapidity-gap survival (S^2) & 1S0 dilepton spin correlations

#include "Pythia8/Pythia.h"
#include <cmath>
#include <cstdio>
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

static void classifyDiffInitiators(const Event& event, int& idPom, int& idProt) {
  idPom = 0;
  idProt = 0;
  for (int k = 1; k < event.size(); ++k) {
    if (event[k].status() == -13) {
      int d1 = event[k].daughter1();
      if (d1 > 0 && d1 < event.size()) {
        if (event[k].id() == 990)          idPom  = event[d1].id();
        else if (event[k].idAbs() == 2212) idProt = event[d1].id();
      }
    }
  }
}

static void setupCommon(Pythia& pythia, int sampleType, int model,
  double ggSingletFrac, bool pseudoscalar, int seed) {
  pythia.readString("Beams:eCM = 13000.");
  pythia.readString("Diffraction:doHard = on");
  pythia.settings.mode("Diffraction:sampleType", sampleType);
  pythia.readString("SigmaDiffractive:PomFlux = 7");
  pythia.readString("PDF:PomSet = 6");

  pythia.settings.mode("TopThreshold:model", model);
  pythia.particleData.m0(6, 172.5);
  pythia.readString("6:doForceWidth = true");
  pythia.particleData.mWidth(6, 1.34);
  pythia.readString("TopThreshold:tWidthGreen = 0.10");
  pythia.readString("TopThreshold:thrRegion = 10.");
  pythia.readString("TopThreshold:alphasOrder = 2");
  pythia.readString("TopThreshold:alphasValue = 0.118");
  pythia.settings.parm("TopThreshold:ggSingletFrac", ggSingletFrac);
  pythia.readString("TopThreshold:qqSingletFrac = 0.0");
  pythia.settings.flag("TopThreshold:pseudoscalar", pseudoscalar);

  pythia.readString("PartonLevel:ISR = on");
  pythia.readString("PartonLevel:FSR = off");
  pythia.settings.flag("PartonLevel:MPI", sampleType == 4);
  pythia.readString("HadronLevel:all = off");
  pythia.readString("Print:quiet = on");
  pythia.readString("Random:setSeed = on");
  pythia.settings.mode("Random:seed", seed);
}

int main() {
  const string xmlDir = resolveXmlDir();
  const string mpiTmp = "tmp_test_harddiff.mpi";
  int nFail = 0;
  auto check = [&](bool cond, const string& msg) {
    cout << (cond ? " [PASS] " : " [FAIL] ") << msg << endl;
    if (!cond) ++nFail;
  };

  cout << "====================================================================\n"
       << " PYTHIA 8.318 Hard-Diffractive TopThreshold Validation Suite\n"
       << "====================================================================\n";

  // ------------------------------------------------------------------
  // Test 1 & 2 & 3: Hard-diffractive gg -> ttbar (601), mHat(iDS), gg vs qg
  // ------------------------------------------------------------------
  cout << "\n--- Tests 1-3: Hard-diffractive gg -> ttbar & post-ISR qg split ---\n";
  double sigGG[3] = {}; // [0]=Born, [1]=Model3(2/7), [2]=Model3(default 0)
  double fracENegGG3 = 0., fracQG_GG3 = 0., fracGPqP = 0., fracQPgp = 0.;
  bool recordOk = true;

  for (int idx = 0; idx < 3; ++idx) {
    int m = (idx == 0) ? 0 : 3;
    double sFrac = (idx == 2) ? 0.0 : (2. / 7.);
    Pythia pythia(xmlDir, false);
    pythia.readString("Top:gg2ttbar = on");
    pythia.readString("PhaseSpace:mHatMin = 335.");
    pythia.readString("PhaseSpace:mHatMax = 355.");
    setupCommon(pythia, 3, m, sFrac, idx == 1, 100 + idx);
    if (!pythia.init()) { recordOk = false; continue; }

    double wtSum = 0., wtENeg = 0., wtGP = 0., wtQP = 0.;
    for (int i = 0; i < 3000; ++i) {
      if (!pythia.next()) continue;
      bool dA = pythia.info.isHardDiffractiveA();
      bool dB = pythia.info.isHardDiffractiveB();
      if (dA == dB) recordOk = false; // strictly single hard diffraction
      int iDS = dA ? 1 : 2;
      double mH0 = pythia.info.mHat(0);
      double mHi = pythia.info.mHat(iDS);
      if (mH0 != 0. || mHi < 335. || mHi > 355.) recordOk = false;
      if (pythia.process.size() < 11
          || pythia.process[9].idAbs() != 6
          || pythia.process[10].idAbs() != 6) recordOk = false;

      double wt = pythia.info.weight();
      wtSum += wt;
      if (pythia.info.toponiumE < 0.) wtENeg += wt;

      int idPom = 0, idProt = 0;
      classifyDiffInitiators(pythia.event, idPom, idProt);
      bool gPom = (idPom == 21), gProt = (idProt == 21);
      if (gPom && !gProt) wtGP += wt;
      if (!gPom && gProt) wtQP += wt;
    }
    sigGG[idx] = 1e12 * pythia.info.sigmaGen();
    if (idx == 1 && wtSum > 0.) {
      fracENegGG3 = wtENeg / wtSum;
      fracGPqP    = wtGP / wtSum;
      fracQPgp    = wtQP / wtSum;
      fracQG_GG3  = fracGPqP + fracQPgp;
    }
    cout << "   cfg " << idx << " (model=" << m << ", singlet=" << fixed
         << setprecision(3) << sFrac << ") : sigma_diff(335-355) = "
         << setprecision(2) << sigGG[idx] << " fb\n";
  }
  cout << "   Model 3 (2/7) : E<0 = " << 100. * fracENegGG3
       << "%, post-ISR qg = " << 100. * fracQG_GG3
       << "% (g_Pom+q_p=" << 100. * fracGPqP
       << "%, q_Pom+g_p=" << 100. * fracQPgp << "%)\n";

  check(recordOk,
    "Single-diffractive Info::mHat(iDS) and shifted process[9,10] top-pair record verified");
  check(sigGG[1] > 1.80 * sigGG[0] && fracENegGG3 > 0.10,
    "Hard-diffractive gg -> ttbar (singlet=2/7) enhanced > 1.8x in 335-355 GeV with E<0 eta_t(1S)");
  check(sigGG[2] < 0.90 * sigGG[0],
    "Default ggSingletFrac=0 pitfall verified: suppresses gg -> ttbar below Born");
  check(fracQG_GG3 > 0.30 && fracGPqP > 2.0 * fracQPgp,
    "Post-ISR quark-gluon (qg) channel > 30% of diffractive gg -> ttbar with g(Pom)+q(p) dominance");

  // ------------------------------------------------------------------
  // Test 4: Hard-diffractive qqbar -> ttbar (602, pure octet & qg split)
  // ------------------------------------------------------------------
  cout << "\n--- Test 4: Hard-diffractive qqbar -> ttbar (code 602, pure octet) ---\n";
  double sigQQ[2] = {}, fracQG_QQ3 = 0.;
  for (int idx = 0; idx < 2; ++idx) {
    int m = (idx == 0) ? 0 : 3;
    Pythia pythia(xmlDir, false);
    pythia.readString("Top:qqbar2ttbar = on");
    pythia.readString("PhaseSpace:mHatMin = 335.");
    pythia.readString("PhaseSpace:mHatMax = 355.");
    setupCommon(pythia, 3, m, 0.0, false, 200 + idx);
    if (!pythia.init()) continue;

    double wtSum = 0., wtQG = 0.;
    for (int i = 0; i < 2500; ++i) {
      if (!pythia.next()) continue;
      double wt = pythia.info.weight();
      wtSum += wt;
      int idPom = 0, idProt = 0;
      classifyDiffInitiators(pythia.event, idPom, idProt);
      if ((idPom == 21) != (idProt == 21)) wtQG += wt;
    }
    sigQQ[idx] = 1e12 * pythia.info.sigmaGen();
    if (idx == 1 && wtSum > 0.) fracQG_QQ3 = wtQG / wtSum;
    cout << "   qqbar model = " << m << " : sigma_diff(335-355) = "
         << sigQQ[idx] << " fb\n";
  }
  cout << "   qqbar Model 3 post-ISR qg (g -> qqbar*) share = "
       << 100. * fracQG_QQ3 << "%\n";
  check(sigQQ[1] < 0.90 * sigQQ[0] && fracQG_QQ3 > 0.45,
    "Hard-diffractive qqbar -> ttbar suppressed (< 0.90 * Born) with > 45% post-ISR qg share");

  // ------------------------------------------------------------------
  // Test 5: MPI Rapidity-Gap Survival (S^2) & 1S0 Spin Correlations
  // ------------------------------------------------------------------
  cout << "\n--- Test 5: MPI gap survival (sampleType=4) & 1S0 spin correlations ---\n";
  double sigUnchk = 0., sigChk = 0.;
  for (int sType : {3, 4}) {
    Pythia pythia(xmlDir, false);
    pythia.readString("Top:gg2ttbar = on");
    pythia.readString("PhaseSpace:mHatMin = 300.");
    pythia.readString("PhaseSpace:mHatMax = 400.");
    setupCommon(pythia, sType, 3, 2. / 7., true, 300 + sType);
    if (sType == 4) {
      pythia.readString("MultipartonInteractions:reuseInit = 3");
      pythia.settings.word("MultipartonInteractions:initFile", mpiTmp);
    }
    if (!pythia.init()) continue;
    int nRun = (sType == 3) ? 2000 : 80;
    for (int i = 0; i < nRun; ++i) pythia.next();
    if (sType == 3) sigUnchk = 1e12 * pythia.info.sigmaGen();
    else            sigChk   = 1e12 * pythia.info.sigmaGen();
  }
  std::remove(mpiTmp.c_str());
  double S2 = (sigUnchk > 0.) ? sigChk / sigUnchk : 0.;
  cout << "   sigma(300-400) PDF-only = " << sigUnchk
       << " fb, MPI-checked = " << sigChk
       << " fb => S^2 = " << 100. * S2 << "%\n";
  check(S2 > 0.02 && S2 < 0.15,
    "Dynamical 13 TeV pp MPI rapidity-gap survival S^2 in expected [2%, 15%] window");

  // 1S0 spin correlation in pure-singlet hard-diffractive gg -> ttbar check
  double meanCos[2] = {};
  for (int iPS = 0; iPS < 2; ++iPS) {
    Pythia pythia(xmlDir, false);
    pythia.readString("Top:gg2ttbar = on");
    pythia.readString("PhaseSpace:mHatMin = 338.");
    pythia.readString("PhaseSpace:mHatMax = 348.");
    pythia.readString("6:onMode = off");
    pythia.readString("6:onIfAll = 24 5");
    pythia.readString("24:onMode = off");
    pythia.readString("24:onIfAny = 11 13");
    setupCommon(pythia, 3, 3, 2. / 7., iPS == 1, 400 + iPS);
    if (!pythia.init()) continue;
    double cSum = 0., wSum = 0.;
    for (int i = 0; i < 2500; ++i) {
      if (!pythia.next()) continue;
      int iT = 0, iTb = 0, iLp = 0, iLm = 0;
      for (int k = 5; k < pythia.process.size(); ++k) {
        int id = pythia.process[k].id();
        if (id == 6)  iT  = k;
        if (id == -6) iTb = k;
        if (id == -11 || id == -13) iLp = k;
        if (id ==  11 || id ==  13) iLm = k;
      }
      if (!iT || !iTb || !iLp || !iLm) continue;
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
  check(meanCos[1] - meanCos[0] > 0.22,
    "1S0 pseudoscalar decay entanglement preserved across PartonLevel::setupHardDiff");

  cout << "\n====================================================================\n";
  if (nFail == 0) {
    cout << " ALL HARD-DIFFRACTIVE TOPTHRESHOLD TESTS PASSED.\n";
    return 0;
  }
  cout << " FAILED TESTS: " << nFail << "\n";
  return 1;
}
