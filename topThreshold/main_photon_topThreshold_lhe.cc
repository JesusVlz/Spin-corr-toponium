// Generates parton-level dileptonic LHE samples for photon-induced ttbar
// production with the PYTHIA 8.318 TopThreshold framework (requires
// patches/pythia8318-photon-topthreshold.patch applied to PYTHIA 8.318):
//
//   - "ggm"  : Top:ggm2ttbar  (g gamma / gamma g -> t tbar, codes 607/617,
//              100% colour-octet, singletFrac = 0.0 -> repulsive suppression)
//   - "gmgm" : Top:gmgm2ttbar (gamma gamma -> t tbar, code 606,
//              100% colour-singlet, singletFrac = 1.0 -> strong eta_t(1S) peak
//              + 1S0 pseudoscalar 6-fermion spin entanglement)
//   - "both" : both Top:ggm2ttbar and Top:gmgm2ttbar enabled
//
// Usage:
//   ./main_photon_topThreshold_lhe <proc> <model> [nEvent] [pseudoscalar]
//     <proc>         : ggm | gmgm | both
//     <model>        : 0 (Born), 1 (Coulomb), 2 (Green unshifted), 3 (Green physical width)
//     [nEvent]       : default 50000
//     [pseudoscalar] : 0 or 1 (default: 1 for gmgm/both, 0 for ggm)

#include "Pythia8/Pythia.h"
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

int main(int argc, char* argv[]) {
  if (argc < 3) {
    cout << "Usage: " << argv[0]
         << " <ggm|gmgm|both> <model:0|1|2|3> [nEvent=50000] [pseudoscalar=auto]\n";
    return 1;
  }

  string procMode = argv[1];
  int topModel    = std::atoi(argv[2]);
  int nEvent      = (argc >= 4) ? std::atoi(argv[3]) : 50000;
  bool doPS       = (argc >= 5) ? (std::atoi(argv[4]) != 0)
                                : (procMode != "ggm");

  if (procMode != "ggm" && procMode != "gmgm" && procMode != "both") {
    cerr << "Error: <proc> must be 'ggm', 'gmgm', or 'both'.\n";
    return 1;
  }
  if (topModel < 0 || topModel > 3) {
    cerr << "Error: <model> must be 0, 1, 2, or 3.\n";
    return 1;
  }

  double mt              = 172.5;
  double gammat          = 1.34;
  double gammatGreen     = (topModel == 2) ? 1.34 : 0.10;
  double eCM             = 13000.;
  double thresholdRegion = 10.;
  int    alphasOrder     = 2;
  double alphasValue     = 0.118;

  string outFile = "events_" + procMode + "_topThreshold_model"
                 + std::to_string(topModel)
                 + (doPS ? "_ps1" : "_ps0") + ".lhe";

  Pythia pythia(resolveXmlDir(), false);

  // Built-in NNPDF2.3 QCD+QED LO (Monash default pSet = 13) includes photon PDF in pp:
  pythia.readString("PDF:pSet = 13");

  if (procMode == "ggm" || procMode == "both")
    pythia.readString("Top:ggm2ttbar = on");
  if (procMode == "gmgm" || procMode == "both")
    pythia.readString("Top:gmgm2ttbar = on");

  // Dileptonic top decays: t -> b W -> b (e/mu) nu, matching spin_corr.C.
  pythia.readString("6:onMode = off");
  pythia.readString("6:onIfAll = 24 5");
  pythia.readString("24:onMode = off");
  pythia.readString("24:onIfAny = 11 13");

  pythia.settings.parm("Beams:eCM", eCM);
  pythia.readString("PhaseSpace:mHatMin = 300.");
  pythia.readString("PhaseSpace:mHatMax = 400.");

  // TopThreshold configuration (PYTHIA 8.318).
  pythia.settings.mode("TopThreshold:model", topModel);
  pythia.particleData.m0(6, mt);
  pythia.readString("6:doForceWidth = true");
  pythia.particleData.mWidth(6, gammat);
  pythia.settings.parm("TopThreshold:tWidthGreen", gammatGreen);
  pythia.settings.parm("TopThreshold:thrRegion", thresholdRegion);
  pythia.settings.mode("TopThreshold:alphasOrder", alphasOrder);
  pythia.settings.parm("TopThreshold:alphasValue", alphasValue);
  pythia.settings.flag("TopThreshold:pseudoscalar", doPS);
  pythia.readString("TopThreshold:psEBeginDamp = 10.");
  pythia.readString("TopThreshold:psEEndDamp = 20.");

  // Parton-level hard process for LHE export.
  pythia.readString("PartonLevel:ISR = off");
  pythia.readString("PartonLevel:FSR = off");
  pythia.readString("PartonLevel:MPI = off");
  pythia.readString("HadronLevel:all = off");
  pythia.readString("Next:numberCount = 10000");

  if (!pythia.init()) {
    cerr << "Error: Pythia failed to initialize (did you apply "
            "patches/pythia8318-photon-topthreshold.patch to PYTHIA 8.318?).\n";
    return 1;
  }

  LHAupFromPYTHIA8 myLHA(&pythia.process, &pythia.info);
  myLHA.openLHEF(outFile.c_str());
  myLHA.setInit();
  myLHA.initLHEF();

  int nAccepted = 0;
  double wtSum = 0., wtENeg = 0., cosLLSum = 0., wtCosSum = 0.;

  for (int iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (!pythia.next()) continue;
    myLHA.setEvent();
    myLHA.eventLHEF();
    ++nAccepted;

    double wt = pythia.info.weight();
    wtSum += wt;
    if (pythia.info.toponiumE < 0.) wtENeg += wt;

    // Measure dilepton opening-angle cosine in parent t / tbar rest frames.
    int iTop = 0, iTbar = 0, iLepPlus = 0, iLepMinus = 0;
    for (int i = 5; i < pythia.process.size(); ++i) {
      int id = pythia.process[i].id();
      if (id == 6)  iTop  = i;
      if (id == -6) iTbar = i;
      if (id == -11 || id == -13) iLepPlus  = i;
      if (id ==  11 || id ==  13) iLepMinus = i;
    }
    if (iTop > 0 && iTbar > 0 && iLepPlus > 0 && iLepMinus > 0) {
      Vec4 pTT = pythia.process[iTop].p() + pythia.process[iTbar].p();
      Vec4 pT  = pythia.process[iTop].p();
      Vec4 pTb = pythia.process[iTbar].p();
      Vec4 pLp = pythia.process[iLepPlus].p();
      Vec4 pLm = pythia.process[iLepMinus].p();
      RotBstMatrix toTT;
      toTT.bstback(pTT);
      pT.rotbst(toTT);  pTb.rotbst(toTT);
      pLp.rotbst(toTT); pLm.rotbst(toTT);
      pLp.bstback(pT);
      pLm.bstback(pTb);
      double denom = pLp.pAbs() * pLm.pAbs();
      if (denom > 0.) {
        double c = (pLp.px()*pLm.px() + pLp.py()*pLm.py() + pLp.pz()*pLm.pz()) / denom;
        cosLLSum += wt * c;
        wtCosSum += wt;
      }
    }
  }

  pythia.stat();
  myLHA.updateSigma();
  myLHA.closeLHEF(true);

  double sigFb = 1e12 * pythia.info.sigmaGen();
  cout << fixed << setprecision(4)
       << "\n=== Photon-Induced TopThreshold Summary ===\n"
       << "  Process         : " << procMode << "\n"
       << "  Model           : " << topModel << " (pseudoscalar = " << (doPS ? "on" : "off") << ")\n"
       << "  Accepted events : " << nAccepted << " / " << nEvent << "\n"
       << "  sigma(dilep)    : " << sigFb << " fb\n"
       << "  Below-thr (E<0) : " << (wtSum > 0. ? 100. * wtENeg / wtSum : 0.) << " %\n"
       << "  <cos theta_ll>  : " << (wtCosSum > 0. ? cosLLSum / wtCosSum : 0.) << "\n"
       << "  Output LHE file : " << outFile << "\n";

  return 0;
}
