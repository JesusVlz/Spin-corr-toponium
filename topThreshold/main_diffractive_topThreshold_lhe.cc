// Generates hard-diffractive dileptonic ttbar LHE samples (pp -> p' + X,
// Pomeron + p -> t tbar + X') in PYTHIA 8.318 with TopThreshold models:
//
//   - "gg"    : Top:gg2ttbar    (code 601, ggSingletFrac = 2/7 -> 1S0 eta_t(1S)
//               peak + attractive enhancement; ~41% of post-ISR events arise
//               from quark-gluon q+g -> ttbar+q initiators carrying the peak)
//   - "qqbar" : Top:qqbar2ttbar (code 602, qqSingletFrac = 0.0 -> pure colour
//               octet suppression; ~54% of post-ISR events arise from q+g
//               initiators via g -> q qbar* in a pure octet state)
//   - "both"  : both Top:gg2ttbar and Top:qqbar2ttbar enabled
//
// Properly handles PYTHIA 8 Hard Diffraction quirks during LHEF export:
//   1. Reads QRen(iDS), alphaEM(iDS), alphaS(iDS), mHat(iDS), and PDF info from
//      diffractive subsystem index iDS = 1 (DiffA) or 2 (DiffB) after
//      Info::reassignDiffSystem(0, iDS) zeros slot 0.
//   2. Exports clean, standard LHEF 1.0 records starting from the hard
//      status == -21 partons (indices 7..end of pythia.process) so Delphes /
//      Pythia8 / spin_corr.C can read the LHE file directly without choking on
//      intermediate PDG codes 9902210 (p_diffr) or 990 (Pomeron).
//
// Usage:
//   ./main_diffractive_topThreshold_lhe <gg|qqbar|both> <model:0..3> [sampleType:3|4] [nEvent] [pseudoscalar]
//     sampleType = 3 : exclusive diffractive, PDF-only (MPI-unchecked, fast)
//     sampleType = 4 : exclusive diffractive, MPI-checked (gap survival S^2 ~ 5.6%)

#include "Pythia8/Pythia.h"
#include <cstdlib>
#include <fstream>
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

// Custom LHAup writer that reads scales/PDFs from diffractive subsystem iDS
// and writes the standard hard-subprocess record (from status == -21 onward).
class LHAupHardDiff : public LHAupFromPYTHIA8 {
public:
  LHAupHardDiff(Event* procIn, const Info* infoIn)
    : LHAupFromPYTHIA8(procIn, infoIn), proc_(procIn), info_(infoIn) {}

  bool setEvent(int = 0) {
    int iDS = info_->isHardDiffractiveA() ? 1
            : (info_->isHardDiffractiveB() ? 2 : 0);

    setProcess(9999, info_->weight(), info_->QRen(iDS),
               info_->alphaEM(iDS), info_->alphaS(iDS));

    // Locate first incoming hard-subprocess parton (status == -21).
    int iBeg = 3;
    for (int i = 3; i < proc_->size(); ++i) {
      if ((*proc_)[i].status() == -21) { iBeg = i; break; }
    }
    int offset = iBeg - 1;

    for (int i = iBeg; i < proc_->size(); ++i) {
      const Particle& pt = (*proc_)[i];
      int st = pt.status();
      int istup = (st == -21) ? -1 : ((st < 0) ? 2 : 1);
      int m1 = (st == -21) ? 0 : std::max(0, pt.mother1() - offset);
      int m2 = (st == -21) ? 0 : std::max(0, pt.mother2() - offset);
      addParticle(pt.id(), istup, m1, m2, pt.col(), pt.acol(),
                  pt.px(), pt.py(), pt.pz(), pt.e(), pt.m(),
                  pt.tau(), pt.pol(), -1.);
    }

    setIdX(info_->id1(iDS), info_->id2(iDS),
           info_->x1(iDS),  info_->x2(iDS));
    setPdf(info_->id1pdf(iDS), info_->id2pdf(iDS),
           info_->x1pdf(iDS),  info_->x2pdf(iDS),
           info_->QFac(iDS),   info_->pdf1(iDS),
           info_->pdf2(iDS),   true);
    return true;
  }

private:
  Event* proc_;
  const Info* info_;
};

// Classify post-ISR beam initiators extracted from Pomeron (990) and proton (2212).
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

int main(int argc, char* argv[]) {
  if (argc < 3) {
    cout << "Usage: " << argv[0]
         << " <gg|qqbar|both> <model:0|1|2|3> [sampleType:3|4=4] [nEvent=5000] [pseudoscalar=auto]\n";
    return 1;
  }

  string procMode = argv[1];
  int topModel    = std::atoi(argv[2]);
  int sampleType  = (argc >= 4) ? std::atoi(argv[3]) : 4;
  int nEvent      = (argc >= 5) ? std::atoi(argv[4]) : 5000;
  bool doPS       = (argc >= 6) ? (std::atoi(argv[5]) != 0)
                                : (procMode != "qqbar");

  if (procMode != "gg" && procMode != "qqbar" && procMode != "both") {
    cerr << "Error: <proc> must be 'gg', 'qqbar', or 'both'.\n";
    return 1;
  }
  if (topModel < 0 || topModel > 3) {
    cerr << "Error: <model> must be 0, 1, 2, or 3.\n";
    return 1;
  }
  if (sampleType != 3 && sampleType != 4) {
    cerr << "Error: [sampleType] must be 3 (PDF-only) or 4 (MPI-checked).\n";
    return 1;
  }

  double mt              = 172.5;
  double gammat          = 1.34;
  double gammatGreen     = (topModel == 2) ? 1.34 : 0.10;
  double eCM             = 13000.;
  double thresholdRegion = 10.;
  double ggSingletFrac   = 2. / 7.;
  double qqSingletFrac   = 0.0;

  string outFile = "events_harddiff_" + procMode
                 + "_s" + std::to_string(sampleType)
                 + "_model" + std::to_string(topModel)
                 + (doPS ? "_ps1" : "_ps0") + ".lhe";
  string mpiCache = "harddiff_pp13000.mpi";

  Pythia pythia(resolveXmlDir(), false);

  if (procMode == "gg" || procMode == "both")
    pythia.readString("Top:gg2ttbar = on");
  if (procMode == "qqbar" || procMode == "both")
    pythia.readString("Top:qqbar2ttbar = on");

  // Dileptonic top decays: t -> b W -> b (e/mu) nu, matching spin_corr.C.
  pythia.readString("6:onMode = off");
  pythia.readString("6:onIfAll = 24 5");
  pythia.readString("24:onMode = off");
  pythia.readString("24:onIfAny = 11 13");

  pythia.settings.parm("Beams:eCM", eCM);
  pythia.readString("PhaseSpace:mHatMin = 300.");
  pythia.readString("PhaseSpace:mHatMax = 400.");

  // Hard Diffraction: H1 2006 Fit B LO Pomeron flux + Pomeron PDF.
  pythia.readString("Diffraction:doHard = on");
  pythia.settings.mode("Diffraction:sampleType", sampleType);
  pythia.readString("SigmaDiffractive:PomFlux = 7");
  pythia.readString("PDF:PomSet = 6");

  // TopThreshold configuration (PYTHIA 8.318).
  pythia.settings.mode("TopThreshold:model", topModel);
  pythia.particleData.m0(6, mt);
  pythia.readString("6:doForceWidth = true");
  pythia.particleData.mWidth(6, gammat);
  pythia.settings.parm("TopThreshold:tWidthGreen", gammatGreen);
  pythia.settings.parm("TopThreshold:thrRegion", thresholdRegion);
  pythia.readString("TopThreshold:alphasOrder = 2");
  pythia.readString("TopThreshold:alphasValue = 0.118");
  pythia.settings.parm("TopThreshold:ggSingletFrac", ggSingletFrac);
  pythia.settings.parm("TopThreshold:qqSingletFrac", qqSingletFrac);
  pythia.settings.flag("TopThreshold:pseudoscalar", doPS);
  pythia.readString("TopThreshold:psEBeginDamp = 10.");
  pythia.readString("TopThreshold:psEEndDamp = 20.");

  // Keep ISR active to populate (q, g) -> ttbar + q initiators inside Pom+p;
  // turn MPI on only for MPI-checked gap survival (sampleType == 4).
  pythia.readString("PartonLevel:ISR = on");
  pythia.readString("PartonLevel:FSR = off");
  if (sampleType == 4) {
    pythia.readString("PartonLevel:MPI = on");
    pythia.readString("MultipartonInteractions:reuseInit = 3");
    pythia.settings.word("MultipartonInteractions:initFile", mpiCache);
  } else {
    pythia.readString("PartonLevel:MPI = off");
  }
  pythia.readString("HadronLevel:all = off");
  pythia.readString("Init:showMultipartonInteractions = off");
  pythia.readString("Next:numberCount = 1000");

  if (!pythia.init()) {
    cerr << "Error: Pythia failed to initialize.\n";
    return 1;
  }

  LHAupHardDiff myLHA(&pythia.process, &pythia.info);
  myLHA.openLHEF(outFile.c_str());
  myLHA.setInit();
  myLHA.initLHEF();

  int nAccepted = 0;
  double wtSum = 0., wtENeg = 0., xPomSum = 0., tPomSum = 0.;
  double wtGG = 0., wtGPqP = 0., wtQPgp = 0., wtQQ = 0.;
  double cosLLSum = 0., wtCosSum = 0.;

  for (int iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (!pythia.next()) continue;
    myLHA.setEvent();
    myLHA.eventLHEF();
    ++nAccepted;

    double wt = pythia.info.weight();
    wtSum += wt;
    if (pythia.info.toponiumE < 0.) wtENeg += wt;

    bool isDiffA = pythia.info.isHardDiffractiveA();
    double xPom  = isDiffA ? pythia.info.xPomeronB() : pythia.info.xPomeronA();
    double tPom  = isDiffA ? pythia.info.tPomeronB() : pythia.info.tPomeronA();
    xPomSum += wt * xPom;
    tPomSum += wt * std::abs(tPom);

    int idPom = 0, idProt = 0;
    classifyDiffInitiators(pythia.event, idPom, idProt);
    bool gPom = (idPom == 21), gProt = (idProt == 21);
    if (gPom && gProt)       wtGG   += wt;
    else if (gPom && !gProt) wtGPqP += wt;
    else if (!gPom && gProt) wtQPgp += wt;
    else                     wtQQ   += wt;

    // Locate t, tbar, l+, l- dynamically (process indices shift by +4 in hard diff).
    int iTop = 0, iTbar = 0, iLp = 0, iLm = 0;
    for (int i = 5; i < pythia.process.size(); ++i) {
      int id = pythia.process[i].id();
      if (id == 6)  iTop  = i;
      if (id == -6) iTbar = i;
      if (id == -11 || id == -13) iLp = i;
      if (id ==  11 || id ==  13) iLm = i;
    }
    if (iTop > 0 && iTbar > 0 && iLp > 0 && iLm > 0) {
      Vec4 pTT = pythia.process[iTop].p() + pythia.process[iTbar].p();
      Vec4 pT  = pythia.process[iTop].p(), pTb = pythia.process[iTbar].p();
      Vec4 pLp = pythia.process[iLp].p(),  pLm = pythia.process[iLm].p();
      RotBstMatrix toTT;
      toTT.bstback(pTT);
      pT.rotbst(toTT);  pTb.rotbst(toTT);
      pLp.rotbst(toTT); pLm.rotbst(toTT);
      pLp.bstback(pT);  pLm.bstback(pTb);
      double denom = pLp.pAbs() * pLm.pAbs();
      if (denom > 0.) {
        double c = (pLp.px()*pLm.px() + pLp.py()*pLm.py() + pLp.pz()*pLm.pz()) / denom;
        cosLLSum += wt * c;
        wtCosSum += wt;
      }
    }
  }

  myLHA.updateSigma();
  myLHA.closeLHEF(true);

  double sigFb = 1e12 * pythia.info.sigmaGen();
  double invWt = (wtSum > 0.) ? 1. / wtSum : 0.;
  cout << fixed << setprecision(3)
       << "\n=== Hard-Diffractive TopThreshold Summary ===\n"
       << "  Process / sampleType : " << procMode << " / sampleType=" << sampleType
       << (sampleType == 4 ? " (MPI-checked gap survival)\n" : " (PDF-only)\n")
       << "  Model                : " << topModel << " (ggSingletFrac = "
       << ggSingletFrac << ", pseudoscalar = " << (doPS ? "on" : "off") << ")\n"
       << "  Accepted events      : " << nAccepted << " / " << nEvent << "\n"
       << "  sigma(dilep, diff)   : " << sigFb << " fb\n"
       << "  Below-thr (E < 0)    : " << 100. * wtENeg * invWt << " %\n"
       << "  <x_Pom>, <|t_Pom|>   : " << xPomSum * invWt << ", "
       << tPomSum * invWt << " GeV^2\n"
       << "  Post-ISR initiators  : g(P)+g(p)=" << 100. * wtGG * invWt
       << "% | g(P)+q(p)=" << 100. * wtGPqP * invWt
       << "% | q(P)+g(p)=" << 100. * wtQPgp * invWt
       << "% | q(P)+q(p)=" << 100. * wtQQ * invWt << "%\n"
       << "  <cos theta_ll>       : " << (wtCosSum > 0. ? cosLLSum / wtCosSum : 0.) << "\n"
       << "  Output LHE file      : " << outFile << "\n";

  return 0;
}
