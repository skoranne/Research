/* lnoi_phonon.cc -- G4CMP Monte Carlo of athermal phonon transport in an X-cut LNOI stack
 * (LiNbO3 film / SiO2 BOX / Si substrate) from a pump-absorption hot spot under the quasi-BIC metasurface, with
 * superconducting-nanowire (SNSPD) phonon sensors on the LN surface.  Part of julia/MetaFD/phonon (chapter
 * "Phonons and thermal transport" of LaTeX/ln_nonlinear_design.tex).
 *
 * Patterns reused from MAGPARSER src/tsv/tsv_geant4_bridge.cpp (read-only reference): lattice attachment via
 * G4LatticeManager::LoadLattice + G4LatticePhysical::SetMillerOrientation, G4CMP physics, phonon particle gun,
 * one process per run (G4CMP singletons are not reusable in-process; we run one process per seed instead of fork()).
 * New here: multi-layer stack with G4CMP phonon transmission between lattices (acoustic-mismatch reflection
 * probabilities), sensor surfaces, Gaussian hot-spot source, per-absorption CSV and down-conversion bookkeeping.
 *
 * Refs: D. Brandt et al., arXiv:1403.4984 (NIM A 2014); M. H. Kelsey et al., NIM A 1055, 168473 (2023) (G4CMP);
 *       S. Tamura, PRB 31, 2574 (1985) (isotope + anharmonic decay); G4CMP examples/phonon.
 *
 * usage: lnoi_phonon key=value ...   (all lengths um, energies meV, times ns)
 *   n=10000 seed=1 out=hits.csv  E0=20 (primary energy, meV; <=0: thermal Planck at Thot)  Thot=40 (K)
 *   tLN=0.3 tBOX=2.0 tSi=500 L=1000 (lateral size)  w=3 (hot-spot 1/e radius)  tmax=20000 (ns)
 *   R_LN_SiO2=0.28 R_SiO2_Si=0.10 (phonon reflection probabilities at the internal interfaces; else transmit)
 *   pDet=0.6 (absorption probability at LN|SNSPD)  pSink=0.5 (Si|cold-finger)  spec=0.5 (specular fraction, free faces)
 *   det="20,50,100,200" (SNSPD distances along lab +x, um)  detY="50" (extra sensors along lab +y = crystal c)
 *   dsize=10 (square sensor side, um)  orient=1 (X-cut: crystal x || lab z, crystal c || lab y)  test_orient=0
 */
#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4UserEventAction.hh"
#include "G4ParticleGun.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4Event.hh"
#include "G4VProcess.hh"
#include "Randomize.hh"
#include "G4RandomDirection.hh"

#include "G4CMPPhysicsList.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPUtils.hh"
#include "G4CMPStackingAction.hh"
#include "G4LatticeManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticePhysical.hh"
#include "G4PhononPolarization.hh"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <algorithm>

// ------------------------------------------------------------------------------------------------ parameters
struct Params {
  long n = 10000; long seed = 1; std::string out = "hits.csv";
  double E0 = 20, Thot = 40;
  double tLN = 0.3, tBOX = 2.0, tSi = 500, L = 1000, w = 3, tmax = 20000;
  double R_LN_SiO2 = 0.28, R_SiO2_Si = 0.10, pDet = 0.6, pSink = 0.5, spec = 0.5;
  std::vector<double> det{20, 50, 100, 200}, detY{50};
  double dsize = 10; int orient = 1; int test_orient = 0; std::string boxlat = "SiO2_iso";
};
static Params P;

static std::vector<double> parse_list(const std::string& s) {
  std::vector<double> v; std::stringstream ss(s); std::string t;
  while (std::getline(ss, t, ',')) if (!t.empty()) v.push_back(std::atof(t.c_str()));
  return v;
}
static void parse_args(int argc, char** argv) {
  for (int i = 1; i < argc; ++i) {
    std::string a(argv[i]); auto p = a.find('=');
    if (p == std::string::npos) continue;
    std::string k = a.substr(0, p), v = a.substr(p + 1);
    double x = std::atof(v.c_str());
    if (k == "n") P.n = std::atol(v.c_str()); else if (k == "seed") P.seed = std::atol(v.c_str());
    else if (k == "out") P.out = v; else if (k == "E0") P.E0 = x; else if (k == "Thot") P.Thot = x;
    else if (k == "tLN") P.tLN = x; else if (k == "tBOX") P.tBOX = x; else if (k == "tSi") P.tSi = x;
    else if (k == "L") P.L = x; else if (k == "w") P.w = x; else if (k == "tmax") P.tmax = x;
    else if (k == "R_LN_SiO2") P.R_LN_SiO2 = x; else if (k == "R_SiO2_Si") P.R_SiO2_Si = x;
    else if (k == "pDet") P.pDet = x; else if (k == "pSink") P.pSink = x; else if (k == "spec") P.spec = x;
    else if (k == "det") P.det = parse_list(v); else if (k == "detY") P.detY = parse_list(v);
    else if (k == "dsize") P.dsize = x; else if (k == "orient") P.orient = (int)x;
    else if (k == "test_orient") P.test_orient = (int)x;
    else if (k == "boxlat") P.boxlat = v;
    else { std::fprintf(stderr, "unknown key %s\n", k.c_str()); std::exit(2); }
  }
}

// ------------------------------------------------------------------------------------------------ output
struct Out {
  std::ofstream hits, ev, spec;
  // energy spectra (meV bins of 0.25 meV up to 80 meV): created phonons, absorbed in sensors, absorbed in sink
  std::array<std::vector<double>, 3> H;
  Out() { for (auto& h : H) h.assign(320, 0.0); }
};
static Out O;
static void hist(int which, double EmeV, double wgt = 1.0) {
  int b = (int)(EmeV / 0.25); if (b < 0) b = 0; if (b >= 320) b = 319; O.H[which][b] += wgt;
}

// per-event bookkeeping
struct EvStat { long created = 0, decays = 0, absDet = 0, absSink = 0, absOther = 0, timeout = 0;
                double Edet = 0, Esink = 0, Eother = 0, Etimeout = 0; };
static EvStat ES;

// ------------------------------------------------------------------------------------------------ geometry
class Detector : public G4VUserDetectorConstruction {
public:
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* vac = nist->FindOrBuildMaterial("G4_Galactic");
    auto* si = nist->FindOrBuildMaterial("G4_Si");
    auto* sio2 = nist->FindOrBuildMaterial("G4_SILICON_DIOXIDE");
    auto* cu = nist->FindOrBuildMaterial("G4_Cu");
    auto* ln = new G4Material("LiNbO3", 4.647 * g / cm3, 3);
    ln->AddElement(nist->FindOrBuildElement("Li"), 1);
    ln->AddElement(nist->FindOrBuildElement("Nb"), 1);
    ln->AddElement(nist->FindOrBuildElement("O"), 3);
    auto* nbn = new G4Material("NbN", 8.47 * g / cm3, 2);
    nbn->AddElement(nist->FindOrBuildElement("Nb"), 1);
    nbn->AddElement(nist->FindOrBuildElement("N"), 1);

    const double L = P.L * um, tLN = P.tLN * um, tB = P.tBOX * um, tS = P.tSi * um, tD = 0.01 * um, tSink = 10 * um;
    const double H = tLN + tB + tS + tSink + 2 * tD + 20 * um;
    auto* worldL = new G4LogicalVolume(new G4Box("World", L, L, H), vac, "World");
    auto* world = new G4PVPlacement(nullptr, {}, worldL, "World", nullptr, false, 0);
    // z = 0 at the LN top surface; layers below
    auto box = [&](const char* nm, double t, G4Material* m, double zc) {
      auto* lv = new G4LogicalVolume(new G4Box(nm, L / 2, L / 2, t / 2), m, nm);
      return new G4PVPlacement(nullptr, {0, 0, zc}, lv, nm, worldL, false, 0);
    };
    auto* pLN = box("LN", tLN, ln, -tLN / 2);
    auto* pBOX = box("BOX", tB, sio2, -tLN - tB / 2);
    auto* pSi = box("Si", tS, si, -tLN - tB - tS / 2);
    auto* pSink = box("Sink", tSink, cu, -tLN - tB - tS - tSink / 2);

    // sensors (thin NbN squares on the LN surface)
    auto* dS = new G4Box("SNSPD", P.dsize * um / 2, P.dsize * um / 2, tD / 2);
    auto* dL = new G4LogicalVolume(dS, nbn, "SNSPD");
    int id = 0;
    for (double d : P.det) dets.push_back(new G4PVPlacement(nullptr, {d * um, 0, tD / 2}, dL, "SNSPD", worldL, false, id++));
    for (double d : P.detY) dets.push_back(new G4PVPlacement(nullptr, {0, d * um, tD / 2}, dL, "SNSPD", worldL, false, id++));

    // lattices
    auto* LM = G4LatticeManager::GetLatticeManager();
    auto* lnLog = LM->LoadLattice(ln, "LiNbO3");
    auto* lnPhys = new G4LatticePhysical(lnLog);
    // X-cut: crystal x (a axis) along lab +z (film normal); rotation about the normal puts crystal c along lab y
    {
      double best = 0, bestv = -2;
      for (int i = 0; i < 720 && P.orient; ++i) {
        lnPhys->SetMillerOrientation(1, 0, 0, i * 0.5 * deg);
        G4ThreeVector c(0, 0, 1); lnPhys->RotateToSolid(c);
        if (c.y() > bestv) { bestv = c.y(); best = i * 0.5 * deg; }
      }
      rotC = best;
      lnPhys->SetMillerOrientation(1, 0, 0, rotC);
      G4ThreeVector a(1, 0, 0), b(0, 1, 0), c(0, 0, 1);
      lnPhys->RotateToSolid(a); lnPhys->RotateToSolid(b); lnPhys->RotateToSolid(c);
      std::printf("# LN orientation: Miller (100) || lab z, rot %.1f deg: crystal x->(%.3f %.3f %.3f) y->(%.3f %.3f %.3f) c->(%.3f %.3f %.3f)\n",
                  rotC / deg, a.x(), a.y(), a.z(), b.x(), b.y(), b.z(), c.x(), c.y(), c.z());
    }
    LM->RegisterLattice(pLN, lnPhys);
    auto* boxPhys = new G4LatticePhysical(LM->LoadLattice(sio2, P.boxlat.c_str()));
    LM->RegisterLattice(pBOX, boxPhys);
    auto* siPhys = new G4LatticePhysical(LM->LoadLattice(si, "Si"));
    siPhys->SetMillerOrientation(1, 0, 0);
    LM->RegisterLattice(pSi, siPhys);
    lnLat = lnPhys;

    // surfaces: (name, qAbs, qRefl, eMinK, hMinK, pAbs, pRefl, pSpec, pMinK)
    auto S = [&](const char* nm, double pAbs, double pRefl, double pSpec) {
      return new G4CMPSurfaceProperty(nm, 1.0, 0.0, 0.0, 0.0, pAbs, pRefl, pSpec, 0.0);
    };
    auto* free_ = S("free", 0.0, 1.0, P.spec);                       // bare faces: reflect (specular fraction spec)
    auto* lnbox = S("LN_BOX", 0.0, P.R_LN_SiO2, 0.0);                 // reflect with R, else transmit
    auto* boxsi = S("BOX_Si", 0.0, P.R_SiO2_Si, 0.0);
    auto* sensor = S("sensor", P.pDet, 1.0, 0.0);                     // absorb with pDet, else reflect
    auto* sink = S("sink", P.pSink, 1.0, 0.0);
    new G4CMPLogicalBorderSurface("LN_World", pLN, world, free_);
    new G4CMPLogicalBorderSurface("BOX_World", pBOX, world, free_);
    new G4CMPLogicalBorderSurface("Si_World", pSi, world, free_);
    new G4CMPLogicalBorderSurface("LN_BOX", pLN, pBOX, lnbox);
    new G4CMPLogicalBorderSurface("BOX_LN", pBOX, pLN, lnbox);
    new G4CMPLogicalBorderSurface("BOX_Si", pBOX, pSi, boxsi);
    new G4CMPLogicalBorderSurface("Si_BOX", pSi, pBOX, boxsi);
    new G4CMPLogicalBorderSurface("Si_Sink", pSi, pSink, sink);
    for (auto* d : dets) new G4CMPLogicalBorderSurface("LN_SNSPD", pLN, d, sensor);
    return world;
  }
  std::vector<G4VPhysicalVolume*> dets;
  G4LatticePhysical* lnLat = nullptr;
  double rotC = 0.0;
};
static Detector* DET = nullptr;
static const double m_per_s = m / s;

// ------------------------------------------------------------------------------------------------ primaries
class Primary : public G4VUserPrimaryGeneratorAction {
public:
  Primary() : gun(new G4ParticleGun(1)) {}
  ~Primary() override { delete gun; }
  static double planck_energy(double T) {        // sample E from E^3/(e^{E/kT}-1) (Debye DOS x Bose), meV
    static std::vector<double> X, C;
    if (X.empty()) {
      double c = 0; X.push_back(0); C.push_back(0);
      for (int i = 1; i <= 4000; ++i) { double x = i * 0.005; c += x * x * x / std::expm1(x) * 0.005; X.push_back(x); C.push_back(c); }
      for (auto& v : C) v /= c;
    }
    double u = G4UniformRand();
    auto it = std::lower_bound(C.begin(), C.end(), u); size_t k = std::max<size_t>(1, it - C.begin());
    double x = X[k - 1] + (X[k] - X[k - 1]) * (u - C[k - 1]) / std::max(1e-300, C[k] - C[k - 1]);
    return x * 8.617333e-2 * T;
  }
  void GeneratePrimaries(G4Event* ev) override {
    auto* lat = DET->lnLat;
    int mode = G4CMP::ChoosePhononPolarization(lat);
    gun->SetParticleDefinition(G4PhononPolarization::Get(mode));
    double E = P.E0 > 0 ? P.E0 : planck_energy(P.Thot);
    gun->SetParticleEnergy(E * 1e-3 * eV);
    double r = P.w * std::sqrt(-std::log(1.0 - G4UniformRand())), ph = twopi * G4UniformRand();   // exp(-r^2/w^2)
    double z = -P.tLN * G4UniformRand();
    gun->SetParticlePosition({r * std::cos(ph) * um, r * std::sin(ph) * um, z * um});
    gun->SetParticleMomentumDirection(G4RandomDirection());
    gun->GeneratePrimaryVertex(ev);
  }
private:
  G4ParticleGun* gun;
};

// ------------------------------------------------------------------------------------------------ actions
static bool is_phonon(const G4Track* t) { return G4PhononPolarization::Get(t->GetDefinition()) != G4PhononPolarization::UNKNOWN; }

class Tracking : public G4UserTrackingAction {
public:
  void PreUserTrackingAction(const G4Track* t) override {
    if (!is_phonon(t)) return;
    ES.created++;
    hist(0, t->GetKineticEnergy() / (1e-3 * eV), t->GetWeight());
    auto* cp = t->GetCreatorProcess();
    if (cp && cp->GetProcessName().find("Downconversion") != std::string::npos) ES.decays++;
  }
};

class Stepping : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* s) override {
    auto* t = s->GetTrack();
    if (!is_phonon(t)) return;
    auto* post = s->GetPostStepPoint();
    const double tns = post->GetGlobalTime() / ns;
    if (tns > P.tmax && t->GetTrackStatus() != fStopAndKill) {        // time cut: kill and book as 'timeout'
      ES.timeout++; ES.Etimeout += t->GetKineticEnergy() / (1e-3 * eV);
      t->SetTrackStatus(fStopAndKill);
      return;
    }
    const double dep = s->GetNonIonizingEnergyDeposit();
    if (!(t->GetTrackStatus() == fStopAndKill && post->GetStepStatus() == fGeomBoundary && dep > 0)) return;
    auto* pv = post->GetPhysicalVolume();
    std::string where = pv ? pv->GetName() : "none";
    int id = -1;
    const double EmeV = dep / (1e-3 * eV);
    if (where == "SNSPD") { id = pv->GetCopyNo(); ES.absDet++; ES.Edet += EmeV; hist(1, EmeV, t->GetWeight()); }
    else if (where == "Sink") { ES.absSink++; ES.Esink += EmeV; hist(2, EmeV, t->GetWeight()); }
    else { ES.absOther++; ES.Eother += EmeV; }
    if (where == "SNSPD" || where == "Sink") {
      const auto& x = post->GetPosition();
      char buf[256];
      std::snprintf(buf, sizeof buf, "%d,%d,%d,%s,%d,%.6g,%.6g,%.5g,%.5g,%.5g,%.6g\n",
                    G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID(), t->GetTrackID(),
                    G4PhononPolarization::Get(t->GetDefinition()), where.c_str(), id, EmeV, tns, x.x() / um, x.y() / um,
                    x.z() / um, t->GetWeight());
      O.hits << buf;
    }
  }
};

class EventAct : public G4UserEventAction {
public:
  void BeginOfEventAction(const G4Event*) override { ES = EvStat(); }
  void EndOfEventAction(const G4Event* e) override {
    char buf[256];
    std::snprintf(buf, sizeof buf, "%d,%ld,%ld,%ld,%ld,%ld,%ld,%.6g,%.6g,%.6g,%.6g\n", e->GetEventID(), ES.created, ES.decays,
                  ES.absDet, ES.absSink, ES.absOther, ES.timeout, ES.Edet, ES.Esink, ES.Eother, ES.Etimeout);
    O.ev << buf;
    if ((e->GetEventID() + 1) % 1000 == 0) { O.ev.flush(); O.hits.flush(); }
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Primary);
    SetUserAction(new Tracking);
    SetUserAction(new Stepping);
    SetUserAction(new EventAct);
    SetUserAction(new G4CMPStackingAction);      // attaches G4CMP track info (wave vector, mode) to new phonons
  }
};

// ------------------------------------------------------------------------------------------------ main
int main(int argc, char** argv) {
  parse_args(argc, argv);
  G4Random::setTheSeed(P.seed);
  auto* rm = new G4RunManager;
  DET = new Detector;
  rm->SetUserInitialization(DET);
  auto* phys = new G4CMPPhysicsList(); phys->SetCuts();
  rm->SetUserInitialization(phys);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::Instance();
  G4CMPConfigManager::SetTemperature(1.0 * kelvin);
  G4UImanager::GetUIpointer()->ApplyCommand("/control/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/g4cmp/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/g4cmp/phononBounces 100000000");   // thin film: many reflections

  rm->Initialize();
  if (P.test_orient) {
    auto* lat = DET->lnLat;
    for (auto v : {G4ThreeVector(1, 0, 0), G4ThreeVector(0, 1, 0), G4ThreeVector(0, 0, 1)}) {
      G4ThreeVector g = v; lat->RotateToSolid(g);
      std::printf("# lattice (%g %g %g) -> global (%.3f %.3f %.3f)\n", v.x(), v.y(), v.z(), g.x(), g.y(), g.z());
    }
    for (int m = 0; m < 3; ++m) for (auto v : {G4ThreeVector(1, 0, 0), G4ThreeVector(0, 1, 0), G4ThreeVector(0, 0, 1)}) {
      G4ThreeVector d = lat->MapKtoVDir(m, v);
      std::printf("# mode %d (%s) k || lab (%g %g %g): |vg| = %.1f m/s, vg dir (%.3f %.3f %.3f)\n", m, G4PhononPolarization::Label(m),
                  v.x(), v.y(), v.z(), lat->MapKtoV(m, v) / (m_per_s), d.x(), d.y(), d.z());
    }
    std::printf("# LDOS %.4f STDOS %.4f FTDOS %.4f Debye %.4f meV beta %.3g gamma %.3g lambda %.3g mu %.3g scat %.4g decay %.4g TT %.3f\n",
                lat->GetLDOS(), lat->GetSTDOS(), lat->GetFTDOS(), lat->GetDebyeEnergy() / (1e-3 * eV), lat->GetBeta() / (1e9 * pascal),
                lat->GetGamma() / (1e9 * pascal), lat->GetLambda() / (1e9 * pascal), lat->GetMu() / (1e9 * pascal), lat->GetScatteringConstant() / (s * s * s),
                lat->GetAnhDecConstant() / (s * s * s * s), lat->GetAnhTTFrac());
    return 0;
  }
  O.hits.open(P.out);
  O.hits << "event,track,mode,where,det,E_meV,t_ns,x_um,y_um,z_um,weight\n";
  O.ev.open(P.out + ".events");
  O.ev << "event,created,decays,absDet,absSink,absOther,timeout,Edet_meV,Esink_meV,Eother_meV,Etimeout_meV\n";
  std::printf("# lnoi_phonon n=%ld seed=%ld E0=%g meV Thot=%g K tLN=%g tBOX=%g tSi=%g L=%g w=%g tmax=%g ns R=%g/%g pDet=%g pSink=%g spec=%g\n",
              P.n, P.seed, P.E0, P.Thot, P.tLN, P.tBOX, P.tSi, P.L, P.w, P.tmax, P.R_LN_SiO2, P.R_SiO2_Si, P.pDet, P.pSink, P.spec);
  std::fflush(stdout);
  rm->BeamOn((G4int)P.n);
  O.spec.open(P.out + ".spec");
  O.spec << "E_meV,created,absorbed_det,absorbed_sink\n";
  for (int b = 0; b < 320; ++b) O.spec << (b + 0.5) * 0.25 << "," << O.H[0][b] << "," << O.H[1][b] << "," << O.H[2][b] << "\n";
  O.hits.close(); O.ev.close(); O.spec.close();
  delete rm;
  return 0;
}
