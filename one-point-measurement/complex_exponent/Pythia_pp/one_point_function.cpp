//---------------------------------------------------------------------------------------------------------------------
// Complex-exponent one-point energy correlator for pp dijet events.
//
// Arguments:
//   1) jet pT scale Q in GeV
//   2) hadronization flag: 1 = parton level, 2 = hadron level
//   3) random seed
//   4) jet type: Quark, Gluon, or Mixed
//   5) target event count used to set the target number of jets to 2 * nEvent
//   6) optional output suffix, typically the parallel job index
//   7) optional output directory, default = data_eec
//---------------------------------------------------------------------------------------------------------------------
#include "Pythia8/Pythia.h"

#include <fastjet/ClusterSequence.hh>
#include <fastjet/PseudoJet.hh>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <complex>
#include <cstring>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <vector>

using namespace Pythia8;

constexpr int SIZE = 200;
constexpr double X_MIN = -1.0;
constexpr double X_MAX = 2.0;
constexpr double Y_MIN = 0.0;
constexpr double Y_MAX = 4.0;
constexpr double DELTA_PT = 25.0;
using Complex = std::complex<double>;

std::vector<Complex> initialize_exponent_matrix()
{
  std::vector<Complex> matrix(SIZE * SIZE);
  const double dx = (X_MAX - X_MIN) / SIZE;
  const double dy = (Y_MAX - Y_MIN) / SIZE;

  for (int i = 0; i < SIZE; ++i)
  {
    for (int j = 0; j < SIZE; ++j)
    {
      const double x = X_MIN + (j + 0.5) * dx;
      const double y = Y_MIN + (i + 0.5) * dy;
      matrix[i * SIZE + j] = Complex(x, y);
    }
  }
  return matrix;
}

void apply_exponentiation_and_accumulate(std::vector<Complex> &acc_matrix,
                                         const std::vector<Complex> &exponent_matrix,
                                         double energy_fraction)
{
  if (!(energy_fraction > 0.0) || !std::isfinite(energy_fraction))
    return;

  for (size_t i = 0; i < acc_matrix.size(); ++i)
    acc_matrix[i] += std::pow(energy_fraction, exponent_matrix[i]);
}

void ensure_directory(const std::string &directory)
{
  if (directory.empty())
    return;

  std::string current;
  size_t pos = 0;
  if (directory[0] == '/')
  {
    current = "/";
    pos = 1;
  }

  while (pos <= directory.size())
  {
    const size_t next = directory.find('/', pos);
    const std::string part = directory.substr(pos, next == std::string::npos ? std::string::npos : next - pos);

    if (!part.empty())
    {
      if (!current.empty() && current.back() != '/')
        current += "/";
      current += part;

      if (mkdir(current.c_str(), 0755) != 0 && errno != EEXIST)
        throw std::runtime_error("Unable to create directory " + current + ": " + std::strerror(errno));
    }

    if (next == std::string::npos)
      break;
    pos = next + 1;
  }
}

void ensure_parent_directory(const std::string &filename)
{
  const size_t slash = filename.find_last_of('/');
  if (slash != std::string::npos)
    ensure_directory(filename.substr(0, slash));
}

void set_complex_histograms(const std::vector<Complex> &matrix, TH2D &real_hist, TH2D &imag_hist)
{
  for (int i = 0; i < SIZE; ++i)
  {
    for (int j = 0; j < SIZE; ++j)
    {
      const Complex z = matrix[i * SIZE + j];
      real_hist.SetBinContent(j + 1, i + 1, z.real());
      imag_hist.SetBinContent(j + 1, i + 1, z.imag());
    }
  }
}

void export_matrices_to_root(const std::vector<Complex> &matrix,
                             const std::vector<Complex> &charged_matrix,
                             const std::string &filename,
                             int accepted_jets,
                             int requested_events)
{
  ensure_parent_directory(filename);

  TFile out_file(filename.c_str(), "RECREATE");
  if (out_file.IsZombie())
    throw std::runtime_error("Unable to open output file: " + filename);

  TH2D ceecomplex_real("ceecomplex_real", "complex one-point correlator real;Re(s);Im(s)",
                       SIZE, X_MIN, X_MAX, SIZE, Y_MIN, Y_MAX);
  TH2D ceecomplex_imag("ceecomplex_imag", "complex one-point correlator imag;Re(s);Im(s)",
                       SIZE, X_MIN, X_MAX, SIZE, Y_MIN, Y_MAX);
  TH2D ceecomplex_charged_real("ceecomplex_charged_real",
                               "charged complex one-point correlator real;Re(s);Im(s)",
                               SIZE, X_MIN, X_MAX, SIZE, Y_MIN, Y_MAX);
  TH2D ceecomplex_charged_imag("ceecomplex_charged_imag",
                               "charged complex one-point correlator imag;Re(s);Im(s)",
                               SIZE, X_MIN, X_MAX, SIZE, Y_MIN, Y_MAX);
  TH1D run_info("run_info", "run info", 3, 0.5, 3.5);
  run_info.GetXaxis()->SetBinLabel(1, "accepted_jets");
  run_info.GetXaxis()->SetBinLabel(2, "target_jets");
  run_info.GetXaxis()->SetBinLabel(3, "requested_events");
  run_info.SetBinContent(1, accepted_jets);
  run_info.SetBinContent(2, 2 * requested_events);
  run_info.SetBinContent(3, requested_events);

  set_complex_histograms(matrix, ceecomplex_real, ceecomplex_imag);
  set_complex_histograms(charged_matrix, ceecomplex_charged_real, ceecomplex_charged_imag);

  ceecomplex_real.Write();
  ceecomplex_imag.Write();
  ceecomplex_charged_real.Write();
  ceecomplex_charged_imag.Write();
  run_info.Write();
  out_file.Close();
}

bool is_dijet(const std::vector<fastjet::PseudoJet> &jets, double pTCut = 30.0, double etaCut = 2.1)
{
  if (jets.size() < 2)
    return false;
  if (jets.at(0).pt() < pTCut || std::abs(jets.at(0).eta()) > etaCut)
    return false;
  if (jets.at(1).pt() < pTCut || std::abs(jets.at(1).eta()) > etaCut)
    return false;

  double dphi = jets.at(0).phi() - jets.at(1).phi();
  if (dphi > M_PI)
    dphi -= 2.0 * M_PI;
  if (dphi <= -M_PI)
    dphi += 2.0 * M_PI;

  const double dpt = jets.at(0).pt() - jets.at(1).pt();
  const double spt = jets.at(0).pt() + jets.at(1).pt();
  return std::abs(dphi) > 2.0 && std::abs(dpt) / spt < 0.3;
}

std::string level_name(int optionflag)
{
  if (optionflag == 1)
    return "parton";
  if (optionflag == 2)
    return "hadron";
  throw std::invalid_argument("set 1 for hadronization off or 2 for hadronization on");
}

void configure_pp_pythia(Pythia &pythia, int optionflag, const std::string &seed,
                         const std::string &jetType, double Q)
{
  pythia.readString("Beams:idA = 2212");
  pythia.readString("Beams:idB = 2212");
  pythia.readString("Beams:eCM = 13600");

  pythia.readString("Tune:pp 14");
  pythia.readString("Tune:ee 7");
  pythia.readString("MultipartonInteractions:ecmPow=0.03344");
  pythia.readString("MultipartonInteractions:bProfile=2");
  pythia.readString("MultipartonInteractions:pT0Ref=1.41");
  pythia.readString("MultipartonInteractions:coreRadius=0.7634");
  pythia.readString("MultipartonInteractions:coreFraction=0.63");
  pythia.readString("ColourReconnection:range=5.176");
  pythia.readString("SigmaTotal:zeroAXB=off");

  pythia.readString("SpaceShower:alphaSorder=2");
  pythia.readString("SpaceShower:alphaSvalue=0.118");
  pythia.readString("SigmaProcess:alphaSvalue=0.118");
  pythia.readString("SigmaProcess:alphaSorder=2");
  pythia.readString("MultipartonInteractions:alphaSvalue=0.118");
  pythia.readString("MultipartonInteractions:alphaSorder=2");
  pythia.readString("TimeShower:alphaSorder=2");
  pythia.readString("TimeShower:alphaSvalue=0.118");

  pythia.readString("SigmaTotal:mode = 0");
  pythia.readString("SigmaTotal:sigmaEl = 22.08");
  pythia.readString("SigmaTotal:sigmaTot = 101.037");
  pythia.readString("PDF:pSet=LHAPDF6:NNPDF31_nnlo_as_0118");
  pythia.readString("PDF:lepton = off");
  pythia.readString("Print:quiet = on");
  pythia.readString("Init:showChangedSettings = off");
  pythia.readString("Init:showChangedParticleData = off");
  pythia.readString("Next:numberShowInfo = 0");
  pythia.readString("Next:numberShowProcess = 0");
  pythia.readString("Next:numberShowEvent = 0");

  if (optionflag == 1)
  {
    pythia.readString("HadronLevel:all = off");
    std::cout << "---------------------------- hadronization off ---------------------------- " << std::endl;
  }
  else if (optionflag == 2)
  {
    pythia.readString("HadronLevel:all = on");
    std::cout << "---------------------------- hadronization on ---------------------------- " << std::endl;
  }
  else
  {
    throw std::invalid_argument("set 1 for hadronization off or 2 for hadronization on");
  }

  pythia.readString("Random:setSeed = on");
  pythia.readString("Random:seed = " + seed);

  if (jetType == "Quark")
    pythia.readString("HardQCD:qq2qq = on");
  else if (jetType == "Gluon")
    pythia.readString("HardQCD:gg2gg = on");
  else if (jetType == "Mixed")
    pythia.readString("HardQCD:all = on");
  else
    throw std::invalid_argument("unsupported jet type: " + jetType);

  pythia.readString("PhaseSpace:pTHatMin = " + std::to_string(Q - DELTA_PT));
  pythia.readString("PhaseSpace:pTHatMax = " + std::to_string(Q + DELTA_PT));
  pythia.readString("Next:numberCount = 0");
}

int main(int argc, char *argv[])
{
  if (argc < 6)
  {
    std::cerr << "Usage: " << argv[0]
              << " Q hadronFlag randomSeed jetType nEvent [outputSuffix] [outputDir]\n";
    return 1;
  }

  const std::string Etot = argv[1];
  const double Q = std::stod(Etot);
  const int optionflag = std::atoi(argv[2]);
  const std::string randomseed = argv[3];
  const std::string jetType = argv[4];
  const std::string numberofevents = argv[5];
  const int nEvent = std::atoi(numberofevents.c_str());
  const int njet = 2 * nEvent;
  const std::string numberofjets = std::to_string(njet);
  const std::string index_suffix = argc > 6 ? argv[6] : "";
  const std::string output_dir = argc > 7 ? argv[7] : "data_eec";
  const std::string level = level_name(optionflag);

  Pythia pythia;
  configure_pp_pythia(pythia, optionflag, randomseed, jetType, Q);

  std::vector<Complex> exponent_matrix = initialize_exponent_matrix();
  std::vector<Complex> result_matrix(SIZE * SIZE, Complex(0.0, 0.0));
  std::vector<Complex> charged_result_matrix(SIZE * SIZE, Complex(0.0, 0.0));

  if (!pythia.init())
    return 1;

  int ijet = 0;
  int last_percent = -1;
  while (ijet < njet)
  {
    if (!pythia.next())
      continue;

    std::vector<fastjet::PseudoJet> particles;
    std::vector<int> charges;
    particles.reserve(pythia.event.size());
    charges.reserve(pythia.event.size());

    for (int i = 0; i < pythia.event.size(); ++i)
    {
      if (!pythia.event[i].isFinal())
        continue;

      fastjet::PseudoJet particle(pythia.event[i].px(), pythia.event[i].py(),
                                  pythia.event[i].pz(), pythia.event[i].e());
      if (!std::isfinite(particle.px()) || !std::isfinite(particle.py()) ||
          !std::isfinite(particle.pz()) || !std::isfinite(particle.E()))
      {
        std::cerr << "Invalid PseudoJet data skipped" << std::endl;
        continue;
      }

      particle.set_user_index(static_cast<int>(charges.size()));
      charges.push_back(pythia.event[i].chargeType());
      particles.push_back(particle);
    }

    if (particles.empty())
      continue;

    fastjet::JetDefinition jet_def(fastjet::antikt_algorithm, 0.4);
    fastjet::ClusterSequence cs(particles, jet_def);
    auto csjets = cs.inclusive_jets(30.0);
    auto new_end = std::remove_if(csjets.begin(), csjets.end(), [](const fastjet::PseudoJet &jet) {
      return std::abs(jet.eta()) > 2.5;
    });
    csjets.erase(new_end, csjets.end());
    csjets = fastjet::sorted_by_pt(csjets);

    if (!is_dijet(csjets))
      continue;

    for (int i = 0; i < 2; ++i)
    {
      const fastjet::PseudoJet &anti_kt_jet = csjets.at(i);
      if (anti_kt_jet.pt() < Q - DELTA_PT || anti_kt_jet.pt() > Q + DELTA_PT)
        continue;

      ++ijet;
      const std::vector<fastjet::PseudoJet> constituents = anti_kt_jet.constituents();
      for (const fastjet::PseudoJet &constituent : constituents)
      {
        const int particle_index = constituent.user_index();
        if (particle_index < 0 || static_cast<size_t>(particle_index) >= charges.size())
          continue;

        const double energy_fraction = constituent.E() / anti_kt_jet.E();
        apply_exponentiation_and_accumulate(result_matrix, exponent_matrix, energy_fraction);
        if (charges.at(particle_index) != 0)
          apply_exponentiation_and_accumulate(charged_result_matrix, exponent_matrix, energy_fraction);
      }

      const int percent = static_cast<int>(100.0 * ijet / njet);
      if (percent != last_percent)
      {
        std::cout << "Analyzing " << percent << "% (" << ijet << "/" << njet << " jets)" << std::endl;
        last_percent = percent;
      }

      if (ijet == njet)
        break;
    }
  }

  std::cout << "njet num: " << ijet << std::endl;

  std::string base_path = output_dir + "/" + Etot + "GeV_" + jetType + "_" + level + "_" + numberofjets + "jets";
  if (!index_suffix.empty())
    base_path += "_" + index_suffix;

  export_matrices_to_root(result_matrix, charged_result_matrix, base_path + ".root", ijet, nEvent);

  if (optionflag == 1)
    std::cout << "---------------------------- Finish: hadronization off ---------------------------- " << std::endl;
  else if (optionflag == 2)
    std::cout << "---------------------------- Finish: hadronization on ---------------------------- " << std::endl;

  std::cout << " total = " << nEvent << std::endl;
  return 0;
}
