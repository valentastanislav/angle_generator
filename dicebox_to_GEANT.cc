#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <dirent.h>
#include <cstdio>
#include <cmath>
#include <stdexcept>

#include <TFile.h>
#include <TNtuple.h>
#include <TTree.h>
#include <TH1.h>
#include <TH2.h>
#include <TF1.h>
#include <TMath.h>
#include <Math/IFunction.h>
#include <TProfile.h>
#include <TStyle.h>
#include <TCanvas.h>
#include <TString.h> // Form

#include "Fk.h"
#include "RTG_energy.h"

using namespace std;

static inline bool is_gamma(int ic)      { return ic == 0; }
static inline bool is_Kel(int ic)        { return ic == 1; }
static inline bool is_higher_el(int ic)  { return ic == 2; }
static inline bool is_pair(int ic)       { return ic == 3; }

// Robustly parse all doubles from a line.
static inline void read_numbers_from_line(const std::string& line, std::vector<double>& out) {
  std::istringstream ss(line);
  double x;
  while (ss >> x) out.push_back(x);
}

// A single gamma emission in order with provenance.
struct GammaEm {
  double E;              // MeV
  enum class Type { CASCADE, PAIR } type;
  int trans_idx;         // transition index (0..M-1)
  int pair_group_id;     // same id for the two 0.511 from one pair; -1 otherwise
};

int main(int argc, char **argv) {
  if (argc != 4) {
    cerr << "need atomic number Z as 1st argument\n";
    cerr << "need directory as 2nd argument\n";
    cerr << "need cascade file name as 3rd argument\n";
    return 1;
  }

  int Z;
  try {
    size_t pos = 0;
    Z = std::stoi(argv[1], &pos);
    if (pos != std::string(argv[1]).length()) {
      std::cerr << "Invalid input: integer for Z contains extra characters\n";
      return 5;
    }
    if (!(Z > 0 && Z < 92)) {
      std::cerr << "I don't have RTG energy for Z = " << Z << " , exiting.\n";
      return 2;
    }
    std::cout << "So cascades are for Z = " << Z << " with RTG energy "
              << 1e3 * RTG_energy(Z) << " keV, correct?\n";
  } catch (const std::invalid_argument&) {
    std::cerr << "Invalid input: not a number\n";
    return 3;
  } catch (const std::out_of_range&) {
    std::cerr << "Invalid input: number out of range\n";
    return 4;
  }

  // Check directory
  const char* path = argv[2];
  if (DIR *d = opendir(path)) {
    closedir(d);
  } else {
    std::cerr << "directory \"" << path << "\" cannot be opened\n";
    return 6;
  }

  // Files
  std::ifstream file(Form("%s/%s", argv[2], argv[3]), ios::in);
  if (file.fail()) {
    std::cout << "file " << argv[2] << "/" << argv[3] << " not found\n";
    return 7;
  }
  std::ofstream outfile(Form("%s/%s.out", argv[2], argv[3]), ios::out);
  if (!outfile.is_open()) {
    std::cout << "unable to open output file " << argv[2] << "/" << argv[3] << ".out\n";
    return 8;
  }

  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);

  const double RTG_K = RTG_energy(Z);  // MeV

  // ROOT objects
  TFile *root_file = new TFile(Form("%s/%s.root", argv[2], argv[3]), "update");
  TTree *cascades = new TTree("cascades", "cascades");

  std::vector<double> Eg, Ee, Epair, Spin, Delta, Angle, Elevels;
  cascades->Branch("gammas",    &Eg);
  cascades->Branch("electrons", &Ee);
  cascades->Branch("pairs",     &Epair);
  cascades->Branch("spins",     &Spin);
  cascades->Branch("delta",     &Delta);
  cascades->Branch("angle",     &Angle);

  // W(theta) for cascade gamma–gamma
  TF1 *W = new TF1(
    "W(theta)",
    "1+[0]*ROOT::Math::legendre(2,TMath::Cos(x)) + [1]*ROOT::Math::legendre(4,TMath::Cos(x))",
    -TMath::Pi(), +TMath::Pi()
  );

  std::cout << "reading file " << argv[2] << "/" << argv[3] << std::endl;

  int iline = 0;
  std::vector<double> temp;
  std::string line;

  while (std::getline(file, line)) {
    ++iline;
    read_numbers_from_line(line, temp);

    // One cascade = 5 lines
    if (iline % 5 != 0) continue;

    if (temp.size() < 4) { temp.clear(); continue; }

    const int M = static_cast<int>(std::lround(temp.at(2)));
    if (M <= 0) { temp.clear(); continue; }

    // Layout per your original file:
    // [0]=J_init, [1]=parity/flag, [2]=M, [3]=E_init
    // Energies: temp[4 .. 4+M-1]  (M numbers; the last is 0)
    // Spins:    temp[4+M .. 4+2M-1]   (M)
    // IC:       temp[4+2M .. 4+3M-1]  (M)
    // Delta:    temp[4+3M .. 4+4M-1]  (M)
    const int iE0   = 4;
    const int iSpin = 4 + M;
    const int iIC   = 4 + 2*M;
    const int iDel  = 4 + 3*M;

    // Sanity bounds
    if (static_cast<int>(temp.size()) < 4 + 4*M) {
      // malformed block; skip
      temp.clear();
      continue;
    }

    // Clear per-cascade
    Eg.clear(); Ee.clear(); Epair.clear(); Spin.clear(); Delta.clear(); Angle.clear(); Elevels.clear();

    // We need Spin as size M+1: push initial J first, then post-transition spins
    const double J_initial = temp.at(0);
    Spin.push_back(J_initial);

    // Keep IC per transition
    std::vector<int> IC(M, 0);

    // Build ordered gamma sequence
    std::vector<GammaEm> gammas_seq;
    gammas_seq.reserve(2*M);

    int next_pair_group = 0;

    for (int t = 0; t < M; ++t) {
      // Transition energy difference dE:
      // t==0: dE = temp[3] (E_init) - temp[4] (first listed level)
      // t>0 : dE = temp[4+t-1] - temp[4+t]
      const double Ei = (t == 0) ? temp.at(3) : temp.at(iE0 + t - 1);
      const double Ef = temp.at(iE0 + t);
      const double dE = Ei - Ef;

      const double J_post = temp.at(iSpin + t);
      const int    ic     = static_cast<int>(std::lround(temp.at(iIC + t)));
      const double delt   = temp.at(iDel  + t);

      Spin.push_back(J_post);     // now Spin has size t+2 at this point
      Delta.push_back(delt);
      IC[t] = ic;

      if (is_gamma(ic)) {
        Eg.push_back(dE);
        gammas_seq.push_back(GammaEm{dE, GammaEm::Type::CASCADE, t, -1});
      } else if (is_pair(ic)) {
        Epair.push_back(dE);
        Eg.push_back(0.511);
        Eg.push_back(0.511);
        int pair_id = next_pair_group++;
        gammas_seq.push_back(GammaEm{0.511, GammaEm::Type::PAIR, t, pair_id});
        gammas_seq.push_back(GammaEm{0.511, GammaEm::Type::PAIR, t, pair_id});
      } else if (is_higher_el(ic)) {
        Ee.push_back(dE);
        Elevels.push_back(dE);
      } else if (is_Kel(ic)) {
        Ee.push_back(dE - RTG_K);
        Elevels.push_back(dE);
      } else {
        std::cerr << "Unexpected IC=" << ic << " on cascade line " << iline << " (transition " << t << ")\n";
      }
    }

    // Angles between adjacent emitted gammas
    Angle.clear();
    if (gammas_seq.size() >= 2) {
      for (size_t i = 0; i + 1 < gammas_seq.size(); ++i) {
        const GammaEm& g1 = gammas_seq[i];
        const GammaEm& g2 = gammas_seq[i+1];

        // (A) same pair transition -> pi
        if (g1.type == GammaEm::Type::PAIR && g2.type == GammaEm::Type::PAIR &&
            g1.trans_idx == g2.trans_idx && g1.pair_group_id == g2.pair_group_id) {
          Angle.push_back(TMath::Pi());
          continue;
        }

        // (B) consecutive cascade gamma transitions t and t+1 -> sample W
        if (g1.type == GammaEm::Type::CASCADE && g2.type == GammaEm::Type::CASCADE &&
            g2.trans_idx == g1.trans_idx + 1 &&
            is_gamma(IC[g1.trans_idx]) && is_gamma(IC[g2.trans_idx])) {

          const int t = g1.trans_idx;
          // Need Spin[t], Spin[t+1], Spin[t+2] — Spin size is M+1, so t+2 <= M
          if (t + 2 < static_cast<int>(Spin.size())) {
            const int L1 = static_cast<int>(std::lround(std::fabs(Spin.at(t)   - Spin.at(t+1))));
            const int L2 = static_cast<int>(std::lround(std::fabs(Spin.at(t+1) - Spin.at(t+2))));

            const double d1 = Delta.at(t);
            const double d2 = Delta.at(t+1);

            const double numB =
              Fk(2, L1, L1, Spin.at(t),   Spin.at(t+1))
              - 2*d1 * Fk(2, L1, L1+1, Spin.at(t),   Spin.at(t+1))
              + d1*d1 * Fk(2, L1+1, L1+1, Spin.at(t),   Spin.at(t+1));
            const double denB = 1.0 + d1*d1;
            const double Bk = numB / denB;

            const double numA =
              Fk(2, L2, L2, Spin.at(t+2), Spin.at(t+1))
              - 2*d2 * Fk(2, L2, L2+1, Spin.at(t+2), Spin.at(t+1))
              + d2*d2 * Fk(2, L2+1, L2+1, Spin.at(t+2), Spin.at(t+1));
            const double denA = 1.0 + d2*d2;
            const double Ak = numA / denA;

            W->SetParameter(0, Bk * Ak);
            W->SetParameter(1,
              Fk(4, L1, L1, Spin.at(t),   Spin.at(t+1)) *
              Fk(4, L2, L2, Spin.at(t+2), Spin.at(t+1))
            );

            Angle.push_back(W->GetRandom());
          } else {
            Angle.push_back(-1000.0);
          }
          continue;
        }

        // (C) any other adjacent gamma pair -> uncorrelated
        Angle.push_back(-1000.0);
      }
    }

    // Tree
    cascades->Fill();

    // Text output: N_gamma, all gamma Es, all (N_gamma-1) angles, N_levels, all level diffs
    if (!Eg.empty() || !Elevels.empty()) {
      outfile << Eg.size() << " ";
      for (double e : Eg) outfile << e << " ";
      for (double a : Angle) outfile << a << " ";
      outfile << Elevels.size() << " ";
      for (double el : Elevels) outfile << el << " ";
      outfile << "\n";
    }

    // Ready for next block
    temp.clear();

    // Progress logs
    const int n_casc = iline / 5;
    if (n_casc > 0) {
      bool is_decade = false;
      if (n_casc > 1) {
        double lg = std::log10(static_cast<double>(n_casc - 1));
        is_decade = (std::fabs(lg - std::floor(lg)) < 1e-12);
      }
      if (is_decade || (n_casc % 20000 == 0)) {
        std::cout << "done with " << n_casc << " cascades\n";
      }
    }
  }

  std::cout << "done reading " << argv[2] << "/" << argv[3] << std::endl;
  file.close();
  outfile.close();

  // ROOT persist & quick plots
  cascades->Write("cascades", TObject::kOverwrite);

  TCanvas *canv = new TCanvas();
  canv->Divide(3, 2);

  canv->cd(3);
  cascades->Draw(Form("angle>>angle_distribution(360,%.15f,%.15f)", -TMath::Pi(), +TMath::Pi()));

  canv->cd(4);
  gPad->SetLogy();
  cascades->Draw("gammas>>h_gammas_temp(1000,0,10)");
  if (auto *h_gammas = (TH1F*)gDirectory->Get("h_gammas_temp")) {
    h_gammas->SetDirectory(0);
    h_gammas->Write("h_gammas", TObject::kOverwrite);
  }

  canv->cd(6);
  gPad->SetLogy();
  cascades->Draw("pairs>>h_pairs(1000,0,10)");

  canv->cd(1);
  gPad->SetLogy();
  cascades->Draw("Sum$(gammas)>>h_g_sums_temp(1000,0,10)");
  if (auto *h_g_sums = (TH1F*)gDirectory->Get("h_g_sums_temp")) {
    h_g_sums->SetDirectory(0);
    h_g_sums->Write("h_g_sums", TObject::kOverwrite);
  }

  canv->cd(2);
  cascades->Draw("Length$(gammas)>>h_g_M_temp(10,-0.5,9.5)");
  if (auto *h_g_M = (TH1F*)gDirectory->Get("h_g_M_temp")) {
    h_g_M->Write("h_g_M", TObject::kOverwrite);
  }

  canv->cd(5);
  gPad->SetLogy();
  cascades->Draw("electrons>>h_elns(1000,0,10)");

  canv->SaveAs(Form("%s/%s.pdf", argv[2], argv[3]));

  root_file->Close();
  std::cout << "file " << root_file->GetName() << " was written\n";

  return 0;
}
