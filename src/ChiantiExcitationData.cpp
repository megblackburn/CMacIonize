/*******************************************************************************
 * This file is part of CMacIonize
 * Copyright (C) 2020 Bert Vandenbroucke (bert.vandenbroucke@gmail.com)
 *
 * CMacIonize is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Affero General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * CMacIonize is distributed in the hope that it will be useful,
 * but WITOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with CMacIonize. If not, see <http://www.gnu.org/licenses/>.
 ******************************************************************************/

/**
 * @file ChiantiExcitationData.cpp
 *
 * @brief Collect the data from the Chianti database for collisional excitation of metal ions and evaluates factors for recombination and bremsstrahlung cooling.
 *
 * @author Meg Blackburn (mgb27@st-andrews.ac.uk)
 */

#include "ChiantiExcitationData.hpp"
#include "ChiantiExcitationDataLocation.hpp"
#include "PhysicalConstants.hpp"
#include "UnitConverter.hpp"

#include <fstream>
#include <sstream>
#include <string>

namespace {

double eval_van_hoof_gff(int Z, double T) {
  static const double gff_tab[] = {
      1.102, 1.108, 1.118, 1.135, 1.161, 1.201, 1.258, 1.331,
      1.410, 1.442, 1.394, 1.298, 1.204, 1.135, 1.090, 1.061, 1.042
  };
  const double gamma2 = (157809.1 * Z * Z) / T;
  const double lg2 = std::min(4.0, std::max(-4.0, std::log10(gamma2)));
  const double pos = (lg2 - (-4.0)) / 0.5;
  const int idx = std::min(static_cast<int>(pos), 15);
  const double frac = pos - idx;
  return (1.0 - frac) * gff_tab[idx] + frac * gff_tab[idx + 1];
}

double eval_hydrogenic_recomb(int Z, double T, bool case_A, double kB) {
  const double Z2 = static_cast<double>(Z * Z);
  const double Tz = T / Z2;
  const double T_eV_scaled = Tz / 11604.518;
  if (case_A) {
    const double sq0 = std::sqrt(Tz / 3.148);
    const double sq1 = std::sqrt(Tz / 7.036e5);
    const double alpha_si = Z * 7.982e-17 / (sq0 * std::pow(1.0 + sq0, 0.252) * std::pow(1.0 + sq1, 1.748));
    const double f_A = 8.655 * std::pow(T_eV_scaled, -0.5432) / (1.0 + 10.18 * std::pow(T_eV_scaled, -0.5342));
    return f_A * kB * T * alpha_si;
  } else {
    const double lam = 315614.0 / Tz;
    const double alpha_si = Z * 2.753e-20 * std::pow(lam, 1.500) / std::pow(1.0 + std::pow(lam / 2.740, 0.407), 2.242);
    const double f_B = 2.560 * std::pow(T_eV_scaled, -0.4230) / (1.0 + 2.914 * std::pow(T_eV_scaled, -0.4191));
    return f_B * kB * T * alpha_si;
  }
}

double eval_Hep_recomb(double T, double kB, bool case_A) {
  const double sq0 = std::sqrt(T / 15.54);
  const double sq1 = std::sqrt(T / 3.676e7);
  const double alpha_HeI_A = 3.294e-17 / (sq0 * std::pow(1.0 + sq0, 0.309) * std::pow(1.0 + sq1, 1.691));
  const double T_eV = T / 11604.518;
  if (case_A) {
    const double f_A = 2.354 * std::pow(T_eV, -0.3367) *
                       ((1.0 + 21.33 * std::pow(T_eV, -0.5675)) / (1.0 + 62.80 * std::pow(T_eV, -0.8875)));
    return f_A * kB * T * alpha_HeI_A;
  } else {
    const double T4 = T * 1.0e-4;
    const double alpha_1s = 1.54e-19 * std::pow(T4, -0.486) / (1.0 + std::pow(T / 3.0e5, 0.8));
    const double alpha_HeI_B = std::max(0.0, alpha_HeI_A - alpha_1s);
    const double f_B = 1.011e4 * std::pow(T_eV, -1.348 - 4.330e-3 * std::log10(T_eV)) /
                       (1.0 + 1.462e4 * std::pow(T_eV, -1.285));
    return f_B * kB * T * alpha_HeI_B;
  }
}

} // namespace

ChiantiExcitationData::ChiantiExcitationData() {
  const double nH = UnitConverter::to_SI< QUANTITY_NUMBER_DENSITY >(1., "cm^-3");
  const double nH2inv = 1. / (nH * nH);
  const double kB = PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_BOLTZMANN);

  std::string base_dir = std::string(CHIANTIEXCITATIONDATALOCATION);
  if (!base_dir.empty() && base_dir.back() != '/') {
    base_dir += '/';
  }

  // 1. Load raw CHIANTI excitation tables into temporary vectors
  std::vector<double> raw_logT[CHIANTI_EXC_NUMSPECIES];
  std::vector<double> raw_logR[CHIANTI_EXC_NUMSPECIES];
  const std::string filenames[CHIANTI_EXC_NUMSPECIES] = {
      "HI_line_cooling.dat", "HeI_line_cooling.dat", "HeII_line_cooling.dat"
  };

  for (int s = 0; s < CHIANTI_EXC_NUMSPECIES; ++s) {
    const std::string fullpath = base_dir + filenames[s];
    std::ifstream infile(fullpath);
    if (!infile.is_open()) {
      cmac_error("Could not open CHIANTI excitation file: %s", fullpath.c_str());
    }
    std::string line;
    while (std::getline(infile, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream linestream(line);
      double temp = 0.0, rate_raw = 0.0;
      if ((linestream >> temp >> rate_raw) && temp > 0.0) {
        const double rate_si =
            UnitConverter::to_SI< QUANTITY_ENERGY_CHANGE_RATE >(rate_raw, "erg cm^-3 s^-1") * nH2inv;
        raw_logT[s].push_back(std::log(temp));
        raw_logR[s].push_back(std::log(std::max(rate_si, 1.0e-300)));
      }
    }
    if (raw_logT[s].size() < 2) {
      cmac_error("Insufficient rows in CHIANTI excitation file: %s", fullpath.c_str());
    }
  }

  auto interp_raw_chianti = [&](int s, double logT) -> double {
    if (logT <= raw_logT[s].front()) return 0.0;
    if (logT >= raw_logT[s].back()) return std::exp(raw_logR[s].back());
    auto it = std::lower_bound(raw_logT[s].begin(), raw_logT[s].end(), logT);
    const size_t hi = std::distance(raw_logT[s].begin(), it);
    const size_t lo = hi - 1;
    const double fac = (logT - raw_logT[s][lo]) / (raw_logT[s][hi] - raw_logT[s][lo]);
    const double val = std::exp((1.0 - fac) * raw_logR[s][lo] + fac * raw_logR[s][hi]);
    return (val > 1.0e-290) ? val : 0.0;
  };

  // 2. Populate uniform 801-point log(T) cache from 10 K to 10^9 K
  _min_logT = std::log(10.0);
  _max_logT = std::log(1.0e9);
  _inv_dlogT = static_cast<double>(COOLING_CACHE_NUMBINS - 1) / (_max_logT - _min_logT);

  for (int i = 0; i < COOLING_CACHE_NUMBINS; ++i) {
    const double logT = _min_logT + (i / _inv_dlogT);
    const double T = std::exp(logT);

    _HI_exc[i]        = interp_raw_chianti(CHIANTI_EXC_HI, logT);
    _HeI_exc[i]       = interp_raw_chianti(CHIANTI_EXC_HEI, logT);
    _HeII_exc[i]      = interp_raw_chianti(CHIANTI_EXC_HEII, logT);
    _gff_Z1[i]        = eval_van_hoof_gff(1, T);
    _gff_Z2[i]        = eval_van_hoof_gff(2, T);
    _recomb_Hp_A[i]   = eval_hydrogenic_recomb(1, T, true, kB);
    _recomb_Hp_B[i]   = eval_hydrogenic_recomb(1, T, false, kB);
    _recomb_Hep_A[i]  = eval_Hep_recomb(T, kB, true);
    _recomb_Hep_B[i]  = eval_Hep_recomb(T, kB, false);
    _recomb_Hep_dr[i] = 1.24e-26 * std::pow(T, -1.5) * std::exp(-470000.0 / T) *
                        (1.0 + 0.3 * std::exp(-94000.0 / T));
    _recomb_Hepp_B[i] = eval_hydrogenic_recomb(2, T, false, kB);
    _q_CII_H0[i]      = 8.0e-16 * std::pow(T / 100.0, 0.07);
    _q_CII_e[i]       = 3.8e-13 * std::pow(T / 100.0, -0.5);
    _q10_OI_H0[i]     = 9.2e-17 * std::pow(T / 100.0, 0.67);
    _q20_OI_H0[i]     = 4.3e-17 * std::pow(T / 100.0, 0.67);
  }
}


