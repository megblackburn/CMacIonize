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
 * @file ChiantiExcitationData.hpp
 *
 * @brief Collect the data from the Chianti database for collisional excitation of metal ions and evaluates factors for recombination and bremsstrahlung cooling.
 *
 * @author Meg Blackburn (mgb27@st-andrews.ac.uk)
 */


#ifndef CHIANTIEXCITATIONDATA_HPP
#define CHIANTIEXCITATIONDATA_HPP

#include "Error.hpp"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <vector>

#define COOLING_CACHE_NUMBINS 801  // 10 K to 10^9 K at 0.01 dex spacing

enum ChiantiExcitationSpecies {
  CHIANTI_EXC_HI = 0,
  CHIANTI_EXC_HEI = 1,
  CHIANTI_EXC_HEII = 2,
  CHIANTI_EXC_NUMSPECIES = 3
};

struct CachedTempRates {
  double HI_exc;
  double HeI_exc;
  double HeII_exc;
  double gff_Z1;
  double gff_Z2;
  double recomb_Hp_A;
  double recomb_Hp_B;
  double recomb_Hep_A;
  double recomb_Hep_B;
  double recomb_Hep_dr;
  double recomb_Hepp_B;
  double q_CII_H0;
  double q_CII_e;
  double q10_OI_H0;
  double q20_OI_H0;
};

class ChiantiExcitationData {
private:
  double _min_logT;
  double _max_logT;
  double _inv_dlogT;

  // Contiguous 801-bin uniform log(T) cache for O(1) lookup
  double _HI_exc[COOLING_CACHE_NUMBINS];
  double _HeI_exc[COOLING_CACHE_NUMBINS];
  double _HeII_exc[COOLING_CACHE_NUMBINS];
  double _gff_Z1[COOLING_CACHE_NUMBINS];
  double _gff_Z2[COOLING_CACHE_NUMBINS];
  double _recomb_Hp_A[COOLING_CACHE_NUMBINS];
  double _recomb_Hp_B[COOLING_CACHE_NUMBINS];
  double _recomb_Hep_A[COOLING_CACHE_NUMBINS];
  double _recomb_Hep_B[COOLING_CACHE_NUMBINS];
  double _recomb_Hep_dr[COOLING_CACHE_NUMBINS];
  double _recomb_Hepp_B[COOLING_CACHE_NUMBINS];
  double _q_CII_H0[COOLING_CACHE_NUMBINS];
  double _q_CII_e[COOLING_CACHE_NUMBINS];
  double _q10_OI_H0[COOLING_CACHE_NUMBINS];
  double _q20_OI_H0[COOLING_CACHE_NUMBINS];

  static inline double interp_bin(const double *arr, uint_fast32_t idx, double fac) {
    return (1.0 - fac) * arr[idx] + fac * arr[idx + 1];
  }

public:
  ChiantiExcitationData();

  /**
   * @brief O(1) lookup of all temperature-only rates in a single call.
   * Performs only ONE std::log(temp) for all 15 rates combined.
   */
  inline CachedTempRates get_all_rates(const double temperature) const {
    const double logT = std::log(temperature);
    uint_fast32_t idx;
    double fac;

    if (logT <= _min_logT) {
      idx = 0;
      fac = 0.0;
    } else if (logT >= _max_logT) {
      idx = COOLING_CACHE_NUMBINS - 2;
      fac = 1.0;
    } else {
      const double pos = (logT - _min_logT) * _inv_dlogT;
      idx = std::min(static_cast<uint_fast32_t>(pos),
                     static_cast<uint_fast32_t>(COOLING_CACHE_NUMBINS - 2));
      fac = pos - idx;
    }

    CachedTempRates r;
    r.HI_exc        = (temperature >= 3500.0)  ? interp_bin(_HI_exc, idx, fac)        : 0.0;
    r.HeI_exc       = (temperature >= 9000.0)  ? interp_bin(_HeI_exc, idx, fac)       : 0.0;
    r.HeII_exc      = (temperature >= 20000.0) ? interp_bin(_HeII_exc, idx, fac)      : 0.0;
    r.gff_Z1        = interp_bin(_gff_Z1, idx, fac);
    r.gff_Z2        = interp_bin(_gff_Z2, idx, fac);
    r.recomb_Hp_A   = interp_bin(_recomb_Hp_A, idx, fac);
    r.recomb_Hp_B   = interp_bin(_recomb_Hp_B, idx, fac);
    r.recomb_Hep_A  = interp_bin(_recomb_Hep_A, idx, fac);
    r.recomb_Hep_B  = interp_bin(_recomb_Hep_B, idx, fac);
    r.recomb_Hep_dr = (temperature >= 25000.0) ? interp_bin(_recomb_Hep_dr, idx, fac) : 0.0;
    r.recomb_Hepp_B = interp_bin(_recomb_Hepp_B, idx, fac);
    r.q_CII_H0      = interp_bin(_q_CII_H0, idx, fac);
    r.q_CII_e       = interp_bin(_q_CII_e, idx, fac);
    r.q10_OI_H0     = interp_bin(_q10_OI_H0, idx, fac);
    r.q20_OI_H0     = interp_bin(_q20_OI_H0, idx, fac);
    return r;
  }
};

#endif // CHIANTIEXCITATIONDATA_HPP
