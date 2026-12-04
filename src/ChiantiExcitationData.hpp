#ifndef CHIANTIEXCITATIONDATA_HPP
#define CHIANTIEXCITATIONDATA_HPP

#include "Error.hpp"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <iostream>
#include <vector>

/*! @brief Species indices for CHIANTI collisional excitation tables. */
enum ChiantiExcitationSpecies {
  CHIANTI_EXC_HI = 0,
  CHIANTI_EXC_HEI = 1,
  CHIANTI_EXC_HEII = 2,
  CHIANTI_EXC_NUMSPECIES = 3
};

class ChiantiExcitationData {
private:
  std::vector< double > _temperatures[CHIANTI_EXC_NUMSPECIES];
  std::vector< double > _log_temperatures[CHIANTI_EXC_NUMSPECIES];
  std::vector< double > _log_rates_si[CHIANTI_EXC_NUMSPECIES];

  double _min_logT[CHIANTI_EXC_NUMSPECIES];
  double _inverse_avg_dlogT[CHIANTI_EXC_NUMSPECIES];

  inline void find_temperature_interval(const ChiantiExcitationSpecies species,
                                        const double temperature,
                                        uint_fast32_t &ilow,
                                        uint_fast32_t &ihigh,
                                        double &fac) const {
    const auto &temps = _temperatures[species];
    const uint_fast32_t n = static_cast< uint_fast32_t >(temps.size());

    if (temperature <= temps[0]) {
      ilow = 0;
      ihigh = 1;
      fac = 0.0;
      return;
    }
    if (temperature >= temps[n - 1]) {
      ilow = n - 2;
      ihigh = n - 1;
      fac = 1.0;
      return;
    }

    const double logT = std::log(temperature);
    ilow = static_cast< uint_fast32_t >((logT - _min_logT[species]) *
                                        _inverse_avg_dlogT[species]);
    if (ilow >= n - 1) {
      ilow = n - 2;
    }
    if (temperature < temps[ilow]) {
      ihigh = ilow;
      ilow = 0;
    } else {
      ihigh = n - 1;
    }
    while ((ihigh - ilow) != 1) {
      uint_fast32_t imid = (ilow + ihigh) >> 1;
      if (temperature >= temps[imid]) {
        ilow = imid;
      } else {
        ihigh = imid;
      }
    }

    const auto &log_temps = _log_temperatures[species];
    fac = (logT - log_temps[ilow]) / (log_temps[ihigh] - log_temps[ilow]);
  }

public:
  ChiantiExcitationData();

  inline double get_cooling_rate(const ChiantiExcitationSpecies species,
                                 const double temperature) const {
    if (temperature <= _temperatures[species][0]) {
      return 0.0;
    }
    uint_fast32_t ilow, ihigh;
    double fac;
    find_temperature_interval(species, temperature, ilow, ihigh, fac);

    const double log_rate =
        (1.0 - fac) * _log_rates_si[species][ilow] +
        fac * _log_rates_si[species][ihigh];
    const double rate = std::exp(log_rate);
    cmac_assert(rate == rate);
    return (rate > 1.0e-290) ? rate : 0.0;
  }

  inline double get_HI_cooling_rate(const double temperature) const {
    return get_cooling_rate(CHIANTI_EXC_HI, temperature);
  }

  inline double get_HeI_cooling_rate(const double temperature) const {
    return get_cooling_rate(CHIANTI_EXC_HEI, temperature);
  }

  inline double get_HeII_cooling_rate(const double temperature) const {
    return get_cooling_rate(CHIANTI_EXC_HEII, temperature);
  }

  double get_minimum_temperature(const ChiantiExcitationSpecies species) const {
    return _temperatures[species].front();
  }

  double get_maximum_temperature(const ChiantiExcitationSpecies species) const {
    return _temperatures[species].back();
  }
};

#endif // CHIANTIEXCITATIONDATA_HPP
