#include "ChiantiExcitationData.hpp"
#include "ChiantiExcitationDataLocation.hpp"
#include "UnitConverter.hpp"

#include <fstream>
#include <sstream>
#include <string>

ChiantiExcitationData::ChiantiExcitationData() {
  const double nH =
      UnitConverter::to_SI< QUANTITY_NUMBER_DENSITY >(1., "cm^-3");
  const double nH2inv = 1. / (nH * nH);

  std::string base_dir = std::string(CHIANTIEXCITATIONDATALOCATION);
  if (!base_dir.empty() && base_dir.back() != '/') {
    base_dir += '/';
  }

  const std::string filenames[CHIANTI_EXC_NUMSPECIES] = {
      "HI_line_cooling.dat",
      "HeI_line_cooling.dat",
      "HeII_line_cooling.dat"
  };

  for (int s = 0; s < CHIANTI_EXC_NUMSPECIES; ++s) {
    const std::string fullpath = base_dir + filenames[s];
    std::ifstream infile(fullpath);
    if (!infile.is_open()) {
      cmac_error("Could not open CHIANTI excitation file: %s", fullpath.c_str());
    }

    std::string line;
    while (std::getline(infile, line)) {
      if (line.empty() || line[0] == '#') {
        continue;
      }
      std::istringstream linestream(line);
      double temp = 0.0;
      double rate_raw = 0.0;
      if (linestream >> temp >> rate_raw) {
        if (temp > 0.0) {
          const double rate_si =
              UnitConverter::to_SI< QUANTITY_ENERGY_CHANGE_RATE >(
                  rate_raw, "erg cm^-3 s^-1") *
              nH2inv;
          _temperatures[s].push_back(temp);
          _log_temperatures[s].push_back(std::log(temp));
          _log_rates_si[s].push_back(std::log(std::max(rate_si, 1.0e-300)));
        }
      }
    }

    const size_t n = _temperatures[s].size();
    if (n < 2) {
      cmac_error("Insufficient data rows (%zu) in CHIANTI excitation file: %s",
                 n, fullpath.c_str());
    }

    _min_logT[s] = _log_temperatures[s][0];
    _inverse_avg_dlogT[s] =
        static_cast< double >(n - 1) /
        (_log_temperatures[s][n - 1] - _min_logT[s]);
  }
}

