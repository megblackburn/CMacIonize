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

  const std::string filenames[CHIANTI_EXC_NUMSPECIES] = {
      "HI_line_cooling.dat",
      "HeI_line_cooling.dat",
      "HeII_line_cooling.dat"
  };

  for (int s = 0; s < CHIANTI_EXC_NUMSPECIES; ++s) {
    const std::string fullpath = std::string(CHIANTIEXCITATIONDATALOCATION) + filenames[s];
    std::ifstream infile(fullpath);
    cmac_assert_message(infile.is_open(), "Could not open %s", filenames[s].c_str());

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
          // Convert CGS [erg cm^3 s^-1] to SI [W m^3] using UnitConverter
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
    cmac_assert_message(n >= 2, "Insufficient data rows in %s", filenames[s].c_str());

    _min_logT[s] = _log_temperatures[s][0];
    _inverse_avg_dlogT[s] =
        static_cast< double >(n - 1) /
        (_log_temperatures[s][n - 1] - _min_logT[s]);
  }
}

