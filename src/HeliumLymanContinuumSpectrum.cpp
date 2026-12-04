/*******************************************************************************
 * This file is part of CMacIonize
 * Copyright (C) 2016 Bert Vandenbroucke (bert.vandenbroucke@gmail.com)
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
 * @file HeliumLymanContinuumSpectrum.cpp
 *
 * @brief HeliumLymanContinuumSpectrum implementation.
 *
 * We do not care about units inside this class, and just use the internal units
 * as they were used in Kenny's code. However, we do convert the frequency when
 * it leaves the class, so that the outer world does not need to know about our
 * strange unit system.
 *
 * @author Bert Vandenbroucke (bv7@st-andrews.ac.uk)
 */
#include "HeliumLymanContinuumSpectrum.hpp"
#include "CrossSections.hpp"
#include "ElementNames.hpp"
#include "PhysicalConstants.hpp"
#include "Utilities.hpp"
#include <cmath>

/**
 * @brief Constructor.
 *
 * Fills the precalculated tables.
 *
 * @param cross_sections Photoionization cross sections.
 */
HeliumLymanContinuumSpectrum::HeliumLymanContinuumSpectrum(
    const CrossSections &cross_sections) {

  const uint_fast32_t num_temp = 256;
  const uint_fast32_t num_freq = HELIUMLYMANCONTINUUMSPECTRUM_NUMFREQ;

  // allocate memory for the data tables
  _frequency.resize(num_freq, 0.);
  _temperature.resize(num_temp, 0.);
  _cumulative_distribution.resize(
      num_temp, std::vector< double >(num_freq, 0.));

  // some constants
  // 24.6 eV in Hz (1.81 x 13.6 eV)
  const double min_frequency = 1.81 * 3.288465385e15;
  // 284.0 eV in Hz
  const double max_frequency = (284.0 / 13.6) * 3.288465385e15;
  // Planck constant (in J s)
  const double planck_constant =
      PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_PLANCK);
  // Boltzmann constant (in J s^-1)
  const double boltzmann_constant =
      PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_BOLTZMANN);

  // set up the frequency bins
  for (uint_fast32_t i = 0; i < num_freq; ++i) {
    _frequency[i] =
        min_frequency + i * (max_frequency - min_frequency) / (num_freq - 1.);
  }

  // set up the temperature bins and precompute the spectrum
  // logarithmically spaced from 1,500 K to 10^8 K
  const double log_T_min = std::log(1500.);
  const double log_T_max = std::log(1.e8);
  for (uint_fast32_t iT = 0; iT < num_temp; ++iT) {
    _cumulative_distribution[iT][0] = 0.;
    const double frac = (iT + 0.5) / static_cast< double >(num_temp);
    _temperature[iT] = std::exp(log_T_min + frac * (log_T_max - log_T_min));
    // precompute the spectrum for this temperature
    for (uint_fast32_t inu = 1; inu < num_freq; ++inu) {
      // first do the lower edge of the frequency interval
#ifdef HAS_HELIUM
      double xsecHe =
          cross_sections.get_cross_section(ION_He_n, _frequency[inu - 1]);
#else
      double xsecHe = 0.;
#endif
      // Wood, Mathis & Ercolano (2004), equation (8)
      // note that we ignore all constant prefactors, since we normalize the
      // spectrum afterwards
      // note that the temperature prefactor is also constant within a
      // temperature table and since we normalize temperature tables, we can
      // also ignore it here
      const double jHeIi1 =
          _frequency[inu - 1] * _frequency[inu - 1] * _frequency[inu - 1] *
          xsecHe *
          std::exp(-(planck_constant * (_frequency[inu - 1] - min_frequency)) /
                   (boltzmann_constant * _temperature[iT]));
      // now do the upper edge of the interval
#ifdef HAS_HELIUM
      xsecHe = cross_sections.get_cross_section(ION_He_n, _frequency[inu]);
#endif
      const double jHeIi2 =
          _frequency[inu] * _frequency[inu] * _frequency[inu] * xsecHe *
          std::exp(-(planck_constant * (_frequency[inu] - min_frequency)) /
                   (boltzmann_constant * _temperature[iT]));
      // the spectrum in the bin is computed using a simple linear quadrature
      // rule
      // we convert the energy spectrum to a number spectrum by dividing by the
      // frequency
      _cumulative_distribution[iT][inu] =
          0.5 * (jHeIi1 / _frequency[inu - 1] + jHeIi2 / _frequency[inu]) *
          (_frequency[inu] - _frequency[inu - 1]);
    }

    // make cumulative
    for (uint_fast32_t inu = 1; inu < num_freq; ++inu) {
      _cumulative_distribution[iT][inu] =
          _cumulative_distribution[iT][inu - 1] +
          _cumulative_distribution[iT][inu];
    }

    // normalize
    for (uint_fast32_t inu = 0; inu < num_freq; ++inu) {
      _cumulative_distribution[iT][inu] /=
          _cumulative_distribution[iT][num_freq - 1];
    }
  }
}

/**
 * @brief Sample a random frequency from the spectrum.
 *
 * We first locate the given temperature value in the temperature table. Then we
 * generate a random uniform number and locate it in the two cumulative
 * distributions that border the temperature value. The sampled frequency is
 * then given by linear interpolation on the temperature and frequency tables.
 *
 * @param random_generator RandomGenerator to use.
 * @param temperature Temperature of the cell that reemits the photon (in K).
 * @return Random frequency (in Hz).
 */
double HeliumLymanContinuumSpectrum::get_random_frequency(
    RandomGenerator &random_generator, double temperature) const {

  const uint_fast32_t num_temp =
      static_cast< uint_fast32_t >(_temperature.size());
  const uint_fast32_t num_freq =
      static_cast< uint_fast32_t >(_frequency.size());

  // Clamp temperature to table bounds to prevent unphysical linear extrapolation
  temperature = std::max(_temperature.front(),
                         std::min(temperature, _temperature.back()));

  const uint_fast32_t iT =
      Utilities::locate(temperature, _temperature.data(), num_temp);
  const double x = random_generator.get_uniform_random_double();
  const uint_fast32_t inu1 =
      Utilities::locate(x, _cumulative_distribution[iT].data(), num_freq);
  const uint_fast32_t inu2 =
      Utilities::locate(x, _cumulative_distribution[iT + 1].data(), num_freq);
  const double frequency =
      _frequency[inu1] + (temperature - _temperature[iT]) *
                             (_frequency[inu2] - _frequency[inu1]) /
                             (_temperature[iT + 1] - _temperature[iT]);
  return frequency;
}

/**
 * @brief Get the total ionizing flux of the spectrum.
 *
 * @warning This method is currently not used and therefore not implemented.
 *
 * @return Total ionizing flux (in m^-2 s^-1).
 */
double HeliumLymanContinuumSpectrum::get_total_flux() const {
  cmac_error(
      "HeliumLymanContinuumSpectrum::get_total_flux() is not implemented!");
  return 0.;
}
