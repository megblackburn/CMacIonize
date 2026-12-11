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
 * @file SingleStarPhotonSourceDistribution.hpp
 *
 * @brief PhotonSourceDistribution implementation containing a single stellar
 * source.
 *
 * @author Bert Vandenbroucke (bv7@st-andrews.ac.uk)
 */
#ifndef SINGLESTARPHOTONSOURCEDISTRIBUTION_HPP
#define SINGLESTARPHOTONSOURCEDISTRIBUTION_HPP

#include "Log.hpp"
#include "ParameterFile.hpp"
#include "PhotonSourceDistribution.hpp"
#include "RestartReader.hpp"
#include "RestartWriter.hpp"
#include "RecombinationRates.hpp"
#include "CrossSections.hpp"

/**
 * @brief General interface for photon source distribution functors.
 */
class SingleStarPhotonSourceDistribution : public PhotonSourceDistribution {
private:
  /*! @brief Position of the single stellar source (in m). */
  CoordinateVector<> _position;

  /*! @brief Luminosity of the single stellar source (in s^-1). */
  double _luminosity;
  double _initial_luminosity;

  // sources can move now
  double _velocity;

  bool _calculate_physical_luminosity_adjust;

  double _gamma;

  double _update_interval;

  double source_age = 0.0;

  double last_sf = 0.;

  double total_time = 0.;

  int_fast32_t iteration = 0;

  const double unit_Myr = 3.15576e13;


 // RecombinationRates *_recombination_rates;
 // CrossSections *_cross_sections;



  double get_mean_particle_mass(const double neutral_fraction) {
    return 0.5 *
          PhysicalConstants::get_physical_constant(
              PHYSICALCONSTANT_PROTON_MASS) *
          (1. + neutral_fraction);
  }


double find_stromgren_radius(const RecombinationRates &recombination_rates,
                             double cell_number_density,
                             double source_ionizing_luminosity,
                             double effective_temperature, double source_age,
                             double effective_sound_speed) {
  if (cell_number_density <= 0.0 || source_ionizing_luminosity <= 0.0 ||
      source_age <= 0.0) {
    return 0.0;
  }

  const double safe_temp = std::max(effective_temperature, 10.0);
  const double alpha_B =
      recombination_rates.get_recombination_rate(ION_H_n, safe_temp);
  if (alpha_B <= 0.0) {
    return 0.0;
  }

  const double recombination_time = 1.0 / (alpha_B * cell_number_density);
  double R_ST = std::cbrt((3.0 * source_ionizing_luminosity) /
                          (4.0 * M_PI * alpha_B * cell_number_density *
                           cell_number_density));

  const double exp_arg = std::min(source_age / recombination_time, 100.0);
  const double rad_fac = std::max(0.0, 1.0 - std::exp(-exp_arg));
  const double R_ST_rad_phase = R_ST * std::cbrt(rad_fac);

  // Use 10^4 K recombination time so D-phase transition aligns with d_phase_weight
  const double alpha_B_1e4 =
      recombination_rates.get_recombination_rate(ION_H_n, 1.0e4);
  const double t_rec_1e4 = (alpha_B_1e4 > 0.0)
                               ? (1.0 / (alpha_B_1e4 * cell_number_density))
                               : recombination_time;
  const double transition_threshold = 3.5 * t_rec_1e4;
  const double eta_D = 0.7;

  if (source_age >= transition_threshold && R_ST > 0.0) {
    const double d_fac =
        1.0 + (7.0 / 4.0) *
                  (eta_D * effective_sound_speed *
                   (source_age - transition_threshold) / R_ST);
    R_ST = R_ST * std::pow(std::max(1.0, d_fac), 4.0 / 7.0);
  } else {
    R_ST = R_ST_rad_phase;
  }

  return std::isfinite(R_ST) ? R_ST : 0.0;
}


double get_luminosity_adjust(const RecombinationRates &recombination_rates,
                             const CrossSections &cross_sections,
                             const HydroVariables &state,
                             double cell_number_density,
                             double source_ionizing_luminosity,
                             double temperature, double source_age,
                             double cell_neutral_fraction, double cell_dx,
                             double cell_volume) {
  if (cell_number_density <= 0.0 || cell_volume <= 0.0 ||
      source_ionizing_luminosity <= 0.0 || source_age <= 0.0) {
    return 0.0;
  }

  const double k_B =
      PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_BOLTZMANN);

  // 1. Ambient sound speed & velocity dispersion for subgrid turbulent PDF width
  const double safe_temp = std::max(temperature, 10.0);
  const double safe_xH = std::min(1.0, std::max(0.0, cell_neutral_fraction));
  const double ambient_mass = get_mean_particle_mass(safe_xH);
  const double ambient_cs =
      std::sqrt(k_B * safe_temp * _gamma / ambient_mass);

  const double dvxdx = state.primitive_gradients(1).x();
  const double dvxdy = state.primitive_gradients(1).y();
  const double dvxdz = state.primitive_gradients(1).z();
  const double dvydx = state.primitive_gradients(2).x();
  const double dvydy = state.primitive_gradients(2).y();
  const double dvydz = state.primitive_gradients(2).z();
  const double dvzdx = state.primitive_gradients(3).x();
  const double dvzdy = state.primitive_gradients(3).y();
  const double dvzdz = state.primitive_gradients(3).z();

  const double velocity_dispersion =
      cell_dx * std::sqrt((1.0 / 3.0) *
                          (dvxdx * dvxdx + dvxdy * dvxdy + dvxdz * dvxdz +
                           dvydx * dvydx + dvydy * dvydy + dvydz * dvydz +
                           dvzdx * dvzdx + dvzdy * dvzdy + dvzdz * dvzdz));

  const double b = 0.35;
  const double Mach =
      (ambient_cs > 0.0) ? (velocity_dispersion / ambient_cs) : 0.0;
  const double sigma_s =
      std::sqrt(std::max(0.0, std::log(1.0 + b * b * Mach * Mach)));

  // 1. Estimate recombination time at 10^4 K to separate R-phase from D-phase
  const double T_ion_floor = 1.0e4;
  const double alpha_B_1e4 =
      recombination_rates.get_recombination_rate(ION_H_n, T_ion_floor);
  const double t_rec = (alpha_B_1e4 > 0.0)
                           ? (1.0 / (alpha_B_1e4 * cell_number_density))
                           : 0.0;

  // 0.0 during R-phase (age < 3.5 * t_rec), transitions to 1.0 in D-phase
// Force D-phase (weight = 1.0) if the cell is already hot (>= 10^4 K)
const double d_phase_weight =
    (safe_temp >= T_ion_floor)
        ? 1.0
        : ((t_rec > 0.0)
               ? std::min(1.0, std::max(0.0, (source_age - 3.5 * t_rec) / (3.5 * t_rec)))
               : 0.0);


  // 2. Use actual cell temperature in R-phase (preserves original n=1 ramp),
  //    and blend smoothly to 10^4 K in D-phase so dense D-phase bubbles expand
  const double T_eff =
      (1.0 - d_phase_weight) * safe_temp + d_phase_weight * std::max(safe_temp, T_ion_floor);
  const double eff_cs =
      std::sqrt(k_B * T_eff * _gamma / get_mean_particle_mass(0.0));

  const double R_ST = find_stromgren_radius(
      recombination_rates, cell_number_density, source_ionizing_luminosity,
      T_eff, source_age, eff_cs);

  if (!(R_ST > 0.0)) {
    return 0.0;
  }

  // 3. Turbulent channel breakout (active in D-phase where sub-grid clumping traps fronts)
  const double R_cell = std::cbrt((3.0 * cell_volume) / (4.0 * M_PI));
  double f_turb = 0.0;
  if (sigma_s > 1.0e-8 && d_phase_weight > 0.0) {
    const double log_ncrit_n0 = 1.5 * std::log(R_ST / R_cell);
    const double erf_arg =
        (log_ncrit_n0 + 0.5 * sigma_s * sigma_s) / (std::sqrt(2.0) * sigma_s);
    f_turb = d_phase_weight * 0.5 * (1.0 + std::erf(erf_arg));
  }

  // 4. Regime-aware resolution radius:
  //    R_res = 2.5 * dx in R-phase -> 1.15 * dx in D-phase
  const double R_res = (2.5 - 1.35 * d_phase_weight) * cell_dx;
  const double vol_ratio = (R_ST * R_ST * R_ST) / (R_res * R_res * R_res);
  const double f_vol = 1.0 - std::exp(-std::min(vol_ratio, 100.0));

  const double luminosity_adjust_factor =
      f_turb + (1.0 - f_turb) * f_vol;



  return std::isfinite(luminosity_adjust_factor)
             ? std::min(1.0, std::max(0.0, luminosity_adjust_factor))
             : 0.0;
}



public:
  /**
   * @brief Constructor.
   *
   * @param position Position of the single stellar source (in m).
   * @param luminosity Luminosity of the single stellar source (in s^-1).
   * @param log Log to write logging information to.
   * @param calculate_physical_luminosity_adjust Whether to calculate the physical luminosity adjust.
   */
  SingleStarPhotonSourceDistribution(CoordinateVector<> position,
                                     double luminosity, double velocity, bool calculate_physical_luminosity_adjust, double gamma, double update_interval,
                                    Log *log = nullptr)
      : _position(position), _luminosity(luminosity), _velocity(velocity), _calculate_physical_luminosity_adjust(calculate_physical_luminosity_adjust), _gamma(gamma), _update_interval(update_interval) {

    if (log) {
      log->write_status(
          "Created SingleStarPhotonSourceDistribution at position [",
          _position.x(), " m, ", _position.y(), " m, ", _position.z(),
          " m], x velocity ", _velocity, " m/s with luminosity ", _luminosity, " s^-1.");
    }
    _initial_luminosity = _luminosity;
    
  }

  /**
   * @brief ParameterFile constructor.
   *
   * Parameters are:
   *  - position: Position of the stellar source (default: [0. pc, 0. pc, 0.
   *    pc])
   *  - luminosity: Ionizing luminosity of the source (default: 4.26e49 s^-1)
   *
   * @param params ParameterFile to read from.
   * @param log Log to write logging information to.
   */
  SingleStarPhotonSourceDistribution(ParameterFile &params, Log *log = nullptr)
      : SingleStarPhotonSourceDistribution(
            params.get_physical_vector< QUANTITY_LENGTH >(
                "PhotonSourceDistribution:position", "[0. pc, 0. pc, 0. pc]"),
            params.get_physical_value< QUANTITY_FREQUENCY >(
                "PhotonSourceDistribution:luminosity", "4.26e49 s^-1"),
            params.get_physical_value< QUANTITY_VELOCITY>(
                 "PhotonSourceDistribution:velocityx", "0.0 km s^-1"),
            params.get_value<bool>("PhotonSourceDistribution:calculate physical luminosity adjust", false),
            params.get_value<double>("Hydro:polytropic index", 5./3.),
            params.get_physical_value< QUANTITY_TIME >("PhotonSourceDistribution:update interval", "0.1 Myr"),
            log) {}

  /**
   * @brief Get the number of sources contained within this distribution.
   *
   * @return 1, as this distribution contains a single stellar source
   */
  virtual photonsourcenumber_t get_number_of_sources() const { return 1; }

  /**
   * @brief Get a valid position from the distribution.
   *
   * @param index Index of the photon source, must be in between 0 and
   * get_number_of_sources().
   * @return CoordinateVector of the single stellar source position (in m).
   */
  virtual CoordinateVector<> get_position(photonsourcenumber_t index) {
    return _position;
  };

  /**
   * @brief Get the weight of a photon source.
   *
   * @param index Index of the photon source, must be in between 0 and
   * get_number_of_sources().
   * @return Weight of the single photon source: 1.
   */
  virtual double get_weight(photonsourcenumber_t index) const { return 1.; }

  /**
   * @brief Get the luminosity of the single source.
   *
   * @return Luminosity (in s^-1).
   */
  virtual double get_total_luminosity() const { 
    return _luminosity;
  }

  virtual void write_snapshot_metadata(const std::string &filename,
                                       const double simulation_time) override {
#ifdef HAVE_HDF5
    if (filename.empty()) {
      return;
    }

    HDF5Tools::HDF5File file =
        HDF5Tools::open_file(filename, HDF5Tools::HDF5FILEMODE_APPEND);

    HDF5Tools::HDF5Group sources =
        HDF5Tools::create_group(file, "PhotonSources");

    const bool has_source = (_luminosity > 0.0 || _initial_luminosity > 0.0);
    uint32_t number_of_sources = has_source ? 1 : 0;
    double snapshot_time = simulation_time;
    double actual_lum = _initial_luminosity;
    double escaping_lum = _luminosity;

    std::string coordinate_units = "m";
    std::string luminosity_units = "s^-1";
    std::string age_units = "s";

    HDF5Tools::write_attribute< uint32_t >(
        sources, "NumberOfSources", number_of_sources);
    HDF5Tools::write_attribute< double >(
        sources, "SimulationTime", snapshot_time);
    HDF5Tools::write_attribute< double >(
        sources, "TotalStellarLuminosity", actual_lum);
    HDF5Tools::write_attribute< double >(
        sources, "TotalEscapingLuminosity", escaping_lum);
    HDF5Tools::write_attribute< std::string >(
        sources, "CoordinateUnits", coordinate_units);
    HDF5Tools::write_attribute< std::string >(
        sources, "IonizingLuminosityUnits", luminosity_units);
    HDF5Tools::write_attribute< std::string >(
        sources, "AgeUnits", age_units);

    if (has_source) {
      std::vector< CoordinateVector<> > pos_vec = {_position};
      std::vector< double > lum_vec = {actual_lum};
      std::vector< double > esc_lum_vec = {escaping_lum};
      std::vector< double > age_vec = {source_age};

      HDF5Tools::write_dataset< CoordinateVector<> >(
          sources, "Coordinates", pos_vec);
      HDF5Tools::write_dataset< double >(
          sources, "IonizingLuminosity", lum_vec);
      HDF5Tools::write_dataset< double >(
          sources, "EscapingIonizingLuminosity", esc_lum_vec);
      HDF5Tools::write_dataset< double >(
          sources, "Age", age_vec);
    }

    HDF5Tools::close_group(sources);
    HDF5Tools::close_file(file);
#else
    (void)filename;
    (void)simulation_time;
#endif
  }




  virtual void float_sources(DensitySubGridCreator< HydroDensitySubGrid > *grid_creator, double timestep) {

     _position[0] += _velocity*timestep;


  }


  virtual bool update(DensitySubGridCreator< HydroDensitySubGrid > *grid_creator, const RecombinationRates *recombination_rates, const CrossSections *cross_sections, double actual_timestep) override {

    source_age += actual_timestep;
    total_time += actual_timestep;
    bool updated = false;
    
    std::cout<<"within update function" << std::endl;

    // update the luminosity adjust factor of all sources
    if (_calculate_physical_luminosity_adjust) {
      std::cout<< "calculating luminosity adjust factor at time " << total_time << std::endl;
      if (iteration == 0 || (total_time - last_sf >=  _update_interval || _update_interval < 0.)) {
        std::cout<< "Updating luminosity adjust factor for single star source at time " << total_time << std::endl;
        double luminosity_adjust_factor = 1.0;
        
            if (grid_creator->get_box().inside(_position)) {
            auto grid = grid_creator->get_subgrid(_position);
            auto cell = (*grid).get_hydro_cell(_position);
            const HydroVariables &state = cell.get_hydro_variables();

            double cell_num_dens = cell.get_ionization_variables().get_number_density();
            double cell_temp = cell.get_ionization_variables().get_temperature();
            double cell_neutral_frac = cell.get_ionization_variables().get_ionic_fraction(ION_H_n);

            double cell_volume = cell.get_volume();
            double cell_dx = std::pow(cell_volume, 1./3.);

            luminosity_adjust_factor = get_luminosity_adjust(*recombination_rates, *cross_sections, state, cell_num_dens, _initial_luminosity, cell_temp, source_age, cell_neutral_frac, cell_dx, cell_volume);
            _luminosity = _initial_luminosity * luminosity_adjust_factor;
          }
        
        iteration += 1;
        last_sf = total_time;
        updated = true;
        std::cout<< "Updated luminosity adjust factor for single star source to " << _luminosity << "with adjust factor " << luminosity_adjust_factor << std::endl;
      }
    }

    return updated;
  }

  /**
   * @brief Write the distribution to the given restart file.
   *
   * @param restart_writer RestartWriter to use.
   */
  virtual void write_restart_file(RestartWriter &restart_writer) const {

    _position.write_restart_file(restart_writer);
    restart_writer.write(_luminosity);
  }

  /**
   * @brief Restart constructor.
   *
   * @param restart_reader Restart file to read from.
   */
  inline SingleStarPhotonSourceDistribution(RestartReader &restart_reader)
      : _position(restart_reader),
        _luminosity(restart_reader.read< double >()) {}
};

#endif // PHOTONSOURCEDISTRIBUTION_HPP
