/*******************************************************************************
 * This file is part of CMacIonize
 * Copyright (C) 2018 Bert Vandenbroucke (bert.vandenbroucke@gmail.com)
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
 * @file TimeDependentHeliumDiffusePhotonSourceDistribution.hpp
 *
 * @brief TimeDependentHeliumDiffusePhotonSourceDistribution.
 *
 * @author Meg Blackburn (mgb27@st-andrews.ac.uk)
 */
#ifndef TIMEDEPENDENTHELIUMDIFFUSEPHOTONSOURCEDISTRIBUTION_HPP
#define TIMEDEPENDENTHELIUMDIFFUSEPHOTONSOURCEDISTRIBUTION_HPP

#include "PhysicalConstants.hpp"
#include "Log.hpp"
#include "ParameterFile.hpp"
#include "HeliumDiffusePhotonSourceDistribution.hpp"
#include "RandomGenerator.hpp"
#include "HeliumLymanContinuumSpectrum.hpp"
#include "HeliumTwoPhotonContinuumSpectrum.hpp"
#include "HydrogenLymanContinuumSpectrum.hpp"
#include "RecombinationRates.hpp"
#include "CrossSections.hpp"
#include "Abundances.hpp"

#include <algorithm>
#include <cinttypes>
#include <fstream>
#include <unistd.h>
#include <vector>
#include <sys/stat.h>


/**
 * @brief Emission from time-dependent recombination of helium in 4 channels.
 * He I Lyman continuum
 * He I two-photon continuum
 * He 2^3S to 1^1S line emission at 19.8 eV
 * He I Lyman alpha 
 */
class TimeDependentHeliumDiffusePhotonSourceDistribution : public HeliumDiffusePhotonSourceDistribution {
private:

  std::vector< double> _snap_diffuse_source_luminosities;
  std::vector< CoordinateVector<> > _snap_diffuse_source_positions;
  std::vector< double> _snap_diffuse_photons;
  std::vector< uint32_t > _snap_diffuse_source_channel;
  
  std::vector< double> _diffuse_source_luminosities;
  std::vector< CoordinateVector<> > _diffuse_source_positions;
  std::vector< size_t > _diffuse_source_subgrid_indices;
  std::vector< double> _diffuse_photons;
  std::vector< uint32_t > _diffuse_source_channel;

  double _total_time = 0.;

  double _last_sf = 0.;

  double _total_diffuse_luminosity = 0.;
  double _total_diffuse_photons = 0.;

  /*! @brief RecombinationRates used to calculate ionic fractions. */
  const RecombinationRates &_recombination_rates;

  const CrossSections &_cross_sections;


  const Abundances &_abundances;

  /*! @brief Helium Lyman continuum spectrum. */
  const HeliumLymanContinuumSpectrum _HeLyc_spectrum;
  const HeliumTwoPhotonContinuumSpectrum _He2pc_spectrum;
  const HydrogenLymanContinuumSpectrum _HLyc_spectrum;

  const bool _restart_flag;
  const double _restart_time;
  const double _update_interval;


  RandomGenerator _random_generator;


  Log *_log;
 

public:
  /**
   * @brief Constructor.
   */
  inline TimeDependentHeliumDiffusePhotonSourceDistribution(
      const RecombinationRates &recombination_rates,
      const CrossSections &cross_sections,
      const Abundances &abundances,
      const bool restart_flag, const double restart_time,
      const double update_interval,
      Log *log = nullptr)
      : _recombination_rates(recombination_rates), _cross_sections(cross_sections), _abundances(abundances), _HeLyc_spectrum(cross_sections), _He2pc_spectrum(), _HLyc_spectrum(cross_sections), _restart_flag(restart_flag), _restart_time(restart_time), _update_interval(update_interval), _log(log){

    
    if (_restart_flag == true) {
      _total_time += _restart_time;
      _last_sf = _total_time;
      std::cout<< "total time: " << _total_time << " | restart time: " << _restart_time 
       << std::endl;
    }
  }



  // -----------------------------------------------

  /**
   * @brief ParameterFile constructor.
   *
   * @param params ParameterFile to read from.
   * @param log Log to write logging info to.
   */
  TimeDependentHeliumDiffusePhotonSourceDistribution(ParameterFile &params, RecombinationRates &recombination_rates, CrossSections &cross_sections, Abundances &abundances, Log *log = nullptr)
      : TimeDependentHeliumDiffusePhotonSourceDistribution(recombination_rates, cross_sections, abundances,
        params.get_value< bool >("TaskBasedRadiationHydrodynamicsSimulation:restart flag", false),
        params.get_physical_value< QUANTITY_TIME >("PhotonSourceDistribution:restart time", "0. Myr"),
        params.get_physical_value< QUANTITY_TIME >("TaskBasedRadiationHydrodynamicsSimulation:radiation time", "0.1 Myr"),
        log) {}


  /**
   * @brief Virtual destructor.
   */
  virtual ~TimeDependentHeliumDiffusePhotonSourceDistribution() {}

  


  /**
   * @brief Append live stars and supernovae since the previous snapshot.
   */
  virtual void write_snapshot_diffuse_metadata(const std::string &filename,
                                      double simulation_time) override {
#ifdef HAVE_HDF5
    if (filename.empty()) {
      return;
    }
    cmac_assert(_snap_diffuse_source_positions.size() == _snap_diffuse_source_luminosities.size());
    HDF5Tools::HDF5File file =
        HDF5Tools::open_file(filename, HDF5Tools::HDF5FILEMODE_APPEND);

    HDF5Tools::HDF5Group diffuse_sources =
        HDF5Tools::create_group(file, "DiffuseHeliumPhotonSources");
    uint32_t number_of_sources = _snap_diffuse_source_positions.size();
    std::string coordinate_units = "m";
    std::string luminosity_units = "s^-1";
    std::string photons_units = "";
    std::string frequency_units = "Hz";

    double total_diffuse_luminosity = get_total_diffuse_luminosity();

    HDF5Tools::write_attribute< uint32_t >(
      diffuse_sources, "NumberOfDiffuseSources", number_of_sources);
    HDF5Tools::write_attribute< double >(
      diffuse_sources, "SimulationTime", simulation_time);
    HDF5Tools::write_attribute< double >(
      diffuse_sources, "TotalDiffuseLuminosity", total_diffuse_luminosity);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "CoordinateUnits", coordinate_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "IonizingLuminosityUnits", luminosity_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "NumberOfPhotonsUnits", photons_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "FrequencyUnits", frequency_units);
    if (!_snap_diffuse_source_positions.empty()) {
      HDF5Tools::write_dataset< CoordinateVector<> >(
          diffuse_sources, "DiffuseCoordinates", _snap_diffuse_source_positions);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "DiffuseIonizingLuminosity", _snap_diffuse_source_luminosities);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "DiffuseNumberOfPhotons", _snap_diffuse_photons);
      HDF5Tools::write_dataset< uint32_t >(
          diffuse_sources, "DiffuseHeChannel", _snap_diffuse_source_channel);
    }
    HDF5Tools::close_group(diffuse_sources);
    HDF5Tools::close_file(file);

    // Only clear after the HDF5 file was closed successfully.
    _snap_diffuse_source_positions.clear();
    _snap_diffuse_source_luminosities.clear();
    _snap_diffuse_photons.clear();
    _snap_diffuse_source_channel.clear();
#else
    (void)filename;
    (void)simulation_time;
#endif
  }


  /**
   * @brief Get the total luminosity of all sources together.
   *
   * @return Total luminosity (in s^-1).
   */


  virtual double get_total_diffuse_luminosity() const {
    return _total_diffuse_luminosity;
  }

    /**
   * @brief Get the total number of diffuse photons.
   *
   * @return Total number of diffuse photons.
   */


  virtual double get_total_diffuse_photons() const {
    return _total_diffuse_photons;
  }

  virtual double get_diffuse_cell_luminosity(photonsourcenumber_t index) const {
    return _diffuse_source_luminosities[index];
  }

    /**
   * @brief Get a valid position from the distribution.
   *
   * @param index Index of the photon source, must be in between 0 and
   * get_number_of_sources().
   * @return CoordinateVector of a valid and photon source position (in m).
   */
  virtual CoordinateVector<> get_diffuse_position(photonsourcenumber_t index) {
    return _diffuse_source_positions[index];
  }

    /**
   * @brief Get the number of sources contained within this distribution.
   *
   * The PhotonSourceDistribution will return exactly this number of valid
   * and unique positions by successive application of operator().
   *
   * @return Number of sources.
   */
  virtual photonsourcenumber_t get_number_of_diffuse_sources() const {
    return _diffuse_source_positions.size();
  }


  double get_diffuse_photon_channel(photonsourcenumber_t index) {
    return _diffuse_source_channel[index];
  }

  /**
   * @brief Get the weight of a photon source.
   *
   * @param index Index of the photon source, must be in between 0 and
   * get_number_of_sources().
   * @return Weight of the photon source, used to determine how many photons are
   * emitted from this particular source.
   */
  virtual double get_diffuse_weight(photonsourcenumber_t index) const {
    return _total_diffuse_luminosity > 0.0 ?
        _diffuse_source_luminosities[index] / _total_diffuse_luminosity : 0.0;
  }

  virtual size_t get_diffuse_subgrid_index(photonsourcenumber_t index) const override {
    return _diffuse_source_subgrid_indices[index];
  }

  /**
   * @brief Update the distribution after the system moved to the given time.
   *
   * @param simulation_time Current simulation time (in s).
   * @return True if the distribution changed, false otherwise.
   */
  virtual bool update(DensitySubGridCreator< HydroDensitySubGrid > *grid_creator, 
                      double delta_time) override {

    #ifdef HAS_HELIUM

      bool updated = false;

      _total_diffuse_luminosity = 0.0;
      _total_diffuse_photons = 0.0;

      _diffuse_source_luminosities.clear();
      _diffuse_source_positions.clear();
      _diffuse_source_subgrid_indices.clear();
      _diffuse_photons.clear();
      _diffuse_source_channel.clear();  

      _snap_diffuse_source_luminosities.clear();
      _snap_diffuse_source_positions.clear();
      _snap_diffuse_photons.clear();
      _snap_diffuse_source_channel.clear();

      const size_t num_subgrids = grid_creator->number_of_original_subgrids();
      const double EPSILON_PHOTONS = 1e-5;

      const int max_threads =
#ifdef HAVE_OPENMP
          omp_get_max_threads();
#else
          1;
#endif
      std::vector< std::vector< double > > all_lums(max_threads);
      std::vector< std::vector< CoordinateVector<> > > all_positions(max_threads);
      std::vector< std::vector< size_t > > all_subgrid_indices(max_threads);
      std::vector< std::vector< double > > all_photons(max_threads);
      std::vector< std::vector< double > > all_channel(max_threads);
      std::vector< size_t > offsets(max_threads + 1, 0);
      double total_lum_sum = 0.0;
      double total_phot_sum = 0.0;

      #pragma omp parallel reduction(+ : total_lum_sum, total_phot_sum)
      {
        const int tid =
#ifdef HAVE_OPENMP
            omp_get_thread_num();
#else
            0;
#endif
        std::vector< double > &local_lums = all_lums[tid];
        std::vector< CoordinateVector<> > &local_positions = all_positions[tid];
        std::vector< size_t > &local_subgrid_indices = all_subgrid_indices[tid];
        std::vector< double > &local_photons = all_photons[tid];
        std::vector< double > &local_channel = all_channel[tid];

        unsigned int thread_seed = 42 + tid;
        RandomGenerator local_rng;
        local_rng.set_seed(thread_seed);

        #pragma omp for schedule(dynamic, 4)
        for (size_t this_igrid = 0; this_igrid < num_subgrids; ++this_igrid) {
          HydroDensitySubGrid &subgrid = *grid_creator->get_subgrid(this_igrid);
          
          for (auto it = subgrid.begin(); it != subgrid.end(); ++it) {

            const double he_ion_ne = it.get_ionization_variables().get_squared_ionized_fraction(ION_He_n);
            
            if (he_ion_ne <= 1.e-5) continue; 

            const double temperature = it.get_ionization_variables().get_temperature();
            const double number_density = it.get_ionization_variables().get_number_density();
            const double number_density_squared = number_density * number_density;
            #ifdef VARIABLE_ABUNDANCES
                const double AHe =
                    it.get_ionization_variables().get_abundances().get_abundance(ELEMENT_He);
            #else
                const double AHe = _abundances.get_abundance(ELEMENT_He);
            #endif
            
            // Wood, Mathis & Ercolano (2004), sections 3.3 and 7
            // Equation 25
            const double T4 = temperature * 1.e-4;

            const double alpha_1_He = 1.54e-13 * std::pow(T4, -0.486);
            const double alpha_e_2tS = 2.1e-13 * std::pow(T4, -0.778);
            const double alpha_e_2sS = 2.06e-14 * std::pow(T4, -0.676);
            const double alpha_e_2sP = 4.17e-14 * std::pow(T4, -0.861);
            // We make sure the sum of all probabilities is 1...
            const double alphaHe = (alpha_1_He + alpha_e_2tS + alpha_e_2sS + alpha_e_2sP) * 1.e-6;

            const double cell_volume = it.get_volume();

            const double diffuse_photon_rate = AHe * he_ion_ne * number_density_squared * alphaHe * cell_volume; // dN/dt
            const double number_of_diffuse_photons = diffuse_photon_rate * delta_time;

            if (number_of_diffuse_photons < EPSILON_PHOTONS) continue;

            // emission probabilities (contain sums)
            const double He_LyC_probability = it.get_ionization_variables().get_reemission_probability(REEMISSIONPROBABILITY_HELIUM_LYC);
            const double He_2PC_probability = it.get_ionization_variables().get_reemission_probability(REEMISSIONPROBABILITY_HELIUM_TPC);
            const double He_Lyalpha_probability = it.get_ionization_variables().get_reemission_probability(REEMISSIONPROBABILITY_HELIUM_LYA);
            const double He_NPEEV_probability = it.get_ionization_variables().get_reemission_probability(REEMISSIONPROBABILITY_HELIUM_NPEEV);

            double x = local_rng.get_uniform_random_double();
            uint32_t reemission_channel = 0;

            if (x <= He_LyC_probability) {
              // He I Lyman continuum
              reemission_channel = 0;
            } else if (x <= He_NPEEV_probability) {
              // He 2^3S to 1^1S line emission at 19.8 eV
              reemission_channel = 1;
            } else if (x <= He_2PC_probability) {
              // He two-photon continuum
              // 28% of photons have energies capable of ionizing hydrogen, so 56% probability in 2 photons.
              double x_emit = local_rng.get_uniform_random_double();
              if (x_emit < 0.56) {
                reemission_channel = 2;
              } else {
                continue;
              }
            } else if (x <= He_Lyalpha_probability) {
              // He I Lyman alpha can be absorbed on the spot or converted to He 2-photon continuum emission
              const double xh = it.get_ionization_variables().get_ionic_fraction(ION_H_n);
              const double he0 = it.get_ionization_variables().get_ionic_fraction(ION_He_n);
              const double pHots = (xh > 0.0) ? xh / (xh + 77.0 * he0 / std::sqrt(temperature)) : 0.0;
              
              double x_hi = local_rng.get_uniform_random_double();
              if (x_hi < pHots) {
                // photon absorbed on the spot by hydrogen (already accounted for in H diffuse source)
                continue;
              } else {
                // photon is converted to He 2-photon continuum emission
                double x_emit = local_rng.get_uniform_random_double();
                if (x_emit < 0.56) {
                  reemission_channel = 3;
                } else {
                  continue;
                }
              }
            } else {
              std::cout << "No emission for this cell, x = " << x << ", thres_LyC = " << He_LyC_probability << ", thres_NPEEV = " << He_NPEEV_probability << ", thres_2PC = " << He_2PC_probability << ", thres_Lyalpha = " << He_Lyalpha_probability << std::endl;
              continue;
            }

            const CoordinateVector<> cell_position = it.get_cell_midpoint();

            local_lums.push_back(diffuse_photon_rate);
            local_positions.push_back(cell_position);
            local_subgrid_indices.push_back(this_igrid);
            local_photons.push_back(number_of_diffuse_photons);
            local_channel.push_back(reemission_channel);
            total_lum_sum += diffuse_photon_rate;
            total_phot_sum += number_of_diffuse_photons;
          }
        }

        #pragma omp single
        {
          for (int t = 0; t < max_threads; ++t) {
            offsets[t + 1] = offsets[t] + all_lums[t].size();
          }
          const size_t total_count = offsets[max_threads];
          _diffuse_source_luminosities.resize(total_count);
          _diffuse_source_positions.resize(total_count);
          _diffuse_source_subgrid_indices.resize(total_count);
          _diffuse_photons.resize(total_count);
          _diffuse_source_channel.resize(total_count);
        }

        const size_t start = offsets[tid];
        const size_t count = local_lums.size();
        for (size_t k = 0; k < count; ++k) {
          const size_t dst = start + k;
          _diffuse_source_luminosities[dst] = local_lums[k];
          _diffuse_source_positions[dst] = local_positions[k];
          _diffuse_source_subgrid_indices[dst] = local_subgrid_indices[k];
          _diffuse_photons[dst] = local_photons[k];
          _diffuse_source_channel[dst] = local_channel[k];
        }
      }

      _total_diffuse_luminosity = total_lum_sum;
      _total_diffuse_photons = total_phot_sum;

      _snap_diffuse_source_luminosities = _diffuse_source_luminosities;
      _snap_diffuse_source_positions = _diffuse_source_positions;
      _snap_diffuse_photons = _diffuse_photons;
      _snap_diffuse_source_channel = _diffuse_source_channel;

      _last_sf = _total_time;
      updated = true;

      updated = updated && get_total_diffuse_luminosity() > 0.0;
      return updated;

    #else
      return false;
    #endif
  }





// --------------------------------------

   /**
   * @brief Write the distribution variables to the restart file binary stream.
   */
  virtual void write_restart_file(RestartWriter &restart_writer) const override {
    restart_writer.write< double >(_total_time);
    restart_writer.write< double >(_last_sf);
    restart_writer.write< bool >(_restart_flag);
    restart_writer.write< double >(_restart_time);
    restart_writer.write< double >(_update_interval);
  }

  /**
   * @brief Restart constructor.
   *        
   */
  inline TimeDependentHeliumDiffusePhotonSourceDistribution(
      RestartReader &restart_reader,
      const RecombinationRates &recombination_rates,
      const CrossSections &cross_sections,
      const Abundances &abundances,
      Log *log = nullptr)
      : _recombination_rates(recombination_rates),
        _cross_sections(cross_sections),
        _abundances(abundances),
        _HeLyc_spectrum(cross_sections),
        _He2pc_spectrum(),
        _HLyc_spectrum(cross_sections),
        _restart_flag(restart_reader.read< bool >()),      // FIXED: const initialized here!
        _restart_time(restart_reader.read< double >()),    // FIXED: const initialized here!
        _update_interval(restart_reader.read< double >()),  // FIXED: const initialized here!
        _log(log) {
    
    _total_time = restart_reader.read< double >();
    _last_sf    = restart_reader.read< double >();
  }


};
#endif // TIMEDEPENDENTHELIUMDIFFUSEPHOTONSOURCEDISTRIBUTION_HPP
