/*******************************************************************************
 * This file is part of CMacIonize
 * Copyright (C) 2019 Bert Vandenbroucke (bert.vandenbroucke@gmail.com)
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
 * @file CombinedDiffuseSources.hpp
 *
 * @brief Combine all sources of diffuse photons into one distribution.
 * 
 * This find the dominant luminosity in a cell and assigns photons from the spectrum of that specific channel. 
 * Current sources of diffuse photons are:
 * - Hydrogen recombination (H I Lyman continuum)
 * - Helium recombination (He I Lyman continuum, He I two-photon continuum, He 2^3S -> 1^1S line emission at 19.8 eV)
 * - Collisional excitation of He+ (He II Lyman continuum)
 * - Collisional excitation of He0 (He I Lyman alpha)
 * - Free-free emission (bremsstrahlung)  
 * - Collisional excitation of metals (CIE metal line cooling)
 *
 * @author Meg Blackburn (mgb27@st-andrews.ac.uk)
 */

#ifndef COMBINEDDIFFUSESOURCES_HPP
#define COMBINEDDIFFUSESOURCES_HPP

#include "CoordinateVector.hpp"
#include "CrossSections.hpp"
#include "DensitySubGridCreator.hpp"
#include "Error.hpp"
#include "HeliumDiffusePhotonSourceDistribution.hpp"
#include "HeliumLymanContinuumSpectrum.hpp"
#include "HeliumTwoPhotonContinuumSpectrum.hpp"
#include "HydroDensitySubGrid.hpp"
#include "HydrogenDiffusePhotonSourceDistribution.hpp"
#include "HydrogenLymanContinuumSpectrum.hpp"
#include "PhotonPacket.hpp"
#include "RadiativeCoolingHandler.hpp"
#include "RandomGenerator.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>

enum DominantDiffuseChannel : uint8_t {
  DIFFUSE_CHANNEL_H = 0,
  DIFFUSE_CHANNEL_HE = 1,
  DIFFUSE_CHANNEL_METAL = 2,
  DIFFUSE_CHANNEL_HEP_COLL = 3,
  DIFFUSE_CHANNEL_HE0_COLL = 4,
  DIFFUSE_CHANNEL_FF = 5
};

class CombinedDiffuseSources {
private:
  std::vector< double > _diffuse_source_luminosities;
  std::vector< CoordinateVector<> > _diffuse_source_positions;
  std::vector< size_t > _diffuse_source_subgrid_indices;
  std::vector< double > _diffuse_photons;

  std::vector< double > _cell_sizes;
  std::vector< double > _temperatures;
  std::vector< uint8_t > _he_channels;
  std::vector< DominantDiffuseChannel > _dominant_channels;


  std::vector< CoordinateVector<> > _snap_positions;
  std::vector< double > _snap_total_luminosities;
  std::vector< double > _snap_total_photons;
  std::vector< double > _snap_temperatures;
  std::vector< double > _snap_dominant_channels;
  std::vector< double > _snap_he_channels;

  // Per-channel individual photon emission rates (s^-1)
  std::vector< double > _snap_rate_H;
  std::vector< double > _snap_rate_He;
  std::vector< double > _snap_rate_metal;
  std::vector< double > _snap_rate_Hep_coll;
  std::vector< double > _snap_rate_He0_coll;
  std::vector< double > _snap_rate_ff;


  double _total_diffuse_luminosity;
  double _total_diffuse_photons;

  double _tot_rate_H = 0.0;
  double _tot_rate_He = 0.0;
  double _tot_rate_metal = 0.0;
  double _tot_rate_Hep = 0.0;
  double _tot_rate_He0 = 0.0;
  double _tot_rate_ff = 0.0;

  HydrogenLymanContinuumSpectrum _h_lyc_spectrum;
  HeliumLymanContinuumSpectrum _he_lyc_spectrum;
  HeliumTwoPhotonContinuumSpectrum _he_2pc_spectrum;
  const RadiativeCoolingHandler *_radiative_cooling;

  static constexpr double HE0_LYA_HZ     = 5.13048e15; // 21.218 eV
  static constexpr double HE0_TRIPLET_HZ = 4.78800e15; // 19.800 eV (2^3S -> 1^1S)
  static constexpr double HEP_LYA_HZ     = 9.86826e15; // 40.813 eV
  static constexpr double EV_TO_HZ       = 2.417989242e14;
  static constexpr double KB_EV          = 8.617333262e-5;

  struct CellMergeEntry {
    CoordinateVector<> pos;
    size_t subgrid_idx = 0;
    double volume = 0.0;
    double temp = 0.0;
    double rate_H = 0.0;
    double rate_He = 0.0;
    uint8_t he_channel = 0;
    double rate_metal = 0.0;
    double rate_Hep = 0.0;
    double rate_He0 = 0.0;
    double rate_ff = 0.0;
  };

  inline double sample_he_plus_2pc(RandomGenerator &local_rng) const {
    constexpr double E_max = 40.813;
    constexpr double y_min = 13.60 / E_max;
    constexpr double pdf_max = 0.090;
    for (int iter = 0; iter < 100; ++iter) {
      const double y = y_min + local_rng.get_uniform_random_double() * (1.0 - y_min);
      const double prod = y * (1.0 - y);
      const double pdf = prod * std::pow(std::max(0.0, 1.0 - 4.0 * prod), 0.8);
      if (local_rng.get_uniform_random_double() * pdf_max <= pdf) {
        return (y * E_max) * EV_TO_HZ;
      }
    }
    return 0.5 * E_max * EV_TO_HZ;
  }

  inline double sample_bremsstrahlung(const double temp,
                                      RandomGenerator &local_rng) const {
    constexpr double E_min = 13.60;
    constexpr double E_max = 284.0;
    if (temp <= 1.0e3) return E_min * EV_TO_HZ;

    const double kT_eV = KB_EV * temp;
    const double exp_cut = std::exp(-(E_max - E_min) / kT_eV);
    for (int iter = 0; iter < 100; ++iter) {
      const double u1 = local_rng.get_uniform_random_double();
      const double E_try = E_min - kT_eV * std::log(1.0 - u1 * (1.0 - exp_cut));
      const double u2 = local_rng.get_uniform_random_double();
      if (u2 * E_try <= E_min) {
        return E_try * EV_TO_HZ;
      }
    }
    return E_min * EV_TO_HZ;
  }

public:
  // Defaults radiative_cooling to nullptr so it compiles and runs even when cooling is disabled
  CombinedDiffuseSources(
      const CrossSections &cross_sections,
      const RadiativeCoolingHandler *radiative_cooling = nullptr)
      : _total_diffuse_luminosity(0.0), _total_diffuse_photons(0.0),
        _h_lyc_spectrum(cross_sections),
        _he_lyc_spectrum(cross_sections),
        _he_2pc_spectrum(),
        _radiative_cooling(radiative_cooling) {}

  
  
  virtual ~CombinedDiffuseSources() = default;

  void build_combined_sources(
      HydrogenDiffusePhotonSourceDistribution *h_dist,
      HeliumDiffusePhotonSourceDistribution *he_dist,
      DensitySubGridCreator< HydroDensitySubGrid > *grid_creator,
      const double delta_time) {

    _snap_positions.clear();
    _snap_total_luminosities.clear();
    _snap_total_photons.clear();
    _snap_temperatures.clear();
    _snap_dominant_channels.clear();
    _snap_he_channels.clear();
    _snap_rate_H.clear();
    _snap_rate_He.clear();
    _snap_rate_metal.clear();
    _snap_rate_Hep_coll.clear();
    _snap_rate_He0_coll.clear();
    _snap_rate_ff.clear();

    _total_diffuse_luminosity = 0.0;
    _total_diffuse_photons = 0.0;

    _tot_rate_H = 0.0;
    _tot_rate_He = 0.0;
    _tot_rate_metal = 0.0;
    _tot_rate_Hep = 0.0;
    _tot_rate_He0 = 0.0;
    _tot_rate_ff = 0.0;

    _diffuse_source_luminosities.clear();
    _diffuse_source_positions.clear();
    _diffuse_source_subgrid_indices.clear();
    _diffuse_photons.clear();
    _cell_sizes.clear();
    _temperatures.clear();
    _he_channels.clear();
    _dominant_channels.clear();

    if (delta_time < 0.0) return;

    const double inv_dt = (delta_time > 0.0) ? (1.0 / delta_time) : 0.0;
    const double EPSILON_PHOTONS = 1e30;

    if (!_shock_cache_valid) {
      cache_shock_sources(grid_creator);
    }

    const size_t n_subgrids = grid_creator->number_of_original_subgrids();
    const size_t cells_per_subgrid = (*grid_creator->get_subgrid(0)).get_number_of_cells();
    const size_t total_cells = n_subgrids * cells_per_subgrid;

    static CellMergeEntry *flat_grid = nullptr;
    static uint8_t *is_active = nullptr;
    static size_t allocated_cells = 0;
    if (allocated_cells != total_cells) {
      ::operator delete[](flat_grid);
      delete[] is_active;
      flat_grid = static_cast< CellMergeEntry * >(
          ::operator new[](total_cells * sizeof(CellMergeEntry)));
      is_active = new uint8_t[total_cells];
      #pragma omp parallel for schedule(static)
      for (size_t idx = 0; idx < total_cells; ++idx) {
        is_active[idx] = 0;
        flat_grid[idx].subgrid_idx = 0;
      }
      allocated_cells = total_cells;
    }

    // 1. Add cached shock cells in parallel
    const size_t n_shock = _cached_shock_cells.size();
    #pragma omp parallel for schedule(static) if(n_shock > 4096)
    for (size_t i = 0; i < n_shock; ++i) {
      const CachedShockCell &sc = _cached_shock_cells[i];
      const size_t flat_idx = sc.subgrid_idx * cells_per_subgrid + sc.cell_idx;
      CellMergeEntry &e = flat_grid[flat_idx];
      if (!is_active[flat_idx]) {
        e = CellMergeEntry{};
        e.pos = sc.pos;
        e.subgrid_idx = sc.subgrid_idx;
        e.volume = sc.volume;
        e.temp = sc.temp;
        is_active[flat_idx] = 1;
      }
      e.rate_metal += sc.n_metal * inv_dt;
      e.rate_Hep   += sc.n_Hep * inv_dt;
      e.rate_He0   += sc.n_He0 * inv_dt;
      e.rate_ff    += sc.n_ff * inv_dt;
    }

    // 2. Add active Hydrogen recombination cells in parallel
    if (h_dist != nullptr) {
      const photonsourcenumber_t nH_src = h_dist->get_number_of_diffuse_sources();
      #pragma omp parallel for schedule(static) if(nH_src > 4096)
      for (photonsourcenumber_t i = 0; i < nH_src; ++i) {
        const size_t igrid = h_dist->get_diffuse_subgrid_index(i);
        const CoordinateVector<> pos = h_dist->get_diffuse_position(i);
        auto cellit = (*grid_creator->get_subgrid(igrid)).get_cell(pos);
        const size_t flat_idx = igrid * cells_per_subgrid + cellit.get_index();
        CellMergeEntry &e = flat_grid[flat_idx];
        if (!is_active[flat_idx]) {
          e = CellMergeEntry{};
          e.pos = pos;
          e.subgrid_idx = igrid;
          e.volume = cellit.get_volume();
          e.temp = cellit.get_ionization_variables().get_temperature();
          is_active[flat_idx] = 1;
        }
        e.rate_H += h_dist->get_diffuse_cell_luminosity(i);
      }
    }

    // 3. Add active Helium recombination cells in parallel
    if (he_dist != nullptr) {
      const photonsourcenumber_t nHe_src = he_dist->get_number_of_diffuse_sources();
      #pragma omp parallel for schedule(static) if(nHe_src > 4096)
      for (photonsourcenumber_t i = 0; i < nHe_src; ++i) {
        const size_t igrid = he_dist->get_diffuse_subgrid_index(i);
        const CoordinateVector<> pos = he_dist->get_diffuse_position(i);
        auto cellit = (*grid_creator->get_subgrid(igrid)).get_cell(pos);
        const size_t flat_idx = igrid * cells_per_subgrid + cellit.get_index();
        CellMergeEntry &e = flat_grid[flat_idx];
        if (!is_active[flat_idx]) {
          e = CellMergeEntry{};
          e.pos = pos;
          e.subgrid_idx = igrid;
          e.volume = cellit.get_volume();
          e.temp = cellit.get_ionization_variables().get_temperature();
          is_active[flat_idx] = 1;
        }
        e.rate_He += he_dist->get_diffuse_cell_luminosity(i);
        e.he_channel = he_dist->get_diffuse_photon_channel(i);
      }
    }

    // Compact active cells into active_entries and reset is_active flags
    std::vector< CellMergeEntry > active_entries;
    #pragma omp parallel
    {
      std::vector< CellMergeEntry > local_entries;
      #pragma omp for schedule(static) nowait
      for (size_t idx = 0; idx < total_cells; ++idx) {
        if (is_active[idx]) {
          local_entries.push_back(flat_grid[idx]);
          is_active[idx] = 0;
        }
      }
      #pragma omp critical
      active_entries.insert(active_entries.end(), local_entries.begin(), local_entries.end());
    }


    const size_t n_active = active_entries.size();

    #pragma omp parallel
    {
      std::vector< double > local_lums;
      std::vector< CoordinateVector<> > local_pos;
      std::vector< size_t > local_subgrids;
      std::vector< double > local_photons;
      std::vector< double > local_sizes;
      std::vector< double > local_temps;
      std::vector< uint8_t > local_he_ch;
      std::vector< DominantDiffuseChannel > local_doms;
      std::vector< double > local_rH, local_rHe, local_rmet, local_rHep, local_rHe0, local_rff;

      double local_tot_lum  = 0.0;
      double local_tot_phot = 0.0;
      double local_tot_rH   = 0.0;
      double local_tot_rHe  = 0.0;
      double local_tot_rmet = 0.0;
      double local_tot_rHep = 0.0;
      double local_tot_rHe0 = 0.0;
      double local_tot_rff  = 0.0;

      #pragma omp for schedule(static)
      for (size_t idx = 0; idx < n_active; ++idx) {
        const CellMergeEntry &e = active_entries[idx];
        const double total_rate = e.rate_H + e.rate_He + e.rate_metal +
                                  e.rate_Hep + e.rate_He0 + e.rate_ff;
        if (!(total_rate > 0.0)) continue;

        const double total_photons = total_rate * delta_time;
        if (delta_time > 0.0 && total_photons < EPSILON_PHOTONS) continue;

        DominantDiffuseChannel dominant = DIFFUSE_CHANNEL_H;
        double max_rate = e.rate_H;
        if (e.rate_He > max_rate)    { max_rate = e.rate_He;    dominant = DIFFUSE_CHANNEL_HE; }
        if (e.rate_metal > max_rate) { max_rate = e.rate_metal; dominant = DIFFUSE_CHANNEL_METAL; }
        if (e.rate_Hep > max_rate)   { max_rate = e.rate_Hep;   dominant = DIFFUSE_CHANNEL_HEP_COLL; }
        if (e.rate_He0 > max_rate)   { max_rate = e.rate_He0;   dominant = DIFFUSE_CHANNEL_HE0_COLL; }
        if (e.rate_ff > max_rate)    { max_rate = e.rate_ff;    dominant = DIFFUSE_CHANNEL_FF; }

        local_lums.push_back(total_rate);
        local_pos.push_back(e.pos);
        local_subgrids.push_back(e.subgrid_idx);
        local_photons.push_back(total_photons);
        local_sizes.push_back(std::cbrt(e.volume));
        local_temps.push_back(e.temp);
        local_he_ch.push_back(e.he_channel);
        local_doms.push_back(dominant);

        local_rH.push_back(e.rate_H);
        local_rHe.push_back(e.rate_He);
        local_rmet.push_back(e.rate_metal);
        local_rHep.push_back(e.rate_Hep);
        local_rHe0.push_back(e.rate_He0);
        local_rff.push_back(e.rate_ff);

        local_tot_lum  += total_rate;
        local_tot_phot += total_photons;
        local_tot_rH   += e.rate_H;
        local_tot_rHe  += e.rate_He;
        local_tot_rmet += e.rate_metal;
        local_tot_rHep += e.rate_Hep;
        local_tot_rHe0 += e.rate_He0;
        local_tot_rff  += e.rate_ff;
      }

      #pragma omp critical
      {
        _diffuse_source_luminosities.insert(_diffuse_source_luminosities.end(), local_lums.begin(), local_lums.end());
        _diffuse_source_positions.insert(_diffuse_source_positions.end(), local_pos.begin(), local_pos.end());
        _diffuse_source_subgrid_indices.insert(_diffuse_source_subgrid_indices.end(), local_subgrids.begin(), local_subgrids.end());
        _diffuse_photons.insert(_diffuse_photons.end(), local_photons.begin(), local_photons.end());
        _cell_sizes.insert(_cell_sizes.end(), local_sizes.begin(), local_sizes.end());
        _temperatures.insert(_temperatures.end(), local_temps.begin(), local_temps.end());
        _he_channels.insert(_he_channels.end(), local_he_ch.begin(), local_he_ch.end());
        _dominant_channels.insert(_dominant_channels.end(), local_doms.begin(), local_doms.end());

        _snap_positions.insert(_snap_positions.end(), local_pos.begin(), local_pos.end());
        _snap_total_luminosities.insert(_snap_total_luminosities.end(), local_lums.begin(), local_lums.end());
        _snap_total_photons.insert(_snap_total_photons.end(), local_photons.begin(), local_photons.end());
        _snap_temperatures.insert(_snap_temperatures.end(), local_temps.begin(), local_temps.end());
        _snap_rate_H.insert(_snap_rate_H.end(), local_rH.begin(), local_rH.end());
        _snap_rate_He.insert(_snap_rate_He.end(), local_rHe.begin(), local_rHe.end());
        _snap_rate_metal.insert(_snap_rate_metal.end(), local_rmet.begin(), local_rmet.end());
        _snap_rate_Hep_coll.insert(_snap_rate_Hep_coll.end(), local_rHep.begin(), local_rHep.end());
        _snap_rate_He0_coll.insert(_snap_rate_He0_coll.end(), local_rHe0.begin(), local_rHe0.end());
        _snap_rate_ff.insert(_snap_rate_ff.end(), local_rff.begin(), local_rff.end());

        for (size_t k = 0; k < local_doms.size(); ++k) {
          _snap_dominant_channels.push_back(static_cast< double >(local_doms[k]));
          _snap_he_channels.push_back(static_cast< double >(local_he_ch[k]));
        }

        _total_diffuse_luminosity += local_tot_lum;
        _total_diffuse_photons    += local_tot_phot;
        _tot_rate_H               += local_tot_rH;
        _tot_rate_He              += local_tot_rHe;
        _tot_rate_metal           += local_tot_rmet;
        _tot_rate_Hep             += local_tot_rHep;
        _tot_rate_He0             += local_tot_rHe0;
        _tot_rate_ff              += local_tot_rff;
      }
    }
  }


    struct CachedShockCell {
    CoordinateVector<> pos;
    size_t subgrid_idx = 0;
    size_t cell_idx = 0;
    double volume = 0.0;
    double temp = 0.0;
    double n_metal = 0.0;
    double n_Hep = 0.0;
    double n_He0 = 0.0;
    double n_ff = 0.0;
  };

  std::vector< CachedShockCell > _cached_shock_cells;
  bool _shock_cache_valid = false;

  // Call ONCE right before the MCRT loop (for iloop = 0..nloop) starts!
  void cache_shock_sources(DensitySubGridCreator< HydroDensitySubGrid > *grid_creator) {
    _cached_shock_cells.clear();
    _shock_cache_valid = true;

    const size_t num_subgrids = grid_creator->number_of_original_subgrids();
    if (num_subgrids == 0) return;

    #pragma omp parallel
    {
      std::vector< CachedShockCell > local_shock;
      #pragma omp for schedule(dynamic, 1)
      for (size_t igrid = 0; igrid < num_subgrids; ++igrid) {
        HydroDensitySubGrid &subgrid = *grid_creator->get_subgrid(igrid);
        for (auto it = subgrid.begin(); it != subgrid.end(); ++it) {
          const auto &ion_vars = it.get_ionization_variables();
          const double n_metal = ion_vars.get_cie_metal_photon_number();
          const double n_Hep   = ion_vars.get_Hep_excitation_photon_number();
          const double n_He0   = ion_vars.get_He0_excitation_photon_number();
          const double n_ff    = ion_vars.get_bremsstrahlung_photon_number();

          if ((n_metal + n_Hep + n_He0 + n_ff) > 0.0) {
            CachedShockCell sc;
            sc.pos         = it.get_cell_midpoint();
            sc.subgrid_idx = igrid;
            sc.cell_idx    = it.get_index();
            sc.volume      = it.get_volume();
            sc.temp        = ion_vars.get_temperature();
            sc.n_metal     = n_metal;
            sc.n_Hep       = n_Hep;
            sc.n_He0       = n_He0;
            sc.n_ff        = n_ff;
            local_shock.push_back(sc);
          }
        }
      }
      #pragma omp critical
      {
        _cached_shock_cells.insert(_cached_shock_cells.end(),
                                   local_shock.begin(), local_shock.end());
      }
    }
  }

  double get_total_cached_shock_photons() const {
    double total = 0.0;
    for (const CachedShockCell &sc : _cached_shock_cells) {
      total += sc.n_metal + sc.n_Hep + sc.n_He0 + sc.n_ff;
    }
    return total;
  }



  // --- Standard Getters for DistributedPhotonSource ---

  inline photonsourcenumber_t get_number_of_diffuse_sources() const {
    return static_cast< photonsourcenumber_t >(_diffuse_source_positions.size());
  }

  inline CoordinateVector<>
  get_diffuse_position(const photonsourcenumber_t index) const {
    cmac_assert(index < _diffuse_source_positions.size());
    return _diffuse_source_positions[index];
  }

  inline double get_diffuse_weight(const photonsourcenumber_t index) const {
    cmac_assert(index < _diffuse_source_luminosities.size());
    return _diffuse_source_luminosities[index];
  }

  inline double get_total_diffuse_luminosity() const {
    return _total_diffuse_luminosity;
  }

  inline double get_total_diffuse_photons() const {
    return _total_diffuse_photons;
  }

  inline size_t get_diffuse_subgrid_index(const photonsourcenumber_t index) const {
    cmac_assert(index < _diffuse_source_subgrid_indices.size());
    return _diffuse_source_subgrid_indices[index];
  }

  // --- Launch Helpers for SourceDiscreteDiffusePhotonTaskContext ---

  inline CoordinateVector<>
  get_random_cell_position(const photonsourcenumber_t index,
                           RandomGenerator &local_rng) const {
    cmac_assert(index < _diffuse_source_positions.size());
    const double dx = _cell_sizes[index];
    const CoordinateVector<> &mid = _diffuse_source_positions[index];
    return CoordinateVector<>(
        mid.x() + (local_rng.get_uniform_random_double() - 0.5) * dx,
        mid.y() + (local_rng.get_uniform_random_double() - 0.5) * dx,
        mid.z() + (local_rng.get_uniform_random_double() - 0.5) * dx);
  }

  inline double sample_diffuse_photon_frequency(const photonsourcenumber_t index,
                                                RandomGenerator &local_rng,
                                                PhotonType &photon_type) const {

    cmac_assert(index < _diffuse_source_luminosities.size());
    const double temp = _temperatures[index];
    const double total_lum = _diffuse_source_luminosities[index];

    // Sample the emitting channel proportionally to its rate in this cell
    // This is a simple weighted random selection based on the rates.
    DominantDiffuseChannel selected = DIFFUSE_CHANNEL_H;
    if (total_lum > 0.0) {
      double r = local_rng.get_uniform_random_double() * total_lum;
      if ((r -= _snap_rate_H[index]) <= 0.0) {
        selected = DIFFUSE_CHANNEL_H;
      } else if ((r -= _snap_rate_He[index]) <= 0.0) {
        selected = DIFFUSE_CHANNEL_HE;
      } else if ((r -= _snap_rate_metal[index]) <= 0.0) {
        selected = DIFFUSE_CHANNEL_METAL;
      } else if ((r -= _snap_rate_Hep_coll[index]) <= 0.0) {
        selected = DIFFUSE_CHANNEL_HEP_COLL;
      } else if ((r -= _snap_rate_He0_coll[index]) <= 0.0) {
        selected = DIFFUSE_CHANNEL_HE0_COLL;
      } else {
        selected = DIFFUSE_CHANNEL_FF;
      }
    }

    switch (selected) {
      case DIFFUSE_CHANNEL_METAL:
        photon_type = PHOTONTYPE_SHOCK_METAL;
        if (_radiative_cooling != nullptr) {
          return _radiative_cooling->get_random_frequency(temp, local_rng);
        }
        return _h_lyc_spectrum.get_random_frequency(local_rng, temp);

      case DIFFUSE_CHANNEL_HEP_COLL:
        photon_type = PHOTONTYPE_SHOCK_HeP_COLL;
        return (local_rng.get_uniform_random_double() < 0.6787)
                   ? HEP_LYA_HZ
                   : sample_he_plus_2pc(local_rng);

      case DIFFUSE_CHANNEL_HE0_COLL:
        photon_type = PHOTONTYPE_SHOCK_He0_COLL;
        return HE0_LYA_HZ;

      case DIFFUSE_CHANNEL_FF:
        photon_type = PHOTONTYPE_SHOCK_FF;
        return sample_bremsstrahlung(temp, local_rng);

      case DIFFUSE_CHANNEL_HE: {
        photon_type = PHOTONTYPE_DIFFUSE_HeI;
        const uint8_t ch = _he_channels[index];
        if (ch == 0) {
          return _he_lyc_spectrum.get_random_frequency(local_rng, temp);
        } else if (ch == 1) {
          return HE0_TRIPLET_HZ;
        } else {
          return _he_2pc_spectrum.get_random_frequency(local_rng, temp);
        }
      }

      case DIFFUSE_CHANNEL_H:
      default:
        photon_type = PHOTONTYPE_DIFFUSE_HI;
        return _h_lyc_spectrum.get_random_frequency(local_rng, temp);
    }
  }



    /**
   * @brief Append combined diffuse + shock photon source luminosities,
   *        per-channel rates, positions, and temperatures to an HDF5 snapshot.
   */
  void write_snapshot_diffuse_metadata(const std::string &filename,
                                      double simulation_time) {
#ifdef HAVE_HDF5
    if (filename.empty()) {
      return;
    }
    cmac_assert(_snap_positions.size() == _snap_total_luminosities.size());

    HDF5Tools::HDF5File file =
        HDF5Tools::open_file(filename, HDF5Tools::HDF5FILEMODE_APPEND);

    HDF5Tools::HDF5Group diffuse_sources =
        HDF5Tools::create_group(file, "CombinedDiffusePhotonSources");

    uint32_t number_of_sources =
        static_cast< uint32_t >(_snap_positions.size());
    std::string coordinate_units = "m";
    std::string luminosity_units = "s^-1";
    std::string photons_units    = "";
    std::string temp_units       = "K";
    std::string channel_legend   =
        "0:H_rec, 1:He_rec, 2:CIE_Metal, 3:He+_coll, 4:He0_coll, 5:Bremsstrahlung";

    // Sum total luminosities per channel across all active cells
    double tot_H = 0.0, tot_He = 0.0, tot_metal = 0.0;
    double tot_Hep = 0.0, tot_He0 = 0.0, tot_ff = 0.0;
    for (size_t i = 0; i < _snap_positions.size(); ++i) {
      tot_H     += _snap_rate_H[i];
      tot_He    += _snap_rate_He[i];
      tot_metal += _snap_rate_metal[i];
      tot_Hep   += _snap_rate_Hep_coll[i];
      tot_He0   += _snap_rate_He0_coll[i];
      tot_ff    += _snap_rate_ff[i];
    }

    HDF5Tools::write_attribute< uint32_t >(
        diffuse_sources, "NumberOfDiffuseSources", number_of_sources);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "SimulationTime", simulation_time);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalDiffuseLuminosity", _total_diffuse_luminosity);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalHydrogenRecombinationLuminosity", tot_H);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalHeliumRecombinationLuminosity", tot_He);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalCIEMetalLuminosity", tot_metal);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalHePlusCollisionalLuminosity", tot_Hep);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalHe0CollisionalLuminosity", tot_He0);
    HDF5Tools::write_attribute< double >(
        diffuse_sources, "TotalBremsstrahlungLuminosity", tot_ff);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "CoordinateUnits", coordinate_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "IonizingLuminosityUnits", luminosity_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "NumberOfPhotonsUnits", photons_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "TemperatureUnits", temp_units);
    HDF5Tools::write_attribute< std::string >(
        diffuse_sources, "DominantChannelLegend", channel_legend);

    if (!_snap_positions.empty()) {
      HDF5Tools::write_dataset< CoordinateVector<> >(
          diffuse_sources, "DiffuseCoordinates", _snap_positions);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "DiffuseIonizingLuminosity", _snap_total_luminosities);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "DiffuseNumberOfPhotons", _snap_total_photons);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "CellTemperature", _snap_temperatures);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "DominantChannel", _snap_dominant_channels);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "HeliumRecombinationChannel", _snap_he_channels);

      // Individual source luminosities (photons s^-1) per cell
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "HydrogenRecombinationLuminosity", _snap_rate_H);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "HeliumRecombinationLuminosity", _snap_rate_He);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "CIEMetalLuminosity", _snap_rate_metal);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "HePlusCollisionalLuminosity", _snap_rate_Hep_coll);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "He0CollisionalLuminosity", _snap_rate_He0_coll);
      HDF5Tools::write_dataset< double >(
          diffuse_sources, "BremsstrahlungLuminosity", _snap_rate_ff);
    }

    HDF5Tools::close_group(diffuse_sources);
    HDF5Tools::close_file(file);

#else
    (void)filename;
    (void)simulation_time;
#endif
  }


  inline double get_total_H_luminosity() const { return _tot_rate_H; }
  inline double get_total_He_luminosity() const { return _tot_rate_He; }
  inline double get_total_metal_luminosity() const { return _tot_rate_metal; }
  inline double get_total_Hep_luminosity() const { return _tot_rate_Hep; }
  inline double get_total_He0_luminosity() const { return _tot_rate_He0; }
  inline double get_total_ff_luminosity() const { return _tot_rate_ff; }


};

#endif // COMBINEDDIFFUSESOURCES_HPP
