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
 * @file PhotonPacketStatistics.hpp
 *
 * @brief Statistical information about the photon packets and re-emission
 * events.
 *
 * @author Bert Vandenbroucke (bv7@st-andrews.ac.uk)
 */
#ifndef PHOTONPACKETSTATISTICS_HPP
#define PHOTONPACKETSTATISTICS_HPP

#include "AtomicValue.hpp"
#include "ParameterFile.hpp"
#include "PhotonPacket.hpp"
#include "PhotonType.hpp"
#include "HDF5Tools.hpp"
#include <array>
#include <omp.h>
#include <fstream>
#include <vector>
#ifdef HAVE_OPENMP
#include <omp.h>
#endif

/**
 * @brief Statistical information about the photon packets and re-emission
 * events.
 */


struct EscapedPhotonRecord {
  double source_index;
  double photon_type;
  double frequency;
  double scatter_count;
};

class PhotonPacketStatistics {
private:
  std::vector< AtomicValue< uint_fast64_t > > _scatter_histogram;

  // Global scalar atomic counters
  AtomicValue< uint32_t > _num_abs;
  AtomicValue< uint32_t > _num_escape;
  AtomicValue< uint32_t > _num_escape_ionizing;
  AtomicValue< uint32_t > _num_escape_nonionizing;

  AtomicValue< uint32_t > _num_abs_dust;
  AtomicValue< uint32_t > _num_abs_dens;
  AtomicValue< uint32_t > _num_abs_dif;

  AtomicValue< uint32_t > _num_reemitted_H;
  AtomicValue< uint32_t > _num_reemitted_He;

  // Per-PhotonType scalar atomic counters (0..6 = active emitter channels)
  std::array< AtomicValue< uint32_t >, PHOTONTYPE_NUMBER > _num_injected_by_type;
  std::array< AtomicValue< uint32_t >, PHOTONTYPE_NUMBER > _num_abs_by_type;
  std::array< AtomicValue< uint32_t >, PHOTONTYPE_NUMBER > _num_escape_by_type;
  std::array< AtomicValue< uint32_t >, PHOTONTYPE_NUMBER > _num_escape_ionizing_by_type;
  std::array< AtomicValue< uint32_t >, PHOTONTYPE_NUMBER > _num_escape_nonionizing_by_type;

  const uint_fast32_t _track_source_num;

  const uint_fast32_t numbins = 1000;
  std::vector< double > _frequencies;
  std::vector< AtomicValue< uint32_t > > _ingoing_spectrum;
  std::vector< AtomicValue< uint32_t > > _outgoing_spectrum;
  std::array< std::vector< AtomicValue< uint32_t > >, PHOTONTYPE_NUMBER >
      _outgoing_spectra_by_type;
  std::array< std::vector< AtomicValue< uint32_t > >, PHOTONTYPE_NUMBER >
      _ingoing_spectra_by_type;

  const double min_frequency = 3.289e15;
  const double max_frequency = (284./13.6) * min_frequency;
  const double _bin_width = (max_frequency - min_frequency) / numbins;

  // Step-resolved global HDF5 histories (using uint32_t for HDF5Tools compatibility)
  std::vector< uint32_t > _history_absorbed;
  std::vector< uint32_t > _history_escaped;
  std::vector< uint32_t > _history_escaped_ionizing;
  std::vector< uint32_t > _history_escaped_nonionizing;
  std::vector< uint32_t > _history_absorbed_dust;
  std::vector< uint32_t > _history_absorbed_dens;
  std::vector< uint32_t > _history_absorbed_dif;

  std::vector< uint32_t > _history_ingoing_spectra;
  std::vector< uint32_t > _history_outgoing_spectra;

  // Step-resolved per-PhotonType HDF5 histories
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_injected_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_absorbed_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_escaped_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_escaped_ionizing_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_escaped_nonionizing_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_outgoing_spectra_by_type;
  std::array< std::vector< uint32_t >, PHOTONTYPE_NUMBER > _history_ingoing_spectra_by_type;

  // Per-thread buffers for lock-free recording during photon traversal
  std::vector< std::vector< EscapedPhotonRecord > > _thread_escaped_catalogue;
  
  // Snapshot buffers merged when saving the HDF5 snapshot (4 scalar arrays)
  std::vector< double > _snap_esc_source_index;
  std::vector< double > _snap_esc_photon_type;
  std::vector< double > _snap_esc_frequency;
  std::vector< double > _snap_esc_scatter_count;

  uint_fast32_t _recorded_steps_count = 0;

  struct alignas(64) ThreadPhotonCounters {
    uint64_t num_abs = 0;
    uint64_t num_escape = 0;
    uint64_t num_escape_ionizing = 0;
    uint64_t num_escape_nonionizing = 0;

    uint64_t num_abs_by_type[PHOTONTYPE_NUMBER] = {0};
    uint64_t num_escape_by_type[PHOTONTYPE_NUMBER] = {0};
    uint64_t num_escape_ionizing_by_type[PHOTONTYPE_NUMBER] = {0};
    uint64_t num_escape_nonionizing_by_type[PHOTONTYPE_NUMBER] = {0};

    std::vector<uint64_t> scatter_histogram;
    std::vector<uint64_t> ingoing_spectrum;
    std::vector<uint64_t> outgoing_spectrum;
    std::vector<uint64_t> ingoing_spectra_by_type[PHOTONTYPE_NUMBER];
    std::vector<uint64_t> outgoing_spectra_by_type[PHOTONTYPE_NUMBER];

    // Per-cell emitted packet counts for the 6 diffuse/shock channels
    // Indexed as [cell_index * 6 + channel_idx]
    std::vector<uint32_t> diffuse_emitted_counts;
  };

  std::vector<ThreadPhotonCounters> _thread_counters;
  std::vector<uint32_t> _snap_diffuse_emitted_counts;

  static inline int_fast32_t resolve_thread_id(const int_fast32_t thread_id) {
    if (thread_id >= 0) return thread_id;
#ifdef _OPENMP
    return static_cast<int_fast32_t>(omp_get_thread_num());
#else
    return 0;
#endif
  }

public:


  /**
   * @brief Resize and zero per-cell diffuse emission trackers for the current step.
   */
  inline void init_diffuse_cell_tracking(const size_t num_diffuse_cells) {
    const size_t total_entries = num_diffuse_cells * 6;
    _snap_diffuse_emitted_counts.assign(total_entries, 0);
    for (auto &tc : _thread_counters) {
      tc.diffuse_emitted_counts.assign(total_entries, 0);
    }
  }

  /**
   * @brief Lock-free per-thread tracker for which diffuse channel was sampled in a cell.
   */
  inline void record_diffuse_emission(const size_t cell_index,
                                      const PhotonType ptype,
                                      const int_fast32_t thread_id = -1) {
    int ch = 0;
    switch (ptype) {
      case PHOTONTYPE_DIFFUSE_HI:      ch = 0; break; // H_rec
      case PHOTONTYPE_DIFFUSE_HeI:     ch = 1; break; // He_rec
      case PHOTONTYPE_SHOCK_METAL:     ch = 2; break; // CIE_Metal
      case PHOTONTYPE_SHOCK_HeP_COLL:  ch = 3; break; // He+_coll
      case PHOTONTYPE_SHOCK_He0_COLL:  ch = 4; break; // He0_coll
      case PHOTONTYPE_SHOCK_FF:        ch = 5; break; // Bremsstrahlung
      default: return; // Ignore non-diffuse stellar sources
    }

    const size_t tid = static_cast<size_t>(resolve_thread_id(thread_id));
    auto &vec = _thread_counters[tid].diffuse_emitted_counts;
    const size_t flat_idx = cell_index * 6 + static_cast<size_t>(ch);
    if (flat_idx < vec.size()) {
      ++vec[flat_idx];
    }
  }

  inline void record_and_reset_radiation_step() {
    // Ensure all thread-local counters are reduced into master buffers first
    reduce_thread_counters();

    _history_absorbed.push_back(_num_abs.value());
    _history_escaped.push_back(_num_escape.value());
    _history_escaped_ionizing.push_back(_num_escape_ionizing.value());
    _history_escaped_nonionizing.push_back(_num_escape_nonionizing.value());
    _history_absorbed_dust.push_back(_num_abs_dust.value());
    _history_absorbed_dens.push_back(_num_abs_dens.value());
    _history_absorbed_dif.push_back(_num_abs_dif.value());

    constexpr size_t NUM_ACTIVE_CHANNELS = 7;
    for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
      _history_injected_by_type[t].push_back(_num_injected_by_type[t].value());
      _history_absorbed_by_type[t].push_back(_num_abs_by_type[t].value());
      _history_escaped_by_type[t].push_back(_num_escape_by_type[t].value());
      _history_escaped_ionizing_by_type[t].push_back(_num_escape_ionizing_by_type[t].value());
      _history_escaped_nonionizing_by_type[t].push_back(_num_escape_nonionizing_by_type[t].value());
    }

    for (uint_fast32_t i = 0; i < numbins; ++i) {
      _history_ingoing_spectra.push_back(_ingoing_spectrum[i].value());
      _history_outgoing_spectra.push_back(_outgoing_spectrum[i].value());
      for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
        _history_ingoing_spectra_by_type[t].push_back(
            _ingoing_spectra_by_type[t][i].value());
        _history_outgoing_spectra_by_type[t].push_back(
            _outgoing_spectra_by_type[t][i].value());
      }
    }

    ++_recorded_steps_count;

    // Reset per-step atomic counters (leave _thread_escaped_catalogue and _snap_diffuse_emitted_counts intact until snapshot write)
    reset_counters();
  }

  /**
   * @brief constructor
   *
   * @param max_scatter maximum number of scatters recorded by the statistics
   */
  inline PhotonPacketStatistics(uint_fast32_t max_scatter,
                                uint_fast32_t track_source_num)
      : _scatter_histogram(max_scatter + 2),
        _track_source_num(track_source_num),
        _frequencies(numbins),
        _ingoing_spectrum(numbins),
        _outgoing_spectrum(numbins),
        _outgoing_spectra_by_type{{
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins)
        }}, _ingoing_spectra_by_type{{
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins),
            std::vector< AtomicValue< uint32_t > >(numbins)
        }} {
    const size_t n_threads =
        static_cast< size_t >(std::max(1, omp_get_max_threads()));
    _thread_escaped_catalogue.resize(n_threads);

    // Initialize per-thread cache-aligned photon counters & spectrum histograms
    const size_t n_scat = _scatter_histogram.size();
    _thread_counters.resize(n_threads);
    for (size_t tid = 0; tid < n_threads; ++tid) {
      _thread_counters[tid].scatter_histogram.assign(n_scat, 0);
      _thread_counters[tid].ingoing_spectrum.assign(numbins, 0);
      _thread_counters[tid].outgoing_spectrum.assign(numbins, 0);
      for (size_t t = 0; t < PHOTONTYPE_NUMBER; ++t) {
        _thread_counters[tid].ingoing_spectra_by_type[t].assign(numbins, 0);
        _thread_counters[tid].outgoing_spectra_by_type[t].assign(numbins, 0);
      }
      _thread_escaped_catalogue[tid].reserve(16384);
    }
    for (uint_fast32_t i = 0; i < numbins; ++i) {
      _frequencies[i] =
          min_frequency + i * (max_frequency - min_frequency) /
                              (numbins - 1.);
    }

    reset_counters();
  }


    /**
   * @brief parameter file constructor
   *
   * These are the parameters that are used by this function:
   *   - maximum number of scatters; (default: 5)
   * @param params reference to the parameter file
   */
  inline PhotonPacketStatistics(ParameterFile &params)
      : PhotonPacketStatistics(params.get_value< uint_fast32_t >(
            "PhotonPacketStatistics:maximum number of scatters", 5),
            params.get_value< uint_fast32_t >(
            "PhotonPacketStatistics:track source index", 0)) {}

  /**
   * @brief function that implements photon absorption termination
   *
   * @param dense true if absorbed in dense gas, false if absorbed in diffuse gas
   */
  inline void absorb_photon(bool dense) {
    if (dense) {
      _num_abs_dens.pre_increment();
    } else {
      _num_abs_dif.pre_increment();
    }
  }

  inline void absorb_photon_dust() {
    _num_abs_dust.pre_increment();
  }

  inline void injected_photon(const PhotonPacket &packet,
                              const int_fast32_t thread_id = -1) {
    const double photon_energy = packet.get_energy();
    if (photon_energy >= min_frequency && photon_energy < max_frequency) {
      const uint_fast32_t bin_index =
          static_cast<uint_fast32_t>((photon_energy - min_frequency) / _bin_width);
      const size_t tid = static_cast<size_t>(resolve_thread_id(thread_id));
      auto &tc = _thread_counters[tid];

      ++tc.ingoing_spectrum[bin_index];
      const size_t t = static_cast<size_t>(packet.get_type());
      if (t < PHOTONTYPE_NUMBER) {
        ++tc.ingoing_spectra_by_type[t][bin_index];
      }
    }
  }

  inline uint_fast32_t get_tracked_source() const { return _track_source_num; }

  /**
   * @brief Lock-free per-thread photon absorption tracker.
   */
  inline void absorb_photon(const PhotonPacket &packet,
                            const int_fast32_t thread_id = -1) {
    const size_t tid = static_cast<size_t>(resolve_thread_id(thread_id));
    auto &tc = _thread_counters[tid];

    ++tc.num_abs;
    const size_t scatter_idx =
        std::min(packet.get_scatter_counter(), tc.scatter_histogram.size() - 1);
    ++tc.scatter_histogram[scatter_idx];

    const size_t t = static_cast<size_t>(packet.get_type());
    if (t < PHOTONTYPE_NUMBER) {
      ++tc.num_abs_by_type[t];
    }
  }

  /**
   * @brief Lock-free per-thread photon escape tracker + escaping catalogue append.
   */
  inline void escape_photon(const PhotonPacket &packet,
                            const int_fast32_t thread_id = -1) {
    const size_t tid = static_cast<size_t>(resolve_thread_id(thread_id));
    auto &tc = _thread_counters[tid];

    ++tc.num_escape;
    const size_t scatter_counter = packet.get_scatter_counter();
    const size_t scatter_idx =
        std::min(scatter_counter, tc.scatter_histogram.size() - 1);
    ++tc.scatter_histogram[scatter_idx];

    const double photon_energy = packet.get_energy();
    const size_t t = static_cast<size_t>(packet.get_type());

    if (t < PHOTONTYPE_NUMBER) {
      ++tc.num_escape_by_type[t];
    }

    if (photon_energy >= min_frequency) {
      ++tc.num_escape_ionizing;
      if (t < PHOTONTYPE_NUMBER) {
        ++tc.num_escape_ionizing_by_type[t];
      }

      if (photon_energy < max_frequency) {
        const uint_fast32_t bin_index =
            static_cast<uint_fast32_t>((photon_energy - min_frequency) / _bin_width);
        ++tc.outgoing_spectrum[bin_index];
        if (t < PHOTONTYPE_NUMBER) {
          ++tc.outgoing_spectra_by_type[t][bin_index];
        }
      }
    } else {
      ++tc.num_escape_nonionizing;
      if (t < PHOTONTYPE_NUMBER) {
        ++tc.num_escape_nonionizing_by_type[t];
      }
    }

    if (tid < _thread_escaped_catalogue.size()) {
      _thread_escaped_catalogue[tid].push_back(EscapedPhotonRecord{
          static_cast<double>(packet.get_source_index()),
          static_cast<double>(packet.get_type()),
          photon_energy,
          static_cast<double>(scatter_counter)});
    }
  }


  inline void reemit_H_photon() {
    _num_reemitted_H.pre_increment();
  }

  inline void reemit_He_photon() {
    _num_reemitted_He.pre_increment();
  }

  inline uint_fast32_t get_num_escaped() { return _num_escape.value(); }
  inline uint_fast32_t get_num_escaped_ionizing() { return _num_escape_ionizing.value(); }
  inline uint_fast32_t get_num_escaped_nonionizing() { return _num_escape_nonionizing.value(); }
  inline uint_fast32_t get_num_absorbed() { return _num_abs.value(); }
  inline uint_fast32_t get_num_abs_dens() { return _num_abs_dens.value(); }
  inline uint_fast32_t get_num_abs_dif() { return _num_abs_dif.value(); }
  inline uint_fast32_t get_num_abs_dust() { return _num_abs_dust.value(); }

  inline uint_fast32_t get_num_escaped_by_type(const PhotonType type) {
    return _num_escape_by_type[static_cast< size_t >(type)].value();
  }

  inline uint_fast32_t get_num_escaped_ionizing_by_type(const PhotonType type) {
    return _num_escape_ionizing_by_type[static_cast< size_t >(type)].value();
  }

  inline uint_fast32_t get_num_absorbed_by_type(const PhotonType type) {
    return _num_abs_by_type[static_cast< size_t >(type)].value();
  }

  inline uint_fast32_t get_num_reemitted_H() {
    return _num_reemitted_H.value();
  }

  inline uint_fast32_t get_num_reemitted_He() {
    return _num_reemitted_He.value();
  }

  inline void reset_counters() {
    _num_abs.set(0);
    _num_escape.set(0);
    _num_escape_ionizing.set(0);
    _num_escape_nonionizing.set(0);
    _num_abs_dust.set(0);
    _num_abs_dens.set(0);
    _num_abs_dif.set(0);
    _num_reemitted_H.set(0);
    _num_reemitted_He.set(0);

    for (size_t t = 0; t < PHOTONTYPE_NUMBER; ++t) {
      _num_injected_by_type[t].set(0);
      _num_abs_by_type[t].set(0);
      _num_escape_by_type[t].set(0);
      _num_escape_ionizing_by_type[t].set(0);
      _num_escape_nonionizing_by_type[t].set(0);
      for (uint_fast32_t i = 0; i < numbins; ++i) {
        _outgoing_spectra_by_type[t][i].set(0);
        _ingoing_spectra_by_type[t][i].set(0);
      }
    }

    for (uint_fast32_t i = 0; i < numbins; ++i) {
      _ingoing_spectrum[i].set(0);
      _outgoing_spectrum[i].set(0);
    }

    for (size_t i = 0; i < _scatter_histogram.size(); ++i) {
      _scatter_histogram[i].set(0);
    }
  }

  /**
   * @brief function that outputs re-emission statistics of photons
   */
  inline void print_stats() {
    // histogram thing
    {
      std::ofstream output_stats("photon_statistics.txt");
      output_stats << "# Scattering statistics for photons\n";
      output_stats << "# Nscatter\t BinCount  \n";
      for (uint_fast32_t i = 0; i < _scatter_histogram.size(); i++) {
        output_stats << i << "\t" << _scatter_histogram[i].value() << "\n";
      }
    }
    // outgoing spectrum
    {
      std::ofstream output_stats("leaking_spectrum.txt");
      output_stats << "# Frequency\t Spectrum \n";
      for (uint_fast32_t i = 0; i < _frequencies.size(); i++) {
        output_stats << _frequencies[i] << "\t" << _outgoing_spectrum[i].value() << "\n";
      }
    }
    // ingoing spectrum
    {
      std::ofstream output_stats("input_spectrum.txt");
      output_stats << "# Frequency\t Spectrum \n";
      for (uint_fast32_t i = 0; i < _frequencies.size(); i++) {
        output_stats << _frequencies[i] << "\t" << _ingoing_spectrum[i].value() << "\n";
      }
    }
  }

  /**
   * @brief Sum all thread-local photon counters and per-cell diffuse emission
   *        counts into master snapshot buffers, then zero thread-local arrays.
   */
  inline void reduce_thread_counters() {
    for (auto &tc : _thread_counters) {
      if (tc.num_abs > 0) {
        _num_abs.set(_num_abs.value() + static_cast< uint32_t >(tc.num_abs));
        tc.num_abs = 0;
      }
      if (tc.num_escape > 0) {
        _num_escape.set(_num_escape.value() + static_cast< uint32_t >(tc.num_escape));
        tc.num_escape = 0;
      }
      if (tc.num_escape_ionizing > 0) {
        _num_escape_ionizing.set(_num_escape_ionizing.value() + static_cast< uint32_t >(tc.num_escape_ionizing));
        tc.num_escape_ionizing = 0;
      }
      if (tc.num_escape_nonionizing > 0) {
        _num_escape_nonionizing.set(_num_escape_nonionizing.value() + static_cast< uint32_t >(tc.num_escape_nonionizing));
        tc.num_escape_nonionizing = 0;
      }

      for (size_t i = 0; i < tc.scatter_histogram.size(); ++i) {
        if (tc.scatter_histogram[i] > 0) {
          _scatter_histogram[i].set(_scatter_histogram[i].value() + tc.scatter_histogram[i]);
          tc.scatter_histogram[i] = 0;
        }
      }
      for (size_t b = 0; b < tc.ingoing_spectrum.size(); ++b) {
        if (tc.ingoing_spectrum[b] > 0) {
          _ingoing_spectrum[b].set(_ingoing_spectrum[b].value() + static_cast< uint32_t >(tc.ingoing_spectrum[b]));
          tc.ingoing_spectrum[b] = 0;
        }
        if (tc.outgoing_spectrum[b] > 0) {
          _outgoing_spectrum[b].set(_outgoing_spectrum[b].value() + static_cast< uint32_t >(tc.outgoing_spectrum[b]));
          tc.outgoing_spectrum[b] = 0;
        }
      }
      for (size_t t = 0; t < PHOTONTYPE_NUMBER; ++t) {
        if (tc.num_abs_by_type[t] > 0) {
          _num_abs_by_type[t].set(_num_abs_by_type[t].value() + static_cast< uint32_t >(tc.num_abs_by_type[t]));
          tc.num_abs_by_type[t] = 0;
        }
        if (tc.num_escape_by_type[t] > 0) {
          _num_escape_by_type[t].set(_num_escape_by_type[t].value() + static_cast< uint32_t >(tc.num_escape_by_type[t]));
          tc.num_escape_by_type[t] = 0;
        }
        if (tc.num_escape_ionizing_by_type[t] > 0) {
          _num_escape_ionizing_by_type[t].set(_num_escape_ionizing_by_type[t].value() + static_cast< uint32_t >(tc.num_escape_ionizing_by_type[t]));
          tc.num_escape_ionizing_by_type[t] = 0;
        }
        if (tc.num_escape_nonionizing_by_type[t] > 0) {
          _num_escape_nonionizing_by_type[t].set(_num_escape_nonionizing_by_type[t].value() + static_cast< uint32_t >(tc.num_escape_nonionizing_by_type[t]));
          tc.num_escape_nonionizing_by_type[t] = 0;
        }

        for (size_t b = 0; b < tc.ingoing_spectra_by_type[t].size(); ++b) {
          if (tc.ingoing_spectra_by_type[t][b] > 0) {
            _ingoing_spectra_by_type[t][b].set(_ingoing_spectra_by_type[t][b].value() + static_cast< uint32_t >(tc.ingoing_spectra_by_type[t][b]));
            tc.ingoing_spectra_by_type[t][b] = 0;
          }
          if (tc.outgoing_spectra_by_type[t][b] > 0) {
            _outgoing_spectra_by_type[t][b].set(_outgoing_spectra_by_type[t][b].value() + static_cast< uint32_t >(tc.outgoing_spectra_by_type[t][b]));
            tc.outgoing_spectra_by_type[t][b] = 0;
          }
        }
      }

      // Reduce per-cell emitted diffuse channel counts
      const size_t n_diff = std::min(tc.diffuse_emitted_counts.size(),
                                     _snap_diffuse_emitted_counts.size());
      for (size_t i = 0; i < n_diff; ++i) {
        if (tc.diffuse_emitted_counts[i] > 0) {
          _snap_diffuse_emitted_counts[i] += tc.diffuse_emitted_counts[i];
          tc.diffuse_emitted_counts[i] = 0;
        }
      }
    }
  }



  inline void write_snapshot_photon_statistics(const std::string &filename) {
#ifdef HAVE_HDF5
    if (filename.empty()) {
      return;
    }

    // Ensure any remaining thread-local counters are reduced before writing
    reduce_thread_counters();

    HDF5Tools::HDF5File file =
        HDF5Tools::open_file(filename, HDF5Tools::HDF5FILEMODE_APPEND);

    // =========================================================================
    // 1. GLOBAL & PER-CHANNEL PHOTON STATISTICS
    // =========================================================================
    HDF5Tools::HDF5Group photon_stats =
        HDF5Tools::create_group(file, "PhotonStatistics");

    double min_freq_val = min_frequency;
    double max_freq_val = max_frequency;
    uint32_t num_bins_val = static_cast< uint32_t >(numbins);
    uint32_t steps_in_snapshot = static_cast< uint32_t >(_recorded_steps_count);

    HDF5Tools::write_attribute< double >(photon_stats, "MinFrequency", min_freq_val);
    HDF5Tools::write_attribute< double >(photon_stats, "MaxFrequency", max_freq_val);
    HDF5Tools::write_attribute< uint32_t >(photon_stats, "NumBins", num_bins_val);
    HDF5Tools::write_attribute< uint32_t >(photon_stats, "StepsInSnapshot", steps_in_snapshot);

    std::string freq_units = "Hz";
    HDF5Tools::write_attribute< std::string >(photon_stats, "FrequencyUnits", freq_units);

    // Save frequency bin axis definition
    HDF5Tools::write_dataset< double >(photon_stats, "Frequencies", _frequencies);

    // Active emitter channels (indices 0..6 in PhotonType)
    constexpr size_t NUM_ACTIVE_CHANNELS = 7;
    const std::array< std::string, NUM_ACTIVE_CHANNELS > channel_names = {
        "Source", "DiffuseH", "DiffuseHe",
        "ShockMetal", "ShockHePlus", "ShockHe0", "ShockBremsstrahlung"
    };

    if (steps_in_snapshot == 0) {
      _history_absorbed.push_back(0);
      _history_escaped.push_back(0);
      _history_escaped_ionizing.push_back(0);
      _history_escaped_nonionizing.push_back(0);
      _history_absorbed_dust.push_back(0);
      _history_absorbed_dens.push_back(0);
      _history_absorbed_dif.push_back(0);

      for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
        _history_injected_by_type[t].push_back(0);
        _history_absorbed_by_type[t].push_back(0);
        _history_escaped_by_type[t].push_back(0);
        _history_escaped_ionizing_by_type[t].push_back(0);
        _history_escaped_nonionizing_by_type[t].push_back(0);
      }

      for (uint32_t i = 0; i < num_bins_val; ++i) {
        _history_ingoing_spectra.push_back(0);
        _history_outgoing_spectra.push_back(0);
        for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
          _history_outgoing_spectra_by_type[t].push_back(0);
          _history_ingoing_spectra_by_type[t].push_back(0);
        }
      }
    }

    // Write global scalar histories
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalAbsorbed", _history_absorbed);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalEscaped", _history_escaped);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalEscapedIonizing", _history_escaped_ionizing);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalEscapedNonIonizing", _history_escaped_nonionizing);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalAbsorbedDust", _history_absorbed_dust);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalAbsorbedDense", _history_absorbed_dens);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryTotalAbsorbedDiffuse", _history_absorbed_dif);

    // Write global spectra histories
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryIngoingSpectrum", _history_ingoing_spectra);
    HDF5Tools::write_dataset< uint32_t >(photon_stats, "HistoryOutgoingSpectrum", _history_outgoing_spectra);

    // Write per-channel scalar & spectrum histories
    for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryInjected_" + channel_names[t], _history_injected_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryAbsorbed_" + channel_names[t], _history_absorbed_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryEscaped_" + channel_names[t], _history_escaped_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryEscapedIonizing_" + channel_names[t], _history_escaped_ionizing_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryEscapedNonIonizing_" + channel_names[t], _history_escaped_nonionizing_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryOutgoingSpectrum_" + channel_names[t], _history_outgoing_spectra_by_type[t]);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "HistoryIngoingSpectrum_" + channel_names[t], _history_ingoing_spectra_by_type[t]);
    }

    // Write per-cell diffuse emitted packet counts (flattened [N_cells * 6])
    if (!_snap_diffuse_emitted_counts.empty()) {
      uint32_t num_diffuse_cells =
          static_cast< uint32_t >(_snap_diffuse_emitted_counts.size() / 6);
      std::string diffuse_legend =
          "0:H_rec, 1:He_rec, 2:CIE_Metal, 3:He+_coll, 4:He0_coll, 5:Bremsstrahlung";
      HDF5Tools::write_attribute< uint32_t >(
          photon_stats, "NumDiffuseTrackedCells", num_diffuse_cells);
      HDF5Tools::write_attribute< std::string >(
          photon_stats, "DiffuseEmittedChannelLegend", diffuse_legend);
      HDF5Tools::write_dataset< uint32_t >(
          photon_stats, "DiffuseEmittedChannelCounts", _snap_diffuse_emitted_counts);
    }

    HDF5Tools::close_group(photon_stats);

    // =========================================================================
    // 2. INDIVIDUAL ESCAPING PHOTON ORIGIN CATALOGUE 
    // =========================================================================
    for (auto &thread_vec : _thread_escaped_catalogue) {
      for (const auto &rec : thread_vec) {
        _snap_esc_source_index.push_back(rec.source_index);
        _snap_esc_photon_type.push_back(rec.photon_type);
        _snap_esc_frequency.push_back(rec.frequency);
        _snap_esc_scatter_count.push_back(rec.scatter_count);
      }
      thread_vec.clear();
    }

    HDF5Tools::HDF5Group esc_cat =
        HDF5Tools::create_group(file, "EscapedPhotonCatalogue");

    uint32_t num_escaped_records =
        static_cast< uint32_t >(_snap_esc_source_index.size());
    std::string type_legend =
        "0:Source, 1:DiffuseH, 2:DiffuseHe, 3:ShockMetal, 4:ShockHe+, 5:ShockHe0, 6:ShockFF";

    HDF5Tools::write_attribute< uint32_t >(
        esc_cat, "NumberOfEscapedPhotons", num_escaped_records);
    HDF5Tools::write_attribute< std::string >(
        esc_cat, "FrequencyUnits", freq_units);
    HDF5Tools::write_attribute< std::string >(
        esc_cat, "PhotonTypeLegend", type_legend);

    if (!_snap_esc_source_index.empty()) {
      HDF5Tools::write_dataset< double >(
          esc_cat, "SourceIndex", _snap_esc_source_index);
      HDF5Tools::write_dataset< double >(
          esc_cat, "PhotonType", _snap_esc_photon_type);
      HDF5Tools::write_dataset< double >(
          esc_cat, "EscapingFrequency", _snap_esc_frequency);
      HDF5Tools::write_dataset< double >(
          esc_cat, "ScatterCount", _snap_esc_scatter_count);
    }

    HDF5Tools::close_group(esc_cat);
    HDF5Tools::close_file(file);

    // =========================================================================
    // 3. CLEAR SNAPSHOT BUFFERS
    // =========================================================================
    _history_absorbed.clear();
    _history_escaped.clear();
    _history_escaped_ionizing.clear();
    _history_escaped_nonionizing.clear();
    _history_absorbed_dust.clear();
    _history_absorbed_dens.clear();
    _history_absorbed_dif.clear();
    _history_ingoing_spectra.clear();
    _history_outgoing_spectra.clear();

    for (size_t t = 0; t < NUM_ACTIVE_CHANNELS; ++t) {
      _history_injected_by_type[t].clear();
      _history_absorbed_by_type[t].clear();
      _history_escaped_by_type[t].clear();
      _history_escaped_ionizing_by_type[t].clear();
      _history_escaped_nonionizing_by_type[t].clear();
      _history_outgoing_spectra_by_type[t].clear();
      _history_ingoing_spectra_by_type[t].clear();
    }

    _snap_esc_source_index.clear();
    _snap_esc_photon_type.clear();
    _snap_esc_frequency.clear();
    _snap_esc_scatter_count.clear();
    _snap_diffuse_emitted_counts.clear();

    _recorded_steps_count = 0;
#else
    (void)filename;
#endif
  }


};






#endif // PHOTONPACKETSTATISTICS_HPP

