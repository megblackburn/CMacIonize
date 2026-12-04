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
 * @file DistributedPhotonSource.hpp
 *
 * @brief PhotonSource to be used by a distributed grid consisting of subgrids.
 *
 * @author Bert Vandenbroucke (bv7@st-andrews.ac.uk)
 */
#ifndef DISTRIBUTEDPHOTONSOURCE_HPP
#define DISTRIBUTEDPHOTONSOURCE_HPP

#include "DensitySubGridCreator.hpp"
#include "PhotonSourceDistribution.hpp"
#include "CombinedDiffuseSources.hpp"
#include "RandomGenerator.hpp"
#include "ThreadLock.hpp"

#include <cmath>

/**
 * @brief PhotonSource to be used by a distributed grid consisting of subgrids.
 */
//template < class _subgrid_type_ > class DistributedPhotonSource { 
template < typename _subgrid_type_, typename _creator_type > class DistributedPhotonSource { // mgb edit 24.04.2026
private:
  /*! @brief Number of photons to emit from each source. */
  std::vector< size_t > _total_number_of_photons;

  /*! @brief Number of photons already emitted from each source. */
  std::vector< size_t > _number_done;

  /*! @brief Position of each source (in m). */
  std::vector< CoordinateVector<> > _positions;

  std::vector< int > _original_indexes;

  /*! @brief Subgrid corresponding to each source. */
  std::vector< size_t > _subgrids;

  /*! @brief Lock for each source. */
  std::vector< ThreadLock > *_locks;

public:
  /**
   * @brief Constructor.
   *
   * @param number_of_photons Total number of photon packets to emit.
   * @param distribution PhotonSourceDistribution specifying the positions and
   * weights of all the sources.
   * @param grid_creator Distributed grid.
   */
 //  template < typename CreatorType >
  DistributedPhotonSource(
      const size_t number_of_photons, PhotonSourceDistribution &distribution,
      _creator_type &grid_creator) { 

    size_t number_done = 0;
    std::vector< size_t > overhead;
    const photonsourcenumber_t number_of_sources =
        distribution.get_number_of_sources();
    double active_weight = 0.;
    size_t number_of_active_sources = 0;
    for (photonsourcenumber_t isource = 0; isource < number_of_sources;
         ++isource) {
      if (grid_creator.contains(distribution.get_position(isource))) {
        const double weight = distribution.get_weight(isource);
        if (!std::isfinite(weight) || weight < 0.) {
          cmac_error("Invalid photon-source weight for source %zu: %g.",
                     static_cast< size_t >(isource), weight);
        }
        active_weight += weight;
        ++number_of_active_sources;
      }
    }
    if (number_of_photons > 0 &&
        (number_of_active_sources == 0 || !(active_weight > 0.) ||
         !std::isfinite(active_weight))) {
      cmac_error("Cannot distribute %zu photon packets: %zu active sources "
                 "have total weight %g. Aborting instead of entering a "
                 "no-progress photon scheduling loop.",
                 number_of_photons, number_of_active_sources, active_weight);
    }

    for (photonsourcenumber_t isource = 0; isource < number_of_sources;
         ++isource) {
      const CoordinateVector<> position = distribution.get_position(isource);
      // A moved source can be outside the grid before its distribution has
      // removed it.  Never turn that position into an unchecked subgrid index.
      if (!grid_creator.contains(position)) {
        continue;
      }
      typename DensitySubGridCreator< _subgrid_type_ >::iterator first_cell =
          grid_creator.get_subgrid(position);

      //std::cout << "DEBUG: Mapping position (" 
      //    << position.x() << ", " << position.y() << ", " << position.z() 
       //   << ") to index " << first_cell.get_index() << std::endl;

      std::vector< size_t > subgrids(1, first_cell.get_index());
      std::pair< typename _creator_type::iterator, // mgb edit 24.04.2026
                 typename _creator_type::iterator > // mgb edit 24.04.2026
          copies = first_cell.get_copies();
      if (copies.first != grid_creator.all_end()) {
        for (auto it = copies.first; it != copies.second; ++it) {
          subgrids.push_back(it.get_index());
        }
      }
      const size_t number_this_source =
          number_of_photons * distribution.get_weight(isource) / active_weight;
      const size_t number_per_copy = number_this_source / subgrids.size();
      const size_t breakpoint = number_this_source % subgrids.size();
      const size_t old_size = _subgrids.size();
      for (size_t i = 0; i < subgrids.size(); ++i) {
        _subgrids.push_back(subgrids[i]);
        _positions.push_back(position);
        _original_indexes.push_back(isource);
        _total_number_of_photons.push_back(number_per_copy);
        if (i < breakpoint) {
          ++_total_number_of_photons.back();
        }
        _number_done.push_back(0);
      }
      overhead.push_back(old_size + breakpoint);
      number_done += number_this_source;
    }
    if (overhead.empty()) {
      if (number_of_photons > 0) {
        cmac_error("No distributed photon sources were created for %zu "
                   "requested photon packets. Aborting instead of spinning "
                   "forever.",
                   number_of_photons);
      }
      _locks = new std::vector< ThreadLock >();
      return;
    }
    const size_t num_overhead = number_of_photons - number_done;
    RandomGenerator random_generator;
    for (size_t i = 0; i < num_overhead; ++i) {
      const size_t index =
          random_generator.get_uniform_random_double() * overhead.size();
      ++_total_number_of_photons[overhead[index]];
    }

    number_done = 0;
    for (size_t i = 0; i < _subgrids.size(); ++i) {
      number_done += _total_number_of_photons[i];
    }
    if (number_done != number_of_photons) {
      cmac_error("Distributed photon-source allocation produced %zu packets, "
                 "but %zu were requested.",
                 number_done, number_of_photons);
    }

    _locks = new std::vector< ThreadLock >(_subgrids.size());
  }


  /**
   * @brief Constructor.
   *
   * @param number_of_photons Total number of photon packets to emit.
   * @param distribution PhotonSourceDistribution specifying the positions and
   * weights of all the sources.
   * @param grid_creator Distributed grid.
   */
 //  template < typename CreatorType >
  DistributedPhotonSource(const size_t number_of_photons,
                          CombinedDiffuseSources &distribution,
                          _creator_type &grid_creator) {

    const photonsourcenumber_t number_of_sources =
        distribution.get_number_of_diffuse_sources();

    double active_weight = 0.;
    size_t number_of_active_sources = 0;

    #ifdef HAVE_OPENMP
    #pragma omp parallel for reduction(+ : active_weight, number_of_active_sources) schedule(static) if(number_of_sources > 10000)
    #endif
    for (photonsourcenumber_t isource = 0; isource < number_of_sources;
         ++isource) {
      const double weight = distribution.get_diffuse_weight(isource);
      if (weight > 0. && std::isfinite(weight)) {
        active_weight += weight;
        ++number_of_active_sources;
      }
    }

    if (number_of_photons > 0 &&
        (number_of_active_sources == 0 || !(active_weight > 0.) ||
         !std::isfinite(active_weight))) {
      cmac_error("Cannot distribute %zu combined diffuse photon packets: %zu "
                 "active sources have total weight %g. Aborting instead of "
                 "entering a no-progress photon scheduling loop.",
                 number_of_photons, number_of_active_sources, active_weight);
    }

    if (number_of_photons == 0 || number_of_active_sources == 0) {
      _locks = new std::vector< ThreadLock >();
      return;
    }

    // Pre-cache copy indices once per original subgrid
    const size_t n_orig_subgrids = grid_creator.number_of_original_subgrids();
    std::vector< std::vector< size_t > > cached_subgrid_copies(n_orig_subgrids);
    for (size_t igrid = 0; igrid < n_orig_subgrids; ++igrid) {
      auto first_cell = grid_creator.get_subgrid(igrid);
      cached_subgrid_copies[igrid].push_back(igrid);
      auto copies = first_cell.get_copies();
      if (copies.first != grid_creator.all_end()) {
        for (auto it = copies.first; it != copies.second; ++it) {
          cached_subgrid_copies[igrid].push_back(it.get_index());
        }
      }
    }

    const size_t est_entries = std::min< size_t >(
        number_of_photons + number_of_active_sources,
        2 * number_of_active_sources);
    _subgrids.reserve(est_entries);
    _positions.reserve(est_entries);
    _original_indexes.reserve(est_entries);
    _total_number_of_photons.reserve(est_entries);
    _number_done.reserve(est_entries);

    std::vector< size_t > overhead;
    std::vector< double > overhead_weights;
    overhead.reserve(number_of_active_sources);
    overhead_weights.reserve(number_of_active_sources);

    size_t number_done = 0;
    const double scale = static_cast< double >(number_of_photons) / active_weight;

    for (photonsourcenumber_t isource = 0; isource < number_of_sources;
         ++isource) {
      const double weight = distribution.get_diffuse_weight(isource);
      if (!(weight > 0.)) {
        continue;
      }
      const CoordinateVector<> position =
          distribution.get_diffuse_position(isource);
      const size_t orig_igrid =
          distribution.get_diffuse_subgrid_index(isource);
      const std::vector< size_t > &subgrids = cached_subgrid_copies[orig_igrid];

      const double exact_this_source = scale * weight;
      const size_t number_this_source =
          static_cast< size_t >(exact_this_source);
      const double remainder =
          exact_this_source - static_cast< double >(number_this_source);

      const size_t n_copies = subgrids.size();
      const size_t number_per_copy = number_this_source / n_copies;
      const size_t breakpoint = number_this_source % n_copies;
      const size_t old_size = _subgrids.size();

      const size_t active_copies =
          (number_per_copy > 0) ? n_copies : (breakpoint + 1);
      for (size_t i = 0; i < active_copies && i < n_copies; ++i) {
        _subgrids.push_back(subgrids[i]);
        _positions.push_back(position);
        _original_indexes.push_back(isource);
        _total_number_of_photons.push_back(number_per_copy +
                                           (i < breakpoint ? 1 : 0));
        _number_done.push_back(0);
      }
      if (remainder > 0.0) {
        overhead.push_back(old_size + std::min(breakpoint, n_copies - 1));
        overhead_weights.push_back(remainder);
      }
      number_done += number_this_source;
    }

    const size_t num_overhead = number_of_photons - number_done;
    if (num_overhead > 0 && !overhead.empty()) {
      std::vector< double > cdf(overhead_weights.size());
      double total_rem = 0.0;
      for (size_t i = 0; i < overhead_weights.size(); ++i) {
        total_rem += overhead_weights[i];
        cdf[i] = total_rem;
      }
      RandomGenerator random_generator;
      for (size_t i = 0; i < num_overhead; ++i) {
        const double r =
            random_generator.get_uniform_random_double() * total_rem;
        const size_t idx = static_cast< size_t >(
            std::lower_bound(cdf.begin(), cdf.end(), r) - cdf.begin());
        ++_total_number_of_photons[overhead[std::min(idx, overhead.size() - 1)]];
      }
    }

    _locks = new std::vector< ThreadLock >(_subgrids.size());
  }



  /**
   * @brief Destructor.
   */
  inline ~DistributedPhotonSource() { delete _locks; }

  /**
   * @brief Get the number of sources.
   *
   * @return Total number of sources stored (including copies).
   */
  inline size_t get_number_of_sources() const { return _subgrids.size(); }

  /**
   * @brief Get the number of photon batches of the given size for the source
   * with the given index.
   *
   * @param source_index Index of a source.
   * @param batch_size Size of a single batch.
   * @return Number of batches (including optional non-full final batches).
   */
  inline size_t get_number_of_batches(const size_t source_index,
                                      const size_t batch_size) const {
    return _total_number_of_photons[source_index] / batch_size +
           (_total_number_of_photons[source_index] % batch_size > 0);
  }

  /**
   * @brief Get the next batch of photons for the source with the given index.
   *
   * @param source_index Index of a source.
   * @param max_number Maximum number of photons in the batch.
   * @return Number of photons in the batch or 0 if all photons have been
   * emitted.
   */
  inline size_t get_photon_batch(const size_t source_index,
                                 const size_t max_number) {

    cmac_assert(source_index < _subgrids.size());

    if (_number_done[source_index] == _total_number_of_photons[source_index]) {
      return 0;
    }
    (*_locks)[source_index].lock();
    const size_t number_of_photons =
        std::min(max_number, _total_number_of_photons[source_index] -
                                 _number_done[source_index]);
    _number_done[source_index] += number_of_photons;
    (*_locks)[source_index].unlock();
    return number_of_photons;
  }

  /**
   * @brief Get the index of the subgrid corresponding to the given source.
   *
   * @param source_index Index of a source.
   * @return Index of the corresponding subgrid.
   */
  inline size_t get_subgrid(const size_t source_index) const {
    return _subgrids[source_index];
  }

  /**
   * @brief Get the position of the source with the given index.
   *
   * @param source_index Index of a source.
   * @return Position of the corresponding source (in m). */
  inline CoordinateVector<> get_position(const size_t source_index) const {
    return _positions[source_index];
  }

  inline int get_index(const size_t source_index) const {
    return _original_indexes[source_index];
  }

  /**
   * @brief Reset the internal counters to start a new photon propagation step.
   */
  inline void reset() {
    for (size_t i = 0; i < _subgrids.size(); ++i) {
      _number_done[i] = 0;
    }
  }
};

#endif // DISTRIBUTEDPHOTONSOURCE_HPP
