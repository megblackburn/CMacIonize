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
 * @file BarnesHutTree.hpp
 *
 * @brief Barns Hut Tree
 *
 * @author Bert Vandenbroucke (bv7@st-andrews.ac.uk) ??
 */

#ifndef BARNESHUTTREE_HPP
#define BARNESHUTTREE_HPP

#include "PhysicalConstants.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

class BarnesHutTree {
public:
  struct TreeNode {
    double mass;
    double com_x;
    double com_y;
    double com_z;
    double dimensions;
    double mid_x;
    double mid_y;
    double mid_z;
    std::array<int32_t, 8> children;
    double single_volume;
    bool has_single_particle;

    std::array<bool, 3> _periodicity;
    double _mean_density;
    bool _has_mass;



    TreeNode(const double node_dimensions, const double mx, const double my,
             const double mz)
        : mass(0.0), com_x(0.0), com_y(0.0), com_z(0.0),
          dimensions(node_dimensions), mid_x(mx), mid_y(my), mid_z(mz),
          single_volume(0.0), has_single_particle(false) {
      children.fill(-1);
    }
  };

  BarnesHutTree(const CoordinateVector<double> &grid_dimensions,
                const CoordinateVector<double> box_anchor, const double theta,
                const size_t expected_cells = 0,
                const std::array<bool, 3> periodicity = {false, false, false},
                const double x_shear_shift = 0.0)
      : _grid_dimensions(grid_dimensions), _box_anchor(box_anchor),
        _theta2(theta * theta),
        _newton_G(PhysicalConstants::get_physical_constant(
            PHYSICALCONSTANT_NEWTON_CONSTANT)),
        _periodicity(periodicity), _x_shear_shift(x_shear_shift),
        _mean_density(0.0), _has_mass(false) {

    _root_dimension = _grid_dimensions.max();
    _root_midpoint = _box_anchor + 0.5 * _grid_dimensions;
    _root_mass = 0.0;
    _root_com_x = 0.0;
    _root_com_y = 0.0;
    _root_com_z = 0.0;

    const double oct_dim = _root_dimension * 0.5;
    const double quarter = oct_dim * 0.5;
    const size_t per_octant = (expected_cells > 0) ? (expected_cells / 5) : 0;

    for (size_t i = 0; i < 8; ++i) {
      if (per_octant > 0) {
        _octants[i].reserve(per_octant);
      }
      _octants[i].emplace_back(oct_dim,
                               _root_midpoint.x() + (i & 1 ? quarter : -quarter),
                               _root_midpoint.y() + (i & 2 ? quarter : -quarter),
                               _root_midpoint.z() + (i & 4 ? quarter : -quarter));
    }
  }

  BarnesHutTree(const CoordinateVector<double> &grid_dimensions,
                const CoordinateVector<double> box_anchor, const double theta,
          const size_t expected_cells, const bool *periodicity,
          const double x_shear_shift = 0.0)
      : BarnesHutTree(
            grid_dimensions, box_anchor, theta, expected_cells,
            periodicity
                ? std::array<bool, 3>{periodicity[0], periodicity[1], periodicity[2]}
          : std::array<bool, 3>{false, false, false},
        x_shear_shift) {}


  template <typename SubGridCreatorType>
  void build_parallel(SubGridCreatorType *grid_creator) {
    const size_t num_orig_subgrids = grid_creator->number_of_original_subgrids();

    // 1. Compute mean density ONLY when all 3 axes are periodic (Jeans swindle)
    //    For 2D periodic tallboxes {true, true, false}, _mean_density stays 0.0
    //    so vertical disc self-gravity is preserved.
    _mean_density = 0.0;
    const bool all_periodic =
        _periodicity[0] && _periodicity[1] && _periodicity[2];
    if (all_periodic) {
      double sum_mass = 0.0;
      double sum_vol = 0.0;
      for (size_t this_igrid = 0; this_igrid < num_orig_subgrids; ++this_igrid) {
        HydroDensitySubGrid &subgrid = *grid_creator->get_subgrid(this_igrid);
        for (auto it = subgrid.hydro_begin(); it != subgrid.hydro_end(); ++it) {
          const double m = it.get_hydro_variables().get_conserved_mass();
          const double v = it.get_volume();
          if (std::isfinite(m) && v > 0.0) {
            sum_mass += m;
            sum_vol += v;
          }
        }
      }
      if (sum_vol > 0.0) {
        _mean_density = sum_mass / sum_vol;
      }
    }

#ifdef HAVE_OPENMP
#pragma omp parallel for schedule(static, 1)
#endif
    for (size_t oct = 0; oct < 8; ++oct) {
      std::vector<TreeNode> &nodes = _octants[oct];
      for (size_t this_igrid = 0; this_igrid < num_orig_subgrids; ++this_igrid) {
        HydroDensitySubGrid &subgrid = *grid_creator->get_subgrid(this_igrid);
        for (auto it = subgrid.hydro_begin(); it != subgrid.hydro_end(); ++it) {
          const double raw_mass = it.get_hydro_variables().get_conserved_mass();
          const double cell_vol = it.get_volume();
          if (!std::isfinite(raw_mass) || !(cell_vol > 0.0)) continue;

          // 2. Subtract mean background mass when all_periodic is true
          const double cell_mass = raw_mass - _mean_density * cell_vol;
          if (cell_mass == 0.0) continue;

          const CoordinateVector<double> pos = it.get_cell_midpoint();
          size_t target_oct = 0;
          if (pos.x() >= _root_midpoint.x()) target_oct |= 1;
          if (pos.y() >= _root_midpoint.y()) target_oct |= 2;
          if (pos.z() >= _root_midpoint.z()) target_oct |= 4;

          if (target_oct == oct) {
            insert_recursive(nodes, 0, pos.x(), pos.y(), pos.z(), cell_mass,
                             cell_vol, 1);
          }
        }
      }
    }

    // 3. Track whether any octant contains non-zero mass (even if net sum = 0)
    _has_mass = false;
    double tot_m = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    for (size_t oct = 0; oct < 8; ++oct) {
      const TreeNode &top = _octants[oct].front();
      if (top.mass != 0.0 || top.children.front() != -1) {
        _has_mass = true;
      }
      if (top.mass != 0.0) {
        tot_m += top.mass;
        cx += top.mass * top.com_x;
        cy += top.mass * top.com_y;
        cz += top.mass * top.com_z;
      }
    }
    _root_mass = tot_m;
    if (tot_m != 0.0) {
      _root_com_x = cx / tot_m;
      _root_com_y = cy / tot_m;
      _root_com_z = cz / tot_m;
    }
  }


  inline CoordinateVector<double>
  compute_gravity(HydroDensitySubGrid::hydroiterator &cell) const {
    CoordinateVector<double> acceleration(0.0, 0.0, 0.0);
    if (_root_mass > 0.0) {
      const CoordinateVector<double> pos = cell.get_cell_midpoint();
      const double cell_mass = cell.get_hydro_variables().get_conserved_mass();
      const double cell_size = std::cbrt(cell.get_volume());
      const double softening2 = 0.25 * cell_size * cell_size;
      double total_potential =
          cell.get_hydro_variables().get_gravitational_potential();

      double ax = 0.0, ay = 0.0, az = 0.0;
      for (size_t oct = 0; oct < 8; ++oct) {
        if (_octants[oct].front().mass > 0.0) {
          compute_gravity_recursive(_octants[oct], 0, pos.x(), pos.y(), pos.z(),
                                    cell_mass, softening2, total_potential, ax,
                                    ay, az);
        }
      }
      cell.get_hydro_variables().set_gravitational_potential(total_potential);
      acceleration = CoordinateVector<double>(ax, ay, az);
    }
    return acceleration;
  }

  ~BarnesHutTree() = default;

private:
  std::array<std::vector<TreeNode>, 8> _octants;
  CoordinateVector<double> _grid_dimensions;
  CoordinateVector<double> _box_anchor;
  CoordinateVector<double> _root_midpoint;
  double _root_dimension;
  double _root_mass;
  double _root_com_x;
  double _root_com_y;
  double _root_com_z;
  double _theta2;
  double _newton_G;

  std::array<bool, 3> _periodicity;
  double _x_shear_shift;
  double _mean_density;
  bool _has_mass;

  inline size_t child_index(const TreeNode &node, const double px,
                            const double py, const double pz) const {
    size_t index = 0;
    if (px >= node.mid_x) index |= 1;
    if (py >= node.mid_y) index |= 2;
    if (pz >= node.mid_z) index |= 4;
    return index;
  }

  inline void subdivide(std::vector<TreeNode> &nodes, const int32_t node_idx) {
    const double child_dim = nodes[node_idx].dimensions * 0.5;
    const double quarter = child_dim * 0.5;
    const double mx = nodes[node_idx].mid_x;
    const double my = nodes[node_idx].mid_y;
    const double mz = nodes[node_idx].mid_z;

    for (size_t i = 0; i < 8; ++i) {
      const int32_t child_idx = static_cast<int32_t>(nodes.size());
      nodes[node_idx].children[i] = child_idx;
      nodes.emplace_back(child_dim, mx + (i & 1 ? quarter : -quarter),
                         my + (i & 2 ? quarter : -quarter),
                         mz + (i & 4 ? quarter : -quarter));
    }
  }

  void insert_recursive(std::vector<TreeNode> &nodes, const int32_t node_idx,
                        const double px, const double py, const double pz,
                        const double p_mass, const double p_vol,
                        const int depth) {
    if (nodes[node_idx].mass == 0.0 && nodes[node_idx].children.front() == -1) {
      TreeNode &node = nodes[node_idx];
      node.mass = p_mass;
      node.com_x = px;
      node.com_y = py;
      node.com_z = pz;
      node.single_volume = p_vol;
      node.has_single_particle = true;
      return;
    }

    if (nodes[node_idx].has_single_particle) {
      const double old_x = nodes[node_idx].com_x;
      const double old_y = nodes[node_idx].com_y;
      const double old_z = nodes[node_idx].com_z;
      const double dx = old_x - px;
      const double dy = old_y - py;
      const double dz = old_z - pz;

      if (depth >= 32 || (dx * dx + dy * dy + dz * dz) == 0.0) {
        TreeNode &node = nodes[node_idx];
        const double total_mass = node.mass + p_mass;
        const double inv_tot = 1.0 / total_mass;
        node.com_x = (old_x * node.mass + px * p_mass) * inv_tot;
        node.com_y = (old_y * node.mass + py * p_mass) * inv_tot;
        node.com_z = (old_z * node.mass + pz * p_mass) * inv_tot;
        node.mass = total_mass;
        return;
      }

      const double old_mass = nodes[node_idx].mass;
      const double old_vol = nodes[node_idx].single_volume;
      nodes[node_idx].has_single_particle = false;
      subdivide(nodes, node_idx);
      const int32_t old_child =
          nodes[node_idx].children[child_index(nodes[node_idx], old_x, old_y, old_z)];
      insert_recursive(nodes, old_child, old_x, old_y, old_z, old_mass, old_vol,
                       depth + 1);
    }

    TreeNode &node = nodes[node_idx];
    const double total_mass = node.mass + p_mass;
    const double inv_tot = 1.0 / total_mass;
    node.com_x = (node.com_x * node.mass + px * p_mass) * inv_tot;
    node.com_y = (node.com_y * node.mass + py * p_mass) * inv_tot;
    node.com_z = (node.com_z * node.mass + pz * p_mass) * inv_tot;
    node.mass = total_mass;

    const int32_t target_child =
        node.children[child_index(node, px, py, pz)];
    insert_recursive(nodes, target_child, px, py, pz, p_mass, p_vol, depth + 1);
  }

    void compute_gravity_recursive(const std::vector<TreeNode> &nodes,
                                 const int32_t node_idx, const double px,
                                 const double py, const double pz,
                                 const double cell_mass,
                                 const double softening2,
                                 double &total_potential, double &ax,
                                 double &ay, double &az) const {
    const TreeNode &node = nodes[node_idx];
    if (!(node.mass > 0.0)) {
      return;
    }

    double rx = node.com_x - px;
    double ry = node.com_y - py;
    double rz = node.com_z - pz;

    double gx = node.mid_x - px;
    double gy = node.mid_y - py;
    double gz = node.mid_z - pz;

    wrap_periodic_displacement(rx, ry, rz);
    wrap_periodic_displacement(gx, gy, gz);

    const double r2 = rx * rx + ry * ry + rz * rz;
    const bool is_leaf = (node.children.front() == -1);

    if (is_leaf && r2 == 0.0) {
      return;
    }

    const double r2_geom = gx * gx + gy * gy + gz * gz;

    if (is_leaf ||
        (r2_geom > 0.0 && node.dimensions * node.dimensions <= _theta2 * r2_geom)) {
      const double r2_soft = r2 + softening2;
      const double inv_r = 1.0 / std::sqrt(r2_soft);
      const double inv_r3 = inv_r * inv_r * inv_r;
      const double gm = _newton_G * node.mass;

      total_potential += -0.5 * gm * cell_mass * inv_r;
      const double fac = gm * inv_r3;
      ax += fac * rx;
      ay += fac * ry;
      az += fac * rz;
      return;
    }

    for (size_t i = 0; i < 8; ++i) {
      const int32_t child = node.children[i];
      if (child != -1) {
        compute_gravity_recursive(nodes, child, px, py, pz, cell_mass,
                                  softening2, total_potential, ax, ay, az);
      }
    }
  }

  inline void wrap_periodic_displacement(double &dx, double &dy,
                                         double &dz) const {
    if (_periodicity[0]) {
      const double Lx = _grid_dimensions.x();
      const double x_images = std::round(dx / Lx);
      dx -= Lx * x_images;
      dy -= _x_shear_shift * x_images;
    }
    if (_periodicity[1]) {
      const double Ly = _grid_dimensions.y();
      dy -= Ly * std::round(dy / Ly);
    }
    if (_periodicity[2]) {
      const double Lz = _grid_dimensions.z();
      dz -= Lz * std::round(dz / Lz);
    }
  }

};
#endif