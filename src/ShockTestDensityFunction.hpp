#ifndef SHOCKTESTDENSITYFUNCTION_HPP
#define SHOCKTESTDENSITYFUNCTION_HPP

#include "DensityFunction.hpp"
#include "Log.hpp"
#include "ParameterFile.hpp"
#include "PhysicalConstants.hpp"

#include <cmath>

/**
 * @brief Planar radiative shock initial condition comparable to MAPPINGS III/V
 *        (Allen et al. 2008; Sutherland & Dopita 2017).
 *
 * Supports:
 *  - colliding_flow = true: symmetric inflow (+v_s/2 for x < x0, -v_s/2 for x >= x0)
 *    so the shock front remains stationary in the grid frame.
 *  - colliding_flow = false: Rankine-Hugoniot strong-shock jump at x = x0.
 */
class ShockTestDensityFunction : public DensityFunction {
private:
  double _density;
  double _temperature;
  double _neutral_fraction_H;
  double _shock_velocity;
  double _shock_x0;
  double _gamma;
  bool _colliding_flow;

public:
  ShockTestDensityFunction(ParameterFile &params, Log *log = nullptr)
      : _density(params.get_physical_value< QUANTITY_NUMBER_DENSITY >(
            "DensityFunction:density", "1.0 cm^-3")),
        _temperature(params.get_physical_value< QUANTITY_TEMPERATURE >(
            "DensityFunction:temperature", "100. K")),
        _neutral_fraction_H(
            params.get_value< double >("DensityFunction:neutral fraction H", 0.999)),
        _shock_velocity(params.get_physical_value< QUANTITY_VELOCITY >(
            "DensityFunction:shock_velocity", "200. km s^-1")),
        _shock_x0(params.get_physical_value< QUANTITY_LENGTH >(
            "DensityFunction:shock_x0", "0. pc")),
        _gamma(params.get_value< double >("DensityFunction:gamma", 5.0 / 3.0)),
        _colliding_flow(
            params.get_value< bool >("DensityFunction:colliding_flow", true)) {

    if (log) {
      log->write_status(
          "Created ShockTestDensityFunction: n0 = ", _density,
          " m^-3, T0 = ", _temperature, " K, v_shock = ", _shock_velocity,
          " m s^-1, colliding_flow = ", _colliding_flow);
    }
  }

  virtual DensityValues operator()(const Cell &cell) override {
    DensityValues values;
    const CoordinateVector<> pos = cell.get_cell_midpoint();

    double local_density = _density;
    double local_temp = _temperature;
    double local_h0 = _neutral_fraction_H;
    CoordinateVector<> local_vel(0.0, 0.0, 0.0);

    if (_colliding_flow) {
      const double vx = (pos.x() < _shock_x0) ? (0.5 * _shock_velocity)
                                              : (-0.5 * _shock_velocity);
      local_vel = CoordinateVector<>(vx, 0.0, 0.0);
    } else {
      const double comp = (_gamma + 1.0) / (_gamma - 1.0);
      const double m_p =
          PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_PROTON_MASS);
      const double k_B =
          PhysicalConstants::get_physical_constant(PHYSICALCONSTANT_BOLTZMANN);
      const double mu_post = 0.61;
      if (pos.x() < _shock_x0) {
        local_density = _density * comp;
        local_temp = (3.0 / 16.0) * (mu_post * m_p / k_B) *
                     (_shock_velocity * _shock_velocity);
        local_h0 = 1.e-8;
        local_vel = CoordinateVector<>(-_shock_velocity / comp, 0.0, 0.0);
      } else {
        local_vel = CoordinateVector<>(-_shock_velocity, 0.0, 0.0);
      }
    }

    values.set_number_density(local_density);
    values.set_temperature(local_temp);
    values.set_ionic_fraction(ION_H_n, local_h0);
    values.set_velocity(local_vel);

    const double ion_frac = 1.0 - local_h0;
    (void)ion_frac;

#ifdef HAS_HELIUM
    values.set_ionic_fraction(ION_He_n, local_h0);
    values.set_ionic_fraction(ION_He_p1, ion_frac);
#endif
#ifdef HAS_CARBON
    values.set_ionic_fraction(ION_C_p1, 0.999);
    values.set_ionic_fraction(ION_C_p2, 0.001);
#endif
#ifdef HAS_NITROGEN
    values.set_ionic_fraction(ION_N_n, local_h0);
    values.set_ionic_fraction(ION_N_p1, ion_frac);
    values.set_ionic_fraction(ION_N_p2, 0.0);
#endif
#ifdef HAS_OXYGEN
    values.set_ionic_fraction(ION_O_n, local_h0);
    values.set_ionic_fraction(ION_O_p1, ion_frac);
    values.set_ionic_fraction(ION_O_p2, 0.0);
    values.set_ionic_fraction(ION_O_p3, 0.0);
#endif
#ifdef HAS_NEON
    values.set_ionic_fraction(ION_Ne_n, local_h0);
    values.set_ionic_fraction(ION_Ne_p1, ion_frac);
    values.set_ionic_fraction(ION_Ne_p2, 0.0);
    values.set_ionic_fraction(ION_Ne_p3, 0.0);
#endif
#ifdef HAS_SULPHUR
    values.set_ionic_fraction(ION_S_p1, 0.999);
    values.set_ionic_fraction(ION_S_p2, 0.001);
    values.set_ionic_fraction(ION_S_p3, 0.0);
#endif
    return values;
  }
};

#endif

