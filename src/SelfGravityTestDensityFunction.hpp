#ifndef SELFGRAVITYTESTDENSITYFUNCTION_HPP
#define SELFGRAVITYTESTDENSITYFUNCTION_HPP

#include "DensityFunction.hpp"
#include "Log.hpp"
#include "ParameterFile.hpp"

#include <cmath>
#include <string>

/**
 * @brief Self-gravity benchmark initial conditions supporting:
 *  - mode = "jeans": 1D/3D sinusoidal Jeans instability perturbation
 *  - mode = "bonnor_ebert": truncated isothermal core in ambient medium
 */
class SelfGravityTestDensityFunction : public DensityFunction {
private:
  std::string _mode;
  double _density;
  double _temperature;
  double _neutral_fraction_H;

  // Jeans parameters
  double _jeans_amplitude;
  double _jeans_wavelength;

  // Bonnor-Ebert parameters
  double _core_radius;
  double _cloud_radius;
  double _density_contrast;

public:
  SelfGravityTestDensityFunction(ParameterFile &params, Log *log = nullptr)
      : _mode(params.get_value< std::string >("DensityFunction:mode", "jeans")),
        _density(params.get_physical_value< QUANTITY_NUMBER_DENSITY >(
            "DensityFunction:density", "100. cm^-3")),
        _temperature(params.get_physical_value< QUANTITY_TEMPERATURE >(
            "DensityFunction:temperature", "100. K")),
        _neutral_fraction_H(
            params.get_value< double >("DensityFunction:neutral fraction H", 0.999)),
        _jeans_amplitude(
            params.get_value< double >("DensityFunction:jeans_amplitude", 0.05)),
        _jeans_wavelength(params.get_physical_value< QUANTITY_LENGTH >(
            "DensityFunction:jeans_wavelength", "2. pc")),
        _core_radius(params.get_physical_value< QUANTITY_LENGTH >(
            "DensityFunction:core_radius", "0.25 pc")),
        _cloud_radius(params.get_physical_value< QUANTITY_LENGTH >(
            "DensityFunction:cloud_radius", "1.0 pc")),
        _density_contrast(
            params.get_value< double >("DensityFunction:density_contrast", 14.0)) {

    if (log) {
      log->write_status(
          "Created SelfGravityTestDensityFunction (mode = ", _mode,
          "): n0 = ", _density, " m^-3, T0 = ", _temperature, " K");
    }
  }

  virtual DensityValues operator()(const Cell &cell) override {
    DensityValues values;
    const CoordinateVector<> pos = cell.get_cell_midpoint();

    double local_density = _density;
    double local_temp = _temperature;

    if (_mode == "jeans") {
      if (_jeans_wavelength > 0.0) {
        const double k_j = (2.0 * M_PI) / _jeans_wavelength;
        local_density =
            _density * (1.0 + _jeans_amplitude * std::cos(k_j * pos.x()));
      }
    } else if (_mode == "bonnor_ebert") {
      const double r = std::sqrt(pos.x() * pos.x() + pos.y() * pos.y() +
                                 pos.z() * pos.z());
      if (r <= _cloud_radius) {
        const double x = r / _core_radius;
        local_density = _density / std::pow(1.0 + x * x, 1.5);
      } else {
        // Pressure-matched warm ambient medium outside cloud boundary
        const double x_edge = _cloud_radius / _core_radius;
        const double n_edge = _density / std::pow(1.0 + x_edge * x_edge, 1.5);
        local_density = n_edge / _density_contrast;
        local_temp = _temperature * _density_contrast;
      }
    }

    values.set_number_density(local_density);
    values.set_temperature(local_temp);
    values.set_ionic_fraction(ION_H_n, _neutral_fraction_H);
    values.set_velocity(CoordinateVector<>(0.0, 0.0, 0.0));

#ifdef HAS_HELIUM
    values.set_ionic_fraction(ION_He_n, _neutral_fraction_H);
    values.set_ionic_fraction(ION_He_p1, 1.0 - _neutral_fraction_H);
#endif
#ifdef HAS_CARBON
    values.set_ionic_fraction(ION_C_p1, 0.999);
    values.set_ionic_fraction(ION_C_p2, 0.001);
#endif
#ifdef HAS_NITROGEN
    values.set_ionic_fraction(ION_N_n, 0.999);
    values.set_ionic_fraction(ION_N_p1, 0.001);
    values.set_ionic_fraction(ION_N_p2, 0.0);
#endif
#ifdef HAS_OXYGEN
    values.set_ionic_fraction(ION_O_n, 0.999);
    values.set_ionic_fraction(ION_O_p1, 0.001);
    values.set_ionic_fraction(ION_O_p2, 0.0);
    values.set_ionic_fraction(ION_O_p3, 0.0);
#endif
#ifdef HAS_NEON
    values.set_ionic_fraction(ION_Ne_n, 0.999);
    values.set_ionic_fraction(ION_Ne_p1, 0.001);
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

