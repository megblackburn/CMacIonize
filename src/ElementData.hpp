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
 * @file ElementData.hpp
 *
 * @brief Atomic data for the elements tracked in the code.
 *
 * @author Bert Vandenbroucke (bert.vandenbroucke@ugent.be)
 */
#ifndef ELEMENTDATA_HPP
#define ELEMENTDATA_HPP

#include "ElementNames.hpp"

/**
 * @brief Get the ionization energy of the given ion.
 *
 * The returned value is the energy required to ionize the corresponding ion.
 *
 * @param ion IonName for a valid ion.
 * @return Ionization energy for that ion (in Hz).
 */
static inline double get_ionization_energy(const int_fast32_t ion) {

  switch (ion) {

  case ION_H_n:
    return 3.28810279e+15; // 13.5984 eV

#ifdef HAS_HELIUM
  case ION_He_n:
    return 5.94523574e+15; // 24.5874 eV
  case ION_He_p1:
    return 1.31583088e+16; // 54.4178 eV
#endif

#ifdef HAS_CARBON
  case ION_C_p1:
    return 5.89588678e+15; // 24.3833 eV
  case ION_C_p2:
    return 1.15792700e+16; // 47.8878 eV
  case ION_C_p3:
    return 1.55943038e+16; // 64.4939 eV
#endif

#ifdef HAS_NITROGEN
  case ION_N_n:
    return 3.51435505e+15; // 14.5341 eV
  case ION_N_p1:
    return 7.15759434e+15; // 29.6013 eV
  case ION_N_p2:
    return 1.14732262e+16; // 47.4492 eV
  case ION_N_p3:
    return 1.87323916e+16; // 77.4735 eV
  case ION_N_p4:
    return 2.36694127e+16; // 97.8902 eV
#endif

#ifdef HAS_OXYGEN
  case ION_O_n:
    return 3.29284691e+15; // 13.6181 eV
  case ION_O_p1:
    return 8.49136314e+15; // 35.1173 eV
  case ION_O_p2:
    return 1.32833672e+16; // 54.9355 eV
  case ION_O_p3:
    return 1.87181980e+16; // 77.4135 eV
  case ION_O_p4:
    return 2.75398916e+16; // 113.8990 eV
  case ION_O_p5:
    return 3.33963315e+16; // 138.1197 eV
#endif

#ifdef HAS_NEON
  case ION_Ne_n:
    return 5.21432028e+15; // 21.5645 eV
  case ION_Ne_p1:
    return 9.90492110e+15; // 40.9628 eV
  case ION_Ne_p2:
    return 1.53433417e+16; // 63.45 eV
  case ION_Ne_p3:
    return 2.34810516e+16; // 97.11 eV
  case ION_Ne_p4:
    return 3.05184514e+16; // 126.21 eV
  case ION_Ne_p5:
    return 3.81848861e+16; // 157.93 eV
  case ION_Ne_p6:
    return 5.01249170e+16; // 207.2759 eV
  case ION_Ne_p7:
    return 5.78116750e+16; // 239.0989 eV
#endif

#ifdef HAS_SULPHUR
  case ION_S_p1:
    return 5.64310422e+15; // 23.3379 eV
  case ION_S_p2:
    return 8.41222200e+15; // 34.79 eV
  case ION_S_p3:
    return 1.14182796e+16; // 47.222 eV
  case ION_S_p4:
    return 1.75684665e+16; // 72.66 eV
  case ION_S_p5:
    return 2.13004279e+16; // 88.09 eV
#endif

#ifdef HAS_ARGON
  case ION_Ar_n:
    return 3.81067612e+15;
  case ION_Ar_p1:
    return 6.68085421e+15;
  case ION_Ar_p2:
    return 9.85093200e+15;
  case ION_Ar_p3:
    return 1.44620580e+16;
#endif

  default:
    cmac_error("Unknown ion: %" PRIiFAST32 "!", ion);
    return 0.;
  }
}


#endif // ELEMENTDATA_HPP
