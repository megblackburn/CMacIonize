#! /usr/bin/python

################################################################################
# This file is part of CMacIonize
# Copyright (C) 2017 Bert Vandenbroucke (bert.vandenbroucke@gmail.com)
#
# CMacIonize is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# CMacIonize is distributed in the hope that it will be useful,
# but WITOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with CMacIonize. If not, see <http://www.gnu.org/licenses/>.
################################################################################

##
# @file gamma_NeIII.py
#
# @brief Script that fits curves to the velocity-averaged collision strength
# data from Butler, K. & Zeippen, C. J. 1994, A&AS, 108, 1
# (http://adsabs.harvard.edu/abs/1994A%26AS..108....1B).
#
# @author Bert Vandenbroucke (bv7@st-andrews.ac.uk)
##

## load modules
import numpy as np

# for curve_fit
import scipy.optimize as opt

# for plotting (using a backend that does not require a graphics environment)
import matplotlib

matplotlib.use("Agg")
import pylab as pl

# for the fitting curve
from fitting_curve import (
    fitting_curve,
    print_fit_variables,
    initialize_data_values,
    append_data_values,
    print_data_values,
    get_code,
    jacobian_fitting_curve,
    round_parameters,
)

# dictionary that links abbreviated transition names to the full names used in
# LineCoolingData
transitions = {
    "G0t1": "TRANSITION_0_to_1",
    "G0t2": "TRANSITION_0_to_2",
    "G0t3": "TRANSITION_0_to_3",
    "G0t4": "TRANSITION_0_to_4",
    "G1t2": "TRANSITION_1_to_2",
    "G1t3": "TRANSITION_1_to_3",
    "G1t4": "TRANSITION_1_to_4",
    "G2t3": "TRANSITION_2_to_3",
    "G2t4": "TRANSITION_2_to_4",
    "G3t4": "TRANSITION_3_to_4",
}

# main function: computes fits to the data and plots the data and fits for
# visual comparison
# the fitted curve coefficients are printed to the stdout
if __name__ == "__main__":
    data = {}

    # data from Lennon & Burke (1994), table 5
    logT = np.array([3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0])
    T = 10.0 ** logT
    # 3P0 to 3P1
    data["G0t1"] = np.array(
        [
            1.8300,
            1.8400,
            1.8200,
            1.7500,
            1.6080,
            1.4080,
            1.1920,
            1.0060,
            0.8752,
            0.7879,
            0.7157,
        ]
    )
    # 3P0 to 3P2
    data["G0t2"] = np.array(
        [
            3.2280,
            3.1950,
            2.9820,
            2.6430,
            2.2350,
            1.8100,
            1.4160,
            1.0960,
            0.8709,
            0.7205,
            0.6098,
        ]
    )
    # 3P1 to 3P2
    data["G1t2"] = np.array(
        [
            9.5510,
            9.4880,
            8.9840,
            8.1330,
            7.0380,
            5.8320,
            4.6750,
            3.7220,
            3.0490,
            2.5970,
            2.2540,
        ]
    )
    # 3P to 1D2
    GPtD = np.array(
        [
            1.7871,
            2.0001,
            2.1171,
            2.1442,
            2.1153,
            2.0863,
            2.1118,
            2.1761,
            2.2105,
            2.1748,
            2.0668,
        ]
    )
    # 3P to 1S0
    GPtS = np.array(
        [
            0.3155,
            0.2967,
            0.2765,
            0.2597,
            0.2491,
            0.2457,
            0.2486,
            0.2538,
            0.2564,
            0.2538,
            0.2452,
        ]
    )
    # 1D2 to 1S0
    data["G3t4"] = np.array(
        [
            0.5289,
            0.6767,
            0.7354,
            0.7009,
            0.6251,
            0.5774,
            0.6103,
            0.6878,
            0.7299,
            0.7148,
            0.6621,
        ]
    )
    
    # formula (1) in Lennon & Burke (1994)
    data["G0t3"] = GPtD / 9.0
    data["G0t4"] = GPtS / 9.0
    data["G1t3"] = GPtD / 3.0
    data["G1t4"] = GPtS / 3.0
    data["G2t3"] = 5.0 * GPtD / 9.0
    data["G2t4"] = 5.0 * GPtS / 9.0
    
    # initialize the strings for code and value output
    code = ""
    data_values = initialize_data_values()
    # do the curve fitting
    for key in sorted(data):
        imin = 2
        imax = len(T)
        # fit the curve
        A, _ = opt.curve_fit(
            fitting_curve,
            T[imin:imax],
            data[key][imin:imax],
            maxfev=1000000,
            p0=(0.0, 1.0, 10.0, 1.0, 0.01, 0.01, 0.0),
            jac=jacobian_fitting_curve,
        )
        A = round_parameters(*A)
        # compute the xi2 difference between the data values (in the fitting
        # interval) and the curve
        xi2 = sum((data[key][imin:imax] - fitting_curve(T[imin:imax], *A)) ** 2)
        # output some info
        print("Transition:", key)
        print_fit_variables(*A)
        print("convergence:", xi2)
        print("validity: [", T[imin], ",", T[imax - 1], "]")
        # write the fitting code for this transition
        code += get_code("NeV", transitions[key], *A)
        # add the values to the list strings
        append_data_values(data_values, *A)

        # plot the data and fit for visual comparison
        Trange = np.logspace(3.0, 5.0, 100)
        pl.plot(T, data[key], "k.")
        pl.plot(Trange, fitting_curve(Trange, *A), "r-")
        pl.savefig("tmp/NeV_{key}.png".format(key=key))
        pl.close()

        # save the plot values in separate files
        dfile = open("tmp/NeV_{key}_data.txt".format(key=key), "w")
        for i in range(len(T)):
            dfile.write("{T}\t{data}\n".format(T=T[i], data=data[key][i]))
        dfile.close()
        ffile = open("tmp/NeV_{key}_fit.txt".format(key=key), "w")
        for i in range(len(Trange)):
            ffile.write(
                "{T}\t{fit}\n".format(
                    T=Trange[i], fit=fitting_curve(Trange[i], *A)
                )
            )
        ffile.close()

    # output the code to put into the LineCoolingData constructor
    print("code:")
    print(code)
    # output the values to put in atom4.dat in Kenny's code (to update the
    # reference values for the unit tests)
    print_data_values(data_values)
