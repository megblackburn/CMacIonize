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
# @file gamma_OIII.py
#
# @brief Script that fits curves to the velocity-averaged collision strength
# data from Lennon, D. J. & Burke, V. M. 1994, A&AS, 103, 273
# (http://adsabs.harvard.edu/abs/1994A%26AS..103..273L).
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

# main function: computes fits to the data of Lennon & Burke (1994) and plots
# the data and fits for visual comparison
# the fitted curve coefficients are printed to the stdout
if __name__ == "__main__":
    data = {}

    # data from Tayal (2006), tables 3 and 4
    logT = np.array([3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0])
    T = 10.0 ** logT
    # 2P1/2 to 2P3/2
    data["G0t1"] = np.array(
        [
            2.120,
            2.145,
            2.180,
            2.225,
            2.275,
            2.315,
            2.330,
            2.310,
            2.255,
            2.170,
            2.060,
        ]
    )
    # 2P1/2 to 4P1/2
    data["G0t2"] = np.array(
        [
            0.245,
            0.246,
            0.248,
            0.251,
            0.254,
            0.256,
            0.255,
            0.250,
            0.241,
            0.228,
            0.212,
        ]
    )
    # 2P1/2 to 4P3/2
    data["G0t3"] = np.array(
        [
            0.312,
            0.314,
            0.317,
            0.321,
            0.325,
            0.328,
            0.326,
            0.319,
            0.307,
            0.290,
            0.270,
        ]
    )
    # 2P1/2 to 4P5/2
    data["G0t4"] = np.array(
        [
            0.168,
            0.169,
            0.171,
            0.174,
            0.177,
            0.179,
            0.178,
            0.174,
            0.167,
            0.157,
            0.146,
        ]
    )
    # 2P3/2 to 4P1/2
    data["G1t2"] = np.array(
        [
            0.168,
            0.169,
            0.171,
            0.174,
            0.177,
            0.179,
            0.178,
            0.174,
            0.167,
            0.157,
            0.146,
        ]
    )
    # 2P3/2 to 4P3/2
    data["G1t3"] = np.array(
        [
            0.545,
            0.548,
            0.553,
            0.560,
            0.568,
            0.573,
            0.570,
            0.558,
            0.537,
            0.508,
            0.473,
        ]
    )
    # 2P3/2 to 4P5/2
    data["G1t4"] = np.array(
        [
            0.842,
            0.847,
            0.855,
            0.866,
            0.878,
            0.885,
            0.880,
            0.861,
            0.829,
            0.784,
            0.730,
        ]
    )
    # 4P1/2 to 4P3/2
    data["G2t3"] = np.array(
        [
            0.820,
            0.825,
            0.835,
            0.850,
            0.865,
            0.875,
            0.870,
            0.850,
            0.815,
            0.770,
            0.715,
        ]
    )
    # 4P1/2 to 4P5/2
    data["G2t4"] = np.array(
        [
            0.510,
            0.514,
            0.520,
            0.530,
            0.540,
            0.546,
            0.543,
            0.530,
            0.508,
            0.480,
            0.445,
        ]
    )
    # 4P3/2 to 4P5/2
    data["G3t4"] = np.array(
        [
            1.420,
            1.430,
            1.445,
            1.470,
            1.495,
            1.512,
            1.505,
            1.470,
            1.410,
            1.330,
            1.235,
        ]
    )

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
            p0=(0.0, 1.0, 1.0, 1.0, 0.1, 0.1, 0.0),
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
        code += get_code("OIV", transitions[key], *A)
        # add the values to the list strings
        append_data_values(data_values, *A)

        # plot the data and fit for visual comparison
        Trange = np.logspace(3.0, 5.0, 100)
        pl.plot(T, data[key], "k.")
        pl.plot(Trange, fitting_curve(Trange, *A), "r-")
        pl.savefig("tmp/OIV_{key}.png".format(key=key))
        pl.close()

        # save the plot values in separate files
        dfile = open("tmp/OIV_{key}_data.txt".format(key=key), "w")
        for i in range(len(T)):
            dfile.write("{T}\t{data}\n".format(T=T[i], data=data[key][i]))
        dfile.close()
        ffile = open("tmp/OIV_{key}_fit.txt".format(key=key), "w")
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