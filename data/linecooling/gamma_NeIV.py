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

    # data from Ramsbottom, Bell & Keenan (1998), table 2
    logT = np.array([3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0])
    T = 10.0 ** logT
    # 4S3/2 to 2D5/2
    data["G0t1"] = np.array(
        [
            0.855,
            0.858,
            0.863,
            0.870,
            0.879,
            0.888,
            0.895,
            0.898,
            0.895,
            0.886,
            0.872,
        ]
    )
    # 4S3/2 to 2D3/2
    data["G0t2"] = np.array(
        [
            0.570,
            0.572,
            0.575,
            0.580,
            0.586,
            0.592,
            0.597,
            0.599,
            0.597,
            0.591,
            0.581,
        ]
    )
    # 4S3/2 to 2P3/2
    data["G0t3"] = np.array(
        [
            0.285,
            0.286,
            0.288,
            0.291,
            0.295,
            0.299,
            0.302,
            0.304,
            0.303,
            0.299,
            0.293,
        ]
    )
    # 4S3/2 to 2P1/2
    data["G0t4"] = np.array(
        [
            0.143,
            0.143,
            0.144,
            0.146,
            0.148,
            0.150,
            0.151,
            0.152,
            0.151,
            0.149,
            0.146,
        ]
    )
    # 2D5/2 to 2D3/2
    data["G1t2"] = np.array(
        [
            1.240,
            1.245,
            1.252,
            1.262,
            1.275,
            1.288,
            1.298,
            1.302,
            1.298,
            1.285,
            1.265,
        ]
    )
    # 2D5/2 to 2P3/2
    data["G1t3"] = np.array(
        [
            0.745,
            0.748,
            0.752,
            0.758,
            0.766,
            0.774,
            0.780,
            0.782,
            0.780,
            0.772,
            0.760,
        ]
    )
    # 2D5/2 to 2P1/2
    data["G1t4"] = np.array(
        [
            0.330,
            0.331,
            0.333,
            0.336,
            0.339,
            0.343,
            0.345,
            0.346,
            0.345,
            0.342,
            0.336,
        ]
    )
    # 2D3/2 to 2P3/2
    data["G2t3"] = np.array(
        [
            0.455,
            0.457,
            0.460,
            0.464,
            0.469,
            0.474,
            0.478,
            0.479,
            0.478,
            0.473,
            0.465,
        ]
    )
    # 2D3/2 to 2P1/2
    data["G2t4"] = np.array(
        [
            0.265,
            0.266,
            0.268,
            0.270,
            0.273,
            0.276,
            0.278,
            0.279,
            0.278,
            0.275,
            0.271,
        ]
    )
    # 2P3/2 to 2P1/2
    data["G3t4"] = np.array(
        [
            0.520,
            0.522,
            0.525,
            0.530,
            0.536,
            0.542,
            0.546,
            0.548,
            0.546,
            0.540,
            0.532,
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
        code += get_code("NeIV", transitions[key], *A)
        # add the values to the list strings
        append_data_values(data_values, *A)

        # plot the data and fit for visual comparison
        Trange = np.logspace(3.0, 5.0, 100)
        pl.plot(T, data[key], "k.")
        pl.plot(Trange, fitting_curve(Trange, *A), "r-")
        pl.savefig("tmp/NeIV_{key}.png".format(key=key))
        pl.close()

        # save the plot values in separate files
        dfile = open("tmp/NeIV_{key}_data.txt".format(key=key), "w")
        for i in range(len(T)):
            dfile.write("{T}\t{data}\n".format(T=T[i], data=data[key][i]))
        dfile.close()
        ffile = open("tmp/NeIV_{key}_fit.txt".format(key=key), "w")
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