#! /usr/bin/env python3
#
# This file is distributed as part of the Wannier90 code and
# under the terms of the GNU General Public License. See the
# file `LICENSE' in the root directory of the Wannier90
# distribution, or http://www.gnu.org/copyleft/gpl.txt
#
# The webpage of the Wannier90 code is www.wannier.org
#
# The Wannier90 code is hosted on GitHub:
#
# https://github.com/wannier-developers/wannier90
#
# Python3 script to fit the parameters for the closest Wannier method
# using the projectabilities calculated by Amn matrices.
# This method can be used if the pseudo-atomic orbitals (PAOs)
# are used for the initial guesses.
# For the detail of the theoretical background,
# see npj Comput. Mater. 6, 66 (2020).
#
# Written by Rikuto Oiwa (RIKEN)
# Last update December 11th, 2024
#
import argparse
from math import prod
import lmfit
import numpy as np


def file_indices(data, limits, filename):
    """Validate one-based file indices and return zero-based array indices."""
    if len(data) != prod(limits) or any(limit <= 0 for limit in limits):
        raise ValueError(f"{filename}: record count does not match dimensions")
    indices = []
    for column, limit in enumerate(limits):
        values = data[:, column]
        if not np.all((values >= 1) & (values <= limit) & (values == np.floor(values))):
            raise ValueError(f"{filename}: invalid index in column {column + 1}")
        indices.append(values.astype(np.intp) - 1)
    return indices


def read_eig(seedname):
    """Read energies into an array indexed by k-point and band."""
    filename = f"{seedname}.eig"
    data = np.loadtxt(filename, ndmin=2)
    if data.shape[1] != 3 or not np.isfinite(data).all():
        raise ValueError(f"{filename}: expected three finite columns")
    num_bands, num_k = (int(v) for v in data[:, :2].max(axis=0))
    band, k = file_indices(data, (num_bands, num_k), filename)
    energies = np.full((num_k, num_bands), np.nan)
    energies[k, band] = data[:, 2]
    if np.isnan(energies).any():
        raise ValueError(f"{filename}: missing or duplicate band/k-point indices")
    return energies


def read_amn(seedname):
    """Read projections indexed by k-point, band and trial orbital."""
    filename = f"{seedname}.amn"
    with open(filename) as stream:
        stream.readline()
        num_bands, num_k, num_proj = map(int, stream.readline().split())
        data = np.loadtxt(stream, ndmin=2)
    if data.shape[1] != 5 or not np.isfinite(data).all():
        raise ValueError(f"{filename}: expected five finite columns")
    band, proj, k = file_indices(data, (num_bands, num_proj, num_k), filename)
    projections = np.full((num_k, num_bands, num_proj), np.nan, dtype=complex)
    projections[k, band, proj] = data[:, 3] + 1j * data[:, 4]
    if np.isnan(projections).any():
        raise ValueError(f"{filename}: missing or duplicate projection indices")
    return projections


# ==================================================
def fermi_dist_func(e, kbT):
    """Returns the Fermi-dirac distribution function"""
    if kbT == 0.0:
        return np.where(e < 0.0, 1.0, np.where(e > 0.0, 0.0, 0.5))

    return 0.5 * (1.0 - np.tanh(0.5 * e / kbT))


# ==================================================
def cwf_window_function(e, mu_min, mu_max, sigma_min, sigma_max):
    """Returns the window function according to the closest Wannier method"""
    delta = 1e-12
    return fermi_dist_func(mu_min - e, sigma_min) + fermi_dist_func(e - mu_max, sigma_max) - 1.0 + delta


# ==================================================
def fit_cwf_parameters(seedname, *, mu_min=None, mu_max=None, sigma_min=0.0, sigma_max=1.0,
                       fix_lower=False):
    """Fit a CW window to projectabilities and write suggested settings for review.

    The four window parameters are initial guesses in eV. Omitted window
    edges start at the minimum and maximum eigenvalues in seedname.eig.
    By default all four parameters vary. Set fix_lower=True to keep mu_min
    and sigma_min at their supplied or default values throughout the fit.
    """
    Ek = read_eig(seedname)
    Ak = read_amn(seedname)
    if Ek.shape != Ak.shape[:2]:
        raise ValueError("Band and k-point dimensions differ between .eig and .amn")
    # projectability of each Kohn-Sham state in k-space.
    Pk = np.sum(np.abs(Ak)**2, axis=2)

    num_k, num_bands, num_wann = Ak.shape

    ek = Ek.reshape(num_k * num_bands)
    pk = Pk.reshape(num_k * num_bands)

    # normalize
    # pk = pk / np.max(pk)

    model = lmfit.Model(cwf_window_function)
    params = lmfit.Parameters()

    params_init_dict = {
        "mu_min": np.min(ek) if mu_min is None else mu_min,
        "mu_max": np.max(ek) if mu_max is None else mu_max,
        "sigma_min": sigma_min,
        "sigma_max": sigma_max,
    }

    params_bound_dict = {
        "mu_min": (-np.inf, np.inf),
        "mu_max": (-np.inf, np.inf),
        "sigma_min": (0, 100),
        "sigma_max": (0, 100),
    }

    for name, initial in params_init_dict.items():
        lower, upper = params_bound_dict[name]
        if not np.isfinite(initial):
            raise ValueError(f"Initial {name} must be finite")
        if not lower <= initial <= upper:
            raise ValueError(f"Initial {name} must be between {lower:g} and {upper:g} eV")
        fixed = fix_lower and name in ("mu_min", "sigma_min")
        params.add(name, value=initial, min=lower, max=upper, vary=not fixed)

    result = model.fit(pk, params, e=ek)

    mu_min_fit = result.params["mu_min"].value
    mu_max_fit = result.params["mu_max"].value
    sigma_min_fit = result.params["sigma_min"].value
    sigma_max_fit = result.params["sigma_max"].value

    # Shift the upper window edge by three fitted smearing widths.
    mu_min_opt = mu_min_fit
    mu_max_opt = mu_max_fit - 3.0 * sigma_max_fit
    sigma_min_opt = sigma_min_fit
    sigma_max_opt = sigma_max_fit

    msg = "# Suggested parameters for manual review: \n"
    msg += f"cwf_mu_max       = {mu_max_opt} \n"
    msg += f"cwf_mu_min       = {mu_min_opt}  \n"
    msg += f"cwf_sigma_max    = {sigma_max_opt}  \n"
    msg += f"cwf_sigma_min    = {sigma_min_opt} \n"

    f = open('cwf_parameters.dat', 'w')
    f.write(msg)
    f.close()

    msg = "# energy [eV]           projectability        window func. (fit)    window func. (opt) \n"
    for ekn, pkn in zip(ek, pk):
        wkn_fit = cwf_window_function(ekn, mu_min_opt, mu_max_fit, sigma_min_opt, sigma_max_opt)
        wkn_opt = cwf_window_function(ekn, mu_min_opt, mu_max_opt, sigma_min_opt, sigma_max_opt)
        msg += " {0[0]:18.15f}    {0[1]:18.15f}    {0[2]:18.15f}    {0[3]:18.15f} \n".format([ekn, pkn, wkn_fit, wkn_opt])

    f = open('p_w_vs_e.dat', 'w')
    f.write(msg)
    f.close()

    msg = "Review the suggested parameters in cwf_parameters.dat before setting your .win inputs. \n"
    msg += "projectabilities and the fitting window function are written in p_w_vs_e.dat file. \n"

    print(msg)


# ==================================================
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=fit_cwf_parameters.__doc__)
    parser.add_argument("seedname", help="prefix of the .eig and .amn input files")
    parser.add_argument("--fix-lower", action="store_true",
                        help="hold mu_min and sigma_min fixed and fit only the upper edge")
    parser.add_argument("--mu-min", type=float, help="initial lower window edge in eV (default: minimum eigenvalue)")
    parser.add_argument("--mu-max", type=float, help="initial upper window edge in eV (default: maximum eigenvalue)")
    parser.add_argument("--sigma-min", type=float, default=0.0, help="initial lower smearing width in eV (default: 0)")
    parser.add_argument("--sigma-max", type=float, default=1.0, help="initial upper smearing width in eV (default: 1)")
    try:
        fit_cwf_parameters(**vars(parser.parse_args()))
    except ValueError as exc:
        parser.error(str(exc))
