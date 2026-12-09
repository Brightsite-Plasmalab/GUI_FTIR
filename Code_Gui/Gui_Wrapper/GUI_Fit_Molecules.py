"""
Fit FTIR transmission spectra with RADIS by rescaling the mole fractions of precomputed spectra.

Usage:
    python GUI_Fit_Molecules_clean.py <input.json>

For every entry in "fit_list" of the JSON file, the measurement is read, optionally baseline-corrected,
and fitted with the mole fractions ("c_<molecule>") and the wavenumber axis correction w' = k0 + k1*w.
Temperature, pressure and path length must be fixed: one spectrum per molecule is calculated once, and
during the fit only its mole fraction is rescaled (collisional broadening is not recalculated).

Methods ("method" in the JSON file):
    "old"  : rescales RADIS Spectrum objects every evaluation (rescale_mole_fraction, MergeSlabs,
             apply_slit, resample). The slit size may be fitted. ~0.5 s per evaluation.
    "fast" : same physics, but precomputed and evaluated with plain numpy (FastRescaleModel).
             The slit size must be fixed. ~30 ms per evaluation.

Fit options (both methods):
    "objective" : "r4" (default) minimises sum(r^4), which weights large residuals (strong lines) more;
                  "r2" minimises sum(r^2), the standard least-squares objective.
                  r is the absorbance residual log10(T_meas) - log10(T_model).
    "optimizer" : any lmfit method; default "least_squares" (trust-region reflective).
                  "leastsq" (Levenberg-Marquardt) got stuck in a local minimum of k0 in tests.
    "max_nfev"  : optional maximum number of function evaluations.

Baseline option:
    "baseorder" : optional integer n >= 0. Fits a baseline together with the spectrum, in absorbance:
                      A_model_total(w) = A_model(w) + sum_{j=0..n} base_j * P_j(u),
                  with P_j the Legendre polynomials and u = 2*(w - wmin)/(wmax - wmin) - 1 (u in [-1, 1]
                  over the fit range; held constant at the edge value outside it). The coefficients
                  base_j are fit parameters (start 0; can be fixed with fixpars). Leave it out, or set
                  it to -1, for no fitted baseline. Works with both methods and objectives, but use it
                  with objective "r2": with "r4" the baseline is pulled by the few largest residuals
                  (unmodelled lines, line-shape misfit) and the overall fit gets much worse.
                  The measurement itself is never modified; the baseline is part of the model.
                  Order >= 1 covers the offset and slope that the former "corrbase" option removed.
"""

import csv                as csv
import json               as json
import numpy              as np
import os                 as os
import re                 as re
import sys                as sys
import matplotlib.pyplot  as plt
import matplotlib.colors  as colors
import matplotlib.cm      as cm
import radis              as radis
from brukeropusreader import read_file

from lmfit import minimize, Parameters, fit_report
from scipy.optimize import curve_fit

import io                 as io #output management (suppress radis output)
import contextlib         as contextlib
import warnings           as warnings

from ttictoc import tic,toc #Timing and beautification of output.
from pprint import pprint

import spectrochempy as spectrochempy


def tr_to_ab(transmission):
    """
    Function which transforms a transmission spectra to an absorption spectra.

    :param transmission: The transmission spectra that needs to be transformed
    :return: The new absorption spectra
    """
    tr = np.array(transmission)
    return np.log10(1 / tr)

def read_FTIR_measurement(fnam):
    """
    This function reads several different filetypes and returns the wavelength (cm-1) and transmission.
    """
    fext = fnam.rsplit('.',1)[1]
    if fext == "tsv":
        fdat = np.genfromtxt(fnam, skip_header=1)
        fdat[:,1] = np.power(10.0, -fdat[:,1])
    elif fext == "0":
        fdat = read_file(fnam)
    elif fext == "spa":
        frea = spectrochempy.read_spa(fnam)
        fdat = np.dstack((frea.coordset.x.data, frea.data[0]))[0]

        if frea.units == spectrochempy.ur.percent:
            fdat[:,1] *= 0.01            
        else:    
            fdat[:,1] = np.power(10.0, -fdat[:,1])
        
        # fdat[:,1] = np.power(10.0, -fdat[:,1])
    else:
        print("File extension " + fext + " not implemented, exiting")
        sys.exit()
    return fdat

def calc_molecule_spectra(meta, fmol, molf):
    """
    Calculate one spectrum per molecule at the initial mole fraction, at the (fixed) temperature,
    pressure and path length of the fit. Mole fractions of 0 are set to 1 ppb to avoid RADIS crashing.

    Without 'calcres', RADIS chooses the step ('auto') per molecule, which can differ between molecules.
    All spectra must share one grid, so the smallest automatic step is used for every molecule
    (molecules calculated with a larger step are recalculated).
    """
    def calc(i, mol, wstep):
        return radis.calc_spectrum(float(meta["wmin"]), float(meta["wmax"]),
                                   molecule=mol, isotope='all' if mol != 'NO2' else 1, mole_fraction=np.amax([float(molf[i]), 1.0E-9]),
                                   pressure=float(meta["pressure"]), Tgas=float(meta["temperature"]), path_length=float(meta["pathlength"]),
                                   wstep=wstep, databank="hitran", medium="air", diluent='air')

    specdict = {}
    if 'calcres' in meta.keys():
        for i, mol in enumerate(fmol):
            specdict[mol] = calc(i, mol, float(meta["calcres"]))
        return specdict

    for i, mol in enumerate(fmol):
        specdict[mol] = calc(i, mol, 'auto')
    steps = {mol: float(specdict[mol].conditions["wstep"]) for mol in fmol}
    wstep = min(steps.values())
    print("calcres 'auto': steps per molecule " + ", ".join("{0} {1:g}".format(m, s) for m, s in steps.items())
          + " cm-1; using {0:g} cm-1 for all".format(wstep))
    for i, mol in enumerate(fmol):
        if not np.isclose(steps[mol], wstep):
            specdict[mol] = calc(i, mol, wstep)
    return specdict

def residuals(t_meas, t_new, objective):
    """
    lmfit always minimises the sum of squares of the returned array (for every method), so:
      objective='r4': returns r**2  -> minimises sum(r**4); weights large residuals (strong lines) more.
      objective='r2': returns r     -> minimises sum(r**2); the standard least-squares objective.
    with r the absorbance residual log10(t_meas) - log10(t_new).
    """
    r = np.log10(t_meas) - np.log10(t_new)
    return r ** 2 if objective == 'r4' else r

def baseline_absorbance(pars: Parameters, w, baseline):
    """
    Fitted baseline in absorbance, b(w) = sum_j base_j * P_j(u), P_j Legendre polynomials,
    u = 2*(w - wmin)/(wmax - wmin) - 1, clipped to [-1, 1] (constant outside the fit range).

    :param baseline: None (no fitted baseline) or a tuple (wmin, wmax, order)
    """
    if baseline is None:
        return np.zeros_like(w, dtype=np.float64)
    wmin, wmax, order = baseline
    u = np.clip(2.0*(np.asarray(w, dtype=np.float64) - wmin)/(wmax - wmin) - 1.0, -1.0, 1.0)
    coef = [pars['base_' + str(j)].value for j in range(order + 1)]
    return np.polynomial.legendre.legval(u, coef)

def spectra_molecules_old(pars: Parameters, w_meas, t_meas, specdict, test=False, objective='r4', baseline=None):
    """
    Model for method 'old': rescale the mole fraction of each precomputed RADIS spectrum, merge them,
    apply the slit, correct the wavenumber axis (k0, k1) and resample onto the measurement.

    :param pars: lmfit Parameters with k0, k1, slitsize, pathlength and c_<molecule>
    :param w_meas, t_meas: wavenumbers and transmittance of the measurement
    :param specdict: dictionary of precomputed RADIS spectra per molecule
    :param test: if True, return the model transmittance instead of the residuals
    :param objective: 'r4' or 'r2', see residuals()
    :param baseline: None or (wmin, wmax, order), see baseline_absorbance()
    """
    # pprint(pars)
    tic()
    spectra = []
    for mol in specdict.keys():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            spectra.append(specdict[mol].rescale_mole_fraction(pars['c_' + mol].value))

    with contextlib.redirect_stdout(io.StringIO()) as f:
        spec_new = radis.MergeSlabs(*spectra, out="transparent")

    spec_new.apply_slit(pars["slitsize"].value, unit="cm-1", norm_by="area", inplace=True, shape="gaussian")    # Apply experimental slit (broadening coefficient term) to spectra object
    w_temp, t_temp = spec_new.get("transmittance")     # Get necessary list with wavenumbers and transmission
    spec_new = radis.Spectrum({"wavenumber": pars["k0"].value + pars["k1"].value*w_temp, "transmittance": t_temp}, wunit='cm-1',
                              units={"transmittance": ""}, conditions={"path_length": pars["pathlength"].value})     # Re-create spectrum object

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        spec_new.resample(w_meas, inplace=True, energy_threshold=2.0)     # Resample spectrum object onto experimental spectrum, to be able to compare them

    w_new, t_new = spec_new.get("transmittance")     # Get necessary list with wavenumbers and transmission
    t_new[np.isnan(t_new)] = 1.0     # if any non-numbers exist within the spectra, change these into a no-molecule zone (transmission = 1)
    t_new[t_new==0] = 1E-12
    t_new = t_new * np.power(10.0, -baseline_absorbance(pars, w_meas, baseline))

    print("Function call: {0:07.3f} ms".format(toc()*1.0E+3))
    if test:
        return t_new
    return residuals(t_meas, t_new, objective)

def single_molecule_old(pars: Parameters, specdict, mol):
    """Wavenumber axis and slit-convolved transmittance of one molecule (for plotting), method 'old'."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        spec = specdict[mol].rescale_mole_fraction(pars['c_' + mol].value)
    spec.apply_slit(pars["slitsize"].value, unit="cm-1", norm_by="area", inplace=True, shape="gaussian")
    w_temp, t_temp = spec.get("transmittance")
    return pars["k0"].value + pars["k1"].value*w_temp, t_temp


class FastRescaleModel:
    """
    Fast replacement for spectra_molecules_old() when temperature, pressure, path length and
    slit size are fixed, and only the mole fractions and the wavenumber axis (k0, k1) are fitted.

    Rescaling a mole fraction in RADIS (Spectrum.rescale_mole_fraction) multiplies the absorption
    coefficient linearly (collisional broadening is not recalculated), and MergeSlabs(out="transparent")
    adds the absorption coefficients of the molecules. So the model transmittance is

        T(w) = exp( -sum_m x_m * tau_m(w) ),    tau_m = optical depth per unit mole fraction,

    convolved with the (fixed) Gaussian slit and interpolated onto the measurement axis.
    Everything that doesn't change between iterations is precomputed once, and each evaluation is
    plain numpy: a weighted sum, an exp, one FFT convolution and one linear interpolation.
    """

    def __init__(self, specdict, pathlength, slitsize):
        from scipy.fft import next_fast_len
        from scipy.interpolate import splev, splrep
        from radis.tools.slit import get_slit_function

        self.mols = list(specdict.keys())
        taus = []
        for mol in self.mols:
            w, k = specdict[mol].get("abscoeff", wunit="cm-1")  # cm-1
            x0 = specdict[mol].conditions["mole_fraction"]
            taus.append(k * pathlength / x0)  # optical depth per unit mole fraction
        self.w = np.asarray(w, dtype=np.float64)
        self.tau = np.ascontiguousarray(taus, dtype=np.float64)  # shape (n_mol, n_w)
        self.wstep = self.w[1] - self.w[0]
        N = self.w.size

        # Same slit as Spectrum.apply_slit(slitsize, unit="cm-1", norm_by="area", shape="gaussian"):
        w_slit, I_slit = get_slit_function(slitsize, unit="cm-1", norm_by="area", shape="gaussian",
                                           center_wavespace=self.w[N // 2], return_unit="cm-1",
                                           wstep=self.wstep, verbose=False)
        if not np.allclose(np.diff(w_slit), self.wstep):  # as in radis.tools.slit.convolve_with_slit
            w_interp = np.arange(w_slit[0], w_slit[-1] + self.wstep, self.wstep)
            I_slit = splev(w_interp, splrep(w_slit, I_slit, k=1))
        kernel = np.asarray(I_slit, dtype=np.float64) * self.wstep
        K = kernel.size

        # Precompute the FFT of the kernel for a 'same'-mode linear convolution
        self.nfft = next_fast_len(N + K - 1, real=True)
        self.kernel_ft = np.fft.rfft(kernel, self.nfft)
        self.start = (K - 1) // 2
        # RADIS discards the edges where the slit overhangs the computed range ('valid' mode)
        la = min(N, K)
        a, b = (la - 1) // 2, la // 2
        self.valid = slice(a, N - b)
        self.w_valid = self.w[self.valid]

    def transmittance(self, x):
        """Slit-convolved transmittance on the calculation grid (valid part only)."""
        tau = np.asarray(x, dtype=np.float64) @ self.tau
        T = np.exp(-tau)
        T_ft = np.fft.rfft(T, self.nfft)
        T_conv = np.fft.irfft(T_ft * self.kernel_ft, self.nfft)[self.start:self.start + T.size]
        return T_conv[self.valid]

    def evaluate(self, pars, w_meas, x=None):
        """Model transmittance interpolated onto the measurement axis."""
        if x is None:
            x = [pars["c_" + mol].value for mol in self.mols]
        T = self.transmittance(x)
        w_model = pars["k0"].value + pars["k1"].value * self.w_valid
        if w_model[0] > w_model[-1]:  # np.interp needs an increasing x-axis
            w_model, T = w_model[::-1], T[::-1]
        t_new = np.interp(w_meas, w_model, T, left=1.0, right=1.0)  # outside the range: no absorption
        t_new[t_new <= 0] = 1e-12
        return t_new

    def single_molecule(self, pars, mol):
        """Wavenumber axis and slit-convolved transmittance of one molecule (for plotting)."""
        x = [pars["c_" + m].value if m == mol else 0.0 for m in self.mols]
        return pars["k0"].value + pars["k1"].value * self.w_valid, self.transmittance(x)


def spectra_molecules_fast(pars: Parameters, w_meas, t_meas, model, test=False, objective='r4', baseline=None):
    """Model for method 'fast' (see FastRescaleModel); returns residuals, or the model transmittance if test=True."""
    t_new = model.evaluate(pars, w_meas) * np.power(10.0, -baseline_absorbance(pars, w_meas, baseline))
    if test:
        return t_new
    return residuals(t_meas, t_new, objective)

def running_mean(x, N):
    cumsum = np.cumsum(np.insert(x, 0, 0))
    return (cumsum[N:] - cumsum[:-N]) / float(N)

def make_plot_cols(numseries):
    if numseries <= 3:
        return ['blue', 'red', 'black']
    if numseries == 4:
        return ['blue', 'red', 'orange', 'black']
    if numseries == 5:
        return ['blue', 'deepskyblue', 'red', 'orange', 'black']
    if numseries == 6:
        return ['blue', 'deepskyblue', 'red', 'orange', 'gray', 'black']
    if numseries == 7:
        return ['blueviolet', 'blue', 'deepskyblue', 'red', 'orange', 'gray', 'black']
    #Thanks to the internet: http://stackoverflow.com/questions/8931268/using-colormaps-to-set-color-of-line-in-matplotlib
    jet = plt.get_cmap('jet')
    cNorm  = colors.Normalize(vmin=0, vmax=numseries-1)
    scalarMap = cm.ScalarMappable(norm=cNorm, cmap=jet)
    return [scalarMap.to_rgba(i) for i in range(0, numseries)]

def main():
    """
    This script reads the metadata from the json file it is given as argument, fits the spectra, and then saves a name_fit.json output for each spectrum.
    """

    plt.style.use(os.path.join(os.path.dirname( __file__ ), 'matplotlibrc_Niek.txt'))
    radis.config['MISSING_BROAD_COEF'] = 'air' #Replace missing broadening coefficients by air.

    with open(sys.argv[1]) as json_data:
        metadata = json.load(json_data)

    savelabs = []
    for meta in metadata["fit_list"]:
        savelabs += [key for key in meta.keys()]
        fmol = meta["molecules"].replace(' ', '').split(',')
        savelabs += ['c_' + mol for mol in fmol]
        savelabs += ['base_' + str(j) for j in range(int(meta.get('baseorder', -1)) + 1)]
        savelabs += ['calcres_used']
    savelabs = sorted(list(set(savelabs)))
    savedata = []
    savedata.append(savelabs)

    for meta in metadata["fit_list"]:

        pprint(meta)

        if 'plotname' in meta.keys():
            pnam = '_' + meta["plotname"]
        else:
            pnam = ''

        if 'reuse' in meta.keys() and meta['reuse'].lower() in ['yes', 'true', '1']: #Try to load old fit if reuse is requested, otherwise fits are simply done new.
            try:
                with open(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.json', 'r') as fp:
                    tempdict = json.load(fp)

                templist = []
                for key in savelabs:
                    if key in tempdict.keys():
                        templist.append(tempdict[key])
                    else:
                        templist.append(0.0)
                savedata.append(templist)

                print(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.json used to load existing fit')

                continue #If the json file exists, it just copies the values, skips all the rest of the data processing, and continues to fit the next spectrum.
            except:
                print(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.json not found or failed to load, continuing to fit')

        method = meta.get('method', 'old').lower()
        if method not in ['old', 'fast']:
            print("method should be 'old' or 'fast', got " + method + ", exiting")
            sys.exit()
        objective = meta.get('objective', 'r4').lower() #'r4': sum of r^4, 'r2': sum of r^2
        if objective not in ['r2', 'r4']:
            print("objective should be 'r2' or 'r4', got " + objective + ", exiting")
            sys.exit()
        optimizer = meta.get('optimizer', 'least_squares') #Trust-region least squares: reached the lowest objective in tests
        max_nfev = int(meta['max_nfev']) if 'max_nfev' in meta.keys() else None
        baseorder = int(meta.get('baseorder', -1)) #Order of the fitted Legendre baseline (absorbance); -1: none
        basedef = (float(meta["wmin"]), float(meta["wmax"]), baseorder) if baseorder >= 0 else None

        measdata = read_FTIR_measurement(meta["filename"])
        fitrange = (measdata[:,0] > float(meta["wmin"]))*(measdata[:,0] < float(meta["wmax"]))

        if 'corrbase' in meta.keys():
            print("Note: 'corrbase' is no longer supported and is ignored; use 'baseorder' (>= 1) to fit the baseline.")

        if 'tranlimit' in meta.keys():
            fitrange *= (measdata[:,1] > float(meta['tranlimit']))

        if 'plotpars'in meta.keys():
            ppar = meta["plotpars"].replace(' ', '').split(',')
        else:
            ppar = []

        fmol = meta["molecules"].replace(' ', '').split(',')
        molf = str(meta["molfinit"]).replace(' ', '').split(',')

        if 'fixpars'in meta.keys():
            fixp = meta["fixpars"].replace(' ', '').split(',')
        else:
            fixp = []

        fpar = Parameters()
        fpar.add('k0', value=float(meta["k0"]), min=-5, max=5, vary=not "k0" in fixp)
        fpar.add('k1', value=float(meta["k1"]), vary=not "k1"in fixp)
        fpar.add('slitsize', value=float(meta["slitsize"]), vary=not "slitsize"in fixp, min=1.0E-2)
        fpar.add('temperature', value=float(meta["temperature"]), vary=not "temperature"in fixp)
        fpar.add('pressure', value=float(meta["pressure"]), vary=not "pressure"in fixp)
        fpar.add('pathlength', value=float(meta["pathlength"]), vary=not "pathlength" in fixp)
        if 'calcres' in meta.keys():
            fpar.add('calcres', value=float(meta["calcres"]), vary=not "calcres" in fixp)
        for i, mol in enumerate(fmol):
            fpar.add('c_' + mol, value=np.amax([float(molf[i]), 1.0E-9]), min=1.0E-9, max=2, vary=not 'c_' + mol in fixp)
        for j in range(baseorder + 1): #Legendre baseline coefficients (absorbance), see baseline_absorbance()
            fpar.add('base_' + str(j), value=0.0, vary=not 'base_' + str(j) in fixp)

        #Rescaling mole fractions is only valid if the spectra themselves don't change: these must be fixed.
        mustfix = ['temperature', 'pressure', 'pathlength', 'calcres'] + (['slitsize'] if method == 'fast' else [])
        for nam in mustfix:
            if nam in fpar.keys() and fpar[nam].vary:
                print("method '" + method + "' requires " + nam + " to be fixed (add it to fixpars), exiting")
                sys.exit()

        tic()
        specdict = calc_molecule_spectra(meta, fmol, molf)
        if method == 'fast':
            fastmodel = FastRescaleModel(specdict, fpar["pathlength"].value, fpar["slitsize"].value)
            fcn, model = spectra_molecules_fast, fastmodel
        else:
            fcn, model = spectra_molecules_old, specdict
        print("Spectra calculation and model setup: {0:07.3f}s".format(toc()))

        tic()
        out = minimize(fcn, fpar, args=(measdata[fitrange,0], measdata[fitrange,1], model), kws={'objective': objective, 'baseline': basedef}, method=optimizer, max_nfev=max_nfev)
        ffit = fcn(out.params, measdata[:,0], measdata[:,1], model, test=True, baseline=basedef)
        print("Total fitting time: {0:07.3f}s".format(toc()))
        print(fit_report(out))
        if objective == 'r4':
            print("Note: with objective 'r4' the uncertainties above are not standard statistical errors (lmfit treats r^2 as the residuals).")

        if 'fit' in ppar:
            fig, ax = plt.subplots(2, sharex=True, height_ratios=np.array([3.0, 1.0]))
            ax[0].set_title(os.path.split(meta["filename"])[1], fontsize=12)

            ax[0].set(xlabel='', ylabel='Transmittance')
            ax[1].set(xlabel='Wavenumber (cm$^{-1}$)', ylabel='Meas - fit (%)')
            ax[0].plot(measdata[:,0], measdata[:,1], linestyle='-', marker='none', color='gray')
            ax[0].plot(measdata[fitrange,0], measdata[fitrange,1], linestyle='-', marker='none', color='blue', label='Measurement')
            ax[0].plot(measdata[:,0], ffit, linestyle='-', marker='none', color='orange', label='Fit')

            hand, labl = ax[0].get_legend_handles_labels()
            ax[0].legend(hand, labl, loc='best', numpoints=1, prop={'size':14}, ncol=1)

            ax[1].plot(measdata[:,0], (measdata[:,1] - ffit)*100.0, linestyle='-', marker='none', color='gray')
            ax[1].plot(measdata[fitrange,0], (measdata[fitrange,1] - ffit[fitrange])*100.0, linestyle='-', marker='none', color='black')
            ax[0].set_xlim(float(meta["wmax"]), float(meta["wmin"]))
            ax[1].set_xlim(float(meta["wmax"]), float(meta["wmin"]))
            ax[0].set_ylim(0.0, 1.05)
            ax[1].set_ylim(-10.0, +10.0)
            plt.savefig(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.png', transparent='False')
            plt.savefig(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.pdf', transparent='False')
            if "skipplot" in meta.keys() and meta["skipplot"].lower() not in ['0', 'no', 'false']:
                plt.close()
            else:
                plt.show()

        if 'fitA' in ppar:
            fig, ax = plt.subplots(2, sharex=True, height_ratios=np.array([3.0, 1.0]))
            ax[0].set_title(os.path.split(meta["filename"])[1], fontsize=12)

            ax[0].set(xlabel='', ylabel='Absorbance')
            ax[1].set(xlabel='Wavenumber (cm$^{-1}$)', ylabel='Meas - fit (%)')
            ax[0].plot(measdata[:,0], tr_to_ab(measdata[:,1]), linestyle='-', linewidth=1, marker='none', color='gray')
            ax[0].plot(measdata[fitrange,0], tr_to_ab(measdata[fitrange,1]), linestyle='-', marker='none', color='black', label='Measurement')

            pcol = make_plot_cols(len(fmol)+2)
            for i, mol in enumerate(fmol): #Single-molecule contributions from the same precomputed spectra as the fit
                if method == 'fast':
                    w_temp, t_temp = fastmodel.single_molecule(out.params, mol)
                else:
                    w_temp, t_temp = single_molecule_old(out.params, specdict, mol)
                ax[0].plot(w_temp, tr_to_ab(t_temp), linestyle='-', marker='none', color=pcol[i], label=re.sub('([0-9]+)', r'$_{\g<0>}$', mol))
            if basedef is not None:
                ax[0].plot(measdata[fitrange,0], baseline_absorbance(out.params, measdata[fitrange,0], basedef), linestyle='--', marker='none', color='green', label='Baseline')
            ax[0].plot(measdata[:,0], tr_to_ab(ffit), linestyle='-', marker='none', linewidth=1, color='gray', label='Fit')

            hand, labl = ax[0].get_legend_handles_labels()
            ax[0].legend(hand, labl, loc='best', numpoints=1, prop={'size':14}, ncol=1)

            ax[1].plot(measdata[:,0], (tr_to_ab(measdata[:,1]) - tr_to_ab(ffit))*100.0, linestyle='-', marker='none', color='gray')
            ax[1].plot(measdata[fitrange,0], (tr_to_ab(measdata[fitrange,1]) - tr_to_ab(ffit[fitrange]))*100.0, linestyle='-', marker='none', color='black')
            ax[0].set_xlim(float(meta["wmax"]), float(meta["wmin"]))
            ax[1].set_xlim(float(meta["wmax"]), float(meta["wmin"]))
            ax[0].set_ylim(0.0, ax[0].get_ylim()[1])
            ax[1].set_ylim(-10.0, +10.0)
            plt.savefig(meta["filename"].rsplit('.', 1)[0] + '_FitA' + pnam + '.png', transparent='False')
            plt.savefig(meta["filename"].rsplit('.', 1)[0] + '_FitA' + pnam + '.pdf', transparent='False')
            if "skipplot" in meta.keys() and meta["skipplot"].lower() not in ['0', 'no', 'false']:
                plt.close()
            else:
                plt.show()

        if 'noise' in ppar:
            tres = measdata[fitrange,1] - ffit[fitrange]
            ares = -np.log10(ffit[fitrange]) + np.log10(measdata[fitrange,1])

            this, tedg = np.histogram(tres, bins=100, range=(-0.003, +0.003), density=True)
            ahis, aedg = np.histogram(ares, bins=100, range=(-0.010, +0.010), density=True)
            tbin, abin = running_mean(tedg, 2), running_mean(aedg, 2)

            def gfit(x, sig):
                return (1.0/(sig*np.sqrt(2.0*np.pi)))*np.exp(-0.5*np.square(x/sig))

            topt, tcov = curve_fit(gfit, tbin, this)
            aopt, acov = curve_fit(gfit, abin, ahis)

            fig, ax = plt.subplots()
            plt.title(os.path.split(meta["filename"])[1], fontsize=12)
            plt.xlabel('Normalized residual', fontsize=20)
            plt.ylabel('Relative occurrence', fontsize=20)
            plt.plot(abin/aopt[0], ahis*aopt[0]*np.sqrt(2.0*np.pi), linestyle='-', marker='none', color='blue', label='Absorbance')
            plt.plot(tbin/aopt[0], this*aopt[0]*np.sqrt(2.0*np.pi), linestyle='-', marker='none', color='red', label='Transmittance')
            plt.plot(np.linspace(-10.0, 10.0, num=250), np.sqrt(2.0*np.pi)*gfit(np.linspace(-10.0, 10.0, num=250), 1.0), linestyle='-', marker='none', color='black', label='Fit')
            plt.xlim(-4.0, 4.0)
            plt.ylim(0.0, 1.5)
            plt.legend(loc='best', numpoints=1, prop={'size':14}, ncol=1)
            if "skipplot" in meta.keys() and meta["skipplot"].lower() not in ['0', 'no', 'false']:
                plt.close()
            else:
                plt.show()

        tempdict = {}
        for key in meta: #Copy input parameters for trackability
            tempdict[key] = meta[key]
        for par in out.params: #Overwrite parameters with fit results
            tempdict[par] = out.params[par].value
        tempdict['calcres_used'] = float(next(iter(specdict.values())).conditions['wstep']) #Actual step, also when calcres is 'auto'

        mind = ['nfev', 'covar', 'nvarys', 'ndata', 'nfree', 'aborted', 'success', 'errorbars', 'ier', 'message', 'method', 'chisqr', 'redchi', 'aic', 'bic', 'params', 'var_names', 'init_vals', 'init_values', 'call_kws']
        for a in dir(out):
            if not a.startswith('_') and a in mind:
                if a == 'params':
                    tempdict[a] = out.params.dumps()
                else:
                    fout = out.__getattribute__(a)
                    if type(fout) == np.ndarray:
                        tempdict[a] = out.__getattribute__(a).tolist()
                    else:
                        tempdict[a] = out.__getattribute__(a)

        pprint(tempdict)

        with open(meta["filename"].rsplit('.', 1)[0] + '_Fit' + pnam + '.json', 'w') as fp:
            json.dump(tempdict, fp, indent=4)

        templist = []
        for key in savelabs:
            if key in tempdict.keys():
                templist.append(tempdict[key])
            else:
                templist.append(0.0)
        savedata.append(templist)

    with open(sys.argv[1].rsplit('.', 1)[0] + '.csv', mode='w', newline='') as file:
        csv_writer = csv.writer(file)
        csv_writer.writerows(savedata)

if __name__ == '__main__':
    main()
