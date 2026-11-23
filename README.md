# FTIR GUI
Fully open source Gui made for FTIR simulation/data analysis. Both are done via using the open-source python module RADIS.

# Installation

## Windows

Step 1: install python
- Install the python install manager from the app store: https://apps.microsoft.com/detail/9nq7512cxl7t
- Open a Command Prompt by typing `cmd` in start
- Install python 3.11: `py install 3.11`

Step 2: download github files
- Download as Zip
- Extract Zip
- Place files within a convenient local folder

Step 3: create python virtual environment
- Open a Command Prompt by typing `cmd` in start
- Go to the local folder where you placed the files in step 2 by running: `cd [path_to_folder]`
- Create the virtual environment by running: `python3.11 -m venv .venv`
- Activate the virtual environment by running: `.venv\Scripts\activate`
- Install required packages: `uv pip install -r minreq.txt`
- Using `uv` is optional but on the UM laptops the `pip install` might result in an `access denied`.

Step 4: activate the environment and start the GUI
- Open a Command Prompt by typing `cmd` in start
- Go to the local folder where you placed the files in step 2 by running: `cd [path_to_folder]`
- Activate the virtual environment by running: `.venv\Scripts\activate`
- Run: `python python -m Code_Gui.FTIR_GUI`
 
## MacOS
- Install Homebrew if you don't have it already (instructions on https://brew.sh)
- Open a Terminal
- Install python 3.10: `brew install python@3.10`
- Install c-blosc and HDF5: `brew install c-blosc hdf5`
- Download this github repository to a convenient location
- Go to the folder where the repository is downloaded and create a python virtual environment with the installed python:
	- `/opt/homebrew/bin/python3.10 -m venv .GUI_FTIR_v3p10`
 - Activate the created environment (only possible from the folder where you created the virtual environment):
 	- `source .GUI_FTIR_v3p10/bin/activate`
  	- The terminal should now have `(.GUI_FTIR_v3p10)` in front to indicate that you are in the environment.
- Go into the folder where the GUI is downloaded
- Install the required packages with `pip install -r minreq.txt` 
- Run the GUI with the following command:
	- `python -m Code_Gui.FTIR_GUI`
- If no connection with Hitran.org -> Run: pip install pip-system-certs
- You can deactivate the environment by typing `deactivate`

# Purpose
This GUI can be used for both for the simulating of theoretical FTIR spectra or for the fitting to experimental FTIR spectra. For both, a tab has been created within the GUI. 

## Simulation Tab
The simulation tab can be seen in the figure below.

![Tab1](https://github.com/StijnHelsl98t/GUI_FTIR/assets/133780753/ae29160f-8db5-4146-b377-2d4f056d9a5e)

As one can see, a quick simulation has been done here for a FTIR spectra with water, carbon-dioxide and carbon-monoxide. The parameters that one can change (as of now) are:
- **Temperature:** The temperature of the gas decides the final spectra. This effect can be simulated using the temperature-parameter.
- **Pressure:** The pressure of the gas decides the final spectra, as a lower pressure will mean that there are less particles that can absorb any of the light. This effect can be simulated using the pressure-parameter.
- **Pathlength:** The distance that light has to travel through gas matters for how much light is absorbed, deciding the final spectra. This effect can be simulated using the pathlength-parameter. 
- **Slitsize:** Within actual experiments, the shape of your spectra are decided by your chosen aperature. This effect can be simulated using the slitsize-paramter. If left empty, no slitsize is used, giving the perfect theoretical spectrum.
- **Concentration:** The actual gas composition of course decides the final spectra. In total, 24 molecules have been added to this GUI. As we are using Hitran, we are capable of adding a total of 55 molecules. However, as most of these are not useful for us, we decided to leave them out. Those that want to use this GUI but need some of these other molecules, are completely allowed to change my python code and add/remove the molecules they want to add/remove.

One can also save the created spectra, both in txt and picture format. For this, one needs to first add a directory where one wants to save this files.

## Fitting Tab
The fitting tab can be seen in the figure below.

![Tab2](https://github.com/StijnHelsl98t/GUI_FTIR/assets/133780753/2adb9b76-8dec-47ff-af3f-f9f60636fd79)

This tab is used, when one wants to know the concentration of the species within their gas. In order to fit, the following information/parameters are required:
- **Directory:** One needs to add the directory where your data has been saved. As of this moment, only .0- (bruker) and .csv-files are seen as a possible data-file. Within later additions of this GUI, we can add more option (when required).
- **Temperature:** One needs to add the temperature at which the spectrum has been taken.
- **Pressure:** One needs to add the pressure at which the spectrum has been taken
- **Pathlength:** One needs to add the pathlength of the gas-cell used within their experiments. The standard value is 20.062, which is the value of our own gas-cell. If one choses to re-create this GUI, they can of course change this as well.
- **Slitsize:** One needs to add the slitsize as well. This is a way of simulating the apperature used within our experiments. The standard value of this slitsize is 0.2768..., which is the slitsize for our own FTIR spectrometer (when we use an apperature of 1.5 mm). Important to note: this value needs to be gained via calibration of your FTIR, so the properness at which this is done, will decide all further data.
- **Offset:** No machine (FTIR spectrometer) is perfect, so sometimes they have a slight offset compared to the perfect theoretical spectra. For this reason, one can add this offset as well (can be either a constant value (choose offset left and right as the same value) or a linear function (draws a straight line between offset left and right)). Again, this offset has to be calibrated for your machine, so this needs to be done with certain care.
- **LNC MCT detector:** It's possible to use an liquid nitrogen cooled (LNC) MCT detector. Using one, one will note that a certain peak seems to pop up around 3135 cm$^{-1}$. This peak exists due to ice forming on the detector due to the rapid cooling, which will slowly melt away during your experiments. This ice-peak can be very annoying if one has to fit molecules which lie inside of this range (for example CH$_{4}$). For this, we created the "ice-peak fitting"-function, which can be used to fit the ice-peak and remove this from the spectrum during the fitting of the species within our gas.
- **Background:** If one notes their background has a lot of carbon-dioxide or water, one can use the "remove-background"-function to remove this from the fitting procedure.

If one wants to fit all their spectra in one sitting, this is also possible. One only needs to add all their temperature/pressure data at once (by the following method 1,2,3,4,5,....). Make sure the created pressure/temperature list is of equal length as the amount of data-files one has.

After fitting, the graph shown on the bottom is created, which includes the original spectrum, the created fit and the residual.

Once done, one can choose to save this graph in either txt or png format. If one chooses to save this spectrum as a txt-file, the next time one presses the "start single fit"-button, it will not fit but instead again show the already created fit (even after closing and re-opening). If one is not satisfied with this fit, click the "Redo single fit"-button. This will ignore the previously created fit and redo it. The fitted concentrations are saved inside of an HDF5 file. If one wants to open this file, one needs to install a HDF5 viewer. Please see (download HDF)[https://www.hdfgroup.org/downloads/].

# Usage
There are three possible options for someone to use this GUI:
- The first option includes e-mailing the creator and asking if you can get an installer and use this to install the gui, to which he will happily comply. This email is the following: stijn.helsloot@maastrichtuniversity.nl.
- The second option would be to actually create this installer/gui.exe themselves, using the "setup,py"-file and python. To do this, one would need to install all the files within the folder and copy-paste the files inside into a single python environment. Once this is done, one can run the "setup,py"-file to get the wanted installer. The creation of this installer might take a couple of hours, so please keep this in mind. Also important to keep in mind, this will need one needs to download all the necessary modules.
-  The last option would be to us python to directly create the GUI. For this, one needs to install al the files within the folder and copy-paste the files inside into a single python environment. Once this is done, once can run the "FTIR-GUI.py"-file. After a few second, this will open the GUI. Important to note: everytime one wants to open this GUI now, one will need to do this via python. No stand-alone GUI is now created. Also, again, one needs to make sure the necessary modules are downloaded.

# Command-line fitting

You can fit one or more FTIR spectra from the command line by putting the fit settings in a JSON job file and running:

`python ./Code_Gui/Gui_Wrapper/GUI_Fit_Molecules.py FTIR_Fitpars.json`

Replace `./Code_Gui/Gui_Wrapper/GUI_Fit_Molecules.py` with the path to `GUI_Fit_Molecules.py`, and `FTIR_Fitpars.json` with the path and name of your job file. Running from the command line lets you, for example, fix individual fit parameters to test parts of the fit. An example `FTIR_Fitpars.json` is in `Code_Gui/Gui_Wrapper/`. The plot style file `matplotlibrc_Niek.txt` must be in the same folder as the script.

The job file contains a list `fit_list`. Each entry describes one fit, and the entries are fitted one after the other. Numbers can be given as JSON numbers or as strings (`0.4` or `"0.4"`). List-type options are a single comma-separated string; spaces are ignored.

**How it works.** For every molecule, RADIS calculates one spectrum (HITRAN, all isotopes, air as diluent) at the given temperature, pressure and path length. During the fit, usually only three things change:
- the mole fraction of each molecule (`c_<molecule>`), by rescaling its absorption coefficient;
- the wavenumber axis, as w' = k0 + k1·w;
- optionally, the coefficients `base_j` of a baseline.

The model transmittance is T(w) = exp(−Σ c_m·τ_m(w)), with τ_m the optical depth of molecule m per unit mole fraction. It is convolved with a Gaussian slit (FWHM `slitsize`), interpolated onto the measured wavenumbers and multiplied by the baseline 10<sup>−b(w)</sup>.

With method `old`, the slit width `slitsize` can be fitted as well; with method `fast` it is fixed. Because the spectra are not recalculated during the fit, temperature, pressure, path length, `calcres` and (for method `fast`) `slitsize` must be fixed with `fixpars`. If they aren't, the script stops with an error message. For the same reason, collisional broadening is not updated when a mole fraction changes. This is a limitation, but most intra-species broadening coefficients are missing in hitran, so it couldn't be taken into account correctly anyways. 

## Required parameters

- **filename:** path and name of the measured spectrum. Supported extensions:
  - `.spa`: Thermo OMNIC; absorbance, read with `spectrochempy`.
  - `.0`: Bruker OPUS, read with `brukeropusreader`.
  - `.tsv`: two columns, wavenumber (cm<sup>-1</sup>) and absorbance, with one header line.
- **pathlength:** optical path length of the gas cell, in cm.
- **temperature:** gas temperature, in K.
- **pressure:** gas pressure, in bar.
- **k0:** start value of the wavenumber offset, in cm<sup>-1</sup>. It is fitted within −5 to +5 unless fixed.
- **k1:** start value of the wavenumber stretch. It should be very close to 1.
- **slitsize:** FWHM of the Gaussian instrument line shape, in cm<sup>-1</sup>. This is the instrument parameter with the largest effect on the result.
  - With method `old`, `slitsize` can be a fit parameter: leave it out of `fixpars`, and the value given here is the start value.
  - With method `fast`, `slitsize` cannot be fitted: it must be in `fixpars`, and the value given here is used as is.
  - A common workflow is to determine `slitsize` once with an `old` fit, and then use that value, fixed, in `fast` fits.
- **wmin, wmax:** lower and upper limits of the calculated and fitted range, in cm<sup>-1</sup>.
- **molecules:** comma-separated list of HITRAN molecules, e.g. `"CH4,C2H2,HCN,C2H4,C2H6"`.
  - Any molecule that RADIS can download from HITRAN can be used; for NO2 only the main isotope is used.
  - Each molecule must have lines between `wmin` and `wmax`; otherwise RADIS stops with an error.
  - Missing or incompatible line lists can be refreshed with `python GUI_Update_Molecule.py <molecule>`.
- **molfinit:** initial mole fraction of each molecule, in the same order as `molecules`, e.g. `"0.1,0.01,0.003,0,0"`. A value of 0 is replaced by 10<sup>-9</sup>. During the fit, mole fractions are limited to the range 10<sup>-9</sup> to 2.
- **fixpars:** comma-separated list of parameters to keep fixed. It is required in practice, because these must always be in it:
  - `temperature`, `pressure` and `pathlength`;
  - `calcres`, if `calcres` is given;
  - `slitsize`, for method `fast` only. With method `old`, leave `slitsize` out of `fixpars` to fit it.
  You can also fix `k0`, `k1`, any `c_<molecule>` (e.g. `c_C2H6`) and any `base_<j>` (e.g. `base_0`). A fixed parameter keeps its value from the job file; a fixed `base_j` stays at 0.

## Optional parameters

- **calcres:** wavenumber step of the calculated spectra, in cm<sup>-1</sup>, e.g. `"0.001"`.
  - It applies to both methods. The `fast` model works on this grid: the optical depths, the exponential and the slit convolution are all computed at this step before interpolation onto the measurement.
  - If it is left out, RADIS chooses the step automatically (`'auto'`). It does this per molecule, and the steps can differ between molecules. The script then uses the smallest automatic step for all molecules, recalculating the ones that got a larger step, because all spectra must share one grid.
  - The step that was actually used is printed and saved as `calcres_used` in the output JSON and CSV.
  - A step of about one fifth of the narrowest (Doppler) line half-width is accurate. For example, 0.001 cm<sup>-1</sup> works for CH4 at room temperature; the automatic step is usually 3–4 times coarser.
  - A larger step makes each evaluation of the `fast` model proportionally faster, but undersamples narrow, strong lines.
- **method:** how the model is evaluated. For a given `slitsize`, both methods give the same model.
  - `old` (default): rescales RADIS `Spectrum` objects (`rescale_mole_fraction`, `MergeSlabs`, `apply_slit`, `resample`) at every step.
    - The slit is applied again at every evaluation, so the slit width (`slitsize`) can be fitted together with the mole fractions, k0, k1 and the baseline.
    - It is slow: about 0.5 s per evaluation.
  - `fast`: the same model, with the slit convolution kernel precomputed once and evaluated with numpy.
    - The slit width therefore cannot be fitted: `slitsize` must be fixed.
    - About 30 ms per evaluation.
- **objective:** what is minimised. Here r = log10(T<sub>meas</sub>) − log10(T<sub>model</sub>) is the absorbance residual.
  - `r4` (default): Σr<sup>4</sup>. With this objective, the uncertainties that lmfit reports are not standard errors.
  - `r2`: Σr<sup>2</sup>, ordinary least squares. This is the recommended choice.
- **optimizer:** lmfit minimisation method; the default is `least_squares`. Any method that [lmfit `minimize`](https://lmfit.github.io/lmfit-py/fitting.html#choosing-different-fitting-methods) accepts can be given.
- **max_nfev:** maximum number of function evaluations (integer), e.g. for quick test runs. The default is the optimizer's own limit.
- **baseorder:** order n of a baseline that is fitted together with the spectrum.
  - The baseline is in absorbance: b(w) = Σ<sub>j=0..n</sub> base_j·P<sub>j</sub>(u). Here P<sub>j</sub> are the Legendre polynomials and u = 2(w − wmin)/(wmax − wmin) − 1. Outside the fit range, b is held at its edge value.
  - Possible values:
    - `-1` (default): no baseline;
    - `0`: constant offset;
    - `1`: offset and slope;
    - `2` or higher: curvature. Order 2–3 is usually enough.
  - The coefficients `base_0` … `base_n` start at 0 and are written to the output.
  - Use it with objective `r2`.
  - The measurement itself is never changed; the baseline is part of the model.
- **tranlimit:** points with a measured transmittance below this value are left out of the fit, e.g. `"0.05"` for saturated lines.
- **plotpars:** comma-separated list of plots, chosen from:
  - `fit`: transmittance with fit and residual, saved as `<filename>_Fit<_plotname>.png/.pdf`;
  - `fitA`: absorbance with the single-molecule contributions, the fitted baseline and the residual, saved as `<filename>_FitA<_plotname>.png/.pdf`;
  - `noise`: histogram of the residuals compared with a Gaussian; shown only, not saved.
  The default is no plots.
- **plotname:** text appended to all output file names (as `_<plotname>`), to tell different fits of the same spectrum apart.
- **skipplot:** whether plots are shown on screen.
  - `no`, `false` or `0` (default): show the plots. The script waits until each window is closed.
  - Any other value, e.g. `yes`: don't show the plots. The `fit` and `fitA` figures are still saved.
- **reuse:** `yes`, `true` or `1` loads an existing `<filename>_Fit<_plotname>.json` into the summary CSV instead of fitting again. If that file is missing, the spectrum is fitted. The default is `no`.
Any other keys (e.g. notes) are copied unchanged into the output JSON.

## Output
- **On the command line:** the timing of the spectrum calculation and of the fit, and the lmfit fit report (values, uncertainties, correlations).
- **`<filename>_Fit<_plotname>.json`:** saved next to the measured spectrum. It contains:
  - all input keys, with the fitted parameters replaced by their results;
  - the lmfit statistics: `chisqr`, `redchi`, `aic`, `bic`, `nfev`, `success`, `message`, `covar`, `var_names` and the full `params`.
- **`<jobfile>.csv`:** saved next to the job file. It summarises all fits, with one row per fit and one column per input key, `c_<molecule>` and `base_<j>`.

## Design choices

**Fast implementation (`method: "fast"`).** In RADIS, changing a mole fraction only rescales the absorption coefficient linearly, and merging gases adds the absorption coefficients. For a fixed temperature, pressure, path length and slit, the model is therefore exp(−Σ c_m·τ_m) followed by a fixed convolution.
- `fast` calculates the optical depths τ_m and the Fourier transform of the RADIS Gaussian slit kernel only once. Each evaluation is then a weighted sum, an exponential, one FFT convolution and one interpolation.
- It reproduces `old` to ~10<sup>-11</sup> in transmittance and is more than ten times faster.
- The price is that the slit width can't be fitted with `fast`, since the precomputed convolution kernel would change. `old` is kept for this: it applies the slit at every evaluation, so `slitsize` can be a free parameter.

**Fitted baseline.** The earlier baseline pre-correction fitted a straight line to selected "flat" points of the measurement and subtracted it before the fit. It had three drawbacks:
- the selection of points depended on thresholds;
- the baseline was not optimised together with the concentrations;
- subtraction is the wrong operation for a transmittance baseline.

The baseline is now part of the model, as a Legendre polynomial in absorbance. This is a multiplicative factor 10<sup>−b</sup> on the transmittance.
- **Multiplicative:** changes in source intensity, detector response and window transmission between the background and sample scans scale the spectrum, so a multiplicative baseline is the physically appropriate one. Switching from subtraction to division alone gave a noticeably better fit and lowered the fitted CH4 by a few percent.
- **Legendre polynomials:** on [−1, 1] they are nearly uncorrelated, so a higher order doesn't destabilise the lower coefficients.
- **Fitted together with the concentrations:** their correlation shows up in the uncertainties, and the measurement itself is never modified.
In the tests, the mole fractions were stable within ~2% for orders 0–8, so a low order is enough.

**Σr² instead of Σr⁴ (`objective`).** lmfit minimises the sum of squares of the residual array it receives, so returning r² minimises Σr⁴. Σr⁴ was originally chosen to give strong lines more weight. In the tests, however, Σr² was better on every standard measure (RMS, maximum residual, R², AIC/BIC, Durbin–Watson).
- Σr² reproduced the integrated absorbance of the strong lines more accurately.
- When the instrument line width is slightly off, Σr⁴ lowers the line centres by changing the concentration, which biases the mole fractions. The two objectives can then differ by up to ~10%.
- Combined with a fitted baseline, Σr⁴ fails: the baseline follows the few largest residuals, and the overall fit gets much worse.
- Only Σr² gives meaningful lmfit uncertainties.

`r4` remains the default for backward compatibility, but `r2` is recommended, especially with `baseorder`.

**Optimizer (`least_squares`).** The default is SciPy's trust-region reflective `least_squares`, which respects the parameter bounds and uses the Jacobian.
- It reached the lowest objective in the tests.
- Levenberg–Marquardt (`leastsq`) got stuck in a local minimum of the wavenumber offset k0.
- Gradient-free methods such as Nelder–Mead are several times slower and don't give uncertainties.

# Licence

CC-BY-SA-4.0
