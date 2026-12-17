import os
import io
from functools import partial

import base64
import datetime

import numpy as np
from bokeh.plotting import figure
from bokeh.models import ColumnDataSource, Checkbox, Range1d, RadioGroup, RadioButtonGroup, HoverTool, VArea, InlineStyleSheet
from bokeh.models.widgets import Slider, Div, Select, Button, FileInput
from bokeh.models.layouts import TabPanel, Tabs
from bokeh.layouts import row, column, layout
from bokeh.io import curdoc

import astropy.units as u
import astropy.constants as c
import synphot as syn
import stsynphot as stsyn

import pyEDITH as pE
import logging

import sys
sys.path.append(os.path.dirname(os.path.abspath(__file__))+"/..")

from common import catalog, pyedith_etc_common

pyedith_logger = logging.getLogger("pyEDITH")
stringlogging = io.StringIO()
pyedith_logger.addHandler(logging.StreamHandler(stringlogging))
pyedith_logger.setLevel(logging.ERROR)

PAGE_TITLE = "HWO Coronagraphic Spectroscopy ETC"
MODE = "IFS"
INPUT_STYLESHEET = InlineStyleSheet(css=".bk-input { background-color: #343434; }")


configuration = pE.Observatory._load_eac_configuration("EAC5")
print("Initial_Configuration", configuration[MODE].keys())
FILTERS = {}
resolution = {"uv": 7, "vis": 140, "nir": 70, "bridge": 140}
for band in configuration[MODE].keys():
    wave_range = configuration[MODE][band]["wavelength_range"]
    FILTERS[f"{band} (R={resolution[band]})"] = [pE.Filter(f"{band} (R={resolution[band]})", low=wave_range[0], high=wave_range[1], resolution=resolution[band], type=MODE)]

param_snr=10

class CoronSpec(pyedith_etc_common.pyEDITHETC):
    # classmethods
    target_planet, target_star = catalog.load_catalog()
    EACS = ["EAC5"]
    filter_list = []

    def __init__(self):
        self.parameters = {}
        self.scene = pE.AstrophysicalScene()
        self.observation = pE.Observation() # define the observation object
        self.observatory = pE.Observatory() # this piece, alone, has to be created WITH some configured parameters.
        self.obsdata_high = ColumnDataSource(data=dict(wavelength=[], exptime=[], FpFs=[], obs=[], band_hi=[], band_lo=[], noise_hi=[], noise_lo=[], snr=[]))
        self.baddata_high = ColumnDataSource(data=dict(wavelength=[]))
        self.obsdata_low = ColumnDataSource(data=dict(wavelength=[], exptime=[], FpFs=[], obs=[], band_hi=[], band_lo=[], noise_hi=[], noise_lo=[], snr=[]))
        self.baddata_low = ColumnDataSource(data=dict(wavelength=[]))
        self.polygon_data = ColumnDataSource(data=dict(wavelength=[], exptime_high=[], exptime_low=[], snr_high=[], snr_low=[]))
        self.results_all = ColumnDataSource(data=dict(name=[], wavelength=[], exptime=[], snr=[]))
        self.inputs = ColumnDataSource(data=dict())
        self.widget_setup()
        self.tab_setup()

    def widget_setup(self):
        self.intro = Div(text=f'<p>This Habworlds Coronagraphic Spectroscopy ETC is powered by pyEDITH (E. Alei, M. Currie, C. Stark), v{pE.__version__}.</p><p>Selecting a planet will reset the default separation.</p>')

        hover = HoverTool(point_policy="snap_to_data", 
                tooltips="""
                <div>
                    <div>
                        <span style="font-size: 15px; font-weight: bold; color: #696">Wavelength =</span>
                        <span style="font-size: 15px; font-weight: bold; color: #696">@wavelength</span>
                    </div>
                    <div>
                        <span style="font-size: 15px; font-weight: bold; color: #696">S/N = </span>
                        <span style="font-size: 15px; font-weight: bold; color: #696;">@snr</span>
                    </div>
                    <div>
                        <span style="font-size: 15px; font-weight: bold; color: #696">Exp: = </span>
                        <span style="font-size: 15px; font-weight: bold; color: #696;">@exptime</span>
                    </div>
                </div>
                """
            )

        self.snr_plot = figure(height=540, title=f"", x_axis_label='microns', y_axis_label='SNR', tools=("crosshair,pan,reset,save,box_zoom,wheel_zoom"), toolbar_location="below")
        self.snr_plot.add_tools(hover)
        boxsnr = VArea(x="wavelength" , y1="snr_high", y2="snr_low", fill_color="teal", fill_alpha=0.5)
        self.high_plot = self.snr_plot.line("wavelength", "snr", source=self.obsdata_high, line_dash="solid", line_color="#82F6D1", line_width=1, line_alpha=0.8, legend_label=f'Equivalent collecting area of a 10m circular mirror ({np.nanmean(self.obsdata_high.data["exptime"])} hr)')
        self.snr_plot.scatter("wavelength", 0, source=self.baddata_high, marker="x", color="red")
        self.low_plot = self.snr_plot.line("wavelength", "snr", source=self.obsdata_low, line_dash="dashed", line_color='#82F6D1', line_width=1, line_alpha=0.8, legend_label=f'Equivalent collecting area of a 6m circular mirror ({np.nanmean(self.obsdata_low.data["exptime"])} hr)')
        self.snr_plot.scatter("wavelength", 0, source=self.baddata_low, marker="x", color="red")
        self.snr_plot.segment(x0='band_lo', y0='snr', x1='band_hi', y1='snr', source=self.obsdata_high, line_width=1, legend_label=f'Equivalent collecting area of a 10m circular mirror ({np.nanmean(self.obsdata_high.data["exptime"])} hr)')
        self.snr_plot.segment(x0='band_lo', y0='snr', x1='band_hi', y1='snr', source=self.obsdata_low, line_width=1, legend_label=f'Equivalent collecting area of a 6m circular mirror ({np.nanmean(self.obsdata_low.data["exptime"])} hr)')
        self.snr_plot.add_glyph(self.polygon_data, boxsnr)
        ptssnr = self.snr_plot.scatter("wavelength", "snr", source=self.results_all, color="aquamarine")
        self.snr_plot.hover.renderers = [ptssnr]
        self.snr_plot.legend.title = ""
        self.snr_panel = TabPanel(child=self.snr_plot, title='SNR') #, width=800)


        self.spec_plot = figure(height=540, title=f"", x_axis_label='microns', y_axis_label='Fp/Fs', tools=("crosshair,pan,reset,save,box_zoom,wheel_zoom,hover"), tooltips=[("Wavelength (microns): ", "@wavelength"), ("Fp/Fs: ", "@FpFs"), ("SNR: ", "@snr"), ("Exposure Time (hr): ", "@exptime")], toolbar_location="below")
        self.spec_plot.line("wavelength", "obs", source=self.obsdata_low)
        self.spec_plot.scatter('wavelength', 'obs', legend_label="Observed Flux Ratio Fp/Fs", source=self.obsdata_low, fill_color='#B4D9FF', line_color='black', size=8, name='snr_plot_circle_hover') 
        self.spec_plot.scatter("wavelength", 0, source=self.baddata_low, marker="x", color="red")
        self.spec_plot.segment(x0='band_lo', y0='obs', x1='band_hi', y1='obs', source=self.obsdata_low, line_width=1, line_color='#82AFF6', line_alpha=0.5)
        self.spec_plot.segment(x0='wavelength', y0='noise_hi', x1='wavelength', y1='noise_lo', source=self.obsdata_low, line_width=1, line_color='#F68282', line_alpha=0.5)
        self.spec_plot.legend.title = ""
        self.spec_panel = TabPanel(child=self.spec_plot, title='Spectrum') #, width=800)

        self.exptime_compute = Button(label="Calculate", button_type="primary")
        # Can't set up the callback here because we need to define its callback (recalculate_exptime) first.
        self.exptime_compute.on_click(partial(self.recalculate_exptime, self.inputs))

        self.snr_compute = Button(label="Calculate", button_type="primary")
        # Can't set up the callback here because we need to define its callback (recalculate_snr) first.
        self.snr_compute.on_click(partial(self.recalculate_snr, self.inputs))

        self.warning_box = Div(text="<span style='color:darkgray'><p>None</p></span")
        self.warning_panel = column(Div(text="<span style='color:lightgray'>Warnings and Errors:</span>"), self.warning_box)


        self.info_panel = Div(sizing_mode="inherit", text="pyEDITH is a Python-based coronagraphic exposure time calculator built for the Habitable Worlds Observatory (HWO)." +
                    "<p>It is designed to simulate wavelength-dependent exposure times and SNR for both photometric and spectroscopic direct imaging observations. pyEDITH interfaces with engineering specifications defined by the HWO exploratory analytic cases, and allows the user to provide target system information, as well as alter observatory parameters for trade studies, to calculate synthetic HWO observations of Earth-like exoplanets. pyEDITH has heritage from the exposure time calculator built for the Altruistic Yield Optimizer (<a href='https://ui.adsabs.harvard.edu/abs/2014ApJ...795..122S/abstract'>C.C. Stark et al., 2014</a>), and has been validated against the AYO, exoSIMS, and EBS exposure time calculators." +
                    '<p><p align="justify">Uploaded spectra can be in either fixed width two-column ASCII (wave flux) or FITS format, where the spectrum is in the second HDU (HDU1, BINTABLE) with column 1 = "WAVELENGTH" and column 2 = "FLUX". Wavelength is assumed to be in Angstroms, Flux in FLAM (erg s−1 cm−2˚𝐴−1)</p>'
        )
        self.hrpanel1 = Div(text="<p>------------------- star ---------------------</p>")
        self.hrpanel2 = Div(text="<p>------------------ planet --------------------</p>")
        self.hrpanel3 = Div(text="<p>----------------------------------------------</p>")

        # currently unused, as we only have EAC1 and EAC5 working
        self.eac_buttons = RadioButtonGroup(labels=self.EACS, active=0)
        self.eac_buttons.on_change("active", self.eac_callback)

        self.newsnr  = Slider(title="Target SNR", value=1., start=0.1, end=100.0, step=0.1, )
        self.newsnr.on_change("value", self.snr_callback)

        self.newexp  = Slider(title="Target Exposure Time (hrs)", value=1, start=0.1, end=1000.0, step=0.1, )
        self.newexp.on_change("value", self.exp_callback)

        self.photbands= Select(title="Spectroscopic Bands", value="vis (R=140)", 
                options=list(FILTERS.keys()), width=250)
        self.photbands.on_change("value", self.photbands_callback)

        self.refwave= Slider(title="Wavelength of Interest", value=FILTERS["vis (R=140)"][0].center.value, start=FILTERS["vis (R=140)"][0].low.value, end=FILTERS["vis (R=140)"][0].high.value, step=0.01)
        self.refwave.on_change("value", self.refwave_callback)

        self.newdiameter  = Slider(title="Mirror Diameter", value=8.7, start=6, end=8, step=0.1, )
        self.newdiameter.on_change("value", self.diameter_callback)

        self.star = Select(title="Template Star Spectrum", value="G2V star",
                    options=list(self.target_star.keys()), width=250)
        self.star.on_change("value", self.star_callback)

        self.stellar_magnitude = Slider(title="V Magnitude of Star", value=4.8, start=-6, end=20, step=0.1, direction="rtl" , width=150)
        self.stellar_magnitude.on_change("value", self.stellarmag_callback)

        self.renorm = Checkbox(label="Renormalize Spectrum", active=True)
        self.renorm.on_change("active", self.renorm_callback)

        self.stellar_radius = Slider(title="Radius of Star", value=1., start=.1, end=12., step=0.1, sizing_mode="stretch_width")
        self.stellar_radius.on_change("value", self.stellar_radius_callback)

        self.distance  = Slider(title="Distance to System (pc)", value=10, start=1.4, end=25.0, step=0.1)
        self.distance.on_change("value", self.distance_callback)

        self.planet = Select(title="Template Planet Spectrum", value="Earth",
                options=list(self.target_planet.keys()), width=250)
        self.planet.on_change("value", self.planet_callback)

        self.angsep = Slider(title="Angular Separation (arcsec)", value=0.01, start=0.001, end=1, step=0.001, )
        self.angsep.on_change("value", self.angsep_callback)

        self.delta_mag = Slider(title="delta Mag", value=15., start=10, end=30.0, step=0.1, )
        self.delta_mag.on_change("value", self.dmag_callback)

        self.upload = FileInput(accept=[".txt", ".csv", ".fit", ".fits", ".ascii", ".asdf"], title="Upload a Stellar Spectrum (.txt or FITS format, 10 MiB max)", directory=False, multiple=False, stylesheets=[INPUT_STYLESHEET]) # 1. list allowed extensions
        self.upload.on_change("filename", self.process_spectrum)



    def tab_setup(self):
        self.observation_tab = TabPanel(child=self.snr_plot, title='Observation') # , width=400)
        self.info_panel = TabPanel(child=self.info_panel, title='Info') #, width=800)

        self.controls = column(children=[], sizing_mode='fixed', width=320, height=480)
        self.starparam = row(children=[self.stellar_magnitude, self.stellar_radius], width_policy = "fit")

        self.exp_snr_toggle = RadioGroup(labels=["Solve For Exposure Time", "Solve For SNR"], active=0)
        def exp_snr_callback(active, old, new):
            if (new == 0):
                print(self.controls.children)
                self.controls.children = [self.intro, self.exp_snr_toggle, self.newsnr, self.photbands, self.refwave, self.hrpanel1, self.star, self.renorm, self.starparam,
                                          self.distance, self.hrpanel2, self.planet, self.angsep, self.hrpanel3, self.exptime_compute, self.upload, self.warning_panel]
            elif new == 1:
                print(self.controls.children)
                self.controls.children = [self.intro, self.exp_snr_toggle, self.newexp, self.photbands, self.refwave, self.hrpanel1, self.star, self.renorm, self.starparam,
                                          self.distance, self.hrpanel2, self.planet, self.angsep, self.hrpanel3, self.snr_compute, self.upload, self.warning_panel]
            #controls.change.emit()
            #outputs.change.emit()

        self.exp_snr_toggle.on_change("active", exp_snr_callback)

        # this is the initial for-exptime selection
        self.controls.children=[self.intro, self.exp_snr_toggle, self.newsnr, self.photbands, self.refwave, self.hrpanel1, self.star, self.renorm, self.starparam, self.distance,
                                self.hrpanel2, self.planet, self.angsep, self.hrpanel3, self.exptime_compute, self.upload, self.warning_panel]

        outputs = Tabs(tabs=[self.snr_panel, self.spec_panel, self.info_panel], sizing_mode="inherit")
        plots = column(children=[outputs], sizing_mode='fixed', width=640, height=540)
        l = layout([[self.controls, plots]],sizing_mode='fixed', width=960, height=540)

        curdoc().theme = 'dark_minimal'
        curdoc().add_root(l)
        #curdoc().add_root(self.obsdata)

    def load_initial(self):
        """
        Load initial parameters for the Spectroscopic ETC
        """

        # observation parameters
        # set up wavelengths
        self.parameters["wavelength"] = np.linspace(0.2, 2.0, 2000)
        self.parameters["filter_list"] = FILTERS["vis (R=140)"]
        self.parameters["filt"] = [x for x in self.parameters["filter_list"] if x.name == "vis (R=140)"][0]

        self.parameters["nlambd"] = len(self.parameters["wavelength"]) # number of wavelengths
        self.parameters["npix_multiplier"] = 6
        self.parameters["snr"] = param_snr # the SNR you want for each spectral bin
        self.parameters["CRb_multiplier"] = 2. # factor to multiply the background by (used for differential imaging)
        #self.parameters["photometric_aperture_radius"] = None#0.85 # radius of the photometric aperture in units of lambda/D
        self.parameters["psf_trunc_ratio"] = 0.3 # truncate the off-axis PSFs at this level

        self.parameters["regrid_wavelength"] = True # set the flag to do this. We also need to specify a few other parameters.
        self.parameters["renorm"] = True

        # The Astrophysical
        # STAR
        #self.parameters["Lstar"] = 1. # luminosity of the star in solar luminosities
        self.parameters["distance"] = 10. # distance to the system in pc
        self.inputs.data["new_angsep"] = [0.1] # planetary separation in arcsec
        #self.parameters["Fp/Fs"] = FpFs # 1e-8 for testing (bright planet)


        #parameters["Fstar_10pc"] = Fstar_obs_10pc.value # Fstar modeled as a blackbody (see above)
        #parameters["FstarV_10pc"] = v_band_flux.value # V-band flux of the star; you don't have to pre-calculate this, ETC will do it for you
        #print("Star", parameters["Fstar_10pc"])



        # PLANET
        # Most of these input spectra are albedo for a system. Actual conversion would require knowing the system separation and relative sizes of the star and planet. OR we make that an input parameter.
        #self.parameters["delta_mag"] = 15# * u.ABmag
        # FpFs = self.target_planet["Earth"]["spectrum"](parameters["wavelength"] << u.um)
        # # normalize
        # contrast = 1e-8
        # FpFs = FpFs/np.max(FpFs)
        # Fplan_obs = Fstar_obs_10pc*contrast
        # FpFs = (Fplan_obs / Fstar_obs_10pc).value

        # from matplotlib import pyplot as plt
        # plt.plot(self.parameters["wavelength"] * u.um, Fstar_obs_10pc)
        # plt.plot(self.parameters["wavelength"] * u.um, Fplan_obs)
        # plt.yscale("log")

        # plt.show()

        #FpFs = FpFs * np.median(Fstar_obs_10pc) - syn.units.convert_flux(self.parameters["wavelength"], FpFs, self.parameters["delta_mag"]
        #print("Planet", FpFs, Fplan_obs)
        #flux_planet = Fstar_obs_10pc * FpFs * self.parameters["delta_mag"]
        #self.parameters["F0"] = flux_planet.value

        # SCENE
        self.parameters["nzodis"] = 3. # number of zodis for exozodi estimate
        self.parameters["ra"] = 180.000
        self.parameters["dec"] = +20.000

        # Observatory parameters
        self.parameters["observing_mode"] = MODE # ETC should use IFS mode
        if "eacnum" in self.parameters:
            self.parameters["observatory_preset"] = self.EACS[self.parameters["eacnum"]]
        else:
            self.parameters["observatory_preset"] = "EAC5" # tells ETC to use EAC5 yaml files throughputs
        self.parameters["IFS_eff"]  = 1. # extra throughput of the IFS
        #self.parameters["npix_multiplier"] = np.ones_like(self.parameters["wavelength"]) # number of detector pixels per spectral bin
        #self.parameters["noisefloor_PPF"] = 30 # post processing factor of 30 is a good realistic value for this

        # Allow us to change the telescope diameter
        self.parameters['overrides'] = ['diameter']
        self.filter_list= pE.parse_input.parse_filters(self.parameters)

        # star must be loaded first, because planet flux is relative to star.
        self.inputs.data["new_star"] = ["G2V star"]
        self.inputs.data["new_planet"] = ["Earth"]
        self.parameters["wavelength_of_interest"] = self.parameters["filter_list"][0].center.to_value(u.micron)
        # Bootstrap problem: The star is loaded first, but without (re)loading the planet first. So we need to
        # load the planet first, specially.
        self.load_planet(self.inputs.data["new_planet"][0])
        self.load_star(self.inputs.data["new_star"][0])
        self.inputs.data.update({"scene": [True], "observatory": [True], "observation": [True]})


        self.recalculate_exptime(self.inputs)

    def exptimecalc(self, diameter, newvalues, obsdata, baddata):
        wavelength_of_interest = self.parameters["wavelength_of_interest"]

        newvalues.data.update({"new_telescope_diameter": [diameter], "observatory": [True]})

        newwarnings=[]
        for filtstr in [x.name for x in self.parameters["filter_list"]]:
            newvalues.data["observation"] = [True]
            newvalues.data["new_filtstr"] = [filtstr]

            self.update_calculation(newvalues)

            try:
                # print("Parameters")
                # # with open("example_parameters.yml", "w") as outfile:
                # #     yaml.dump(self.parameters, outfile)
                # for line in self.parameters:
                #     print(f" {line}:", self.parameters[line])
                # print()
                pE.calculate_exposure_time_or_snr(self.observation, self.scene, self.observatory, mode="exposure_time")
                ind_reflam = np.argmin(np.abs(self.observation.wavelength.value - wavelength_of_interest))
                # print("Reflam", ind_reflam, wavelength_of_interest)
                # print("Properties", self.parameters)
                self.observation.obstime = self.observation.exptime[ind_reflam].to(u.hr) # seconds
                # print("Required Exptime", self.observation.exptime[ind_reflam])
                pE.calculate_exposure_time_or_snr(self.observation, self.scene, self.observatory, mode="signal_to_noise")
            except UnboundLocalError:
                self.warning_box.text = "<p style='color:red;'>ERROR: Inputs out of bounds. Try again</p>"
                self.exptime_compute.label = "Compute"
                obsdata.data={"wavelength": [], "exptime": [], "FpFs": [], "obs": [], "band_hi": [], "band_lo": [], "noise_hi": [], "noise_lo": [], "snr": []}
                baddata.data={"wavelength": self.observation.wavelength}

                return
            except Exception as err:
                self.warning_box.text = f"<p style='color:red;'>{str(err)}</p>"
                self.exptime_compute.label = "Compute"
                obsdata.data={"wavelength": [], "exptime": [], "FpFs": [], "obs": [], "band_hi": [], "band_lo": [], "noise_hi": [], "noise_lo": [], "snr": []}
                baddata.data={"wavelength": self.observation.wavelength}
                return
            message = stringlogging.getvalue()
            if message is not None:
                newwarnings.append(message)
            #print("SNR", newsnr.value * np.ones_like(observation.wavelength.value))
            #print("Exptime", observation.exptime)
            if any(np.isinf(self.observation.exptime)):
                self.warning_box.text = "<p style='color:Gold;'>WARNING: Planet outside OWA or inside IWA. Hardcoded infinity results.</p>"
            else:
                self.warning_box.text = "<span style='color:darkgray'><p>None</p></span"
            obs, noise = pE.utils.synthesize_observation(self.newsnr.value,
                                                    self.scene,
                                                    random_seed=2026, # seed defaults to None
                                                    set_below_zero=0., # if the fake data falls below zero, set the data point as this. default = NaN
                                                    )


            good = [True if np.isfinite(x) else False for x in self.observation.exptime] # there's no way we're doing anything that takes 100,000,000 seconds (3.169 years) but we'll at least show it.
            bad = np.invert(good)

        newwarnings = "".join(newwarnings)
        warningslist = newwarnings.split("\n")
        self.warning_box.text += " ".join(list(set(warningslist)))

        baddata.data={"wavelength": self.observation.wavelength[bad]}
        obsdata.data={"wavelength": self.observation.wavelength[good], 
                      "exptime": self.observation.obstime.to(u.hr) * np.ones_like(self.observation.wavelength.value[good]), 
                      "FpFs": self.scene.Fp_over_Fs[good],
                      "obs": obs[good], 
                      "noise_hi": obs[good] + noise[good]/2., 
                      "noise_lo": obs[good] - noise[good]/2., 
                      "snr": self.observation.fullsnr[good]}
        #print("New Data", obsdata.data)

        return obsdata, baddata

    def do_recalculate_exptime(self, newvalues):
        self.obsdata_low, self.baddata_low = self.exptimecalc(6, newvalues, self.obsdata_low, self.baddata_low)
        self.obsdata_high, self.baddata_high = self.exptimecalc(10, newvalues, self.obsdata_high, self.baddata_high)

        self.polygon_data.data = {"wavelength": np.asarray(self.obsdata_low.data["wavelength"]), "exptime_low": np.asarray(self.obsdata_low.data["exptime"]), "exptime_high": np.asarray(self.obsdata_high.data["exptime"]), "snr_low": np.asarray(self.obsdata_low.data["snr"]), "snr_high": np.asarray(self.obsdata_high.data["snr"])}
        self.results_all.data = {"wavelength": np.append(np.asarray(self.obsdata_low.data["wavelength"]),np.asarray(self.obsdata_high.data["wavelength"])), 
                                 "exptime": np.append(np.asarray(self.obsdata_low.data["exptime"]),np.asarray(self.obsdata_high.data["exptime"])),
                                 "snr": np.append(np.asarray(self.obsdata_low.data["snr"]),np.asarray(self.obsdata_high.data["snr"]))}
        # for line in self.results_all.data:
        #     print(line, len(self.results_all.data[line]))

        #print(np.asarray(self.obsdata_low.data["exptime"]),np.asarray(self.obsdata_high.data["exptime"]))

        #print("New Data", obsdata.data)
        title_text = f"{self.planet.value} - {self.star.value} - {np.round(self.distance.value, decimals=2)} pc - {np.round(self.angsep.value, decimals=2)} arcsec - SNR={np.round(self.newsnr.value, decimals=2)} - {self.EACS[self.eac_buttons.active]}"
        self.snr_plot.legend.items = [(f'Equivalent collecting area of a 10m circular mirror ({np.nanmean(self.obsdata_high.data["exptime"].to_value(u.hr)):0.3f} hr)', [self.high_plot]), (f'Equivalent collecting area of a 6m circular mirror ({np.nanmean(self.obsdata_low.data["exptime"]).to_value(u.hr):0.3f} hr)', [self.low_plot])]
        self.snr_plot.title.text =  title_text
        self.spec_plot.title.text = title_text

        self.exptime_compute.label = "Compute"


    def snrcalc(self, diameter, newvalues, obsdata, baddata):

        wavelength_of_interest = newvalues.data.pop("wavelength_of_interest",0.5)

        newvalues.data.update({"new_telescope_diameter": [diameter], "observatory": [True]})

        newwarnings=[]
        for filtstr in [x.name for x in self.parameters["filter_list"]]:
            newvalues.data["observation"] = [True]
            newvalues.data["new_filtstr"] = [filtstr]

            self.update_calculation(newvalues)

            self.observation.obstime = self.newexp.value * u.hr
            #print((self.newexp.value * u.hr).to(u.s))

            try:
                pE.calculate_exposure_time_or_snr(self.observation, self.scene, self.observatory, mode="signal_to_noise")
            except UnboundLocalError:
                self.warning_box.text = "<p style='color:red;'>ERROR: Inputs out of bounds. Try again</p>"
                self.snr_compute.label = "Compute"
                obsdata.data={"wavelength": [], "exptime": [], "FpFs": [], "obs": [], "band_hi": [], "band_lo": [], "noise_hi": [], "noise_lo": [], "snr": []}
                baddata.data={"wavelength": np.asarray([x.center for x in self.filter_list])}
            except Exception as err:
                self.warning_box.text = f"<p style='color:red;'>{str(err)}</p>"
                self.exptime_compute.label = "Compute"
                obsdata.data={"wavelength": [], "exptime": [], "FpFs": [], "obs": [], "band_hi": [], "band_lo": [], "noise_hi": [], "noise_lo": [], "snr": []}
                baddata.data={"wavelength": np.asarray([x.center for x in self.filter_list])}
            message = stringlogging.getvalue()
            if message is not None:
                newwarnings.append(message)
            #print("SNR", newsnr.value * np.ones_like(observation.wavelength.value))
            #print("Exptime", observation.exptime)
            if any(np.isinf(self.observation.exptime)):
                self.warning_box.text = "<p style='color:Gold;'>WARNING: Planet outside OWA or inside IWA. Hardcoded infinity results.</p>"
            else:
                self.warning_box.text = "<span style='color:darkgray'><p>None</p></span"
            obs, noise = pE.utils.synthesize_observation(self.observation.fullsnr,
                                                    self.scene,
                                                    random_seed=2026, # seed defaults to None
                                                    set_below_zero=0., # if the fake data falls below zero, set the data point as this. default = NaN
                                                    )

            print("Obs", obs)
            print("Noise", noise)

            good = [True if np.isfinite(x) else False for x in self.observation.fullsnr]
            bad = np.invert(good)

        newwarnings = "".join(newwarnings)
        warningslist = newwarnings.split("\n")
        self.warning_box.text += " ".join(list(set(warningslist)))

        baddata.data={"wavelength": self.observation.wavelength[bad]}
        obsdata.data={"wavelength": self.observation.wavelength, "exptime": self.newexp.value * np.ones_like(self.observation.wavelength.value) << u.hr, "FpFs": self.scene.Fp_over_Fs, 
                           "obs": obs, "noise_hi": obs + noise/2., "noise_lo": obs - noise/2., "snr": self.observation.fullsnr}

        return obsdata, baddata

    def do_recalculate_snr(self, newvalues):

        wavelength_of_interest = self.parameters["wavelength_of_interest"]

        self.obsdata_low, self.baddata_low = self.snrcalc(6, newvalues, self.obsdata_low, self.baddata_low)
        self.obsdata_high, self.baddata_high = self.snrcalc(10, newvalues, self.obsdata_high, self.baddata_high)

        self.polygon_data.data = {"wavelength": np.asarray(self.obsdata_low.data["wavelength"]), "exptime_low": np.asarray(self.obsdata_low.data["exptime"]), "exptime_high": np.asarray(self.obsdata_high.data["exptime"]), "snr_low": np.asarray(self.obsdata_low.data["snr"]), "snr_high": np.asarray(self.obsdata_high.data["snr"])}
        self.results_all.data = {"wavelength": np.append(np.asarray(self.obsdata_low.data["wavelength"]),np.asarray(self.obsdata_high.data["wavelength"])), 
                                 "exptime": np.append(np.asarray(self.obsdata_low.data["exptime"]),np.asarray(self.obsdata_high.data["exptime"])),
                                 "snr": np.append(np.asarray(self.obsdata_low.data["snr"]),np.asarray(self.obsdata_high.data["snr"]))}

        #print("New Data", obsdata.data)
        title_text = f"{self.planet.value} - {self.star.value} - {np.round(self.distance.value, decimals=2)} pc - {np.round(self.angsep.value, decimals=2)} arcsec - Exptime={np.round(self.newexp.value, decimals=2)} hrs - {self.EACS[self.eac_buttons.active]}"
        self.snr_plot.legend.items = [(f'Equivalent collecting area of a 10m circular mirror ({np.nanmean(self.obsdata_high.data["exptime"].to_value(u.hr)):0.3f} hr)', [self.high_plot]), (f'Equivalent collecting area of a 6m circular mirror ({np.nanmean(self.obsdata_low.data["exptime"].to_value(u.hr)):0.3f} hr)', [self.low_plot])]
        self.snr_plot.title.text = title_text
        self.spec_plot.title.text = title_text

        self.snr_compute.label = "Compute"

    def eac_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_eac": [self.EACS[new]], "observatory": [True]})

    def photbands_callback(self, attr, old, new):
        # This does a few important non-obvious things:
        # 1 - switch out the list of filter bandpasses that pyEDITH will use
        # 2 - reset the "wavelength of interest" to be valid for the new set of bandpasses
        # 3 - pass the name of a filter IN the new set of filter bandpasses, to update_calculation.
        self.parameters["filter_list"] = FILTERS[new]
        self.parameters["wavelength"] = np.linspace(0.2, 2.0, 2000) # have to reset the wavelength to allow the range check to pass. This will immediately be reset by each filter in turn.
        self.parameters["npix_multiplier"] = 6 * 140/self.parameters["filter_list"][0].resolution
        self.filter_list = pE.parse_input.parse_filters(self.parameters)
        self.refwave.value=self.parameters["filter_list"][0].center.value
        self.refwave.start=self.parameters["filter_list"][0].low.value
        self.refwave.end=self.parameters["filter_list"][0].high.value
        self.parameters["wavelength_of_interest"] = [self.parameters["filter_list"][0].center.to_value(u.micron)]
        self.inputs.data.update({"new_filtstr": [self.parameters["filter_list"][0].name], "scene": [True]})

    def renorm_callback(self, attr, old, new):
        self.parameters["renorm"] = new
        if new:
            self.stellar_magnitude.visible = True
        else:
            self.stellar_magnitude.visible = False
        self.inputs.data.update({"scene": [True]})

    def refwave_callback(self, attr, old, new):
        self.parameters["wavelength_of_interest"] = new
    
    def snr_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_snr": [new], "observation": [True]})

    def exp_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_exp": [new], "observation": [True]})

    def diameter_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_telescope_diameter": [new], "observatory": [True]})

    def star_callback(self, attr, old, new):
        print(attr, old, new)
        self.stellar_magnitude.value = self.target_star[new]["magV"]
        self.stellar_radius.value = self.target_star[new]["stellar_radius"]
        self.inputs.data.update({"new_star": [new], "scene": [True]})

    def stellarmag_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_stellar_magnitude": [new], "scene": [True]})

    def stellar_radius_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_stellar_radius": [new], "scene": [True]})

    def distance_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_distance": [new], "scene": [True]})

    def planet_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_planet": [new], "scene": [True]})

    def angsep_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_angsep": [new], "scene": [True]})

    def dmag_callback(self, attr, old, new):
        print(attr, old, new)
        self.inputs.data.update({"new_dMag": [new], "scene": [True]})

    def recalculate_exptime(self, newvalues):
        """
        The trick here is that Bokeh only synchronizes the calls at the end of a function, so
        if I want to change the button to "Please wait..." and THEN have it calculate, I have
        to make this call, and have this call fire off another callback with add_next_tick_callback.

        Parameters
        ----------
        newvalues : _type_
            _description_
        """
        self.exptime_compute.label = "Please Wait..."
        curdoc().add_next_tick_callback(partial(self.do_recalculate_exptime, newvalues))

    def recalculate_snr(self, newvalues):
        """
        The trick here is that Bokeh only synchronizes the calls at the end of a function, so
        if I want to change the button to "Please wait..." and THEN have it calculate, I have
        to make this call, and have this call fire off another callback with add_next_tick_callback.

        Parameters
        ----------
        newvalues : _type_
            _description_
        """

        self.snr_compute.label = "Please Wait..."
        curdoc().add_next_tick_callback(partial(self.do_recalculate_snr, newvalues))


    def process_spectrum(self, attr, old, new):
        spectrumhex = self.upload.value
        if len(spectrumhex) < 13981013: #10 MiB in base64 5. Set a file size limit
            spectrumdata = base64.b64decode(spectrumhex, validate=True)
            keyword = spectrumdata[0:6].decode()
            input_filename = new
            if len(input_filename) > 44:
                input_filename = new[0:44]

            filetype = "unknown"
            if keyword == "SIMPLE": # 2. Validate the file type, don't trust Content-Type header
                filetype = "fits"
            elif keyword[0:5] == "#ASDF":
                filetype = "asdf"
            elif keyword[0:5] == "%YAML":
                filetype = "yaml"
            else:
                filetype = "txt"

            filename = f"file_{datetime.datetime.now().isoformat()}.{filetype}" # 3. Change the filename to something generated by the application. 6. store files... outside of the webroot
            with open(f"../uploaded/{filename}", "wb") as outfile:
                outfile.write(spectrumdata)
                try:
                    newstar = catalog.load_spec(f"../uploaded/{filename}", input_filename, filetype, magV=8, stellar_radius=1, planetary_radius=None, semimajor_axis=None, stargalaxy=True)
                    if input_filename not in self.star.options:
                        self.star.options.append(input_filename)
                        self.target_star[input_filename] = newstar
                    self.star.value = input_filename
                    os.remove(f"../uploaded/{filename}") # don't clutter the upload directory
                    self.warning_box.text = "<span style='color:darkgray'><p>No Warning</p></span"
                    self.star_callback([],[],input_filename)
                except Exception as err:
                    #print(exc)
                    self.warning_box.text = f"<span style='color:red'> {err} </span>"
        else:
            self.warning_box.text = "<span style='color:yellow'>File too large</span>"


coron_spec = CoronSpec()


coron_spec.load_initial()
curdoc().title = PAGE_TITLE
