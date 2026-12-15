import base64
import datetime
import asdf
import yaml
import os
import copy
import numpy as np, astropy.units as u 
from functools import partial

from bokeh.plotting import figure
from bokeh.models import ColumnDataSource, HoverTool, Range1d, VArea, Checkbox, InlineStyleSheet
from bokeh.layouts import row, column
from bokeh.models.widgets import Slider, Select, Div, Button, FileInput
from bokeh.models.layouts import TabPanel, Tabs
from bokeh.io import curdoc
from bokeh.models.callbacks import CustomJS
import astropy.units as u
import synphot as syn
import stsynphot as stsyn
import optspec_help as h 

from syotools.spectra.spec_defaults import syn_spectra_library
from syotools.spectra.utils import load_txtfile, load_synfits
from syotools.models import Telescope, Source, SourceSpectrographicExposure

spectra_library = copy.deepcopy(syn_spectra_library)
# remove the existing blackbody entries
spectra_library = {x: spectra_library[x] for x in spectra_library if "Blackbody" not in x}
# add new ones
spectra_library["Blackbody (set temperature below)"] = spectra_library["Flat (AB)"]
spectra_library["Phoenix Model (set temp, metallicity, and log(g) below)"] = spectra_library["Flat (AB)"]

PAGE_TITLE = "HWO HRI Opt-IR Spectroscopy ETC"
WAVELENGTH_RANGE = [900, 25000]
FLUX_COLOR = "firebrick"
BG_COLOR = "aquamarine"
SNR_COLOR = "gold"
MULTISOURCE = False


FLUXUNIT = u.erg / u.s / u.cm**2 / u.AA

APERTURE_UPPER = 10.0 * u.m
APERTURE_LOWER = 6.0 * u.m

INPUT_STYLESHEET = InlineStyleSheet(css=".bk-input { background-color: #343434; }")
NORMALIZATION_BANDS = {"GALEX FUV": "galex,fuv", "GALEX NUV": "galex,nuv", "SDSS u'": "sdss,u",
                       "SDSS g'": "sdss,g", "Johnson V": "johnson,v", "Gaia G": "gaia,g", "SDSS r'": "sdss,r", "SDSS i'": "sdss,i", "2MASS J": "2mass,j", 
                       "2MASS H": "2mass,h", "2MASS Ks": "2mass,ks"}

hwo = Telescope()
hwo.set_from_hwome('EAC5')
suitable_instruments, suitable_bands = hwo.find_instrument_with(instrument="hri", category="spectrograph")
# rewrite the band names to include the resolution
suitable_bands = {f"{key} (R={hwo.telescope_bands[value][key]["resolution"]})": value for key, value in suitable_bands.items()}

instrument = None
exp = SourceSpectrographicExposure()
snr_results = ColumnDataSource(data={})
snr_results_all = ColumnDataSource(data={})
spectrum_template = []
instrument_info = ColumnDataSource(data={})
sources = []
source_num = 0
run_compute = True



# Set up layouts and add to document
help_text = Div(text = h.help(), width=200) 
help_panel = TabPanel(child=help_text, title='Info') 
source_inputs = Tabs(tabs=[], width=300)

hr = Div(text="<p>----------------------------------------------</p>")

warning_box = Div(text="<span style='color:darkgray'><p>None</p></span")
warning_panel = column(Div(text="<span style='color:lightgray'>Warnings and Errors:</span>"), warning_box)
grating = Select(title="Grating / Setting", value=list(suitable_bands.keys())[-1], width=300, \
                 options=list(suitable_bands.keys()))

#aperture= Slider(title="Aperture (meters)", value=7., start=6.0, end=8.0, step=0.1, width=200)

exptime = Slider(title="Exposure Time [hr]", value=1.0, start=0.1, end=10.0, step=0.1, width=300)

flux_plot = figure(height=540, width=800, 
              tools="crosshair,pan,reset,save,box_zoom,wheel_zoom", outline_line_color='black', 
              x_range=WAVELENGTH_RANGE, y_range=[0, 4e-16], toolbar_location='right') 
flux_plot.x_range=Range1d(*WAVELENGTH_RANGE,bounds=WAVELENGTH_RANGE)
flux_plot.y_range=Range1d(0,4e-16,bounds=(0,None))
flux_plot.line('wave', 'bef', source=instrument_info, line_width=3, line_color=BG_COLOR, line_alpha=0.7, legend_label='Background')
flux_plot.yaxis.axis_label = 'Flux [erg / s / cm^2 / Ang]' 
flux_plot.xaxis.axis_label = 'Wavelength [Angstrom]'
flux_plot.legend.background_fill_color = "#4f4f4f"
flux_plot.legend.label_text_color = "#bfbfbf"

sn_plot = figure(height=540, width=800, 
              tools="crosshair,pan,reset,save,box_zoom,wheel_zoom", outline_line_color='black', 
              x_range=WAVELENGTH_RANGE, y_range=[0, 40], toolbar_location='right')
sn_plot.x_range=Range1d(*WAVELENGTH_RANGE,bounds=WAVELENGTH_RANGE)
sn_plot.y_range=Range1d(0,40,bounds=(0,None)) 

def update_snr(band_name, instrument_name, exptime):
    global exp
    global instrument
    instrument = hwo.instruments[instrument_name]

    instrument.add_exposure(exp)
    exp.exptime = exptime
    warnings = "<span style='color:darkgray'><p>None</p></span"
    hwo.effective_diameter = APERTURE_UPPER
    try:
        exp.calculate_snr(custom_band=band_name)
        snr_upper = exp.snr[0].value
        wave = exp.wave[0].value
    except syn.exceptions.SynphotError as err:
        warnings = f"<span style='color:red'> {err} </span>"
        wave = np.zeros(3)
        snr_upper = np.zeros_like(wave)

    hwo.effective_diameter = APERTURE_LOWER
    try:
        exp.calculate_snr(custom_band=band_name)
        snr_lower = exp.snr[0].value
        wave = exp.wave[0].value
    except syn.exceptions.SynphotError as err:
        warnings = f"<span style='color:red'> {err} </span>"
        wave = np.zeros(3)
        snr_lower = np.zeros_like(wave)

    snrs = np.append(snr_lower, snr_upper)
    waves = np.append(wave, wave)
    return snrs, waves, snr_upper, snr_lower, wave, warnings


def update_data(): # use this one for updating synphot templates 
    global sources
    global hwo
    global exp
    global instrument
    global suitable_bands
    global instrument_info
    # blank out the old list of sources
    exp.sources = []
    all_fluxes = []
    max_val = np.asarray([0.0])
    for idx, panel in enumerate(sources):
        template = panel.template
        redshift = panel.redshift
        stellar_magnitude = panel.stellar_magnitude
        bb_temperature = panel.bb_temperature
        phoenix_metal = panel.phoenix_metal
        phoenix_logg = panel.phoenix_logg
        print() 
        print() 
        print("You have chosen template ", template.value) 
        print('Selected grating = ', grating.value) 
        #print('Your telescope diameter is set to', aperture.value) 
        print('You asked for redshift', redshift.value) 
        #hwo.effective_diameter = aperture.value

        exp.disable()
        
        source = Source()
        try:
            source.set_sed(template.value, stellar_magnitude.value, redshift.value, 0., library=spectra_library, bandpass=NORMALIZATION_BANDS[panel.renormband.value], renorm=panel.renorm.active, force=True)
        except syn.exceptions.SynphotError as err:
            warning_box.text = f"<span style='color:red'>{str(err)}</span>"


        if ('Blackbody' in template.value):      #<---- update the blackbody curve here. 
            wave = np.linspace(100,30000,300) << u.Angstrom
            bb = syn.spectrum.SourceSpectrum(syn.models.BlackBody1D, temperature=bb_temperature.value)
            bb.z = redshift.value
            source.renorm_band = 'galex,fuv' 
            source.sed = syn.spectrum.SourceSpectrum(syn.models.Empirical1D, points=wave << u.Angstrom, lookup_table=bb(wave))
        if ('Phoenix' in template.value):
            wave = np.linspace(100,30000,300) << u.Angstrom
            temp = bb_temperature.value
            metal = phoenix_metal.value
            logg = phoenix_logg.value
            try:
                phoenix = stsyn.grid_to_spec('phoenix', temp, metal, logg)
            except stsyn.exceptions.ParameterOutOfBounds as err:
                spectrum_template.data = dict(w=wave, f=np.zeros_like(wave.value))
                snr_results.data = dict(w=wave, sn = np.zeros_like(wave.value)) 
                warning_box.text = f"<span style='color:red'>{str(err)}</span>"
                return snr_results, spectrum_template
            except ValueError as err:
                spectrum_template.data = dict(w=wave, f=np.zeros_like(wave.value))
                snr_results.data = dict(w=wave, sn = np.zeros_like(wave.value)) 
                warning_box.text = f"<span style='color:red'>log(g) value not in file (original error: {str(err)})</span>"
                return snr_results, spectrum_template
            phoenix.z = redshift.value
            source.renorm_band = 'galex,fuv'
            source.sed = phoenix

        normalization_band = stsyn.band(source.renorm_band)
        # only renormalize if the renorm checkbox is checked.
        if panel.renorm.active:
            source.sed.normalize(stellar_magnitude.value * u.ABmag, normalization_band, force=True ) 

        flux_converted = syn.units.convert_flux(source.sed.waveset, source.sed(source.sed.waveset), FLUXUNIT)

        all_fluxes.extend(flux_converted.value)

        spectrum_template[idx].data = dict(w=source.sed.waveset.value, f=flux_converted.value)

        exp.add_source(source)

    max_val = np.ma.max(all_fluxes)

    exp.verbose = True 

    # We need to pass SYOTools the NON-ANNOTATED name of the grating...
    clean_grating = grating.value.split()[0]
    snrs, waves, snr_upper, snr_lower, wave, warnings = update_snr(clean_grating, suitable_bands[grating.value], exptime.value * u.hr)
    warning_box.text=warnings

    snr_upper_fixed = np.nan_to_num(snr_upper, nan=0)
    snr_lower_fixed = np.nan_to_num(snr_lower, nan=0)
    snrs_fixed = np.nan_to_num(snrs, nan=0)

    snr_results.data = dict(w=wave, sn_upper = snr_upper_fixed, sn_lower = snr_lower_fixed)
    snr_results_all.data = dict(wave=waves, snr=snrs_fixed)

    background = instrument.sky(wave * u.AA) + exp.thermal(wave * u.AA)
    instrument_info.data = dict(wave=wave, bef=syn.units.convert_flux(wave * u.AA, background, FLUXUNIT).value)

    # set the axes to autoscale appropriately 
    flux_plot.y_range.start = 0 
    flux_plot.y_range.end = 1.5*max_val
    sn_plot.y_range.start = 0 
    sn_plot.y_range.end = 1.3*np.max(snr_results.data['sn_upper'])

    print() 
    print()
    print(instrument)

    snr_compute.label = "--------"
    return snr_results, spectrum_template

def recalculate_snr(event):
    """
    The trick here is that Bokeh only synchronizes the calls at the end of a function, so
    if I want to change the button to "Please wait..." and THEN have it calculate, I have
    to make this call, and have this call fire off another callback with add_next_tick_callback.

    Parameters
    ----------
    newvalues : _type_
        _description_
    """
    global run_compute
    if run_compute:
        snr_compute.label = "Please Wait..."
        curdoc().add_next_tick_callback(partial(update_data))
    run_compute = False

snr_compute = Button(label="Calculate", button_type="primary")
# Can't set up the callback here because we need to define its callback (recalculate_exptime) first.
snr_compute.on_click(recalculate_snr)

def unlock_calcbutton(attrname, old, new):
    global run_compute
    snr_compute.label = "Compute"
    run_compute = True

class source_widget():

    def __init__(self):
        self.template = Select(title="Template Spectrum", value="QSO", options=list(spectra_library.keys()), width=200)
        self.template.on_change("value", self.template_callback)

        self.redshift = Slider(title="Redshift", value=0.0, start=0., end=3.0, step=0.05, width=200)
        self.redshift.on_change("value", unlock_calcbutton)

        self.stellar_magnitude = Slider(title="AB Magnitude", value=21., start=5., end=30.0, step=0.1, width=150)
        self.stellar_magnitude.on_change("value", unlock_calcbutton)

        self.renormband = Select(title="Normalization Band", value="GALEX FUV", options=list(NORMALIZATION_BANDS.keys()), width=120)
        self.renormband.on_change("value", unlock_calcbutton)

        self.renorm = Checkbox(label="Renormalize Spectrum", active=True)
        self.renorm.on_change("active", self.renorm_callback)

        self.bb_temperature = Slider(title="Temperature [K]", value=10000., start=2000., end=70000.0, step=100., width=200)
        self.bb_temperature.on_change("value", unlock_calcbutton)
        self.bb_temperature.visible = False

        self.phoenix_metal = Slider(title="Metallicity (solar)", value=0., start=-4., end=0.5, step=0.1, sizing_mode="stretch_width")
        self.phoenix_metal.on_change("value", unlock_calcbutton)
        self.phoenix_metal.visible = False

        self.phoenix_logg = Slider(title="Log(g) (solar)", value=4., start=0., end=5.5, step=0.1, sizing_mode="stretch_width")
        self.phoenix_logg.on_change("value", unlock_calcbutton)
        self.phoenix_logg.visible = False

        self.upload = FileInput(accept=[".txt", ".csv", ".ascii", ".fit", ".fits", ".asdf"], title="Upload a Spectrum (.txt or FITS format, 10 MiB max)", directory=False, multiple=False, stylesheets=[INPUT_STYLESHEET]) # 1. list allowed extensions
        self.upload.on_change("filename", self.process_spectrum)
        self.warning = Div(text="<span style='color:darkgray'><p>No Warning</p></span")

    def process_spectrum(self, attr, old, new):
        global sources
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

            if True:
                try:
                    spectrum = load_synfits({"file": [f"../uploaded/{filename}"], "descs": "uploaded"})

                    spectra_library[input_filename] = spectrum
                    for source in sources: # add to all the sources' lists
                        if input_filename not in self.template.options:
                            source.template.options.append(input_filename)
                    self.template.value = input_filename
                    os.remove(f"../uploaded/{filename}") # don't clutter the upload directory
                    unlock_calcbutton(None, None, None)
                    self.warning.text = "<span style='color:darkgray'><p>No Warning</p></span"
                except Exception as err:
                    #print(exc)
                    self.warning.text = f"<span style='color:red'> {err} </span>"
        else:
            self.warning.text = "<span style='color:yellow'>File too large</span>"

    def template_callback(self, attr, old, new):
        print(attr, old, new)
        self.renormband.value = [key for key, value in NORMALIZATION_BANDS.items() if value == spectra_library[new].band][0]
        if "Blackbody" in new:
            self.bb_temperature.visible = True
            self.phoenix_metal.visible = False
            self.phoenix_logg.visible = False
        elif "Phoenix" in new:
            self.bb_temperature.visible = True
            self.phoenix_metal.visible = True
            self.phoenix_logg.visible = True
        else:
            self.bb_temperature.visible = False
            self.phoenix_metal.visible = False
            self.phoenix_logg.visible = False
        unlock_calcbutton(attr, old, new)

    def renorm_callback(self, attr, old, new):
        if new:
            self.stellar_magnitude.visible = True
            self.renormband.visible = True
        else:
            self.stellar_magnitude.visible = False
            self.renormband.visible = False
        unlock_calcbutton(attr, old, new)

def add_source_callback(event):
    global source_num
    global sources
    global flux_plot
    # create the new widget
    new_source_widget = source_widget()
    starparam = row(children=[new_source_widget.phoenix_metal, new_source_widget.phoenix_logg], width_policy = "fit")
    magnitude = row(children=[new_source_widget.stellar_magnitude, new_source_widget.renormband])
    sources.append(new_source_widget)
    source_num += 1
    new_source = column(children=[new_source_widget.template, new_source_widget.redshift, new_source_widget.renorm, magnitude,
                                  new_source_widget.bb_temperature, starparam, new_source_widget.upload, new_source_widget.warning], 
                                  sizing_mode='fixed', max_width=300, width=250, height=360)
    print("Column Source", new_source)
    source_panel = TabPanel(child=new_source, title=f"Src {source_num}")

    # add the plot
    spectrum_template.append(ColumnDataSource(data={}))

    for spectrum in spectrum_template:
        flux_plot.line('w', 'f', source=spectrum, line_width=3, line_color=FLUX_COLOR, line_alpha=0.7, legend_label='Source Flux')
        flux_plot.line('wave', 'bef', source=instrument_info, line_width=3, line_color=BG_COLOR, line_alpha=0.7, legend_label='Background')
    source_inputs.tabs.append(source_panel)
    unlock_calcbutton(None, None, None)

def initialize_setup():
    global hwo
    global instrument
    global exp
    global spectrum_template
    global snr_results
    global instrument_info

    add_source_callback(None)

    update_data()


initialize_setup()

for spectrum in spectrum_template:
    flux_plot.line('w', 'f', source=spectrum, line_width=3, line_color=FLUX_COLOR, line_alpha=0.7, legend_label='Source Flux')
flux_plot.line('w', 'bef', source=instrument_info, line_width=3, line_color=BG_COLOR, line_alpha=0.9, legend_label='Background')

hover = HoverTool(point_policy="snap_to_data", 
        tooltips="""
        <div>
            <div>
                <span style="font-size: 15px; font-weight: bold; color: #696">Wave = </span>
                <span style="font-size: 17px; font-weight: bold; color: #696">@wave</span>
            </div>
            <div>
                <span style="font-size: 15px; font-weight: bold; color: #696">S/N = </span>
                <span style="font-size: 15px; font-weight: bold; color: #696;">@snr</span>
            </div>
        </div>
        """
    )
box1 = VArea(x="w" , y1="sn_upper", y2="sn_lower", fill_color=SNR_COLOR, fill_alpha=0.5)
sn_plot.add_tools(hover)
pts1 = sn_plot.scatter("wave", "snr", source=snr_results_all, fill_color=SNR_COLOR, line_color=SNR_COLOR, size=1)
sn_plot.line('w', 'sn_upper', source=snr_results, line_width=3, line_color="white", line_dash="solid", line_alpha=0.9, legend_label=f'Equivalent collecting area of a {APERTURE_UPPER.to_value(u.m)}m circular mirror')
sn_plot.line('w', 'sn_lower', source=snr_results, line_width=3, line_color="white", line_dash="dashed", line_alpha=0.9, legend_label=f'Equivalent collecting area of a {APERTURE_LOWER.to_value(u.m)}m circular mirror')
sn_plot.xaxis.axis_label = 'Wavelength [Angstrom]'
sn_plot.yaxis.axis_label = 'S/N per pixel'

sn_plot.add_glyph(snr_results, box1)
sn_plot.hover.renderers = [pts1]
sn_plot.legend.title = ""
sn_plot.legend.background_fill_color = "#4f4f4f"
sn_plot.legend.label_text_color = "#cfcfcf"

grating.on_change('value', unlock_calcbutton)

# fake source for managing callbacks 
source = ColumnDataSource(data=dict(value=[]))
source.on_change('data', unlock_calcbutton)


add_source = Button(label="Add Source", button_type="success")
add_source.on_click(add_source_callback)

# aperture_callback = CustomJS(args=dict(source=source), code="""
#     source.data = { value: [cb_obj.value] }
# """)
# aperture.on_change('value', unlock_calcbutton)

exptime_callback = CustomJS(args=dict(source=source), code="""
    source.data = { value: [cb_obj.value] }
""")
exptime.on_change('value', unlock_calcbutton)


exposure_inputs = column(children=[exptime, grating])
if MULTISOURCE:
    control_widgets = column(exposure_inputs, add_source, snr_compute, warning_panel, hr, source_inputs) 
else:
    control_widgets = column(exposure_inputs, snr_compute, warning_panel, hr, source_inputs) 
control_panel = TabPanel(child=control_widgets, title="Inputs")
exposure_inputs = Tabs(tabs=[control_panel, help_panel], width=300)

snr_panel = TabPanel(child=sn_plot, title="SNR")
flux_panel = TabPanel(child=flux_plot, title="Flux")
plot_panel = Tabs(tabs=[snr_panel, flux_panel])

row1 = row(children=[exposure_inputs, plot_panel])

doc = curdoc()
doc.add_root(row1)
doc.title = PAGE_TITLE
