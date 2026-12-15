import base64
import datetime
import asdf
import yaml
import os
import copy
import numpy as np, astropy.units as u 

from bokeh.plotting import figure
from bokeh.models import ColumnDataSource, HoverTool, Range1d, VArea, Checkbox, InlineStyleSheet
from bokeh.models.callbacks import CustomJS
from bokeh.models.widgets import Slider, Div, Select, FileInput
from bokeh.models.layouts import TabPanel, Tabs
from bokeh.layouts import row, column 
from bokeh.io import curdoc

from syotools.spectra.spec_defaults import syn_spectra_library
from syotools.spectra.utils import load_txtfile, load_synfits
from syotools.models import Telescope, Camera, Source, SourcePhotometricExposure

import hdi_help as h 
import synphot as syn
import stsynphot as stsyn

spectra_library = copy.deepcopy(syn_spectra_library)
# remove the existing blackbody entries
spectra_library = {x: spectra_library[x] for x in spectra_library if "Blackbody" not in x}
# add new ones
spectra_library["Blackbody (set temperature below)"] = spectra_library["Flat (AB)"]
spectra_library["Phoenix Model (set temp, metallicity, and log(g) below)"] = spectra_library["Flat (AB)"]

PAGE_TITLE = "HWO HRI/UVI MOS Imaging ETC"
FLUXUNIT = u.ABmag
APERTURE_UPPER = 10.0 * u.m
APERTURE_LOWER = 6.0 * u.m

INPUT_STYLESHEET = InlineStyleSheet(css=".bk-input { background-color: #343434; }")

source = None
exp = None
inst = None
hwo = None
source1 = ColumnDataSource(data=dict())
source2 = ColumnDataSource(data=dict())
source3 = ColumnDataSource(data=dict())
source4 = ColumnDataSource(data=dict())
sourcea1 = ColumnDataSource(data=dict())
sourcea2 = ColumnDataSource(data=dict())
sourcea3 = ColumnDataSource(data=dict())
sourcea4 = ColumnDataSource(data=dict())
suitable_instruments = {}
template_to_start_with = "Flat (AB)"

warning_box = Div(text="<span style='color:darkgray'><p>None</p></span")
warning_panel = column(Div(text="<span style='color:lightgray'>Warnings and Errors:</span>"), warning_box)


def update_snr(suitable_instruments, exptime):
    global source
    global exp
    global instrument
    global hwo
    snrs_upper = []
    snrs_lower = []
    snrs = []
    pivots = []
    waves = []
    names = []
    allnames = []
    
    for instrument_name in suitable_instruments:
        bands = suitable_instruments[instrument_name]
        instrument = hwo.instruments[instrument_name]
        bands = sorted(bands, key=lambda x: instrument.configuration["bands"][x]["effective_wavelength"])

        snr_upper = []
        snr_lower = []
        snr = []
        pivotwave = []
        wave = []
        name = []
        allname = []
        instrument.add_exposure(exp)
        exp.source = source
        exp.exptime = exptime
        warnings = ""
        for band_name in bands:
            band = instrument.configuration["bands"][band_name]
            hwo.effective_diameter = APERTURE_UPPER
            try:
                print("Band", band_name)
                exp.calculate_snr(custom_band=band_name)
                pivotwave.append(band["effective_wavelength"].value)
                snr_upper.append(exp.snr[0].value)
                snr.append(exp.snr[0].value)
                wave.append(band["effective_wavelength"].value)
                name.append(band_name)
                allname.append(band_name)
            except (syn.exceptions.DisjointError, syn.exceptions.SynphotError) as err:
                warnings = f"<p style='color:red;'>{err}</p>"
                pivotwave.append(band["effective_wavelength"].value)
                snr_upper.append(0)
                snr.append(0)
                wave.append(band["effective_wavelength"].value)
                name.append(band_name)
                allname.append(band_name)
            hwo.effective_diameter = APERTURE_LOWER
            try:
                print("Band", band_name)
                exp.calculate_snr(custom_band=band_name)
                snr_lower.append(exp.snr[0].value)
                snr.append(exp.snr[0].value)
                wave.append(band["effective_wavelength"].value)
                allname.append(band_name)
            except (syn.exceptions.DisjointError, syn.exceptions.SynphotError) as err:
                warnings = f"<p style='color:red;'>{err}</p>"
                snr_lower.append(0)
                snr.append(0)
                wave.append(band["effective_wavelength"].value)
                allname.append(band_name)


        snrs_upper.append(np.asarray(snr_upper))
        snrs_lower.append(np.asarray(snr_lower))
        snrs.append(np.asarray(snr))
        waves.append(np.asarray(wave))
        pivots.append(np.asarray(pivotwave))
        names.append(np.asarray(name))
        allnames.append(np.asarray(allname))

    return snrs, waves, allnames, snrs_upper, snrs_lower, pivots, names, warnings

def flatten(arr):
    # https://realpython.com/python-flatten-list/
    return [item for row in arr for item in row]

def initialize_setup():
    global source
    global exp
    global hwo

    global source1
    global source2
    global source3
    global source4
    global sourcea1
    global sourcea2
    global sourcea3
    global sourcea4
    global suitable_instruments


    hwo = Telescope() 
    hwo.set_from_hwome('EAC5')
    suitable_instruments, suitable_bands = hwo.find_instrument_with(kind="filter")

    source = Source()

    exp = SourcePhotometricExposure()

initialize_setup()

hover = HoverTool(point_policy="snap_to_data", 
        tooltips="""
        <div>
            <div>
                <span style="font-size: 17px; font-weight: bold; color: #696">@allnames</span>
            </div>
            <div>
                <span style="font-size: 15px; font-weight: bold; color: #696">S/N = </span>
                <span style="font-size: 15px; font-weight: bold; color: #696;">@snr</span>
            </div>
        </div>
        """
    )

snr_plot = figure(height=400, width=700, tools="crosshair,pan,reset,save,box_zoom,wheel_zoom",
              x_range=[1200, 23000], y_range=[0, 40], border_fill_color='black', toolbar_location='right')
snr_plot.x_range = Range1d(1000, 23000, bounds=(1200, 23000)) 
snr_plot.add_tools(hover)
snr_plot.yaxis.axis_label = 'Signal to Noise Ratio'
snr_plot.xaxis.axis_label = 'Wavelength [Angstrom]'

box1 = VArea(x="x" , y1="upper", y2="lower", fill_color="blue", fill_alpha=0.5) 
snr_plot.line('x', 'upper', source=source1, legend_label=f'Equivalent collecting area of a {APERTURE_UPPER.to_value(u.m)}m circular mirror', line_color="white", line_dash="solid", line_width=3, line_alpha=1.0) 
snr_plot.line('x', 'lower', source=source1, legend_label=f'Equivalent collecting area of a {APERTURE_LOWER.to_value(u.m)}m circular mirror', line_color="white", line_dash="dashed", line_width=3, line_alpha=1.0) 
pts1 = snr_plot.scatter('wave', 'snr', source=sourcea1, fill_color='blue', line_color="blue", size=8)
box2 = VArea(x="x" , y1="upper", y2="lower", fill_color='orange', fill_alpha=0.5)
snr_plot.line('x', 'upper', source=source2, line_dash="solid", line_color="white", line_width=3, line_alpha=1.0) 
snr_plot.line('x', 'lower', source=source2, line_dash="dashed", line_color="white", line_width=3, line_alpha=1.0) 
pts2 = snr_plot.scatter('wave', 'snr', source=sourcea2, fill_color='orange', line_color="orange", size=8)
box3 = VArea(x="x" , y1="upper", y2="lower", fill_color='red', fill_alpha=0.5)
snr_plot.line('x', 'upper', source=source3, line_dash="solid", line_color="white", line_width=3, line_alpha=1.0) 
snr_plot.line('x', 'lower', source=source3, line_dash="dashed", line_color="white", line_width=3, line_alpha=1.0) 
pts3 = snr_plot.scatter('wave', 'snr', source=sourcea3, fill_color='red', line_color='red', size=8)
box4 = VArea(x="x" , y1="upper", y2="lower",  fill_color='green', fill_alpha=0.5)
snr_plot.line('x', 'upper', source=source4, line_dash="solid", line_color="white", line_width=3, line_alpha=1.0) 
snr_plot.line('x', 'lower', source=source4, line_dash="dashed", line_color="white", line_width=3, line_alpha=1.0) 
pts4 = snr_plot.scatter('wave', 'snr', source=sourcea4, fill_color='green', line_color="green", size=8)
hover.renderers = [pts1, pts2, pts3, pts4]
snr_plot.legend.title = ""
snr_plot.legend.background_fill_color = "#4f4f4f"
snr_plot.legend.label_text_color = "#cfcfcf"

snr_plot.add_glyph(source1, box1)
snr_plot.add_glyph(source2, box2)
snr_plot.add_glyph(source3, box3)
snr_plot.add_glyph(source4, box4)

#source = spectra_library[template_to_start_with]
flux_converted = syn.units.convert_flux(source.sed.waveset, source.sed(source.sed.waveset), FLUXUNIT)

spectrum_template = ColumnDataSource(data=dict(w=source.sed.waveset.value, 
                                               f=flux_converted.value))

sed_plot = figure(height=400, width=700,tools="crosshair,pan,reset,save,box_zoom,wheel_zoom",
              x_range=[800, 24000], y_range=[35, 21], border_fill_color='black', toolbar_location='right')
sed_plot.x_range = Range1d(800, 24000, bounds=(800, 24000)) 
sed_plot.yaxis.axis_label = 'AB Magnitude'
sed_plot.xaxis.axis_label = 'Wavelength [Angstrom]'
sed_plot.line('w','f',line_color='orange', line_width=3, source=spectrum_template, line_alpha=1.0)  

def update_data(attrname, old, new):
    global source
    print("You have chosen template ", template.value)

    source.set_sed(template.value, stellar_magnitude.value, 0., 0., library=spectra_library, renorm=renorm.active)

    if ('Blackbody' in template.value):      #<---- update the blackbody curve here. 
       wave = np.linspace(100,30000,300) << u.Angstrom
       bb = syn.spectrum.SourceSpectrum(syn.models.BlackBody1D, temperature=bb_temperature.value)
       bb.z = redshift.value
       source.sed = syn.spectrum.SourceSpectrum(syn.models.Empirical1D, points=wave, lookup_table=bb(wave))
       source.renorm_band = "galex,fuv"
    if ('Phoenix' in template.value):
        wave = np.linspace(100,30000,300) << u.Angstrom
        temp = bb_temperature.value
        metal = phoenix_metal.value
        logg = phoenix_logg.value
        try:
            phoenix = stsyn.grid_to_spec('phoenix', temp, metal, logg)
        except stsyn.exceptions.ParameterOutOfBounds as err:
            spectrum_template.data = dict(w=wave, f=np.zeros_like(wave.value))
            source1.data = dict(w=[0.1], sn = [0], desc=[""]) 
            source2.data = dict(w=[0.3], sn = [0], desc=[""]) 
            source3.data = dict(w=[0.8], sn = [0], desc=[""]) 
            source4.data = dict(w=[1.2], sn = [0], desc=[""]) 
            warning_box.text = f"<span style='color:red'> {err} </span>"
            return source1, source2, source3, source4
        except ValueError as err:
            spectrum_template.data = dict(w=wave, f=np.zeros_like(wave.value))
            source1.data = dict(w=[0.1], sn = [0], desc=[""]) 
            source2.data = dict(w=[0.3], sn = [0], desc=[""]) 
            source3.data = dict(w=[0.8], sn = [0], desc=[""]) 
            source4.data = dict(w=[1.2], sn = [0], desc=[""]) 
            warning_box.text = f"<span style='color:red'>log(g) value not in file (original error: {err})</span>"
            return source1, source2, source3, source4
        phoenix.z = redshift.value
        source.sed = phoenix
        source.renorm_band = "galex,fuv"

    normalization_band = stsyn.band(source.renorm_band)
    # only renormalize if the renorm checkbox is checked.
    if renorm.active:
        source.sed.normalize(stellar_magnitude.value * u.ABmag, normalization_band) 
        print('Renorming to ', stellar_magnitude.value) 
    print('SED Waveunits: ', source.sed.waveset.unit)
    print('SED Fluxunits: ', source.sed(source.sed.waveset).unit)

    flux_converted = syn.units.convert_flux(source.sed.waveset, source.sed(source.sed.waveset), FLUXUNIT)

    spectrum_template.data = {'w': source.sed.waveset.value, 'f': flux_converted.value}    

    snrs, waves, allnames, snrs_upper, snrs_lower, pivots, names, warnings = update_snr(suitable_instruments, [exptime.value] * u.hr) 
    warning_box.text=warnings

    source1.data = dict(x=pivots[0], upper=snrs_upper[0], lower=snrs_lower[0], desc=names[0]) 
    source2.data = dict(x=pivots[1], upper=snrs_upper[1], lower=snrs_lower[1], desc=names[1]) 
    source3.data = dict(x=pivots[2], upper=snrs_upper[2], lower=snrs_lower[2], desc=names[2])
    source4.data = dict(x=pivots[3], upper=snrs_upper[3], lower=snrs_lower[3], desc=names[3])
    sourcea1.data = dict(wave=waves[0], snr=snrs[0], allnames=allnames[0])
    sourcea2.data = dict(wave=waves[1], snr=snrs[1], allnames=allnames[1])
    sourcea3.data = dict(wave=waves[2], snr=snrs[2], allnames=allnames[2])
    sourcea4.data = dict(wave=waves[3], snr=snrs[3], allnames=allnames[3])

    snr_plot.y_range.start = 0
    try:
        snr_plot.y_range.end = 1.3*np.max([np.max(flatten(snrs_upper)),5.]) 
    except ValueError:
        pass

    sed_plot.y_range.start = np.max(flux_converted.value)+5.
    sed_plot.y_range.end = np.min(flux_converted.value)-5.

    text = 'Normalized to ' + str(stellar_magnitude.value) + ' in the ' + str(spectra_library[template.value].band) + ' band'
    sed_plot.title.text = text
    warning_box.text = "<span style='color:darkgray'><p>None</p></span"

    return source1, source2, source3, source4, sourcea1, sourcea2, sourcea3, sourcea4

# fake source for managing callbacks 
callhandler = ColumnDataSource(data=dict(value=[]))
callhandler.on_change('data', update_data)

aperture = Slider(title="Aperture (meters)", value=7.0, start=6.0, end=8.0, step=0.1, tags=[4,5,6,6], width=250) 
aperture_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
aperture.js_on_change('value_throttled', aperture_callback) 

exptime = Slider(title="Exptime (hours)", value=1., start=0.1, end=20.0, step=0.1, width=250) 
exptime_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
exptime.js_on_change("value_throttled", exptime_callback) 

redshift = Slider(title="Redshift", value=0.0, start=0., end=3.0, step=0.05, width=200)
redshift_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
redshift.js_on_change("value_throttled", redshift_callback) 

renorm = Checkbox(label="Renormalize Spectrum", active=True)
def renorm_callback(attr, old, new):
    if new:
        stellar_magnitude.visible = True
    else:
        stellar_magnitude.visible = False
    update_data(False, False, False)
renorm.on_change("active", renorm_callback)

stellar_magnitude = Slider(title="Magnitude (AB)", value=30.0, start=5.0, end=35., step=0.1, width=250) 
magnitude_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
stellar_magnitude.js_on_change("value_throttled", magnitude_callback) 

bb_temperature = Slider(title="Temperature [K]", value=10000., start=2000., end=70000.0, step=100., width=200)
temperature_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
bb_temperature.js_on_change("value_throttled", temperature_callback)
bb_temperature.visible = False

phoenix_metal = Slider(title="Metallicity (solar)", value=0., start=-4., end=0.5, step=0.1, sizing_mode="stretch_width")
metallicity_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
phoenix_metal.js_on_change("value_throttled", metallicity_callback)
phoenix_metal.visible = False

phoenix_logg = Slider(title="Log(g) (solar)", value=4., start=0., end=5.5, step=0.1, sizing_mode="stretch_width")
logg_callback = CustomJS(args=dict(callhandler=callhandler), code="""
    callhandler.data = { value: [cb_obj.value] }
""")
phoenix_logg.js_on_change("value_throttled", logg_callback)
phoenix_logg.visible = False

template = Select(title="Template Spectrum", value="Flat (AB)", options=list(spectra_library.keys()), width=250) 
def template_callback(attr, old, new):
    print(attr, old, new)
    if "Blackbody" in new:
        bb_temperature.visible = True
        phoenix_metal.visible = False
        phoenix_logg.visible = False
    elif "Phoenix" in new:
        bb_temperature.visible = True
        phoenix_metal.visible = True
        phoenix_logg.visible = True
    else:
        bb_temperature.visible = False
        phoenix_metal.visible = False
        phoenix_logg.visible = False
template.on_change("value", template_callback)

upload = FileInput(accept=[".txt", ".csv", ".ascii", ".fit", ".fits", ".asdf"], title="Upload a Spectrum (.txt or FITS format, 10 MiB max)", directory=False, multiple=False, stylesheets=[INPUT_STYLESHEET]) # 1. list allowed extensions

def process_spectrum(attr, old, new):
    global template
    global spectra_library
    spectrumhex = upload.value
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
            spectrum = load_synfits({"file": [f"../uploaded/{filename}"], "descs": "uploaded"})

            spectra_library[input_filename] = spectrum
            if input_filename not in template.options:
                template.options.append(input_filename)
            template.value = input_filename
            os.remove(f"../uploaded/{filename}") # don't clutter the upload directory
            update_data("","","")
        except Exception as err:
            warning_box.text = f"<span style='color:red'> {err} </span>"
    else:
        warning_box.text = "<span style='color:yellow'>File too large</span>"

upload.on_change("filename", process_spectrum)


for w in [template]:
    w.on_change('value', update_data)

update_data(False, False, False)

starparam = row(children=[phoenix_metal, phoenix_logg], width_policy = "fit")
controls = column(children=[exptime, template, redshift, renorm, stellar_magnitude, bb_temperature, starparam, upload, warning_panel], sizing_mode='fixed', max_width=300, width=300, height=600) 
controls_tab = TabPanel(child=controls, title='Controls')
info_tab = TabPanel(child=Div(text = h.help()), title='Info')
inputs = Tabs(tabs=[ controls_tab, info_tab], width=300) 
plots = Tabs(tabs=[ TabPanel(child=snr_plot, title='SNR'), TabPanel(child=sed_plot, title='SED') ]) 

doc = curdoc()
doc.add_root(row(children=[inputs, plots])) 
doc.add_root(callhandler) 
doc.add_root(source1)
doc.title = PAGE_TITLE
