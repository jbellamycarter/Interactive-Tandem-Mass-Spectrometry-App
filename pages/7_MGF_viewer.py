## INTERACTIVE PARAMETER EXPLORER ##
"""
This script is used for the visualisation of Mass Spectrometry (MS) parameters. 
It imports the necessary libraries, defines functions for peak detection, centroid calculation, 
averages spectra, interpolates collision induced dissociation energy, retrieves fragments and includes 
functionalities to load and process mzML data. 
"""
import streamlit as st
import numpy as np
import requests
import io
from bokeh.models import ColumnDataSource, LabelSet, HoverTool, Range1d
from bokeh.plotting import figure
from streamlit_bokeh import streamlit_bokeh
from pyteomics import mgf, mass, parser
from scipy import signal


## FUNCTIONS ##

def peak_detection(spectrum, threshold=5, prominence=0.8, width=2, distance=4, centroid=False):
    # Calculates relative intensity threshold for peak detection
    relative_threshold = spectrum['intensity array'].max() * (threshold / 100)
    if centroid:
        # For the centroid mode: Indices where the intensity exceeds the relative threshold are returned 
        peaks = np.where(spectrum['intensity array'] > relative_threshold)[0]
        return peaks
    else:
        # For non-centroid mode: scipy's find_peak for detection of peaks with specified propperties is used
        peaks, properties = signal.find_peaks(
            spectrum['intensity array'], 
            width=width,
            height=relative_threshold, 
            distance=distance,
            prominence=prominence
            )
        return peaks, properties

def get_centroid(spectrum, peaks, properties):
    # Initialises array to hold centroid values
    _centroids = np.zeros_like(peaks, dtype='float32')
    # Iterates over each peak detected 
    for i, peak in enumerate(peaks):
        # Retrieves right and left indices of peak's range from the dictionary: properties
        left_ip = int(properties['left_ips'][i])
        right_ip = int(properties['right_ips'][i])
        peak_range = range(left_ip, right_ip + 1)
        
        mz_value_range = spectrum['m/z array'][peak_range]
        intensity_range = spectrum['intensity array'][peak_range]

        # Calculates centroid as the weighted average of m/z values based on intensity 
        _centroids[i] = np.sum(mz_value_range * intensity_range) / np.sum(intensity_range)

    return _centroids


# Standard amino acid masses with additional modifications for specific post-translational modifications 
aa_mass = mass.std_aa_mass
aa_mass['p'] = 79.966331  # phosphorylation (STY)
aa_mass['ox'] = 15.994915  # oxidation (MW)
aa_mass['d'] = 0.984016  # deamidation (NQ)
aa_mass['am'] = -0.984016  # amidation (C-term)

def get_fragments(sequence, selected_charge_state, peaks_data, ion_types=('b', 'y')):
    fragments = []
    _sequence = parser.parse(sequence) 

    if parser.is_term_mod(_sequence[0]):
        n_term = _sequence.pop(0)
        _sequence[0] = n_term + _sequence[0]
    
    if parser.is_term_mod(_sequence[-1]):
        c_term = _sequence.pop(-1)
        _sequence[-1] = _sequence[-1] + c_term

    pep_length = len(_sequence)
    print(f"Length of Peptide: {pep_length}")

    # Defines neutral losses which occur during fragmentation
    neutral_losses = {
        '': 0, 
        '-H2O': -18.01528, 
        '-NH3': -17.02655
    }

    def is_in_peaks_data(mass):
        tolerance = 0.2
        _diffs = np.abs(np.array(peaks_data) - mass)
        if _diffs.any():
            _idx = np.argmin(_diffs)
            if _diffs[_idx] <= tolerance:
                return peaks_data[_idx]
        return False

    # Iterate over each position in peptide sequence for fragment generation 
    for pos in range(1, pep_length):
        for ion_type in ion_types:
       
            # Determine sequence for fragmentation based on ion type (N-terminal or C-terminal)
            if ion_type[0] in ('a', 'b', 'c'):
                seq = ''.join(_sequence[:pos])
            elif ion_type[0] in ('x', 'y', 'z'):
                seq = ''.join(_sequence[-pos:])
            
            # Fragments generated for each charge state
            for charge in range(1, selected_charge_state + 1):
                for loss, mass_diff in neutral_losses.items():
                    # Calculate fragment mass with potential neutral loss
                    _mass = mass.fast_mass2(seq, ion_type=ion_type, charge=charge, aa_mass=aa_mass) + (mass_diff / charge)  

                    # Determine ion label based on ion type and neutral loss and charge state 
                    ion_label = ion_type + str(pos) + loss + "+"*charge  

                    # Check if calculated mass is close to any observed peaks
                    if is_in_peaks_data(_mass):
                            fragments.append({'sequence': seq, 'ion': ion_label, 'm/z': _mass, 'type': ion_type, 'peak_mass': is_in_peaks_data(_mass)})
                            print(f"Annotated fragment: {ion_label}, m/z: {_mass}")

    # Handle precursor ion annotation
    for charge in range(1, selected_charge_state + 1):
        for loss, mass_diff in neutral_losses.items():
            # Calculate fragment mass with potential neutral loss
            seq = ''.join(_sequence)
            _mass = mass.fast_mass2(seq, ion_type="M", charge=charge, aa_mass=aa_mass) +  (mass_diff / charge)

            # Determine ion label based on ion type and neutral loss
            ion_label = "M" + loss + "+"*charge
            print('here now')
            print(_mass)
            if is_in_peaks_data(_mass):
                    print('try me')
                    fragments.append({'sequence': seq, 'ion': ion_label, 'm/z': _mass, 'type': "M", 'peak_mass': is_in_peaks_data(_mass)})
                    print(f"Annotated fragment: {ion_label}, m/z: {_mass}")
        
    return fragments
    
# Allows user to use own data 
@st.cache_data
def load_mgf(raw_file):
    reader = mgf.read(raw_file, use_index=True)
    scan_energy_list = {}
    reader.reset()
    scan_titles = [spectrum["params"].get("title") for spectrum in reader]
    
    return reader, scan_titles

## APP LAYOUT ##

# Set up the configuration for the Streamlit app 
st.set_page_config(page_title="MGF Viewer", 
                   layout="wide", 
                   menu_items={'about': "This application is a parameter explorer for mzML mass spectrometry data. Written by Kiah Slater and Dr Jedd Bellamy-Carter; data generated by Mitch Jones. Loughborough University."})

st.sidebar.title("MGF Viewer")
st.sidebar.markdown("This is an interactive parameter explorer for tandem mass spectrometry data stored in .mgf data format")

## SIDEBAR LAYOUT ##

## TAB LAYOUT ##

# Creates tabs in the Streamlit app for displaying the spectrum and instructions 
spectrum_tab = st.tabs(["Spectrum", "Instructions"])[0]

# Streamlit layout for displaying the spectrum tab 
with spectrum_tab: 

    mgf_file = st.file_uploader("Select a file", type = ['mgf'], key="rawfile", help="Select an mgf file to explore.")

    if mgf_file is not None:
        reader, scan_titles = load_mgf(mgf_file)

    if mgf_file is not None:

        st.markdown("### Choose a peptide analyte")

        scan_filter = st.selectbox("Select a spectrum", scan_titles, help="Filter scans by spectrum description.")

        selected_scan = reader[scan_filter]

        # Initialise the plot labels variables to True
        labels_on = True 
        label_ions = True
         
        # Plot spectrum function
        def plot_spectrum(selected_scan, labels_on, label_ions):
            # Create a Bokeh figure for the plot 
            _spectrum_plot = figure(
                y_axis_label='intensity',
                x_axis_label='m/z',
                tools='pan,box_zoom,xbox_zoom,wheel_zoom,reset,save',
                active_drag='xbox_zoom',
                height=250,
                height_policy='fixed'
            )
            # Format the y-axis and x-axis on the plot 
            _spectrum_plot.left[0].formatter.use_scientific = True
            _spectrum_plot.left[0].formatter.power_limit_high = 0
            _spectrum_plot.left[0].formatter.precision = 1
            _spectrum_plot.y_range.start = 0

            #_spectrum_plot.line(selected_scan['m/z array'], selected_scan['intensity array'], line_width=1.5, color='black')
            _spectrum_plot.segment(x0=selected_scan['m/z array'], y0=[0] * len(selected_scan['m/z array']), x1=selected_scan['m/z array'], y1=selected_scan['intensity array'])

            """
            # Peak detection and centroid calculation
            _peaks, _properties = peak_detection(selected_scan, threshold=label_threshold, centroid=False)
            _peak_centroids = get_centroid(selected_scan, _peaks, _properties)

            # Create ColumnDataSource for peaks
            peaks_data = {
                'x': selected_scan['m/z array'][_peaks],
                'y': selected_scan['intensity array'][_peaks],
                'cent': ["%.2f" % x for x in _peak_centroids]
            }
            peaks_source = ColumnDataSource(data=peaks_data if _peaks.size > 0 else {'x': [], 'y': [], 'cent': []})
            r = _spectrum_plot.circle('x', 'y', size=6, source=peaks_source, color='skyblue', alpha=0.6)

            # Configures hover tool 
            hover_tool = HoverTool(tooltips=[
                ("m/z", "@x{0.00}"),
                ("intensity", "@y{0.00}"),
                ("centroid", "@cent{0.00}")
            ], renderers=[r])
            _spectrum_plot.add_tools(hover_tool)

            # Conditionally add labels if labels_on is True
            if labels_on:
                labels = LabelSet(x='x', 
                                    y='y',  
                                    source=peaks_source, 
                                    text='cent',
                                    text_font_size='8pt', 
                                    text_color='black')
                _spectrum_plot.add_layout(labels)
            
            # Conditionally annotate spectrum with theoretical fragments if label_ions is True
            if label_ions:
                    charge_state_cleaned = int(selected_charge_state.rstrip('+'))  # Remove '+' and convert charge state to integer

                    fragments = get_fragments(peptide_options[selected_peptide]['sequence'], charge_state_cleaned, _peak_centroids)
                    print(fragments)
                        
                    # Annotate the spectrum with theoretical fragments
                    ions_data = {
                        'x': [frag['m/z'] for frag in fragments],
                        'y': [selected_scan['intensity array'][np.argmin(np.abs(selected_scan['m/z array'] - frag['peak_mass']))] for frag in fragments],
                        'ion_type': [frag['ion'] for frag in fragments]
                    }
                    ions_source = ColumnDataSource(data=ions_data)

                    ion_labels = LabelSet(x='x', 
                                            y='y', 
                                            source=ions_source, 
                                            text='ion_type', 
                                            text_font_size='8pt', 
                                            text_color='blue', 
                                            y_offset=10,
                                            x_offset=1.5)
                    _spectrum_plot.add_layout(ion_labels)   
            """
            return _spectrum_plot

        _spectrum_plot = plot_spectrum(selected_scan, labels_on, label_ions)
        streamlit_bokeh(_spectrum_plot, use_container_width=True)