import tkinter as tk
from tkinter import *
from tkinter import ttk, messagebox, filedialog
from PIL import Image, ImageTk
import sys
import queue
import os
import webbrowser
import json
import threading #To prevent window freezing when ThoMas runs
from multiprocessing import Process
import time

import workflow_common as wfc
import main
from GetAnc_credentials import GetAnc_credentials

path_CODE_HOME = os.path.dirname(__file__)
saved_settings_file = os.path.join(path_CODE_HOME, 'saved_settings.json')

class ThreadSafeTextRedirector:
    '''TODO'''
    def __init__(self, text_widget):
        self.text_widget = text_widget
        self.queue = queue.Queue()
        self.text_widget.after(100, self.process_queue)

    def write(self, message):
        self.queue.put(message)

    def flush(self):
        pass

    def process_queue(self):
        while not self.queue.empty():
            msg = self.queue.get_nowait()
            self._safe_write(msg)
        self.text_widget.after(100, self.process_queue)

    def _safe_write(self, message):
        self.text_widget.config(state=tk.NORMAL)
        self.text_widget.insert(tk.END, message)
        self.text_widget.see(tk.END)
        self.text_widget.config(state=tk.NORMAL)

class ConfigEditor:
    """ The ConfigEditor class is used to create and manage the GUI for the ThoMaS tool."""
    def __init__(self, root):
        self.root = root
        self.root.title("ThoMaS: A Tool for satellite-to-field OC Matchups") #Setting window title
        self.root.geometry("1000x600")
        # self.root = root
        # root.protocol("WM_DELETE_WINDOW", self.on_close)

        #self.root.resizable(False, False)
        self.main = main.ThoMaS_main

        self.config_data = {
            "global": {"SetID": "", "path_output": "", "overwrite":"", "credentials_EUMETSAT": "", "credentials_NASA": ""},
            "workflow":{"workflow": ""},
            "insitu": {"insitu_data2OCDBfile": "", "insitu_input": "", "insitu_satellite_time_tolerance_seconds": "", "insitu_getAncillary": "", "insitu_BRDF": "","AERONETOC_pathNative": "", "AERONETOC_dateStart": "", "AERONETOC_dateEnd": "","AERONETOC_dataLevel": "","AERONETOC_station": ""},
            "satellite": {"satellite_source": "","satellite_path-to-SatData": "","satellite_collections":"",  "satellite_platforms": "","satellite_levels": "", "satellite_resolutions": "", "satellite_BRDF": "", "satellite_download_option": ""},
            "minifiles": {"minifiles_winSize": ""},
            "EDB": {"EDB_protocols_L1": "","EDB_protocols_L2": "", "EDB_winSizes": ""},
            "MDB": {"MDB_time-interpolation": "","MDB_stats_MonteCarlo": "", "MDB_stats_plots": "", "MDB_matchup_by_matchup_plots": "", "MDB_stats_protocol": ""}
        }
        self.path_output_configfile_entry = None  #Initialize instance variable for path_output_configfile entry
        self.setID_configfile_entry = None
        self.overwrite_entry = None
        self.workflow_entry = None # Initialize instance variable for ThoMaS steps
        # User-friendly labels
        self.labels = {
            "path_output": "Select folder where the results will be stored",
            "SetID": "Give a name to your match-up set",
            "overwrite": "Overwrite outputs from previous runs\n- except satellite products and minifiles",
            "credentials_EUMETSAT": "EUMETSAT Data Store login",
            "credentials_NASA": "NASA Earthaccess Data login",
            "insitu_data2OCDBfile": "Select in situ data source",
            "insitu_input": "Select input SeaBASS/OCDB file (not needed if online source selected)",
            "insitu_satellite_time_tolerance_seconds": "Max. time difference with satellite acquisition",
            "insitu_getAncillary": "Concurrent ancillary information from ECMWF (not recommended)",
            "insitu_BRDF": "Apply correction for bidirectionality (BRDF)",
            "AERONETOC_pathNative": "AERONET-OC in native format at",
            "AERONETOC_dateStart": "AERONET-OC start date (e.g. 2024-01-01T00:00:00)",
            "AERONETOC_dateEnd": "AERONET-OC end date (e.g. 2024-02-01T12:00:00)",
            "AERONETOC_dataLevel": "AERONET-OC data level",
            "AERONETOC_station": "AERONET-OC station",
            "satellite_path-to-SatData": "Store/locate satellite data at",
            "satellite_source": "Satellite data source",
            "satellite_collections": "Satellite collections",
            "satellite_levels": "Processing levels",
            "satellite_platforms": "Satellite platforms",
            "satellite_resolutions": "Satellite Resolution",
            "satellite_BRDF": "Apply correction for bidirectionality (BRDF)",
            "satellite_download_option": "Download option",
            "workflow": "Steps to perform",
            "minifiles_winSize": "Select minifile window size. This is NOT the 'extraction window' from which statistics are derived. The extraction window is defined in the step EDB. Minifile window size should be larger than or equal to the selected extraction window size(s)",
            "EDB_protocols_L1": "Select extraction protocol (L1)",
            "EDB_protocols_L2": "Select extraction protocol (L2)",
            "EDB_winSizes": "Extraction window (or 'macropixel') sizes, from where statistics will be derived. Should be less than or equal to the minifile window size defined in step minifiles",
            "MDB_time-interpolation": "Select satellite-to-insitu match-up temporal pairing",
            "MDB_stats_MonteCarlo": "Propagate uncertainties w/ M. Carlo (1: NO, 100: YES)",
            "MDB_stats_plots": "Match-up statistics and plots",
            "MDB_matchup_by_matchup_plots": "Individual match-up plots",
            "MDB_stats_protocol": "Match-up recommended statistics"
        }

        # Set the style of the GUI
        style = ttk.Style()
        style.theme_use('alt') # Other themes: alt, default, classic, clam
        style.configure('TButton', foreground='black', width=20, borderwidth=1, focusthickness=3,
                        focuscolor='none')

        # Set the background color for the root window and notebook tabs
        root.configure(background='#f0f0f0')  # Light grey
        style.configure('TNotebook', background='#f0f0f0')  # Match notebook background
        style.configure('TNotebook.Tab', background='#f0f0f0')  # Match tab background
        style.configure('TFrame', background='#f0f0f0')  # Match frame background
        style.configure('TLabel', background='#f0f0f0')  # Match label background

        # Set background for other widget types
        style.configure('TCheckbutton', background='#f0f0f0')
        style.configure('TRadiobutton', background='#f0f0f0')
        style.configure('TLabel', background='#f0f0f0')

        #####Creating main frame################

        # Create a frame for the header
        self.header_frame = ttk.Frame(root)
        self.header_frame.pack(side=tk.TOP, fill=tk.X, padx=0, pady=0)  # Fill horizontally

        self.load_header_image() # Load the header image

        # Create main frame inside the root window

        main_frame = ttk.Frame(root)
        main_frame.pack(expand=1, fill="both", padx=10, pady=0)

        # Create a notebook (tabs)
        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(expand=True, fill="both")

        # Explanations for each section
        self.section_explanations = {
            "global": "ThoMaS is a toolkit to create matchups of bio-geophysical insitu data with satellite ocean colour products. It is originally designed for matchups with Sentinel-3 OLCI (S3/OLCI) operational products from the EUMETSAT Data Store, but also supports other missions/processors, such as MODIS-Aqua and PACE-OCI processed with l2gen.",
            "workflow": "Define which steps you wish to execute in your run (see following tabs).",
            "insitu":"Step description: Select insitu data in SeaBASS/OCDB format. ThoMaS will apply several transformations to make insitu comparable to satellite data (e.g. unit matching, spectral matching, BRDF correction) and ingest the results in a netCDF4 file, IDB (In situ Data Base).",
            "satellite":"Step description: Download the L1B and/or L2 satellite products (or list those available on disk) matching spatially-temporally your insitu data.",
            "minifiles":"Step description: Minifiles are extracted from the satellite products. Minfiles are satellite products sliced in horizontal dimensions, centred at the desired (in situ) location and converted to a standard format (files are grouped/unnested into a single netCDF4 file per image).",
            "EDB":"Step description. Stack minifiles in a single netCDF4 (Extraction Data Base, EDB). ThoMaS will apply transformations to satellite data to make it comparable to in situ (e.g. scale/unit conversion, BRDF correction). This step includes calculating statistics (stored in EDB netCDF4 and CSV) over the extraction window following an extraction protocol.",
            "MDB":"Step description. Combine insitu (IDB) and satellite (EDB) information indexed into insitu-satellite matchup pairs, optionally apply time interpolation, calculate matchup statistics, and store into standard MDB (Matchup Data Base) netCDF4 and CSV files. Plot match-up results (spectra, scatter plots, individual match-up RGBs, flag prevalence plots, etc.)."
        }

        # Validation command for allowing numerical input only
        self.validate_command = self.root.register(self.only_numeric_input)

        self.tabs = {} # Create tabs for each section
        self.entries = {}  # Initialize entries attribute
        self.load_defaults()

        #Creating tabs based on config_data
        for section, options in self.config_data.items():
            tab = ttk.Frame(self.notebook)
            tab_label = (
                "General Settings" if section == "global" else
                "ThoMaS Steps" if section == 'workflow' else
                "Extraction Data Base (EDB)" if section == "EDB" else
                "Matchup Data Base (MDB)" if section == "MDB" else
                section.capitalize()
                )
            self.notebook.add(tab, text=tab_label)
            self.tabs[section] = tab


            # Create a scrollable frame for the tab
            self.create_scrollable_frame(tab, section, options)

        # Add a label to show the status of ThoMaS message
        self.status_label = ttk.Label(self.root, text="ThoMaS ready to run",relief="sunken", anchor="w", foreground="black")
        self.status_label.pack(side=tk.BOTTOM, fill=tk.X, padx=5, pady=5)

        button_frame0 = ttk.Frame(root)
        button_frame0.pack(side="bottom", fill="y", padx=5, pady=5)

        # Run ThoMaS Button
        self.run_button=ttk.Button(button_frame0, text="Run ThoMaS", command=self.run_ThoMaS)
        self.run_button.pack(side="left", padx=5)

        # Stop ThoMaS Button
        self.stop_button=ttk.Button(button_frame0, text="Stop ThoMaS", state='disabled', command=self.stop_ThoMaS)
        self.stop_button.pack(side="left", padx=5)

        # Settings buttons
        button_frame = ttk.Frame(root)
        button_frame.pack(side="left", fill="y",padx=5, pady=5)

        # Save Button
        ttk.Button(button_frame, text="Save settings", command=self.save, padding=0).grid(row=0, column=0, sticky="ew")
        # Reset Settings Button
        ttk.Button(button_frame, text="Reset settings", command=self.load_defaults_button, padding=0).grid(row=1, column=0, sticky="ew")

        # Reset Settings Button
        ttk.Button(button_frame, text="Load settings", command=self.load_config, padding=0).grid(row=2, column=0, sticky="ew")

        # Add a text widget to display terminal output and errors
        self.output_text = tk.Text(root, height=10, wrap='word', state='disabled')
        self.output_text.pack(side=tk.BOTTOM, fill=tk.X, padx=5, pady=5)

        # # Redirect stdout and stderr
        self.redirector = ThreadSafeTextRedirector(self.output_text)
        sys.stdout = self.redirector
        sys.stderr = self.redirector

    def validate_float(self, new_value):
        '''TODO'''
        if new_value == "":
            return True
        try:
            float(new_value)
            return new_value.count('.') <= 1
        except ValueError:
            return False

    def create_scrollable_frame(self, parent, section, options):
        """ Function to create a scrollable frame within a parent container."""
        # Create a container frame for the canvas and scrollbars
        container = ttk.Frame(parent)
        container.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        # Create a canvas widget inside the container
        canvas = tk.Canvas(container)
        canvas.grid(row=0, column=0, sticky='nsew')

        # Add vertical and horizontal scrollbars to the container
        v_scrollbar = ttk.Scrollbar(container, orient='vertical', command=canvas.yview)
        v_scrollbar.grid(row=0, column=3, sticky='ns')

        h_scrollbar = ttk.Scrollbar(container, orient='horizontal', command=canvas.xview)
        h_scrollbar.grid(row=1, column=0, sticky='ew')

        # Configure the canvas to use the scrollbars
        canvas.configure(yscrollcommand=v_scrollbar.set, xscrollcommand=h_scrollbar.set,background='#f0f0f0')


        # Create a frame inside the canvas to hold the widgets
        scrollable_frame = ttk.Frame(canvas)

        # Create a window inside the canvas to contain the frame
        canvas.create_window((0, 0), window=scrollable_frame, anchor='nw')

        # Populate the scrollable frame with widgets
        self.populate_tab(section, options, scrollable_frame)

        # Update the scrollbar  of the canvas when the size of the scrollable frame changes
        scrollable_frame.bind(
            "<Configure>",
            lambda e: self.update_scroll_region(canvas, scrollable_frame)
        )

        # Configure grid row and column weights for the container to expand
        container.grid_rowconfigure(0, weight=1)
        container.grid_columnconfigure(0, weight=1)

        # Bind mouse wheel scrolling to the canvas (for Windows and Mac)
        scrollable_frame.bind("<Enter>", lambda e: self._bind_mouse_wheel(canvas))
        scrollable_frame.bind("<Leave>", lambda e: self._unbind_mouse_wheel(canvas))

    def update_scroll_region(self, canvas, scrollable_frame):
        """ Update the scrollbar region of the canvas based on the scrollable frame size. """
        # Get the size of the scrollable frame and update the canvas scroll region
        canvas.configure(scrollregion=canvas.bbox("all"))

    def _bind_mouse_wheel(self, canvas):
        """ Bind mouse wheel events to the canvas for scrolling. """
        canvas.bind_all("<MouseWheel>", lambda e: self._on_mouse_wheel(canvas, e))

    def _unbind_mouse_wheel(self, canvas):
        """ Unbind mouse wheel events when the mouse leaves the scrollable area. """
        canvas.unbind_all("<MouseWheel>")

    def _on_mouse_wheel(self, canvas, event):
        """ Handle mouse wheel scrolling. """
        canvas.yview_scroll(-1 * (event.delta // 120), "units")

    def load_config(self):
        file_path = filedialog.askopenfilenames(title='Select config file',
                                               initialdir=os.path.dirname(os.path.abspath(__file__)),
                                               multiple=False,
                                               filetypes=[("Config file", "*.ini")])
        if file_path:
            self.update_saved_settings(file_path[0])
            self.load_defaults()

    def load_defaults_button(self):
        """Load default settings from the default settings file."""
        self.default_settings = self.load_default_settings(os.path.join(path_CODE_HOME,'config_defaults.json'))
        # If there was no create_scrollable_frame this would work
        # Repopulate the tabs with the default settings
        # for section, options in self.config_data.items():
        #     tab = self.tabs.get(section)
        #     if tab:
        #         self.populate_tab(section, options, tab)
        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                for widget in tab.winfo_children():
                    widget.destroy()
                self.create_scrollable_frame(tab, section, options)

    def load_defaults(self):
        """Load default settings from the saved config file if available, otherwise from the default settings file."""
        with open(saved_settings_file, 'r') as file:
            saved_settings = json.load(file)
            config_path = saved_settings.get('path_to_saved_config_file', '')

            if config_path and os.path.exists(config_path):
                self.default_settings = wfc.config2options(config_path, import_defaults=True, overwrite_options=True)
            else:
                self.default_settings = self.load_default_settings(os.path.join(path_CODE_HOME,'config_defaults.json'))

        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                for widget in tab.winfo_children():
                    widget.destroy()
                self.create_scrollable_frame(tab, section, options)

    def load_default_settings(self, filename):
        """Load default settings from config_defaults JSON file."""
        default_settings = {}
        try:
            with open(filename, 'r') as file:
                default_settings = json.load(file)
                print("Settings have been set to default.")
        except FileNotFoundError:
            print(f"File '{filename}' not found.")
        except json.JSONDecodeError:
            print(f"Error decoding JSON from '{filename}'.")

        # If there was no create_scrollable_frame this would work
        # Repopulate the tabs with default settings
        # for section, options in self.config_data.items():
        #     tab = self.tabs.get(section)
        #     if tab:
        #         self.populate_tab(section, options, tab)
        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                for widget in tab.winfo_children():
                    widget.destroy()
                self.create_scrollable_frame(tab, section, options)
        return default_settings

    def load_config_file(self, filepath):
        """Load configuration settings from the specified INI file."""
        config_settings = {}
        try:
            with open(filepath, 'r') as file:
                for line in file:
                    if line.strip() and not line.startswith('['):
                        key, value = line.strip().split(': ', 1)
                        config_settings[key] = value
            print("Loaded config file settings:", config_settings)  # Debug statement
        except FileNotFoundError:
            print(f"Config file '{filepath}' not found.")
        return config_settings

    def load_header_image(self):
        """This function loads a header image from a file and displays it in the GUI,
        if the image can't be loaded, an error message is shown."""
        try:
            # Load the image
            self.header_image = Image.open(os.path.join(path_CODE_HOME,"ThoMaS_header_image.png"))

            # Create a label for the image
            self.header_label = ttk.Label(self.header_frame)
            self.header_label.pack(side=tk.TOP, fill=tk.X, padx=10, pady=0)

            # Bind the resize event to update the header image
            self.header_frame.bind("<Configure>", self.update_header_image)

            # Initial update of the header image
            self.update_header_image()
        except Exception as e:
            messagebox.showerror("Error", f"Failed to load header image: {str(e)}")

    def update_header_image(self, event=None):
        """This function updates the header image when the header frame is resized.
         It resizes the image to fit the current width of the header frame while maintaining a fixed height."""
        try:
            # Get the current width of the header frame
            frame_width = self.header_frame.winfo_width()
            # Resize the image to fit the frame width while maintaining a fixed height
            header_image_resized = self.header_image.resize((frame_width, 100), Image.Resampling.LANCZOS)
            # Update the image on the label
            self.header_photo = ImageTk.PhotoImage(header_image_resized)
            self.header_label.configure(image=self.header_photo)
            self.header_label.image = self.header_photo  # Keep a reference to avoid garbage collection
        except Exception as e:
            messagebox.showerror("Error", f"Failed to update header image: {str(e)}")

    def select_insitu_source(self,*args):
        """Function that manages the enabling and disabling AERONET-OC widgets based on the user's selection in the
         insitu_Data2OCDBfile combobox."""

        # Access the value of the 'insitu_data2OCDBfile' combobox
        combobox = self.entries.get(('insitu', 'insitu_data2OCDBfile'))
        if combobox:
            choice = combobox.get()  # Get the choice from the combobox

            # Define the state based on the choice
            state = 'normal' if choice == 'On disk' else 'disabled'

            self.insitu_input.config(state=state)

            state = 'normal' if choice == 'AERONET-OC' else 'disabled'

            self.AERONETOC_pathNative.config(state=state)
            self.AERONETOC_dateStart.config(state=state)
            self.AERONETOC_dateEnd.config(state=state)
            self.AERONETOC_level15.config(state=state)
            self.AERONETOC_level20.config(state=state)
            self.AERONETOC_station.config(state=state)


    # Disable the matchup-by-matchup plots raddiobutton
    def select_MbyM_plots_disable(self):
        self.entries[('MDB', 'MDB_matchup_by_matchup_plots')].set('False')
        self.MbyM_yes.config(state='disabled')
        self.MbyM_no.config(state='disabled')

    # Enable the matchup-by-matchup plots raddiobutton
    def select_MbyM_plots_enable(self):
        self.MbyM_yes.config(state='normal')
        self.MbyM_no.config(state='normal')

    def populate_tab(self, section, options, tab):
        """This function populates a given tab with widgets based on the provided section and options.
         It dynamically creates and places labels, entries, checkboxes, and other widgets in a grid layout."""

        row_idx = 0 # Keep track of the current row in the grid layout where the next widget will be placed

        # Add explanation text
        explanation = self.section_explanations.get(section, "")
        ttk.Label(tab, text=explanation, wraplength=500).grid(column=0, row=row_idx, columnspan=3, sticky=tk.W, padx=10, pady=10)

        self.time_units_options = ['seconds', 'minutes', 'hours', 'days']

        self.satellite_platform_options = ['S3A', 'S3B', 'Aqua', 'Suomi-NPP', 'NOAA-20', 'PACE', 'HawkEye1']

        self.insitu_source =  {'AERONET-OC':'AERONETOC','On disk':'None'}
        self.satellite_source = {'Download':'online','On disk':'local'}

        self.edb_protocols_L2_options = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict','SVC_VIS_PP_newUniform']
        self.edb_protocols_L1_OLCI = ['noOutliers_noScreening','test_protocol_L1']
        self.edb_protocols_L2_OLCI = ['EUMETSAT_standard_L2', 'Zibordi']
        self.edb_protocols_L2_AquaMODIS = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict']

        self.edb_protocols_L2_NOAA_VIIRS_SeaHawk = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict','SVC_VIS_PP_newUniform']


        self.edb_protocols_L1_options = ['noOutliers_noScreening','test_protocol_L1']

        self.mdb_time_interpolation_options = ['noTimeInterp','insitu2satellite_NN', 'satellite2insitu_NN']

        self.mdb_protocol_options = ['EUMETSAT_standard_L2', 'None']

        self.aeronetoc_station_options = ['AAOT','Abu_Al_Bukhoosh','ARIAKE_TOWER','Bahia_Blanca',
                                          'Banana_River','Bari_Waterfront', 'Blyth_NOAH',
                                          'Casablanca_Platform', 'Chesapeake_Bay', 'COVE_SEAPRISM',
                                          'Gageocho_Station', 'Galata_Platform','Gloria','Gotland',
                                          'GOT_Seaprism','Grizzly_Bay','Gustav_Dalen_Tower','HBOI',
                                          'Helsinki_Lighthouse', 'Ieodo_Station', 'Irbe_Lighthouse',
                                          'KAUST_Campus','Kemigawa_Offshore','Lake_Erie', 'Lake_Okeechobee',
                                          'Lake_Okeechobee_N','LISCO','Lucinda','MVCO','Palgrunden',
                                          'PLOCAN_Tower', 'RdP-EsNM','Sacramento_River','San_Marco_Platform',
                                          'Section-7_Platform','Socheongcho','South_Greenbay','Thornton_C-power',
                                          'USC_SEAPRISM','USC_SEAPRISM_2','Venise','WaveCIS_Site_CSI_6','Zeebrugge-MOW1']

        row_idx += 12
        # Add hyperlink label depending on the section
        if section != "global":
            if section == "workflow":
                link_text = "Need more information about ThoMaS steps? Click here :)"
            else:
                link_text = f"Need more information about the {section} step? Click here :)"

            link_label = ttk.Label(tab, text=link_text, foreground="blue", cursor="hand2")
            link_label.grid(row=row_idx + 100, column=0, sticky=tk.W, padx=5, pady=5)
            link_label.bind("<Button-1>", lambda e, s=section: self.open_hyperlink(s))

        # Iterate through the options to create corresponding labels and widgets
        for key, value in options.items():
            label_text = self.labels.get(key, f"{key}:")
            ttk.Label(tab, text=f"{label_text}:",wraplength=350).grid(column=0, row=row_idx, sticky=tk.W, padx=10, pady=5)
            default_value = self.default_settings.get(key, value)

            if key == "path_output":
                var = tk.StringVar(value=default_value)
                entry = ttk.Entry(tab, width=40,textvariable=var, state='readonly')

                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var

                self.path_output_configfile_entry= entry  # Store the path_output entry for Config file
                ttk.Button(tab, text="Browse", command=lambda e=entry, dirString='ThoMaS run outputs', initialdir=default_value:
                self.browse_folder(e, dirString, initialdir)).grid(column=2, row=row_idx, padx=5, pady=5, sticky='w')

            elif key == "SetID":
                var = tk.StringVar(value=default_value)
                entry = ttk.Entry(tab,width=40, textvariable = var)
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var


            elif key == "workflow":
                work_steps = ["insitu","SatData","minifiles","EDB","MDB"]
                default_steps = default_value.split(', ') if default_value else []

                #Create loop to save the entries for each selection
                for i, work_step in enumerate(work_steps):
                    var = tk.StringVar(value=work_step if work_step in default_steps else "")
                    ttk.Checkbutton(tab, text=work_step, variable=var, onvalue=work_step, offvalue="").grid(column=1+i,
                                                                                                   row=row_idx,
                                                                                                   padx=10, pady=5,
                                                                                                   sticky='w')
                    self.entries[(section, f"{key}_{work_step}")] = var

            elif key == 'overwrite':
                var = tk.StringVar(value=default_value)
                ttk.Checkbutton(tab, text="", variable =var, onvalue ="all_except_SatData_minifiles", offvalue="False").grid(column=1,row=row_idx,sticky="w")
                self.entries[(section, key)] = var

            elif key == 'credentials_EUMETSAT':
                ttk.Button(tab, text="Reset credentials", command=lambda e=entry: self.credentials_EUMETSAT(e)).grid(column=1, row=row_idx,sticky="w")

            elif key == 'credentials_NASA':
                ttk.Button(tab, text="Reset credentials", command=lambda e=entry: self.credentials_NASA(e)).grid(column=1, row=row_idx,sticky="w")

            elif key == "insitu_input":
                var = tk.StringVar(value=default_value)
                entry = ttk.Entry(tab, width=40, textvariable=var, state='readonly')
                entry.grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = var

                try:
                    initialdir = os.path.basename(default_value)
                    assert(len(initialdir)>0)
                except:
                    initialdir = os.path.dirname(__file__)

                initial_state = 'normal' if str(self.default_settings['insitu_data2OCDBfile']) == 'None' else 'disabled'

                self.insitu_input = ttk.Button(tab, text="Choose File(s)", state=initial_state, command=lambda e= entry, initialdir=initialdir: self.browse_file(e,initialdir))
                self.insitu_input.grid(column=2, row=row_idx, padx=5, pady=5,sticky="w")

            elif key == "insitu_satellite_time_tolerance_seconds":

                var = tk.StringVar(value=default_value)
                self.entries[(section, key)] = var

                vdigit = (self.root.register(self.validate_float), '%P')

                self.time_tolerance = ttk.Entry(tab,width=40, textvariable = var, validate='key', validatecommand=vdigit)
                self.time_tolerance.grid(column=1, row=row_idx, padx=10, pady=5,sticky='w')

                self.time_units = ttk.Combobox(tab, values=self.time_units_options,state='readonly')
                self.time_units.set('seconds')
                self.time_units.grid(column=2, row=row_idx, padx=10, pady=5, sticky="w")

            elif key == "insitu_getAncillary":
                var = tk.StringVar(value=str(default_value))

                ttk.Radiobutton(tab, text="Yes", variable=var, value="True" , state="disabled").grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="No" , variable=var, value="False").grid(column=2, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = var

            elif key == "insitu_BRDF":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="M02 (Morel, Antoine and Gentili 2002)", variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="L11 (Lee et al. 2011)", variable=var, value="L11").grid(column=2, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="O25 (Pitarch et al. 2025) [beta]", variable=var, value="O23").grid(column=3, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="not_defined").grid(column=4, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = var
            elif key == 'insitu_data2OCDBfile':
                self.combobox_insitu_data2OCDBfile = ttk.Combobox(tab, values=list(self.insitu_source.keys()),state='readonly')

                insitu_source_reversed = {v: k for k, v in self.insitu_source.items()}
                if default_value not in insitu_source_reversed: # e.g. if loading a file that does not contain an insitu section
                    insitu_source_reversed[default_value] = 'On disk'

                self.combobox_insitu_data2OCDBfile.set(value=insitu_source_reversed[default_value])  # Set the default value
                self.combobox_insitu_data2OCDBfile.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.combobox_insitu_data2OCDBfile.bind("<<ComboboxSelected>>", self.select_insitu_source)
                self.entries[(section, key)] = self.combobox_insitu_data2OCDBfile

                # self.v = tk.StringVar(value='AERONET-OC')
                # self.v.trace_add('write', self.select_insitu_source)


            elif key == 'AERONETOC_pathNative':

                var = tk.StringVar(value=default_value)
                entry = ttk.Entry(tab, width=40, textvariable=var,state='readonly')
                entry.grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")

                self.entries[(section, key)] = var

                # Setup Browse Button widget
                initial_state = 'normal' if self.default_settings['insitu_data2OCDBfile'] == 'AERONETOC' else 'disabled'
                self.AERONETOC_pathNative = ttk.Button(tab, text="Browse", state=initial_state,
                                                       command=lambda e=entry, dirString='AERONET-OC in native format', initialdir=default_value: self.browse_folder(e, dirString, initialdir))
                self.AERONETOC_pathNative.grid(column=2, row=row_idx, padx=5, pady=5, sticky='w')


            elif key == 'AERONETOC_dateStart':
                var = tk.StringVar(value=default_value)
                self.entries[(section, key)] = var

                initial_state = 'normal' if self.default_settings['insitu_data2OCDBfile'] == 'AERONETOC' else 'disabled'

                self.AERONETOC_dateStart = ttk.Entry(tab,width=40, textvariable = var, state=initial_state)
                self.AERONETOC_dateStart.grid(column=1, row=row_idx, padx=10, pady=5,sticky='w')

            elif key == 'AERONETOC_dateEnd':
                var = tk.StringVar(value=default_value)
                self.entries[(section, key)] = var

                initial_state = 'normal' if self.default_settings['insitu_data2OCDBfile'] == 'AERONETOC' else 'disabled'

                self.AERONETOC_dateEnd = ttk.Entry(tab,width=40, textvariable = var, state=initial_state)
                self.AERONETOC_dateEnd.grid(column=1, row=row_idx, padx=10, pady=5,sticky='w')

            elif key == 'AERONETOC_dataLevel':
                var = tk.StringVar(value=str(default_value))
                self.entries[(section, key)] = var

                initial_state = 'normal' if self.default_settings['insitu_data2OCDBfile'] == 'AERONETOC' else 'disabled'

                self.AERONETOC_level15 = ttk.Radiobutton(tab, text="1.5", variable=var, value="1.5", state=initial_state)
                self.AERONETOC_level20 = ttk.Radiobutton(tab, text="2", variable=var, value="2", state=initial_state)

                self.AERONETOC_level15.grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                self.AERONETOC_level20.grid(column=2, row=row_idx, padx=10, pady=5, sticky='w')


            elif key == 'AERONETOC_station':
                initial_state = 'normal' if self.default_settings['insitu_data2OCDBfile'] == 'AERONETOC' else 'disabled'
                self.AERONETOC_station = ttk.Combobox(tab,values=self.aeronetoc_station_options,state=initial_state)

                if default_value not in self.aeronetoc_station_options:
                    default_value_station = "Choose AERONET-OC station"
                else:
                    default_value_station = default_value

                self.AERONETOC_station.set(default_value_station)  # Set the default value
                self.AERONETOC_station.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = self.AERONETOC_station
            elif key == "satellite_path-to-SatData":
                var = tk.StringVar(value=default_value)

                entry = ttk.Entry(tab, width=40,textvariable=var ,state='readonly')
                entry.grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = var

                ttk.Button(tab, text="Browse", command=lambda e=entry, dirString='satellite products', initialdir=default_value:
                self.browse_folder(e, dirString, initialdir)).grid(column=2, row=row_idx, padx=5, pady=5, sticky='w')
            elif key == "satellite_source":
                combobox = ttk.Combobox(tab, values=list(self.satellite_source.keys()))

                satellite_source_reversed = {v:k for k,v in self.satellite_source.items()}
                if default_value not in satellite_source_reversed: # e.g. EUMETSATdataStore
                    satellite_source_reversed[default_value] = 'Download'
                combobox.set(value=satellite_source_reversed[default_value])  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "satellite_collections":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="Operational", variable=var, value="operational").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="Reprocessed", variable=var, value="reprocessed", state="disabled").grid(column=2, row=row_idx, padx=10, pady=5, sticky ="w")
                self.entries[(section, key)] = var
            elif key == "satellite_levels":
                levels = ['L1', 'L2']
                default_levels = default_value.split(', ') if default_value else []

                for i, level in enumerate(levels):
                    var = tk.StringVar(value=level if level in default_levels else "")

                    #var = tk.StringVar(value=default_value)
                    ttk.Checkbutton(tab, text=level, variable=var, onvalue=level, offvalue="").grid(column=i + 1,
                                                                                                    row=row_idx,
                                                                                                    padx=10, pady=5,
                                                                                                    sticky='w')
                    self.entries[(section, f"{key}_{level}")] = var
            elif key == "satellite_platforms":
                platforms = ['S3A', 'S3B', 'Aqua', 'Suomi-NPP', 'NOAA-20', 'PACE', 'SeaHawk1']
                default_platforms = default_value.split(', ') if default_value else []
                for i, platform in enumerate(platforms):
                    var = tk.StringVar(value=platform if platform in default_platforms else "")
                    ttk.Checkbutton(tab, text=platform, variable =var, onvalue =platform, offvalue="").grid(column=i+1,
                                                                                                    row=row_idx,
                                                                                                    sticky="w")
                    self.entries[(section, f"{key}_{platform}")] = var

            elif key == "satellite_resolutions":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="Full Resolution", variable=var, value="FR").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="Reduced Resolution", variable=var, value="RR").grid(column=2, row=row_idx, padx=10, pady=5, sticky ='w')
                self.entries[(section, key)] = var
            elif key == "satellite_BRDF":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="M02 (Morel, Antoine and Gentili 2002)", variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="L11 (Lee et al. 2011)", variable=var, value="L11").grid(column=2, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="O25 (Pitarch et al. 2025) [beta]", variable=var, value="O23").grid(column=3, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="not_defined").grid(column=4, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = var
            elif key == "satellite_download_option":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="Standard", variable=var, value="standard").grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Delete after Extraction (EUM. only)", variable=var, value="download_extract_delete").grid(column=2, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Only list matching images", variable=var, value="list_only").grid(column=3, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "minifiles_winSize":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="3x3", variable=var, value="3").grid(column=1, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                ttk.Radiobutton(tab, text="5x5", variable=var, value="5").grid(column=2, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                ttk.Radiobutton(tab, text="7x7", variable=var, value="7").grid(column=3, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                ttk.Radiobutton(tab, text="9x9", variable=var, value="9").grid(column=4, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "EDB_winSizes":
                edb_win_Sizes = ["1","3","5","7"]
                default_edb_windows_sizes = default_value.split(', ') if default_value else []
                for i, edb_win_Sizes in enumerate(edb_win_Sizes):
                    var = tk.StringVar(value=edb_win_Sizes if edb_win_Sizes in default_edb_windows_sizes else "")
                    ttk.Checkbutton(tab, text=edb_win_Sizes + "x" + edb_win_Sizes, variable=var, onvalue=edb_win_Sizes,
                                    offvalue="").grid(column=1 + i,
                                                      row=row_idx,
                                                      padx=10, pady=5,
                                                      sticky='w')
                    self.entries[(section, f"{key}_{edb_win_Sizes}")] = var
            elif key == "EDB_protocols_L2":
                combobox = ttk.Combobox(tab, values=self.edb_protocols_L2_options)
                combobox.set(value=default_value)
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "EDB_protocols_L1":
                combobox = ttk.Combobox(tab, values=self.edb_protocols_L1_options)
                combobox.set(value=default_value)
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_time-interpolation":
                combobox = ttk.Combobox(tab, values=self.mdb_time_interpolation_options)
                combobox.set(default_value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_stats_protocol":
                combobox = ttk.Combobox(tab, values=self.mdb_protocol_options)
                combobox.set(default_value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_stats_plots":
                var = tk.StringVar(value=str(default_value))
                ttk.Radiobutton(tab, text="Yes", variable=var, value="True", command=self.select_MbyM_plots_enable).grid(column=1, row=row_idx,padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="No", variable=var,value="False", command=self.select_MbyM_plots_disable).grid(column=2, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
            elif key == "MDB_matchup_by_matchup_plots":
                var = tk.StringVar(value=str(default_value))
                initial_state = 'disabled' if str(self.default_settings['MDB_stats_plots']) == 'False' else 'normal'
                self.MbyM_yes = ttk.Radiobutton(tab, text="Yes", variable=var, value="True", state=initial_state)
                self.MbyM_yes.grid(column=1, row=row_idx,padx=10, pady=5, sticky='w')
                self.MbyM_no = ttk.Radiobutton(tab, text="No", variable=var, value="False", state=initial_state)
                self.MbyM_no.grid(column=2, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
            elif key == "MDB_stats_MonteCarlo":
                entry = ttk.Entry(tab, width=40,validate="key", validatecommand=(self.validate_command, '%P'))
                entry.insert(0, default_value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = entry
            else:
                entry = ttk.Entry(tab, width=40)
                entry.insert(0, value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = entry

            row_idx += 1

    def browse_folder(self, entry, dirString, initialdir):
        folder_path = filedialog.askdirectory(title='Choose directory to store %s' % dirString,
                                              initialdir=initialdir)
        if folder_path:
            entry.config(state='normal')
            entry.delete(0, tk.END)
            entry.insert(0, folder_path)
            entry.config(state='readonly')


    def browse_file(self, entry, initialdir):
        file_path = filedialog.askopenfilenames(title='Select in situ input file(s)',
                                               initialdir=initialdir,
                                               multiple=True,
                                               filetypes=[("SeaBass files", "*.sb"),("CSV files", "*.csv")])
        if file_path:
            file_path = ', '.join(list(file_path))
            entry.config(state='normal')
            entry.delete(0, tk.END)
            entry.insert(0, file_path)
            entry.config(state='readonly')

    def credentials_EUMETSAT(self, entry):
        GetAnc_credentials.erase_user_credentials('EUMETSATdataStore',PyQT_or_Tk='Tk')
        if not GetAnc_credentials.credentials_stored('EUMETSATdataStore'):
            GetAnc_credentials.credentialsWindow('EUMETSATdataStore',PyQT_or_Tk='Tk')

    def credentials_NASA(self, entry):
        GetAnc_credentials.erase_user_credentials('NASA_OBPG',PyQT_or_Tk='Tk')
        if not GetAnc_credentials.credentials_stored('NASA_OBPG'):
            GetAnc_credentials.credentialsWindow('NASA_OBPG',PyQT_or_Tk='Tk')

    def only_numeric_input(self,P):
        """Function to allow only numerical input"""
        if P.isdigit() or P == "":
            return True
        else:
            return False

    def time_conversion(self, number, unit):
        """Function to convert time units to seconds"""
        if unit == 'seconds':
            return str(round(float(number)))
        elif unit == 'minutes':
            return str(round(float(number) * 60))
        elif unit == 'hours':
            return str(round(float(number) * 3600))
        elif unit == 'days':
            return str(round(float(number) * 86400))
        else:
            raise ValueError(f"Unsupported time unit: {unit}")

        return number

    def open_hyperlink(self, section):
        url_map = {
            "workflow": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README.md",
            "insitu": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_insitu.md?ref_type=heads",
            "satellite": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_SatData.md?ref_type=heads",
            "minifiles": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_minifiles.md?ref_type=heads",
            "EDB": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_EDB.md?ref_type=heads",
            "MDB": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_MDB.md?ref_type=heads"
        }
        url = url_map.get(section, "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README.md")

        print(f"Opening url: {url}")  # Debugging line
        try:
            webbrowser.open(url)
        except Exception as e:
            print(f"Failed to open URL: {e}")


    def save(self):
        """This function saves the current configuration settings into a file (config_file.ini)."""
        self.update_config_data_from_entries()
        current_directory = self.path_output_configfile_entry.get()  # Get the file path from the entry
        setid_entry = self.entries[('global', 'SetID')].get() # Get the SetID from the entry
        overwrite_entry = self.entries[('global', 'overwrite')].get()
        workflow_entry = self.config_data.setdefault("workflow", {})["workflow"] # Get the workflow entry (ThoMaS step)
        if not current_directory:
            messagebox.showerror("Error", "No output directory specified, please select folder!")
            return
        if not setid_entry:
            messagebox.showerror("Error", "No SetID is given, please name the set!")
            return
        if not workflow_entry:
            messagebox.showerror("Error", "No ThoMaS Step is selected, please select at least one!")
            return
        filepath = os.path.join(current_directory, 'config_file.ini')
        save_config(filepath, self.config_data)
        self.update_saved_settings(filepath)
        print("Settings have been saved!")
        print(f"To run ThoMaS from terminal run this command: python main.py -cf {filepath}")

    def update_saved_settings(self, config_path):
        """Update the saved_settings.json file with the new config file path."""
        saved_settings = {}
        if os.path.exists(saved_settings_file):
            try:
                with open(saved_settings_file, 'r') as file:
                    saved_settings = json.load(file)
            except json.JSONDecodeError:
                pass  # If the file is corrupt or empty,overwrite it

        saved_settings['path_to_saved_config_file'] = config_path

        try:
            with open(saved_settings_file, 'w') as file:
                json.dump(saved_settings, file, indent=4)
        except Exception as e:
            messagebox.showerror("Error", f"Failed to update saved settings: {str(e)}")

    def update_config_data_from_entries(self):
        """This function updates the current entries in the configuration data (self.config_data) based on the current values
        from the UI entries (self.entries)."""
        for (section, key), entry in self.entries.items():
            #self.config_data.setdefault(section, {})[key] = entry.get()
            if key == "insitu_satellite_time_tolerance_seconds":

                time_in_seconds = self.time_conversion(self.time_tolerance.get(), self.time_units.get())
                self.config_data.setdefault(section, {})[key] = time_in_seconds
            elif key.startswith("workflow"):
                steps = []
                if self.entries[(section, "workflow_insitu")].get():
                    steps.append("insitu")
                if self.entries[(section, "workflow_SatData")].get():
                    steps.append("SatData")
                if self.entries[(section, "workflow_minifiles")].get():
                    steps.append("minifiles")
                if self.entries[(section, "workflow_EDB")].get():
                    steps.append("EDB")
                if self.entries[(section, "workflow_MDB")].get():
                    steps.append("MDB")
                self.config_data.setdefault(section, {})["workflow"] = ', '.join(steps)
                #self.workflow_entry = self.config_data.setdefault(section, {})["workflow"]
            elif key == 'insitu_input':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "On disk":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    self.config_data.setdefault(section, {})[key] = entry.get()
            elif key == "insitu_data2OCDBfile":
                self.config_data.setdefault(section, {})[key] = self.insitu_source[self.entries[(section, key)].get()]
            elif key == 'AERONETOC_pathNative':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "AERONET-OC":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    AERONETOC_pathNative = self.entries[(section, "AERONETOC_pathNative")].get()
                    # Create SatData subdirectory if AERONETOC_pathNative == path_output
                    if AERONETOC_pathNative == str(self.path_output_configfile_entry.get()):
                        AERONETOC_pathNative = os.path.join(AERONETOC_pathNative,'AERONET_OC_native')
                    self.config_data.setdefault(section, {})[key] = AERONETOC_pathNative
            elif key == 'AERONETOC_dateStart':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "AERONET-OC":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    self.config_data.setdefault(section, {})[key] = entry.get()
            elif key == 'AERONETOC_dateEnd':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "AERONET-OC":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    self.config_data.setdefault(section, {})[key] = entry.get()
            elif key == 'AERONETOC_dataLevel':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "AERONET-OC":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    self.config_data.setdefault(section, {})[key] = entry.get()
            elif key == 'AERONETOC_station':
                if self.entries[('insitu', 'insitu_data2OCDBfile')].get() != "AERONET-OC":
                    self.config_data.setdefault(section, {})[key] = None
                else:
                    if self.entries[(section, "AERONETOC_station")].get() == "Choose AERONET-OC station":
                        self.config_data.setdefault(section, {})[key] = None  #simply don't save anything for this entry
                    else:
                        self.config_data.setdefault(section, {})[key] = entry.get()
            elif key == 'satellite_path-to-SatData':
                pathSatData = self.entries[(section, "satellite_path-to-SatData")].get()
                # Create SatData subdirectory if pathSatData == path_output
                if pathSatData == str(self.path_output_configfile_entry.get()):
                    pathSatData = os.path.join(pathSatData,'SatData')
                self.config_data.setdefault(section, {})[key] = pathSatData
            elif key == "satellite_source":
                self.config_data.setdefault(section, {})[key] = self.satellite_source[self.entries[(section, key)].get()]
            elif key.startswith("satellite_platforms"):
                platforms = []
                S3A_value = self.entries[(section, "satellite_platforms_S3A")].get()
                S3B_value = self.entries[(section, "satellite_platforms_S3B")].get()
                Aqua_value = self.entries[(section, "satellite_platforms_Aqua")].get()
                Suomi_NPP_value = self.entries[(section, "satellite_platforms_Suomi-NPP")].get()
                NOAA_20_value = self.entries[(section, "satellite_platforms_NOAA-20")].get()
                PACE_value = self.entries[(section, "satellite_platforms_PACE")].get()
                SeaHawk1_value = self.entries[(section, "satellite_platforms_SeaHawk1")].get()

                if S3A_value == 'S3A':
                    platforms.append("S3A")
                if S3B_value == 'S3B':
                    platforms.append("S3B")
                if Aqua_value == 'Aqua':
                    platforms.append("Aqua")
                if Suomi_NPP_value == 'Suomi-NPP':
                    platforms.append("Suomi-NPP")
                if NOAA_20_value == 'NOAA-20':
                    platforms.append("NOAA-20")
                if PACE_value == 'PACE':
                    platforms.append("PACE")
                if SeaHawk1_value == 'SeaHawk1':
                    platforms.append("SeaHawk1")
                self.config_data.setdefault(section, {})["satellite_platforms"] = ', '.join(platforms)
            elif key.startswith("satellite_levels"):
                levels = []
                l1_value = self.entries[(section, "satellite_levels_L1")].get()
                l2_value = self.entries[(section, "satellite_levels_L2")].get()
                #print(f"Read values - L1: {l1_value}, L2: {l2_value}")
                if l1_value == 'L1':
                    levels.append("L1")
                if l2_value == 'L2':
                    levels.append("L2")
                self.config_data.setdefault(section, {})["satellite_levels"] = ', '.join(levels)
            elif key.startswith("EDB_winSizes"):
                edb_winSize = []
                EDB_winSizes_1 = self.entries[(section, "EDB_winSizes_1")].get()
                EDB_winSizes_3 = self.entries[(section, "EDB_winSizes_3")].get()
                EDB_winSizes_5 = self.entries[(section, "EDB_winSizes_5")].get()
                EDB_winSizes_7 = self.entries[(section, "EDB_winSizes_7")].get()
                if EDB_winSizes_1 == '1':
                    edb_winSize.append("1")
                if EDB_winSizes_3 == '3':
                    edb_winSize.append("3")
                if EDB_winSizes_5 == '5':
                    edb_winSize.append("5")
                if EDB_winSizes_7 == '7':
                    edb_winSize.append("7")
                self.config_data.setdefault(section, {})["EDB_winSizes"] = ', '.join(edb_winSize)
            elif isinstance(entry, ttk.Entry):
                self.config_data.setdefault(section, {})[key] = entry.get()
            elif isinstance(entry, ttk.Combobox):
                self.config_data.setdefault(section, {})[key] = entry.get()
            elif isinstance(entry, tk.StringVar):
                if entry.get() == '1':
                    out0 = "True"
                elif entry.get() == '0':
                    out0 = "False"
                else:
                    out0 = entry.get()

                self.config_data.setdefault(section, {})[key] = out0

    def update_status(self):
        if self.thread_finished:
            if self.thomas_error:
                self.status_label.config(text="ThoMaS ran with errors. Ready to re-try.")
            else:
                self.status_label.config(text="ThoMaS ran successfully. Ready to run again.")
        else:
            self.root.after(500, self.update_status)


    def run_ThoMaS(self):
        """ This function initiates the ThoMaS process. It first saves the current settings from the GUI,
            validates the output directory, and then runs ThoMaS in a separate thread to avoid freezing the GUI.
            """
        user_input_path = self.path_output_configfile_entry.get()  # Get the file path from the entry
        self.save() # Save the settings currently on the GUI
        if not user_input_path:
            messagebox.showerror("Error", "No output directory specified, please select folder!")
            return
        # Determine the config path
        config_path = os.path.join(user_input_path, 'config_file.ini')
        # Update the status label to indicate the program is running
        self.status_label.config(text="ThoMaS is running...")
        # Run ThoMaS  in a separate thread to avoid window freeze
        self.thomas_error = False
        self.thread_finished = False
        self.thread = threading.Thread(target=self.run_ThoMaS_main, args=(config_path,),daemon=True)
        self.thread.start()
        self.root.after(500, self.update_status)

    def stop_ThoMaS(self):
        self.status_label.config(text="ThoMaS will stop soon... be patient :)")
        wfc.ThoMaS_break_True()
        self.stop_button.config(state='disabled')

    def run_ThoMaS_main(self, config_path):
        self.thread_finished = False
        self.run_button.config(state='disabled')
        self.stop_button.config(state='enabled')
        try:
            main.ThoMaS_main(config_path)
        except Exception as e:
            print(f"An error occurred: {e}")
            self.thomas_error = True
        else:
            self.thomas_error = False
        self.thread_finished = True
        self.run_button.config(state='enabled')
        self.stop_button.config(state='disabled')
        # Update the status label when ThoMaS completes

        # still_not_running = True
        #
        # time.sleep(0.1)




def save_config(filepath, config_data):
    """
        Saves the configuration data to a specified file in INI format.

        Parameters:
        - filepath (str): The file path where the configuration file will be saved.
        - config_data (dict): A dictionary containing the configuration data to be saved.

        The function writes the configuration data to the specified file, organizing it into
        sections and key-value pairs. Only non-empty values are saved. If the save is successful,
        a confirmation message is displayed to the user. If an error occurs during the process,
        an error message is shown.
        """
    try:
        relevant_sections = ['global', 'workflow'] + wfc.splitS(config_data['workflow']['workflow'])
        relevant_sections = [rs if rs != 'SatData' else 'satellite' for rs in relevant_sections]
        with open(filepath, 'w') as file:
            for section, options in config_data.items():
                if section not in relevant_sections:
                    continue
                # Check if there are any options with non-empty values in this section
                if any(value for value in options.values()):
                    file.write(f'[{section}]\n')
                    for key, value in options.items():
                        if value:  # Only save non-empty values
                            file.write(f'{key}: {value}\n')
                    file.write('\n')
        messagebox.showinfo("Setting Saved Successfully", f"Settings saved successfully to {filepath}!")
    except Exception as e:
        messagebox.showerror("Error", f"Failed to save the file: {str(e)}")



def center_window(window, window_width, window_height, offset_x=0, offset_y=0):
    """ Centers the given window on the primary screen with optional offsets.
        Parameters:
        - window: The Tkinter window object to be centered.
        - window_width: The width of the window.
        - window_height: The height of the window.
        - offset_x: Horizontal offset from the center (default is 0).
        - offset_y: Vertical offset from the center (default is 0).
        """
    # Temporarily hide window to adjust its size and position
    window.wm_attributes('-alpha', 0)  # Set window transparency to 0 (fully transparent)
    window.geometry(f"{window_width}x{window_height}+0+0")  # Set geometry with initial position (0, 0)
    window.update_idletasks()  # Ensure all geometry updates are processed

    # Get screen width and height (of primary screen)
    s_width = window.winfo_screenwidth()
    s_height = window.winfo_screenheight()

    # Calculate coordinates to center the window
    x_cordinate = (s_width - window_width) // 2
    y_cordinate = (s_height - window_height) // 2

    # Apply offset and set final window position
    final_x = x_cordinate + offset_x
    final_y = y_cordinate + offset_y

    # Set final geometry and show window
    window.geometry(f"{window_width}x{window_height}+{final_x}+{final_y}")
    window.wm_attributes('-alpha', 1)  # Set window transparency back to 1 (fully opaque)

def gui_main():
    root = tk.Tk()
    root.option_add("*Font", "Helvetica 10")
    center_window(root, 1000, 600)

    app = ConfigEditor(root)
    icon_path = os.path.join(os.path.dirname(__file__),'EUMETSAT_logo.png')
    load_icon = Image.open(icon_path)
    render = ImageTk.PhotoImage(load_icon) # Loads the EUM icon
    root.iconphoto(False, render)
    root.mainloop()
