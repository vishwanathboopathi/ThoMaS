import tkinter as tk
from tkinter import *
from tkinter import ttk, messagebox, filedialog
from PIL import Image, ImageTk
import sys
import os
import webbrowser
import main
import json
import threading #To prevent window freezing when ThoMas runs

class TextRedirector:
    def __init__(self, text_widget):
        self.text_widget = text_widget

    def write(self, message):
        self.text_widget.config(state=tk.NORMAL)
        self.text_widget.insert(tk.END, message)
        self.text_widget.see(tk.END)
        self.text_widget.config(state=tk.DISABLED)

    def flush(self):
        pass

class ConfigEditor:

    def __init__(self, master):
        self.master = master
        self.master.title("ThoMaS: the Tool to generate Matchups of OC products") #Setting window title
        self.root = root
        #self.master.resizable(False, False)
        self.main = main.ThoMaS_main
        self.config_data = {
            "global": {"path_output": "", "SetID": ""},
            "workflow":{"workflow": ""},
            "insitu": {"insitu_input": "", "insitu_satelliteTimeToleranceSeconds": "", "insitu_getAncillary": "", "insitu_BRDF": ""},
            "satellite": {"satellite_path-to-SatData": "","satellite_source": "","satellite_collections":"",  "satellite_platforms": "","satellite_levels": "", "satellite_resolutions": "", "satellite_BRDF": "", "satellite_download_option": ""},
            "minifiles": {"minifiles_winSize": ""},
            "EDB": {"EDB_protocols_L1": "","EDB_protocols_L2": "", "EDB_winSizes": ""},
            "MDB": {"MDB_time-interpolation": "","MDB_stats_MonteCarlo": "", "MDB_stats_plots": "", "MDB_stats_protocol": ""}
        }
        self.path_output_configfile_entry = None  #Initialize instance variable for path_output_configfile entry
        self.setID_configfile_entry = None
        self.workflow_entry = None # Initialize instance variable for ThoMaS steps
        # User-friendly labels
        self.labels = {
            "path_output": "Select folder where the results will be stored",
            "SetID": "Name of the Set (Set ID)",
            "insitu_input": "Input in situ dataset file",
            "insitu_satelliteTimeToleranceSeconds": "Satellite Time Tolerance",
            "insitu_getAncillary": "Get Ancillary",
            "insitu_BRDF": "BRDF Correction",
            "satellite_path-to-SatData": "Folder to Store Satellite Data/ Where the Satellite Data is located",
            "satellite_source": "Satellite Source",
            "satellite_collections": "Satellite Collections",
            "satellite_levels": "Satellite Data Processing Levels",
            "satellite_platforms": "Satellite Platforms",
            "satellite_resolutions": "Satellite Resolution",
            "satellite_BRDF": "BRDF Correction",
            "satellite_download_option": "Download Option",
            "workflow": "Steps to Perform",
            "minifiles_winSize": "Minifiles Window Size",
            "EDB_protocols_L1": "EDB Protocols L1",
            "EDB_protocols_L2": "EDB Protocols L2",
            "EDB_winSizes": "EDB Window Sizes",
            "MDB_time-interpolation": "MDB Time Interpolation",
            "MDB_stats_MonteCarlo": "MDB Monte Carlo",
            "MDB_stats_plots": "MDB Statistics Plots",
            "MDB_stats_protocol": "MDB Statistics Protocol"
        }

        style = ttk.Style()
        style.theme_use('clam') #alt, default, classic, clam
        style.configure('TButton', foreground='black', width=20, borderwidth=1, focusthickness=3,
                        focuscolor='none')
        #style.map('TButton', background=[('active', 'navy')])
        #####Creating main frame################

        main_frame = ttk.Frame(master) # Create main frame inside the master window
        main_frame.pack(expand=1, fill="both", padx=10, pady=10)

        # Load and display the header image
        #self.load_header_image(main_frame)

        # Create a notebook (tabs)
        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(expand=True, fill="both")

        # Explanations for each section
        self.section_explanations = {
            "global": "This toolkit is developed to create matchups of bio-geophysical insitu data with satellite ocean colour products from Sentinel-3 OLCI (S3/OLCI) from the EUMETSAT Data Store."
            ""
            ""
            ""
        }
        # Validation command for allowing numerical input only
        self.validate_command = self.root.register(self.only_numeric_input)

        self.tabs = {} # Create tabs for each section
        self.entries = {}  # Initialize entries attribute
        self.load_defaults()
        #print("The initial settings for the GUI are:", self.load_defaults())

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
            self.populate_tab(section, options, tab)

        #Add a label to show the status of ThoMaS message
        self.status_label = ttk.Label(master, text="",relief="sunken", anchor="w", foreground="black")
        self.status_label.pack(side=tk.BOTTOM, fill=tk.X, padx=5, pady=5)

        # Run ThoMaS Button
        ttk.Button(master, text="Run ThoMaS", command=self.run_ThoMaS).pack(side=tk.BOTTOM, fill=tk.X)

        # Save Button
        ttk.Button(master, text="Save Settings", command=self.save).pack(side=tk.LEFT, fill=tk.X)

        # Reset Settings Button
        ttk.Button(master, text="Reset Settings", command=self.load_defaults_button).pack(
            side=tk.LEFT, fill=tk.X)

        # # Add a text widget to display terminal output and errors
        self.output_text = tk.Text(master, height=10, wrap='word', state='disabled')
        self.output_text.pack(side=tk.BOTTOM, fill=tk.X, padx=5, pady=5)

        # Redirect stdout and stderr
        sys.stdout = TextRedirector(self.output_text)
        sys.stderr = TextRedirector(self.output_text)
    def load_defaults_button(self):
        """Load default settings from the default settings file."""
        self.default_settings = self.load_default_settings('config_defaults.json')

        # Repopulate the tabs with the default settings
        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                self.populate_tab(section, options, tab)

    def load_defaults(self):
        """Load default settings from the saved config file if available, otherwise from the default settings file."""
        saved_settings_file = 'saved_settings.json'

        with open(saved_settings_file, 'r') as file:
            saved_settings = json.load(file)
            config_path = saved_settings.get('path_to_saved_config_file', '')

            if config_path and os.path.exists(config_path):
                self.default_settings = self.load_config_file(config_path)
            else:
                self.default_settings = self.load_default_settings('config_defaults.json')

        # Repopulate the tabs with default settings
        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                self.populate_tab(section, options, tab)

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
        # Repopulate the tabs with default settings
        for section, options in self.config_data.items():
            tab = self.tabs.get(section)
            if tab:
                self.populate_tab(section, options, tab)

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

    def load_header_image(self, parent_frame):
        try:
            header_image = Image.open("Thomas_header.png")
            header_image = header_image.resize((500, 250), Image.ANTIALIAS)
            self.header_photo = ImageTk.PhotoImage(header_image)
            header_label = ttk.Label(parent_frame, image=self.header_photo)
            header_label.pack(side=tk.TOP, fill=tk.X, padx=10, pady=10)
        except Exception as e:
            messagebox.showerror("Error", f"Failed to load header image: {str(e)}")

    def populate_tab(self, section, options, tab):
        row_idx = 0 # Keep track of the current row in the grid layout where the next widget will be placed

        # Add explanation text
        explanation = self.section_explanations.get(section, "")
        ttk.Label(tab, text=explanation, wraplength=400, font ='Helvetica 10 ').grid(column=0, row=row_idx, columnspan=3, sticky=tk.W, padx=10, pady=10)

        self.time_tolerance_values = ['15 minutes','30 minutes','1 hour', '1.5 hours', '2 hours', 'Custom']

        self.satellite_platform_options = ['S3A', 'S3B', 'Aqua', 'SuomiNPP']

        #self.satellite_sensor_options = ['OLCI', 'MODIS', 'VIIRS', 'SeaHawk']

        self.satellite_source = ['EUMETSATdataStore','NASA_OBPG','Local']

        self.edb_protocols_L2_options = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict','SVC_VIS_PP_newUniform']
        self.edb_protocols_L1_OLCI = ['noOutliers_noScreening','test_protocol_L1']
        self.edb_protocols_L2_OLCI = ['EUMETSAT_standard_L2_IOP', 'Zibordi']
        self.edb_protocols_L2_AquaMODIS = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict']

        self.edb_protocols_L2_NOAA_VIIRS_SeaHawk = ['Bailey_and_Werdell_2006','EUMETSAT_standard_L2','SVC_VIS_PP','SVC_VIS_PP_50',
                                           'SVC_VIS_PP_ANG-1','SVC_VIS_PP_AOTNIR-0.1','SVC_VIS_PP_CHL-0.1',
                                           'SVC_VIS_PP_CHL-0.3','SVC_VIS_PP_flagSet1','SVC_VIS_PP_strict','SVC_VIS_PP_newUniform']


        self.edb_protocols_L1_options = ['noOutliers_noScreening','test_protocol_L1']

        self.mdb_time_interpolation_options = ['noInterp','insitu2satellite_interpMethod', 'satellite2insitu_interpMethod']

        self.mdb_protocol_options = ['EUMETSAT_IOP_L2','EUMETSAT_standard_L2', 'None']

        row_idx += 10
        # Add hyperlink label depending on the section
        if section != "global":
            if section == "workflow":
                link_text = "Need more information about ThoMaS steps? Click here :)."
            else:
                link_text = f"Need more information about the {section} step? Click here!"

            link_label = ttk.Label(tab, text=link_text, foreground="blue", cursor="hand2")
            link_label.grid(row=row_idx + 100, column=0, sticky=tk.W, padx=5, pady=5)
            link_label.bind("<Button-1>", lambda e, s=section: self.open_hyperlink(s))



        for key, value in options.items():
            label_text = self.labels.get(key, f"{key}:")
            ttk.Label(tab, text=f"{label_text}:").grid(column=0, row=row_idx, sticky=tk.W, padx=10, pady=5)
           # print(f"Accessing section '{section}' key '{key}'")
            default_value = self.default_settings.get(key, value)
            #print("The initialized setting are:", self.default_settings)
            #print("The default value for the satellite levels is:")

           # print(f"The default value for {key} is:", default_value)
            #print(default_value)
            if key == "path_output":
                var = tk.StringVar(value=default_value)
                entry = ttk.Entry(tab, width=40,textvariable=var, state='readonly')

                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
                self.path_output_configfile_entry= entry  # Store the path_output entry for Config file
                ttk.Button(tab, text="Browse", command=lambda e=entry: self.browse_folder(e)).grid(column=2, row=row_idx,
                                                                                                   padx=5, pady=5, sticky="w")
            elif key == "workflow":
                work_steps = ["insitu","SatData","minifiles","EDB","MDB"]

                #Create loop to save the entries for each selection
                for i, work_step in enumerate(work_steps):
                    var = tk.StringVar(value=default_value)
                    ttk.Checkbutton(tab, text=work_step, variable=var, onvalue=work_steps, offvalue="").grid(column=1+i,
                                                                                                   row=row_idx,
                                                                                                   padx=10, pady=5,
                                                                                                   sticky='w')
                    self.entries[(section, f"{key}_{work_step}")] = var
                    self.workflow_entry = var
            elif key == "insitu_input":
                entry = ttk.Entry(tab, width=40, state='readonly')
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = entry
                ttk.Button(tab, text="Choose File", command=lambda: self.browse_file(entry)).grid(column=2, row=row_idx,
                                                                                              padx=5, pady=5,sticky="w")
            elif key == "insitu_satelliteTimeToleranceSeconds":
                combobox = ttk.Combobox(tab, values=self.time_tolerance_values)
                default_value_time_tolerance = "1 hour"
                combobox.set(default_value_time_tolerance)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox

                # Custom time input
                custom_frame = ttk.Frame(tab)
                custom_frame.grid(column=2, row=row_idx, columnspan=3, sticky="ew", padx=10, pady=5)
                custom_frame.columnconfigure(1, weight=1)

                custom_label = ttk.Label(custom_frame, text="Custom Time:")
                custom_label.grid(column=2, row=0, sticky=tk.W, padx=5)
                self.custom_entry = ttk.Entry(custom_frame, width=10,validate="key", validatecommand=(self.validate_command, '%P'))
                self.custom_entry.grid(column=3, row=0, sticky="ew", padx=5)

                unit_values = ['minutes', 'hours', 'days']
                self.unit_combobox = ttk.Combobox(custom_frame, values=unit_values, width=10)
                self.unit_combobox.grid(column=4, row=0, sticky="w", padx=5)

                def on_combobox_select(event):
                    if combobox.get() == 'Custom':
                        custom_frame.grid()
                    else:
                        custom_frame.grid_remove()

                combobox.bind("<<ComboboxSelected>>", on_combobox_select)
                if value == 'Custom':
                    custom_frame.grid()
                else:
                    custom_frame.grid_remove()


            elif key == "insitu_getAncillary":
                var = tk.StringVar(value=default_value)

                ttk.Radiobutton(tab, text="Yes", variable=var,
                                value="True").grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="No", variable=var, value="False").grid(column=2, row=row_idx, padx=10,
                                                                                        pady=5)
                self.entries[(section, key)] = var

            elif key == "insitu_BRDF":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="M02 (following Morel,Antoine and Gentili 2002)", variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5)
                ttk.Radiobutton(tab, text="L11 (following Lee et al. 2011)", variable=var, value="L11").grid(column=2, row=row_idx, padx=10, pady=5)
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="not_defined").grid(column=3, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
            elif key == "satellite_path-to-SatData":
                var = tk.StringVar(value=default_value)

                entry = ttk.Entry(tab, width=40,textvariable=var ,state='readonly')
                entry.insert(0, value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = entry
                self.entries[(section, key)] = var

                ttk.Button(tab, text="Browse", command=lambda e=entry: self.browse_folder(e)).grid(column=2, row=row_idx,
                                                                                               padx=5, pady=5, sticky='w')
            elif key == "satellite_source":
                combobox = ttk.Combobox(tab, values=self.satellite_source)
                combobox.set(value=default_value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "satellite_collections":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="Operational", variable=var, value="operational").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="Reprocessed", variable=var, value="reprocessed").grid(column=2, row=row_idx, padx=10, pady=5, sticky ='w')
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
                platforms = ['S3A', 'S3B', 'Aqua', 'SuomiNPP', 'NOAA-20', 'PACE']
                default_platforms = default_value.split(', ') if default_value else []
                for i, platform in enumerate(platforms):
                    var = tk.StringVar(value=platform if platform in default_platforms else "")
                    ttk.Checkbutton(tab, text=platform, variable =var, onvalue =platform, offvalue="").grid(column=i + 1,
                                                                                                    row=row_idx,
                                                                                                    padx=10, pady=5,
                                                                                                    sticky='w')
                    self.entries[(section, f"{key}_{platform}")] = var

            elif key == "satellite_resolutions":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="Full Resolution", variable=var, value="FR").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="Reduced Resolution", variable=var, value="RR").grid(column=2, row=row_idx, padx=10, pady=5, sticky ='w')
                self.entries[(section, key)] = var
            elif key == "satellite_BRDF":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="M02 (following Morel,Antoine and Gentili 2002)",
                                variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="L11 (following Lee et al. 2011)", variable=var, value="L11").grid(column=2,
                                                                                                             row=row_idx,
                                                                                                             padx=10,
                                                                                                             pady=5)
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="not_defined").grid(column=3, row=row_idx, padx=10, pady=5, sticky ='w')
                self.entries[(section, key)] = var
            elif key == "satellite_download_option":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="Standard", variable=var, value="standard").grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Delete after Extraction", variable=var, value="download_extract_delete").grid(column=2, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Local", variable=var, value="local").grid(column=3, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "minifiles_winSize":
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="1x1",
                                variable=var, value="1").grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="3x3", variable=var, value="3").grid(column=2, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                ttk.Radiobutton(tab, text="5x5", variable=var, value="5").grid(column=3, row=row_idx, padx=10,
                                                                                        pady=5, sticky='w')
                ttk.Radiobutton(tab, text="7x7", variable=var, value="7").grid(column=4, row=row_idx, padx=10,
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
                var = tk.StringVar(value=default_value)
                ttk.Radiobutton(tab, text="Yes", variable=var, value="True").grid(column=1, row=row_idx,
                                                                               padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="No", variable=var,
                                value="False").grid(column=2, row=row_idx, padx=10, pady=5)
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

    def browse_folder(self, entry):
        folder_path = filedialog.askdirectory()
        if folder_path:
            entry.config(state='normal')
            entry.delete(0, tk.END)
            entry.insert(0, folder_path)
            entry.config(state='readonly')


    def browse_file(self, entry):
        file_path = filedialog.askopenfilename(filetypes=[("CSV files", "*.csv"), ("All files", "*.*")])
        if file_path:
            entry.config(state='normal')
            entry.delete(0, tk.END)
            entry.insert(0, file_path)
            entry.config(state='readonly')

    def only_numeric_input(self,P):
        """Function to allow only numerical input"""
        if P.isdigit() or P == "":
            return True
        else:
            return False

    def time_conversion(self, number, unit):
        """Function to convert time units to seconds"""
        if unit in ['hour', 'hours']:
            return number * 3600
        elif unit in ['minute', 'minutes']:
            return number * 60
        elif unit in ['day', 'days']:
            return number * 86400
        else:
            raise ValueError(f"Unsupported time unit: {unit}")

    def open_hyperlink(self, section):
        url_map = {
            "workflow": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README.md",
            "insitu": "https://gitlab.eumetsat.int/eumetlab/oceans/ocean-science-studies/ThoMaS/-/blob/main/README_insitu.md?ref_type=heads",
            "satellite": "https://gitlab.eumetsat.int/OC/External/ThoMaS/-/blob/main/README_SatData.md?ref_type=heads",
            "minifiles": "https://gitlab.eumetsat.int/OC/External/ThoMaS/-/blob/main/README_minifiles.md?ref_type=heads",
            "EDB": "https://gitlab.eumetsat.int/OC/External/ThoMaS/-/blob/main/README_EDB.md?ref_type=heads",
            "MDB": "https://gitlab.eumetsat.int/OC/External/ThoMaS/-/blob/main/README_MDB.md?ref_type=heads"
        }
        url = url_map.get(section, "https://gitlab.eumetsat.int/OC/External/ThoMaS/-/blob/main/README.md")

        print(f"Opening url: {url}")  # Debugging line
        try:
            webbrowser.open(url)
        except Exception as e:
            print(f"Failed to open URL: {e}")


    def save(self):
        self.update_config_data_from_entries()
        #print(self.update_config_data_from_entries())
        current_directory = self.path_output_configfile_entry.get()  # Get the file path from the entry
        setid_entry = self.entries[('global', 'SetID')].get()
        #print(setid_entry) # Debug statement
        workflow_entry = self.config_data.setdefault("workflow", {})["workflow"] # Get the workflow entry (ThoMaS step)
        #print("the workdflow is:",workflow_entry) # Debug statement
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

    def update_saved_settings(self, config_path):
        """Update the saved_settings.json file with the new config file path."""
        saved_settings_file = 'saved_settings.json'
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
        for (section, key), entry in self.entries.items():
            #self.config_data.setdefault(section, {})[key] = entry.get()
            if key == "insitu_satelliteTimeToleranceSeconds":
                if entry.get() == "Custom":
                    try:
                        custom_value = int(self.custom_entry.get())
                        custom_unit = self.unit_combobox.get()

                        # Validate the custom unit
                        if custom_unit not in ['minutes', 'hours', 'days']:
                            raise ValueError(f"Unsupported time unit: {custom_unit}")

                        time_in_seconds = self.time_conversion(custom_value, custom_unit)
                        self.config_data.setdefault(section, {})[key] = time_in_seconds
                        # print(f"Custom Time in seconds: {time_in_seconds}")
                        # print(f"Custom Unit: {custom_unit}")
                        # print(f"Custom Value: {custom_value}")
                    except ValueError as e:
                        print(f"Error: {e}")
                else:
                    try:
                        time_value_str = entry.get()
                        time_value, time_unit = time_value_str.split()
                        time_value = int(time_value)
                        time_in_seconds = int(self.time_conversion(time_value, time_unit))
                        self.config_data.setdefault(section, {})[key] = time_in_seconds
                    except ValueError as e:
                        print(f"Error: {e}")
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
            elif key.startswith("satellite_platforms"):
                platforms = []
                S3A_value = self.entries[(section, "satellite_platforms_S3A")].get()
                S3B_value = self.entries[(section, "satellite_platforms_S3B")].get()
                Aqua_value = self.entries[(section, "satellite_platforms_Aqua")].get()
                SuomiNPP_value = self.entries[(section, "satellite_platforms_SuomiNPP")].get()
                NOAA_20_value = self.entries[(section, "satellite_platforms_NOAA-20")].get()
                PACE_value = self.entries[(section, "satellite_platforms_PACE")].get()

                if S3A_value == 'S3A':
                    platforms.append("S3A")
                if S3B_value == 'S3B':
                    platforms.append("S3B")
                if Aqua_value == 'Aqua':
                    platforms.append("Aqua")
                if SuomiNPP_value == 'SuomiNPP':
                    platforms.append("SuomiNPP")
                if NOAA_20_value == 'NOAA-20':
                    platforms.append("NOAA-20")
                if PACE_value == 'PACE':
                    platforms.append("PACE")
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
                # print(f"Read values - EDB_winSizes_1: {EDB_winSizes_1}, EDB_winSizes_3: {EDB_winSizes_3}"
                #       f"EDB_winSizes_5: {EDB_winSizes_5}, EDB_winSizes_7: {EDB_winSizes_7}")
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
                self.config_data.setdefault(section, {})[key] = entry.get()
                #print(f"StringVar {key}: {entry.get()}")

    def run_ThoMaS(self):
        user_input_path = self.path_output_configfile_entry.get()  # Get the file path from the entry
        self.save() # Save the settings currently on the GUI
        #print("Settings are saved!")
       # print("ThoMas has started running...")
        if not user_input_path:
            messagebox.showerror("Error", "No output directory specified, please select folder!")
            return
        # Determine the config path
        config_path = os.path.join(user_input_path, 'config_file.ini')
        # Update the status label to indicate the program is running
        self.status_label.config(text="ThoMaS is running...")
        # Run ThoMaS  in a separate thread to avoid window freeze
        thread = threading.Thread(target=self.run_ThoMaS_main, args=(config_path,))
        thread.start()

    def run_ThoMaS_main(self, config_path):
        try:
            main.ThoMaS_main(config_path)
        except Exception as e:
            print(f"An error occured: {e}")

        # Update the status label when ThoMaS completes
        self.status_label.config(text="ThoMaS finished running.")



def save_config(filepath, config_data):
    try:
        with open(filepath, 'w') as file:
            for section, options in config_data.items():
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

if __name__ == "__main__":
    root = tk.Tk()
    app = ConfigEditor(root)
    icon_path = "EUMETSAT_Logo_GlobeBrandMark_WhiteonBlue.jpg"
    load_icon = Image.open(icon_path)
    render = ImageTk.PhotoImage(load_icon)
    root.iconphoto(False, render)


    root.mainloop()

