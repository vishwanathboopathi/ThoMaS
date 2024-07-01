import tkinter as tk
import subprocess
from tkinter import *
from tkinter import ttk, messagebox, filedialog
from PIL import Image, ImageTk
import configparser
import os


class ConfigEditor:

    def __init__(self, master):
        self.master = master
        self.master.title("ThoMaS: the Tool to generate Matchups of OC products") #Setting window title
        self.root = root
        self.config_data = {
            "global": {"path_output": "", "SetID": ""},
          #  "workflow":{"","","","",""}
            "insitu": {"insitu_input": "", "insitu_satelliteTimeToleranceSeconds": "", "insitu_getAncillary": "", "insitu_BRDF": ""},
            "satellite": {"satellite_path-to-SatData": "", "satellite_source": "", "satellite_platforms": "", "satellite_resolutions": "", "satellite_BRDF": "", "satellite_download_option": ""},
            "minifiles": {"minifiles_winSize": ""},
            "EDB": {"EDB_protocols_L1": "","EDB_protocols_L2": "", "EDB_winSizes": ""},
            "MDB": {"MDB_time-interpolation": "","MDB_stats_MonteCarlo": "", "MDB_stats_plots": "", "MDB_stats_protocol": ""}
        }
        self.path_output_configfile_entry = None  #Initialize instance variable for path_output_configfile entry

        self.entries = {}  # Initialize entries attribute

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
            "satellite_platforms": "Satellite Platforms",
            "satellite_resolutions": "Satellite Resolution",
            "satellite_BRDF": "BRDF Correction",
            "satellite_download_option": "Download Option",
            "workflow": "Workflow",
            "minifiles_winSize": "Minifiles Window Size",
            "EDB_protocols_L1": "EDB Protocols L1",
            "EDB_protocols_L2": "EDB Protocols L2",
            "EDB_winSizes": "EDB Window Sizes",
            "MDB_time-interpolation": "MDB Time Interpolation",
            "MDB_stats_MonteCarlo": "MDB Monte Carlo",
            "MDB_stats_plots": "MDB Statistics Plots",
            "MDB_stats_protocol": "MDB Statistics Protocol"
        }



        #####Creating main frame ################

        main_frame = ttk.Frame(master) #Create main frame inside the master window
        main_frame.pack(expand=1, fill="both", padx=10, pady=10)

        # Load and display the header image
        self.load_header_image(main_frame)

        # Create a notebook (tabs)
        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(expand=True, fill="both")

        # Explanations for each section
        self.section_explanations = {
            "global": "This toolkit is developed to create matchups of bio-geophysical insitu data (in SeaBASS/OCDB-like format) with satellite ocean colour products from Sentinel-3 OLCI (S3/OLCI) from the EUMETSAT Data Store."
            ""
            ""
            ""
        }
        # Validation command for allowing numerical input only
        self.validate_command = self.root.register(self.only_numeric_input)

        # Create tabs for each section
        self.tabs = {}
        for section, options in self.config_data.items():
            tab = ttk.Frame(self.notebook)
            tab_label = (
                "General Settings" if section == "global" else
                "Extraction Data Base (EDB)" if section == "EDB" else
                "Matchup Data Base (MDB)" if section == "MDB" else
                section.capitalize()
                )
            self.notebook.add(tab, text=tab_label)
            self.tabs[section] = tab
            self.populate_tab(section, options, tab)

        #Run ThoMaS Button
        ttk.Button(master, text="Run ThoMaS", command=self.run_main_script).pack(side=tk.BOTTOM, fill=tk.X)

        # Save Button
        ttk.Button(master, text="Save Settings", command=self.save).pack(side=tk.LEFT, fill=tk.X)


        #Return Defaults Settings Button
       # ttk.Button(master, text="Set Default Settings", command=self.set_default_settings).pack(side=tk.RIGHT, fill=tk.X)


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
        row_idx = 0 #Keep track of the current row in the grid layout where the next widget will be placed

        # Add explanation text
        explanation = self.section_explanations.get(section, "")

        self.time_tolerance_values = ['15 minutes','30 minutes','1 hour', '1.5 hours', '2 hours', 'Custom']

        self.satellite_platform_options = ['S3A', 'S3B', 'Aqua', 'SuomiNPP']

        self.satellite_sensor_options = ['OLCI', 'MODIS', 'VIIRS', 'SeaHawk']

        self.satellite_source = ['EUMETSAT dataStore','EUMETSAT dataLake','NASA_OBPG','Local']

        self.edb_protocols_L2_options = ['IPF-Chlor_a_L2_S3A_OLCI','IPF-IOP_L2_S3A_OLCI','l2gen_L2_Aqua_MODIS','l2gen_L2_Suomi-NPP_VIIRS',
                                         'IPF-Chlor_a_L2_S3B_OLCI','IPF-IOP_L2_S3B_OLCI','IPF_L2_S3A_OLCI','l2gen_L2_NOAA-20_VIIRS',
                                         'IPF_L2_S3B_OLCI','l2gen_L2_SeaHawk1_HawkEye']

        self.edb_protocols_L1_options = ['IPF_L1_S3B_OLCI','IPF-GEO_L1_MSG4_SEVIRI','IPF_L1_S3A_OLCI']

        self.mdb_time_interpolation_options = ['noInterp','insitu2satellite_interpMethod', 'satellite2insitu_interpMethod']

        self.mdb_protocol_options = ['EUMETSAT_IOP_L2','EUMETSAT_standard_L2']

        ttk.Label(tab, text=explanation, wraplength=400, font ='Helvetica 10 ').grid(column=0, row=row_idx, columnspan=3, sticky=tk.W, padx=10, pady=10)
        row_idx += 1

        for key, value in options.items():
            label_text = self.labels.get(key, f"{key}:")
            ttk.Label(tab, text=f"{label_text}:").grid(column=0, row=row_idx, sticky=tk.W, padx=10, pady=5)
            if key == "path_output":
                entry = ttk.Entry(tab, width=40, state='readonly')
                entry.insert(0, value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = entry
                self.path_output_configfile_entry= entry  # Store the path_output entry for Config file
                ttk.Button(tab, text="Browse", command=lambda e=entry: self.browse_folder(e)).grid(column=2, row=row_idx, padx=5, pady=5, sticky="w")
            elif key == "insitu_input":
                entry = ttk.Entry(tab, width=40, state='readonly')
                entry.insert(0, value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = entry
                ttk.Button(tab, text="Choose File", command=lambda: self.browse_file(entry)).grid(column=2, row=row_idx,
                                                                                              padx=5, pady=5,sticky="w")
            elif key == "insitu_satelliteTimeToleranceSeconds":
                combobox = ttk.Combobox(tab, values=self.time_tolerance_values)
                combobox.set('Time')  # Set the default value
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
                #self.unit_combobox.set('minutes')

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
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="Yes", variable=var,
                                value="True").grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                ttk.Radiobutton(tab, text="No", variable=var, value="False").grid(column=2, row=row_idx, padx=10,
                                                                                        pady=5)
                self.entries[(section, key)] = var

            elif key == "insitu_BRDF":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="M02 (following Morel,Antoine and Gentili 2002)", variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5)
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="noBRDF").grid(column=2, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
            elif key == "satellite_path-to-SatData":
                entry = ttk.Entry(tab, width=40, state='readonly')
                entry.insert(0, value)
                entry.grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = entry
                ttk.Button(tab, text="Browse", command=lambda e=entry: self.browse_folder(e)).grid(column=2, row=row_idx,
                                                                                               padx=5, pady=5, sticky='w')
            elif key == "satellite_source":
                combobox = ttk.Combobox(tab, values=self.satellite_source)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5,sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "satellite_platforms":
                combobox = ttk.Combobox(tab, values=self.satellite_platform_options)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "satellite_resolutions":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="Full Resolution", variable=var, value="FR").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="Reduced Resolution", variable=var, value="RR").grid(column=2, row=row_idx, padx=10, pady=5, sticky ='w')
                self.entries[(section, key)] = var
            elif key == "satellite_BRDF":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="M02 (following Morel,Antoine and Gentili 2002)",
                                variable=var, value="M02").grid(column=1, row=row_idx, padx=10, pady=5, sticky ='w')
                ttk.Radiobutton(tab, text="No BRDF", variable=var, value="noBRDF").grid(column=2, row=row_idx, padx=10, pady=5, sticky ='w')
                self.entries[(section, key)] = var
            elif key == "satellite_download_option":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="Standard", variable=var, value="standard").grid(column=1, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Delete after Extraction", variable=var, value="download_extract_delete").grid(column=2, row=row_idx, padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="Local", variable=var, value="local").grid(column=3, row=row_idx, padx=10, pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "minifiles_winSize":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="1x1", variable=var, value="1").grid(column=1, row=row_idx,
                                                                                  padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="3x3", variable=var,
                                value="3").grid(column=2, row=row_idx, padx=10, pady=5)
                ttk.Radiobutton(tab, text="5x5", variable=var, value="5").grid(column=3, row=row_idx, padx=10,
                                                                                     pady=5, sticky='w')
                ttk.Radiobutton(tab, text="7x7", variable=var, value="7").grid(column=4, row=row_idx, padx=10,
                                                                                     pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "EDB_winSizes":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="1x1", variable=var, value="1").grid(column=1, row=row_idx,
                                                                                  padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="3x3", variable=var,
                                value="3").grid(column=2, row=row_idx, padx=10, pady=5)
                ttk.Radiobutton(tab, text="5x5", variable=var, value="5").grid(column=3, row=row_idx, padx=10,
                                                                                     pady=5, sticky='w')
                ttk.Radiobutton(tab, text="7x7", variable=var, value="7").grid(column=4, row=row_idx, padx=10,
                                                                                     pady=5, sticky='w')
                self.entries[(section, key)] = var
            elif key == "EDB_protocols_L2":
                combobox = ttk.Combobox(tab, values=self.edb_protocols_L2_options)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "EDB_protocols_L1":
                combobox = ttk.Combobox(tab, values=self.edb_protocols_L1_options)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_time-interpolation":
                combobox = ttk.Combobox(tab, values=self.mdb_time_interpolation_options)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_stats_protocol":
                combobox = ttk.Combobox(tab, values=self.mdb_protocol_options)
                combobox.set(value)  # Set the default value
                combobox.grid(column=1, row=row_idx, padx=10, pady=5, sticky="w")
                self.entries[(section, key)] = combobox
            elif key == "MDB_stats_plots":
                var = tk.StringVar(value=value)
                ttk.Radiobutton(tab, text="Yes", variable=var, value="True").grid(column=1, row=row_idx,
                                                                               padx=10, pady=5, sticky='w')
                ttk.Radiobutton(tab, text="No", variable=var,
                                value="False").grid(column=2, row=row_idx, padx=10, pady=5)
                self.entries[(section, key)] = var
            elif key == "MDB_stats_MonteCarlo":
                entry = ttk.Entry(tab, width=40,validate="key", validatecommand=(self.validate_command, '%P'))
                entry.insert(0, value)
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


    #def set_default_settings(self,entry):

    def save(self):
        self.update_config_data_from_entries()
        current_directory = self.path_output_configfile_entry.get()  # Get the file path from the entry
        if not current_directory:
            messagebox.showerror("Error", "No output directory specified, please select folder!")
            return
        filepath = os.path.join(current_directory, 'config_file.ini')
        save_config(filepath, self.config_data)

    def update_config_data_from_entries(self):
        for (section, key), entry in self.entries.items():
            #self.config_data[section][key] = entry.get()
            if key == "insitu_satelliteTimeToleranceSeconds":
                if entry.get() == "Custom":
                    try:
                        custom_value = float(self.custom_entry.get())
                        custom_unit = self.unit_combobox.get()

                        # Validate the custom unit
                        if custom_unit not in ['minutes', 'hours', 'days']:
                            raise ValueError(f"Unsupported time unit: {custom_unit}")

                        time_in_seconds = self.time_conversion(custom_value, custom_unit)
                        self.config_data[section][key] = time_in_seconds
                        print(f"Custom Time in seconds: {time_in_seconds}")
                        print(f"Custom Unit: {custom_unit}")
                        print(f"Custom Value: {custom_value}")
                    except ValueError as e:
                        print(f"Error: {e}")
                else:
                    try:
                        time_value_str = entry.get()
                        time_value, time_unit = time_value_str.split()
                        time_value = float(time_value)
                        time_in_seconds = self.time_conversion(time_value, time_unit)
                        self.config_data[section][key] = time_in_seconds
                        print(f"Predefined Time in seconds: {time_in_seconds}")
                    except ValueError as e:
                        print(f"Error: {e}")
            elif isinstance(entry, ttk.Entry):
                self.config_data[section][key] = entry.get()
            elif isinstance(entry, ttk.Combobox):
                self.config_data[section][key] = entry.get()
            elif isinstance(entry, tk.StringVar):
                self.config_data[section][key] = entry.get()


    def run_main_script(self):
        try:
            subprocess.run(["python", "main.py"], check=True)
        except subprocess.CalledProcessError as e:
            messagebox.showerror("Error", f"Failed to run main.py: {e}")


def save_config(filepath, config_data):
    try:
        with open(filepath, 'w') as file:
            for section, options in config_data.items():
                file.write(f'[{section}]\n')
                for key, value in options.items():
                    file.write(f'{key}: {value}\n')
                file.write('\n')
        messagebox.showinfo("Setting Saved Successfully", f"Configuration saved successfully to {filepath}!")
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

