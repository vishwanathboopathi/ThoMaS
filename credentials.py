import tkinter as tk
from PIL import Image, ImageTk
from tkinter import messagebox
import json
import os
import webbrowser

settingsFile = os.path.join(os.path.dirname(__file__), 'saved_settings.json')

def open_link(URL_string):
    webbrowser.open(URL_string)

# Function to save user credentials to JSON file
def save_user_credentials(key_string, secret_string, key, secret, credentialsFile):
    credentials = {
        key_string: key,
        secret_string: secret
    }

    with open(credentialsFile, "w") as f:
        json.dump(credentials, f, indent=4)


# Function to save the "Don't show again" setting to JSON file
def save_dont_show_again(dont_show_again,credentialsID):
    settings = {
        credentialsID + "_dont_show_again": dont_show_again
    }

    if not dont_show_again:
        return

    # If the file exists, read the existing data
    if os.path.exists(settingsFile):
        with open(settingsFile, "r") as f:
            try:
                data = json.load(f)
            except json.JSONDecodeError:
                data = {}  # If the file is empty or corrupt, start fresh
    else:
        data = {}

    # Update or add new credentials to the data
    data.update(settings)

    # Write the updated data back to the file
    with open(settingsFile, "w") as f:
        json.dump(data, f, indent=4)

    return

# Function to check if "Don't show again" is set and load settings
def load_settings(credentialsID):
    if os.path.exists(settingsFile):
        with open(settingsFile, "r") as f:
            settings = json.load(f)
            return settings.get(credentialsID + "_dont_show_again", False)
    return False

#
def get_credentialsFile(credentials_filename):

    credentialsFile = os.path.join(os.path.expanduser('~'), '%s.json') % credentials_filename

    return credentialsFile

# Function to handle submission of key and secret
def submit(key_string, secret_string, credentials_filename):

    credentialsFile = get_credentialsFile(credentials_filename)

    key = key_entry.get()
    secret = secret_entry.get()
    dont_show_again = dont_show_var.get()

    save_dont_show_again(dont_show_again,credentialsID)
    if key and secret:
        save_user_credentials(key_string, secret_string, key, secret, credentialsFile)
        messagebox.showinfo("Success", "Credentials and settings saved successfully!")
        root.destroy()
    else:
        if not dont_show_again:
            messagebox.showwarning("Input Error", "Please, don't leave empty fields!")
        else:
            root.destroy()
    return

# Create the main popup window
def create_popup(title, key_string, secret_string, dont_show_string, URL_string, credentials_filename,credentialsID):
    global root, key_entry, secret_entry, dont_show_var

    root = tk.Tk()

    # Set minimum size for the window
    root.minsize(400, 200)
    root.title(title)
    root.geometry("450x180")
    root.option_add("*Font", "Helvetica 10")
    root.configure(bg='#f0f0f0')
    root.option_add("*Button*background",'#f0f0f0')
    root.option_add("*Entry*background",'#f0f0f0')
    root.option_add("*Label*background",'#f0f0f0')
    root.option_add("*Checkbutton*background",'#f0f0f0')

    icon_path = os.path.join(os.path.dirname(__file__),'%s_logo.png' % credentialsID)
    load_icon = Image.open(icon_path)
    render = ImageTk.PhotoImage(load_icon) # Loads the EUM icon
    root.iconphoto(False, render)

    # Create a frame to hold the labels
    frame = tk.Frame(root)
    frame.grid(row=0, columnspan=2, padx=10, pady=5)

    # Create regular and bold fonts
    normal_font = ('Helvetica', 10)
    bold_font = ('Helvetica', 10, 'bold')

    # Create labels for normal and bold parts
    label1 = tk.Label(frame, text="Store ", font=normal_font).pack(side="left")
    label2 = tk.Label(frame, text=' '.join(title.split(' ')[1:-4]), font=bold_font).pack(side="left")
    label3 = tk.Label(frame, text=" credentials in your home directory.", font=normal_font).pack(side="left")

    # key label and entry
    tk.Label(root, text=key_string.title()).grid(row=1, column=0, padx=10, pady=5)
    key_entry = tk.Entry(root,bg='white')
    key_entry.grid(row=1, column=1, padx=10, pady=5)

    # secret label and entry (with masking)
    tk.Label(root, text=secret_string.title()).grid(row=2, column=0, padx=10, pady=5)
    secret_entry = tk.Entry(root, show="*",bg='white')
    secret_entry.grid(row=2, column=1, padx=10, pady=5)

    # "Don't show again" checkbox
    dont_show_var = tk.IntVar()
    dont_show_check = tk.Checkbutton(root, text=dont_show_string, variable=dont_show_var)
    dont_show_check.grid(row=3, columnspan=2, padx=10, pady=5)

    # Add a label with the URL text
    link_label = tk.Label(root, text='Click here to obtain these credentials', fg="blue", cursor="hand2")
    link_label.grid(row=4, columnspan=2, padx=10, pady=5)

    # Bind the label to the mouse click event
    link_label.bind("<Button-1>", lambda event: open_link(URL_string))

    # Submit button
    submit_button = tk.Button(root, text="Submit", command=lambda: submit(key_string, secret_string, credentials_filename))

    submit_button.grid(row=5, columnspan=2, padx=10, pady=5)


    root.mainloop()
    return

credentialsSpec = {}

credentialsSpec['EUMETSAT'] = {}
credentialsSpec['EUMETSAT']['credentials_filename'] = '.eumdac_credentials'
credentialsSpec['EUMETSAT']['title'] = 'Login EUMETSAT Data Store credentials - EUMETSAT products'
credentialsSpec['EUMETSAT']['key_string'] = 'consumer_key'
credentialsSpec['EUMETSAT']['secret_string'] = 'consumer_secret'
credentialsSpec['EUMETSAT']['dont_show_string'] = "Don't ask for this again"
credentialsSpec['EUMETSAT']['URL_string'] = 'https://data.eumetsat.int/'

credentialsSpec['NASA'] = {}
credentialsSpec['NASA']['credentials_filename'] = '.obpg_credentials'
credentialsSpec['NASA']['title'] = 'Login NASA Earth Data credentials - NASA/OBPG products'
credentialsSpec['NASA']['key_string'] = 'username'
credentialsSpec['NASA']['secret_string'] = 'password'
credentialsSpec['NASA']['dont_show_string'] = "Don't ask for this again"
credentialsSpec['NASA']['URL_string'] = 'https://urs.earthdata.nasa.gov/'

# Main program

for credentialsID, specs in credentialsSpec.items():

    credentialsFile = get_credentialsFile(specs['credentials_filename'])

    if not os.path.exists(credentialsFile):
        if not load_settings(credentialsID):  # Only show popup if "Don't show again" is not set
            create_popup(specs['title'],
                         specs['key_string'],
                         specs['secret_string'],
                         specs['dont_show_string'],
                         specs['URL_string'],
                         specs['credentials_filename'],
                         credentialsID)
        else:
            print("%s: Credentials pop-up window not shown, obeying ThoMaS/saved_settings.json." % credentialsID)
    else:
        print("%s: Credentials JSON file already available at: %s" % (credentialsID,credentialsFile))