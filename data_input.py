# data_input.py
import json
import os

def load_input_data():
    print(f"Current working directory: {os.getcwd()}")  # Print the current working directory

    with open('mod1_output.json', 'r') as f:  # CORRECTED!
        mod1_data = json.load(f)
    with open('mod2_output.json', 'r') as f:  # CORRECTED!
        mod2_data = json.load(f)

    MSW3_data = mod1_data["MSW3_data"]
    CSOLID_data = mod1_data["CSOLID_data"]
    PLASMA_data = mod2_data["PLASMA_DATA"]

    return MSW3_data, PLASMA_data, CSOLID_data