import os
import argparse
import sys
from phase_diagram.phase_transition_analyzer_fixed_temperature import *


# Returns a list of files in a folder that start with a given prefix.
def get_files_with_prefix(folder, prefix_word):
    files = [f for f in os.listdir(folder) if f.startswith(prefix_word)]
    if not files:
        print("Warning: No files found with the specified prefix.")
        return []
    return files


def build_phase_diagram_using_fixed_temperature_files(folder_input_data, prefix_word, interpolation_method, folder_intermediary_plots, folder_phase_diagram_data):
    # Ensure the folder exists
    if not os.path.exists(folder_input_data):
        print(f"Error: The folder '{folder_input_data}' does not exist.")
        return
    
    # Get the files with the specified prefix
    files = get_files_with_prefix(folder_input_data, prefix_word)

    if files:
        print("Files that will be used to build the phase diagram:")
        for file in files:
            print(file)
        print("\n")

        phase_transition = []
        for file in files:
            file_path = os.path.join(folder_input_data, file)
            aux = PhaseTransitionAnalyzerAtFixedTemperature(file_path, interpolation_method, folder_intermediary_plots)
            aux.calculate_all()
            phase_transition.append(aux)

            print("\n")


        # Open the file in write mode
        phase_diagram_file_path = folder_phase_diagram_data + "phase_diagram.dat"
        with open(phase_diagram_file_path, "w") as f:
            # Define the column headers with justified widths
            output_string = "{:<30}{:<30}{:<30}{:<20}".format(
                "Lower Spinodal Cpu [GeV]", 
                "Phase Transition Cpu [GeV]", 
                "Upper Spinodal Cpu [GeV]", 
                "Temperature [GeV]"
            )
            f.write(output_string + "\n")
            print(output_string)

            # Loop through the data and format it accordingly
            for data in phase_transition:
                if data.is_calculation_valid:
                    # Justify each value to a specific width to maintain alignment
                    output_string = "{:<30}{:<30}{:<30}{:<20}".format(
                        data.spinodals_Cpu_GeV[0], 
                        data.phase_transition_Cpu_GeV, 
                        data.spinodals_Cpu_GeV[1], 
                        data.temperature_GeV
                    )
                    f.write(output_string + "\n")
                    print(output_string)
