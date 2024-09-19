import os
import argparse
import sys

# Get the parent directory of the current script (two levels up) and add the parent directory to sys.path
# This is necessary in order to import the PhaseTransitionAnalyzerAtFixedTemperature class
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.append(parent_dir)

from PhaseTransitionAnalyzer.PhaseTransitionAnalyzerAtFixedTemperature import *


# Returns a list of files in a folder that start with a given prefix.
def get_files_with_prefix(folder_path, prefix_word):
    files = [f for f in os.listdir(folder_path) if f.startswith(prefix_word)]
    if not files:
        print("Warning: No files found with the specified prefix.")
        return []
    return files


def main(folder_path, prefix_word, interpolation_method):
    # Ensure the folder exists
    if not os.path.exists(folder_path):
        print(f"Error: The folder '{folder_path}' does not exist.")
        return
    
    # Get the files with the specified prefix
    files = get_files_with_prefix(folder_path, prefix_word)

    if files:
        print("Files that will be used to build the phase diagram:")
        for file in files:
            print(file)
        print("\n")

        phase_transition = []
        for file in files:
            file_path = os.path.join(folder_path, file)
            aux = PhaseTransitionAnalyzerAtFixedTemperature(file_path, interpolation_method)
            aux.calculate_all()
            phase_transition.append(aux)

            print("\n")


        # Specify the file path where you want to save the output
        phase_diagram_file_path = "output/phase_diagram.dat"

        # Open the file in write mode
        with open(phase_diagram_file_path, "w") as f:
            # Add stuff to say which temperature, if any, was not valid
            for data in phase_transition:
                if data.is_calculation_valid:
                    output_string = f"{data.temperature_GeV}\t{data.spinodals_Cpu_GeV[0]}\t{data.phase_transition_Cpu_GeV}\t{data.spinodals_Cpu_GeV[1]}"
                    f.write(output_string+"\n")
                    print(output_string)



if __name__ == "__main__":
    # Argument parsing
    parser = argparse.ArgumentParser(description="Build phase diagram using fixed temperature files analysed by PhaseTransitionAnalyzerAtFixedTemperature.")
    parser.add_argument('--folder', type=str, default="input_data", help="Folder containing the input files.")
    parser.add_argument('--prefix', type=str, default="grandPotential_", help="Prefix for files that will be used to calculate the phase diagram.")
    parser.add_argument('--interpolation_method', type=str, default='akima', help="Interpolation method used to analyze each file.")
    args = parser.parse_args()

    # Run the main function with the provided arguments
    main(args.folder, args.prefix, args.interpolation_method)
