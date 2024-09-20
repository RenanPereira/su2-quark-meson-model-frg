import os
import sys
import matplotlib.pyplot as plt
import numpy as np

# Get the parent directory of the current script (two levels up) and add the parent directory to sys.path
# This is necessary in order to import the PhaseTransitionAnalyzerAtFixedTemperature class
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.append(parent_dir)

from phase_diagram.phase_diagram_builder import *


def main(folder_path, prefix_word, interpolation_method):
    build_phase_diagram_using_fixed_temperature_files(folder_path, prefix_word, interpolation_method)


if __name__ == "__main__":
    # Argument parsing
    parser = argparse.ArgumentParser(description="Build phase diagram using fixed temperature files analysed by PhaseTransitionAnalyzerAtFixedTemperature.")
    parser.add_argument('--folder', type=str, default="input_data", help="Folder containing the input files.")
    parser.add_argument('--prefix', type=str, default="grandPotential_", help="Prefix for files that will be used to calculate the phase diagram.")
    parser.add_argument('--interpolation_method', type=str, default='akima', help="Interpolation method used to analyze each file.")
    args = parser.parse_args()

    # Run the main function with the provided arguments
    main(args.folder, args.prefix, args.interpolation_method)