import os
import sys

# Get the parent directory of the current script (two levels up)
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
# Add the parent directory to sys.path
sys.path.append(parent_dir)

from PhaseTransitionAnalyzer.PhaseTransitionAnalyzerAtFixedTemperature import *


filename = "input_data/grandPotential_T0.010000_CpMin0.334000_CpMax0.338000_customQELO.dat"

phase_transition = PhaseTransitionAnalyzerAtFixedTemperature(filename, 'cubic')
phase_transition.calculate_all()
