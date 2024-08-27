import matplotlib.pyplot as plt
from scipy.interpolate import interp1d, CubicSpline, Akima1DInterpolator
from scipy.optimize import root_scalar
import numpy as np
import os
from PhaseTransitionAnalyzerAtFixedTemperature import *


filename = "grandPotential_T0.010000_CpMin0.334000_CpMax0.338000_customQELO.dat"

# Get the directory path of the current script
current_dir = os.path.dirname(os.path.abspath(__file__))

# Construct the path to the file.txt
file_path = os.path.join(os.path.dirname(current_dir), "bin", filename)


phase_transition = PhaseTransitionAnalyzerAtFixedTemperature(file_path, 'cubic')
phase_transition.calculate_all()
