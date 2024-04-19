import os
import matplotlib.pyplot as plt

from scipy.interpolate import interp1d, CubicSpline, Akima1DInterpolator
from scipy.optimize import root_scalar

import numpy as np


filename = "grandPotential_T0.035000_CpMin0.347000_CpMax0.350000.dat"
#filename = "grandPotential_T0.015000_CpMin0.340000_CpMax0.345000.dat"
#filename = "grandPotential_T0.010000_CpMin0.333000_CpMax0.339000.dat"


root_finding_absolute_error = 1e-8

# Get the directory path of the current script
current_dir = os.path.dirname(os.path.abspath(__file__))

# Construct the path to the file.txt
file_path = os.path.join(os.path.dirname(current_dir), "bin", filename)

# Initialize empty lists to store the columns
T_GeV = []
Cpu_GeV = []
Cpd_GeV = []
Nextrema = []
BranchID = []
sigma_GeV = []
Mquark_GeV = []
Mpion2_GeV2 = []
Msigma2_GeV2 = []
Omega_GeV4 = []
dTOmega_GeV3 = []
dCpuOmega_GeV3 = []
dCpdOmega_GeV3 = []

# Open the file
with open(file_path, "r") as file:
    # Skip the header line
    file.readline()
    # Read each remaining line in the file
    for line in file:
        # Split the line by whitespace
        values = line.split()
        # Convert each value to float and append to respective lists
        T_GeV.append(float(values[0]))
        Cpu_GeV.append(float(values[1]))
        Cpd_GeV.append(float(values[2]))
        Nextrema.append(float(values[3]))
        BranchID.append(float(values[4]))
        sigma_GeV.append(float(values[5]))
        Mquark_GeV.append(float(values[6]))
        Mpion2_GeV2.append(float(values[7]))
        Msigma2_GeV2.append(float(values[8]))
        Omega_GeV4.append(float(values[9]))
        dTOmega_GeV3.append(float(values[10]))
        dCpuOmega_GeV3.append(float(values[11]))
        dCpdOmega_GeV3.append(float(values[12]))


# Plot Cpu_GeV vs Omega_GeV4
plt.plot(Cpu_GeV, Omega_GeV4, marker='o', linestyle='-')
plt.xlabel('Cpu [GeV]')
plt.ylabel('Omega [GeV^4]')
plt.title('Cpu vs Omega')
plt.grid(True)

# Save the plot as a PNG file
plt.savefig('Cpu_vs_Omega_plot.png')
plt.clf() # Clean up before creating another plot




#########################################################################################
#CALCULATE CHEMICAL POTENTIAL OF THE FIRST ORDER PHASE TRANSITION USING THE ORIGINAL DATA

#test if there are if (first_order_test>=3)

#CREATE TWO LISTS TO SEPARATE BRANCHES IN THE GIBBS CONTRUCTION
branch_1_Cpu_GeV = []
branch_2_Cpu_GeV = []
branch_1_Omega_GeV4 = []
branch_2_Omega_GeV4 = []
b1 = 1
b2 = 0
for i in range(0, len(Cpu_GeV)-1):
    if( Cpu_GeV[i]==Cpu_GeV[i-1] and b1==1 ):
        b1 = 0
    if( b1==1 ):
        branch_1_Cpu_GeV.append(Cpu_GeV[i])
        branch_1_Omega_GeV4.append(Omega_GeV4[i])

    if( Cpu_GeV[i]==Cpu_GeV[i+1] and b1==0 ):
        b2 = 1
    if( b2==1 ):
        branch_2_Cpu_GeV.append(Cpu_GeV[i+1])
        branch_2_Omega_GeV4.append(Omega_GeV4[i+1])

plt.plot(branch_1_Cpu_GeV, branch_1_Omega_GeV4, marker='o', linestyle='-')
plt.plot(branch_2_Cpu_GeV, branch_2_Omega_GeV4, marker='o', linestyle='-')
plt.xlabel('Cpu [GeV]')
plt.ylabel('Omega [GeV^4]')
plt.title('Cpu vs Omega')
plt.grid(True)
plt.savefig('Cpu_vs_Omega_plot_branches.png') # Save the plot as a PNG file
plt.clf() # Clean up before creating another plot

#CALCULATE THE MINIMUM AND MAXIMUM IN THE X PATTERN TO SUBTRACT THE BRANCHES
ini_Cpu_GeV = 0
if( branch_1_Cpu_GeV[0]<=branch_2_Cpu_GeV[0] ):
    ini_Cpu_GeV = branch_2_Cpu_GeV[0]
elif( branch_2_Cpu_GeV[0]<branch_1_Cpu_GeV[0] ):
    ini_Cpu_GeV = branch_1_Cpu_GeV[0]

fin_Cpu_GeV = 0
if( branch_1_Cpu_GeV[len(branch_1_Cpu_GeV)-1]<=branch_2_Cpu_GeV[len(branch_2_Cpu_GeV)-1] ):
    fin_Cpu_GeV = branch_1_Cpu_GeV[len(branch_1_Cpu_GeV)-1]
elif( branch_2_Cpu_GeV[len(branch_2_Cpu_GeV)-1]<branch_1_Cpu_GeV[len(branch_1_Cpu_GeV)-1] ):
    fin_Cpu_GeV = branch_2_Cpu_GeV[len(branch_2_Cpu_GeV)-1]


cut_branch_1_Cpu_GeV = []
cut_branch_1_Omega_GeV4 = []
for i in range(0, len(branch_1_Cpu_GeV)):
    if( branch_1_Cpu_GeV[i]>=ini_Cpu_GeV and branch_1_Cpu_GeV[i]<=fin_Cpu_GeV ):
        cut_branch_1_Cpu_GeV.append(branch_1_Cpu_GeV[i])
        cut_branch_1_Omega_GeV4.append(branch_1_Omega_GeV4[i])
    
cut_branch_2_Cpu_GeV = []
cut_branch_2_Omega_GeV4 = []
for i in range(0, len(branch_2_Cpu_GeV)):
    if( branch_2_Cpu_GeV[i]>=ini_Cpu_GeV and branch_2_Cpu_GeV[i]<=fin_Cpu_GeV ):
        cut_branch_2_Cpu_GeV.append(branch_2_Cpu_GeV[i])
        cut_branch_2_Omega_GeV4.append(branch_2_Omega_GeV4[i])

plt.plot(cut_branch_1_Cpu_GeV, cut_branch_1_Omega_GeV4, marker='o', linestyle='-')
plt.plot(cut_branch_2_Cpu_GeV, cut_branch_2_Omega_GeV4, marker='o', linestyle='-')
plt.xlabel('Cpu [GeV]')
plt.ylabel('Omega [GeV^4]')
plt.title('Cpu vs Omega')
plt.grid(True)
plt.savefig('Cpu_vs_Omega_plot_cut_branches.png') # Save the plot as a PNG file
plt.clf() # Clean up before creating another plot

branch_subtraction_Omega_GeV4  = []
for i in range (0, len(cut_branch_1_Cpu_GeV)):
    branch_subtraction_Omega_GeV4.append( cut_branch_1_Omega_GeV4[i] - cut_branch_2_Omega_GeV4[i] )

# Create interpolation function 
interpolation_function = interp1d(cut_branch_1_Cpu_GeV, branch_subtraction_Omega_GeV4)

initial_guess = 0.5*( cut_branch_1_Cpu_GeV[len(cut_branch_1_Cpu_GeV)-1] + cut_branch_1_Cpu_GeV[0] )
result = root_scalar(interpolation_function, x0=initial_guess, method='newton', xtol=root_finding_absolute_error)

if(result.converged):
    transition_point_Cpu_GeV = result.root
    print("Transition point [GeV]: transition_point_Cpu=", transition_point_Cpu_GeV)
else:
    print("I was not able to find the transition point for this temperature!")


#################################################################


transition_point_sigma_GeV = []
auxiliar_list = []
for i in range(0, len(sigma_GeV)):
    auxiliar_list.append(Cpu_GeV[i] - transition_point_Cpu_GeV)

for i in range(0, len(auxiliar_list)-1):
    if(auxiliar_list[i]>0 and auxiliar_list[i+1]<0):
        transition_point_sigma_GeV.append(sigma_GeV[i])
    elif(auxiliar_list[i]<0 and auxiliar_list[i+1]>0):
        transition_point_sigma_GeV.append(sigma_GeV[i])

transition_point_sigma_GeV.sort(reverse=True)


#FIND SIGMA FIELD POINTS AT THE TRANSITION
interpolation_y = []
for i in range (0, len(Cpu_GeV)):
    interpolation_y.append( Cpu_GeV[i] - transition_point_Cpu_GeV )
interpolation_function = interp1d(sigma_GeV, interpolation_y)


for i in range (0, len(transition_point_sigma_GeV)):
    initial_guess = transition_point_sigma_GeV[i]
    result = root_scalar(interpolation_function, x0=initial_guess, method='newton', xtol=root_finding_absolute_error)
    if(result.converged):
        transition_point_sigma_GeV[i] = result.root
    else:
        print("I was not able to find the value of the Sigma field for the transition point for this temperature!")
    

print(transition_point_sigma_GeV)



#################################################################

#CALCULATE THE SPINODAL POINTS INTERPOLATING DATA

#CHECK DATA IF ONLY DATA POINTS WHERE SIGMA INCREASES ARE BEING USED
for i in range(0, len(sigma_GeV)-1):
    if( sigma_GeV[::-1][i]>sigma_GeV[::-1][i+1] ):
        print("Problem! Sigma field is increasing after being sorted!")



#INTERPOLATE SIGMA vs MU
sigma_vs_omega_interpolation = CubicSpline(sigma_GeV[::-1], Omega_GeV4[::-1])


#CALULATE DERIVATIVE TO SEARCH FOR THE EXTREMA

spinodal_points_sigma = []
for i in range(0, len(sigma_GeV)-1):
    if( sigma_vs_omega_interpolation.derivative()(sigma_GeV[i])>0 and sigma_vs_omega_interpolation.derivative()(sigma_GeV[i+1])<0):
        spinodal_points_sigma.append(sigma_GeV[i])
    elif( sigma_vs_omega_interpolation.derivative()(sigma_GeV[i])<0 and sigma_vs_omega_interpolation.derivative()(sigma_GeV[i+1])>0):
        spinodal_points_sigma.append(sigma_GeV[i])


for i in range(0, len(spinodal_points_sigma)):
    initial_guess = spinodal_points_sigma[i]
    result = root_scalar(sigma_vs_omega_interpolation.derivative(), x0=initial_guess, method='newton', xtol=root_finding_absolute_error)
    spinodal_points_sigma[i] = result.root

print(spinodal_points_sigma)


interpolation_function = CubicSpline(sigma_GeV[::-1], Cpu_GeV[::-1])
for value in spinodal_points_sigma:
    print( interpolation_function(value) )
