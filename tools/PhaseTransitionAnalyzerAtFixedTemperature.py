import numpy as np
import matplotlib.pyplot as plt
from xml.etree.ElementTree import tostring
from scipy.interpolate import CubicSpline, Akima1DInterpolator
from scipy.optimize import root_scalar


INTERMEDIARY_PNG_PLOTS_FOLDER = 'output_data/intermediary_png_plots/'


class PhaseTransitionAnalyzerAtFixedTemperature:
    def __init__(self, filename):
        self.filename = filename
        self.interpolation_method = 'cubic'
        self.root_finding_absolute_error = 1E-8
        self.build_intermediary_png_plots = False

        # Initialize lists to store the data
        self.T_GeV = []
        self.Cpu_GeV = []
        self.Cpd_GeV = []
        self.Nextrema = []
        self.BranchID = []
        self.sigma_GeV = []
        self.Mquark_GeV = []
        self.Mpion2_GeV2 = []
        self.Msigma2_GeV2 = []
        self.Omega_GeV4 = []
        self.dTOmega_GeV3 = []
        self.dCpuOmega_GeV3 = []
        self.dCpdOmega_GeV3 = []

        with open(filename, "r") as file:
            # Skip the header line
            file.readline()
            # Read each remaining line in the file
            for line in file:
                # Split the line by whitespace
                values = line.split()
                # Convert each value to float and append to respective lists
                self.T_GeV.append(float(values[0]))
                self.Cpu_GeV.append(float(values[1]))
                self.Cpd_GeV.append(float(values[2]))
                self.Nextrema.append(float(values[3]))
                self.BranchID.append(float(values[4]))
                self.sigma_GeV.append(float(values[5]))
                self.Mquark_GeV.append(float(values[6]))
                self.Mpion2_GeV2.append(float(values[7]))
                self.Msigma2_GeV2.append(float(values[8]))
                self.Omega_GeV4.append(float(values[9]))
                self.dTOmega_GeV3.append(float(values[10]))
                self.dCpuOmega_GeV3.append(float(values[11]))
                self.dCpdOmega_GeV3.append(float(values[12]))
        
        # Print some information regarding the instance of the class
        print("Analysing file", self.filename)
        print("Interpolations are going to be made using the", self.interpolation_method, "method")

        self.temperature = self.T_GeV[0]
        for temperature in self.T_GeV:
            if(temperature>self.temperature or temperature<self.temperature):
                exit("Problem building PhaseTransitionAnalyzerAtFixedTemperature! The temperature is not fixed! Exiting the program!")
        print("The temperature is fixed to", self.temperature, "GeV")


        self.phase_transition_Cpu_GeV = 0.0
        self.phase_transition_sigma_GeV = []
        self.spinodals_sigma_GeV = []
        self.spinodals_Cpu_GeV = []

        print("CREATE AND SET ALL VARIABLES OF INTEREST")


    def plot_chemical_potential_vs_omega(self, plot_name='Cpu_vs_Omega_plot.png'):
        # Plot Cpu_GeV vs Omega_GeV4
        plt.plot(self.Cpu_GeV, self.Omega_GeV4, marker='o', linestyle='-')
        plt.xlabel('Cpu [GeV]')
        plt.ylabel('Omega [GeV^4]')
        plt.title('Cpu vs Omega')
        plt.grid(True)
        plt.savefig(plot_name)
        plt.clf() # Clean up before creating another plot


    def calculate_phase_transition_Cpu_GeV(self):
        # Check if there are at leas 5 points inside the phase transition. A point inside the phase transition corresponds to 3 solutions, thus the division by 3!
        number_extrema_equal_1 = 0
        number_extrema_equal_3 = 0
        for number in self.Nextrema:
            if(number==1):
                number_extrema_equal_1 += 1
            elif(number==3):
                number_extrema_equal_3 +=1
        if( int(number_extrema_equal_3/3)<5 ):
            exit("Not enough points with inside the phase transition in order to define it! Exiting the program!")

        # Create two lists to separate branches in the Gibbs construction
        branch_1_Cpu_GeV = []
        branch_2_Cpu_GeV = []
        branch_1_Omega_GeV4 = []
        branch_2_Omega_GeV4 = []

        in_branch_1 = True
        in_branch_2 = False
        for i in range(1, len(self.Cpu_GeV)-2):
            if( self.Cpu_GeV[i]==self.Cpu_GeV[i-1] and in_branch_1 ):
                in_branch_1 = False
            
            if( in_branch_1 ):
                branch_1_Cpu_GeV.append(self.Cpu_GeV[i])
                branch_1_Omega_GeV4.append(self.Omega_GeV4[i])

            if( self.Cpu_GeV[i]==self.Cpu_GeV[i+1] and not in_branch_1 ):
                in_branch_2 = True
            
            if( in_branch_2 ):
                branch_2_Cpu_GeV.append(self.Cpu_GeV[i+1])
                branch_2_Omega_GeV4.append(self.Omega_GeV4[i+1])

        print("WORK ON THIS!")
        if(self.build_intermediary_png_plots):
            plt.plot(branch_1_Cpu_GeV, branch_1_Omega_GeV4, marker='o', linestyle='-')
            plt.plot(branch_2_Cpu_GeV, branch_2_Omega_GeV4, marker='o', linestyle='-')
            plt.xlabel('Cpu [GeV]')
            plt.ylabel('Omega [GeV^4]')
            plt.title('Cpu vs Omega')
            plt.grid(True)
            plot_name = 'Cpu_vs_Omega_plot_branches_T' + str(self.temperature) + '.png'
            plt.savefig(INTERMEDIARY_PNG_PLOTS_FOLDER + plot_name)
            plt.clf() # Clean up before creating another plot

        # Calculate the minimum and maximum in the X pattern and subtract branches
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

        print("WORK ON THIS!")
        if(self.build_intermediary_png_plots):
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

        # Create interpolation function and find its zero
        if self.interpolation_method == 'cubic':
            interpolation_function = CubicSpline(cut_branch_1_Cpu_GeV, branch_subtraction_Omega_GeV4)
        elif self.interpolation_method == 'akima':
            interpolation_function = Akima1DInterpolator(cut_branch_1_Cpu_GeV, branch_subtraction_Omega_GeV4)
        else:
            raise ValueError(f"Unsupported interpolation method: {self.interpolation_method}")

        lower_bound = cut_branch_1_Cpu_GeV[0]
        upper_bound = cut_branch_1_Cpu_GeV[len(cut_branch_1_Cpu_GeV)-1]
        result = root_scalar(interpolation_function, bracket=[lower_bound, upper_bound], method='brentq', xtol=self.root_finding_absolute_error)

        if(result.converged):
            self.phase_transition_Cpu_GeV = result.root
            print("The phase transition chemical potential (up quark) is [GeV] =", self.phase_transition_Cpu_GeV)
        else:
            print("I was not able to find phase transition chemical potential (up quark) this temperature!")


    def calculate_phase_transition_sigma_GeV(self):
        # Create list containing the subtraction of the list of chemical potentials with the chemical potential at the transition
        Cpu_minus_Cpu_at_transition_GeV = []
        for i in range (0, len(self.Cpu_GeV)):
            Cpu_minus_Cpu_at_transition_GeV.append(self.Cpu_GeV[i] - self.phase_transition_Cpu_GeV)

        # Find the indexes at which the previous list changes sign: these correspond 
        index_before_change_of_sign = []
        for i in range(0, len(Cpu_minus_Cpu_at_transition_GeV)-1):
            if( Cpu_minus_Cpu_at_transition_GeV[i]>0 and Cpu_minus_Cpu_at_transition_GeV[i+1]<0 ):
                index_before_change_of_sign.append(i)
            elif( Cpu_minus_Cpu_at_transition_GeV[i]<0 and Cpu_minus_Cpu_at_transition_GeV[i+1]>0 ):
                index_before_change_of_sign.append(i)

        # Create interpolation of the sigma field versus the subtraction list created above
        if self.interpolation_method == 'cubic':
            interpolation_function = CubicSpline(self.sigma_GeV[::-1], Cpu_minus_Cpu_at_transition_GeV[::-1])
        elif self.interpolation_method == 'akima':
            interpolation_function = Akima1DInterpolator(self.sigma_GeV[::-1], Cpu_minus_Cpu_at_transition_GeV[::-1])
        else:
            raise ValueError(f"Unsupported interpolation method: {self.interpolation_method}")

        # Using the indexes at which the list changes sign, find the value of the sigma field at which the subtraction is zero
        for i in range (0, len(index_before_change_of_sign)):
            lower_bound_index = index_before_change_of_sign[i]
            upper_bound_index = lower_bound_index + 1
            lower_bound = self.sigma_GeV[lower_bound_index]
            upper_bound = self.sigma_GeV[upper_bound_index]
            result = root_scalar(interpolation_function, bracket=[lower_bound, upper_bound], method='brentq', xtol=self.root_finding_absolute_error)
            if(result.converged):
                self.phase_transition_sigma_GeV.append(result.root)
            else:
                print("I was not able to find the value of the sigma field for the phase transition for this temperature!")
        
        print("The values of the sigma field at the phase transition are [GeV]:", self.phase_transition_sigma_GeV)


    def calculate_spinodals_sigma_GeV(self):
        # Check data points for increasing sigma field after sorting, this can be a problem
        points_increasing_sigma = 0
        for i in range(0, len(self.sigma_GeV)-1):
            if( self.sigma_GeV[::-1][i]>self.sigma_GeV[::-1][i+1] ):
                points_increasing_sigma += 1
        if( points_increasing_sigma>0 ):
            print("ERROR: I have detected that the sigma field is increasing after being sorted! This happened for", points_increasing_sigma, "points!")

        # Interpolate sigma vs chemical potential
        if self.interpolation_method == 'cubic':
            sigma_vs_omega_interpolation = CubicSpline(self.sigma_GeV[::-1], self.Omega_GeV4[::-1])
        elif self.interpolation_method == 'akima':
            sigma_vs_omega_interpolation = Akima1DInterpolator(self.sigma_GeV[::-1], self.Omega_GeV4[::-1])
        else:
            raise ValueError(f"Unsupported interpolation method: {self.interpolation_method}")
        
        # Search for the index exactly before the extrema point by calculating the derivative
        index_before_extrema = []
        for i in range(0, len(self.sigma_GeV)-1):
            if( sigma_vs_omega_interpolation.derivative()(self.sigma_GeV[i])>0 and sigma_vs_omega_interpolation.derivative()(self.sigma_GeV[i+1])<0):
                index_before_extrema.append(i)
            elif( sigma_vs_omega_interpolation.derivative()(self.sigma_GeV[i])<0 and sigma_vs_omega_interpolation.derivative()(self.sigma_GeV[i+1])>0):
                index_before_extrema.append(i)

        # Use root finding algorithm to search for the zero of the derivative, i.e., the extrema point
        for i in range(0, len(index_before_extrema)):
            lower_bound_index = index_before_extrema[i]
            upper_bound_index = lower_bound_index + 1
            lower_bound = self.sigma_GeV[lower_bound_index]
            upper_bound = self.sigma_GeV[upper_bound_index]
            result = root_scalar(sigma_vs_omega_interpolation.derivative(), bracket=[lower_bound, upper_bound], method='brentq', xtol=self.root_finding_absolute_error)
            if(result.converged):
                self.spinodals_sigma_GeV.append(result.root)
            else:
                print("I was not able to calculate the sigma field of the spinodals for this temperature!")

        print("The sigma field of the spinodals are [GeV]:", self.spinodals_sigma_GeV)


    def calculate_spinodals_Cpu_GeV(self):
        # Check if the sigma field of the spinodals were calculated
        if( len(self.spinodals_sigma_GeV)>0 ):
        # Interpolate sigma vs chemical potential
            if self.interpolation_method == 'cubic':
                sigma_vs_Cpu_interpolation = CubicSpline(self.sigma_GeV[::-1], self.Cpu_GeV[::-1])
            elif self.interpolation_method == 'akima':
                sigma_vs_Cpu_interpolation = Akima1DInterpolator(self.sigma_GeV[::-1], self.Cpu_GeV[::-1])
            else:
                raise ValueError(f"Unsupported interpolation method: {self.interpolation_method}")
            
            self.spinodals_Cpu_GeV = sorted( sigma_vs_Cpu_interpolation(self.spinodals_sigma_GeV) )
            print("The chemical potential (up quark) of the spinodals are [GeV]:", self.spinodals_Cpu_GeV)

        else:
            print("I was not able to calculate the chemical potential (up quark) of the spinodals for this temperature!")


    def calculate_all(self):
        # Calculate all the quantities of interest
        self.calculate_phase_transition_Cpu_GeV()
        self.calculate_phase_transition_sigma_GeV()
        self.calculate_spinodals_sigma_GeV()
        self.calculate_spinodals_Cpu_GeV()
