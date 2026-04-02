

#Here we will write a very basic script that will produce a star.dat file from an input MESA file. GENEC will be added in due time.



import numpy as np
import pandas as pd

import argparse

#Get astrophysical constants
R_sun = 6.9551e10  # cm
M_sun = 1.9885e33  # g
G_const = 6.67430e-8  # cm^3 g^-1



species_dict = {
    (0,1): {
        "mesa": "neut",
        "genec": "neut",
    },
    (1, 1): {
        "mesa": "h1",
        "genec": "H1",
    },
    (2, 3): {
        "mesa": "he3",
        "genec": "He3",
    },
    (2, 4): {
        "mesa": "he4",
        "genec": "He4",
    },
    (6, 12): {
        "mesa": "c12",
        "genec": "C12",
    },
    (7, 14): {
        "mesa": "n14",
        "genec": "N14",
    },
    (8, 16): {
        "mesa": "o16",
        "genec": "O16",
    },
    (10, 20): {
        "mesa": "ne20",
        "genec": "Ne20",
    },
    (12, 24): {
        "mesa": "mg24",
        "genec": "Mg24",
    },
    (14, 28): {
        "mesa": "si28",
        "genec": "Si28",
    },
    (16, 32): {
        "mesa": "s32",
        "genec": "S32",
    },
    (18, 36): {
        "mesa": "ar36",
        "genec": "Ar36",
    },
    (20, 40): {
        "mesa": "ca40",
        "genec": "Ca40",
    },
    ( 22, 44): {
        "mesa": "ti44",
        "genec": "Ti44",
    },
    (24, 48): {
        "mesa": "cr48",
        "genec": "Cr48",
    },
    (24,56): {
        "mesa": "cr56",
        "genec": "Cr56",
    },
    (26, 52): {
        "mesa": "fe52",
        "genec": "Fe52",
    },
    (26, 54): {
        "mesa": "fe54",
        "genec": "Fe54",
    },
    (26, 56): {
        "mesa": "fe56",
        "genec": "Fe56",
    },
    (28, 56): {
        "mesa": "ni56",
        "genec": "Ni56",
    },
}


def produce_star_dat(input_file, output_path,file_format='MESA', verbose=False):





    #All qunataties are written from surface to core so we will reverse.

    if file_format == 'MESA':
        #Load MESA file using pandas
        struc_new = pd.read_fwf(input_file,skiprows=5,header=0,sep='\s+',infer_nrows=1000)

        #Quantites are r / rho / T / Ye / P / - / - / -  Vx / Omega / Bpol / Btor


        r = np.flip(struc_new['radius'].values * R_sun)  # cm
        rho = np.flip(10**struc_new['logRho'].values)  # g cm^-3
        T = np.flip(10**struc_new['logT'].values)  # K
        Ye = np.flip(struc_new['ye'].values)  # dimensionless
        P = np.flip(10**struc_new['logP'].values)  # dyn cm^-2
        #Skip
        #Skip
        #Skip
        Vx = np.flip(struc_new['velocity'].values)  # cm s^-1
        Omega = np.flip(struc_new['omega'].values)  # rad s^-1

        #Filter out values lower than 0 in Bpol and Btor

        Bpol_unfiltered = np.flip(struc_new['dynamo_log_B_r'].values)  # G
        Btor_unfiltered = np.flip(struc_new['dynamo_log_B_phi'].values)  # G

        Bpol = np.zeros_like(Bpol_unfiltered)
        Btor = np.zeros_like(Btor_unfiltered)
        #Filter.
        for i in range(len(Bpol_unfiltered)):
            if Bpol_unfiltered[i] < 0:
                Bpol[i] = 0.0
            else:
                Bpol[i] = 10**Bpol_unfiltered[i]/(np.sqrt(4*np.pi))

            if Btor_unfiltered[i] < 0:
                Btor[i] = 0.0
            else:
                Btor[i] = 10**Btor_unfiltered[i]/(np.sqrt(4*np.pi))
        
        #Wrtie to output file with the first column indexed from 0 to N-1. Constant spacing between cloumns and same significant figures.
        #Put 4 spaces between columns. and format of numbers like:4.966647113751357793808e+08
        #Empty column of zeros
        zero_col = np.zeros_like(r)
        N = len(r)
        with open(output_path+'star.dat', 'w') as f:
            for i in range(N):
                f.write(f"{i:4d}    {r[i]:.18e}    {rho[i]:.18e}    {T[i]:.18e}    {Ye[i]:.18e}    {P[i]:.18e}    {zero_col[i]:.18e}    {zero_col[i]:.18e}    {zero_col[i]:.18e}    {Vx[i]:.18e}    {Omega[i]:.18e}    {Bpol[i]:.18e}    {Btor[i]:.18e}\n")
        

        print(f"star.dat file produced successfully: {output_path}star.dat")
        return N
    

def produce_nuclei_dat(input_file,nuclei_list,output_path,file_format='MESA', verbose=False):


    if file_format == 'MESA':
        #Load MESA file using pandas
        struc_new = pd.read_fwf(input_file,skiprows=5,header=0,sep='\s+',infer_nrows=1000)

        N = len(struc_new)

        #Load all species in matrix.
        species_matrix = np.zeros((N,len(nuclei_list)))

        for j,species in enumerate(nuclei_list):
            z = species[0]
            a = species[1]
            if (z,a) in species_dict:
                mesa_name = species_dict[(z,a)]['mesa']
                if mesa_name =='h1':
                    #Add prot to h1
                    species_matrix[:,j] = np.flip(struc_new[mesa_name].values)+np.flip(struc_new['prot'].values)
                else:
                    species_matrix[:,j] = np.flip(struc_new[mesa_name].values)
            else:
                print(f"Species with Z={z} and A={a} not found in species_dict. Filling with zeros.")
                species_matrix[:,j] = np.zeros(N)

        #First check deviation from 1 in the sum of abundances


        if len(nuclei_list) == 16:
            # forgotten_species = ['he3','n14','cr56','fe56']
            for i in range(N):
                sum_Yi = np.sum(species_matrix[i,:])
                if not np.isclose(sum_Yi, 1.0, atol=1e-6) and verbose:
                    print(f"Warning: Cell {i} sum of abundances = {sum_Yi:.6e}, deviates from 1.0 by {sum_Yi - 1.0:.6e}")
            #Put cr 56 and fe56 in fe52 and fe54 respectively and he3 into he4 and n14 into c12
            he3 = np.flip(struc_new['he3'].values)
            n14 = np.flip(struc_new['n14'].values)
            cr56 = np.flip(struc_new['cr56'].values)
            fe56 = np.flip(struc_new['fe56'].values)
            for i in range(N):  
                #he3 into he4
                species_matrix[i,2] += he3[i]
                #n14 into c12
                species_matrix[i,3] += n14[i]
                #cr56 into fe52
                species_matrix[i,13] += cr56[i]
                #fe56 into ni56
                species_matrix[i,15] += fe56[i]

                #Recheck sum
                sum_Yi = np.sum(species_matrix[i,:])
                if verbose:
                    print(f"After adjustments: Cell {i} sum of abundances = {sum_Yi:.6e}")

            #Special setup for the 16 network first read in Ye.
            Ye = np.flip(struc_new['ye'].values)  # dimensionless
            #For each cell find the difference between Ye and the calculated Ye from species_matrix
            for i in range(N):
                Ye_calc = 0.0
                for j,species in enumerate(nuclei_list):
                    z = species[0]
                    a = species[1]
                    Yi = species_matrix[i,j]
                    Ye_calc += (z/a)*Yi
                delta_Ye = Ye_calc - Ye[i]
                if verbose:
                    print(f"Cell {i}: Ye input = {Ye[i]:.6e}, Ye calc = {Ye_calc:.6e}, delta_Ye = {delta_Ye:.6e}")
                #Adjust neutrons to account for delta_Ye
                #Find index of neutrons in nuclei_list
                for j,species in enumerate(nuclei_list):
                    if (species[0], species[1]) == (0,1):
                        neutron_index = j
                        break
                #Adjust neutron abundance
                species_matrix[i,neutron_index] += 2*delta_Ye

                #Find most abundant species and remove same amount from it to keep sum 1.0
                argmax_sp = np.argmax(species_matrix[i,:])
                #If species is fe54 put into fe52 instead
                if nuclei_list[argmax_sp][0] == 26 and nuclei_list[argmax_sp][1] == 54:
                    #Find the second largest species
                    copy_argmax = species_matrix[i,argmax_sp]
                    species_matrix[i,argmax_sp] = 0.0  # Temporarily set to zero
                    argmax_sp_new = np.argmax(species_matrix[i,:])  
                    species_matrix[i,argmax_sp] = copy_argmax  # Restore original value
                    species_matrix[i,argmax_sp_new] -= 2*delta_Ye
                else:
                    species_matrix[i,argmax_sp] -= 2*delta_Ye

            for i in range(N):
                Ye_calc = 0.0
                for j,species in enumerate(nuclei_list):
                    z = species[0]
                    a = species[1]
                    Yi = species_matrix[i,j]
                    Ye_calc += (z/a)*Yi
                delta_Ye = Ye_calc - Ye[i]
                if verbose:
                    print(f"Cell {i}: Ye input = {Ye[i]:.6e}, Ye calc = {Ye_calc:.6e}, delta_Ye = {delta_Ye:.6e}")

            #Check sum again
            print(nuclei_list)


    
            
   


        #Write to output file, first line is index of cell second is radius value then all speices
        r = np.flip(struc_new['radius'].values * R_sun)  # cm

        with open(output_path+'nuclei_28.dat', 'w') as f:
            for i in range(N):
                f.write(f"{i:4d}    {r[i]:.18e}")
                for j in range(len(nuclei_list)):
                    f.write(f"    {species_matrix[i,j]:.18e}")
                f.write("\n")

        print(f"nuclei.dat file produced successfully: {output_path}nuclei.dat")
        return N





def produce_heger_pars(N,output_path, verbose=False):

#Heger file should look like this:
#        1       25000
#        1       1
#        1       1
# &Heger_pars
#   heger_nx =          25000
#/


    with open(output_path+'Heger.pars', 'w') as f:
        f.write(f"        1       {N}\n")
        f.write(f"        1       1\n")
        f.write(f"        1       1\n")
        f.write(" &Heger_pars\n")
        f.write(f"   heger_nx =          {N}\n")
        f.write("/\n")
    
    print(f"Heger.pars file produced successfully: {output_path}Heger.pars")
    return


def read_nuclei_pars(pars_file, verbose=False):


    #We need to look in file for the line anuc = and znuc =
    #Store that info in and use the dictonary to get the list of names.

    anuc = []
    znuc = []
    inuc = []

    with open(pars_file, 'r') as f:
        lines = f.readlines()
        #Anuc line is formatted as follows: anuc = 56, 16, 28, 12, 32,  4, 20, 48, 24, 36, 40,  1, 44,  1, 14,  3, 54, 56, 56, 52
        for line in lines:
            if line.startswith(' anuc ='):
                anuc_line = line
            if line.startswith(' znuc ='):
                znuc_line = line
            #Read inuc line to now order of species.
            if line.startswith(' inuc ='):
                inuc_line = line

    #Parse anuc line
    anuc_values = anuc_line.split('=')[1].strip().split(',')
    for val in anuc_values:
        anuc.append(int(val.strip()))
    #Parse znuc line
    znuc_values = znuc_line.split('=')[1].strip().split(',')
    for val in znuc_values:
        znuc.append(int(val.strip()))

    inuc_values = inuc_line.split('=')[1].strip().split(',')
    for val in inuc_values:
        inuc.append(int(val.strip()))

    #Return a list of tuples order by inuc
    nuclei_list = np.zeros((len(inuc),2),dtype=int)

    for i in range(len(inuc)):
        index = inuc[i]
        z = znuc[i]
        a = anuc[i]
        nuclei_list[index-1,0] = z
        nuclei_list[index-1,1] = a
 
    # print(nuclei_list)
    return nuclei_list



if __name__ == "__main__":

    
    parser = argparse.ArgumentParser()

    parser.add_argument('--input_file', type=str, required=True,
                        help='Path to input file')

    parser.add_argument('--output_path', type=str, required=True,
                        help='Path to output directory')
    
    #Add optional verbose flag
    parser.add_argument('--verbose', action='store_true',
                        help='Enable verbose output')
    


    args = parser.parse_args()

    input_file = args.input_file
    output_path = args.output_path

    verbose = args.verbose



    N = produce_star_dat(input_file, output_path,file_format='MESA', verbose=verbose)

    pars_file = 'data/nuclei_28.pars'
    nuclei_list = read_nuclei_pars(pars_file, verbose=verbose)

    N = produce_nuclei_dat(input_file, nuclei_list, output_path, verbose=verbose)

    produce_heger_pars(N,output_path, verbose=verbose)
