#First we need to read in 3D model.



import numpy as np
import pandas as pd

import argparse

import h5py

import matplotlib.pyplot as plt

from scipy.interpolate import CubicSpline

from scipy.interpolate import PchipInterpolator

def interpolate_data_cubic(old_grid, new_grid, data):
    cs = CubicSpline(old_grid, data, bc_type='natural')
    return cs(new_grid)

def interpolate_data(old_grid, new_grid, data):
    """
    Interpolate data from old grid to new grid.

    Parameters:
    old_grid (np.ndarray): The original grid points.
    new_grid (np.ndarray): The new grid points to interpolate onto.
    data (np.ndarray): The data values on the old grid.

    Returns:
    np.ndarray: The interpolated data values on the new grid.
    """
    return np.interp(new_grid, old_grid, data)


# def interpolate_Btheta_flux(r_old_l,r_old_r, r_new_l,r_new_r, Btheta_old, theta_c, dphi):
#     """
#     Flux-conservative radial interpolation of Btheta.

#     Parameters
#     ----------
#     r_old_l : old radial left face array
#     r_old_r : old radial right face array
#     r_new_l : new radial left face array
#     r_new_r : new radial right face array
#     Btheta_old : array [..., Nr_old]
#     theta_c : theta cell center (scalar or array)
#     dphi : phi cell width (scalar)

#     Returns
#     -------
#     Btheta_new : array [..., Nr_new]
#     """
#     # Old and new face areas
#     Atheta_old = 0.5 * (r_old_l[:]**2 - r_old_r[:]**2) * np.sin(theta_c) * dphi
#     Atheta_new = 0.5 * (r_new_l[:]**2 - r_new_r[:]**2) * np.sin(theta_c) * dphi

#     # Old flux
#     flux_old = Btheta_old * Atheta_old

#     # Interpolate flux
#     flux_new = np.interp(r_new_l, r_old_l, flux_old)

#     # Recover Btheta
#     Btheta_new = flux_new / Atheta_new

#     return Btheta_new




# def interpolate_Bphi_flux(
#     r_old_l, r_old_r,
#     r_new_l, r_new_r,
#     Bphi_old,
#     dtheta
# ):
#     """
#     Flux-conservative radial interpolation of Bphi.

#     Parameters
#     ----------
#     r_old_l, r_old_r : old radial face arrays
#     r_new_l, r_new_r : new radial face arrays
#     Bphi_old         : array [..., Nr_old]
#     dtheta           : theta cell width (scalar or array)

#     Returns
#     -------
#     Bphi_new : array [..., Nr_new]
#     """
#     # Old and new face areas
#     Aphi_old = (r_old_r - r_old_l )
#     Aphi_new = (r_new_r - r_new_l)  

#     # Old flux
#     flux_old = Bphi_old * Aphi_old

#     # Interpolate flux
#     flux_new = np.interp(r_new_l, r_old_l, flux_old)

#     # Recover Bphi
#     Bphi_new = flux_new / Aphi_new

#     return Bphi_new

def copy_attrs(source, dest):
    for key, value in source.attrs.items():
        dest.attrs[key] = value

    return


def divergence_calculation(Br,Btheta,Bphi,Xl,Xc,Xr,Yl,Yc,Yr,Zl,Zc,Zr):
    """
    Calculate the divergence of the magnetic field in spherical coordinates.

    Parameters:
    B (dict): A dictionary containing the magnetic field components 'Br', 'Btheta', 'Bphi'.
    r (np.ndarray): Radial grid points.
    theta (np.ndarray): Polar angle grid points.
    phi (np.ndarray): Azimuthal angle grid points.

    Returns:
    np.ndarray: The divergence of the magnetic field.
    """
    # Implementation of divergence calculation goes here
    

    # Compute divergence in spherical coordinates
    divB = np.zeros(Br.shape)

    Nr = Br.shape[2]
    Ntheta = Br.shape[1]
    Nphi = Br.shape[0]

    sin_theta = np.sin(Yc)

    ir0 = np.argmin(np.abs(Xc))+1
    itheta0 = np.argmin(np.abs(Yc))+1
    for ir in range(ir0, Nr-ir0):
        dr = Xr[ir] - Xl[ir]
        for itheta in range(itheta0, Ntheta-itheta0):
            dtheta = Yr[itheta] - Yl[itheta]
            for iphi in range(Nphi):
                dphi = Zr[iphi] - Zl[iphi]

                Arl = Xl[ir]**2 * (np.cos(Yl[itheta]) - np.cos(Yr[itheta])) * (Zr[iphi] - Zl[iphi])
                Arr = Xr[ir]**2 * (np.cos(Yl[itheta]) - np.cos(Yr[itheta])) * (Zr[iphi] - Zl[iphi])

                Atl = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * np.sin(Yl[itheta]) * (Zr[iphi] - Zl[iphi])
                Atr = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * np.sin(Yr[itheta]) * (Zr[iphi] - Zl[iphi])

                Apl = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * (Yr[itheta] - Yl[itheta])
                Apr = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * (Yr[itheta] - Yl[itheta])

                cell_volume = 1/3 * (Xr[ir]**3 - Xl[ir]**3) * (np.cos(Yl[itheta]) - np.cos(Yr[itheta])) * (dphi)

                # cell_volume = Xc[ir]**2 * sin_theta[itheta] * dr * dtheta * (dphi)



                dBdx = (Br[iphi, itheta, ir+1] * Arr - Br[iphi, itheta, ir] * Arl) 
                dBdy = (Btheta[iphi, itheta+1, ir] * Atr - Btheta[iphi, itheta, ir] * Atl) 
                dBdz = (Bphi[(iphi+1)%Nphi, itheta, ir] * Apr - Bphi[(iphi)%Nphi, itheta, ir] * Apl)

                divB[iphi, itheta, ir] = (dBdx + dBdy + dBdz) / cell_volume

    return divB



def reconstruct_Br(Btheta,Bphi,Xl,Xc,Xr,Yl,Yc,Yr,Zl,Zc,Zr):
    """
    Reconstruct Br from Btheta and Bphi using the divergence-free condition.

    Parameters:
    Btheta (np.ndarray): The theta component of the magnetic field.
    Bphi (np.ndarray): The phi component of the magnetic field.
    r (np.ndarray): Radial grid points.
    theta (np.ndarray): Polar angle grid points.
    phi (np.ndarray): Azimuthal angle grid points.

    Returns:
    np.ndarray: The reconstructed radial component of the magnetic field.
    """
    Nr = Btheta.shape[2]
    Ntheta = Btheta.shape[1]
    Nphi = Btheta.shape[0]

    Br_reconstructed = np.zeros(Btheta.shape)
    

    sin_theta = np.sin(Yc)

    #Find first place where r is above zero.
    ir0 = np.argmin(np.abs(Xc))+1

    for ir in range(ir0, Nr-1):
        
        dr = Xr[ir] - Xl[ir]
        for itheta in range(1, Ntheta-1):
            dtheta = Yr[itheta] - Yl[itheta]
            for iphi in range(Nphi):
                dphi = Zr[iphi] - Zl[iphi]

                Arl = Xl[ir]**2 * (np.cos(Yl[itheta]) - np.cos(Yr[itheta])) * (Zr[iphi] - Zl[iphi])
                Arr = Xr[ir]**2 * (np.cos(Yl[itheta]) - np.cos(Yr[itheta])) * (Zr[iphi] - Zl[iphi])

                Atl = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * np.sin(Yl[itheta]) * (Zr[iphi] - Zl[iphi])
                Atr = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * np.sin(Yr[itheta]) * (Zr[iphi] - Zl[iphi])

                Apl = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * (Yr[itheta] -Yl[itheta])
                Apr = 0.5 * (Xr[ir]**2 - Xl[ir]**2) * (Yr[itheta] - Yl[itheta])

                cell_volume = Xc[ir]**2 * sin_theta[itheta] * dr * dtheta * (dphi)

                dBdy = (Btheta[iphi, itheta+1, ir] * Atr - Btheta[iphi, itheta, ir] * Atl) 
                dBdz = (Bphi[(iphi+1)%Nphi, itheta, ir] * Apr - Bphi[iphi, itheta, ir] * Apl)
                # print("iphi, itheta, ir:", dphi,dBdy,dBdz,Br_reconstructed[iphi, itheta, ir-1],Arl,Arr)
                Br_reconstructed[iphi, itheta, ir+1] = ( - dBdy - dBdz + Br_reconstructed[iphi, itheta, ir]*Arl ) / Arr

    return Br_reconstructed



if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Map 3D model to new grid."
    )

    parser.add_argument(
        "--input_3D",
        type=str,
        required=True,
        help="Path to input 3D model file.",
    )

    parser.add_argument(
        "--output_path",
        type=str,
        required=True,
        help="Path to output file.",
    )

    parser.add_argument(
        "--output_grid",
        type=str,
        required=True,
        help="Path to output grid file.",
    )



    args = parser.parse_args()

    #Open hdf5 file and read data

    input_3D = args.input_3D

    output_grid = args.output_grid

    output_path = args.output_path

    data = h5py.File(input_3D, 'r')
    #There are cetrain fields that can just be directly copied. These are Indices, Parameters, Y, Z

    indices = data['Indices']
    parameters = data["Parameters"]
    Y = data["Y"]
    Z = data["Z"]

    #Load X details as that is the old grid.
    Xl = data["X/znl"][:]
    Xr = data["X/znr"][:]
    Xc = data["X/znc"][:]

    Yl = data["Y/znl"][:]
    Yr = data["Y/znr"][:]
    Yc = data["Y/znc"][:]

    Zl = data["Z/znl"][:]
    Zr = data["Z/znr"][:]
    Zc = data["Z/znc"][:]



    #Now write to new hdf5 file
    with h5py.File(output_path, "w") as f_out:
        #Copy over indices, parameters, Y, Z
        indices_out = f_out.create_group("Indices")
        copy_attrs(indices, indices_out)
        for key in indices.keys():
            indices_out.create_dataset(key, data=indices[key][:])

        parameters_out = f_out.create_group("Parameters")
        copy_attrs(parameters, parameters_out)
        for key in parameters.keys():
            parameters_out.create_dataset(key, data=parameters[key][:])

        Y_out = f_out.create_group("Y")
        copy_attrs(Y, Y_out)
        for key in Y.keys():
            Y_out.create_dataset(key, data=Y[key][:])

        Z_out = f_out.create_group("Z")
        copy_attrs(Z, Z_out)
        for key in Z.keys():
            Z_out.create_dataset(key, data=Z[key][:])
    #Fields hydro thd contain subfields that are directly copiable. The only one that isn't is data whcih we need to interpolate.

    #The grid file is a text file with the first column being the indices the next being Xl, Xc, Xr.
    grid_data = pd.read_fwf(output_grid, header=None,names=['index','Xl','Xc','Xr'],infer_nrows=300)

    new_idx = grid_data['index'].values
    new_Xl = grid_data['Xl'].values
    new_Xc = grid_data['Xc'].values
    new_Xr = grid_data['Xr'].values




    #Create group X which contains the new grid
    new_iplx = np.float64(1)
    new_iprx = np.float64(len(new_Xr))
    new_itlx = np.float64(new_idx[0])
    new_itrx = np.float64(new_idx[-1])

    with h5py.File(output_path, "a") as f_out:
        X_out = f_out.create_group("X")
        X_out.create_dataset('iplx', data=new_iplx)
        X_out.create_dataset('iprx', data=new_iprx)
        X_out.create_dataset('itlx', data=new_itlx)
        X_out.create_dataset('itrx', data=new_itrx)
        X_out.create_dataset("znl", data=new_Xl)
        X_out.create_dataset("znc", data=new_Xc)
        X_out.create_dataset("znr", data=new_Xr)




    #Open hydro thd group and copy over all subgroups except data
    hydro = data['hydro']

    with h5py.File(output_path, "a") as f_out:
        hydro_out = f_out.create_group("hydro")
        copy_attrs(hydro, hydro_out)
        for key in hydro.keys():
            if key != "data":
                hydro_out.create_dataset(key, data=hydro[key][:])

        #Now interpolate data
        data_old = hydro['data'][:]
        #data_old shape is (Nz,Ny,Nx,num_vars)
        Nz, Ny, Nx, num_vars = data_old.shape
        data_new = np.zeros((Nz, Ny, len(new_Xc), num_vars))
        for iz in range(Nz):
            for iy in range(Ny):
                for ivar in range(num_vars):
                    data_new[iz, iy, :, ivar] = interpolate_data(Xc, new_Xc, data_old[iz, iy, :, ivar])

        hydro_out.create_dataset("data", data=data_new)

        thd = data['thd']
        with h5py.File(output_path, "a") as f_out:
            thd_out = f_out.create_group("thd")
            copy_attrs(thd, thd_out)
            for key in thd.keys():
                if key != "data":
                    thd_out.create_dataset(key, data=thd[key][:])
                
            #Now interpolate data
            data_old = thd['data'][:]
            #data_old shape is (Nz,Ny,Nx,num_vars)
            Nz, Ny, Nx, num_vars = data_old.shape
            data_new = np.zeros((Nz, Ny, len(new_Xc), num_vars))
            for iz in range(Nz):
                for iy in range(Ny):
                    for ivar in range(num_vars):
                        data_new[iz, iy, :, ivar] = interpolate_data(Xc, new_Xc, data_old[iz, iy, :, ivar])
            thd_out.create_dataset("data", data=data_new)

        gravpot = data['gravpot']

        with h5py.File(output_path, "a") as f_out:
            #Intepolate gravpot data
            data_old = gravpot['data'][:]
            #data_old shape is (Nz,Ny,Nx)
            Nz, Ny, Nx = data_old.shape
            data_new = np.zeros((Nz, Ny, len(new_Xc)))
            for iz in range(Nz):
                for iy in range(Ny):
                    data_new[iz, iy, :] = interpolate_data(Xc, new_Xc, data_old[iz, iy, :])
            gravpot_out = f_out.create_group("gravpot")
            copy_attrs(gravpot, gravpot_out)
            gravpot_out.create_dataset("data", data=data_new)

        Gw = data['GW']
        #Here we want to copy Q20_mom and Q20_rho but interpolate Q20_mom_r and Q20_rho_r
        with h5py.File(output_path, "a") as f_out:
            Gw_out = f_out.create_group("GW")
            copy_attrs(Gw, Gw_out)
            for key in Gw.keys():
                if key in ['Q20_mom', 'Q20_rho']:
                    Gw_out.create_dataset(key, data=Gw[key][:])
                elif key in ['Q20_mom_r', 'Q20_rho_r']:
                    data_old = Gw[key][:]
                    data_new = interpolate_data(Xc, new_Xc, data_old)
                    Gw_out.create_dataset(key, data=data_new)   

    #Lets load in the magnetic field at cell interfaces from mag_CT

    mag_CT = data['mag_CT']

    Bx_interface_old = mag_CT['data'][:,:,:,0]  # Shape (Nz, Ny, Nx+1)
    By_interface_old = mag_CT['data'][:,:,:,1]
    Bz_interface_old = mag_CT['data'][:,:,:,2]

    #We will fix By and Bz by interpolating them to the new grid
    By_interface_new  = np.zeros((Nz, Ny, len(new_Xl)))
    Bz_interface_new  = np.zeros((Nz, Ny, len(new_Xl)))
    print(np.shape(By_interface_new))
    for iz in range(Nz):
        for iy in range(Ny):
            By_interface_new[iz, iy, :] = interpolate_data(Xl, new_Xl, By_interface_old[iz, iy, :])
            Bz_interface_new[iz, iy, :] = interpolate_data(Xl, new_Xl, Bz_interface_old[iz, iy, :])

    
    divB_old = divergence_calculation(Bx_interface_old, By_interface_old, Bz_interface_old,Xl,Xc,Xr,Yl,Yc,Yr,Zl,Zc,Zr)


    Bx_interface_new = reconstruct_Br(By_interface_new, Bz_interface_new,new_Xl,new_Xc,new_Xr,Yl,Yc,Yr,Zl,Zc,Zr)

    print("Reconstructed Bx_interface_new")


    divB_new = divergence_calculation(Bx_interface_new, By_interface_new, Bz_interface_new,new_Xl,new_Xc,new_Xr,Yl,Yc,Yr,Zl,Zc,Zr)

  
    print("Calculated divB_new")
    print("Max divB_old:", np.max(np.abs(divB_old[0,4:-4,4:-4])))
    print("Max divB_new:", np.max(np.abs(divB_new[0,4:-4,4:-4])))



    with h5py.File(output_path, "a") as f_out:
        mag_CT_out = f_out.create_group("mag_CT")
        copy_attrs(mag_CT, mag_CT_out)
        Bx_interface_new_expanded = np.expand_dims(Bx_interface_new, axis=-1)
        By_interface_new_expanded = np.expand_dims(By_interface_new, axis=-1)
        Bz_interface_new_expanded = np.expand_dims(Bz_interface_new, axis=-1)
        mag_data_new = np.concatenate((Bx_interface_new_expanded, By_interface_new_expanded, Bz_interface_new_expanded), axis=-1)
        mag_CT_out.create_dataset("data", data=mag_data_new)

        #Copy over mag_vol with interpolation
        mag_vol = data['mag_vol']
        data_old = mag_vol['data'][:]
        #data_old shape is (Nz,Ny,Nx,num_vars)
        Nz, Ny, Nx, num_vars = data_old.shape
        data_new = np.zeros((Nz, Ny, len(new_Xc), num_vars))
        for iz in range(Nz):
            for iy in range(Ny):
                for ivar in range(num_vars):
                    data_new[iz, iy, :, ivar] = interpolate_data(Xc, new_Xc, data_old[iz, iy, :, ivar])
        mag_vol_out = f_out.create_group("mag_vol")
        copy_attrs(mag_vol, mag_vol_out)
        mag_vol_out.create_dataset("data", data=data_new)   



    with h5py.File(output_path, "a") as f_out:
        
        print(f_out.keys())
        #Relativistic terms
        #Load indices of Vx Vy and Vz
        I_VX = f_out['Indices']['I_Vx'][0]-1
        I_VY = f_out['Indices']['I_Vy'][0]-1
        I_VZ = f_out['Indices']['I_Vz'][0]-1

        rho = f_out['hydro']['data'][:,:,:,0]

        Vx = f_out['hydro']['data'][:,:,:,I_VX] / f_out['hydro']['data'][:,:,:,0]
        Vy = f_out['hydro']['data'][:,:,:,I_VY] / rho
        Vz = f_out['hydro']['data'][:,:,:,I_VZ] / rho


        #Find i and j location of max Vx
        max_Vx_idx = np.unravel_index(np.argmax(Vx), Vx.shape)
        print("Max Vx location:", max_Vx_idx)
        y_idx, z_idx, x_idx = max_Vx_idx
        print("Max Vx value:", Vx[max_Vx_idx])
        I_BX = f_out['Indices']['I_Bx'][0]-1
        I_BY = f_out['Indices']['I_By'][0]-1
        I_BZ = f_out['Indices']['I_Bz'][0]-1

        Vtot = np.sqrt(Vx**2 + Vy**2 + Vz**2)

        Bx = f_out['mag_vol']['data'][:,:,:,I_BX]
        By = f_out['mag_vol']['data'][:,:,:,I_BY]
        Bz = f_out['mag_vol']['data'][:,:,:,I_BZ]

        Btot = np.sqrt(Bx**2 + By**2 + Bz**2)

        I_PGAS = f_out['Indices']['I_Pgas'][0]-1
        Pgas = f_out['thd']['data'][:,:,:,I_PGAS]
        Pmag = Btot**2 / 2

        Etot =f_out['hydro']['data'][:,:,:,1]
        rho = f_out['hydro']['data'][:,:,:,0]

        c = 2.99792458e10  # Speed of light in cm/s
        print(np.max(Vx)/c, np.max(Vy)/c, np.max(Vz)/c)

        print(np.shape(Etot))

        Lorentz_factor = 1 / np.sqrt(1 - Vtot**2 / c**2)

        print(np.max(Lorentz_factor),np.min(Lorentz_factor))

        enthalpy = rho*c**2 + Pgas + Pmag + Etot

        #Add new groups in thd at the end.

        #Find length of thd data
        thd_data_length = f_out['thd']['data'].shape[-1]

        #Set indifce of I_lrtz and I_enthalpy to be the next two indices after the last one in thd data
        I_LRTZ = thd_data_length
        I_ENTHALPY = thd_data_length + 1


        thd_out = f_out['thd']

        #Add at the end enthaly and Lorentz factor to thd data
        data_old = thd_out['data'][:]
        Nz, Ny, Nx, num_vars = data_old.shape
        data_new = np.zeros((Nz, Ny, Nx, num_vars+2))
        data_new[:,:,:,:num_vars] = data_old
        data_new[:,:,:,I_LRTZ] = Lorentz_factor
        data_new[:,:,:,I_ENTHALPY] = enthalpy  

        #Update indices for I_LRTZ and I_ENTHALPY
        f_out['Indices/I_Lrtz'][0]= I_LRTZ + 1
        f_out['Indices/I_Enth'][0]= I_ENTHALPY + 1

        grp = f_out['thd']

        del grp['data']  # remove old dataset

        grp.create_dataset(
            'data',
            data=data_new,
            dtype=data_new.dtype
        )

        #Add a group in thd i_enth and i_Lrtz
        grp.create_dataset('i_Lrtz', data=I_LRTZ + 1)
        grp.create_dataset('i_enth', data=I_ENTHALPY + 1)

    fig,ax = plt.subplots(1,1,figsize=(10,5))

    ax.plot(Xc[4:-4],Bx_interface_old[0,70,4:-4],label='Old Bx at cell centers')
    ax.plot(new_Xc[4:-4],Bx_interface_new[0,70,4:-4],label='New Bx at cell centers')
    ax.set_xlabel('Radius')
    ax.set_ylabel('Bx')
    ax.set_xscale('log')
    ax.legend() 
    plt.savefig('./plots/Bx_comparison.png')


    fig,ax = plt.subplots(1,1,figsize=(10,5))

    ax.plot(Xc[4:-4],By_interface_old[0,70,4:-4],label='Old By at cell centers')
    ax.plot(new_Xc[4:-4],By_interface_new[0,70,4:-4],label='New By at cell centers')
    ax.set_xlabel('Radius')
    ax.set_ylabel('By')
    ax.set_xscale('log')
    ax.legend() 
    plt.savefig('./plots/By_comparison.png')

    fig,ax = plt.subplots(1,1,figsize=(10,5))
    ax.plot(Xc[4:-4],Bz_interface_old[0,70,4:-4],label='Old Bz at cell centers')
    ax.plot(new_Xc[4:-4],Bz_interface_new[0,70,4:-4],label='New Bz at cell centers')
    ax.set_xlabel('Radius')
    ax.set_ylabel('Bz')
    ax.set_xscale('log')
    ax.legend() 
    plt.savefig('./plots/Bz_comparison.png')
