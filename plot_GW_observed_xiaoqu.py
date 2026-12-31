#################################################
##
## 该文件仿照 Kuibit 的做法，从 Psi4 多极模态计算观测到的引力波 h+ 和 hx
## This file follows the Kuibit approach and computes the observed
## gravitational-wave strains h+ and hx from the Psi4 multipoles
##
## 关键约定 | Key conventions:
##   h+ - i hx = sum_{l,m} h_lm * (-2)Y_lm(theta, phi)
##   h+ = Re(h), hx = -Im(h)
##   theta = 0 为 face-on，theta = pi/2 为 edge-on
##   theta = 0 is face-on, theta = pi/2 is edge-on
##
## 参考文献 | Reference:
##   Reisswig & Pollney 2011, Class. Quantum Grav. 28, 195015
##   Kuibit: cactus_waves.py (get_strain_lm, get_strain), gw_utils.py (sYlm)
##
#################################################

import os
import math
import numpy

import matplotlib
matplotlib.use('Agg')                  ## 无界面后端，避免多进程画图死锁 | Headless backend to avoid deadlocks
import matplotlib.pyplot as plt

import AMSS_NCKU_Input as input_data
import plot_GW_strain_amplitude_xiaoqu as gw_base


####################################################################################

## Wigner d 函数，Eq. (42) of PRD 77, 024027 (2008)
## Wigner d function, Eq. (42) of PRD 77, 024027 (2008)

def wigner_d_function(l, m, s, costheta):

    C1 = max(0, m - s)
    C2 = min(l + m, l - s)

    sinht = math.sqrt((1.0 - costheta) / 2.0)
    cosht = math.sqrt((1.0 + costheta) / 2.0)

    value = 0.0

    if (C1 % 2 == 0):
        for t in range(C1, C2 + 1, 2):
            value += cosht**(2*l + m - s - 2*t) * sinht**(2*t + s - m) / (
                math.factorial(l + m - t) * math.factorial(l - s - t)
                * math.factorial(t) * math.factorial(t + s - m))
        for t in range(C1 + 1, C2 + 1, 2):
            value -= cosht**(2*l + m - s - 2*t) * sinht**(2*t + s - m) / (
                math.factorial(l + m - t) * math.factorial(l - s - t)
                * math.factorial(t) * math.factorial(t + s - m))
    else:
        for t in range(C1, C2 + 1, 2):
            value -= cosht**(2*l + m - s - 2*t) * sinht**(2*t + s - m) / (
                math.factorial(l + m - t) * math.factorial(l - s - t)
                * math.factorial(t) * math.factorial(t + s - m))
        for t in range(C1 + 1, C2 + 1, 2):
            value += cosht**(2*l + m - s - 2*t) * sinht**(2*t + s - m) / (
                math.factorial(l + m - t) * math.factorial(l - s - t)
                * math.factorial(t) * math.factorial(t + s - m))

    return value * math.sqrt(
        math.factorial(l + m) * math.factorial(l - m)
        * math.factorial(l + s) * math.factorial(l - s))

####################################################################################

## 自旋权重球谐函数 (-2)Y_lm(theta, phi)
## 与 Kuibit 的 gw_utils.sYlm(-2, l, m, theta, phi) 逐值一致
## Spin-weighted spherical harmonic (-2)Y_lm(theta, phi)
## Matches Kuibit's gw_utils.sYlm(-2, l, m, theta, phi) numerically

def spin_weighted_spherical_harmonic(l, m, theta, phi):

    return (math.sqrt((2.0*l + 1.0) / (4.0*math.pi))
            * wigner_d_function(l, m, 2, math.cos(theta))
            * complex(math.cos(m*phi), math.sin(m*phi)))

####################################################################################

## Kuibit 的 fixed-frequency integration
## Fixed-frequency integration as implemented in Kuibit's cactus_waves.py
## F(omega) / (i omega)^order, with |omega| replaced by omega_cut below the cutoff

def fixed_frequency_integrate(time, signal, omega_cut, order=2):

    if (omega_cut <= 0.0):
        raise ValueError(" omega_cut must be positive. ")

    dt = time[1] - time[0]

    spectrum = numpy.fft.fft(signal)
    omega = 2.0 * math.pi * numpy.fft.fftfreq(len(signal), d=dt)

    ffi_omega = numpy.where(
        numpy.abs(omega) > omega_cut, numpy.abs(omega), omega_cut)

    ## sign(omega)=0 at the DC bin, same as Kuibit: the DC component is removed
    factor = (numpy.sign(omega) / (1j * ffi_omega))**order

    return numpy.real(numpy.fft.ifft(spectrum * factor))

####################################################################################

## 用双星初始间距估算 FFI 的最低物理频率和系统总质量
## Estimate the FFI cutoff frequency and the total mass from the initial binary setup
## 与 plot_GW_strain_amplitude_xiaoqu.py 中的频率估计保持一致
## This mirrors the frequency estimate in plot_GW_strain_amplitude_xiaoqu.py

def compute_frequency_cutoff():

    puncture_mass = numpy.zeros(input_data.puncture_number)
    total_mass = 0.0

    if (input_data.Initial_Data_Method == "Ansorg-TwoPuncture"):
        mass_ratio_Q = input_data.parameter_BH[0,0] / input_data.parameter_BH[1,0]
        BBH_M1 = mass_ratio_Q / (1.0 + mass_ratio_Q)
        BBH_M2 = 1.0          / (1.0 + mass_ratio_Q)
        for k in range(input_data.puncture_number):
            if (k == 0):
                puncture_mass[k] = BBH_M1
            elif (k == 1):
                puncture_mass[k] = BBH_M2
            else:
                puncture_mass[k] = input_data.parameter_BH[k,0]
            total_mass += puncture_mass[k]
    else:
        for k in range(input_data.puncture_number):
            puncture_mass[k] = input_data.parameter_BH[k,0]
            total_mass += puncture_mass[k]

    puncture_position = gw_base.effective_puncture_position()

    puncture_distance = numpy.zeros(
        (input_data.puncture_number, input_data.puncture_number))

    for k1 in range(input_data.puncture_number):
        for k2 in range(input_data.puncture_number):
            if (k1 != k2):
                puncture_distance[k1,k2] = numpy.linalg.norm(
                    puncture_position[k1] - puncture_position[k2])

    if (numpy.max(puncture_distance) <= 0.0):
        raise ValueError(
            " The observed-strain calculation requires at least two punctures. ")

    frequency_max = math.sqrt(
        numpy.max(puncture_distance) / numpy.min(puncture_mass))

    orbital_frequency = numpy.zeros(
        (input_data.puncture_number, input_data.puncture_number))

    for k1 in range(input_data.puncture_number):
        for k2 in range(input_data.puncture_number):
            if (k1 != k2):
                orbital_period = 2.0 * math.pi * math.sqrt(
                    puncture_distance[k1,k2]**3
                    / (puncture_mass[k1] + puncture_mass[k2]))
                orbital_frequency[k1,k2] = 1.0 / orbital_period
            else:
                orbital_frequency[k1,k2] = frequency_max

    frequency_cut = 2.0 * numpy.min(orbital_frequency)
    omega_cut = 2.0 * math.pi * frequency_cut

    return frequency_cut, omega_cut, total_mass, puncture_mass, puncture_position

####################################################################################

## 该函数对观测到的引力波 h+ 和 hx 画图
## This function plots the observed gravitational-wave strains h+ and hx

def generate_gravitational_wave_observed_plot(
        input_language, outdir, figure_outdir, detector_number_i):

    file0 = os.path.join(outdir, "bssn_psi4.dat")

    if (detector_number_i == 0):
        if (input_language == "Chinese"):
            print()
            print(" 对观测到的引力波 h+ 和 hx 进行画图 ")
            print()
            print(" 对应数据文件为 ", file0)
            print()
        elif (input_language == "English"):
            print()
            print(" Plotting the observed gravitational-wave strains h+ and hx ")
            print()
            print(" The corresponding data file is ", file0)
            print()

    if (input_language == "Chinese"):
        print(" 对第 ", detector_number_i, " 个探测器半径的观测应变进行画图 ")
    elif (input_language == "English"):
        print(" Plotting the observed strain for detector no. ", detector_number_i)

    data = numpy.atleast_2d(numpy.loadtxt(file0))
    time = data[:,0]

    length = gw_base.detector_block_length(
        time, input_data.Detector_Number, file0)

    n_det = input_data.Detector_Number
    n_rows = length * n_det

    time2 = data[:n_rows, 0].reshape(length, n_det).T

    l_max = input_data.GW_L_max
    if (l_max < 2):
        raise ValueError(" GW_L_max must be at least 2. ")

    ## 列顺序与 bssn_psi4.dat 的表头一致：l=2 m=-2..2，l=3 m=-3..3，...
    ## The column order follows the bssn_psi4.dat header:
    ## l=2 m=-2..2, l=3 m=-3..3, ...
    mode_columns = {}
    column = 1
    for l in range(2, l_max + 1):
        for m in range(-l, l + 1):
            if (column + 1 >= data.shape[1]):
                raise ValueError(
                    f" bssn_psi4.dat has only {data.shape[1]} columns; "
                    f"cannot read l={l}, m={m}. ")
            mode_columns[(l, m)] = (column, column + 1)
            column += 2

    frequency_cut, omega_cut, total_mass, puncture_mass, puncture_position = \
        compute_frequency_cutoff()

    Detector_Interval = (
        (input_data.Detector_Rmax - input_data.Detector_Rmin)
        / (input_data.Detector_Number - 1))
    Detector_Distance_R = (
        input_data.Detector_Rmax - Detector_Interval * detector_number_i)

    tortoise_R = Detector_Distance_R + 2.0 * total_mass * math.log(
        Detector_Distance_R / (2.0*total_mass) - 1.0)

    theta = input_data.GW_Observation_Theta
    phi   = input_data.GW_Observation_Phi

    ## 复数应变 h = h+ - i hx
    ## Complex strain h = h+ - i hx
    h_complex = numpy.zeros(length, dtype=complex)

    for (l, m), (re_column, im_column) in mode_columns.items():

        psi4_re = data[:n_rows, re_column].reshape(length, n_det).T[detector_number_i]
        psi4_im = data[:n_rows, im_column].reshape(length, n_det).T[detector_number_i]

        strain_re = fixed_frequency_integrate(
            time2[detector_number_i], psi4_re, omega_cut, order=2)
        strain_im = fixed_frequency_integrate(
            time2[detector_number_i], psi4_im, omega_cut, order=2)

        ## 数据列是 R*Psi4，双积分后是 R*h_lm；求和后统一除以 R
        ## The data columns are R*Psi4, so the double integral is R*h_lm;
        ## divide by R after summing.
        h_complex += (strain_re + 1j*strain_im) * \
            spin_weighted_spherical_harmonic(l, m, theta, phi)

    h_plus  =  h_complex.real / Detector_Distance_R
    h_cross = -h_complex.imag / Detector_Distance_R

    time_retarded = time2[detector_number_i] - tortoise_R

    plt.figure(figsize=(8,8))
    plt.title(
        r"Observed Gravitational Wave $h_+$, $h_\times$" + "\n"
        + rf"$R = {Detector_Distance_R}\,M$,   $\theta = {theta:.4f}$,   $\phi = {phi:.4f}$",
        fontsize=14)
    plt.plot(time_retarded, h_plus,
             color='red', label=r"$h_+$", linewidth=2)
    plt.plot(time_retarded, h_cross,
             color='blue', linestyle='--', label=r"$h_\times$", linewidth=2)
    plt.xlabel(r"$t - R^*\ [M]$", fontsize=16)
    plt.ylabel(r"$h_+,\ h_\times$", fontsize=16)
    plt.xlim(0.0, max(time_retarded))
    plt.legend(loc='upper right')
    plt.grid(color='gray', linestyle='--', linewidth=0.5)
    plt.tight_layout()
    plt.savefig(os.path.join(
        figure_outdir,
        "Gravitational_Wave_h_Observed_Detector_"
        + str(detector_number_i) + ".pdf"))
    plt.close()

    if (detector_number_i == 0):
        file_cut_path = os.path.join(
            figure_outdir, "frequency_cut_observed.txt")
        with open(file_cut_path, "w") as file_cut:
            print(file=file_cut)
            print(" observed gravitational-wave strains ", file=file_cut)
            print(" theta = ", theta, " phi = ", phi, file=file_cut)
            print(file=file_cut)
            for k in range(input_data.puncture_number):
                print(f" mass[{k}] = {puncture_mass[k]} ", file=file_cut)
                print(f" position[{k}] = {puncture_position[k]} ", file=file_cut)
            print(file=file_cut)
            print(" total mass = ", total_mass, file=file_cut)
            print(" frequency_cut = ", frequency_cut, file=file_cut)
            print(" omega_cut     = ", omega_cut, file=file_cut)
            print(file=file_cut)

    if (input_language == "Chinese"):
        print(" 第 ", detector_number_i, " 个探测器半径的观测应变画图完成 ")
        print()
    elif (input_language == "English"):
        print(" The observed-strain plot for detector no. ",
              detector_number_i, " has been finished ")
        print()

    if (detector_number_i == (input_data.Detector_Number - 1)):
        if (input_language == "Chinese"):
            print(" 对观测到的引力波 h+ 和 hx 的画图完成 ")
        elif (input_language == "English"):
            print(" The observed gravitational-wave strain plots have been finished ")
        print()

    return

####################################################################################


####################################################################################

## 单独使用的例子 | An example of standalone usage
'''
outdir = "./BBH"
for i in range(input_data.Detector_Number):
    generate_gravitational_wave_observed_plot("English", outdir, outdir, i)
'''
####################################################################################



####################################################################################

## 单独使用本文件时直接运行即可，数据与图片目录取自输入文件 AMSS_NCKU_Input.py
## When using this file standalone, just run it; the data and figure directories are taken from the input file AMSS_NCKU_Input.py

if ( __name__ == "__main__" ):

    ## 数据目录为运行目录下的 AMSS_NCKU_output/binary_output | The data directory is AMSS_NCKU_output/binary_output under the running directory
    outdir     = os.path.join( input_data.File_directory, "AMSS_NCKU_output", input_data.Output_directory )

    ## 图片输出到运行目录下的 figure 文件夹 | The figures are saved into the folder "figure" under the running directory
    figure_dir = os.path.join( input_data.File_directory, "figure" )

    input_language = "Chinese"

    ## 计算每个探测器半径处观测到的引力波 h+ 和 hx | Compute the observed gravitational-wave h+ and hx at each detector radius
    for i in range( input_data.Detector_Number ):
        generate_gravitational_wave_observed_plot( input_language, outdir, figure_dir, i )

####################################################################################
