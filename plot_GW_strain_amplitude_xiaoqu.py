
#################################################
##
## 这个文件对 AMSS-NCKU 数值相对论的结果中提取引力波振幅，并进行画图 | This file extracts the gravitational-wave amplitude from the AMSS-NCKU numerical relativity results and plots it
## 小曲 | XiaoQu
## 2024/10/01 --- 2025/11/20
##
#################################################

import numpy                               ## 导入 numpy 包进行数组的操作 | Import the numpy package for array operations
import scipy                               ## 导入进行插值 | Import scipy for interpolation
import math
import matplotlib.pyplot    as     plt     ## 导入 matplotlib 包进行画图 | Import the matplotlib package for plotting
import os                                  ## 导入 os 包进行系统操作 | Import the os package for system operations

import AMSS_NCKU_Input as input_data

# plt.rcParams['text.usetex'] = True  ## 在绘图中允许使用 latex 字体 | Allow LaTeX fonts in plots


####################################################################################

## 读取数据文件；只有一行数据时也保证返回二维数组
## read a data file and always return a 2-D array, even for a single data row

def _loadtxt( file_name ):

    return numpy.atleast_2d( numpy.loadtxt( file_name ) )

####################################################################################

## 检查数据行数是否能被探测器数整除；最后一块不完整时给出明确警告，避免静默丢弃尾部
## Check that the data rows form complete detector blocks; warn explicitly instead of silently dropping an incomplete tail

detector_block_warnings = set()

def detector_block_length( time, detector_number, file_name ):

    if ( detector_number <= 0 ):
        raise ValueError( " Detector_Number must be a positive integer. " )

    total_rows = len(time)
    length     = total_rows // detector_number
    remainder  = total_rows % detector_number

    if ( length == 0 ):
        raise ValueError( f" {file_name} has only {total_rows} data rows, fewer than Detector_Number = {detector_number}; cannot split detector data. " )

    if ( ( remainder != 0 ) and ( file_name not in detector_block_warnings ) ):
        detector_block_warnings.add( file_name )
        print()
        print( f" 警告：{file_name} 有 {total_rows} 行数据，不能被 Detector_Number = {detector_number} 整除；" )
        print( f"       最后 {remainder} 行不构成完整的探测器块，将被忽略；保留 {length} 个完整时刻（{length*detector_number} 行）。" )
        print( f" Warning: {file_name} has {total_rows} rows, not a multiple of Detector_Number = {detector_number};" )
        print( f"          the last {remainder} row(s) do not form a complete detector block and will be ignored;" )
        print( f"          keeping {length} complete time samples ({length*detector_number} rows)." )
        print()

    return length

####################################################################################

## Automatically-BBH 的初始位置由 Distance 和质比在 puncture_initialize 中生成，
## 不会写回 input_data.position_BH；这里按同一公式复现，避免频率估计误用手动占位值。
## For Automatically-BBH the initial positions are generated from Distance and the mass
## ratio in puncture_initialize and are not written back to input_data.position_BH;
## reproduce the same formula here so the frequency estimate does not use the manual
## placeholder positions.

def effective_puncture_position():

    position_BH = numpy.array( input_data.position_BH, dtype=float, copy=True )

    if ( input_data.puncture_data_set == "Automatically-BBH" and input_data.puncture_number >= 2 ):

        mass_ratio_Q = input_data.parameter_BH[0,0] / input_data.parameter_BH[1,0]

        ## 与 puncture_initialize.generate_puncture_input_data 中的自动位置一致
        ## Match the automatic positions in puncture_initialize.generate_puncture_input_data
        position_BH[0] = [ 0.0,  input_data.Distance * 1.0          / ( 1.0 + mass_ratio_Q ), 0.0 ]
        position_BH[1] = [ 0.0, -input_data.Distance * mass_ratio_Q / ( 1.0 + mass_ratio_Q ), 0.0 ]

    return position_BH

####################################################################################



####################################################################################

## 将 [t0, t1] 范围的离散时间数据进行傅里叶变换 | Perform the Fourier transform on the discrete time-series data over the range [t0, t1]
## 根据 deepseek 例子修改 | Modified from a deepseek example

## 计算非周期离散数据的傅里叶变换 | Compute the Fourier transform of non-periodic discrete data
    
## 参数： | Parameters:
## time : 时间序列 [0, t0] | time : the time series [0, t0]
## f :    函数值序列 | f :    the sequence of function values
## apply_window : 是否加窗（推荐True） | apply_window : whether to apply a window (True recommended)
## zero_pad_factor : 零填充倍数（推荐2-8） | zero_pad_factor : the zero-padding factor (2-8 recommended)
    
## 返回： | Returns:
## frequency : 频率轴（Hz） | frequency : the frequency axis (Hz)
## frequency_spectrum : 复数频谱 | frequency_spectrum : the complex frequency spectrum

def compute_frequency_spectrum(time, signal_f, apply_window=True, zero_pad_factor=4):

    ## 计算采样率 | Compute the sampling rate
    N  = len(time)
    dt = time[1] - time[0]        ## 采样间隔 | Sampling interval
    fs = 1/dt                     ## 采样频率 | Sampling frequency
    omega_s = fs * 2.0 * math.pi  ## 采样角频率 | Sampling angular frequency
    
    ## 数据预处理 | Data preprocessing
    f_detrended = signal_f - numpy.mean(signal_f)  ## 去直流分量 | Remove the DC component
    ## f_detrended = signal_f
    
    ## 加窗处理（抑制频谱泄漏） | Apply a window (to suppress spectral leakage)
    if apply_window:
        # window = scipy.signal.windows.hann(N)  # 汉宁窗 | Hann window
        window = scipy.signal.windows.tukey(N, alpha=0.1)  # 或Tukey窗 | or a Tukey window
        f_windowed = f_detrended * window
    else:
        f_windowed = f_detrended
    
    # 零填充（提高频率分辨率） | Zero padding (to improve the frequency resolution)
    M = zero_pad_factor * N
    f_padded = numpy.zeros(M)
    f_padded[:N] = f_windowed
    
    # 执行傅里叶变换 FFT，得到复数频谱 | Perform the FFT to obtain the complex frequency spectrum

    # 这里用 numpy.fft.fft 进行快速傅里叶变换 | Here numpy.fft.fft is used for the fast Fourier transform
    # 基本语法为 numpy.fft.fft(a, n=None, axis=-1, norm=None) | The basic syntax is numpy.fft.fft(a, n=None, axis=-1, norm=None)
    # a：输入的一维数组，代表要进行傅里叶变换的信号。 | a: the input one-dimensional array representing the signal to be Fourier transformed.
    # n：可选参数，指定傅里叶变换的长度。如果 n 大于 a 的长度，会在 a 的末尾补零；如果 n 小于 a 的长度，则会截断 a。默认值为 a 的长度。 | n: an optional parameter specifying the length of the Fourier transform. If n is larger than the length of a, zeros are padded at the end of a; if n is smaller than the length of a, a is truncated. The default value is the length of a.
    # axis：可选参数，指定在哪个轴上进行傅里叶变换，默认是最后一个轴。 | axis: an optional parameter specifying along which axis the Fourier transform is performed; the default is the last axis.
    # norm：可选参数，指定归一化方式，取值可以是 None、'ortho' 等 | norm: an optional parameter specifying the normalization mode, which can be None, 'ortho', etc.
    # numpy.fft.fft 函数返回的结果是一个复数数组，其频率轴的范围是从 -fs/2 到 fs/2（fs 是采样率） | The numpy.fft.fft function returns a complex array whose frequency axis ranges from -fs/2 to fs/2 (fs is the sampling rate)
    
    frequency_spectrum = numpy.fft.fft(f_padded, norm='ortho')    
    # frequency_spectrum = numpy.fft.fft(f_detrended, norm='ortho')  
    # frequency_spectrum = numpy.fft.fft(f_windowed, norm='ortho')     
    
    # 频率轴生成 | Generate the frequency axis

    # 这里用 numpy.fft.fftfreq 生成离散傅里叶频谱的频率轴 | Here numpy.fft.fftfreq is used to generate the frequency axis of the discrete Fourier spectrum
    # 其函数签名为 numpy.fft.fftfreq(n, d=1.0)，参数含义如下： | Its function signature is numpy.fft.fftfreq(n, d=1.0), and the parameters are as follows:
    # n：这是一个必需的整数参数，表示输入信号的长度，也就是进行傅里叶变换时输入序列的样本点数 | n: a required integer parameter denoting the length of the input signal, i.e., the number of sample points of the input sequence in the Fourier transform
    # d：这是一个可选的浮点数参数，默认值为 1.0，它表示采样间隔，也就是相邻两个样本点之间的时间或空间间隔 | d: an optional float parameter with default value 1.0, denoting the sampling interval, i.e., the time or space interval between two adjacent sample points
    frequency = numpy.fft.fftfreq(M, dt)
    # frequency = numpy.fft.fftfreq(N, dt)

    # 上述生成的是频率轴，我们希望得到角频率轴 | What is generated above is the frequency axis, while we want the angular frequency axis
    frequency_omega = 2.0 * math.pi * frequency
    
    # 幅度校正（补偿窗函数损耗） | Amplitude correction (compensating for the window-function loss)
    if apply_window:
        window_gain = numpy.mean(window)  # 窗函数增益 | Window function gain
        frequency_spectrum /= window_gain
    
    ## return frequency_omega, frequency_spectrum
    return frequency, frequency_omega, frequency_spectrum

    ## 窗类型	特点	         适用场景 | Window type	Characteristics	         Application scenario
    ## Hann	主瓣宽，旁瓣衰减快    黑洞准周期振荡(QPO) | Hann	wide main lobe, fast sidelobe decay    black-hole quasi-periodic oscillation (QPO)
    ## Tukey	可调平台区	     引力波啁啾信号 | Tukey	adjustable plateau region	     gravitational-wave chirp signal
    ## Blackman	旁瓣抑制最优	  高动态范围数据 | Blackman	optimal sidelobe suppression	  high-dynamic-range data

####################################################################################


####################################################################################

def frequency_filter_integration(omega, frequency_spectrum, omega0):

    '''
    ## 修改 omega < omega0 的部分 | Modify the part where omega < omega0
    omega_filter = numpy.where(omega < omega0, omega0, omega)
    '''

    ## 修改 |omega| < omega0 的部分 | Modify the part where |omega| < omega0
    
    # 根据符号生成替换值：正数→ omega0 ，负数→ - omega0 | Generate the replacement values according to the sign: positive -> omega0, negative -> - omega0
    replacements = numpy.where(omega >= 0, omega0, -omega0)
    
    # 应用替换 | Apply the replacement
    omega_filter = numpy.where( numpy.abs(omega) < omega0, replacements, omega )


    ## 频域积分的被积函数 | Integrand of the frequency-domain integration
    ## 注意：时域的卷积相当于频域的乘积 | Note: convolution in the time domain corresponds to multiplication in the frequency domain
    frequency_integration = - frequency_spectrum / (omega_filter)**2

    return frequency_integration

####################################################################################


####################################################################################

## 该函数将 |omega| < omega0 的部分替换为 omega0 | This function replaces the part where |omega| < omega0 with omega0

def omega_filter(omega, omega0):

    ## 修改 |omega| < omega0 的部分 | Modify the part where |omega| < omega0
    
    # 根据符号生成替换值：正数→ omega0 ，负数→ - omega0 | Generate the replacement values according to the sign: positive -> omega0, negative -> - omega0
    replacements = numpy.where(omega >= 0, omega0, -omega0)
    
    # 应用替换 | Apply the replacement
    # omega_filter = numpy.where(mask, replacements, omega)
    omega_filter = numpy.where( numpy.abs(omega) < omega0, replacements, omega )

    return omega_filter
    
####################################################################################


####################################################################################

## 该函数用于进行逆傅里叶变换 | This function performs the inverse Fourier transform

## 需要的输入参数： | Required input parameters:
## omega : 频率轴（Hz） | omega : the frequency axis (Hz)
## F_omega : 复数频域数据 | F_omega : the complex frequency-domain data
## sampling_factor : 设置采样倍数 | sampling_factor : the sampling factor setting
## original_zero_pad_factor : 原数据的零填充倍数 | original_zero_pad_factor : the zero-padding factor of the original data
    
## 该函数的返回： | The function returns:
## t : 时间轴 | t : the time axis
## reconstructed : 重建的时域信号 | reconstructed : the reconstructed time-domain signal


def inverse_fourier_transform(omega, F_omega, sampling_factor=2, original_zero_pad_factor=4):
    
    # 计算采样参数 | Compute the sampling parameters
    N = len(F_omega)
    domega = omega[1] - omega[0]  # 频率分辨率 | Frequency resolution

    # 设置采样率 | Set the sampling rate
    # 为了避免频谱混叠，采样率必须满足奈奎斯特采样定理，即采样率至少是信号最高频率的两倍 | To avoid spectral aliasing, the sampling rate must satisfy the Nyquist sampling theorem, i.e., it must be at least twice the highest frequency of the signal
    if sampling_factor > 2: 
        sampling_rate_omega = sampling_factor * omega.max()
    else:
        sampling_rate_omega = 2.0 * omega.max()
    # 由于这里输入的是频率，因此我们乘以 2 pi | Since the input here is the frequency, we multiply by 2 pi
    ## dt = 1.0 / sampling_rate_omega
    frequency = omega / (2.0*math.pi)
    dt = 2 * math.pi / sampling_rate_omega  
    
    '''
    # 零频分量检查 | Check the zero-frequency component
    if not numpy.isclose(omega[0], 0):
        warnings.warn("频域数据未包含零频分量，可能导致直流偏移")
    '''
    
    # 执行逆傅里叶变换（与正变换选取相同的归一化模式） | Perform the inverse Fourier transform (with the same normalization convention as the forward transform)
    reconstructed_signal = numpy.fft.ifft(F_omega, norm='ortho') 
    # 注意，numpy.fft.ifft 本身就是归一化的，不需要乘以 N | Note that numpy.fft.ifft is already normalized, so there is no need to multiply by N
    
    ## 生成时间轴 | Generate the time axis
    ## 如果有零填充，则重建零填充数据 | If zero padding was applied, reconstruct the zero-padded data
    if (original_zero_pad_factor > 1):
        N0 = N // original_zero_pad_factor
        t = numpy.arange(0, N0*dt, dt)
        reconstructed_signal2 = reconstructed_signal[:N0]
    ## 如果无零填充 | If there is no zero padding
    else:
        t = numpy.arange(0, N*dt, dt)
        reconstructed_signal2 = reconstructed_signal
    
    # 处理实数信号 | Handle the real signal
    if numpy.allclose(numpy.imag(reconstructed_signal2), 0):
        reconstructed_signal3 = numpy.real(reconstructed_signal2)
    
    return t[:len(reconstructed_signal3)], reconstructed_signal3


####################################################################################


####################################################################################

# 该函数利用解析信号法 (Hilbert变换法)计算信号的瞬时频率 | This function computes the instantaneous frequency of a signal using the analytic-signal method (Hilbert transform method)

def instantaneous_frequency(signal, sampling_rate):
    """
    计算信号的瞬时频率
    Compute the instantaneous frequency of the signal
    :param signal: 输入的时间采样信号
    :param signal: the input time-sampled signal
    :param sampling_rate: 采样率
    :param sampling_rate: the sampling rate
    :return: 时间序列和对应的瞬时频率序列
    :return: the time sequence and the corresponding instantaneous-frequency sequence
    """
    analytic_signal = scipy.signal.hilbert(signal)
    phase = numpy.unwrap(numpy.angle(analytic_signal))
    time = numpy.arange(len(signal)) / sampling_rate
    frequency = numpy.gradient(phase, time) / (2 * numpy.pi)
    return time, frequency

def get_frequency_at_t1(signal, sampling_rate, t1):
    """
    获取t1时刻的瞬时频率
    Obtain the instantaneous frequency at time t1
    :param signal: 输入的时间采样信号
    :param signal: the input time-sampled signal
    :param sampling_rate: 采样率
    :param sampling_rate: the sampling rate
    :param t1: 目标时刻
    :param t1: the target time
    :return: t1时刻的瞬时频率
    :return: the instantaneous frequency at time t1
    """
    time, freq = instantaneous_frequency(signal, sampling_rate)
    index = numpy.argmin(numpy.abs(time - t1))
    return freq[index]
    
    
####################################################################################



####################################################################################

## 该函数对引力波波形 h 画图 | This function plots the gravitational-wave waveform h

## 需要的输入参数： | Required input parameters:
## outdir             数据的文件夹地址 | outdir             the directory of the data
## figure_outdir      需要画图的文件夹地址 | figure_outdir      the directory for the plots
## detector_number_i  探测器序号 | detector_number_i  the detector index
## total_mass         系统总质量 | total_mass         the total mass of the system

def generate_gravitational_wave_amplitude_plot( input_language, outdir, figure_outdir, detector_number_i ):


    # 打开文件路径 | Open the file path
    file0 = os.path.join(outdir, "bssn_psi4.dat")

    if ( detector_number_i == 0 ):
        if ( input_language == "Chinese" ):
            print(                          )
            print( " 对引力波强度 h 进行画图 " )
            print(                          )
            print( " 对应数据文件为 ", file0  )
            print(                          )
        elif ( input_language == "English" ):
            print(                                                       )
            print( " Ploting the gravitational wave strain amplitude h " )
            print(                                                       )
            print( " The corresponding data file is ", file0             )
            print(                                                       )

    if ( input_language == "Chinese" ):
        print(                                                      )
        print( " 对第 ", detector_number_i, " 个探测器半径数据进行画图 " )
    elif ( input_language == "English" ):
        print(                                                                        )
        print( " Ploting the gravitational wave for detector no. ", detector_number_i )

    
    # 读取整个文件数据，假设数据是以空格分隔的浮点数 | Read the whole data file, assuming the data are floats separated by spaces
    data = _loadtxt(file0)
    
    # 取出 phi4 文件中各列的数据 | Extract the data of each column from the phi4 file
    time                 = data[:,0]
    psi4_l2m2m_real      = data[:,1]
    psi4_l2m2m_imaginary = data[:,2]
    psi4_l2m1m_real      = data[:,3]
    psi4_l2m1m_imaginary = data[:,4]
    psi4_l2m0_real       = data[:,5]
    psi4_l2m0_imaginary  = data[:,6]
    psi4_l2m1_real       = data[:,7]
    psi4_l2m1_imaginary  = data[:,8]
    psi4_l2m2_real       = data[:,9]
    psi4_l2m2_imaginary  = data[:,10]
    
    # 报错 | Error reporting
    # 这里 file0 只是个文件名，不涉及 file.open 操作 | Here file0 is just a file name, not involved in any file.open operation
    # file0.close()
    
    # 检查行数是否能被探测器数整除；最后一块不完整时显式警告并忽略尾部
    # Check that the rows form complete detector blocks; warn explicitly and ignore an incomplete tail
    length = detector_block_length( time, input_data.Detector_Number, file0 )
    
    time2                 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2m_real2      = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2m_imaginary2 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1m_real2      = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1m_imaginary2 = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m0_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m0_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m1_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2_real2       = numpy.zeros( (input_data.Detector_Number, length) )
    psi4_l2m2_imaginary2  = numpy.zeros( (input_data.Detector_Number, length) )
    
    # 将数据拆分为各探测器半径对应的数据 | Split the data into the parts corresponding to each detector radius
    for i in range(input_data.Detector_Number):
        for j in range(length):
            time2[i,j]                 = time[                 j*input_data.Detector_Number + i ]
            psi4_l2m2m_real2[i,j]      = psi4_l2m2m_real[      j*input_data.Detector_Number + i ]
            psi4_l2m2m_imaginary2[i,j] = psi4_l2m2m_imaginary[ j*input_data.Detector_Number + i ]
            psi4_l2m1m_real2[i,j]      = psi4_l2m1m_real[      j*input_data.Detector_Number + i ]
            psi4_l2m1m_imaginary2[i,j] = psi4_l2m1m_imaginary[ j*input_data.Detector_Number + i ]
            psi4_l2m0_real2[i,j]       = psi4_l2m0_real[       j*input_data.Detector_Number + i ]
            psi4_l2m0_imaginary2[i,j]  = psi4_l2m0_imaginary[  j*input_data.Detector_Number + i ]
            psi4_l2m1_real2[i,j]       = psi4_l2m1_real[       j*input_data.Detector_Number + i ]
            psi4_l2m1_imaginary2[i,j]  = psi4_l2m1_imaginary[  j*input_data.Detector_Number + i ]
            psi4_l2m2_real2[i,j]       = psi4_l2m2_real[       j*input_data.Detector_Number + i ]
            psi4_l2m2_imaginary2[i,j]  = psi4_l2m2_imaginary[  j*input_data.Detector_Number + i ]

    
    ## 对引力波数据 Psi4 进行离散傅里叶变换 | Perform the discrete Fourier transform on the gravitational-wave data Psi4
    ## l=2 m=-2 频谱 | l=2 m=-2 spectrum
    psi4_l2m2m_real_frequency, psi4_l2m2m_real_omega, psi4_l2m2m_real_omega_spectrem                                                             \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m2m_real2[detector_number_i],      apply_window=True, zero_pad_factor=4 )
    psi4_l2m2m_imaginary_frequency, psi4_l2m2m_imaginary_omega, psi4_l2m2m_imaginary_omega_spectrem                                              \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m2m_imaginary2[detector_number_i], apply_window=True, zero_pad_factor=4 )
    ## l=2 m=-1 频谱 | l=2 m=-1 spectrum
    psi4_l2m1m_real_frequency, psi4_l2m1m_real_omega, psi4_l2m1m_real_omega_spectrem                                                             \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m1m_real2[detector_number_i],      apply_window=True, zero_pad_factor=4 )
    psi4_l2m1m_imaginary_frequency, psi4_l2m1m_imaginary_omega, psi4_l2m1m_imaginary_omega_spectrem                                              \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m1m_imaginary2[detector_number_i], apply_window=True, zero_pad_factor=4 )
    ## l=2 m=0 频谱 | l=2 m=0 spectrum
    psi4_l2m0_real_frequency, psi4_l2m0_real_omega, psi4_l2m0_real_omega_spectrem                                                                \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m0_real2[detector_number_i],       apply_window=True, zero_pad_factor=4 )
    psi4_l2m0_imaginary_frequency, psi4_l2m0_imaginary_omega, psi4_l2m0_imaginary_omega_spectrem                                                 \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m0_imaginary2[detector_number_i],  apply_window=True, zero_pad_factor=4 )
    ## l=2 m=1 频谱 | l=2 m=1 spectrum
    psi4_l2m1_real_frequency, psi4_l2m1_real_omega, psi4_l2m1_real_omega_spectrem                                                                \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m1_real2[detector_number_i],       apply_window=True, zero_pad_factor=4 )
    psi4_l2m1_imaginary_frequency, psi4_l2m1_imaginary_omega, psi4_l2m1_imaginary_omega_spectrem                                                 \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m1_imaginary2[detector_number_i],  apply_window=True, zero_pad_factor=4 )
    ## l=2 m=2 频谱 | l=2 m=2 spectrum
    psi4_l2m2_real_frequency, psi4_l2m2_real_omega, psi4_l2m2_real_omega_spectrem                                                                \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m2_real2[detector_number_i],       apply_window=True, zero_pad_factor=4 )
    psi4_l2m2_imaginary_frequency, psi4_l2m2_imaginary_omega, psi4_l2m2_imaginary_omega_spectrem                                                 \
        = compute_frequency_spectrum( time2[detector_number_i], psi4_l2m2_imaginary2[detector_number_i],  apply_window=True, zero_pad_factor=4 )


    # 根据输入数据推算出探测器距离 | Infer the detector distance from the input data
    Detector_Interval   = ( input_data.Detector_Rmax - input_data.Detector_Rmin ) / ( input_data.Detector_Number - 1 )
    Detector_Distance_R = input_data.Detector_Rmax - Detector_Interval * detector_number_i
    
    #################################################

    ## 设置频域积分的最小截断频率 | Set the minimum cutoff frequency of the frequency-domain integration

    ## 构建新的输出文件，用于输出频域积分的最小截断频率 | Create a new output file for outputting the minimum cutoff frequency of the frequency-domain integration  

    file_cut_path = os.path.join( figure_outdir, "frequency_cut.txt" )
    file_cut      = open( file_cut_path, "w" )
    
    ## 计算系统总质量并输出 | Compute and output the total mass of the system 
    
    total_mass    = 0.0
    puncture_mass = numpy.zeros( input_data.puncture_number )
    
    ## 对于 Ansorg-TwoPuncture 的初值类型，对前两个黑洞质量归一化 | For the Ansorg-TwoPuncture initial-data type, normalize the masses of the first two black holes
    if ( input_data.Initial_Data_Method == "Ansorg-TwoPuncture" ):
        mass_ratio_Q = input_data.parameter_BH[0,0] / input_data.parameter_BH[1,0]
        BBH_M1 = mass_ratio_Q / ( 1.0 + mass_ratio_Q )
        BBH_M2 = 1.0          / ( 1.0 + mass_ratio_Q )
        for k in range( input_data.puncture_number ):
            if ( k == 0 ):
                puncture_mass[k] = BBH_M1 
            elif( k == 1 ):
                puncture_mass[k] = BBH_M2 
            else: 
                puncture_mass[k] = input_data.parameter_BH[k,0]
            total_mass += puncture_mass[k]
     
     ## 对于其它的初值类型，直接读入输入的 puncture 质量 | For other initial-data types, directly read in the input puncture masses
    else:
        for k in range( input_data.puncture_number ):
            puncture_mass[k] = input_data.parameter_BH[k,0]
            total_mass += puncture_mass[k]
            
    ## 下面输出系统质量 | Output the system masses below

    print( file=file_cut )
    
    for k in range( input_data.puncture_number ):
        print( f" mass[{k}] = {puncture_mass[k]} ", file=file_cut )
 
    print( file=file_cut )
        
    print( f" total mass = {total_mass} ", file=file_cut )
    print(                                 file=file_cut )

    ## 计算 puncture 间的相对距离并输出 | Compute and output the relative distances between the punctures

    puncture_distance = numpy.zeros( (input_data.puncture_number, input_data.puncture_number) )

    ## Automatically-BBH 时 input_data.position_BH 仍是手动占位值；用 Distance 生成实际位置
    ## For Automatically-BBH, input_data.position_BH is still the manual placeholder;
    ## generate the actual positions from Distance
    puncture_position = effective_puncture_position()

    ## 计算任意两个 puncture 之间的相对距离 | Compute the relative distance between any two punctures
    for k1 in range(input_data.puncture_number):
        for k2 in range(input_data.puncture_number):
            if (k1 != k2):
                puncture_distance[k1,k2] = (   ( puncture_position[k1,0] - puncture_position[k2,0] )**2           \
                                             + ( puncture_position[k1,1] - puncture_position[k2,1] )**2           \
                                             + ( puncture_position[k1,2] - puncture_position[k2,2] )**2  )**(0.5)
                print( f" puncture distance r[{k1,k2}] = {puncture_distance[k1,k2]} ", file=file_cut )
                print(                                                                 file=file_cut )
            ## 如果 k1 与 k2 相等，将 puncture 0 和 1 的距离赋值给 puncture_distance[k1,k2] | If k1 equals k2, assign the distance between puncture 0 and puncture 1 to puncture_distance[k1,k2]
            ## 避免出现 puncture_distance[k1,k2] = 0 | To avoid puncture_distance[k1,k2] = 0  
            else:
                puncture_distance[k1,k2] = (   ( puncture_position[0,0] - puncture_position[0,0] )**2           \
                                             + ( puncture_position[0,1] - puncture_position[0,1] )**2           \
                                             + ( puncture_position[0,2] - puncture_position[0,2] )**2  )**(0.5)

    print( file=file_cut )

    ## 估算轨道周期和频率，并输出 | Estimate and output the orbital periods and frequencies

    orbital_period    = numpy.zeros( (input_data.puncture_number, input_data.puncture_number) )
    orbital_frequency = numpy.zeros( (input_data.puncture_number, input_data.puncture_number) )

    ## 利用牛顿力学估算轨道最大频率 | Estimate the maximum orbital frequency using Newtonian mechanics
    frequency_max = ( numpy.max(puncture_distance) / numpy.min( puncture_mass ) )**(0.5)

    ## 利用牛顿力学估算任意两体之间运动的周期和频率 | Estimate the periods and frequencies of the motion between any two bodies using Newtonian mechanics
    for k1 in range(input_data.puncture_number):
        for k2 in range(input_data.puncture_number):
            if (k1 != k2):
                orbital_period[k1,k2]    = 2.0 * math.pi * ( puncture_distance[k1,k2]**3 / ( puncture_mass[k1] + puncture_mass[k2] ) )**(0.5)
                orbital_frequency[k1,k2] = 1.0 / orbital_period[k1,k2]
                print( f" orbital period estimate:    T_orbital[{k1,k2}] = {orbital_period[k1,k2]} ",    file=file_cut )
                print( f" orbital frequency estimate: f_orbital[{k1,k2}] = {orbital_frequency[k1,k2]} ", file=file_cut )
                print(                                                                                   file=file_cut )
            else:
                orbital_frequency[k1,k2] = frequency_max
                orbital_period[k1,k2]    = 1.0 / orbital_frequency[k1,k2]

    print( file=file_cut )

    ## 设置最小频率截断 | Set the minimum frequency cutoff
    orbital_frequency_min       = numpy.min( orbital_frequency )
    gravitational_frequency_min = 2.0 * orbital_frequency_min     ## 四极辐射中，引力波频率约为轨道频率的两倍 | In quadrupole radiation, the gravitational-wave frequency is about twice the orbital frequency
    print( " Orbital frequency estimate:            f_orbital_min =", orbital_frequency_min,       file=file_cut )
    print( " Gravitational Wave frequency estimate: f_GW_min      =", gravitational_frequency_min, file=file_cut )
    print(                                                                                         file=file_cut )

    ## 设置最小频率截断 | Set the minimum frequency cutoff
    frequency_cut = gravitational_frequency_min
    omega_cut     = 2.0 * math.pi * frequency_cut
    print( " Frequency Cut estimate: frequency_cut =", frequency_cut, file=file_cut )
    print( " Omega Cut estimate:     omega_cut     =", omega_cut,     file=file_cut )
    print(                                                            file=file_cut )

    ## 手动设定截断频率 | Manually set the cutoff frequency
    ## 已废弃 | Deprecated
    ## omega_cut = 2.0 * math.pi / 100.0

    #################################################

    ## 设置乌龟坐标 | Set the tortoise coordinate
    tortoise_R = Detector_Distance_R + 2.0 * total_mass * math.log( Detector_Distance_R / (2.0*total_mass) - 1.0)
    
    ## 对于多个 puncture 的情形，乌龟坐标的含义变得模糊，这里直接设置为探测器半径 | For the case of multiple punctures, the meaning of the tortoise coordinate becomes ambiguous, so here it is simply set to the detector radius
    ## if ( input_data.puncture_number > 2 ):
    ##     tortoise_R = Detector_Distance_R

    ## Psi4 信号的瞬时频率设置截断 | Set the cutoff using the instantaneous frequency of the Psi4 signal
    ## 误差较大，已放弃 | Abandoned due to large errors
    '''
    ## 设置初始时间 | Set the initial time
    t1 = tortoise_R

    ## 计算 Psi4 信号的瞬时频率 | Compute the instantaneous frequency of the Psi4 signal
    ## instantaneous_frequency_psi4_l2m2_real = instantaneous_frequency( psi4_l2m2_real2[detector_number_i], len(psi4_l2m2_real2[detector_number_i]) )
    instantaneous_frequency_psi4_l2m2m_real = get_frequency_at_t1( psi4_l2m2m_real2[detector_number_i], len(psi4_l2m2m_real2[detector_number_i]), t1 ) / (2.0*math.pi)
    instantaneous_frequency_psi4_l2m1m_real = get_frequency_at_t1( psi4_l2m1m_real2[detector_number_i], len(psi4_l2m1m_real2[detector_number_i]), t1 ) / (2.0*math.pi)
    instantaneous_frequency_psi4_l2m0_real  = get_frequency_at_t1( psi4_l2m0_real2[detector_number_i],  len(psi4_l2m0_real2[detector_number_i]),  t1 ) / (2.0*math.pi)
    instantaneous_frequency_psi4_l2m1_real  = get_frequency_at_t1( psi4_l2m1_real2[detector_number_i],  len(psi4_l2m1_real2[detector_number_i]),  t1 ) / (2.0*math.pi)
    instantaneous_frequency_psi4_l2m2_real  = get_frequency_at_t1( psi4_l2m2_real2[detector_number_i],  len(psi4_l2m2_real2[detector_number_i]),  t1 ) / (2.0*math.pi)
    print( f" t - r* = 0 时刻瞬时频率 l=2 m=-2 phi4_real = {instantaneous_frequency_psi4_l2m2m_real:.2f} 1/M" )
    print( f" t - r* = 0 时刻瞬时频率 l=2 m=-1 phi4_real = {instantaneous_frequency_psi4_l2m1m_real:.2f} 1/M" )
    print( f" t - r* = 0 时刻瞬时频率 l=2 m=0  phi4_real = {instantaneous_frequency_psi4_l2m0_real:.2f}  1/M" )
    print( f" t - r* = 0 时刻瞬时频率 l=2 m=1  phi4_real = {instantaneous_frequency_psi4_l2m1_real:.2f}  1/M" )
    print( f" t - r* = 0 时刻瞬时频率 l=2 m=2  phi4_real = {instantaneous_frequency_psi4_l2m2_real:.2f}  1/M" )

    ## 根据瞬时频率添加频率截断条件 | Add the frequency cutoff condition according to the instantaneous frequency
    frequency_cut_l2m2m = abs( instantaneous_frequency_psi4_l2m2m_real ) * 1.5
    frequency_cut_l2m1m = abs( instantaneous_frequency_psi4_l2m1m_real ) * 1.5
    frequency_cut_l2m0  = abs( instantaneous_frequency_psi4_l2m0_real  ) * 1.5
    frequency_cut_l2m1  = abs( instantaneous_frequency_psi4_l2m1_real  ) * 1.5
    frequency_cut_l2m2  = abs( instantaneous_frequency_psi4_l2m2_real  ) * 1.5
    
    ## 添加频域滤波条件 | Add the frequency-domain filtering condition
    omega_cut_l2m2m = 2.0 * math.pi / frequency_cut_l2m2m
    omega_cut_l2m1m = 2.0 * math.pi / frequency_cut_l2m1m
    omega_cut_l2m0  = 2.0 * math.pi / frequency_cut_l2m0
    omega_cut_l2m1  = 2.0 * math.pi / frequency_cut_l2m1
    omega_cut_l2m2  = 2.0 * math.pi / frequency_cut_l2m2

    if (omega_cut_l2m0 < omega_cut_l2m2):
        omega_cut_l2m0 = omega_cut_l2m2
    if (omega_cut_l2m1 < omega_cut_l2m2):
        omega_cut_l2m1 = omega_cut_l2m2
    if (omega_cut_l2m1m < omega_cut_l2m2):
        omega_cut_l2m1m = omega_cut_l2m2
    if (omega_cut_l2m2m < omega_cut_l2m2):
        omega_cut_l2m2m = omega_cut_l2m2
    '''
    
    ## 得到逆傅里叶变换的被积函数 | Obtain the integrand of the inverse Fourier transform
    psi4_l2m2m_real_omega_integration      = frequency_filter_integration( psi4_l2m2m_real_omega,      psi4_l2m2m_real_omega_spectrem,      omega_cut )
    psi4_l2m2m_imaginary_omega_integration = frequency_filter_integration( psi4_l2m2m_imaginary_omega, psi4_l2m2m_imaginary_omega_spectrem, omega_cut )
    psi4_l2m1m_real_omega_integration      = frequency_filter_integration( psi4_l2m1m_real_omega,      psi4_l2m1m_real_omega_spectrem,      omega_cut )
    psi4_l2m1m_imaginary_omega_integration = frequency_filter_integration( psi4_l2m1m_imaginary_omega, psi4_l2m1m_imaginary_omega_spectrem, omega_cut )
    psi4_l2m0_real_omega_integration       = frequency_filter_integration( psi4_l2m0_real_omega,       psi4_l2m0_real_omega_spectrem,       omega_cut )
    psi4_l2m0_imaginary_omega_integration  = frequency_filter_integration( psi4_l2m0_imaginary_omega,  psi4_l2m0_imaginary_omega_spectrem,  omega_cut )
    psi4_l2m1_real_omega_integration       = frequency_filter_integration( psi4_l2m1_real_omega,       psi4_l2m1_real_omega_spectrem,       omega_cut )
    psi4_l2m1_imaginary_omega_integration  = frequency_filter_integration( psi4_l2m1_imaginary_omega,  psi4_l2m1_imaginary_omega_spectrem,  omega_cut )
    psi4_l2m2_real_omega_integration       = frequency_filter_integration( psi4_l2m2_real_omega,       psi4_l2m2_real_omega_spectrem,       omega_cut )
    psi4_l2m2_imaginary_omega_integration  = frequency_filter_integration( psi4_l2m2_imaginary_omega,  psi4_l2m2_imaginary_omega_spectrem,  omega_cut )

    ## 在频域内进行逆傅里叶变换，得到引力波振幅 | Perform the inverse Fourier transform in the frequency domain to obtain the gravitational-wave amplitude
    ## l=2 m=-2 振幅 | l=2 m=-2 amplitude
    time_grid_h_plus_l2m2m, GW_h_plus_l2m2m \
        = inverse_fourier_transform( psi4_l2m2m_real_omega, psi4_l2m2m_real_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  
    time_grid_h_cross_l2m2m, GW_h_cross_l2m2m \
        = inverse_fourier_transform( psi4_l2m2m_imaginary_omega, psi4_l2m2m_imaginary_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )
    ## l=2 m=-1 振幅 | l=2 m=-1 amplitude
    time_grid_h_plus_l2m1m, GW_h_plus_l2m1m \
        = inverse_fourier_transform( psi4_l2m1m_real_omega, psi4_l2m1m_real_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  
    time_grid_h_cross_l2m1m, GW_h_cross_l2m1m \
        = inverse_fourier_transform( psi4_l2m1m_imaginary_omega, psi4_l2m1m_imaginary_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )
    ## l=2 m=0 振幅 | l=2 m=0 amplitude
    time_grid_h_plus_l2m0, GW_h_plus_l2m0 \
        = inverse_fourier_transform( psi4_l2m0_real_omega, psi4_l2m0_real_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  
    time_grid_h_cross_l2m0, GW_h_cross_l2m0 \
        = inverse_fourier_transform( psi4_l2m0_imaginary_omega, psi4_l2m0_imaginary_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )
    ## l=2 m=1 振幅 | l=2 m=1 amplitude
    time_grid_h_plus_l2m1, GW_h_plus_l2m1 \
        = inverse_fourier_transform( psi4_l2m1_real_omega, psi4_l2m1_real_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  
    time_grid_h_cross_l2m1, GW_h_cross_l2m1 \
        = inverse_fourier_transform( psi4_l2m1_imaginary_omega, psi4_l2m1_imaginary_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )
    ## l=2 m=2 振幅 | l=2 m=2 amplitude
    time_grid_h_plus_l2m2, GW_h_plus_l2m2 \
        = inverse_fourier_transform( psi4_l2m2_real_omega, psi4_l2m2_real_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  
    time_grid_h_cross_l2m2, GW_h_cross_l2m2 \
        = inverse_fourier_transform( psi4_l2m2_imaginary_omega, psi4_l2m2_imaginary_omega_integration, sampling_factor=2, original_zero_pad_factor=4 )  

    
    # 构造计算引力波振幅 h 的时间网格 | Construct the time grid for computing the gravitational-wave amplitude h
    # time_max = max( time2[detector_number_i] )
    # time_grid = numpy.linspace( tortoise_R, time_max, 2000 )
    # time_grid_new = numpy.linspace( 0, time_max-tortoise_R, len(time_grid) )  ## 将时间减去乌龟坐标 | Subtract the tortoise coordinate from the time
    # l=2 m=-2
    time_grid_h_plus_l2m2m_new  = time_grid_h_plus_l2m2m - tortoise_R
    time_grid_h_cross_l2m2m_new = time_grid_h_cross_l2m2m - tortoise_R
    # l=2 m=-1
    time_grid_h_plus_l2m1m_new  = time_grid_h_plus_l2m1m - tortoise_R
    time_grid_h_cross_l2m1m_new = time_grid_h_cross_l2m1m - tortoise_R
    # l=2 m=0
    time_grid_h_plus_l2m0_new  = time_grid_h_plus_l2m0 - tortoise_R
    time_grid_h_cross_l2m0_new = time_grid_h_cross_l2m0 - tortoise_R
    # l=2 m=1
    time_grid_h_plus_l2m1_new  = time_grid_h_plus_l2m1 - tortoise_R
    time_grid_h_cross_l2m1_new = time_grid_h_cross_l2m1 - tortoise_R
    # l=2 m=2
    time_grid_h_plus_l2m2_new  = time_grid_h_plus_l2m2 - tortoise_R
    time_grid_h_cross_l2m2_new = time_grid_h_cross_l2m2 - tortoise_R

    plt.figure( figsize=(8,8) )                                   ## 这里 figsize 可以设定图形的大小 | Here figsize sets the figure size
    plt.title( "Gravitational Wave Multipole Coefficients\n"
               rf"$R = {Detector_Distance_R}\,M$", fontsize=16 )
    plt.plot( time_grid_h_plus_l2m0_new, GW_h_plus_l2m0,  \
              color='red',    label=r"$\ell=2,\ m=0$: $h_+$",                  linewidth=2 )
    plt.plot( time_grid_h_cross_l2m0_new, GW_h_cross_l2m0, \
              color='orange', label=r"$\ell=2,\ m=0$: $h_\times$",  linestyle='--', linewidth=2 )
    plt.plot( time_grid_h_plus_l2m1_new, GW_h_plus_l2m1,  \
              color='green',  label=r"$\ell=2,\ m=1$: $h_+$",                  linewidth=2 )
    plt.plot( time_grid_h_cross_l2m1_new, GW_h_cross_l2m1, \
              color='cyan',   label=r"$\ell=2,\ m=1$: $h_\times$",  linestyle='--', linewidth=2 )
    plt.plot( time_grid_h_plus_l2m2_new, GW_h_plus_l2m2,  \
              color='black',  label=r"$\ell=2,\ m=2$: $h_+$",                  linewidth=2 )
    plt.plot( time_grid_h_cross_l2m2_new, GW_h_cross_l2m2, \
              color='gray',   label=r"$\ell=2,\ m=2$: $h_\times$",  linestyle='--', linewidth=2 )
    ## 修改前，已经废弃 | The previous version, deprecated
    '''
    if ( input_data.puncture_number > 2 ):
        plt.xlabel( "T - R [M]",  fontsize=16     )
    else:
        plt.xlabel( "T - R* [M]", fontsize=16     )
    '''
    ## 修改后，统一使用乌龟坐标 | After the modification, the tortoise coordinate is used uniformly
    plt.xlabel( r"$t - R^*\ [M]$", fontsize=16         )
    plt.ylabel( r"$R\,h$", fontsize=16     )
    plt.xlim( 0.0, max(time_grid_h_plus_l2m0_new) )
    plt.legend( loc='upper right'                 )
    plt.grid(   color='gray', linestyle='--', linewidth=0.5 )  # 显示网格线 | Show the grid lines
    plt.savefig( os.path.join(figure_outdir, "Gravitational_Wave_h_Detector_" + str(detector_number_i) + ".pdf") )
    

    if ( input_language == "Chinese" ):
        print( " 第 ", detector_number_i, " 个探测器半径数据画图完成 " )
        print(                                                    )
    elif ( input_language == "English" ):
        print( " The gravitational wave plot for detector no.", detector_number_i," has been finished " )
        print(                                                                                          )

    if ( detector_number_i == (input_data.Detector_Number-1) ):
        if ( input_language == "Chinese" ):
            print( " 对引力波强度振幅 h 画图结束 " )
            print(                               )
        elif ( input_language == "English" ):
            print( " The gravitational wave strin amplitude plots have been finished ! " )
            print(                                                                       )
    

    return

####################################################################################



####################################################################################

## 单独使用的例子 | An example of standalone usage
'''
## outdir = "./BBH_q=1"
outdir = "./3BH"
for i in range( input_data.Detector_Number ):
    generate_gravitational_wave_amplitude_plot(outdir, outdir, i)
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

    ## 对每个探测器半径提取引力波振幅并画图 | Extract and plot the gravitational-wave amplitude for each detector radius
    for i in range( input_data.Detector_Number ):
        generate_gravitational_wave_amplitude_plot( input_language, outdir, figure_dir, i )

####################################################################################



