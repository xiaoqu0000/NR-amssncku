
#################################################
## 这里包含了数值相对论所需要的输入 | This file contains the inputs required for numerical relativity
#################################################

import numpy  
import math

#################################################
## 设置程序运行目录和计算资源
## Setting MPI processes and the output file directory
#################################################

File_directory   = "Pablo_Olliptic_BBH"           ## 程序运行目录             output file directory
Output_directory = "binary_output"                ## 存放二进制数据的子目录     binary data file directory
                                                  ## The file directory name should not be too long
MPI_processes    = 16                             ## 想要调用的进程数目        number of mpi processes used in the simulation
OMP_processes    = 4                              ## 想要调用的线程数目        number of OpenMP threads per MPI process
cores_per_numa   = OMP_processes                  ## number of CPU cores per NUMA node (for processor binding)

GPU_Calculation  = "no"                            ## 是否开启 GPU 计算，可选 yes 或 no   Use GPU or not 
GPU_Code_Choice  = "flash"                        ## GPU 内层代码选择，可选 flash 和 pro | GPU inner code choice: choose flash or pro

Build_System     = "auto"                          ## 编译方式：可选 auto（默认，机器上有 cmake 就用 cmake，否则退回 makefile）、cmake、makefile
                                                   ## Build system: "auto" (default: use cmake when available, fall back to makefile), "cmake", or "makefile
                                                   

#################################################
## 设置物理系统和程序计算方法
## Setting the physical system and numerical method
#################################################

Symmetry                 = "equatorial-symmetry"   ## Symmetry of System: choose equatorial-symmetry, no-symmetry, octant-symmetry
                                                   ## 注意：如果选择 octant-symmetry 最好使用固定网格计算，octant-symmetry 对移动网格有些 bug | Note: if octant-symmetry is chosen, it is better to use static grids; octant-symmetry has some bugs with moving grids 
Equation_Class           = "BSSN"                  ## Evolution Equation: choose "BSSN", "BSSN-EScalar", "BSSN-EM", "Z4C" 
                                                   ##       BSSN 和 Z4C   适合于 GR 旋转黑洞的真空计算 | BSSN and Z4C are suitable for vacuum simulations of rotating black holes in GR
                                                   ##       BSSN-EM      涉及 GR 带电黑洞的真空计算 | BSSN-EM involves vacuum simulations of charged black holes in GR
                                                   ##       BSSN-EScalar 涉及到标量张量-F(R) 理论的计算，需要在后面设定额外参数 | BSSN-EScalar involves calculations of the scalar-tensor f(R) theory; additional parameters must be set below
                                                   ## 注意：GPU 计算仅支持 BSSN      GPU calculation only supports "BSSN"
                                                   ## 这里选择 BSSN-EScalar，需要在后面设定 F(R) 理论的参数
                                                   ## If "BSSN-EScalar" is chosen, it is necessary to set other parameters below
Initial_Data_Method      = "Olliptic-NPuncture"    ## 设置求解数值相对论初值的方法
                                                   ## initial data method: choose "Ansorg-TwoPuncture", "Olliptic-NPuncture", "Lousto-Analytical", "Cao-Analytical"
                                                   ## 注意：当前 BSSN-EM 的计算不支持用解析公式 Lousto-Analytical、Cao-Analytical | Note: the current BSSN-EM calculation does not support the analytical formulae Lousto-Analytical, Cao-Analytical
                                                   ##      当前 BSSN-EScalar 的计算不支持用解析公式 Lousto-Analytical、Cao-Analytical | the current BSSN-EScalar calculation does not support the analytical formulae Lousto-Analytical, Cao-Analytical

Time_Evolution_Method    = "runge-kutta-45"        ## 时间演化方法     time evolution method: choose "runge-kutta-45"
Finite_Diffenence_Method = "6th-order"             ## 有限差分方法     finite-difference method: choose "2nd-order", "4th-order", "6th-order", "8th-order"


#################################################
## 设置时间演化信息
## Setting the time evolutionary information
#################################################

Start_Evolution_Time     = 0.0                    ## 起始演化时间   start evolution time t0
Final_Evolution_Time     = 1500.0                ## 最终演化时间   final evolution time t1
Check_Time               = 100.0
Dump_Time                = 50.0                   ## 每隔一定时间间隔储存数据   time inteval dT for dumping binary data
D2_Dump_Time             = 300.0                  ## dump the ascii data for 2d surface after dT'
Analysis_Time            = 0.1                    ## dump the puncture position and GW psi4 after dT"
Evolution_Step_Number    = 10000000               ## 最大迭代次数       stop the calculation after the maximal step number
Courant_Factor           = 0.4                    ## Courant 因子（决定每一步时间演化的时间间隔）    Courant Factor
Dissipation              = 0.2                    ## 耗散因子                                                                                    Kreiss-Oliger Dissipation Strength


#################################################
## 设置AMR网格信息
## Setting the AME grid structure
#################################################

basic_grid_set    = "Patch"                          ## 设定网格类型，可选 Patch 和 Shell-Patch     grid structure: choose "Patch" or "Shell-Patch"
grid_center_set   = "Cell"                           ## 网格中心设置，可选 Cell 和 Vertex           grid center: chose "Cell" or "Vertex"

grid_level        = 10                               ## 设置格点的总层数              total number of AMR grid levels
static_grid_level = 6                                ## 设置静态格点的层数            number of AMR static grid levels
moving_grid_level = [4, 4]                           ## 可移动格点的层数             number of AMR moving grid levels

analysis_level    = 0
refinement_level  = 4                                ## 从该层开始进行时间细化        time refinement start from this grid level

largest_box_xyz_max = [500.0, 500.0, 500.0]          ## 设置最外层格点的坐标最大值     scale of the largest box
                                                     ## not ne cess ary to be cubic for "Patch" grid s tructure
                                                     ## need to be a cubic box for "Shell-Patch" grid structure
## largest_box_xyz_min = - numpy.array(largest_box_xyz_max)  ## 设置最外层格点的坐标最小值 | set the minimum coordinates of the outermost grid points
largest_box_xyz_min = [-500.0, -500.0, -500.0]

static_grid_number = 128                             ## 设置固定格点每一层每一维数的格点数目（这里对应的 x 轴格点数目，yz 轴格点自动调整）
                                                     ## grid points of each static AMR grid (in x direction)
                                                     ## (grid points in y and z directions are automatically adjusted)
moving_grid_number = [64, 64]                        ## 设置可移动格点每一层每一维数的格点数目               grid points of each moving AMR grid
shell_grid_number  = [32, 32, 100]                   ## 设置最外层球状网格（shell patch）的格点数目     grid points of Shell-Patch grid
                                                     ## 以 phi、theta、r 的顺序给定                                        in (phi, theta, r) direction
devide_factor      = 2.0                             ## 设置相邻两层网格分辨率的比例（不要轻易改变）
                                                     ## resolution between different grid levels dh0/dh1, only support 2.0 now

static_grid_type   = 'Linear'                        ## 设置固定格点的类型，可选 'Linear'      AMR static grid structure , only supports "Linear"
moving_grid_type   = 'Linear'                        ## 设置可移动格点的类型，可选 'Linear'    AMR moving grid structure , only supports "Linear"

quarter_sphere_number = 128                          ## 1/4 球面积分的格点数目
                                                     ## grid number of 1/4 s pher ical surface
                                                     ## (which is needed for evaluating the spherical surface integral)

#################################################

## 设置黑洞 puncture（穿刺法）的信息
## Setting the puncture information
#################################################

puncture_number       = 2                                     

position_BH           = numpy.zeros( (puncture_number, 3) )   
parameter_BH          = numpy.zeros( (puncture_number, 3) )   
dimensionless_spin_BH = numpy.zeros( (puncture_number, 3) )   
momentum_BH           = numpy.zeros( (puncture_number, 3) )   

puncture_data_set     = "Manually"                       ## 设置双星轨道坐标的方式，可选 Manually 和 Automatically-BBH
                                                         ## Method to give Puncture’s positions and momentum
                                                         ## choose "Manually" or "Automatically-BBH"

##---------------------------------------------

## 设置每个黑洞的参数 (M Q* a*)  
## black hole parameter (M Q* a*)
## 质量  无量纲电荷  无量纲自旋 | mass, dimensionless charge, dimensionless spin
parameter_BH[0] = [ 36.0/(36.0+29.0),  0.0,  0.31 ]
parameter_BH[1] = [ 29.0/(36.0+29.0),  0.0, -0.46 ]
## parameter_BH[2] = [ 1.0/4.0,  0.0,  0.0 ]   ## 多黑动手动添加 | add manually for multiple black holes
## 注意，如果求解数值相对论初值的方法选为 Ansorg-TwoPuncture ，第一个黑洞必须为质量较大的那个，且黑洞总质量会自动 rescale 为 M=1 （其它情况下必须手动 rescale） | Note: if the initial data method is Ansorg-TwoPuncture, the first black hole must be the more massive one, and the total mass of the black holes is automatically rescaled to M=1 (in other cases it must be rescaled manually)

##---------------------------------------------

## 质量参数是裸质量还是 ADM 质量 | whether the mass parameters are bare or ADM masses
Initial_Data_Mass_Type = "ADM"
## 是否反解裸质量（仅对 ADM 有效） ## whether to invert the bare masses 
Solve_Bare_Mass = "yes"

##---------------------------------------------

## 设置每个黑洞的无量纲自旋
## dimensionless spin in each direction
## 无对称性时 ，需要手动给 3 个方向的自旋角动量 | when no symmetry is used, the spin angular momenta in all 3 directions must be given manually
dimensionless_spin_BH[0] = [ 0.0,  0.0,  0.31 ]
dimensionless_spin_BH[1] = [ 0.0,  0.0, -0.46 ]
## dimensionless_spin_BH[2] = [ 0.0,  0.0,  0.0 ]  ## 多黑动手动添加 | add manually for multiple black holes

##---------------------------------------------
## 如果设置双星初始轨道坐标的方式选为 Automatically-BBH，只需要给定黑洞参数，偏心率，距离即可 | if Automatically-BBH is chosen for the initial orbital coordinates, only the black hole parameters, eccentricity and separation need to be given
##---------------------------------------------

## 这一步与初值求解中的 Ansorg-TwoPuncture 配合使用中需要注意的问题 | points to note when using this step together with Ansorg-TwoPuncture in the initial data solution
## 用 Ansorg-TwoPuncture 求解初值，轨道坐标设置可以设置 Manually 和 Automatically-BBH 设置双星轨道坐标 | with Ansorg-TwoPuncture for the initial data, the orbital coordinates can be set either Manually or Automatically-BBH
## 但双星轨道坐标如果设置为 Manually 而不是 Automatically-BBH，则要细致设置 Puncture 的位置和动量取值，否则可能会使 TwoPuncture 程序无法正确读入输入而报错） | however, if the binary orbital coordinates are set to Manually instead of Automatically-BBH, the puncture positions and momenta must be set carefully, otherwise the TwoPuncture program may fail to read the input correctly and report an error)

## 双黑洞系统的初始间距与轨道类型
## initial orbit type, separation and eccentricity for BBHs system
## ( needed for "Automatically-BBH" case , not affect the "Manually" case )
orbit_type = "quasi-circular" ## 轨道类型  | orbit_type
                              ## choose "quasi-circular" or "eccentric"
e0       = 0.0
Distance = 10.0

## 是否允许从更远的位置进行后牛顿演化，以提高计算精度 | whether to allow post-Newtonian evolution from a farther separation to improve computational accuracy
Allow_PN_Evaluation = "yes"
Distance_PN_initial = 60.0
Distance_PN_final   = Distance

## 注意，如果设置双星初始轨道坐标的方式选为 Automatically-BBH，则程序自动调整将较大质量黑洞放在 y 轴正向，将较小质量黑洞放在 y 轴负向 | Note: if Automatically-BBH is chosen, the program automatically places the more massive black hole on the positive y-axis and the less massive one on the negative y-axis
##       如果设置双星初始轨道坐标的方式选为 Manually，且则需要手动调整到 y 轴方向 | if Manually is chosen, the positions must be adjusted manually to the y-axis direction 
## use Brugmann's convention
##  -----0-----> y
##   -      +     

##---------------------------------------------
## 如果设置 puncture 初始轨道坐标的方式选为 Manually，还需要手动给定所有黑洞参数
## If puncture_data_set is chosen to be "Manually", it is necessary to set the position and momentum of each puncture manually
##---------------------------------------------

## 设置每个黑洞的初始位置     initial position for each puncture
position_BH[0]  = [  0.0,  +4.4615385,  0.0 ]
position_BH[1]  = [  0.0,  -5.5384615,  0.0 ]
## position_BH[2]  = [ 0.0,  0.0, 0.0 ]  ## 多黑洞手动添加 | add manually for multiple black holes

## 设置每个黑洞的动量信息    initial mumentum for each puncture
## (needed for "Manually" case, does not affect the "Automatically-BBH" case)
momentum_BH[0]  = [ -0.0953015, -0.00084515,   0.0 ]
momentum_BH[1]  = [ +0.0953015, +0.00084515,   0.0 ]
## momentum_BH[2]  = [   0.0,    0.0,  0.0 ]  ## 多黑洞手动添加 | add manually for multiple black holes

##---------------------------------------------


#################################################
## 设置引力波和探测器的相关信息
## Setting the gravitational wave information
#################################################

GW_L_max        = 4                      ## 引力波最大的 L    maximal L number in gravitational wave
GW_M_max        = 4                      ## 引力波最大的 M    maximal M number in gravitational wave
Detector_Number = 11                     ## 探测器的数目            number of dector
Detector_Rmin   = 50.0                   ## 最近探测器的距离   nearest dector distance
Detector_Rmax   = 150.0                  ## 最远探测器的距离   farest dector distance

#################################################


#################################################

## 设置表观视界的参数
## Setting the apprent horizon

AHF_Find       = "no"                    ## 是否开启表观视界计算，可选 yes 或 no | whether to enable the apparent horizon calculation: choose yes or no

AHF_Find_Every = 24
AHF_Dump_Time  = 20.0

#################################################



#################################################

## 设置二进制文件的输出格式 | settings for output format of binary data
output_binary_format         = "C-bin-format"              ## 可选 "C-bin-format", "vtk-format"（VisIt/ParaView 可直接打开）,"hdf5-format"（HDF5 依赖）,"all-format"（三种格式同时输出）
                                                           ## choose "C-bin-format", "vtk-format" (directly openable by VisIt/ParaView), "hdf5-format" (needs HDF5), "all-format" (write all three formats)

## 设置二进制画图相关信息 | settings for binary data plotting
plot_binary_data_set         = "xy-xz-yz-plot"             ## 选择 "xy-plot", "xz-plot", "yz-plot", "xy-xz-yz-plot" | choose one of "xy-plot", "xz-plot", "yz-plot", "xy-xz-yz-plot"
plot_binary_data_type        = "Linear"                    ## 对哈密顿约束、共形因子 phi、TrK、Lapse 的数据画图选择 | plotting choice for data such as the Hamiltonian constraint, conformal factor phi, TrK, and Lapse
                                                           ## 选择 "Linear", "Logarithmic"（或 "Log"） | choose "Linear" or "Logarithmic" (or "Log")
plot_binary_data_level       = "All-Level"                 ## 选择 "All-level", "Single-level" | choose "All-level" or "Single-level"
plot_binary_data_levelnumber = static_grid_level-1         ## 选择对哪个层来进行画图 | choose which grid level to plot
enable_pdf_for_binary_plot   = "no"                        ## 是否额外生成二进制数据的 pdf 图（二进制数据默认绘制 png 图）
plot_binary_data_processes   = OMP_processes               ## 二进制数据并行画图使用的进程数目       number of processes used in parallel binary data plotting
                                                           ## 如果设为 0，则自动使用所有 CPU 核数   if set to 0, all CPU cores are used automatically
                                                           
## 设置其它画图信息  | other settings for plotting

## 引力波观测方向（球坐标） | gravitational-wave observation direction (spherical coordinates)
GW_Observation_Theta = 0.0
GW_Observation_Phi   = 0.0

#################################################


#################################################

## 标量-张量-f(R) 理论的一些参数 | some parameters of the scalar-tensor f(R) theory
## 仅对 BSSN-EScalar 的计算有影响
## Other parameters (testing)
## Only influence the Equation_Class = "BSSN-EScalar" case

FR_a2     = 3.0        ## f(R) = R + a2 * R^2    
FR_l2     = 10000.0
FR_phi0   = 0.00005
FR_r0     = 120.0
FR_sigma0 = 8.0
FR_Choice = 2          ## Choice 1 2 3 4 5
                       ## 可选为 1 2 3 4 5 | choose from 1 2 3 4 5
                       ## 1: phi(r) = phi0 * Exp(-(r-r0)**2/sigma0)  
                       ##    V(r)   = 0
                       ## 2: phi(r) =  phi0 * a2^2/(1+a2^2)  
                       ##    V(r)   = Exp(-8*Sqrt(PI/3)*phi(r)) * (1-Exp(4*Sqrt(PI/3)*phi(r)))**2 / (32*PI*a2)
                       ## 3: Schrodinger-Newton 系统给定的 phi(r) | phi(r) given by the Schrodinger-Newton system 
                       ##    V(r)   = Exp(-8*Sqrt(PI/3)*phi(r)) * (1-Exp(4*Sqrt(PI/3)*phi(r)))**2 / (32*PI*a2)
                       ## 4: phi(r) = phi0 * 0.5 * ( tanh((r+r0)/sigma0) - tanh((r-r0)/sigma0) )  
                       ##    V(r)   = 0
                       ## 5: phi(r) = phi0 * Exp(-(r-r0)**2/sigma)   
                       ##    V(r)   = 0


#################################################
## 其它选项，还在测试中 | Other options, still under testing
## 但不建议用户轻易改动这些选项
## Other parameters (testing)
## (please do not change if not necessary)
#################################################

boundary_choice = "BAM-choice"     ## 索莫菲边界条件设定，可选 "BAM-choice" 和 "Shibata-choice"
                                   ## Sommerfeld boundary condition : choose "BAM-choice" or "Shibata-choice" 
                                   ## 目前的版本定建议选为 "BAM-choice" | For the current version, "BAM-choice" is recommended          
                                   ## prefer "BAM-choice"

gauge_choice  = 0                  ## 规范条件选取 | gauge condition choice
                                   ## 0: B^i gauge
                                   ## 1: David's puncture gauge
                                   ## 2: MB B^i gauge               ## 对Z4C和GPU计算好像有bug | seems to have bugs for Z4C and GPU calculations
                                   ## 3: RIT B^i gauge
                                   ## 4: MB beta gauge 
                                   ## 5: RIT beta gauge 
                                   ## 6: MGB1 B^i gauge
                                   ## 7: MGB2 B^i gauge
                                   ## 目前的版本建议选为 0 或 1 | For the current version, 0 or 1 is recommended
                                   ## prefer 0 or 1
                                   
tetrad_type  = 2                   ## tetradtype 
                                   ## 选取 0 1 2 | Choose from 0, 1 or 2
                                   ## choose 0 1 2
                                   ## 目前的版本建议选为 2 | For the current version, 2 is recommended
                                   ## prefer 2
                
                                   ## 以下   v:r; u: phi; w: theta | in the following, v: r; u: phi; w: theta
                                   ##       v^a = (x,y,z)
                                   ## 0: orthonormal order: v,u,w
                                   ##    v^a = (x,y,z)   
                                   ##    m = (phi - i theta)/sqrt(2) 
                                   ##    following Frans, Eq.(8) of  PRD 75, 124018(2007)
                                   ## 1: orthonormal order: w,u,v
                                   ##    m = (theta + i phi)/sqrt(2) 
                                   ##    following Sperhake, Eq.(3.2) of  PRD 85, 124062(2012)    
                                   ## 2: orthonormal order: v,u,w
                                   ##    v_a = (x,y,z)
                                   ##    m = (phi - i theta)/sqrt(2) 
                                   ##    following Frans, Eq.(8) of  PRD 75, 124018(2007)
                                    
BSSN_chi_min = 1e-5
################################################# 

