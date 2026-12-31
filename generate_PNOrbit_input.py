
##################################################################
##
## 该文件生成 AMSS-NCKU 程序后牛顿轨道模块 PNOrbit 的输入文件 | This file generates the input file of the PNOrbit post-Newtonian orbit module of the AMSS-NCKU program
## 小曲 | XiaoQu
## 2024/11/27
## 2026/08/27 修改 | Modified on 2026/08/27
##
##################################################################


import numpy
import os 
import AMSS_NCKU_Input as input_data          ## 导入程序输入文件 | Import the program input file
import math

##################################################################

## 单位约定（与 PN_orbit.C 一致）：G = c = 1，总质量 M = m1 + m2 = 1。 | Unit convention (consistent with PN_orbit.C): G = c = 1, total mass M = m1 + m2 = 1.
## 在此几何单位制下，角动量与质量的平方同量纲（[S] = M^2）。 | In this geometric unit system, angular momentum has the same dimension as the square of mass ([S] = M^2).

##################################################################

## 该函数用于生成 PNOrbit（后牛顿轨道演化程序）的输入文件 | This function generates the input file of PNOrbit (the post-Newtonian orbit evolution code)
##
## 参数说明： | Parameter description:
##   puncture_data  : 由 puncture_initialize.py 构建的双黑洞初始参数对象，包含以下 |   puncture_data  : the binary-black-hole initial-parameter object built by puncture_initialize.py, containing the following
##   BBH_M1, BBH_M2         : 两个黑洞的质量（m1 + m2 = 1） |   BBH_M1, BBH_M2         : masses of the two black holes (m1 + m2 = 1)
##   position_BH[i]         : 黑洞 i 的初始位置（大质量黑洞在 +y 侧） |   position_BH[i]         : initial position of black hole i (the more massive black hole on the +y side)
##   momentum_BH[i]         : 黑洞 i 的初始动量 |   momentum_BH[i]         : initial momentum of black hole i
##   angular_momentum_BH[i] : 黑洞 i 的自旋角动量 —— 物理自旋 S_a = chi_a * m_a^2 |   angular_momentum_BH[i] : spin angular momentum of black hole i -- physical spin S_a = chi_a * m_a^2
##   distance_d0            : 双星初始坐标间距 |   distance_d0            : initial coordinate separation of the binary
##
##################################################################
    
def generate_AMSSNCKU_PNOrbit_input( input_language, puncture_data ): 

    ## 生成输入文件 AMSS-NCKU-PNOrbit.input | Generate the input file AMSS-NCKU-PNOrbit.input
    ## （AMSS_NCKU_Program.py 随后把它复制并重命名为 PN_Orbit.par） | (AMSS_NCKU_Program.py later copies it and renames it PN_Orbit.par)
    
    file1 = open( os.path.join(input_data.File_directory, "AMSS-NCKU-PNOrbit.input"), "w") 

    ## 对称质量比 nu = m1*m2/M^2 | Symmetric mass ratio nu = m1*m2/M^2
    symmetric_mass_ratio = puncture_data.BBH_M1 * puncture_data.BBH_M2 / ( (puncture_data.BBH_M1 + puncture_data.BBH_M2)**2 )

    print( "PN::mp = ",                            puncture_data.BBH_M1,                   file=file1 )  
    print( "PN::mm = ",                            puncture_data.BBH_M2,                   file=file1 )
    print( "PN::symmetric mass ratio =",           symmetric_mass_ratio,                   file=file1 )
  
    print( "PN::S_plusx   = ",                     puncture_data.angular_momentum_BH[0,0] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_plusy   = ",                     puncture_data.angular_momentum_BH[0,1] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_plusz   = ",                     puncture_data.angular_momentum_BH[0,2] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_minusx  = ",                     puncture_data.angular_momentum_BH[1,0] / ( puncture_data.BBH_M2**2 ), file=file1 )
    print( "PN::S_minusy  = ",                     puncture_data.angular_momentum_BH[1,1] / ( puncture_data.BBH_M2**2 ), file=file1 )
    print( "PN::S_minusz  = ",                     puncture_data.angular_momentum_BH[1,2] / ( puncture_data.BBH_M2**2 ), file=file1 )

    ## angular_momentum_BH 是"物理自旋"（有量纲量），不是无量纲自旋： | angular_momentum_BH is the "physical spin" (a dimensionful quantity), not the dimensionless spin:
    ## 而 PN_Orbit_Spin 版 C 程序的参数文件按文献惯例读取"无量纲自旋" chi_a | while the parameter file of the PN_Orbit_Spin version of the C code reads the "dimensionless spin" chi_a following the literature convention

    print( "PN::initial coordinate separation =" , input_data.Distance_PN_initial, file=file1 )
    print( "PN::wanted r = ",                      input_data.Distance_PN_final,   file=file1 )
    print( "PN::dT = 0.05",                                                        file=file1 )
    print( "PN::dumptime = 5.0",                                                   file=file1 )
    print( "PN::totaltime = 10000000.0",                                           file=file1 )
    
    file1.close()

    return 
    
##################################################################
    
    



##################################################################

## 该函数生成偏心版 PNOrbitEcc（PN_orbit_eccentric.C）的输入文件
## This function generates the input file of the eccentric PNOrbitEcc (PN_orbit_eccentric.C)
##
## 语义：从 Distance_PN_initial（远心点，偏心率 e0）含辐射演化到目标半长轴
##       wanted a = Distance_PN_final / (1 + e0)；停止在目标轨道的转折点
##       （Pr = 0），终态写入 PNorbitEcc_final.output 供 Python 解析
## Semantics: evolve with radiation from Distance_PN_initial (apastron,
##       eccentricity e0) down to the target semi-major axis
##       wanted a = Distance_PN_final / (1 + e0); stop at a turning point of
##       the target orbit (Pr = 0); the final state is written to
##       PNorbitEcc_final.output for the Python parser
## 注意：辐射反作用会按 Peters 规律使偏心率衰减，演化结束的偏心率低于 e0
## Note: radiation reaction decays the eccentricity (Peters); the final
##       eccentricity is smaller than e0

def generate_AMSSNCKU_PNOrbitEcc_input( input_language, puncture_data ):

    file1 = open( os.path.join(input_data.File_directory, "AMSS-NCKU-PNOrbitEcc.input"), "w")

    symmetric_mass_ratio = puncture_data.BBH_M1 * puncture_data.BBH_M2 / ( ( puncture_data.BBH_M1 + puncture_data.BBH_M2)**2 )
    e0 = puncture_data.ellipticity_e0

    print( "PN::symmetric mass ratio =",           symmetric_mass_ratio,                   file=file1 )
    print( "PN::mp = ",                            puncture_data.BBH_M1,                   file=file1 )
    print( "PN::S_plusx   = ",  puncture_data.angular_momentum_BH[0,0] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_plusy   = ",  puncture_data.angular_momentum_BH[0,1] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_plusz   = ",  puncture_data.angular_momentum_BH[0,2] / ( puncture_data.BBH_M1**2 ), file=file1 )
    print( "PN::S_minusx  = ",  puncture_data.angular_momentum_BH[1,0] / ( puncture_data.BBH_M2**2 ), file=file1 )
    print( "PN::S_minusy  = ",  puncture_data.angular_momentum_BH[1,1] / ( puncture_data.BBH_M2**2 ), file=file1 )
    print( "PN::S_minusz  = ",  puncture_data.angular_momentum_BH[1,2] / ( puncture_data.BBH_M2**2 ), file=file1 )
    print( "PN::eccentricity = ",                      e0,                                 file=file1 )
    print( "PN::initial coordinate separation =" ,     input_data.Distance_PN_initial,     file=file1 )
    print( "PN::wanted a = ", input_data.Distance_PN_final / ( 1.0 + e0 ),                 file=file1 )
    print( "PN::dumptime = 5.0",                                                          file=file1 )
    print( "PN::totaltime = 10000000.0",                                                  file=file1 )

    file1.close()

    return

##################################################################
