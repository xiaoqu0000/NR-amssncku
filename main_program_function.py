
##################################################################
##
## 这个文件设定了 AMSS-NCKU Python 主程序的一些特殊功能 | This file sets up some special functions of the AMSS-NCKU Python main program
## 小曲 | Xiaoqu
## 2026/02/15
##
##################################################################

import sys
import os
import shutil
import glob
import generate_macrodef
import print_information
import makefile_and_run_new as makefile_and_run
import bare_mass_solver
import bare_mass_solver_analytical
import AMSS_NCKU_Input as input_data

##################################################################

## 选择终端的输出语言 | Choose the output language of the terminal

def setting_language():

    print(                                                      )
    print( " Please Choosing the Language for terminal output " )
    print( " Input 'English' or 'Chinese' "                     )
    print(                                                      )

    ## 如果属于语言不正确，则重新输入，直到用户输入正确的语言 | If the input language is incorrect, re-enter it until the user inputs a valid language
    while True:
        try: 
            ## 输入选择的语言 | Input the chosen language
            input_language = input() 
        
            ## 如果选择汉语，可以跳出循环 | If Chinese is chosen, break out of the loop
            if ( input_language == "Chinese" ):
                print(                                       )
                print( " 选择的屏幕输出语言为 ", input_language )         
                print(                                       )
                break  # 输入合法，跳出循环 | Valid input, break out of the loop
            ## 如果选择英语，可以跳出循环 | If English is chosen, break out of the loop
            elif ( input_language == "English" ):
                print(                                        )
                print( " Chosen Language is ", input_language )         
                print(                                        )
                break  # 输入合法，跳出循环 | Valid input, break out of the loop
            ## 如果用户没有按照要求输入，则要求用户重新输入 | If the user does not input as required, ask the user to re-enter
            else:
                print(                                                              )
                print( " Please Choosing the correct Language for terminal output " )
                print( " Input 'English' or 'Chinese' "                             )
                print( " Other languages are not supproted "                        )
                print(                                                              )
        except ValueError:
            print(                                                              )
            print( " Please Choosing the correct Language for terminal output " )
            print( " Input 'English' or 'Chinese' "                             )
            print( " Other languages are not supproted "                        )
            print(                                                              )
            
    return input_language

##################################################################



##################################################################

## 当设定的文件夹存在时 | When the configured folder exists
## 这个函数用来设定是否覆盖上一次计算 | This function sets whether to overwrite the previous calculation

def continue_or_stop( File_directory, input_language ):

    ## 如果设定的输出目录存在，则根据用户的选择看是否继续计算 | If the configured output directory exists, decide whether to continue the calculation according to the user's choice
    if os.path.exists(File_directory):
    
        if ( input_language == "Chinese" ):
            print(                                                                                         )
            print( " 设定的输出目录存在，是否同意覆盖当前目录？ "                                                 )
            print( " 如果同意覆当前目录，请输入'continue'继续计算 "                                              )
            print( " 如果不同意覆当前目录，请输入'stop'退出计算，并在输入文件 AMSS_NCKU_Input.py 中重新设置输出目录 "  )
            print(                                                                                         )
        elif ( input_language == "English" ):    
            print(                                                                                                          )
            print( " Output dictionary has been existed !!!  "                                                              )
            print(                                                                                                          )
            print( " If you want to overwrite the existing file directory, please input 'continue' in the terminal !! "     ) 
            print(                                                                                                          )
            print( " If you want to retain the existing file directory, please input 'stop' in the terminal to stop the "   ) 
            print( " simulation. Then you can reset the output dictionary in the input script file AMSS_NCKU_Input.py !!! " )
            print(                                                                                                          )
        
        ## 设定输入，是否覆盖原有文件夹 | Set the input: whether to overwrite the existing folder
        
        while True:
            try:
                inputvalue = input()
                ## 如果同意覆盖当前目录文件目录，则退出计算，同时去除当前文件目录 | If overwriting the current file directory is agreed, exit the calculation and remove the current file directory
                if ( inputvalue == "continue" ):
                    if ( input_language == "Chinese" ):
                        print(             )
                        print( " 继续计算 " )
                        print(             )
                    elif ( input_language == "English" ):
                        print(                                  )
                        print( " Continue the calculation !!! " )
                        print(                                  )
                    break  # 输入合法，跳出循环 | Valid input, break out of the loop
                ## 如果不同意覆盖当前目录文件目录，则退出计算，同时保留当前文件目录 | If overwriting the current file directory is not agreed, exit the calculation and keep the current file directory 
                elif ( inputvalue == "stop" ):
                    if ( input_language == "Chinese" ):
                        print(             )
                        print( " 退出计算 " )
                        print(             )
                    elif ( input_language == "English" ):
                        print(                                 )
                        print( " Stop the calculation !!! "    )
                        print(                                 )
                    ## 退出整个程序 | Exit the whole program
                    sys.exit() 
                ## 如果用户没有按照要求输入，则要求用户重新输入 | If the user does not input as required, ask the user to re-enter 
                else:
                    if ( input_language == "Chinese" ):
                        print(                                          )
                        print( " 请输入你的选择: 'continue' 或 'stop' !! " )
                        print(                                          )
                    elif ( input_language == "English" ):
                        print(                                                    )
                        print( " Please input your choice !!! "                   )
                        print( " Input 'continue' or 'stop' in the terminal !!! " )
                        print(                                                    )
            except ValueError:
                if ( input_language == "Chinese" ):
                    print(                                            )
                    print( " 请输入你的选择: 'continue' 或 'stop' !! " )
                    print(                                            )
                elif ( input_language == "English" ):
                    print(                                                    )
                    print( " Please input your choice !!! "                   )
                    print( " Input 'continue' or 'stop' in the terminal !!! " )
                    print(                                                    )
                    
    return


##################################################################



##################################################################

##  这个函数根据算法和参数生成 AMSS-NCKU 的宏文件 | This function generates the AMSS-NCKU macro file from the algorithm and parameters

def generate_macrodef_file( input_language ):

    if ( input_language == "Chinese" ):
        print(                                       ) 
        print( " 根据算法和参数生成 AMSS-NCKU 的宏文件 " ) 
        print(                                       ) 
    elif ( input_language == "English" ): 
        print(                                                                               )     
        print( " Automatically generating the macro file for AMSS-NCKU C++ executable file " ) 
        print( " (Based on the finite-difference numerical scheme) "                         )
        print(                                                                               )

    generate_macrodef.generate_macrodef_h()
    
    if ( input_language == "Chinese" ):
        print( " AMSS-NCKU 程序的宏文件 macrodef.h 已生成 " )  
    elif ( input_language == "English" ):  
        print( " The macro file for AMSS-NCKU macrodef.h has been generated." )
     
    generate_macrodef.generate_macrodef_fh()
    
    if ( input_language == "Chinese" ):
        print( " AMSS-NCKU 程序的宏文件 macrodef.fh 已生成 " )  
    elif ( input_language == "English" ):
        print( " The macro file for AMSS-NCKU macrodef.fh has been generated." )
        
    return
    
##################################################################



##################################################################

##  这个函数根据输入文件中选择的计算方式（CPU 或 GPU） | This function determines, according to the calculation mode (CPU or GPU) chosen in the input file,
##  以及 GPU 内层代码的选择（flash 或 pro） | and the choice of the GPU inner code (flash or pro),
##  确定编译时所使用的源代码文件夹 | the source-code folder used for compilation

def select_source_path( input_language ):

    AMSS_NCKU_shared_path = "AMSS_NCKU_source"

    if ( input_data.GPU_Calculation == "no" ):
        ## 选择 CPU 计算时使用 AMSS_NCKU_source/ABE_CPU | Use AMSS_NCKU_source/ABE_CPU when CPU calculation is chosen
        AMSS_NCKU_source_path = os.path.join( AMSS_NCKU_shared_path, "ABE_CPU" )
    elif ( input_data.GPU_Calculation == "yes" ):
        ## 选择 GPU 计算时根据 GPU_Code_Choice 选择源代码文件夹 | When GPU calculation is chosen, select the source-code folder according to GPU_Code_Choice
        if ( input_data.GPU_Code_Choice == "flash" ):
            AMSS_NCKU_source_path = os.path.join( AMSS_NCKU_shared_path, "ABE_GPU_flash" )
        elif ( input_data.GPU_Code_Choice == "pro" ):
            AMSS_NCKU_source_path = os.path.join( AMSS_NCKU_shared_path, "ABE_GPU_pro" )
        else:
            if ( input_language == "Chinese" ):
                print( " GPU 代码选择设置出错，请将 AMSS_NCKU_Input.py 中的 GPU_Code_Choice 设为 flash 或 pro " )
            elif ( input_language == "English" ):
                print( " GPU code choice setting is wrong, please set GPU_Code_Choice to flash or pro in AMSS_NCKU_Input.py " )
            raise SystemExit(1)
    else:
        if ( input_language == "Chinese" ):
            print( " CPU/GPU 计算设置出错，请将 AMSS_NCKU_Input.py 中的 GPU_Calculation 设为 yes 或 no " )
        elif ( input_language == "English" ):
            print( " CPU/GPU numerical calculation setting is wrong, please set GPU_Calculation to yes or no " )
        raise SystemExit(1)

    return AMSS_NCKU_source_path

##################################################################



##################################################################

##  这个函数准备 AMSS-NCKU 的编译目录 | This function prepares the compile directory of AMSS-NCKU
##  拷贝源代码（CPU 或 GPU）、合并公共源码（ABE_common/AHF_common）、拷贝初值程序源码
##  （PN_Orbit、TwoPuncture_OMP、Olliptic/Olliptic_ID）以及生成的宏文件 | It copies the sources
##  (CPU or GPU), merges the common sources (ABE_common/AHF_common), copies the
##  initial-data solver sources (PN_Orbit, TwoPuncture_OMP, Olliptic/Olliptic_ID), and the
##  generated macro files
##
##  返回编译目录路径 | Returns the path of the compile directory

def prepare_compile_directory( input_language, File_directory ):

    ## 根据输入文件中选择的计算方式（CPU 或 GPU）确定源代码文件夹 | Determine the source-code folder according to the calculation mode (CPU or GPU) chosen in the input file
    AMSS_NCKU_source_path = select_source_path( input_language )

    ## 如果 AMSS-NCKU 的源文件夹不存在，则输出编译出错的信息 | If the AMSS-NCKU source folder does not exist, print the compilation error message
    if not os.path.exists(AMSS_NCKU_source_path):
        print_information.print_compile_AMSS_NCKU_debug( input_language )  ## 输出编译出错的信息 | Print the compilation error message

    ## 编译目录 | The compile directory
    AMSS_NCKU_compile_path = os.path.join(File_directory, "AMSS_NCKU_compile")

    ## 拷贝 AMSS-NCKU 的源文件（CPU 或 GPU 代码），准备编译 | Copy the AMSS-NCKU source files (CPU or GPU code) to prepare for compilation
    ## 排除源码树中标注弃用的旧目录（如 "TwoPuncture not used"/"not usd"），不带入编译目录
    ## stale folders explicitly marked unused in the source tree are excluded
    shutil.copytree(AMSS_NCKU_source_path, AMSS_NCKU_compile_path,
                    ignore=shutil.ignore_patterns("TwoPuncture not used", "TwoPuncture not usd", "GPU old not used"))

    ## 拷贝 CPU 与 GPU 计算共用的组件所在目录 | The directory holding the components shared by the CPU and GPU calculations
    AMSS_NCKU_shared_path = "AMSS_NCKU_source"

    ## 合并公共源码：ABE_common -> 编译目录根层，AHF_common（平铺）-> 编译目录 AHF/ 子目录 | Merge common sources: ABE_common to the compile-dir root, flat AHF_common into AHF/
    ## ABE_common 内部的子文件夹（write_file、initial_data 等）只是仓库里的分类，
    ## 合并时一律平铺到编译目录根层，保持三棵树的 makefile/CMakeLists 源列表不变
    ## Subfolders inside ABE_common (write_file, initial_data, ...) are a
    ## repository-side grouping only; they are flattened onto the compile-dir
    ## root so that the source lists in the three trees' makefiles/CMakeLists
    ## stay unchanged.
    for _common_name, _dest_subdir in (("ABE_common", ""), ("AHF_common", "AHF")):
        AMSS_NCKU_common_path = os.path.join(AMSS_NCKU_shared_path, _common_name)
        if os.path.isdir(AMSS_NCKU_common_path):
            for root, dirs, fnames in os.walk(AMSS_NCKU_common_path):
                dst_root = os.path.join(AMSS_NCKU_compile_path, _dest_subdir) if _dest_subdir else AMSS_NCKU_compile_path
                os.makedirs(dst_root, exist_ok=True)
                for fname in fnames:
                    shutil.copy2(os.path.join(root, fname), os.path.join(dst_root, fname))

    ## 拷贝后牛顿演化程序 PNOrbit 的源码 | Copy the sources of the post-Newtonian program PNOrbit
    PNOrbit_source_path = os.path.join(AMSS_NCKU_shared_path, "PN_Orbit")
    if os.path.exists(PNOrbit_source_path):
        shutil.copytree(PNOrbit_source_path, os.path.join(AMSS_NCKU_compile_path, "PN_Orbit"))

    ## 拷贝 TwoPuncture 初值程序的源码 | Copy the sources of the TwoPuncture initial-data program
    ## GPU 开时（gpu-flash 与 gpu-pro 均为此分支）用 GPU 版源码（TwoPuncture_GPU，
    ## 含 CUDA 内核），GPU 关时用 OpenMP 版（TwoPuncture_OMP）
    ## With the GPU on (both gpu-flash and gpu-pro take this branch), the GPU
    ## sources (TwoPuncture_GPU, with CUDA kernels) are used; with the GPU off,
    ## the OpenMP ones (TwoPuncture_OMP)
    if ( input_data.GPU_Calculation == "yes" ):
        TwoPuncture_source_folder = "TwoPuncture_GPU"
    else:
        TwoPuncture_source_folder = "TwoPuncture_OMP"
    ## 源码位于新目录 AMSS_NCKU_source/TwoPuncture/ 之下 | the sources live
    ## under the new directory AMSS_NCKU_source/TwoPuncture/
    ## （兼容旧布局：直接位于 AMSS_NCKU_source/ 之下时也可找到）
    ## (older layout with the folder directly under AMSS_NCKU_source/ still works)
    TwoPuncture_source_path = os.path.join(AMSS_NCKU_shared_path, "TwoPuncture", TwoPuncture_source_folder)
    if not os.path.exists(TwoPuncture_source_path):
        TwoPuncture_source_path = os.path.join(AMSS_NCKU_shared_path, TwoPuncture_source_folder)
    if os.path.exists(TwoPuncture_source_path):
        shutil.copytree(TwoPuncture_source_path, os.path.join(AMSS_NCKU_compile_path, TwoPuncture_source_folder),
                        ignore=shutil.ignore_patterns("exe", "build", "build_sf", "obj"))
    else:
        if ( input_language == "Chinese" ):
            print( " 错误：找不到 TwoPuncture 初值程序源码目录：", TwoPuncture_source_path )
        elif ( input_language == "English" ):
            print( " Error: cannot find the TwoPuncture source directory: ", TwoPuncture_source_path )
        raise SystemExit(1)

    ## 拷贝 Olliptic 初值求解程序（独立的 CMake 工程）| Copy the Olliptic initial-data solver
    ## GPU 开时用 GPU 版源码，否则用 OpenMP 版 | GPU sources when the GPU is on, else the OpenMP ones
    ## 注意：不拷贝其 exe/ 与 build/ 构建产物目录，避免把旧二进制带进编译目录 | Note: the exe/ and build/ build-artifact directories are excluded, so that no stale binary is copied into the compile directory
    if ( input_data.GPU_Calculation == "yes" ):
        Olliptic_source_folder = "Olliptic_ID_GPU"
    else:
        Olliptic_source_folder = "Olliptic_ID_OMP"
    Olliptic_source_path = os.path.join(AMSS_NCKU_shared_path, "Olliptic", Olliptic_source_folder)
    if os.path.exists(Olliptic_source_path):
        Olliptic_compile_path = os.path.join(AMSS_NCKU_compile_path, "Olliptic")
        os.makedirs(Olliptic_compile_path, exist_ok=True)
        shutil.copytree(Olliptic_source_path, os.path.join(Olliptic_compile_path, "Olliptic_ID"),
                        ignore=shutil.ignore_patterns("exe", "build", "build_linux", "obj", "run_inputs", "run_test", "run_test_cmake"))

    ## 将生成的宏文件拷贝进 AMSS-NCKU 的代码文件夹 | Copy the generated macro files into the AMSS-NCKU code folder
    macrodef_h_path  = os.path.join(File_directory, "macrodef.h")
    macrodef_fh_path = os.path.join(File_directory, "macrodef.fh")

    shutil.copy2(macrodef_h_path,  AMSS_NCKU_compile_path)
    shutil.copy2(macrodef_fh_path, AMSS_NCKU_compile_path)

    return AMSS_NCKU_compile_path

##################################################################



##################################################################

##  这个函数把编译好的可执行文件复制到程序运行目录 | This function copies the built executables to the program's running directory
##  包括主程序 ABE/ABEGPU，以及按初值方法与 puncture 设定所选的可执行文件
##  （TwoPunctureABE、Olliptic、PNOrbit）| Including the main program ABE/ABEGPU and,
##  according to the initial-data method and the puncture setup, the executables
##  TwoPunctureABE, Olliptic, and PNOrbit

def copy_executables_to_output( input_language, AMSS_NCKU_compile_path, output_directory ):

    ## 复制主程序可执行文件 ABE/ABEGPU 到程序运行目录 | Copy the main executable ABE/ABEGPU to the program's running directory
    if (input_data.GPU_Calculation == "no"):
        ABE_file = os.path.join(AMSS_NCKU_compile_path, "ABE")
    elif (input_data.GPU_Calculation == "yes"):
        ABE_file = os.path.join(AMSS_NCKU_compile_path, "ABEGPU")

    ## 如果找不到可执行文件 ABE/ABEGPU，屏幕输出报错信息 | If the executable ABE/ABEGPU cannot be found, print the error message to the screen
    if not os.path.exists( ABE_file ):
        print_information.print_no_ABE_error( input_language )

    shutil.copy2(ABE_file, output_directory)

    ## 如果初值方法选为 TwoPuncture，复制可执行文件 TwoPunctureABE | If the initial-data method is chosen as TwoPuncture, copy the executable TwoPunctureABE
    if ( input_data.Initial_Data_Method == "Ansorg-TwoPuncture" ):

        ## GPU 开时可执行文件位于 TwoPuncture_GPU/exe/ 下；CPU 时在编译目录根层
        ## With the GPU on the executable lives in TwoPuncture_GPU/exe/; with the CPU at the compile-dir root
        if ( input_data.GPU_Calculation == "yes" ):
            TwoPuncture_file = os.path.join(AMSS_NCKU_compile_path, "TwoPuncture_GPU", "exe", "TwoPunctureABE")
        else:
            TwoPuncture_file = os.path.join(AMSS_NCKU_compile_path, "TwoPunctureABE")

        ## 如果找不到可执行文件 TwoPunctureABE，屏幕输出报错信息 | If the executable TwoPunctureABE cannot be found, print the error message to the screen
        if not os.path.exists( TwoPuncture_file ):
            print_information.print_no_TwoPunture_error( input_language )

        shutil.copy2(TwoPuncture_file, output_directory)

    ## 如果初值方法选为 Olliptic-NPuncture，或请求反解裸质量，复制可执行文件 Olliptic
    ## If the initial-data method is Olliptic-NPuncture, or the bare-mass inversion is
    ## requested, copy the executable Olliptic
    if ( olliptic_required() ):

        ## Olliptic 的编译产物位于 Olliptic/Olliptic_ID/exe/ 下（Linux 为 Olliptic，Windows 为 Olliptic.exe）
        ## The Olliptic build product lives in Olliptic/Olliptic_ID/exe/ (Olliptic on Linux, Olliptic.exe on Windows)
        Olliptic_file = os.path.join(AMSS_NCKU_compile_path, "Olliptic", "Olliptic_ID", "exe", "Olliptic")
        if not os.path.exists( Olliptic_file ):
            Olliptic_file = os.path.join(AMSS_NCKU_compile_path, "Olliptic", "Olliptic_ID", "exe", "Olliptic.exe")

        ## 如果找不到可执行文件 Olliptic，屏幕输出报错信息 | If the executable Olliptic cannot be found, print the error message to the screen
        if not os.path.exists( Olliptic_file ):
            print_information.print_no_Olliptic_error( input_language )

        shutil.copy2( Olliptic_file, os.path.join(output_directory, "Olliptic") )

    ## 如果设置 puncture 的方式选为 Automatically-BBH，且允许后牛顿演化，复制可执行文件 PNOrbit（偏心模式为 PNOrbitEcc）| If the puncture setup is chosen as Automatically-BBH and post-Newtonian evolution is allowed, copy the executable PNOrbit (PNOrbitEcc in the eccentric mode)
    if ( input_data.puncture_data_set == "Automatically-BBH" and input_data.Allow_PN_Evaluation == "yes" ):

        if ( getattr( input_data, "orbit_type", "quasi-circular" ) == "eccentric" ):

            PNOrbitEcc_file = os.path.join(AMSS_NCKU_compile_path, "PNOrbitEcc")
            if not os.path.exists( PNOrbitEcc_file ):
                print_information.print_no_PNOrbit_error( input_language )
            shutil.copy2(PNOrbitEcc_file, output_directory)

        else:

            PNOrbit_file = os.path.join(AMSS_NCKU_compile_path, "PNOrbit")

            ## 如果找不到可执行文件 PNOrbit，屏幕输出报错信息 | If the executable file PNOrbit cannot be found, print the error message to the screen
            if not os.path.exists( PNOrbit_file ):
                print_information.print_no_PNOrbit_error( input_language )

            shutil.copy2(PNOrbit_file, output_directory)

    return

##################################################################



##################################################################

##  是否需要 Olliptic 可执行文件（仅 Olliptic-NPuncture 需要）
##  whether the Olliptic executable is needed (only for Olliptic-NPuncture)

def olliptic_required():

    return ( input_data.Initial_Data_Method == "Olliptic-NPuncture" )

##################################################################



##################################################################

##  需要时把 ADM 质量反解为裸质量 | invert the ADM masses into bare masses when requested
##  Olliptic-NPuncture 用 Olliptic 迭代，Lousto/Cao 用解析公式，其它方法原样返回
##  Olliptic-NPuncture iterates with Olliptic, Lousto/Cao use their analytic formula,
##  other methods return the data unchanged

def solve_bare_masses_if_requested( input_language, puncture_data, setup_data, output_directory ):

    if not ( input_data.Initial_Data_Mass_Type == "ADM" and input_data.Solve_Bare_Mass == "yes" ):
        return puncture_data

    if ( input_data.Initial_Data_Method == "Olliptic-NPuncture" ):

        return bare_mass_solver.solve_bare_masses(
            input_language, puncture_data, setup_data,
            os.path.join( output_directory, "Olliptic" ) )

    if ( input_data.Initial_Data_Method in ( "Lousto-Analytical", "Cao-Analytical" ) ):

        return bare_mass_solver_analytical.solve_bare_masses_analytical(
            input_language, puncture_data )

    ## 其它方法没有对应的解析 u，按裸质量使用 | no analytic u for other methods; use the masses as bare masses
    if ( input_language == "Chinese" ):
        print( " 注意：初值方法 ", input_data.Initial_Data_Method, " 不支持反解裸质量，质量参数直接当作裸质量使用 " )
    elif ( input_language == "English" ):
        print( " Note: the initial-data method", input_data.Initial_Data_Method, "does not support the bare-mass inversion; the masses are used as bare masses " )

    return puncture_data

##################################################################



##################################################################

##  这个函数生成 TwoPuncture 的输入文件并运行 TwoPunctureABE 程序 | This function generates the TwoPuncture input file and runs the TwoPunctureABE program
##  （仅当初值方法选为 Ansorg-TwoPuncture 时执行，其它方法直接返回 | Only carried out
##  when the initial-data method is Ansorg-TwoPuncture; other methods return directly）

def run_Ansorg_TwoPuncture( input_language, puncture_data_new, File_directory, output_directory ):

    if ( input_data.Initial_Data_Method != "Ansorg-TwoPuncture" ):
        return

    ## 屏幕输出生成 TwoPuncture 输入文件 | Print to the screen that the TwoPuncture input file is being generated
    print_information.print_generate_TwoPunture_input( input_language )

    import generate_TwoPuncture_input

    ## 生成 TwoPuncture 的输入文件 | Generate the input file of TwoPuncture
    ## 根据双星模型设定 TwoPuncture 需要的数据已放入 puncture_initialize 中 | The data needed by TwoPuncture has been moved into puncture_initialize
    generate_TwoPuncture_input.generate_AMSSNCKU_TwoPuncture_input( input_language, puncture_data_new )
    print_information.print_finish_TwoPunture_input( input_language )   ## 屏幕输出 TwoPuncture 的输入文件已完成 | Print to the screen that the TwoPuncture input file has been completed

    ## 生成的 AMSS-NCKU 输入文件名 | The generated AMSS-NCKU input file name
    AMSS_NCKU_TwoPuncture_inputfile      = 'AMSS-NCKU-TwoPuncture.input'
    AMSS_NCKU_TwoPuncture_inputfile_path = os.path.join( File_directory, AMSS_NCKU_TwoPuncture_inputfile )

    ## 复制并重命名文件 | Copy and rename the file
    shutil.copy2( AMSS_NCKU_TwoPuncture_inputfile_path, os.path.join(output_directory, 'TwoPunctureinput.par') )

    ## 运行 TwoPuncture 来生成初值文件 | Run TwoPuncture to generate the initial-data file

    ## 先切换到目标文件夹 | Switch to the target folder first
    os.chdir(output_directory)

    ## 运行 TwoPuncture 程序 | Run the TwoPuncture program
    makefile_and_run.run_TwoPunctureABE( input_language )

    ## 改变当前工作目录到上两级目录 | Change the current working directory up two levels
    os.chdir('..')
    os.chdir('..')

    return

##################################################################



##################################################################

##  这个函数完成 Olliptic-NPuncture 初值的生成与两遍式调度 | This function carries out the generation and the two-pass
##  orchestration of the Olliptic-NPuncture initial data（仅当初值方法选为 Olliptic-NPuncture 时执行 | Only carried out when the
##  initial-data method is Olliptic-NPuncture）：
##  生成 Olliptic 的输入文件 Ollipticinput.par；第一遍 ABE 读不到解文件 Lev*.mgid_m 时导出全部网格坐标文件
##  Lev*.mgid（含球壳 LevSH-*.mgid）后主动中断退出；然后运行 Olliptic 求解并生成 Lev*.mgid_m；
##  之后的正式 ABE 运行（Program 中的 run_ABE）读入 Lev*.mgid_m 并开始演化。
##  generate the Olliptic input file Ollipticinput.par; the first ABE pass dumps all grid coordinate files
##  Lev*.mgid (including the shell files LevSH-*.mgid) and aborts intentionally when the solution files
##  Lev*.mgid_m are missing; then Olliptic is run to solve the constraints and produce Lev*.mgid_m;
##  the subsequent production ABE run (run_ABE in Program) reads in Lev*.mgid_m and starts the evolution.

def run_Olliptic_initial_data( input_language, puncture_data_new, setup_data, File_directory, output_directory, binary_results_directory ):

    if ( input_data.Initial_Data_Method != "Olliptic-NPuncture" ):
        return

    ## 屏幕输出生成 Olliptic 输入文件 | Print to the screen that the Olliptic input file is being generated
    print_information.print_generate_Olliptic_input( input_language )

    import generate_Olliptic_Input

    ## 生成 Olliptic 的输入文件（黑洞参数取自 puncture 数据，差分阶数与主程序一致，加密层数与主程序网格层数一致）| Generate the input file of Olliptic (the black-hole parameters come from the puncture data; the difference order follows the main program and the refinement levels equal the ABE grid levels)
    generate_Olliptic_Input.generate_AMSSNCKU_Olliptic_input( input_language, puncture_data_new, setup_data )
    print_information.print_finish_Olliptic_input( input_language )   ## 屏幕输出 Olliptic 的输入文件已完成 | Print to the screen that the Olliptic input file has been completed

    ## 生成的 Olliptic 输入文件名 | The generated Olliptic input file name
    AMSS_NCKU_Olliptic_inputfile      = 'AMSS-NCKU-Olliptic.input'
    AMSS_NCKU_Olliptic_inputfile_path = os.path.join( File_directory, AMSS_NCKU_Olliptic_inputfile )

    ## 复制并重命名文件 | Copy and rename the file
    shutil.copy2( AMSS_NCKU_Olliptic_inputfile_path, os.path.join(output_directory, 'Ollipticinput.par') )

    ## 两遍式初值流程 | The two-pass initial-data workflow
    ## 若输出目录中已有 Lev*.mgid_m（例如重新运行），则跳过 | Skipped when Lev*.mgid_m already exist in the output directory (e.g. when rerunning)

    Olliptic_mgid_m_files = glob.glob( os.path.join(output_directory, "Lev*.mgid_m") )

    if ( len(Olliptic_mgid_m_files) == 0 ):

        ## 先切换到目标文件夹 | Switch to the target folder first
        os.chdir( output_directory )

        ## 第一遍 ABE：导出网格坐标文件后主动中断（非零返回码属预期）| First ABE pass: dumps the grid coordinate files and aborts intentionally (a non-zero return code is expected)
        makefile_and_run.run_ABE( input_language, grid_pass = True )

        ## 改变当前工作目录到上两级目录 | Change the current working directory up two levels
        os.chdir('..')
        os.chdir('..')

        ## 检查网格坐标文件是否已生成 | Check that the grid coordinate files have been produced
        Olliptic_mgid_files = glob.glob( os.path.join(output_directory, "Lev*.mgid") )
        if ( len(Olliptic_mgid_files) == 0 ):
            print( " 第一遍 ABE 运行未能导出网格坐标文件 Lev*.mgid，请检查 ABE_gridpass.log / ABEGPU_gridpass.log " )
            print( " The first ABE pass failed to dump the grid coordinate files Lev*.mgid; please check ABE_gridpass.log / ABEGPU_gridpass.log " )
            exit( 1 )

        ## 删除第一遍运行创建的输出目录（其中只有各监视文件的空表头）| Remove the output directory created by the
        ## first pass (it contains only empty monitor headers)
        ## 否则第二遍运行会因 ABE 的 checkpoint 命名机制把数据写进 1_bssn_*.dat 等前缀文件 | otherwise the second
        ## pass would write its data into 1_bssn_*.dat-prefixed files due to the checkpoint-aware
        ## naming mechanism of ABE
        if os.path.exists( binary_results_directory ):
            shutil.rmtree( binary_results_directory )

        ## 先切换到目标文件夹 | Switch to the target folder first
        os.chdir( output_directory )

        ## 运行 Olliptic：求解初值并生成 Lev*.mgid_m | Run Olliptic: solve the initial data and produce Lev*.mgid_m
        makefile_and_run.run_Olliptic( input_language )

        ## 改变当前工作目录到上两级目录 | Change the current working directory up two levels
        os.chdir('..')
        os.chdir('..')

        ## 检查 Olliptic 的输出文件 | Check the Olliptic output files
        Olliptic_mgid_m_files = glob.glob( os.path.join(output_directory, "Lev*.mgid_m") )
        if ( len(Olliptic_mgid_m_files) == 0 ):
            print( " Olliptic 运行未能生成 Lev*.mgid_m，请检查 Olliptic_out.log " )
            print( " Olliptic failed to produce Lev*.mgid_m; please check Olliptic_out.log " )
            exit( 1 )

    return

##################################################################

