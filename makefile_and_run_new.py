
##################################################################
##
## 这个文件设定了 AMSS-NCKU 编译和运行的相关命令 | This file sets the commands for compiling and running AMSS-NCKU
## 小曲 | XiaoQu
## 2025/01/24
## 2026/06/01 参考浙江大学CPU优化版设定 | 2026/06/01 Set up with reference to the Zhejiang University CPU-optimized version
##
##################################################################


import os
import shutil
import subprocess

import AMSS_NCKU_Input as input_data

##################################################################

## 这个函数决定用 cmake 还是 makefile 编译 | Decide whether to build with cmake or make

def resolve_build_system( input_language ):

    choice = str( getattr(input_data, "Build_System", "auto") ).strip().lower()

    if choice not in ("auto", "cmake", "makefile"):
        raise RuntimeError( f"Unknown Build_System='{choice}'. Supported values: auto, cmake, makefile." )

    if choice == "makefile":
        return "makefile"

    if shutil.which("cmake") is None:
        if choice == "cmake":
            raise RuntimeError( "Build_System is set to 'cmake' but no cmake executable was found on PATH." )
        return "makefile"

    return "cmake"

##################################################################

## 收集 cmake 配置选项 | Collect the cmake -D options

def cmake_config_options():

    opts = []

    # 与 makefile 路径共享 COMPILER（auto/gnu/intel）逻辑，具体编译器由 cmake 端检索
    compiler = os.environ.get("COMPILER", "auto").strip().lower()
    if compiler not in ("", "auto"):
        toolchain = compiler
    else:
        try:
            toolchain = detect_compiler()
        except RuntimeError:
            toolchain = None
    if toolchain in ("gnu", "intel"):
        opts.append(f"-DAMSS_TOOLCHAIN={toolchain}")

    if getattr(input_data, "Enable_Timing", "no") == "yes":
        opts.append("-DAMSS_TIMING=ON")

    arch = os.environ.get("CUDA_COMPUTE_CAPABILITY", "").strip()
    if arch:
        opts.append(f"-DAMSS_CUDA_ARCH={arch}")

    dev_opt = os.environ.get("AMSS_CUDA_DEV_OPT", "").strip()
    if dev_opt and input_data.GPU_Calculation == "yes" and getattr(input_data, "GPU_Code_Choice", "flash") == "pro":
        opts.append(f"-DCMAKE_CUDA_FLAGS={dev_opt}")

    return " ".join(opts)

##################################################################

## 与 makefile/cmake 端一致的 nvcc 检索 | nvcc detection matching the makefile/cmake side
## 顺序：CUDA_HOME/CUDA_PATH -> /usr/local/cuda -> /usr/local/cuda-*（新到旧）-> PATH

def detect_nvcc_path():

    candidates = []
    for env_name in ("CUDA_HOME", "CUDA_PATH"):
        prefix = os.environ.get(env_name, "").strip()
        if prefix:
            candidates.append(os.path.join(prefix, "bin", "nvcc"))
    candidates.append("/usr/local/cuda/bin/nvcc")

    def version_key(name):
        parts = name.split("-", 1)[-1].split(".")
        return tuple(int(p) if p.isdigit() else -1 for p in parts)

    try:
        versioned = [n for n in os.listdir("/usr/local")
                     if n.startswith("cuda-") and os.path.exists(os.path.join("/usr/local", n, "bin", "nvcc"))]
        versioned.sort(key=version_key, reverse=True)
        candidates.extend(os.path.join("/usr/local", n, "bin", "nvcc") for n in versioned)
    except OSError:
        pass

    from_path = shutil.which("nvcc")
    if from_path:
        candidates.append(from_path)

    for path in candidates:
        if os.path.exists(path):
            return path
    return None

##################################################################

## 流式执行一条编译命令并打印输出 | Run one build command and stream its output

def run_build_command( command ):

    process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    for line in process.stdout:
        print(line, end='')

    return_code = process.wait()
    if return_code != 0:
        raise subprocess.CalledProcessError(return_code, command)

    return

##################################################################

## 用 cmake 编译一个目标（ABE / ABEGPU / TwoPunctureABE / PNOrbit）
## Build one target with cmake

def build_with_cmake( target, input_language ):

    # 把共享 cmake 配置拷进编译目录 | copy the shared cmake config into the compile dir
    cmake_share = os.path.join( os.path.dirname(os.path.abspath(__file__)), "AMSS_NCKU_source", "cmake" )
    local_cmake = os.path.join( os.getcwd(), "cmake" )
    if os.path.isdir(cmake_share) and not os.path.isdir(local_cmake):
        shutil.copytree(cmake_share, local_cmake)

    build_dir = os.path.join( os.getcwd(), "build" )

    # 只在首次构建时配置 | configure only on the first build
    if not os.path.exists( os.path.join(build_dir, "CMakeCache.txt") ):
        configure_command = f"cmake -S . -B build {cmake_config_options()}".strip()
        print( configure_command )
        print(                    )
        run_build_command( configure_command )

    build_command = f"cmake --build build --target {target} -j8"
    print( build_command )
    print(          )
    run_build_command( build_command )

    ## 把可执行文件拷到编译目录根，供主程序流程使用 | Copy the executable to the compile-directory root
    exe_in_build = os.path.join(build_dir, target)
    if os.path.exists(exe_in_build):
        shutil.copy2( exe_in_build, os.path.join(os.getcwd(), target) )

    return

##################################################################




##################################################################

## 这个函数编译 AMSS-NCKU 主程序 ABE | This function compiles the AMSS-NCKU main program ABE

def makefile_ABE( input_language ):

    if ( input_language == "Chinese" ):
        print(                                      )
        print( " 正在编译 AMSS-NCKU 程序 ABE/ABEGPU " ) 
        print(                                      )
    elif ( input_language == "English" ):  
        print(                                                        )
        print( " Compiling the AMSS-NCKU executable file ABE/ABEGPU " ) 
        print(                                                        )

    ## 选择编译方式：cmake 或 makefile | Choose the build system: cmake or makefile
    build_system = resolve_build_system( input_language )
    if ( input_language == "Chinese" ):
        print( f" 编译方式: {build_system} (Build_System)" )
        print(                       )
    elif ( input_language == "English" ):
        print( f" Build system: {build_system} (Build_System)" )
        print(                                                          )

    if ( build_system == "cmake" ):
        target = "ABEGPU" if (input_data.GPU_Calculation == "yes") else "ABE"
        build_with_cmake( target, input_language )
        if ( input_language == "Chinese" ):
            print(                               )
            print( " AMSS-NCKU 程序 ABE 编译完成" ) 
            print(                               )
        elif ( input_language == "English" ):
            print(                                                                  )
            print( " Compilation of the AMSS-NCKU executable file ABE is finished " ) 
            print(                                                                  )
        return

    ## 根据环境变量 COMPILER 选择 gnu 或 intel 的编译配置 | Select the gnu or intel build configuration according to the COMPILER environment variable
    prepare_makefile_inc( input_language )

    ## Build command
    ## Timing flag: pass EXTRA_CXXFLAGS to make so it gets appended to CXXAPPFLAGS
    timing_flag = "-DBSSN_TIMING_ENABLED" if getattr(input_data, "Enable_Timing", "no") == "yes" else ""
    ## pro 分支不再默认强制 CUDA_DEV_OPT=-g（会禁用全部 CUDA 内核优化）； | The pro branch no longer forces CUDA_DEV_OPT=-g by default (which would disable all CUDA kernel optimizations);
    ## 小内存机器可设环境变量 AMSS_CUDA_DEV_OPT=-g 恢复。 | On small-memory machines, set the environment variable AMSS_CUDA_DEV_OPT=-g to restore it.
    cuda_dev_opt = ""
    if (input_data.GPU_Calculation == "yes" and getattr(input_data, "GPU_Code_Choice", "flash") == "pro"):
        override = os.environ.get("AMSS_CUDA_DEV_OPT", "").strip()
        cuda_dev_opt = f"CUDA_DEV_OPT={override} " if override else ""
    if (input_data.GPU_Calculation == "no"):
        makefile_command  = f"make -j8 ABE EXTRA_CXXFLAGS='{timing_flag}' EXTRA_F90FLAGS='{timing_flag}'"
    elif (input_data.GPU_Calculation == "yes"):
        makefile_command  = f"make -j8 ABEGPU {cuda_dev_opt}EXTRA_CXXFLAGS='{timing_flag}' EXTRA_F90FLAGS='{timing_flag}'"
    else:
        if ( input_language == "Chinese" ):
            print( " CPU/GPU 计算设置出错 " )
            print(                         )
        elif ( input_language == "English" ):
            print( " CPU/GPU numerical calculation setting is wrong " )
            print(                                                    )
 
    ## Execute the command with subprocess.Popen and stream output
    makefile_process = subprocess.Popen(makefile_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    ## Read and print output lines as they arrive
    for line in makefile_process.stdout:
        print(line, end='')  # 实时打印输出 | Print output in real time

    ## Wait for the process to finish
    makefile_return_code = makefile_process.wait()
    if makefile_return_code != 0:
        raise subprocess.CalledProcessError(makefile_return_code, makefile_command)
        
    if ( input_language == "Chinese" ):
        print(                               )
        print( " AMSS-NCKU 程序 ABE 编译完成" ) 
        print(                               )
    elif ( input_language == "English" ):
        print(                                                                  )
        print( " Compilation of the AMSS-NCKU executable file ABE is finished " ) 
        print(                                                                  )
    
    return
        
##################################################################



##################################################################

## 这个函数编译 AMSS-NCKU 的 TwoPuncture 程序 TwoPunctureABE | This function compiles the AMSS-NCKU TwoPuncture program TwoPunctureABE
## GPU 开时编译独立的 TwoPuncture_GPU 子工程（含 CUDA 内核，产物在
## TwoPuncture_GPU/exe/ 下，仿照 Olliptic 的构建方式）；GPU 关时走主树目标
## With the GPU on the standalone TwoPuncture_GPU subproject is built (CUDA
## kernels, product in TwoPuncture_GPU/exe/, following the Olliptic pattern);
## with the GPU off the main-tree target is used

def makefile_TwoPunctureABE( input_language ):

    if ( input_language == "Chinese" ):
        print(                                          )
        print( " 正在编译 AMSS-NCKU 程序 TwoPunctureABE " )
        print(                                          )
    elif ( input_language == "English" ):
        print(                                                            )
        print( " Compiling the AMSS-NCKU executable file TwoPunctureABE " )
        print(                                                          )

    ## GPU 路径：独立构建 TwoPuncture_GPU | GPU path: standalone TwoPuncture_GPU build
    if ( input_data.GPU_Calculation == "yes" ):

        TwoPuncture_dir = "TwoPuncture_GPU"
        TwoPuncture_build_dir = os.path.join( TwoPuncture_dir, "build" )
        TwoPuncture_exe = os.path.join( os.getcwd(), TwoPuncture_dir, "exe", "TwoPunctureABE" )

        if not os.path.exists( TwoPuncture_dir ):
            raise FileNotFoundError( "TwoPuncture_GPU source directory not found: " + os.path.join(os.getcwd(), TwoPuncture_dir) )

        if resolve_build_system( input_language ) == "cmake":
            ## 缓存选项不匹配（CUDA 开关变化）时重新配置 | reconfigure on a stale cache
            cache_file = os.path.join( TwoPuncture_build_dir, "CMakeCache.txt" )
            cache_stale = False
            if os.path.exists( cache_file ):
                try:
                    with open( cache_file, "r" ) as f:
                        cache_text = f.read()
                    cache_stale = ( "TWOPUNCTURES_CUDA:BOOL=ON" not in cache_text )
                except OSError:
                    cache_stale = True
            if cache_stale:
                shutil.rmtree( TwoPuncture_build_dir, ignore_errors=True )

            if not os.path.exists( cache_file ) or cache_stale:
                configure_command = f"cmake -S {TwoPuncture_dir} -B {TwoPuncture_build_dir} -DCMAKE_BUILD_TYPE=Release -DTWOPUNCTURES_CUDA=ON"
                configure_process = subprocess.Popen(configure_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                for line in configure_process.stdout:
                    print(line, end='')
                configure_return_code = configure_process.wait()
                if configure_return_code != 0:
                    raise subprocess.CalledProcessError(configure_return_code, configure_command)

            build_command = f"cmake --build {TwoPuncture_build_dir} -j 8"
        else:
            ## 无 cmake 时回退到 TwoPuncture_GPU 自带的 makefile | fall back to its makefile
            if detect_nvcc_path() is None:
                raise RuntimeError( "GPU_Calculation is 'yes' but nvcc was not found; "
                                    "cannot build TwoPuncture_GPU with CUDA. Install CUDA or set GPU_Calculation='no'." )
            shutil.rmtree( os.path.join( TwoPuncture_dir, "obj" ), ignore_errors=True )
            build_command = f"make -C {TwoPuncture_dir} CUDA=1"

        build_process = subprocess.Popen(build_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in build_process.stdout:
            print(line, end='')
        build_return_code = build_process.wait()
        if build_return_code != 0:
            raise subprocess.CalledProcessError(build_return_code, build_command)

        if not os.path.exists( TwoPuncture_exe ):
            raise FileNotFoundError( "TwoPunctureABE executable not found after compilation: " + TwoPuncture_exe )

        if ( input_language == "Chinese" ):
            print(                                         )
            print( " AMSS-NCKU 程序 TwoPunctureABE 编译完成" )
            print(                                         )
        elif ( input_language == "English" ):
            print(                                                                             )
            print( " Compilation of the AMSS-NCKU executable file TwoPunctureABE is finished " )
            print(                                                                             )
        return

    ## cmake 路径 | cmake path
    if resolve_build_system( input_language ) == "cmake":
        build_with_cmake( "TwoPunctureABE", input_language )
        if ( input_language == "Chinese" ):
            print(                                         )
            print( " AMSS-NCKU 程序 TwoPunctureABE 编译完成" )
            print(                                         )
        elif ( input_language == "English" ):
            print(                                                                             )
            print( " Compilation of the AMSS-NCKU executable file TwoPunctureABE is finished " )
            print(                                                                             )
        return

    ## 根据环境变量 COMPILER 选择 gnu 或 intel 的编译配置 | Select the gnu or intel build configuration according to the COMPILER environment variable
    prepare_makefile_inc( input_language )

    ## Build command
    makefile_command = "make" + " TwoPunctureABE"

    ## Execute the command with subprocess.Popen and stream output
    makefile_process = subprocess.Popen(makefile_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) 
    
    ## Read and print output lines as they arrive
    for line in makefile_process.stdout:
        print(line, end='')  # 实时打印输出 | Print output in real time
        
    ## Wait for the process to finish
    makefile_return_code = makefile_process.wait()
    if makefile_return_code != 0:
        raise subprocess.CalledProcessError(makefile_return_code, makefile_command)
        
    if ( input_language == "Chinese" ):
        print(                                         )
        print( " AMSS-NCKU 程序 TwoPunctureABE 编译完成" )
        print(                                         )
    elif ( input_language == "English" ):
        print(                                                                             )
        print( " Compilation of the AMSS-NCKU executable file TwoPunctureABE is finished " )
        print(                                                                             )

    return

##################################################################



##################################################################

## 这个函数编译 AMSS-NCKU 的 Olliptic 初值程序 | This function compiles the AMSS-NCKU Olliptic initial-data program
## Olliptic 是独立的 CMake 工程（不接入 ABE 的构建树），在编译目录下的 Olliptic/Olliptic_ID/ 内单独编译
## Olliptic is a standalone CMake project (not part of the ABE build tree); it is
## compiled separately inside Olliptic/Olliptic_ID/ under the compile directory

def makefile_Olliptic( input_language ):

    if ( input_language == "Chinese" ):
        print(                                     )
        print( " 正在编译 AMSS-NCKU 程序 Olliptic " )
        print(                                     )
    elif ( input_language == "English" ):
        print(                                                   )
        print( " Compiling the AMSS-NCKU executable file Olliptic " )
        print(                                                   )

    ## 编译目录（cwd = AMSS_NCKU_compile）下已由主流程拷入 Olliptic/Olliptic_ID/ 子目录
    ## The Olliptic/Olliptic_ID/ subdirectory has been copied into the compile directory
    ## (cwd = AMSS_NCKU_compile) by the main workflow
    ## 注意：命令一律用相对路径（项目路径可能含空格）| relative paths only (the
    ## project path may contain spaces)
    Olliptic_dir = os.path.join( "Olliptic", "Olliptic_ID" )
    Olliptic_build_dir = os.path.join( Olliptic_dir, "build" )

    if not os.path.exists( Olliptic_dir ):
        raise FileNotFoundError( "Olliptic source directory not found: " + os.path.join(os.getcwd(), Olliptic_dir) )

    build_system = resolve_build_system( input_language )
    olliptic_cuda = ( input_data.GPU_Calculation == "yes" )

    if build_system == "cmake":
        ## 配置到 Olliptic/Olliptic_ID/build，GPU 开时加 CUDA；缓存选项不匹配则重新配置
        ## configure into Olliptic/Olliptic_ID/build with CUDA when the GPU is on;
        ## a stale cache is removed and reconfigured
        cache_file = os.path.join( Olliptic_build_dir, "CMakeCache.txt" )
        cache_stale = False
        if os.path.exists( cache_file ):
            try:
                with open( cache_file, "r" ) as f:
                    cache_text = f.read()
                want_cuda = "OLLIPTIC_CUDA:BOOL=ON" if olliptic_cuda else "OLLIPTIC_CUDA:BOOL=OFF"
                cache_stale = ( "OLLIPTIC_OMP:BOOL=ON" not in cache_text
                                or want_cuda not in cache_text )
            except OSError:
                cache_stale = True
        if cache_stale:
            shutil.rmtree( Olliptic_build_dir, ignore_errors=True )

        if not os.path.exists( cache_file ) or cache_stale:
            configure_command = f"cmake -S {Olliptic_dir} -B {Olliptic_build_dir} -DCMAKE_BUILD_TYPE=Release -DOLLIPTIC_OMP=ON"
            if olliptic_cuda:
                configure_command += " -DOLLIPTIC_CUDA=ON"
            configure_process = subprocess.Popen(configure_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in configure_process.stdout:
                print(line, end='')
            configure_return_code = configure_process.wait()
            if configure_return_code != 0:
                raise subprocess.CalledProcessError(configure_return_code, configure_command)

        build_command = f"cmake --build {Olliptic_build_dir} -j 8"
    else:
        ## 无 cmake 时回退到 Olliptic 自带的 makefile（自动探测 -fopenmp）| fall back to
        ## the Olliptic makefile (it probes for -fopenmp automatically)
        if ( olliptic_cuda and detect_nvcc_path() is None ):
            raise RuntimeError( "GPU_Calculation is 'yes' but nvcc was not found; "
                                "cannot build Olliptic with CUDA. Install CUDA or set GPU_Calculation='no'." )
        shutil.rmtree( os.path.join( Olliptic_dir, "obj" ), ignore_errors=True )
        if ( olliptic_cuda ):
            build_command = f"make -C {Olliptic_dir} CUDA=1 run"
        else:
            build_command = f"make -C {Olliptic_dir} CUDA=0 OMP=1 run"

    build_process = subprocess.Popen(build_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    for line in build_process.stdout:
        print(line, end='')  # 实时打印输出 | Print output in real time

    build_return_code = build_process.wait()
    if build_return_code != 0:
        raise subprocess.CalledProcessError(build_return_code, build_command)

    ## 检查产物是否生成（Linux 为 Olliptic，Windows 为 Olliptic.exe）
    ## Check that the executable was produced (Olliptic on Linux, Olliptic.exe on Windows)
    Olliptic_exe = os.path.join( os.getcwd(), Olliptic_dir, "exe", "Olliptic" )
    if not os.path.exists( Olliptic_exe ):
        Olliptic_exe = os.path.join( os.getcwd(), Olliptic_dir, "exe", "Olliptic.exe" )
    if not os.path.exists( Olliptic_exe ):
        raise FileNotFoundError( "Olliptic executable not found after compilation: " + Olliptic_exe )

    if ( input_language == "Chinese" ):
        print(                                   )
        print( " AMSS-NCKU 程序 Olliptic 编译完成" )
        print(                                   )
    elif ( input_language == "English" ):
        print(                                                                 )
        print( " Compilation of the AMSS-NCKU executable file Olliptic is finished " )
        print(                                                                 )

    return Olliptic_exe

##################################################################



##################################################################

## 这个函数编译 AMSS-NCKU 的后牛顿程序 PNOrbit | This function compiles the AMSS-NCKU post-Newtonian program PNOrbit

def makefile_PNOrbit( input_language ):

    if ( input_language == "Chinese" ):
        print(                                   )
        print( " 正在编译 AMSS-NCKU 程序 PNOrbit " ) 
        print(                                   )
    elif ( input_language == "English" ):
        print(                                                     )
        print( " Compiling the AMSS-NCKU executable file PNOrbit " )
        print(                                                      )

    ## cmake 路径 | cmake path
    if resolve_build_system( input_language ) == "cmake":
        build_with_cmake( "PNOrbit", input_language )
        if ( input_language == "Chinese" ):
            print(                                  )
            print( " AMSS-NCKU 程序 PNOrbit 编译完成" )
            print(                                  )
        elif ( input_language == "English" ):
            print(                                                               )
            print( " Compilation of the AMSS-NCKU executable file PNOrbit is finished " )
            print(                                                               )
        return

    ## 根据环境变量 COMPILER 选择 gnu 或 intel 的编译配置 | Select the gnu or intel build configuration according to the COMPILER environment variable
    prepare_makefile_inc( input_language )

    ## 编译命令 | Build command
    makefile_command = "make" + " PNOrbit"

    ## 使用subprocess.Popen来执行命令，并实时打印输出 | Use subprocess.Popen to execute the command and print the output in real time
    makefile_process = subprocess.Popen(makefile_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) 
    
    ## 循环读取输出并打印 | Loop to read the output and print it
    for line in makefile_process.stdout:
        print(line, end='')  # 实时打印输出 | Print output in real time 
        
    ## 等待进程结束 | Wait for the process to finish
    makefile_return_code = makefile_process.wait()
    if makefile_return_code != 0:
        raise subprocess.CalledProcessError(makefile_return_code, makefile_command)
        
    if ( input_language == "Chinese" ):
        print(                                  )
        print( " AMSS-NCKU 程序 PNOrbit 编译完成" ) 
        print(                                  )
    elif ( input_language == "English" ):   
        print(                                                                      ) 
        print( " Compilation of the AMSS-NCKU executable file PNOrbit is finished " )
        print(                                                                      )
    
    return
    
##################################################################



##################################################################

## Run the AMSS-NCKU main program ABE
## grid_pass = True 时为 Olliptic-NPuncture 初值的第一遍运行：ABE 导出网格坐标文件
## Lev*.mgid 后会以 MPI_Abort 故意退出（非零返回码属预期行为），日志写入
## ABE_gridpass.log / ABEGPU_gridpass.log | When grid_pass = True, this is the first
## pass for Olliptic-NPuncture initial data: ABE dumps its grid coordinate files
## Lev*.mgid and then intentionally exits via MPI_Abort (a non-zero return code is
## expected); the log goes to ABE_gridpass.log / ABEGPU_gridpass.log

def run_ABE( input_language, grid_pass=False ):

    if ( grid_pass and input_language == "Chinese" ):
        print(                                                                                         )
        print( " 正在运行 AMSS-NCKU 主程序（第一遍：导出 Olliptic 所需的网格坐标文件） " )
        print( " 该遍运行在导出 Lev*.mgid 后会主动中断退出，出现报错信息属于预期行为 "     )
        print(                                                                                         )
    elif ( grid_pass and input_language == "English" ):
        print(                                                                                  )
        print( " Running the AMSS-NCKU program (first pass: dumping the grid coordinate files for Olliptic) " )
        print( " This pass aborts intentionally after dumping Lev*.mgid; the error-like message is expected " )
        print(                                                                                  )
    elif ( input_language == "Chinese" ):
        print(                                        )
        print( " 正在运行 AMSS-NCKU 主程序 ABE/ABEGPU " )
        print(                                        )
    elif ( input_language == "English" ):
        print(                                                      )
        print( " Running the AMSS-NCKU executable file ABE/ABEGPU " )
        print(                                                      )

    ## 定义要运行的命令，要将其转换为字符串 | Define the command to run; it must be converted to a string
    
    if (input_data.GPU_Calculation == "no"):
        # Resolve mpirun at runtime instead of hardcoding the Intel MPI path,
        # so the same script works on plain OpenMPI installs and on Intel MPI.
        mpirun_path, mpi_flavor = resolve_mpi_launcher()

        pin_list = generate_pin_processor_list(
            # input_data.MPI_processes,
            1,
            input_data.OMP_processes * input_data.MPI_processes,
            input_data.cores_per_numa * input_data.MPI_processes
        )

        print(f" MPI launcher: {mpirun_path} (flavor: {mpi_flavor})")
        print(f" Processor binding list: {pin_list}")
        print()

        # OMP env vars are portable across MPI implementations.
        # OMP_DISPLAY_ENV and OMP_DISPLAY_AFFINITY are explicitly set to FALSE
        # (overriding any exported value) so that the OpenMP runtime does NOT
        # print the environment / thread affinity info at program startup.
        omp_env = (
            f"-x OMP_NUM_THREADS={input_data.OMP_processes} "
            f"-x OMP_PROC_BIND=close "
            f"-x OMP_PLACES=cores "
            f"-x OMP_WAIT_POLICY=ACTIVE "
            f"-x GOMP_SPINCOUNT=INFINITE "
            f"-x OMP_SCHEDULE=static "
            f"-x OMP_DISPLAY_ENV=FALSE "
            f"-x OMP_DISPLAY_AFFINITY=FALSE "
        )

        if mpi_flavor == "intel":
            # Intel MPI uses `-genv` and understands I_MPI_PIN_* knobs.
            intel_env = omp_env.replace("-x ", "-genv ")
            mpi_command = (
                f"{mpirun_path} "
                f"{intel_env}"
                f"-genv I_MPI_PIN_DOMAIN=omp "
                f"-genv I_MPI_PIN_PROCESSOR_LIST={pin_list} "
                f"-np {input_data.MPI_processes} ./ABE"
            )
        else:
            # OpenMPI / MPICH: use `-x` for env propagation and standard binding flags.
            mpi_command = (
                f"{mpirun_path} "
                f"{omp_env}"
                f"--bind-to core --map-by slot:pe={input_data.OMP_processes} "
                f"-np {input_data.MPI_processes} ./ABE"
            )
        if grid_pass:
            mpi_command_outfile = "ABE_gridpass.log"
        else:
            mpi_command_outfile = "ABE_out.log"
    elif (input_data.GPU_Calculation == "yes"):
        mpirun_path, mpi_flavor = resolve_mpi_launcher()

        omp_env = f"-x OMP_NUM_THREADS={input_data.OMP_processes} "
        if mpi_flavor == "intel":
            omp_env = omp_env.replace("-x ", "-genv ")

        mpi_command = (
            f"{mpirun_path} "
            f"{omp_env}"
            f"-np {input_data.MPI_processes} ./ABEGPU"
        )
        if grid_pass:
            mpi_command_outfile = "ABEGPU_gridpass.log"
        else:
            mpi_command_outfile = "ABEGPU_out.log"

        print(f" MPI launcher: {mpirun_path} (flavor: {mpi_flavor})")
        print()
 
    print(mpi_command)

    ## Execute the MPI command and stream output
    mpi_process = subprocess.Popen(mpi_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    ## Write ABE run output to file while printing to stdout
    with open(mpi_command_outfile, 'w') as file0:  
        ## Read and print output lines; also write each line to file
        for line in mpi_process.stdout:
            print(line, end='')  # 实时打印输出 | Print output in real time
            file0.write(line)    # write the line to file
            file0.flush()        # flush to ensure each line is written immediately (optional)            
    file0.close()

    ## Wait for the process to finish
    mpi_return_code = mpi_process.wait()
    
    if ( input_language == "Chinese" ):
        print(                                         )
        print( " AMSS-NCKU 主程序 ABE/ABEGPU 运行结束 " ) 
        print(                                         )
    elif ( input_language == "English" ): 
        print(                                           )
        print( " The ABE/ABEGPU simulation is finished " ) 
        print(                                           )
    
    return

##################################################################



##################################################################

## 这个函数运行 AMSS-NCKU 的 TwoPuncture 程序 TwoPunctureABE | This function runs the AMSS-NCKU TwoPuncture program TwoPunctureABE

def run_TwoPunctureABE( input_language ):

    if ( input_language == "Chinese" ):
        print(                                          )
        print( " 正在运行 AMSS-NCKU 程序 TwoPunctureABE " )
        print(                                          ) 
    elif ( input_language == "English" ): 
        print(                                                          ) 
        print( " Running the AMSS-NCKU executable file TwoPunctureABE " ) 
        print(                                                          )
    
    ## Define the command to run
    TwoPuncture_command         = "./TwoPunctureABE"
    TwoPuncture_command_outfile = "TwoPunctureABE_out.log"

    ## Set the number of OpenMP threads from OMP_processes in AMSS_NCKU_Input.py
    ## via the environment variable OMP_NUM_THREADS (no C code modification needed)
    TwoPuncture_env = os.environ.copy()
    TwoPuncture_env['OMP_NUM_THREADS'] = str(input_data.OMP_processes)

    ## Execute the command with subprocess.Popen and stream output
    TwoPuncture_process = subprocess.Popen(TwoPuncture_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=TwoPuncture_env)

    ## Write TwoPunctureABE run output to file while printing to stdout
    with open(TwoPuncture_command_outfile, 'w') as file0:  
        ## Read and print output lines; also write each line to file
        for line in TwoPuncture_process.stdout:
            print(line, end='')  # 实时打印输出 | Print output in real time
            file0.write(line)    # write the line to file
            file0.flush()        # flush to ensure each line is written immediately (optional)                 
    file0.close()

    ## Wait for the process to finish
    TwoPuncture_command_return_code = TwoPuncture_process.wait()

    if ( input_language == "Chinese" ):
        print(                                          )
        print( " AMSS-NCKU 程序 TwoPunctureABE 运行结束 " )
        print(                                          )
    elif ( input_language == "English" ):
        print(                                               )
        print( " The TwoPunctureABE simulation is finished " )
        print(                                               )

    return

##################################################################



##################################################################

## 这个函数运行 AMSS-NCKU 的 Olliptic 初值程序 | This function runs the AMSS-NCKU Olliptic initial-data program
## 需先切换到输出目录（cwd = AMSS_NCKU_output），读取输入文件 Ollipticinput.par，
## 把解 u 插值到第一遍 ABE 导出的网格坐标文件 Lev*.mgid 上，生成 Lev*.mgid_m
## Switch to the output directory first (cwd = AMSS_NCKU_output); it reads the input
## file Ollipticinput.par and interpolates the solution u onto the grid coordinate
## files Lev*.mgid dumped by the first ABE pass, producing Lev*.mgid_m

def run_Olliptic( input_language ):

    if ( input_language == "Chinese" ):
        print(                                     )
        print( " 正在运行 AMSS-NCKU 程序 Olliptic " )
        print(                                     )
    elif ( input_language == "English" ):
        print(                                                   )
        print( " Running the AMSS-NCKU executable file Olliptic " )
        print(                                                   )

    ## 模式与线程数取自 generate_Olliptic_Input.py
    ## mode and thread count come from generate_Olliptic_Input.py
    try:
        import generate_Olliptic_Input as _olliptic_cfg
        Olliptic_threads = _olliptic_cfg.get_olliptic_threads()
        Olliptic_mode    = _olliptic_cfg.Olliptic_Smooth_Mode
        if ( Olliptic_mode == "auto" ):
            if ( input_data.GPU_Calculation == "yes" ):
                Olliptic_mode = "cuda"
            else:
                Olliptic_mode = "wavefront"
    except Exception:
        Olliptic_threads = input_data.OMP_processes
        Olliptic_mode    = "serial"

    Olliptic_environment = os.environ.copy()
    Olliptic_environment["OMP_NUM_THREADS"] = str( Olliptic_threads )
    Olliptic_environment["OMP_SCHEDULE"]    = "static"
    ## 绑核（波前扫描 barrier 多，跨 CCD 迁移会明显变慢）
    ## bind threads to cores (the wavefront sweep is barrier-heavy)
    Olliptic_environment["OMP_PROC_BIND"]   = "close"
    Olliptic_environment["OMP_PLACES"]      = "cores"

    if ( input_language == "Chinese" ):
        print(                                                        )
        print( " Olliptic 并行模式： " + Olliptic_mode + "，线程数 " + str(Olliptic_threads) )
        print(                                                        )
    elif ( input_language == "English" ):
        print(                                                                  )
        print( " Olliptic parallel mode: " + Olliptic_mode + ", threads " + str(Olliptic_threads) )
        print(                                                                  )

    ## Define the command to run
    Olliptic_command         = "./Olliptic -i Ollipticinput.par"
    Olliptic_command_outfile = "Olliptic_out.log"

    ## Execute the command with subprocess.Popen and stream output
    Olliptic_process = subprocess.Popen(Olliptic_command, shell=True, env=Olliptic_environment,
                                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    ## Write Olliptic run output to file while printing to stdout
    with open( Olliptic_command_outfile, 'w') as file0:
        ## Read and print output lines; also write each line to file
        for line in Olliptic_process.stdout:
            print(line, end='')  # 实时打印输出 | Print output in real time
            file0.write(line)    # write the line to the file
            file0.flush()        # flush to ensure each line is written immediately
    file0.close()

    ## Wait for the process to finish
    Olliptic_command_return_code = Olliptic_process.wait()

    if ( Olliptic_command_return_code != 0 ):
        raise subprocess.CalledProcessError( Olliptic_command_return_code, Olliptic_command )

    if ( input_language == "Chinese" ):
        print(                                   )
        print( " AMSS-NCKU 程序 Olliptic 运行结束 " )
        print(                                   )
    elif ( input_language == "English" ):
        print(                                             )
        print( " The Olliptic initial-data run is finished " )
        print(                                             )

    return

##################################################################



##################################################################

## 这个函数运行 AMSS-NCKU 的后牛顿程序 PNOrbit | This function runs the AMSS-NCKU post-Newtonian program PNOrbit

def run_PNOrbit( input_language ):

    if ( input_language == "Chinese" ):
        print(                                   )
        print( " 正在运行 AMSS-NCKU 程序 PNOrbit " )
        print(                                   ) 
    elif ( input_language == "English" ): 
        print(                                                   ) 
        print( " Running the AMSS-NCKU executable file PNOrbit " ) 
        print(                                                   )
    
    ## Define the command to run
    PNOrbit_command         = "./PNOrbit"
    PNOrbit_command_outfile = "PNOrbit_out.log"

    ## Set the number of OpenMP threads from OMP_processes in AMSS_NCKU_Input.py
    ## via the environment variable OMP_NUM_THREADS (no C code modification needed)
    PNOrbit_env = os.environ.copy()
    PNOrbit_env['OMP_NUM_THREADS'] = str(input_data.OMP_processes)

    ## Execute the command with subprocess.Popen and stream output
    PNOrbit_process = subprocess.Popen(PNOrbit_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=PNOrbit_env)

    ## Write PNOrbit run output to file while printing to stdout
    with open(PNOrbit_command_outfile, 'w') as file0:  
        ## Read and print output lines; also write each line to file
        for line in PNOrbit_process.stdout:
            print(line, end='')  # 实时打印输出 | Print output in real time
            file0.write(line)    # write the line to file
            file0.flush()        # flush to ensure each line is written immediately (optional)                 
    file0.close()

    ## Wait for the process to finish
    PNOrbit_command_return_code = PNOrbit_process.wait()
    
    if ( input_language == "Chinese" ):
        print(                                   )
        print( " AMSS-NCKU 程序 PNOrbit 运行结束 " )
        print(                                   ) 
    elif ( input_language == "English" ):
        print(                                        )
        print( " The PNOrbit simulation is finished " ) 
        print(                                        )
    
    return

##################################################################
    


##################################################################

## 这个函数用于在运行时查找 mpirun 启动器 | This function is used to locate the mpirun launcher at runtime
## 返回 (mpirun 绝对路径, MPI 类型)，类型为 'intel'（Intel MPI）或 'generic'（OpenMPI/MPICH） | Returns (absolute mpirun path, MPI flavor), where the flavor is 'intel' (Intel MPI) or 'generic' (OpenMPI/MPICH)

def resolve_mpi_launcher():
    """Return (absolute_mpirun_path, flavor) where flavor is 'intel' or 'generic'.

    Resolution order:
      1. $MPI_LAUNCHER env var if set to a non-'auto' value.
      2. `mpirun` on PATH.
    Raises RuntimeError if no launcher can be found.
    """
    candidate = os.environ.get("MPI_LAUNCHER", "auto")
    if candidate and candidate != "auto":
        path = candidate
        if not os.path.isabs(path):
            resolved = shutil.which(path)
            if resolved:
                path = resolved
    else:
        path = shutil.which("mpirun")
    if not path or not os.path.exists(path):
        raise RuntimeError(
            "Could not locate an mpirun binary. Install OpenMPI/MPICH "
            "(e.g. `sudo apt-get install openmpi-bin`) or set MPI_LAUNCHER "
            "in config.env to the absolute path of your launcher."
        )
    flavor = "generic"
    try:
        version = subprocess.check_output(
            [path, "--version"], stderr=subprocess.STDOUT, text=True, timeout=10
        )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError):
        version = ""
    if "Intel" in version and "MPI" in version:
        flavor = "intel"
    return path, flavor
    
##################################################################



##################################################################

## 这个函数自动检测本机可用的编译器工具链 | This function auto-detects the compiler toolchain available on this machine
## 优先 Intel（mpiicpx/mpiifx），否则 GNU（mpicxx/mpifort） | Prefer Intel (mpiicpx/mpiifx), otherwise GNU (mpicxx/mpifort)

def detect_compiler():
    """Return 'intel' or 'gnu' by probing the wrappers available on PATH.

    Intel oneAPI + Intel MPI (mpiicpx / mpiifx) is preferred when fully
    present; otherwise GCC + OpenMPI/MPICH (mpicxx / mpifort) is used.
    Raises RuntimeError when neither toolchain can be found.
    """
    intel_ok = all( shutil.which(cmd) for cmd in ("mpiicpx", "mpiifx") )
    gnu_ok   = all( shutil.which(cmd) for cmd in ("mpicxx", "mpifort") )

    if intel_ok:
        return "intel"
    if gnu_ok:
        return "gnu"

    raise RuntimeError(
        "No usable compiler toolchain found. Install GCC + OpenMPI/MPICH "
        "(gfortran, openmpi-bin, libopenmpi-dev), activate Intel oneAPI + "
        "Intel MPI, or set COMPILER=gnu/intel explicitly."
    )


##################################################################



##################################################################

## 这个函数根据环境变量 COMPILER（gnu / intel / auto）选择编译器配置 | This function selects the compiler configuration according to the COMPILER environment variable (gnu / intel / auto)
## 并将 AMSS_NCKU_source 下对应的 makefile.inc.gnu 或 makefile.inc.intel 复制成 makefile.inc | and copies the corresponding makefile.inc.gnu or makefile.inc.intel under AMSS_NCKU_source to makefile.inc

def prepare_makefile_inc( input_language ):
    """Copy makefile.inc.<COMPILER> (gnu or intel) to makefile.inc.

    COMPILER may be 'gnu', 'intel' or 'auto' (default). With 'auto' the
    toolchain is detected from the commands available on PATH. The selected
    file is self-contained and supports both the CPU (ABE) and the GPU
    (ABEGPU) build.
    """
    compiler = os.environ.get("COMPILER", "auto").strip().lower()
    detected = False

    if compiler in ("", "auto"):
        compiler = detect_compiler()
        detected = True
    elif compiler not in ("gnu", "intel"):
        raise RuntimeError(
            f"Unknown COMPILER='{compiler}'. Supported values: auto, gnu, intel."
        )

    source_root = os.path.dirname(os.path.abspath(__file__))
    source_inc  = os.path.join( source_root, "AMSS_NCKU_source", "makefile.inc." + compiler )

    if not os.path.isfile(source_inc):
        raise RuntimeError(f"Toolchain configuration file not found: {source_inc}")

    shutil.copy2( source_inc, os.path.join(os.getcwd(), "makefile.inc") )

    if ( input_language == "Chinese" ):
        if detected:
            print( f" 自动检测到编译器: {compiler}  (makefile.inc.{compiler})" )
        else:
            print( f" 编译器配置: {compiler}  (makefile.inc.{compiler})" )
        print()
    elif ( input_language == "English" ):
        if detected:
            print( f" Auto-detected compiler: {compiler}  (makefile.inc.{compiler})" )
        else:
            print( f" Compiler configuration: {compiler}  (makefile.inc.{compiler})" )
        print()

    return compiler


##################################################################



##################################################################

## Generate processor binding list for Intel MPI
## 生成 Intel MPI 的处理器绑核列表

def generate_pin_processor_list(mpi_processes, omp_processes, cores_per_numa):
    """
    生成 Intel MPI 的 I_MPI_PIN_PROCESSOR_LIST 绑核字符串
    
    参数:
        mpi_processes: MPI 进程数
        omp_processes: 每个 MPI 进程的 OMP 线程数
        cores_per_numa: 单个 NUMA 节点的核数
    
    返回:
        绑核字符串：
        - 单 MPI 进程: "0,1,2,3,4,5,6,7"
        - 多 MPI 进程: "'(0,1,2,3,4,5,6,7),(8,9,10,11,12,13,14,15)'"
        
    示例:
        generate_pin_processor_list(1, 8, 8)  -> "0,1,2,3,4,5,6,7"
        generate_pin_processor_list(2, 8, 8)  -> "'(0,1,2,3,4,5,6,7),(8,9,10,11,12,13,14,15)'"
        generate_pin_processor_list(4, 4, 8)  -> "'(0,1,2,3),(8,9,10,11),(16,17,18,19),(24,25,26,27)'"
    """
    if mpi_processes == 1:
        # 单 MPI 进程：不加括号，直接返回核心列表 | Single MPI process: no parentheses, return the core list directly
        start_core = 0
        core_list = [str(start_core + i) for i in range(omp_processes)]
        return ','.join(core_list)
    else:
        # 多 MPI 进程：每组加括号，外面再加单引号 | Multiple MPI processes: each group is parenthesized and the whole list is wrapped in single quotes
        processor_groups = []
        
        for mpi_rank in range(mpi_processes):
            # 每个 MPI 进程放在不同的 NUMA 节点上 | Place each MPI process on a different NUMA node
            numa_id = mpi_rank
            start_core = numa_id * cores_per_numa
            
            # 为该 MPI 进程分配的核心列表 | Core list assigned to this MPI process
            core_list = [str(start_core + i) for i in range(omp_processes)]
            processor_groups.append(f"({','.join(core_list)})")
        
        return ','.join(processor_groups)

##################################################################


##################################################################

## 编译偏心版 PNOrbitEcc（PN_orbit_eccentric.C）
## Compile the eccentric PNOrbitEcc (PN_orbit_eccentric.C)

def makefile_PNOrbitEcc( input_language ):

    if ( input_language == "Chinese" ):
        print(                                    )
        print( " 正在编译 AMSS-NCKU 程序 PNOrbitEcc（偏心版） " )
        print(                                    )
    elif ( input_language == "English" ):
        print(                                                     )
        print( " Compiling the AMSS-NCKU executable file PNOrbitEcc (eccentric) " )
        print(                                                      )

    if resolve_build_system( input_language ) == "cmake":
        build_with_cmake( "PNOrbitEcc", input_language )
    else:
        prepare_makefile_inc( input_language )
        makefile_command = "make" + " PNOrbitEcc"
        makefile_process = subprocess.Popen(makefile_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in makefile_process.stdout:
            print(line, end='')
        makefile_return_code = makefile_process.wait()
        if makefile_return_code != 0:
            raise subprocess.CalledProcessError(makefile_return_code, makefile_command)

    if ( input_language == "Chinese" ):
        print(                                  )
        print( " AMSS-NCKU 程序 PNOrbitEcc 编译完成" )
        print(                                  )
    elif ( input_language == "English" ):
        print(                                                                    )
        print( " Compilation of the AMSS-NCKU executable file PNOrbitEcc is finished " )
        print(                                                                    )

    return

##################################################################

## 运行偏心版 PNOrbitEcc（读当前目录 PN_Orbit_ecc.par，终态写 PNorbitEcc_final.output）
## Run the eccentric PNOrbitEcc (reads PN_Orbit_ecc.par in the current directory;
## the final turning-point state is written to PNorbitEcc_final.output)

def run_PNOrbitEcc( input_language ):

    if ( input_language == "Chinese" ):
        print(                                       )
        print( " 正在运行 AMSS-NCKU 程序 PNOrbitEcc（偏心版） " )
        print(                                       )
    elif ( input_language == "English" ):
        print(                                                       )
        print( " Running the AMSS-NCKU executable file PNOrbitEcc (eccentric) " )
        print(                                                       )

    PNOrbitEcc_command         = "./PNOrbitEcc"
    PNOrbitEcc_command_outfile = "PNOrbitEcc_out.log"

    PNOrbitEcc_env = os.environ.copy()
    PNOrbitEcc_env['OMP_NUM_THREADS'] = str(input_data.OMP_processes)

    PNOrbitEcc_process = subprocess.Popen(PNOrbitEcc_command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=PNOrbitEcc_env)

    with open(PNOrbitEcc_command_outfile, 'w') as file0:
        for line in PNOrbitEcc_process.stdout:
            print(line, end='')
            file0.write(line)
            file0.flush()
    file0.close()

    PNOrbitEcc_return_code = PNOrbitEcc_process.wait()

    if ( input_language == "Chinese" ):
        print(                                       )
        print( " AMSS-NCKU 程序 PNOrbitEcc 运行结束 " )
        print(                                       )
    elif ( input_language == "English" ):
        print(                                            )
        print( " The eccentric PNOrbitEcc run is finished " )
        print(                                            )

    return

##################################################################
