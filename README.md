# AMSS-NCKU 

#### AMSS-NCKU 能做些什么

AMSS-NCKU是一个中国开发的数值相对论程序，用于对爱因斯坦方程进行数值求解，计算引力场随时间的变化。

AMSS-NCKU使用有限差分方法，通过自适应网格细化技术，来实现爱因斯坦方程的数值求解。

目前，AMSS-NCKU能够成功地处理双黑洞系统、多个黑洞系统，计算这些系统的时间演化，求解这些过程中释放的引力波。

关于AMSS-NCKU的更多介绍，也可以参考 https://nr-amss-ncku.cn/

#### What can AMSS-NCKU do

AMSS-NCKU is a numerical relativity program developed in China, which is used to numerically solve Einstein's equations and calculate the change of the gravitational field over time. 

AMSS-NCKU uses the finite difference method and the adaptive mesh refinement technique to achieve the numerical solution of Einstein's equations. 

Currently, AMSS-NCKU can successfully handle binary black hole systems and multiple black hole systems, calculate the time evolution of these systems, and solve the gravitational waves released during these processes.

For more information about AMSS‑NCKU, one can also refer to https://nr-amss-ncku.cn/


#### AMSS-NCKU 的发展历程

2008年，AMSS-NCKU程序开发成功，实现了BSSN方程的数值求解，用于双黑洞和多个黑洞系统。

2013年，AMSS-NCKU实现了Z4C方程的数值求解，提高了计算的精确度。

2015年，针对BSSN方程的求解，AMSS-NCKU实现了CPU和GPU混合计算，提升了计算效率。

2024年，我们为AMSS-NCKU开发了Python操作接口，方便用户使用和程序后续开发

2026年，我们升级和优化了AMSS-NCKU的内层C/C++代码，优化了CPU并行计算效率

2026年，我们完全重构了程序的GPU部分，对程序的大部分功能做了GPU移植，大幅提高了计算效率

#### The Development of AMSS-NCKU

In 2008, the AMSS-NCKU code was successfully developed, enabling the numerical simulation for binary black hole and multiple black hole systems via the BSSN equations.

In 2013, AMSS-NCKU achieved the numerical simulation for black hole systems via the Z4C equations, greatly improving the accuracy of the calculation.

In 2015, AMSS-NCKU implemented hybrid CPU and GPU computing for the BSSN equations, improving the computational efficiency.

In 2024, we developed a Python operation interface for AMSS-NCKU to facilitate the use of the program and its subsequent development.

In 2026, we upgraded and optimized the C/C++ code of AMSS‑NCKU to improve the efficiency of CPU parallel computing.

In 2026, we completely rebuilt the GPU part of AMSS-NCKU, porting most of the program's functionality to the GPU and greatly improving the computational efficiency.

#### AMSS-NCKU 的开发团队

曹周键（北京师范大学、中国科学院数学与系统科学研究院、中国科学院大学杭州高等科学研究院）

游辉樟（成功大学）

刘润球（中国科学院数学与系统科学研究院）

都志辉（清华大学）

乔琛凯（重庆理工大学）

季力伟（北京师范大学 罗彻斯特理工学院）

Pablo Galaviz（耶拿大学）

赵志超（中国农业大学）

余瑞彬（曾在读学生，成功大学）

林俊玉（曾在读学生，成功大学）

黄钰、刘天洋、洪奕迅、徐晨、胡笠桁（学生，浙江大学）

陈嘉懿（学生，齐鲁工业大学）

左毅（学生，中国科学院）

郑依（学生，重庆理工大学）

#### Authors of AMSS-NCKU

Cao, Zhoujian (Beijing Normal University; Academy of Mathematics and Systems Science, Chinese Academy of Sciences; Hangzhou Institute for Advanced Study, University of Chinese Academy of Sciences)

Yo, Hwei-Jang (National Cheng Kung University)

Liu, Runqiu (Academy of Mathematics and Systems Science, Chinese Academy of Sciences)

Du, Zhihui (Tsinghua University)

Qiao, Chenkai (Chongqing University of Technology)

Ji, Liwei (Beijing Normal University; Rochester Institute of Technology)

Galaviz, Pablo (Jena University)

Zhao, Zhichao (China Agricultural University)

Yu, Jui-Ping (Former student, National Cheng Kung University)

Lin, Chun-Yu (Former student, National Cheng Kung University)

Huang, Yu; Liu, Tianyang; Hong, Yixun; Xu, Chen; Hu, Liheng (students, Zhejiang University)

Chen, Jiayi (student, Qilu University of Technology)

Zuo, Yi (Student, Chinese Academy of Sciences)

Zheng, Yi (student, Chongqing University of Technology)


#### 运行 AMSS-NCKU 所需要的依赖包

这里以 Ubuntu22.04/Ubuntu24.04 系统为例进行介绍

新机器装好下面的内容后，可以先运行 setup_env.sh 做一次自检（脚本只做检查并打印缺失项的安装命令，不会自动安装）

    >> ./setup_env.sh

1.  安装编译器与构建工具（编译必需，CPU 与 GPU 计算都需要）

    >> sudo apt-get install gcc
    
    >> sudo apt-get install g++
    
    >> sudo apt-get install gfortran

    >> sudo apt-get install build-essential 
    
    >> sudo apt-get install libhwloc-dev libnuma-dev
    
    >> sudo apt-get install pkg-config

    >> sudo apt-get install openmpi-bin libopenmpi-dev   # MPI 编译命令（mpicxx、mpifort）与并行启动器（mpirun）

    >> sudo apt-get install libhdf5-dev libhdf5-openmpi-dev    # HDF5 开发库（编译必需：体数据输出模块 write_hdf5.C 在编译/链接期即依赖 HDF5，无论是否使用 hdf5-format 输出）

    可选：cmake 编译方式需要 cmake（版本 ≥ 3.18）；不安装时程序会自动退回 makefile 编译方式

    >> sudo apt-get install cmake

    可选：也可改用 Intel oneAPI 工具链（icx、icpx、ifx 与 Intel MPI）替代 GNU 工具链，详见 BUILD.md 与 makefile.inc.intel

2.  安装 CUDA 编译器（仅 GPU 计算分支需要，纯 CPU 计算可跳过）

    只有用到 ABE_GPU_flash、ABE_GPU_pro 分支或 Olliptic 的 CUDA 版本时才需要安装，要求 CUDA 版本 ≥ 12.0

    >> sudo apt-get install nvidia-cuda-toolkit
    
    >> sudo apt-get install -y cuda-nvcc-12 cuda-cudart-dev-12

3.  安装 Python3

    >> sudo apt-get install python3

    >> sudo apt-get install python3-pip

4.  安装所需要的 Python 库

    >> pip install numpy 或 >> sudo apt install -y python3-numpy

    >> pip install scipy 或 >> sudo apt install -y python3-numpy

    >> pip install matplotlib 或 >> sudo apt install -y python3-matplotlib

    >> pip install opencv-python 或 >> sudo apt install -y python3-opencv

    >> pip install sympy 或 >> sudo apt install -y python3-sympy

    可选：仅当使用 hdf5-format 输出格式、需要用 Python 读取 .h5 数据画图时需要

    >> pip install h5py 或 >> sudo apt install -y python3-h5py

    可选：使用 Jupyter notebook 启动方式时还需要安装

    >> pip install notebook 或 >> sudo apt install -y python3-notebook

#### Install the required packages and software that are prerequisite to AMSS-NCKU code

Here, we take the Ubuntu 22.04/24.04 systems as an example

On a new machine, after finishing the installation below, one can run setup_env.sh for a preflight check (the script only checks the environment and prints the install commands for whatever is missing; it never installs anything itself)

    >> ./setup_env.sh

1.  Install the compilers and build tools (required for compiling; needed by both CPU and GPU computing).

    >> sudo apt-get install gcc
    
    >> sudo apt-get install g++
    
    >> sudo apt-get install gfortran

    >> sudo apt-get install build-essential 
    
    >> sudo apt-get install libhwloc-dev libnuma-dev
    
    >> sudo apt-get install pkg-config

    >> sudo apt-get install openmpi-bin libopenmpi-dev   # the MPI wrapper commands (mpicxx, mpifort) and the parallel launcher (mpirun)

    >> sudo apt-get install libhdf5-dev libhdf5-openmpi-dev  # HDF5 dev library (required for compiling: the volume-data output module write_hdf5.C depends on HDF5 at compile/link time, whether or not the hdf5-format output is used)

    Optional: the cmake build mode needs cmake (version >= 3.18); without it the program automatically falls back to the makefile mode.

    >> sudo apt-get install cmake

    Optional: the Intel oneAPI toolchain (icx, icpx, ifx with Intel MPI) can be used instead of the GNU toolchain; see BUILD.md and makefile.inc.intel.

2.  Install the CUDA compiler (only needed for the GPU branches; pure CPU computing can skip this step).

    It is required only when the ABE_GPU_flash / ABE_GPU_pro branches or the CUDA version of Olliptic are used, and CUDA >= 11.0 is required.

    >> sudo apt-get install nvidia-cuda-toolkit
    
    >> sudo apt-get install -y cuda-nvcc-12 cuda-cudart-dev-12

3.  Install Python3

    >> sudo apt-get install python3

    >> sudo apt-get install python3-pip

4.  Install the required Python packages

    >> pip install numpy   or  >> sudo apt install -y python3-numpy

    >> pip install scipy   or  >> sudo apt install -y python3-scipy 

    >> pip install matplotlib   or  >> sudo apt install -y python3-matplotlib 

    >> pip install opencv-python   or  >> sudo apt install -y python3-opencv

    >> pip install sympy  or  >> sudo apt install -y python3-sympy

    Optional: only needed when the hdf5-format output is used and the .h5 data are to be read/plotted on the Python side

    >> pip install h5py  or  >> sudo apt install -y python3-h5py

    Optional: for the Jupyter notebook launch mode one also needs

    >> pip install notebook  or  >> sudo apt install -y python3-notebook

#### 如何使用 AMSS-NCKU

0.  修改编译相关的设置  

    修改 AMSS_NCKU_source 目录下的 makefile.inc 文件，根据所用计算机来进行设置  

    Ubuntu22.04/Ubuntu24.04系统已经设置完成，不用修改

1.  进入AMSS-NCKU代码文件夹，修改输入 

    输入设置在AMSS_NCKU_Input.py文件中，修改该文件中的参数，并保存

2.  启动AMSS-NCKU  

    A| python启动（含有交互式操作） python AMSS_NCKU_Program.py 或 python3 AMSS_NCKU_Program.py
    
    B| python启动（无交互式操作） python AMSS_NCKU_Program_batch.py 或 python3 AMSS_NCKU_Program_batch.py
    
    C| Jupyter notebook 启动（含有交互式操作） jupyter notebook 

#### How to use AMSS-NCKU

0.  Setting the parameters for compilation

    Modify the makefile.inc file in the AMSS_NCKU_source directory and change the settings according to your computer.

    The settings for the Ubuntu 22.04/24.04 systems do not need to be modified.

1.  Enter the AMSS-NCKU Python code folder and modify the input.

    The input settings for AMSS-NCKU simulation are stored in the python script file AMSS_NCKU_Input.py. Modify the parameters in this script file and save it.

2.  Initialize and start the AMSS-NCKU simulation

    Run the AMSS-NCKU program in one of the following ways.

    A| Launch with Python (interactive): python AMSS_NCKU_Program.py or python3 AMSS_NCKU_Program.py

    B| Launch with Python (non-interactive batch mode): python AMSS_NCKU_Program_batch.py or python3 AMSS_NCKU_Program_batch.py

    C| Launch with Jupyter notebook (interactive): jupyter notebook


#### 更新记录

2025年9月  首次上传

2025年12月 更新：增加引力波振幅自动绘图

2026年1月  更新：修复一些bug

2026年2月 更新：增加中英文语言支持

2026年4月 更新：增加Jupyter notebook支持

2026年9月 更新：AMSS-NCKU 的C程序内核启用浙江大学的CPU优化版本，使用MPI+OpenMP混合并行计算，相较原来的纯MPI并行计算最高可获得4倍加速比，并提供Jupyter notebook支持

2026年9月 更新：更新并Debug了Automatically-BBH的分支，使得双星的准圆轨道的后牛顿计算更加准确（用户不再需要手动输入初始动量，即可获得相对准确的双黑洞模拟）

2026年10月 更新：更新了程序的CPU计算功能（包含GPU-flash和GPU-pro两个分支）

2026年12月 更新：增加了对多黑洞初值Olliptic的支持，增加了VTK和HDF5输出格式

#### Update records

September 2025   First commit

December 2025    Update: Achieved the automatic plotting of gravitational wave amplitudes.

January 2026     Update: Fixed some bugs.

February 2026    Update: Added English and Chinese language support.

April 2026       Update: Added Jupyter notebook support.

September 2026   Update: The C/C++ code of AMSS‑NCKU has been upgraded to a CPU‑optimized version developed by students from Zhejiang University. The new C/C++ code employs hybrid MPI+OpenMP parallel computing, which yields a maximum speedup of 4 times over the original pure MPI parallel code. We also offer the Jupyter notebook support for the upgraded code.

September 2026   Update: Upgraded the Automatically-BBH branch, improving the accuracy of post-Newtonian calculations for quasi-circular orbits of binary black holes (It is no longer needed to manually input initial momentum to obtain accurate binary black hole simulations).

October 2026     Update: Reformulated the CPU computing functionality of the program (including the two branches: GPU-flash and GPU-pro).

December 2026    Update: Integrated the multi-black hole initial data from Olliptic code, added VTK and HDF5 output formats.


#### 重要提示

由于测试有限，程序难免会有小bug存在

进行一个实际的演化运行的时间比较久，为了避免中运行中途出现bug（例如运行结束后的绘图），可先将输入文件中的最终演化时间调为5，进行测试。

如果能成功运行并无报错，再调整输入文件到实际的最终演化时间（大约1000多），这样可以减少不必要的计算资源浪费。

请根据自身计算机设置计算资源（输入文件中设定MPI进程数目）

#### Tips

Due to limited testing, it's inevitable that there will be some unknown bugs in the code.

The computing time required for an actual evolution of a binary black hole system is relatively long. To avoid bugs during the simulation (such as automatic plotting after the simulation), you can first set the final evolutionary time in the input script file AMSS_NCKU_Input.py to 5M for testing.

If it can successfully carry out a simulation without errors, then adjust the final evolutionary time (about 1000M) in the input script file AMSS_NCKU_Input.py to start an actual simulation. This can reduce unnecessary waste of computing resources.

Please set the computing resources according to your own computer (set the number of MPI processes in the input script file).

#### 声明

本代码中包含了 AMSS-NCKU 的 C++ / Fortran 代码。小部分函数中借鉴了 BAM 中的代码

同时，表观视界的计算中借鉴了 Cactus 中 AHFDirect thorn 的部分代码

多体初值的求解中借鉴了 Olliptic 的代码

#### Declaration

This code includes the C++ / Fortran codes from the original AMSS-NCKU code. A small number of functions from BAM are used.

Meanwhile, in the calculation of the apparent horizon, codes from the AHFDirect thorn in Cactus are used.

When obtaining the N-puncture's initial data, part of the Olliptic code is used. 

