# AMSS-NCKU 编译说明 | Build Guide

version 16b 支持 **makefile**（原方式）与 **cmake**（新增）两种编译，可执行文件
位置与运行流程一致。

## 1. 编译方式选择 | Build_System

```python
Build_System = "auto"      # 默认：有 cmake 用 cmake，否则 makefile
Build_System = "cmake"     # 强制 cmake
Build_System = "makefile"  # 原 makefile 方式
```

## 2. 公共源码目录 | Common sources

- `ABE_common/`——合并到编译目录根层的公共源码；
- `AHF_common/`——AHF 求解器公共源码，合并到编译目录的 `AHF/`；
- 合并由 Python 驱动自动完成；少数文件因三版内容不同而保留在各自变体树。

## 3. cmake 自动检索 | Auto-detection

编译器与 nvcc 自动检索，用户显式指定（`-DCMAKE_*_COMPILER` 或 `CXX/FC/CUDACXX`
环境变量）时跳过：

1. CPU 工具链 `AMSS_TOOLCHAIN=auto/gnu/intel`（auto 时 Intel 优先）；
2. nvcc：`CUDA_HOME/CUDA_PATH` → `/usr/local/cuda-*`（新到旧，需 ≥ 11.0）→
   `/usr/local/cuda` → `/opt/cuda*` → PATH。

GPU 架构默认 **sm_80，不自动探测**（新架构向下兼容；更大的 sm 编译内存占用大），
可用 `-DAMSS_CUDA_ARCH=86` 覆盖。

## 4. 常用选项 | Options

| 选项 | 默认 | 说明 |
|---|---|---|
| `-DAMSS_TOOLCHAIN=` | auto | auto / gnu / intel |
| `-DAMSS_CUDA_ARCH=` | 80 | GPU 计算能力。注意：用更大的 sm（如 120）编译内存占用较大；新架构 GPU 可直接运行 sm_80 产物 |
| `-DAMSS_TIMING=ON` | OFF | 等价 `Enable_Timing=yes` |
| `-DAMSS_CUDA_DEV_OPT=` | -O3 | nvcc 设备优化级别 |
| `-DAMSS_INTEL_XHOST=OFF` | OFF | Intel 分支是否使用 `-xHost` |
| `-DAMSS_AHF_STRICT_FP=OFF` | OFF | 仅 pro：AHF 核严格浮点 |

## 5. 手动编译 | Manual build

先备好 `macrodef.h` / `macrodef.fh`（运行 `AMSS_NCKU_Program.py` 生成，或从历史
运行目录复制），然后：

```bash
cd AMSS_NCKU_source/ABE_CPU          # 或 ABE_GPU_flash / ABE_GPU_pro
# 手动 make 的先合并公共源码：
rsync -a --exclude='write_file' --exclude='initial_data' ../ABE_common/ . \
  && rsync -a ../ABE_common/write_file/ . && rsync -a ../ABE_common/initial_data/ . \
  && rsync -a ../AHF_common/ AHF/
   # ABE_common 的子文件夹只是仓库内分类,合并时需平铺到编译目录根层
   # subfolders of ABE_common are repo-side grouping only; flatten them onto the root

cmake -S . -B build                  # makefile 方式则跳过此步
cmake --build build --target ABE -j8 # GPU 版目标名为 ABEGPU
```

## 6. 环境要求 | Requirements

- cmake ≥ 3.18；GNU 工具链（g++/gfortran + OpenMPI/MPICH）或 Intel oneAPI
  （icpx/ifx，source setvars.sh 后使用）
- GPU 树需 CUDA Toolkit ≥ 11.0；pro 分支另需 cusparse/cusolver
- HDF5 开发库（`libhdf5-dev`，串行版即可）：编译必需（`write_hdf5.C` 在编译/链接期即依赖，
  cmake 配置与 makefile 链接阶段都会检查；无论是否使用 hdf5-format 输出都需要）；
  Python 端读取 hdf5-format 输出画图另需 `pip install h5py`
- Intel 工具链暂只支持 makefile 路径
