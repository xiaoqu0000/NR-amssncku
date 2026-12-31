# =============================================================================
# Olliptic - makefile
#
# 用法 | Usage:
#   make                 编译（优化）| build with optimization
#   make debug           调试版本（-O0 -g）| debug build
#   make clean           删除目标文件 | remove object files
#   make delete          删除目标文件与可执行文件 | remove objects and the executable
#   make help            帮助 | help
#
# 编译器选择（优先级从高到低）| Compiler selection (highest priority first):
#   make CXX=clang++     命令行指定 | given on the command line
#   export CXX=icpx      环境变量 | environment variable
#   未指定时自动搜寻 g++ / clang++ / icpx / icpc / c++
#   automatic search over g++ / clang++ / icpx / icpc / c++ when none is given
#
# 其它选项 | Other options:
#   make NATIVE=1        使用 -march=native（产物仅限本机使用）
#                        build with -march=native (the binary then only runs on this machine)
#   make OPT="-O2"       自定义优化级别 | custom optimization level
#
# 产物 | Output: exe/Olliptic（Windows 上为 exe/Olliptic.exe）
# =============================================================================

# -----------------------------------------------------------------------------
# 源文件（全部位于本目录）| source files (all in this directory)
# -----------------------------------------------------------------------------

SRCS = main.cc \
       interface.cc \
       domain.cc \
       function.cc \
       interpolation.cc \
       scalarfields.cc \
       multigrid.cc \
       elliptic.cc \
       operator.cc \
       output.cc \
       boundary.cc \
       diff_2nd.cc \
       diff_4th.cc \
       diff_6th.cc \
       diff_8th.cc

HDRS = domain.h \
       function.h \
       elliptic.h \
       scalarfields.h \
       multigrid.h \
       interface.h

# CUDA 支持（-sm cuda 模式）：CUDA=1 时用 nvcc 编译 olliptic_cuda.cu（默认自动探测）
# CUDA support (-sm cuda mode): with CUDA=1 olliptic_cuda.cu is compiled by nvcc
# 选项与 ABE 的 GPU 变体一致（makefile.inc.gnu）：-O3 + -Xptxas -O3，默认开 FMA；
# 需要严格 IEEE（--fmad=false 等）时用 make CUDA=1 STRICT_FP=1
# Flags follow the ABE GPU variants; strict IEEE via STRICT_FP=1
# nvcc 检测：CUDA_HOME/CUDA_PATH -> /usr/local/cuda -> /usr/local/cuda-*（新->旧）-> PATH
NVCC := $(firstword $(wildcard $(addsuffix /bin/nvcc,$(CUDA_HOME) $(CUDA_PATH) /usr/local/cuda) \
                             $(shell ls -d /usr/local/cuda-*/bin/nvcc 2>/dev/null | sort -Vr)) \
                             $(shell command -v nvcc 2>/dev/null))
ifeq ($(CUDA),1)
  ifeq ($(NVCC),)
    $(warning Olliptic: CUDA=1 but nvcc was not found; building the host-only version)
    CUDADEFS :=
  else
    CUDADEFS := -DOLLIPTIC_CUDA
  endif
else
  CUDADEFS :=
endif
ifeq ($(STRICT_FP),1)
  CUDA_OPT := -O3 -Xptxas=-O3 --fmad=false --prec-div=true --prec-sqrt=true
else
  CUDA_OPT := -O3 -Xptxas=-O3 --extra-device-vectorization
endif

# 目标文件与依赖文件（放入 obj/）| object and dependency files (placed in obj/)
OBJS = $(addprefix $(OBJD)/,$(SRCS:.cc=.o))
DEPS = $(OBJS:.o=.d)
# CUDA=1 时加入 olliptic_cuda.o 并链接 cudart | add the nvcc object and cudart
ifneq ($(CUDADEFS),)
  OBJS += $(OBJD)/olliptic_cuda.o
  LDFLAGS += -lcudart -L$(dir $(NVCC))../lib64
endif

# -----------------------------------------------------------------------------
# 目录与可执行文件名 | directories and executable name
# -----------------------------------------------------------------------------

OBJD = obj
EXED = exe
EXE  = Olliptic

# 编译开始时自动创建输出目录（解析阶段执行，-j 并行下无竞争）
# create the output directories at parse time (race-free under make -j)
$(shell mkdir -p $(OBJD) $(EXED) 2>/dev/null)

# -----------------------------------------------------------------------------
# 编译器自动搜寻 | automatic compiler search
# 仅在用户没有指定 CXX 时生效（make 的内置默认值 g++ 也会被替换）
# only used when the user did not choose a CXX (make's built-in default g++ is replaced too)
# -----------------------------------------------------------------------------

OLLIPTIC_CXX_SEARCH := $(firstword $(foreach c,g++ clang++ icpx icpc c++,\
                        $(shell command -v $(c) >/dev/null 2>&1 && echo $(c))))
OLLIPTIC_CXX        := $(if $(OLLIPTIC_CXX_SEARCH),$(OLLIPTIC_CXX_SEARCH),g++)

ifeq ($(origin CXX),default)
  CXX := $(OLLIPTIC_CXX)
endif
ifeq ($(origin CXX),undefined)
  CXX := $(OLLIPTIC_CXX)
endif

# -----------------------------------------------------------------------------
# 平台判断 | platform detection
# -----------------------------------------------------------------------------

UNAME_S := $(shell uname -s 2>/dev/null)

# Windows(MinGW/MSYS2)：静态链接 C++ 运行库，避免缺少 libstdc++-6.dll / libgcc_s_*.dll
# Linux/macOS：常规动态链接 | Windows: static runtime; Linux/macOS: dynamic linking
ifneq ($(findstring MINGW,$(UNAME_S)),)
  PLATFORM     = windows
  LINK_LIBS    = -lm -static
  PLATFORM_MSG = Windows (MinGW/MSYS2, static runtime)
else ifneq ($(findstring MSYS,$(UNAME_S)),)
  PLATFORM     = windows
  LINK_LIBS    = -lm -static
  PLATFORM_MSG = Windows (MinGW/MSYS2, static runtime)
else ifneq ($(findstring Darwin,$(UNAME_S)),)
  PLATFORM     = macos
  LINK_LIBS    = -lm
  PLATFORM_MSG = macOS (dynamic)
else
  PLATFORM     = linux
  LINK_LIBS    = -lm
  PLATFORM_MSG = Linux (dynamic)
endif

# -----------------------------------------------------------------------------
# 编译选项 | compiler options
# -----------------------------------------------------------------------------

# 优化级别（可用 make OPT="..." 覆盖）| optimization level (override with make OPT="...")
OPT ?= -O3

# 语言标准：探测编译器是否支持 -std=gnu++11，不支持时不加该选项（老编译器也能编译）
# language standard: use -std=gnu++11 only when the compiler accepts it, so that
# older compilers still work with their default (gnu++98)
STDFLAG := $(shell printf 'int main(){return 0;}\n' | $(CXX) -std=gnu++11 -x c++ - -o /dev/null >/dev/null 2>&1 && echo -std=gnu++11)

# OpenMP：探测编译器是否支持 -fopenmp，不支持时自动退化为串行版本
# OpenMP: probe for -fopenmp support; fall back to the serial build when absent
# （运行时用 -sm serial|partial|color 选择模式，默认 serial）
# （select the runtime mode with -sm serial|partial|color, default serial）
ifeq ($(OMP),0)
  OMPFLAG :=
else
  OMPFLAG := $(shell printf '#include <omp.h>\nint main(){return omp_get_max_threads()>0?0:1;}\n' | $(CXX) -fopenmp -x c++ - -o /dev/null >/dev/null 2>&1 && echo -fopenmp)
  ifeq ($(OMPFLAG),)
    $(warning Olliptic: $(CXX) does not support -fopenmp; building the serial version (make OMP=0 to silence))
  endif
endif


# 本机架构优化（默认关闭，保证产物可跨机器使用）| native tuning (off by default so the binary stays portable)
ifeq ($(NATIVE),1)
  NATIVEFLAG := -march=native
endif

# 头文件搜索路径与本目录源码 | header search path (sources live in this directory)
INCLUDES = -I.

# 生成依赖文件（-MMD -MP），头文件修改后只重编相关目标
# generate dependency files (-MMD -MP): editing a header rebuilds only what depends on it
DEPFLAGS = -MMD -MP

# GPU 架构自动探测（可用 CUDA_ARCH=sm_xx 覆盖）| auto-detect the GPU
# architecture (override with CUDA_ARCH=sm_xx)
ifeq ($(CUDA),1)
  ifeq ($(CUDADEFS),)
    CUDA_ARCH :=
  else ifeq ($(CUDA_ARCH),)
    CC_CAP := $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d '. ')
    ifeq ($(CC_CAP),)
      CUDA_ARCH := sm_80
    else
      CUDA_ARCH := sm_$(CC_CAP)
    endif
  endif
endif

CPPFLAGS += $(STDFLAG) $(INCLUDES) $(DEPFLAGS) $(CUDADEFS)
CXXFLAGS += $(OPT) $(NATIVEFLAG) $(OMPFLAG)
LDFLAGS  += $(LINK_LIBS) $(OMPFLAG)

# -----------------------------------------------------------------------------
# target 1 : 编译并链接 | build and link
# -----------------------------------------------------------------------------

all: intro run

intro:
	@echo ''
	@echo '===> Making Olliptic'
	@echo "     compiler : $(CXX)"
	@echo "     platform : $(PLATFORM_MSG)"
	@echo "     options  : $(CPPFLAGS) $(CXXFLAGS)"
	@echo ''

run: $(EXED)/$(EXE)

$(EXED)/$(EXE): $(OBJS)
	@echo ''
	@echo '===> Linking $(EXED)/$(EXE)'
	@$(CXX) $(CXXFLAGS) $(OBJS) $(LDFLAGS) -o $@
	@echo ''
	@echo '============ All Done! ============'
	@echo ' '

# 目标文件规则 | object rule
$(OBJD)/%.o: %.cc
	@echo '===> Compiling $<'
	@$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

# CUDA 对象规则（--fmad=false 保证内核运算确定性）| nvcc object rule
$(OBJD)/olliptic_cuda.o: olliptic_cuda.cu olliptic_cuda.h
	@echo '===> Compiling $< (nvcc, $(CUDA_ARCH))'
	@$(NVCC) $(CUDA_OPT) -std=c++17 -arch $(CUDA_ARCH) -I. -c $< -o $@
# 依赖文件（首次编译时尚不存在，用 - 忽略）| dependency files (absent on the first build)
-include $(DEPS)

# -----------------------------------------------------------------------------
# Target 2 : 调试版本 | debug build
# -----------------------------------------------------------------------------

debug: intro clean
	@$(MAKE) --no-print-directory OPT="-O0 -g -Wall" run
	@echo ''
	@echo 'DEBUG:'
	@echo ' gdb [exe] [corefile]'
	@echo '  (sh/bash)    ulimit -c unlimited'
	@echo '  (tcsh/csh)   limit coredumpsize unlimited'
	@echo ' '
	@echo 'PROFILE:'
	@echo ' time [exe]'
	@echo ' gprof -b [exe] gmon.out'
	@echo ' '

# -----------------------------------------------------------------------------
# Target 3 : 清理目标文件 | clean object files
# -----------------------------------------------------------------------------

clean: intro
	@rm -f $(OBJD)/*.o $(OBJD)/*.d
	@rm -f *~ *.dat *.xg
	@echo " === clean done ! === "

# -----------------------------------------------------------------------------
# Target 4 : 删除目标文件与可执行文件 | remove objects and the executable
# -----------------------------------------------------------------------------

delete: intro clean
	@rm -f $(EXED)/$(EXE) $(EXED)/$(EXE).exe
	@rm -f *.out
	@echo " === delete done ! === "

# -----------------------------------------------------------------------------
# target 5 : 帮助 | help
# -----------------------------------------------------------------------------

help:
	@echo ' '
	@echo ' ---------------------------'
	@echo ' Makefile - HELP'
	@echo ' ---------------------------'
	@echo '  '
	@echo ' make                : compile with optimization'
	@echo ' make debug          : compile with debug options'
	@echo ' make clean          : clean object, ~ and data files'
	@echo ' make delete         : delete object, ~, data and exe files'
	@echo ' make CXX=clang++    : choose the C++ compiler explicitly'
	@echo ' make NATIVE=1       : add -march=native (binary only for this machine)'
	@echo ' make info           : show the detected toolchain'
	@echo ' '

# -----------------------------------------------------------------------------
# target 6 : 显示自动检测到的工具链 | show the detected toolchain
# -----------------------------------------------------------------------------

info:
	@echo ''
	@echo " compiler : $(CXX)"
	@echo " version  : $(shell $(CXX) --version 2>/dev/null | head -n 1)"
	@echo " platform : $(PLATFORM_MSG)"
	@echo " standard : $(if $(STDFLAG),$(STDFLAG),compiler default)"
	@echo " options  : $(CPPFLAGS) $(CXXFLAGS)"
	@echo ''

.PHONY: all intro run debug clean delete help info
