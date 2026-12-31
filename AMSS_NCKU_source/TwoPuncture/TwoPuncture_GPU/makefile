# =============================================================================
# TwoPuncture_GPU - makefile（仿照 Olliptic_ID_GPU 的构建方式）
#
# 用法 | Usage:
#   make CUDA=1            编译 CUDA 版（自动探测 nvcc 与本机 GPU 架构）
#   make CUDA=0            编译 host-only 版（OpenMP）
#   make CUDA=1 STRICT_FP=1 CUDA 严格 IEEE（--fmad=false，慢）
#   make clean             清理 obj/ | remove objects
#   make delete            清理 obj/ 与 exe/ | remove objects and the executable
#
# 产物 | Output: exe/TwoPunctureABE
# =============================================================================

SRCS = TwoPunctureABE.C \
       TwoPunctures.C

HDRS = TwoPunctures.h \
       twopunctures_cuda.h

# 编译器选择：命令行 > 环境变量 > 自动搜寻 | CXX override > $CXX > auto search
CXX := $(or $(CXX),$(if $(CXX),$(CXX),$(shell command -v g++ 2>/dev/null || command -v clang++ 2>/dev/null || command -v icpx 2>/dev/null || command -v c++ 2>/dev/null)))

# CUDA 支持：CUDA=1 时用 nvcc 编译 twopunctures_cuda.cu
# nvcc 检测：CUDA_HOME/CUDA_PATH -> /usr/local/cuda -> /usr/local/cuda-*（新->旧）-> PATH
NVCC := $(firstword $(wildcard $(addsuffix /bin/nvcc,$(CUDA_HOME) $(CUDA_PATH) /usr/local/cuda) \
                             $(shell ls -d /usr/local/cuda-*/bin/nvcc 2>/dev/null | sort -Vr)) \
                             $(shell command -v nvcc 2>/dev/null))
ifeq ($(CUDA),1)
  ifeq ($(NVCC),)
    $(warning TwoPuncture_GPU: CUDA=1 but nvcc was not found; building the host-only version)
    CUDADEFS :=
  else
    CUDADEFS := -DTWOPUNCTURES_CUDA
  endif
else
  CUDADEFS :=
endif

# GPU 架构：自动向 nvidia-smi 查询，失败回退 sm_80
CUDA_COMPUTE_CAPABILITY := $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d '. ')
ifeq ($(CUDA_COMPUTE_CAPABILITY),)
  CUDA_COMPUTE_CAPABILITY := 80
endif

ifeq ($(STRICT_FP),1)
  CUDA_OPT := -O3 -Xptxas=-O3 --fmad=false --prec-div=true --prec-sqrt=true
else
  CUDA_OPT := -O3 -Xptxas=-O3 --extra-device-vectorization
endif

# TP_FAST 默认开启（SSOR 前后代 1/D 乘法，约 2.2×；与除法版差浮点末位，
# 收敛到相同容差）。FAST=0 构建严格除法版；运行时 TP_FAST=0 亦可退回
# | TP_FAST on by default; make FAST=0 builds the strict division version
ifeq ($(FAST),0)
  FASTDEFS :=
else
  FASTDEFS := -DTWOPUNCTURES_TP_FAST_DEFAULT
endif

CXXFLAGS := -O3 -g -Dnewc $(CUDADEFS) -fopenmp
LDFLAGS := -fopenmp -lm

OBJD := obj
OBJS = $(addprefix $(OBJD)/,$(SRCS:.C=.o))
ifneq ($(CUDADEFS),)
  OBJS += $(OBJD)/twopunctures_cuda.o
  LDFLAGS += -lcudart -L$(dir $(NVCC))../lib64
endif

EXE := exe/TwoPunctureABE

.PHONY: all run clean delete help

all: $(EXE)

$(EXE): $(OBJS)
	@mkdir -p $(dir $@)
	$(CXX) -o $@ $(OBJS) $(LDFLAGS)

$(OBJD)/%.o: %.C
	@mkdir -p $(OBJD)
	$(CXX) $(CXXFLAGS) -c -o $@ $<

$(OBJD)/twopunctures_cuda.o: twopunctures_cuda.cu $(HDRS)
	@mkdir -p $(OBJD)
	$(NVCC) $(CUDA_OPT) -std=c++17 -Dnewc -DTWOPUNCTURES_CUDA $(FASTDEFS) \
	  -arch=sm_$(CUDA_COMPUTE_CAPABILITY) -c -o $@ $<

run: $(EXE)
	./$(EXE)

clean:
	rm -rf $(OBJD)

delete: clean
	rm -rf exe

help:
	@echo "make CUDA=1            build with CUDA kernels (default host-only)"
	@echo "make CUDA=1 STRICT_FP=1 strict IEEE CUDA flags (slower)"
	@echo "make CUDA=1 FAST=0     build without TP_FAST default (strict division)"
	@echo "make run               build and run (reads TwoPunctureinput.par)"

$(OBJD)/TwoPunctureABE.o: TwoPunctureABE.C TwoPunctures.h twopunctures_cuda.h
$(OBJD)/TwoPunctures.o: TwoPunctures.C TwoPunctures.h twopunctures_cuda.h
