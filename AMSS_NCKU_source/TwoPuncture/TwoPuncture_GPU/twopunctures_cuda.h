//====================== TwoPunctures CUDA interface ======================//
//
// extern "C" 接口：由 TwoPunctures.C 在 TWOPUNCTURES_CUDA 构建下调用。
// 所有场数组使用统一内存（cudaMallocManaged），主机控制流不感知位置。
//
//============================ AMSS-NCKU 2026 =============================//

#ifndef TWOPUNCTURES_CUDA_H
#define TWOPUNCTURES_CUDA_H

#ifdef __cplusplus
extern "C"
{
#endif

/* opaque GPU context（持久工作缓冲 + CUDA graph 句柄） */
typedef struct TPDevCtx TPDevCtx;

/* 模式：0 = host(OpenMP)，1 = cuda；由 main 读 par/环境变量后设置一次 */
void tp_set_mode(const char *mode /* "cuda" | "omp" | "auto" */);
int tp_use_gpu(void);       /* 解析后的最终模式，cuda 不可用时自动回 0 */
int tp_cuda_available(void); /* 设备存在且构建含 CUDA */

/* 统一内存分配（CUDA 构建下 dvector/dmatrix 的替换后端） */
double *tp_umalloc_double(long n);
int *tp_umalloc_int(long n);
void tp_ufree(void *p);

/* 上下文：n1*n2*n3 的工作缓冲只分配一次（graph 需要指针稳定） */
TPDevCtx *tp_cuda_create(int n1, int n2, int n3);
void tp_cuda_destroy(TPDevCtx **ctx);

/* 物理参数（每个算例一次） */
void tp_set_params(double m_plus, double m_minus, double b,
                   const double *P_plus, const double *P_minus,
                   const double *S_plus, const double *S_minus);

/* derivs 以 10 个指针传入，顺序 d0,d1,d2,d3,d11,d12,d13,d22,d23,d33 */
void tp_derivatives(TPDevCtx *ctx, double *const *v);
void tp_f_of_v(TPDevCtx *ctx, double *const *v, double *F, double **u);
void tp_j_times_dv(TPDevCtx *ctx, double *const *dv, double *Jdv, double *const *u);
void tp_set_jfd(TPDevCtx *ctx, double *const *u);

/* 预条件：dv 清零 + NRELAX 次 SSOR sweep（GPU graph 回放；which: 0=ph 1=sh） */
void tp_precondition(TPDevCtx *ctx, int which, double *dv, const double *rhs);

/* 向量运算与归约 */
void tp_zero(TPDevCtx *ctx, double *x);
void tp_vpeqv_m_dv(TPDevCtx *ctx, double *v, const double *dv);   /* v -= dv */
double tp_dot(TPDevCtx *ctx, const double *a, const double *b);
double tp_norm2(TPDevCtx *ctx, const double *a);
double tp_norm_inf(TPDevCtx *ctx, const double *a);

/* BiCGStab 的完整 GPU 控制流（含 JFD 组装与打印，格式与 CPU 版一致）。
   v/dv 为 10 指针数组；返回值与 CPU bicgstab 相同 */
int tp_bicgstab(TPDevCtx *ctx, double *const *v, double **dv,
                int itmax, double tol, double *normres);

/* 计时统计（0-重置，1-打印） */
void tp_profile(int what);

#ifdef __cplusplus
}
#endif

#endif /* TWOPUNCTURES_CUDA_H */
