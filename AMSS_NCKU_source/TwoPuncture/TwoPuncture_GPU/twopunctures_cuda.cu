//======================== TwoPunctures CUDA kernels ======================//
//
// GPU 移植（仿照 Olliptic_ID_GPU 的组织方式）：
//  - 所有场数组位于统一内存，主机控制流（牛顿环、裸质量反解、Save）不改动；
//  - 计算热点（谱导数、F_of_v、J 稠密乘、JFD 组装、SSOR 线松弛、向量归约）
//    全部内核化；
//  - 谱导数用预计算的三角函数表（chebft/fourft 变换矩阵），按输出元素并行，
//    求和顺序与 CPU 版一致；
//  - SSOR 线松弛：三对角提取与 LU 分解只依赖 JFD（一次 BiCGStab 内不变），
//    在 SetMatrix 后预计算；每 sweep 的三对角因子与荷载一并载入 shared，
//    前后代只做寄存器/shared 运算（除法保留，数值顺序与 CPU 一致）。
//    NRELAX 次 sweep 捕获为 CUDA graph 回放。
//  - relax 的奇偶 k 平面 × 4 pass 共 8 阶段与 CPU/OpenMP 版逐阶段等价。
//
// 运行时选项（TP_CUDA 上下文创建时读取；构建选项
// TWOPUNCTURES_TP_FAST_DEFAULT，cmake 默认 ON / makefile FAST=0 关闭）：
//   TP_FAST=0/1     前后代除法/预计算 1/D 乘法（构建默认开乘法，约 2.2×；
//                    乘法与除法差浮点末位，收敛到相同容差；TP_FAST=0
//                    运行时退回严格除法）
//   AMSS_TP_NRELAX   每次 precondition 的 SSOR sweep 次数（默认 200；
//                    减小会改变 BiCGStab 迭代轨迹，默认不变）
//
//============================ AMSS-NCKU 2026 =============================//

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <ctime>
#include <cuda_runtime.h>

#include "twopunctures_cuda.h"

// nvar 恒为 1（TwoPunctures 求解单个共形因子），内核按此特化
#define TP_NV 1
#define TP_STEN 19
#define TP_NRELAX 200
#define TP_MAX_N 512

#define TP_PI 3.14159265358979323846264338328
#define TP_PIH 1.57079632679489661923132169164

// derivs 的 10 个分量下标
enum
{ D0, D1, D2, D3, D11, D12, D13, D22, D23, D33 };

struct TPParams
{
  double m_plus, m_minus, b;
  double P_plus[3], P_minus[3], S_plus[3], S_minus[3];
};

__constant__ TPParams g_prm;

//==========================================================================
// 分段计时（TP_TIME=1 时在进程结束时打印）
//==========================================================================

static double
tp_now (void)
{
  struct timespec ts;
  clock_gettime (CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static double g_t_deriv, g_t_fofv, g_t_jdv, g_t_setjfd, g_t_prec;
static long g_n_prec, g_n_graph_ok;
static int g_timing = -1;

static void
tp_time_report (void)
{
  if (g_timing == 1)
    printf ("[TP profile] deriv=%.2fs fofv=%.2fs jdv=%.2fs setjfd=%.2fs "
            "prec=%.2fs | prec_calls=%ld (graph_ok=%ld)\n",
            g_t_deriv, g_t_fofv, g_t_jdv, g_t_setjfd, g_t_prec,
            g_n_prec, g_n_graph_ok);
}

static int
tp_time_on (void)
{
  if (g_timing < 0)
    {
      const char *e = getenv ("TP_TIME");
      g_timing = (e != NULL && e[0] == '1') ? 1 : 0;
      if (g_timing == 1)
        atexit (tp_time_report);
    }
  return g_timing;
}

#define TP_TICK(v) double _tp_t0_##v = tp_now ()
#define TP_TOCK(v) do { if (tp_time_on ()) (v) += tp_now () - _tp_t0_##v; } while (0)

//==========================================================================
// 上下文、模式与统一内存
//==========================================================================

struct TPDevCtx
{
  int n1, n2, n3, ntotal;
  cudaStream_t stream;
  int ready;

  // BiCGStab 持久工作缓冲（指针稳定，供 CUDA graph 使用）
  double *F, *r, *p, *rt, *s, *t, *vv;
  double *ph[10], *sh[10];
  double *uw[10];
  int *ncols;
  double *JFD;                         // [ntotal*TP_STEN]
  int *cols;                           // [ntotal*TP_STEN]

  double *part;
  int npart;
  double *red_result;                 // managed：内核写、主机读 | managed: kernel writes, host reads

  // 谱导数三角函数表（一次填充）
  double *tabA0, *tabA1;               // [n1*n1] chebft0/1 变换矩阵
  double *tabB0, *tabB1;               // [n2*n2]
  double *tabCf, *tabSf;               // [n3*(n3/2+1)] fourft0 的 fac*cos / fac*sin
  double *tabC, *tabS;                 // [n3*(n3/2+1)] fourft1 的 cos / sin

  // relax 预计算（JFD 不变期间有效）
  double *be_L, *be_U, *be_D;          // [n1*n3*n2]（be 线：固定 (i,k) 沿 j）
  double *be_Dinv;                     // TP_FAST=1 时 sweep 用 1/D 乘法
  int *be_offcol;                      // [n1*n3*n2*TP_STEN]
  double *be_offval;                   // [n1*n3*n2*TP_STEN]
  int *be_offcnt;                      // [n1*n3*n2]
  int *be_Ic;                          // [n1*n3*n2] 点的扁平索引
  double *al_L, *al_U, *al_D;          // [n2*n3*n1]（al 线：固定 (j,k) 沿 i）
  double *al_Dinv;
  int *al_offcol;
  double *al_offval;
  int *al_offcnt;
  int *al_Ic;

  cudaGraphExec_t gexec[2];
  int gok[2];

  int nrelax;                          // 每次 precondition 的 sweep 次数（env 可调）
  int fast;                            // 1 = 前后代用 1/D 乘法（TP_FAST=1，末位与除法不同）
};

static int g_mode = -1;                // -1 未设置；0 host；1 cuda
static int g_mode_forced = 0;

void
tp_set_mode (const char *mode)
{
  if (mode == NULL)
    return;
  if (strcmp (mode, "cuda") == 0)
    {
      g_mode = 1;
      g_mode_forced = 1;
    }
  else if (strcmp (mode, "omp") == 0 || strcmp (mode, "host") == 0
           || strcmp (mode, "serial") == 0)
    {
      g_mode = 0;
      g_mode_forced = 1;
    }
  else
    g_mode = -1;
}

int
tp_cuda_available (void)
{
  int nd = 0;
  if (cudaGetDeviceCount (&nd) != cudaSuccess)
    return 0;
  return nd > 0;
}

int
tp_use_gpu (void)
{
  if (g_mode_forced)
    return g_mode;
  return tp_cuda_available () ? 1 : 0;
}

double *
tp_umalloc_double (long n)
{
  void *p = NULL;
  if (n <= 0)
    n = 1;
  if (cudaMallocManaged (&p, sizeof (double) * n) != cudaSuccess)
    p = malloc (sizeof (double) * n);
  return (double *) p;
}

int *
tp_umalloc_int (long n)
{
  void *p = NULL;
  if (n <= 0)
    n = 1;
  if (cudaMallocManaged (&p, sizeof (int) * n) != cudaSuccess)
    p = malloc (sizeof (int) * n);
  return (int *) p;
}

void
tp_ufree (void *p)
{
  if (p == NULL)
    return;
  cudaFree (p);
}

static int
tp_alloc_d (double **p, long n)
{
  void *q = NULL;
  cudaError_t e = cudaMalloc (&q, sizeof (double) * n);
  *p = (double *) q;
  return (e == cudaSuccess) ? 0 : 1;
}

static int
tp_alloc_i (int **p, long n)
{
  void *q = NULL;
  cudaError_t e = cudaMalloc (&q, sizeof (int) * n);
  *p = (int *) q;
  return (e == cudaSuccess) ? 0 : 1;
}

TPDevCtx *
tp_cuda_create (int n1, int n2, int n3)
{
  TPDevCtx *c = (TPDevCtx *) calloc (1, sizeof (TPDevCtx));
  c->n1 = n1;
  c->n2 = n2;
  c->n3 = n3;
  c->ntotal = n1 * n2 * n3;

  if (cudaStreamCreate (&c->stream) != cudaSuccess)
    {
      free (c);
      return NULL;
    }

  long nt = c->ntotal;
  long nbe = (long) n1 * n3 * n2;
  long nal = (long) n2 * n3 * n1;
  int e = 0;

  // 工作数组（统一内存：主机控制流也要读写）
  void *q;
#define TP_UM(dst, n) \
  do { if (cudaMallocManaged (&q, sizeof (*dst) * (n)) != cudaSuccess) e = 1; \
       dst = (__typeof__ (dst)) q; } while (0)
  TP_UM (c->F, nt);
  TP_UM (c->r, nt);
  TP_UM (c->p, nt);
  TP_UM (c->rt, nt);
  TP_UM (c->s, nt);
  TP_UM (c->t, nt);
  TP_UM (c->vv, nt);
  for (int d = 0; d < 10; d++)
    {
      TP_UM (c->ph[d], nt);
      TP_UM (c->sh[d], nt);
      TP_UM (c->uw[d], nt);
    }
  TP_UM (c->ncols, nt);
  TP_UM (c->red_result, 1);
  TP_UM (c->JFD, nt * TP_STEN);
  TP_UM (c->cols, nt * TP_STEN);
  TP_UM (c->part, 3 * 256);
#undef TP_UM
  c->npart = 256;

  // 谱导数表（设备内存：仅内核读取）
  e |= tp_alloc_d (&c->tabA0, (long) n1 * n1);
  e |= tp_alloc_d (&c->tabA1, (long) n1 * n1);
  e |= tp_alloc_d (&c->tabB0, (long) n2 * n2);
  e |= tp_alloc_d (&c->tabB1, (long) n2 * n2);
  {
    long tsz = (long) n3 * (n3 / 2 + 1);
    e |= tp_alloc_d (&c->tabCf, tsz);
    e |= tp_alloc_d (&c->tabSf, tsz);
    e |= tp_alloc_d (&c->tabC, tsz);
    e |= tp_alloc_d (&c->tabS, tsz);
  }

  // relax 预计算数组（设备内存）
  e |= tp_alloc_d (&c->be_L, nbe);
  e |= tp_alloc_d (&c->be_U, nbe);
  e |= tp_alloc_d (&c->be_D, nbe);
  e |= tp_alloc_d (&c->be_Dinv, nbe);
  e |= tp_alloc_i (&c->be_offcol, nbe * TP_STEN);
  e |= tp_alloc_d (&c->be_offval, nbe * TP_STEN);
  e |= tp_alloc_i (&c->be_offcnt, nbe);
  e |= tp_alloc_i (&c->be_Ic, nbe);
  e |= tp_alloc_d (&c->al_L, nal);
  e |= tp_alloc_d (&c->al_U, nal);
  e |= tp_alloc_d (&c->al_D, nal);
  e |= tp_alloc_d (&c->al_Dinv, nal);
  e |= tp_alloc_i (&c->al_offcol, nal * TP_STEN);
  e |= tp_alloc_d (&c->al_offval, nal * TP_STEN);
  e |= tp_alloc_i (&c->al_offcnt, nal);
  e |= tp_alloc_i (&c->al_Ic, nal);

  if (e != 0)
    {
      tp_cuda_destroy (&c);
      return NULL;
    }

  // 运行时选项（须在首次 graph 捕获前定死）| runtime options, fixed
  // before the first graph capture
  //   TP_FAST=0/1     前后代除法/预计算 1/D 乘法（构建选项
  //                   TWOPUNCTURES_TP_FAST_DEFAULT 决定缺省值；env 显式
  //                   给出时覆盖构建缺省）
  //   AMSS_TP_NRELAX  每次 precondition 的 sweep 次数（默认 200）
  c->fast = 0;
#ifdef TWOPUNCTURES_TP_FAST_DEFAULT
  c->fast = 1;                        // 构建时默认开启 | on by default
#endif
  {
    const char *e_fast = getenv ("TP_FAST");
    if (e_fast != NULL && e_fast[0] != '\0')
      c->fast = (e_fast[0] == '1') ? 1 : 0;
  }
  c->nrelax = TP_NRELAX;
  {
    const char *e_nr = getenv ("AMSS_TP_NRELAX");
    if (e_nr != NULL && e_nr[0] != '\0')
      {
        int v = atoi (e_nr);
        if (v >= 1 && v <= 10000)
          c->nrelax = v;
      }
  }
  printf ("  [CUDA] TP_FAST=%d  NRELAX=%d%s\n", c->fast, c->nrelax,
          (c->nrelax != TP_NRELAX) ? " (env)" : "");

  // 三角函数表在主机上填充后拷入（求和顺序与 CPU 的 cos 调用完全一致）
  {
    double *h = (double *) malloc (sizeof (double) * (long) n1 * n1);
    for (int j = 0; j < n1; j++)
      for (int k = 0; k < n1; k++)
        {
          double sgn_j = (j % 2 == 0) ? 1.0 : -1.0;
          h[j * n1 + k] =
            2.0 / n1 * cos (TP_PI / n1 * j * (k + 0.5)) * sgn_j;
        }
    cudaMemcpy (c->tabA0, h, sizeof (double) * (long) n1 * n1,
                cudaMemcpyHostToDevice);
    for (int j = 0; j < n1; j++)
      for (int k = 0; k < n1; k++)
        {
          double sgn_k = (k % 2 == 0) ? 1.0 : -1.0;
          h[j * n1 + k] = cos (TP_PI / n1 * (j + 0.5) * k) * sgn_k;
        }
    cudaMemcpy (c->tabA1, h, sizeof (double) * (long) n1 * n1,
                cudaMemcpyHostToDevice);
    free (h);

    h = (double *) malloc (sizeof (double) * (long) n2 * n2);
    for (int j = 0; j < n2; j++)
      for (int k = 0; k < n2; k++)
        {
          double sgn_j = (j % 2 == 0) ? 1.0 : -1.0;
          h[j * n2 + k] =
            2.0 / n2 * cos (TP_PI / n2 * j * (k + 0.5)) * sgn_j;
        }
    cudaMemcpy (c->tabB0, h, sizeof (double) * (long) n2 * n2,
                cudaMemcpyHostToDevice);
    for (int j = 0; j < n2; j++)
      for (int k = 0; k < n2; k++)
        {
          double sgn_k = (k % 2 == 0) ? 1.0 : -1.0;
          h[j * n2 + k] = cos (TP_PI / n2 * (j + 0.5) * k) * sgn_k;
        }
    cudaMemcpy (c->tabB1, h, sizeof (double) * (long) n2 * n2,
                cudaMemcpyHostToDevice);
    free (h);

    int M3 = n3 / 2;
    double fac = 1. / M3;
    long tsz = (long) n3 * (M3 + 1);
    h = (double *) malloc (sizeof (double) * tsz);
    for (int l = 0; l <= M3; l++)
      for (int k = 0; k < n3; k++)
        h[l * n3 + k] = fac * cos (TP_PI * fac * l * k);
    cudaMemcpy (c->tabCf, h, sizeof (double) * tsz, cudaMemcpyHostToDevice);
    for (int l = 0; l <= M3; l++)
      for (int k = 0; k < n3; k++)
        h[l * n3 + k] = fac * sin (TP_PI * fac * l * k);
    cudaMemcpy (c->tabSf, h, sizeof (double) * tsz, cudaMemcpyHostToDevice);
    for (int l = 0; l <= M3; l++)
      for (int k = 0; k < n3; k++)
        h[l * n3 + k] = cos (TP_PI * fac * l * k);
    cudaMemcpy (c->tabC, h, sizeof (double) * tsz, cudaMemcpyHostToDevice);
    for (int l = 0; l <= M3; l++)
      for (int k = 0; k < n3; k++)
        h[l * n3 + k] = sin (TP_PI * fac * l * k);
    cudaMemcpy (c->tabS, h, sizeof (double) * tsz, cudaMemcpyHostToDevice);
    free (h);
  }

  c->gok[0] = c->gok[1] = 0;
  c->ready = 1;
  return c;
}

void
tp_cuda_destroy (TPDevCtx ** ctx)
{
  if (ctx == NULL || *ctx == NULL)
    return;
  TPDevCtx *c = *ctx;
  if (c->gok[0])
    cudaGraphExecDestroy (c->gexec[0]);
  if (c->gok[1])
    cudaGraphExecDestroy (c->gexec[1]);
  cudaFree (c->F);
  cudaFree (c->r);
  cudaFree (c->p);
  cudaFree (c->rt);
  cudaFree (c->s);
  cudaFree (c->t);
  cudaFree (c->vv);
  for (int d = 0; d < 10; d++)
    {
      cudaFree (c->ph[d]);
      cudaFree (c->sh[d]);
      cudaFree (c->uw[d]);
    }
  cudaFree (c->JFD);
  cudaFree (c->cols);
  cudaFree (c->ncols);
  cudaFree (c->part);
  cudaFree (c->red_result);
  cudaFree (c->tabA0);
  cudaFree (c->tabA1);
  cudaFree (c->tabB0);
  cudaFree (c->tabB1);
  cudaFree (c->tabCf);
  cudaFree (c->tabSf);
  cudaFree (c->tabC);
  cudaFree (c->tabS);
  cudaFree (c->be_L);
  cudaFree (c->be_U);
  cudaFree (c->be_D);
  cudaFree (c->be_Dinv);
  cudaFree (c->be_offcol);
  cudaFree (c->be_offval);
  cudaFree (c->be_offcnt);
  cudaFree (c->be_Ic);
  cudaFree (c->al_L);
  cudaFree (c->al_U);
  cudaFree (c->al_D);
  cudaFree (c->al_Dinv);
  cudaFree (c->al_offcol);
  cudaFree (c->al_offval);
  cudaFree (c->al_offcnt);
  cudaFree (c->al_Ic);
  if (c->ready)
    cudaStreamDestroy (c->stream);
  free (c);
  *ctx = NULL;
}

void
tp_set_params (double m_plus, double m_minus, double b,
               const double *P_plus, const double *P_minus,
               const double *S_plus, const double *S_minus)
{
  TPParams h;
  h.m_plus = m_plus;
  h.m_minus = m_minus;
  h.b = b;
  for (int i = 0; i < 3; i++)
    {
      h.P_plus[i] = P_plus[i];
      h.P_minus[i] = P_minus[i];
      h.S_plus[i] = S_plus[i];
      h.S_minus[i] = S_minus[i];
    }
  cudaMemcpyToSymbol (g_prm, &h, sizeof (TPParams));
}

//==========================================================================
// 设备端数学（与 TwoPunctures.C 逐式对应）
//==========================================================================

__device__ int
d_index (int i, int j, int k, int n1, int n2, int n3)
{
  if (i < 0)
    i = -(i + 1);
  if (i >= n1)
    i = 2 * n1 - (i + 1);
  if (j < 0)
    j = -(j + 1);
  if (j >= n2)
    j = 2 * n2 - (j + 1);
  if (k < 0)
    k = k + n3;
  if (k >= n3)
    k = k - n3;
  return i + n1 * (j + n2 * k);
}

__device__ void
d_ab_to_xr (double A, double B, double *X, double *R, double U[10])
{
  double At = 0.5 * (A + 1);
  *X = 2 * atanh (At);
  *R = TP_PIH + 2 * atan (B);

  double A_X = 1 - At * At;
  double A_XX = -At * A_X;
  double B_R = 0.5 * (1 + B * B);
  double B_RR = B * B_R;

  U[D11] = A_X * A_X * U[D11] + A_XX * U[D1];
  U[D12] = A_X * B_R * U[D12];
  U[D13] = A_X * U[D13];
  U[D22] = B_R * B_R * U[D22] + B_RR * U[D2];
  U[D23] = B_R * U[D23];
  U[D1] = A_X * U[D1];
  U[D2] = B_R * U[D2];
}

__device__ void
d_c_to_c (double X, double R, double *x, double *r, double U[10])
{
  double b = g_prm.b;
  double chX = cosh (X), shX = sinh (X), cosR = cos (R), sinR = sin (R);
  double c_re = b * chX * cosR, c_im = b * shX * sinR;
  double cc_re = b * shX * cosR, cc_im = b * chX * sinR;
  double den = cc_re * cc_re + cc_im * cc_im;
  double Cc_re = cc_re / den, Cc_im = -cc_im / den;
  double Cc2 = 1.0 / den;
  double sq_re = (Cc_re * Cc_re - Cc_im * Cc_im) / den;
  double sq_im = 2.0 * Cc_re * Cc_im / den;
  double cu_re = sq_re * Cc_re - sq_im * Cc_im;
  double cu_im = sq_re * Cc_im + sq_im * Cc_re;
  double Ccc_re = -(cu_re * c_re - cu_im * c_im);
  double Ccc_im = -(cu_re * c_im + cu_im * c_re);

  double U_C_re, U_C_im;
  U_C_re = 0.5 * U[D13];
  U_C_im = -0.5 * U[D23];
  {
    double re = U_C_re * Cc_re - U_C_im * Cc_im;
    double im = U_C_re * Cc_im + U_C_im * Cc_re;
    U[D13] = 2.0 * re;
    U[D23] = -2.0 * im;
  }
  U_C_re = 0.5 * U[D1];
  U_C_im = -0.5 * U[D2];
  {
    double re = U_C_re * Cc_re - U_C_im * Cc_im;
    double im = U_C_re * Cc_im + U_C_im * Cc_re;
    U[D1] = 2.0 * re;
    U[D2] = -2.0 * im;
  }
  double U_CC_re = 0.25 * (U[D11] - U[D22]);
  double U_CC_im = -0.5 * U[D12];
  double U_CBv = 0.25 * (U[D11] + U[D22]);
  double U_cb = U_CBv * Cc2;
  double t1_re = Ccc_re * U_C_re - Ccc_im * U_C_im;
  double t1_im = Ccc_re * U_C_im + Ccc_im * U_C_re;
  double t2_re = sq_re * U_CC_re - sq_im * U_CC_im;
  double t2_im = sq_re * U_CC_im + sq_im * U_CC_re;
  double Ucc_re = t1_re + t2_re;
  double Ucc_im = t1_im + t2_im;
  U[D11] = 2.0 * (U_cb + Ucc_re);
  U[D22] = 2.0 * (U_cb - Ucc_re);
  U[D12] = -2.0 * Ucc_im;

  *x = c_re;
  *r = c_im;
}

__device__ void
d_rx3_to_xyz (double x, double r, double phi, double *y, double *z,
              double U[10])
{
  double sin_phi = sin (phi), cos_phi = cos (phi);
  double sin2 = sin_phi * sin_phi, cos2 = cos_phi * cos_phi;
  double sin_2phi = 2 * sin_phi * cos_phi;
  double cos_2phi = cos2 - sin2;
  double r_inv = 1 / r, r_inv2 = r_inv * r_inv;

  *y = r * cos_phi;
  *z = r * sin_phi;

  double U_x = U[D1], U_r = U[D2], U_3 = U[D3];
  double U_xx = U[D11], U_xr = U[D12], U_x3 = U[D13];
  double U_rr = U[D22], U_r3 = U[D23], U_33 = U[D33];

  U[D1] = U_x;
  U[D2] = U_r * cos_phi - U_3 * r_inv * sin_phi;
  U[D3] = U_r * sin_phi + U_3 * r_inv * cos_phi;
  U[D11] = U_xx;
  U[D12] = U_xr * cos_phi - U_x3 * r_inv * sin_phi;
  U[D13] = U_xr * sin_phi + U_x3 * r_inv * cos_phi;
  U[D22] = U_rr * cos2 + r_inv2 * sin2 * (U_33 + r * U_r)
    + sin_2phi * r_inv2 * (U_3 - r * U_r3);
  U[D23] = 0.5 * sin_2phi * (U_rr - r_inv * U_r - r_inv2 * U_33)
    - cos_2phi * r_inv2 * (U_3 - r * U_r3);
  U[D33] = U_rr * sin2 + r_inv2 * cos2 * (U_33 + r * U_r)
    - sin_2phi * r_inv2 * (U_3 - r * U_r3);
}

__device__ double
d_by_kk (double x, double y, double z)
{
  double r2_plus = (x - g_prm.b) * (x - g_prm.b) + y * y + z * z;
  double r2_minus = (x + g_prm.b) * (x + g_prm.b) + y * y + z * z;
  double r_plus = sqrt (r2_plus), r_minus = sqrt (r2_minus);
  double r3_plus = r_plus * r2_plus, r3_minus = r_minus * r2_minus;

  double n_plus[3], n_minus[3];
  n_plus[0] = (x - g_prm.b) / r_plus;
  n_minus[0] = (x + g_prm.b) / r_minus;
  n_plus[1] = y / r_plus;
  n_minus[1] = y / r_minus;
  n_plus[2] = z / r_plus;
  n_minus[2] = z / r_minus;

  double np_Pp = 0, nm_Pm = 0;
  for (int i = 0; i < 3; i++)
    {
      np_Pp += n_plus[i] * g_prm.P_plus[i];
      nm_Pm += n_minus[i] * g_prm.P_minus[i];
    }
  double np_Sp[3], nm_Sm[3];
  np_Sp[0] = n_plus[1] * g_prm.S_plus[2] - n_plus[2] * g_prm.S_plus[1];
  np_Sp[1] = n_plus[2] * g_prm.S_plus[0] - n_plus[0] * g_prm.S_plus[2];
  np_Sp[2] = n_plus[0] * g_prm.S_plus[1] - n_plus[1] * g_prm.S_plus[0];
  nm_Sm[0] = n_minus[1] * g_prm.S_minus[2] - n_minus[2] * g_prm.S_minus[1];
  nm_Sm[1] = n_minus[2] * g_prm.S_minus[0] - n_minus[0] * g_prm.S_minus[2];
  nm_Sm[2] = n_minus[0] * g_prm.S_minus[1] - n_minus[1] * g_prm.S_minus[0];

  double AijAij = 0;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      {
        double Aij =
          1.5 * (g_prm.P_plus[i] * n_plus[j] +
                 g_prm.P_plus[j] * n_plus[i] +
                 np_Pp * n_plus[i] * n_plus[j]) / r2_plus +
          1.5 * (g_prm.P_minus[i] * n_minus[j] +
                 g_prm.P_minus[j] * n_minus[i] +
                 nm_Pm * n_minus[i] * n_minus[j]) / r2_minus -
          3.0 * (np_Sp[i] * n_plus[j] + np_Sp[j] * n_plus[i]) / r3_plus -
          3.0 * (nm_Sm[i] * n_minus[j] + nm_Sm[j] * n_minus[i]) / r3_minus;
        if (i == j)
          Aij -= 1.5 * (np_Pp / r2_plus + nm_Pm / r2_minus);
        AijAij += Aij * Aij;
      }
  return AijAij;
}

__device__ void
d_nonlin (double x, double y, double z, const double U[10], double *val)
{
  double r_plus = sqrt ((x - g_prm.b) * (x - g_prm.b) + y * y + z * z);
  double r_minus = sqrt ((x + g_prm.b) * (x + g_prm.b) + y * y + z * z);
  double psi = 1. + 0.5 * g_prm.m_plus / r_plus
    + 0.5 * g_prm.m_minus / r_minus + U[D0];
  double psi2 = psi * psi, psi4 = psi2 * psi2, psi7 = psi * psi2 * psi4;
  *val = U[D11] + U[D22] + U[D33] + 0.125 * d_by_kk (x, y, z) / psi7;
}

__device__ void
d_lin (double x, double y, double z, const double dU[10], const double U[10],
       double *val)
{
  double r_plus = sqrt ((x - g_prm.b) * (x - g_prm.b) + y * y + z * z);
  double r_minus = sqrt ((x + g_prm.b) * (x + g_prm.b) + y * y + z * z);
  double psi = 1. + 0.5 * g_prm.m_plus / r_plus
    + 0.5 * g_prm.m_minus / r_minus + U[D0];
  double psi2 = psi * psi, psi4 = psi2 * psi2, psi8 = psi4 * psi4;
  *val = dU[D11] + dU[D22] + dU[D33]
    - 0.875 * d_by_kk (x, y, z) / psi8 * dU[D0];
}

__device__ double
d_fac (double al, double be)
{
  return sin (al) * sin (be) * sin (al) * sin (be) * sin (al) * sin (be);
}

//==========================================================================
// 1. F_of_v / J_times_dv（点值内核）
//==========================================================================

__global__ void
tp_f_of_v_kernel (int n1, int n2, int n3,
                  const double *v0, const double *v1, const double *v2,
                  const double *v3, const double *v11, const double *v12,
                  const double *v13, const double *v22, const double *v23,
                  const double *v33, double *F,
                  double *u0, double *u1, double *u2, double *u3,
                  double *u11, double *u12, double *u13, double *u22,
                  double *u23, double *u33)
{
  int idx = blockIdx.x * blockDim.x + threadIdx.x;
  int nt = n1 * n2 * n3;
  if (idx >= nt)
    return;

  int i = idx % n1;
  int j = (idx / n1) % n2;
  int k = idx / (n1 * n2);

  double al = TP_PIH * (2 * i + 1) / n1;
  double A = -cos (al);
  double be = TP_PIH * (2 * j + 1) / n2;
  double B = -cos (be);
  double phi = 2.0 * TP_PI * k / n3;
  double Am1 = A - 1;

  double U[10];
  U[D0] = Am1 * v0[idx];
  U[D1] = v0[idx] + Am1 * v1[idx];
  U[D2] = Am1 * v2[idx];
  U[D3] = Am1 * v3[idx];
  U[D11] = 2 * v1[idx] + Am1 * v11[idx];
  U[D12] = v2[idx] + Am1 * v12[idx];
  U[D13] = v3[idx] + Am1 * v13[idx];
  U[D22] = Am1 * v22[idx];
  U[D23] = Am1 * v23[idx];
  U[D33] = Am1 * v33[idx];

  double X, R, x, r, y, z;
  d_ab_to_xr (A, B, &X, &R, U);
  d_c_to_c (X, R, &x, &r, U);
  d_rx3_to_xyz (x, r, phi, &y, &z, U);

  double val;
  d_nonlin (x, y, z, U, &val);
  F[idx] = val * d_fac (al, be);

  u0[idx] = U[D0];
  u1[idx] = U[D1];
  u2[idx] = U[D2];
  u3[idx] = U[D3];
  u11[idx] = U[D11];
  u12[idx] = U[D12];
  u13[idx] = U[D13];
  u22[idx] = U[D22];
  u23[idx] = U[D23];
  u33[idx] = U[D33];
}

__global__ void
tp_jdv_kernel (int n1, int n2, int n3,
               const double *dv0, const double *dv1, const double *dv2,
               const double *dv3, const double *dv11, const double *dv12,
               const double *dv13, const double *dv22, const double *dv23,
               const double *dv33, double *Jdv,
               const double *u0, const double *u1, const double *u2,
               const double *u3, const double *u11, const double *u12,
               const double *u13, const double *u22, const double *u23,
               const double *u33)
{
  int idx = blockIdx.x * blockDim.x + threadIdx.x;
  int nt = n1 * n2 * n3;
  if (idx >= nt)
    return;

  int i = idx % n1;
  int j = (idx / n1) % n2;
  int k = idx / (n1 * n2);

  double al = TP_PIH * (2 * i + 1) / n1;
  double A = -cos (al);
  double be = TP_PIH * (2 * j + 1) / n2;
  double B = -cos (be);
  double phi = 2.0 * TP_PI * k / n3;
  double Am1 = A - 1;

  double dU[10];
  dU[D0] = Am1 * dv0[idx];
  dU[D1] = dv0[idx] + Am1 * dv1[idx];
  dU[D2] = Am1 * dv2[idx];
  dU[D3] = Am1 * dv3[idx];
  dU[D11] = 2 * dv1[idx] + Am1 * dv11[idx];
  dU[D12] = dv2[idx] + Am1 * dv12[idx];
  dU[D13] = dv3[idx] + Am1 * dv13[idx];
  dU[D22] = Am1 * dv22[idx];
  dU[D23] = Am1 * dv23[idx];
  dU[D33] = Am1 * dv33[idx];

  double U[10];
  U[D0] = u0[idx];
  U[D1] = u1[idx];
  U[D2] = u2[idx];
  U[D3] = u3[idx];
  U[D11] = u11[idx];
  U[D12] = u12[idx];
  U[D13] = u13[idx];
  U[D22] = u22[idx];
  U[D23] = u23[idx];
  U[D33] = u33[idx];

  double X, R, x, r, y, z;
  d_ab_to_xr (A, B, &X, &R, dU);
  d_c_to_c (X, R, &x, &r, dU);
  d_rx3_to_xyz (x, r, phi, &y, &z, dU);

  double val;
  d_lin (x, y, z, dU, U, &val);
  Jdv[idx] = val * d_fac (al, be);
}

//==========================================================================
// 2. JFD_times_dv 的 delta 版本（SetMatrix_JFD 用）
//==========================================================================

__device__ double
d_jfd_delta (int i, int j, int k, int ic, int jc, int kc,
             int n1, int n2, int n3, const double *u0, const double *u1,
             const double *u2, const double *u3, const double *u11,
             const double *u12, const double *u13, const double *u22,
             const double *u23, const double *u33)
{
  if (k < 0)
    k = k + n3;
  if (k >= n3)
    k = k - n3;

  double ha = TP_PI / n1;
  double al = ha * (i + 0.5);
  double A = -cos (al);
  double ga = 1 / ha, ga2 = ga * ga;

  double hb = TP_PI / n2;
  double be = hb * (j + 0.5);
  double B = -cos (be);
  double gb = 1 / hb, gb2 = gb * gb;
  double gagb = ga * gb;

  double hp = 2 * TP_PI / n3;
  double phi = hp * j;                 // 与 CPU 源码一致（hp*j，仅影响预条件子）
  double gp = 1 / hp, gp2 = gp * gp;
  double gagp = ga * gp, gbgp = gb * gp;

  double sin_al = sin (al), sin_be = sin (be);
  double sin_al_i1 = 1 / sin_al, sin_be_i1 = 1 / sin_be;
  double sin_al_i2 = sin_al_i1 * sin_al_i1;
  double sin_be_i2 = sin_be_i1 * sin_be_i1;
  double sin_al_i3 = sin_al_i1 * sin_al_i2;
  double sin_be_i3 = sin_be_i1 * sin_be_i2;
  double cos_al = -A, cos_be = -B;

  int col = ic + n1 * (jc + n2 * kc);

  int iccc = d_index (i, j, k, n1, n2, n3);
  int ipcc = d_index (i + 1, j, k, n1, n2, n3);
  int imcc = d_index (i - 1, j, k, n1, n2, n3);
  int icpc = d_index (i, j + 1, k, n1, n2, n3);
  int icmc = d_index (i, j - 1, k, n1, n2, n3);
  int iccp = d_index (i, j, k + 1, n1, n2, n3);
  int iccm = d_index (i, j, k - 1, n1, n2, n3);
  int icpp = d_index (i, j + 1, k + 1, n1, n2, n3);
  int icmp = d_index (i, j - 1, k + 1, n1, n2, n3);
  int icpm = d_index (i, j + 1, k - 1, n1, n2, n3);
  int icmm = d_index (i, j - 1, k - 1, n1, n2, n3);
  int ipcp = d_index (i + 1, j, k + 1, n1, n2, n3);
  int imcp = d_index (i - 1, j, k + 1, n1, n2, n3);
  int ipcm = d_index (i + 1, j, k - 1, n1, n2, n3);
  int imcm = d_index (i - 1, j, k - 1, n1, n2, n3);
  int ippc = d_index (i + 1, j + 1, k, n1, n2, n3);
  int impc = d_index (i - 1, j + 1, k, n1, n2, n3);
  int ipmc = d_index (i + 1, j - 1, k, n1, n2, n3);
  int immc = d_index (i - 1, j - 1, k, n1, n2, n3);

#define TP_Delta(p) ((p) == col ? 1.0 : 0.0)
  double dV0 = TP_Delta (iccc);
  double dV1 = 0.5 * ga * (TP_Delta (ipcc) - TP_Delta (imcc));
  double dV2 = 0.5 * gb * (TP_Delta (icpc) - TP_Delta (icmc));
  double dV3 = 0.5 * gp * (TP_Delta (iccp) - TP_Delta (iccm));
  double dV11 = ga2 * (TP_Delta (ipcc) + TP_Delta (imcc) - 2 * TP_Delta (iccc));
  double dV22 = gb2 * (TP_Delta (icpc) + TP_Delta (icmc) - 2 * TP_Delta (iccc));
  double dV33 = gp2 * (TP_Delta (iccp) + TP_Delta (iccm) - 2 * TP_Delta (iccc));
  double dV12 = 0.25 * gagb * (TP_Delta (ippc) - TP_Delta (ipmc)
                               + TP_Delta (immc) - TP_Delta (impc));
  double dV13 = 0.25 * gagp * (TP_Delta (ipcp) - TP_Delta (imcp)
                               + TP_Delta (imcm) - TP_Delta (ipcm));
  double dV23 = 0.25 * gbgp * (TP_Delta (icpp) - TP_Delta (icpm)
                               + TP_Delta (icmm) - TP_Delta (icmp));
#undef TP_Delta

  dV11 = sin_al_i3 * (sin_al * dV11 - cos_al * dV1);
  dV12 = sin_al_i1 * sin_be_i1 * dV12;
  dV13 = sin_al_i1 * dV13;
  dV22 = sin_be_i3 * (sin_be * dV22 - cos_be * dV2);
  dV23 = sin_be_i1 * dV23;
  dV1 = sin_al_i1 * dV1;
  dV2 = sin_be_i1 * dV2;

  double Am1 = A - 1;
  double dU[10];
  dU[D0] = Am1 * dV0;
  dU[D1] = dV0 + Am1 * dV1;
  dU[D2] = Am1 * dV2;
  dU[D3] = Am1 * dV3;
  dU[D11] = 2 * dV1 + Am1 * dV11;
  dU[D12] = dV2 + Am1 * dV12;
  dU[D13] = dV3 + Am1 * dV13;
  dU[D22] = Am1 * dV22;
  dU[D23] = Am1 * dV23;
  dU[D33] = Am1 * dV33;

  double U[10];
  U[D0] = u0[iccc];
  U[D1] = u1[iccc];
  U[D2] = u2[iccc];
  U[D3] = u3[iccc];
  U[D11] = u11[iccc];
  U[D12] = u12[iccc];
  U[D13] = u13[iccc];
  U[D22] = u22[iccc];
  U[D23] = u23[iccc];
  U[D33] = u33[iccc];

  double X, R, x, r, y, z;
  d_ab_to_xr (A, B, &X, &R, dU);
  d_c_to_c (X, R, &x, &r, dU);
  d_rx3_to_xyz (x, r, phi, &y, &z, dU);

  double val;
  d_lin (x, y, z, dU, U, &val);
  return val * d_fac (al, be);
}

__global__ void
tp_set_jfd_kernel (int n1, int n2, int n3,
                   const double *u0, const double *u1, const double *u2,
                   const double *u3, const double *u11, const double *u12,
                   const double *u13, const double *u22, const double *u23,
                   const double *u33, int *ncols, int *cols, double *JFD)
{
  int row = blockIdx.x * blockDim.x + threadIdx.x;
  int nt = n1 * n2 * n3;
  if (row >= nt)
    return;

  int i = row % n1;
  int j = (row / n1) % n2;
  int k = row / (n1 * n2);

  int N1 = n1 - 1, N2 = n2 - 1;
  int i_0 = i - 1 < 0 ? 0 : i - 1;
  int i_1 = i + 1 > N1 ? N1 : i + 1;
  int j_0 = j - 1 < 0 ? 0 : j - 1;
  int j_1 = j + 1 > N2 ? N2 : j + 1;

  int cnt = 0;
  for (int ic = i_0; ic <= i_1; ic++)
    for (int jc = j_0; jc <= j_1; jc++)
      for (int kk = k - 1; kk <= k + 1; kk++)
        {
          int kc = kk;
          if (kc < 0)
            kc += n3;
          if (kc >= n3)
            kc -= n3;
          double val = d_jfd_delta (i, j, k, ic, jc, kc, n1, n2, n3,
                                    u0, u1, u2, u3, u11, u12, u13, u22,
                                    u23, u33);
          if (val != 0.0)
            {
              int m = cnt++;
              cols[row * TP_STEN + m] = ic + n1 * (jc + n2 * kc);
              JFD[row * TP_STEN + m] = val;
            }
        }
  ncols[row] = cnt;
}

//==========================================================================
// 3. 谱导数（三角函数表 + 按输出元素并行；求和顺序与 CPU 一致）
//==========================================================================

// A 方向：线 (k,j)，d0 → d1,d11
__global__ void
tp_deriv_A_kernel (int n1, int n2, int n3, const double *tab0,
                   const double *tab1, double *d0, double *d1, double *d11)
{
  int line = blockIdx.x;
  if (line >= n2 * n3)
    return;
  int k = line / n2;
  int j = line % n2;
  int tid = threadIdx.x;

  __shared__ double s_p[TP_MAX_N], s_dp[TP_MAX_N], s_d2p[TP_MAX_N];
  __shared__ double s_c[TP_MAX_N];

  for (int i = tid; i < n1; i += blockDim.x)
    s_p[i] = d0[i + n1 * (j + n2 * k)];
  __syncthreads ();

  // chebft0：out[j] = Σ_k tab0[j*n1+k] * p[k]
  for (int i = tid; i < n1; i += blockDim.x)
    {
      double sum = 0.0;
      for (int q = 0; q < n1; q++)
        sum += tab0[i * n1 + q] * s_p[q];
      s_c[i] = sum;
    }
  __syncthreads ();
  for (int i = tid; i < n1; i += blockDim.x)
    s_p[i] = s_c[i];
  __syncthreads ();

  // chder ×2（O(n) 递推，单线程足够）
  if (tid == 0)
    {
      s_dp[n1] = 0.0;
      s_dp[n1 - 1] = 0.0;
      for (int q = n1 - 2; q >= 0; q--)
        s_dp[q] = s_dp[q + 2] + 2 * (q + 1) * s_p[q + 1];

      s_d2p[n1] = 0.0;
      s_d2p[n1 - 1] = 0.0;
      for (int q = n1 - 2; q >= 0; q--)
        s_d2p[q] = s_d2p[q + 2] + 2 * (q + 1) * s_dp[q + 1];
    }
  __syncthreads ();

  // chebft1 ×2：out[j] = -0.5*in[0] + Σ_k tab1[j*n1+k]*in[k]
  for (int i = tid; i < n1; i += blockDim.x)
    {
      double sum = -0.5 * s_dp[0];
      for (int q = 0; q < n1; q++)
        sum += tab1[i * n1 + q] * s_dp[q];
      s_c[i] = sum;
    }
  __syncthreads ();
  for (int i = tid; i < n1; i += blockDim.x)
    s_dp[i] = s_c[i];
  __syncthreads ();

  for (int i = tid; i < n1; i += blockDim.x)
    {
      double sum = -0.5 * s_d2p[0];
      for (int q = 0; q < n1; q++)
        sum += tab1[i * n1 + q] * s_d2p[q];
      s_c[i] = sum;
    }
  __syncthreads ();
  for (int i = tid; i < n1; i += blockDim.x)
    s_d2p[i] = s_c[i];
  __syncthreads ();

  for (int i = tid; i < n1; i += blockDim.x)
    {
      int idx = i + n1 * (j + n2 * k);
      d1[idx] = s_dp[i];
      d11[idx] = s_d2p[i];
    }
}

// B 方向：线 (k,i)，d0,d1 → d2,d22,d12
__global__ void
tp_deriv_B_kernel (int n1, int n2, int n3, const double *tab0,
                   const double *tab1, double *d0, double *d1, double *d2,
                   double *d22, double *d12)
{
  int line = blockIdx.x;
  if (line >= n1 * n3)
    return;
  int k = line / n1;
  int i = line % n1;
  int tid = threadIdx.x;

  __shared__ double s_p[TP_MAX_N], s_q[TP_MAX_N], s_dp[TP_MAX_N];
  __shared__ double s_d2p[TP_MAX_N], s_dq[TP_MAX_N], s_c[TP_MAX_N];

  for (int j = tid; j < n2; j += blockDim.x)
    {
      int idx = i + n1 * (j + n2 * k);
      s_p[j] = d0[idx];
      s_q[j] = d1[idx];
    }
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      double sum = 0.0;
      for (int q = 0; q < n2; q++)
        sum += tab0[j * n2 + q] * s_p[q];
      s_c[j] = sum;
    }
  __syncthreads ();
  for (int j = tid; j < n2; j += blockDim.x)
    s_p[j] = s_c[j];
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      double sum = 0.0;
      for (int q = 0; q < n2; q++)
        sum += tab0[j * n2 + q] * s_q[q];
      s_c[j] = sum;
    }
  __syncthreads ();
  for (int j = tid; j < n2; j += blockDim.x)
    s_q[j] = s_c[j];
  __syncthreads ();

  if (tid == 0)
    {
      s_dp[n2] = 0.0;
      s_dp[n2 - 1] = 0.0;
      for (int q = n2 - 2; q >= 0; q--)
        s_dp[q] = s_dp[q + 2] + 2 * (q + 1) * s_p[q + 1];

      s_d2p[n2] = 0.0;
      s_d2p[n2 - 1] = 0.0;
      for (int q = n2 - 2; q >= 0; q--)
        s_d2p[q] = s_d2p[q + 2] + 2 * (q + 1) * s_dp[q + 1];

      s_dq[n2] = 0.0;
      s_dq[n2 - 1] = 0.0;
      for (int q = n2 - 2; q >= 0; q--)
        s_dq[q] = s_dq[q + 2] + 2 * (q + 1) * s_q[q + 1];
    }
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      double sum = -0.5 * s_dp[0];
      for (int q = 0; q < n2; q++)
        sum += tab1[j * n2 + q] * s_dp[q];
      s_c[j] = sum;
    }
  __syncthreads ();
  for (int j = tid; j < n2; j += blockDim.x)
    s_dp[j] = s_c[j];
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      double sum = -0.5 * s_d2p[0];
      for (int q = 0; q < n2; q++)
        sum += tab1[j * n2 + q] * s_d2p[q];
      s_c[j] = sum;
    }
  __syncthreads ();
  for (int j = tid; j < n2; j += blockDim.x)
    s_d2p[j] = s_c[j];
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      double sum = -0.5 * s_dq[0];
      for (int q = 0; q < n2; q++)
        sum += tab1[j * n2 + q] * s_q[q];
      s_c[j] = sum;
    }
  __syncthreads ();
  for (int j = tid; j < n2; j += blockDim.x)
    s_dq[j] = s_c[j];
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      int idx = i + n1 * (j + n2 * k);
      d2[idx] = s_dp[j];
      d22[idx] = s_d2p[j];
      d12[idx] = s_dq[j];
    }
}

// phi 方向：线 (i,j)，d0,d1,d2 → d3,d33,d13,d23
__global__ void
tp_deriv_P_kernel (int n1, int n2, int n3, const double *tabCf,
                   const double *tabSf, const double *tabC,
                   const double *tabS, double *d0, double *d1, double *d2,
                   double *d3, double *d33, double *d13, double *d23)
{
  int line = blockIdx.x;
  if (line >= n1 * n2)
    return;
  int i = line / n2;
  int j = line % n2;
  int tid = threadIdx.x;
  int M = n3 / 2;

  __shared__ double s_p[TP_MAX_N], s_q[TP_MAX_N], s_r[TP_MAX_N];
  __shared__ double s_dp[TP_MAX_N], s_d2p[TP_MAX_N], s_dq[TP_MAX_N];
  __shared__ double s_dr[TP_MAX_N];
  __shared__ double s_a[TP_MAX_N / 2 + 2], s_b[TP_MAX_N / 2 + 2];

  for (int k = tid; k < n3; k += blockDim.x)
    {
      int idx = i + n1 * (j + n2 * k);
      s_p[k] = d0[idx];
      s_q[k] = d1[idx];
      s_r[k] = d2[idx];
    }
  __syncthreads ();

  // 对 p/q/r 各做一遍：fourft0 → fourder(2) → fourft1
  // fourft0: a[l] = Σ_k tabCf[l*n3+k]*u[k]（l=0..M），b[l] 用 tabSf（1<=l<M）
  // fourft1: u[k] = 0.5(a[0]+a[M]*iy) + Σ_{l=1..M-1} a[l]*tabC[l*n3+k]+b[l]*tabS[l*n3+k]
#define TP_FFT_LINE(su, sdu)                                                  \
  do                                                                          \
    {                                                                         \
      for (int l = tid; l <= M; l += blockDim.x)                              \
        {                                                                     \
          double acc = 0.0;                                                   \
          for (int q = 0; q < n3; q++)                                        \
            acc += tabCf[l * n3 + q] * su[q];                                 \
          s_a[l] = acc;                                                       \
          if (l > 0 && l < M)                                                 \
            {                                                                 \
              double accb = 0.0;                                              \
              for (int q = 0; q < n3; q++)                                    \
                accb += tabSf[l * n3 + q] * su[q];                            \
              s_b[l] = accb;                                                  \
            }                                                                 \
        }                                                                     \
      __syncthreads ();                                                        \
      if (tid == 0)                                                           \
        {                                                                     \
          su[0] = s_a[0];                                                     \
          su[M] = s_a[M];                                                     \
          for (int l = 1; l < M; l++)                                         \
            {                                                                 \
              su[l] = s_a[l];                                                 \
              su[l + M] = s_b[l];                                             \
            }                                                                 \
        }                                                                     \
      __syncthreads ();                                                        \
    }                                                                         \
  while (0)

  // fourder / fourder2（elementwise）
#define TP_FOURDER(su, sdu)                                                   \
  do                                                                          \
    {                                                                         \
      if (tid == 0)                                                           \
        {                                                                     \
          sdu[0] = 0.;                                                        \
          sdu[M] = 0.;                                                        \
          for (int l = 1; l < M; l++)                                         \
            {                                                                 \
              sdu[l] = su[l + M] * l;                                         \
              sdu[l + M] = -su[l] * l;                                        \
            }                                                                 \
        }                                                                     \
      __syncthreads ();                                                        \
    }                                                                         \
  while (0)

#define TP_FOURDER2(su, sdu)                                                  \
  do                                                                          \
    {                                                                         \
      if (tid == 0)                                                           \
        {                                                                     \
          sdu[0] = 0.;                                                        \
          for (int l = 1; l <= M; l++)                                        \
            {                                                                 \
              int l2 = l * l;                                                 \
              sdu[l] = -su[l] * l2;                                           \
              if (l < M)                                                      \
                sdu[l + M] = -su[l + M] * l2;                                 \
            }                                                                 \
        }                                                                     \
      __syncthreads ();                                                        \
    }                                                                         \
  while (0)

#define TP_FFT_INV(su)                                                        \
  do                                                                          \
    {                                                                         \
      for (int k = tid; k < n3; k += blockDim.x)                              \
        {                                                                     \
          double iy = (k % 2 == 0) ? 1.0 : -1.0;                              \
          double acc = 0.5 * (su[0] + su[M] * iy);                            \
          for (int l = 1; l < M; l++)                                         \
            acc += su[l] * tabC[l * n3 + k] + su[l + M] * tabS[l * n3 + k];   \
          s_a[k] = acc;                                                       \
        }                                                                     \
      __syncthreads ();                                                        \
      for (int k = tid; k < n3; k += blockDim.x)                              \
        su[k] = s_a[k];                                                       \
      __syncthreads ();                                                        \
    }                                                                         \
  while (0)

  TP_FFT_LINE (s_p, s_dp);
  TP_FOURDER (s_p, s_dp);
  TP_FOURDER2 (s_p, s_d2p);
  TP_FFT_INV (s_dp);
  TP_FFT_INV (s_d2p);

  TP_FFT_LINE (s_q, s_dq);
  TP_FOURDER (s_q, s_dq);
  TP_FFT_INV (s_dq);

  TP_FFT_LINE (s_r, s_dr);
  TP_FOURDER (s_r, s_dr);
  TP_FFT_INV (s_dr);

#undef TP_FFT_LINE
#undef TP_FOURDER
#undef TP_FOURDER2
#undef TP_FFT_INV

  for (int k = tid; k < n3; k += blockDim.x)
    {
      int idx = i + n1 * (j + n2 * k);
      d3[idx] = s_dp[k];
      d33[idx] = s_d2p[k];
      d13[idx] = s_dq[k];
      d23[idx] = s_dr[k];
    }
}

//==========================================================================
// 4. SSOR 线松弛：预计算 + 快速 sweep
//    预计算（每个 JFD 一次）：从 CSR 提取 tridiag 的 L/U/D 与 off 列表
//    sweep：b = rhs - Σ off·dv[col]（m 升序，与 CPU 一致）+ 前后代（除法保留）
//==========================================================================

// be 线预计算：线 = (i,k)，沿 j
// off 数组按 [m][点] 主序存放（相邻线程读取连续，coalesced）
__global__ void
tp_prep_be_kernel (int n1, int n2, int n3, const int *ncols,
                   const int *cols, const double *JFD,
                   double *L, double *U, double *D, double *Dinv,
                   int *offcol, double *offval, int *offcnt, int *IcArr)
{
  int line = blockIdx.x;               // line = i + n1*k
  if (line >= n1 * n3)
    return;
  int i = line % n1;
  int k = line / n1;
  int tid = threadIdx.x;
  long npt = (long) n1 * n3 * n2;

  __shared__ double s_diag[TP_MAX_N], s_e[TP_MAX_N], s_f[TP_MAX_N];
  __shared__ double s_l[TP_MAX_N], s_u[TP_MAX_N], s_d[TP_MAX_N];

  for (int j = tid; j < n2; j += blockDim.x)
    {
      if (j < n2 - 1)
        s_diag[j] = s_e[j] = s_f[j] = 0;
      s_diag[n2 - 1] = 0;

      int Ip = d_index (i, j + 1, k, n1, n2, n3);
      int Ic = d_index (i, j, k, n1, n2, n3);
      int Im = d_index (i, j - 1, k, n1, n2, n3);
      int cnt = 0;
      long o = (long) line * n2 + j;
      for (int m = 0; m < ncols[Ic]; m++)
        {
          int col = cols[Ic * TP_STEN + m];
          double val = JFD[Ic * TP_STEN + m];
          if (col != Ip && col != Ic && col != Im)
            {
              offval[cnt * npt + o] = val;
              offcol[cnt * npt + o] = col;
              cnt++;
            }
          else
            {
              if (col == Im && j > 0)
                s_f[j - 1] = val;
              if (col == Ic)
                s_diag[j] = val;
              if (col == Ip && j < n2 - 1)
                s_e[j] = val;
            }
        }
      offcnt[o] = cnt;
      IcArr[o] = Ic;
    }
  __syncthreads ();

  if (tid == 0)
    {
      s_d[0] = s_diag[0];
      s_u[0] = s_e[0];
      for (int q = 0; q < n2 - 2; q++)
        {
          s_l[q] = s_f[q] / s_d[q];
          s_d[q + 1] = s_diag[q + 1] - s_l[q] * s_u[q];
          s_u[q + 1] = s_e[q + 1];
        }
      s_l[n2 - 2] = s_f[n2 - 2] / s_d[n2 - 2];
      s_d[n2 - 1] = s_diag[n2 - 1] - s_l[n2 - 2] * s_u[n2 - 2];
    }
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    {
      long o = (long) line * n2 + j;
      L[o] = (j > 0) ? s_l[j - 1] : 0.0;
      U[o] = s_u[j];
      D[o] = s_d[j];
      Dinv[o] = 1.0 / s_d[j];          // TP_FAST=1 时 sweep 用（不影响 D）
    }
}

// al 线预计算：线 = (j,k)，沿 i
__global__ void
tp_prep_al_kernel (int n1, int n2, int n3, const int *ncols,
                   const int *cols, const double *JFD,
                   double *L, double *U, double *D, double *Dinv,
                   int *offcol, double *offval, int *offcnt, int *IcArr)
{
  int line = blockIdx.x;               // line = j + n2*k
  if (line >= n2 * n3)
    return;
  int j = line % n2;
  int k = line / n2;
  int tid = threadIdx.x;
  long npt = (long) n2 * n3 * n1;

  __shared__ double s_diag[TP_MAX_N], s_e[TP_MAX_N], s_f[TP_MAX_N];
  __shared__ double s_l[TP_MAX_N], s_u[TP_MAX_N], s_d[TP_MAX_N];

  for (int i = tid; i < n1; i += blockDim.x)
    {
      if (i < n1 - 1)
        s_diag[i] = s_e[i] = s_f[i] = 0;
      s_diag[n1 - 1] = 0;

      int Ip = d_index (i + 1, j, k, n1, n2, n3);
      int Ic = d_index (i, j, k, n1, n2, n3);
      int Im = d_index (i - 1, j, k, n1, n2, n3);
      int cnt = 0;
      long o = (long) line * n1 + i;
      for (int m = 0; m < ncols[Ic]; m++)
        {
          int col = cols[Ic * TP_STEN + m];
          double val = JFD[Ic * TP_STEN + m];
          if (col != Ip && col != Ic && col != Im)
            {
              offval[cnt * npt + o] = val;
              offcol[cnt * npt + o] = col;
              cnt++;
            }
          else
            {
              if (col == Im && i > 0)
                s_f[i - 1] = val;
              if (col == Ic)
                s_diag[i] = val;
              if (col == Ip && i < n1 - 1)
                s_e[i] = val;
            }
        }
      offcnt[o] = cnt;
      IcArr[o] = Ic;
    }
  __syncthreads ();

  if (tid == 0)
    {
      s_d[0] = s_diag[0];
      s_u[0] = s_e[0];
      for (int q = 0; q < n1 - 2; q++)
        {
          s_l[q] = s_f[q] / s_d[q];
          s_d[q + 1] = s_diag[q + 1] - s_l[q] * s_u[q];
          s_u[q + 1] = s_e[q + 1];
        }
      s_l[n1 - 2] = s_f[n1 - 2] / s_d[n1 - 2];
      s_d[n1 - 1] = s_diag[n1 - 1] - s_l[n1 - 2] * s_u[n1 - 2];
    }
  __syncthreads ();

  for (int i = tid; i < n1; i += blockDim.x)
    {
      long o = (long) line * n1 + i;
      L[o] = (i > 0) ? s_l[i - 1] : 0.0;
      U[o] = s_u[i];
      D[o] = s_d[i];
      Dinv[o] = 1.0 / s_d[i];
    }
}

// be 快速 sweep：b = rhs[Ic] - Σ off·dv[col]，前后代（保留除法）
// shared 区按实际线长动态分配（7×n2×8B，n=50 时约 2.8KB）：若静态按
// TP_MAX_N=512 分配会占 28KB/块，把每 SM 驻留块数从 8 压到 3，反而变慢；
// 三对角因子随荷载一并载入 shared，前后代是单线程依赖链，逐元素读
// 全局内存会吃满延迟 | dynamic shared sized to the actual line length;
// the tridiagonal factors are staged into shared memory so the
// single-thread substitution avoids per-element global reads
__global__ void
tp_relax_be_fast_kernel (int n1, int n2, int n3, int k_base, int i_base,
                         int nk, int ni, const int *offcol,
                         const double *offval, const int *offcnt,
                         const int *IcArr, const double *L, const double *U,
                         const double *D, const double *Dinv, int use_fast,
                         const double *rhs, double *dv)
{
  int line = blockIdx.x;
  if (line >= nk * ni)
    return;
  int ik = line / ni;
  int ii = line % ni;
  int k = k_base + 2 * ik;
  int i = i_base + 2 * ii;
  int tid = threadIdx.x;
  int li = i + n1 * k;                 // 与预计算的线编号一致

  extern __shared__ double s_buf[];
  double *s_b = s_buf, *s_x = s_buf + n2, *s_y = s_buf + 2 * n2;
  double *s_L = s_buf + 3 * n2, *s_U = s_buf + 4 * n2;
  double *s_D = s_buf + 5 * n2, *s_Dinv = s_buf + 6 * n2;
  long npt = (long) n1 * n3 * n2;

  for (int j = tid; j < n2; j += blockDim.x)
    {
      long o = (long) li * n2 + j;
      double bj = rhs[IcArr[o]];
      int cnt = offcnt[o];
      for (int m = 0; m < cnt; m++)
        bj -= offval[m * npt + o] * dv[offcol[m * npt + o]];
      s_b[j] = bj;
      s_L[j] = L[o];
      s_U[j] = U[o];
      s_D[j] = D[o];
      if (use_fast)
        s_Dinv[j] = Dinv[o];
    }
  __syncthreads ();

  if (tid == 0)
    {
      // y[0]=b[0]; y[j]=b[j]-L[j]*y[j-1]；x[n-1]=y[n-1]/D；x[j]=(y[j]-U[j]*x[j+1])/D
      s_y[0] = s_b[0];
      for (int q = 1; q < n2; q++)
        s_y[q] = s_b[q] - s_L[q] * s_y[q - 1];
      if (use_fast)
        {
          // TP_FAST=1：预计算倒数，除法→乘法（末位与除法版不同）
          s_x[n2 - 1] = s_y[n2 - 1] * s_Dinv[n2 - 1];
          for (int q = n2 - 2; q >= 0; q--)
            s_x[q] = (s_y[q] - s_U[q] * s_x[q + 1]) * s_Dinv[q];
        }
      else
        {
          s_x[n2 - 1] = s_y[n2 - 1] / s_D[n2 - 1];
          for (int q = n2 - 2; q >= 0; q--)
            s_x[q] = (s_y[q] - s_U[q] * s_x[q + 1]) / s_D[q];
        }
    }
  __syncthreads ();

  for (int j = tid; j < n2; j += blockDim.x)
    dv[IcArr[(long) li * n2 + j]] = s_x[j];
}

// al 快速 sweep：线 = (j,k)，沿 i（L/U/D 同样先载入 shared，理由同 be 版）
__global__ void
tp_relax_al_fast_kernel (int n1, int n2, int n3, int k_base, int j_base,
                         int nk, int nj, const int *offcol,
                         const double *offval, const int *offcnt,
                         const int *IcArr, const double *L, const double *U,
                         const double *D, const double *Dinv, int use_fast,
                         const double *rhs, double *dv)
{
  int line = blockIdx.x;
  if (line >= nk * nj)
    return;
  int ik = line / nj;
  int jj = line % nj;
  int k = k_base + 2 * ik;
  int j = j_base + 2 * jj;
  int tid = threadIdx.x;
  int li = j + n2 * k;

  extern __shared__ double s_buf[];    // 7×n1×8B，按实际线长分配
  double *s_b = s_buf, *s_x = s_buf + n1, *s_y = s_buf + 2 * n1;
  double *s_L = s_buf + 3 * n1, *s_U = s_buf + 4 * n1;
  double *s_D = s_buf + 5 * n1, *s_Dinv = s_buf + 6 * n1;
  long npt = (long) n2 * n3 * n1;

  for (int i = tid; i < n1; i += blockDim.x)
    {
      long o = (long) li * n1 + i;
      double bi = rhs[IcArr[o]];
      int cnt = offcnt[o];
      for (int m = 0; m < cnt; m++)
        bi -= offval[m * npt + o] * dv[offcol[m * npt + o]];
      s_b[i] = bi;
      s_L[i] = L[o];
      s_U[i] = U[o];
      s_D[i] = D[o];
      if (use_fast)
        s_Dinv[i] = Dinv[o];
    }
  __syncthreads ();

  if (tid == 0)
    {
      s_y[0] = s_b[0];
      for (int q = 1; q < n1; q++)
        s_y[q] = s_b[q] - s_L[q] * s_y[q - 1];
      if (use_fast)
        {
          s_x[n1 - 1] = s_y[n1 - 1] * s_Dinv[n1 - 1];
          for (int q = n1 - 2; q >= 0; q--)
            s_x[q] = (s_y[q] - s_U[q] * s_x[q + 1]) * s_Dinv[q];
        }
      else
        {
          s_x[n1 - 1] = s_y[n1 - 1] / s_D[n1 - 1];
          for (int q = n1 - 2; q >= 0; q--)
            s_x[q] = (s_y[q] - s_U[q] * s_x[q + 1]) / s_D[q];
        }
    }
  __syncthreads ();

  for (int i = tid; i < n1; i += blockDim.x)
    dv[IcArr[(long) li * n1 + i]] = s_x[i];
}

// 一次完整 sweep 的 8 个阶段（与 relax() 的重排一致）
// be 线沿 j（长度 n2）、al 线沿 i（长度 n1）：动态 shared = 7×线长×8B
static void
tp_launch_sweep (TPDevCtx * c, double *dv, const double *rhs)
{
  const int n1 = c->n1, n2 = c->n2, n3 = c->n3;
  const int uf = c->fast;
  const int sh_be = 7 * n2 * (int) sizeof (double);
  const int sh_al = 7 * n1 * (int) sizeof (double);
  const int n_even_k = (n3 + 1) / 2;
  const int n_odd_k = n3 / 2;

  // ===== 偶 k 平面 =====
  {
    int n_ei = (n1 - 1) / 2;
    tp_relax_be_fast_kernel <<< n_even_k * n_ei, 64, sh_be, c->stream >>>
      (n1, n2, n3, 0, 2, n_even_k, n_ei, c->be_offcol, c->be_offval,
       c->be_offcnt, c->be_Ic, c->be_L, c->be_U, c->be_D, c->be_Dinv, uf,
       rhs, dv);
  }
  {
    int n_oi = n1 / 2;
    tp_relax_be_fast_kernel <<< n_even_k * n_oi, 64, sh_be, c->stream >>>
      (n1, n2, n3, 0, 1, n_even_k, n_oi, c->be_offcol, c->be_offval,
       c->be_offcnt, c->be_Ic, c->be_L, c->be_U, c->be_D, c->be_Dinv, uf,
       rhs, dv);
  }
  {
    int n_oj = n2 / 2;
    tp_relax_al_fast_kernel <<< n_even_k * n_oj, 64, sh_al, c->stream >>>
      (n1, n2, n3, 0, 1, n_even_k, n_oj, c->al_offcol, c->al_offval,
       c->al_offcnt, c->al_Ic, c->al_L, c->al_U, c->al_D, c->al_Dinv, uf,
       rhs, dv);
  }
  {
    int n_ej = (n2 + 1) / 2;
    tp_relax_al_fast_kernel <<< n_even_k * n_ej, 64, sh_al, c->stream >>>
      (n1, n2, n3, 0, 0, n_even_k, n_ej, c->al_offcol, c->al_offval,
       c->al_offcnt, c->al_Ic, c->al_L, c->al_U, c->al_D, c->al_Dinv, uf,
       rhs, dv);
  }
  // ===== 奇 k 平面 =====
  {
    int n_ei = (n1 + 1) / 2;
    tp_relax_be_fast_kernel <<< n_odd_k * n_ei, 64, sh_be, c->stream >>>
      (n1, n2, n3, 1, 0, n_odd_k, n_ei, c->be_offcol, c->be_offval,
       c->be_offcnt, c->be_Ic, c->be_L, c->be_U, c->be_D, c->be_Dinv, uf,
       rhs, dv);
  }
  {
    int n_oi = n1 / 2;
    tp_relax_be_fast_kernel <<< n_odd_k * n_oi, 64, sh_be, c->stream >>>
      (n1, n2, n3, 1, 1, n_odd_k, n_oi, c->be_offcol, c->be_offval,
       c->be_offcnt, c->be_Ic, c->be_L, c->be_U, c->be_D, c->be_Dinv, uf,
       rhs, dv);
  }
  {
    int n_oj = n2 / 2;
    tp_relax_al_fast_kernel <<< n_odd_k * n_oj, 64, sh_al, c->stream >>>
      (n1, n2, n3, 1, 1, n_odd_k, n_oj, c->al_offcol, c->al_offval,
       c->al_offcnt, c->al_Ic, c->al_L, c->al_U, c->al_D, c->al_Dinv, uf,
       rhs, dv);
  }
  {
    int n_ej = (n2 + 1) / 2;
    tp_relax_al_fast_kernel <<< n_odd_k * n_ej, 64, sh_al, c->stream >>>
      (n1, n2, n3, 1, 0, n_odd_k, n_ej, c->al_offcol, c->al_offval,
       c->al_offcnt, c->al_Ic, c->al_L, c->al_U, c->al_D, c->al_Dinv, uf,
       rhs, dv);
  }
}

//==========================================================================
// 5. 向量运算与归约
//==========================================================================

__global__ void
tp_zero_kernel (double *x, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    x[i] = 0.0;
}

__global__ void
tp_vsub_kernel (double *v, const double *dv, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    v[i] -= dv[i];
}

__global__ void
tp_rsub_kernel (const double *F, double *r, double *rt, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    {
      r[i] = F[i] - r[i];
      rt[i] = r[i];
    }
}

__global__ void
tp_update_p_kernel (const double *r, double *p, const double *vv,
                    double beta, double omega, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    p[i] = r[i] + beta * (p[i] - omega * vv[i]);
}

__global__ void
tp_update_s_kernel (const double *r, const double *vv, double alpha,
                    double *s, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    s[i] = r[i] - alpha * vv[i];
}

__global__ void
tp_update_dv_r_kernel (double alpha, const double *ph, double omega,
                       const double *sh, double *dv, const double *s,
                       const double *t, double *r, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    {
      dv[i] += alpha * ph[i] + omega * sh[i];
      r[i] = s[i] - omega * t[i];
    }
}

__global__ void
tp_dot_partial_kernel (const double *a, const double *b, int n, double *part)
{
  __shared__ double sm[256];
  int tid = threadIdx.x;
  double acc = 0;
  for (int i = blockIdx.x * blockDim.x + tid; i < n;
       i += gridDim.x * blockDim.x)
    acc += a[i] * b[i];
  sm[tid] = acc;
  __syncthreads ();
  for (int h = 128; h > 0; h >>= 1)
    {
      if (tid < h)
        sm[tid] += sm[tid + h];
      __syncthreads ();
    }
  if (tid == 0)
    part[blockIdx.x] = sm[0];
}

__global__ void
tp_dot_final_kernel (const double *part, int nb, double *out)
{
  __shared__ double sm[256];
  int tid = threadIdx.x;
  double acc = 0;
  for (int i = tid; i < nb; i += blockDim.x)
    acc += part[i];
  sm[tid] = acc;
  __syncthreads ();
  for (int h = 128; h > 0; h >>= 1)
    {
      if (tid < h)
        sm[tid] += sm[tid + h];
      __syncthreads ();
    }
  if (tid == 0)
    out[0] = sm[0];
}

/* inf 归约的合并步：对各 block 的局部最大取 max（不是求和；
   max 精确结合，与主机版 norm_inf 逐位相同）| final step of the
   inf reduction: max over the per-block maxima (max is exact and
   associative, bit-identical to the host norm_inf) */
__global__ void
tp_inf_final_kernel (const double *part, int nb, double *out)
{
  __shared__ double sm[256];
  int tid = threadIdx.x;
  double acc = -1;
  for (int i = tid; i < nb; i += blockDim.x)
    if (part[i] > acc)
      acc = part[i];
  sm[tid] = acc;
  __syncthreads ();
  for (int h = 128; h > 0; h >>= 1)
    {
      if (tid < h)
        if (sm[tid + h] > sm[tid])
          sm[tid] = sm[tid + h];
      __syncthreads ();
    }
  if (tid == 0)
    out[0] = sm[0];
}

__global__ void
tp_inf_partial_kernel (const double *a, int n, double *part)
{
  __shared__ double sm[256];
  int tid = threadIdx.x;
  double acc = -1;
  for (int i = blockIdx.x * blockDim.x + tid; i < n;
       i += gridDim.x * blockDim.x)
    {
      double v = fabs (a[i]);
      if (v > acc)
        acc = v;
    }
  sm[tid] = acc;
  __syncthreads ();
  for (int h = 128; h > 0; h >>= 1)
    {
      if (tid < h)
        if (sm[tid + h] > sm[tid])
          sm[tid] = sm[tid + h];
      __syncthreads ();
    }
  if (tid == 0)
    part[blockIdx.x] = sm[0];
}

//==========================================================================
// 6. launcher
//==========================================================================

static void
tp_launch_pointwise (TPDevCtx * c, int tag, const double *const *v,
                     double *out1, double **out2)
{
  const int n1 = c->n1, n2 = c->n2, n3 = c->n3;
  int nt = c->ntotal;
  int blocks = (nt + 255) / 256;
  if (tag == 0)
    tp_f_of_v_kernel <<< blocks, 256, 0, c->stream >>>
      (n1, n2, n3, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8],
       v[9], out1, out2[0], out2[1], out2[2], out2[3], out2[4], out2[5],
       out2[6], out2[7], out2[8], out2[9]);
  else
    tp_jdv_kernel <<< blocks, 256, 0, c->stream >>>
      (n1, n2, n3, v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8],
       v[9], out1, out2[0], out2[1], out2[2], out2[3], out2[4], out2[5],
       out2[6], out2[7], out2[8], out2[9]);
}

/* 仅发射三个方向内核、不同步 | launch the three direction kernels, no sync */
static void
tp_derivatives_ns (TPDevCtx * c, double *const *v)
{
  const int n1 = c->n1, n2 = c->n2, n3 = c->n3;
  tp_deriv_A_kernel <<< n2 * n3, 64, 0, c->stream >>>
    (n1, n2, n3, c->tabA0, c->tabA1, v[0], v[1], v[4]);
  tp_deriv_B_kernel <<< n1 * n3, 64, 0, c->stream >>>
    (n1, n2, n3, c->tabB0, c->tabB1, v[0], v[1], v[2], v[7], v[5]);
  tp_deriv_P_kernel <<< n1 * n2, 64, 0, c->stream >>>
    (n1, n2, n3, c->tabCf, c->tabSf, c->tabC, c->tabS,
     v[0], v[1], v[2], v[3], v[9], v[6], v[8]);
}

void
tp_derivatives (TPDevCtx * ctx, double *const *v)
{
  if (ctx == NULL)
    return;
  TP_TICK (g_t_deriv);
  tp_derivatives_ns (ctx, v);
  cudaStreamSynchronize (ctx->stream);
  TP_TOCK (g_t_deriv);
}

/* tp_f_of_v / tp_j_times_dv / tp_set_jfd 的三段式结构：
   xxx_body 只发射内核；公开入口 body+同步（主机随后要读数组）；
   xxx_ns 供 tp_bicgstab 在同一流上串接，不等待——流序已保证正确性，
   仅 TP_TIME=1 时同步一次以归账计时 | body launches only; the public
   entry synchronizes (the host reads the arrays next); the _ns variant
   chains onto the same stream inside tp_bicgstab and synchronizes only
   when profiling so the phase timers stay meaningful */

static void
tp_f_of_v_body (TPDevCtx * c, double *const *v, double *F, double **u)
{
  tp_derivatives_ns (c, v);
  tp_launch_pointwise (c, 0, (const double *const *) v, F, u);
}

static void
tp_j_times_dv_body (TPDevCtx * c, double *const *dv, double *Jdv,
                    double *const *u)
{
  tp_derivatives_ns (c, dv);
  tp_launch_pointwise (c, 1, (const double *const *) dv, Jdv,
                       (double **) u);
}

static void
tp_set_jfd_body (TPDevCtx * c, double *const *u)
{
  int blocks = (c->ntotal + 255) / 256;
  tp_set_jfd_kernel <<< blocks, 256, 0, c->stream >>>
    (c->n1, c->n2, c->n3, u[0], u[1], u[2], u[3], u[4], u[5], u[6],
     u[7], u[8], u[9], c->ncols, c->cols, c->JFD);

  // relax 预计算（tridiag 提取 + LU 分解；JFD 固定期间复用）
  tp_prep_be_kernel <<< c->n1 * c->n3, 64, 0, c->stream >>>
    (c->n1, c->n2, c->n3, c->ncols, c->cols, c->JFD,
     c->be_L, c->be_U, c->be_D, c->be_Dinv, c->be_offcol, c->be_offval,
     c->be_offcnt, c->be_Ic);
  tp_prep_al_kernel <<< c->n2 * c->n3, 64, 0, c->stream >>>
    (c->n1, c->n2, c->n3, c->ncols, c->cols, c->JFD,
     c->al_L, c->al_U, c->al_D, c->al_Dinv, c->al_offcol, c->al_offval,
     c->al_offcnt, c->al_Ic);
}

void
tp_f_of_v (TPDevCtx * ctx, double *const *v, double *F, double **u)
{
  if (ctx == NULL)
    return;
  TP_TICK (g_t_fofv);
  tp_f_of_v_body (ctx, v, F, u);
  cudaStreamSynchronize (ctx->stream);
  TP_TOCK (g_t_fofv);
}

void
tp_j_times_dv (TPDevCtx * ctx, double *const *dv, double *Jdv,
               double *const *u)
{
  if (ctx == NULL)
    return;
  TP_TICK (g_t_jdv);
  tp_j_times_dv_body (ctx, dv, Jdv, u);
  cudaStreamSynchronize (ctx->stream);
  TP_TOCK (g_t_jdv);
}

void
tp_set_jfd (TPDevCtx * ctx, double *const *u)
{
  if (ctx == NULL)
    return;
  TP_TICK (g_t_setjfd);
  tp_set_jfd_body (ctx, u);
  cudaStreamSynchronize (ctx->stream);
  TP_TOCK (g_t_setjfd);
}

static void
tp_f_of_v_ns (TPDevCtx * c, double *const *v, double *F, double **u)
{
  TP_TICK (g_t_fofv);
  tp_f_of_v_body (c, v, F, u);
  if (tp_time_on ())
    cudaStreamSynchronize (c->stream);
  TP_TOCK (g_t_fofv);
}

static void
tp_j_times_dv_ns (TPDevCtx * c, double *const *dv, double *Jdv,
                  double *const *u)
{
  TP_TICK (g_t_jdv);
  tp_j_times_dv_body (c, dv, Jdv, u);
  if (tp_time_on ())
    cudaStreamSynchronize (c->stream);
  TP_TOCK (g_t_jdv);
}

static void
tp_set_jfd_ns (TPDevCtx * c, double *const *u)
{
  TP_TICK (g_t_setjfd);
  tp_set_jfd_body (c, u);
  if (tp_time_on ())
    cudaStreamSynchronize (c->stream);
  TP_TOCK (g_t_setjfd);
}

void
tp_precondition (TPDevCtx * ctx, int which, double *dv, const double *rhs)
{
  if (ctx == NULL)
    return;
  TP_TICK (g_t_prec);
  g_n_prec++;

  // 首次调用：把 nrelax 次 sweep 捕获为 graph（dv/rhs/预计算数组指针稳定）
  if (!ctx->gok[which])
    {
      cudaGraph_t graph = NULL;
      cudaStreamSynchronize (ctx->stream);
      if (cudaStreamBeginCapture (ctx->stream,
                                  cudaStreamCaptureModeThreadLocal)
          == cudaSuccess)
        {
          for (int it = 0; it < ctx->nrelax; it++)
            tp_launch_sweep (ctx, dv, rhs);
          if (cudaStreamEndCapture (ctx->stream, &graph) == cudaSuccess
              && graph != NULL)
            {
              if (cudaGraphInstantiate (&ctx->gexec[which], graph,
                                        0) == cudaSuccess)
                ctx->gok[which] = 1;
              else
                cudaGetLastError ();
              cudaGraphDestroy (graph);
            }
          else
            cudaGetLastError ();
        }
      else
        cudaGetLastError ();
      if (ctx->gok[which])
        g_n_graph_ok++;
    }

  if (ctx->gok[which])
    {
      cudaGraphLaunch (ctx->gexec[which], ctx->stream);
      cudaStreamSynchronize (ctx->stream);
      TP_TOCK (g_t_prec);
      return;
    }

  for (int it = 0; it < ctx->nrelax; it++)
    tp_launch_sweep (ctx, dv, rhs);
  cudaStreamSynchronize (ctx->stream);
  TP_TOCK (g_t_prec);
}

static void
tp_zero_ns (TPDevCtx * c, double *x)
{
  int blocks = (c->ntotal + 255) / 256;
  tp_zero_kernel <<< blocks, 256, 0, c->stream >>> (x, c->ntotal);
}

void
tp_zero (TPDevCtx * ctx, double *x)
{
  if (ctx == NULL)
    return;
  tp_zero_ns (ctx, x);
  cudaStreamSynchronize (ctx->stream);
}

static void
tp_vpeqv_m_dv_ns (TPDevCtx * c, double *v, const double *dv)
{
  int blocks = (c->ntotal + 255) / 256;
  tp_vsub_kernel <<< blocks, 256, 0, c->stream >>> (v, dv, c->ntotal);
}

void
tp_vpeqv_m_dv (TPDevCtx * ctx, double *v, const double *dv)
{
  if (ctx == NULL)
    return;
  tp_vpeqv_m_dv_ns (ctx, v, dv);
  cudaStreamSynchronize (ctx->stream);
}

static double
tp_reduce (TPDevCtx * c, int is_dot, const double *a, const double *b)
{
  int nb = c->npart;
  if (is_dot)
    {
      tp_dot_partial_kernel <<< nb, 256, 0, c->stream >>> (a, b, c->ntotal,
                                                            c->part);
      tp_dot_final_kernel <<< 1, 256, 0, c->stream >>> (c->part, nb,
                                                        c->red_result);
    }
  else
    {
      tp_inf_partial_kernel <<< nb, 256, 0, c->stream >>> (a, c->ntotal,
                                                            c->part);
      tp_inf_final_kernel <<< 1, 256, 0, c->stream >>> (c->part, nb,
                                                        c->red_result);
    }
  cudaStreamSynchronize (c->stream);
  return (c->red_result[0]);
}

double
tp_dot (TPDevCtx * ctx, const double *a, const double *b)
{
  if (ctx == NULL)
    return 0;
  return tp_reduce (ctx, 1, a, b);
}

double
tp_norm2 (TPDevCtx * ctx, const double *a)
{
  if (ctx == NULL)
    return 0;
  double d = tp_reduce (ctx, 1, a, a);
  return sqrt (d);
}

double
tp_norm_inf (TPDevCtx * ctx, const double *a)
{
  if (ctx == NULL)
    return 0;
  return tp_reduce (ctx, 0, a, NULL);
}

//==========================================================================
// 7. BiCGStab 的 GPU 控制流（与 CPU 版逐步对应，含打印格式）
//==========================================================================

int
tp_bicgstab (TPDevCtx * ctx, double *const *v, double **dv, int itmax,
             double tol, double *normres)
{
  const int output = 1;
  double alpha = 0, beta = 0;
  double rho = 0, rho1 = 1, rhotol = 1e-50;
  double omega = 0, omegatol = 1e-50;
  int ii;

  double *F = ctx->F;
  double **u = ctx->uw;
  double *r = ctx->r, *p = ctx->p, *rt = ctx->rt, *s = ctx->s;
  double *t = ctx->t, *vv = ctx->vv;
  double **ph = ctx->ph, **sh = ctx->sh;
  int nt = ctx->ntotal;
  int blocks = (nt + 255) / 256;

  /* 全程在同一流上串接（_ns 变体不逐个同步）；只有 reduction
     （tp_dot/tp_norm2 内部）和 tp_precondition 会真正等待 */
  tp_f_of_v_ns (ctx, v, F, u);
  tp_set_jfd_ns (ctx, u);

  tp_j_times_dv_ns (ctx, dv, r, (double *const *) u);
  tp_rsub_kernel <<< blocks, 256, 0, ctx->stream >>> (F, r, rt, nt);

  *normres = tp_norm2 (ctx, r);
  if (output == 1)
    {
      printf ("bicgstab:  itmax %d, tol %e\n", itmax, (double) tol);
      printf ("bicgstab: %5d  %10.3e\n", 0, (double) *normres);
      fflush (stdout);
    }
  if (*normres <= tol)
    return 0;

  for (ii = 0; ii < itmax; ii++)
    {
      rho = tp_dot (ctx, rt, r);
      if (fabs (rho) < rhotol)
        break;

      if (ii == 0)
        {
          tp_update_p_kernel <<< blocks, 256, 0, ctx->stream >>>
            (r, p, vv, 0.0, 0.0, nt);
        }
      else
        {
          beta = (rho / rho1) * (alpha / omega);
          tp_update_p_kernel <<< blocks, 256, 0, ctx->stream >>>
            (r, p, vv, beta, omega, nt);
        }

      tp_zero_ns (ctx, ph[0]);
      tp_precondition (ctx, 0, ph[0], p);

      tp_j_times_dv_ns (ctx, ph, vv, (double *const *) u);
      alpha = rho / tp_dot (ctx, rt, vv);
      tp_update_s_kernel <<< blocks, 256, 0, ctx->stream >>>
        (r, vv, alpha, s, nt);

      *normres = tp_norm2 (ctx, s);
      if (*normres <= tol)
        {
          tp_update_dv_r_kernel <<< blocks, 256, 0, ctx->stream >>>
            (alpha, ph[0], 0.0, sh[0], dv[0], s, t, r, nt);
          if (output == 1)
            {
              printf ("bicgstab: %5d  %10.3e  %10.3e  %10.3e  %10.3e\n",
                      ii + 1, (double) *normres, (double) alpha,
                      (double) beta, (double) omega);
              fflush (stdout);
            }
          break;
        }

      tp_zero_ns (ctx, sh[0]);
      tp_precondition (ctx, 1, sh[0], s);

      tp_j_times_dv_ns (ctx, sh, t, (double *const *) u);
      omega = tp_dot (ctx, t, s) / tp_dot (ctx, t, t);

      tp_update_dv_r_kernel <<< blocks, 256, 0, ctx->stream >>>
        (alpha, ph[0], omega, sh[0], dv[0], s, t, r, nt);

      *normres = tp_norm2 (ctx, r);
      if (output == 1)
        {
          printf ("bicgstab: %5d  %10.3e  %10.3e  %10.3e  %10.3e\n",
                  ii + 1, (double) *normres, (double) alpha,
                  (double) beta, (double) omega);
          fflush (stdout);
        }
      if (*normres <= tol)
        break;
      rho1 = rho;
      if (fabs (omega) < omegatol)
        break;
    }

  if (ii > itmax)
    return -1;
  if (fabs (rho) < rhotol)
    return -10;
  if (fabs (omega) < omegatol)
    return -11;
  return ii + 1;
}
