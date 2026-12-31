//=========================== Olliptic olliptic_cuda.cu =================//
//
//  CUDA kernels for the Olliptic solver (OLLIPTIC_CUDA builds): the
//  Laplacians, equation sources, interpolation, boundary condition and
//  the Gauss-Seidel-Newton sweep, using the original formulas.
//
//============================ AMSS-NCKU 2026 ===========================//


#include <cuda_runtime.h>

#include <chrono>

#include <cstdio>

#include <cstdlib>

#include <map>

#include <vector>



// this translation unit is only compiled by nvcc in OLLIPTIC_CUDA builds

#define OLLIPTIC_CUDA 1


#include "olliptic_cuda.h"





//== device-side helpers ==//



__device__ inline int
d_std (int i, int j, int k, int nx, int ny)
{

  return (i + (j + k * ny) * nx);

}



__device__ inline double
d_getval (const double *f, const int *ijk, int i, int j, int k,
	  int nx, int ny)
{

  return (f[ijk[d_std (i, j, k, nx, ny)]]);

}



__device__ inline bool
d_dcomp (double x, double y)
{

  return (fabs (x - y) <= 3.0 * 2.2204460492503131e-16);

}



// faithful port of domain::Get_i (binary search for the enclosing index)

__device__ inline int
d_find_i (double x, double xi, double xf, double dx, int nx)
{

  int i = 0;

  int sup = nx;

  int inf = 0;

  int mid = nx % 2 == 0 ? nx / 2 : (nx - 1) / 2;

  if (xi - x < 0.0 && x - xf < 0.0)
    {

      i = mid;

      do
	{

	  if (xi + i * dx > x || d_dcomp (xi + i * dx, x))
	    {

	      sup = i;

	      i = (sup + inf) % 2 == 0 ? (sup + inf) / 2 : (sup + inf - 1) / 2;

	    }

	  else
	    {

	      inf = i;

	      i = (sup + inf) % 2 == 0 ? (sup + inf) / 2 : (sup + inf - 1) / 2;

	    }

	}
      while (inf + 1 < sup);

    }

  else

    i = (xi >= x) ? 0 : nx - 2;

  i++;

  return (i);

}




//== Laplacians (interior, centred stencils) ==//



__device__ double
d_lap (const dev_grid & g, const double *u, const int *ijk,
       int i, int j, int k)
{

  const int nx = g.nx, ny = g.ny;

  const double idx2 = g.idx2, idy2 = g.idy2, idz2 = g.idz2;


  switch (g.order)
    {

    case 2:

      return ((d_getval (u, ijk, i + 1, j, k, nx, ny) - 2.0 *
	       d_getval (u, ijk, i, j, k, nx, ny) +
	       d_getval (u, ijk, i - 1, j, k, nx, ny)) * idx2 +

	      (d_getval (u, ijk, i, j + 1, k, nx, ny) - 2.0 *
	       d_getval (u, ijk, i, j, k, nx, ny) +
	       d_getval (u, ijk, i, j - 1, k, nx, ny)) * idy2 +

	      (d_getval (u, ijk, i, j, k + 1, nx, ny) - 2.0 *
	       d_getval (u, ijk, i, j, k, nx, ny) +
	       d_getval (u, ijk, i, j, k - 1, nx, ny)) * idz2);


    case 4:

      return (((-(d_getval (u, ijk, i + 2, j, k, nx, ny) +
		  d_getval (u, ijk, i - 2, j, k, nx, ny))

		+ 16.0 * (d_getval (u, ijk, i + 1, j, k, nx, ny) +
			  d_getval (u, ijk, i - 1, j, k, nx, ny))

		- 30.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idx2

	       + (-(d_getval (u, ijk, i, j + 2, k, nx, ny) +
		    d_getval (u, ijk, i, j - 2, k, nx, ny))

		  + 16.0 * (d_getval (u, ijk, i, j + 1, k, nx, ny) +
			    d_getval (u, ijk, i, j - 1, k, nx, ny))

		  - 30.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idy2

	       + (-(d_getval (u, ijk, i, j, k + 2, nx, ny) +
		    d_getval (u, ijk, i, j, k - 2, nx, ny))

		  + 16.0 * (d_getval (u, ijk, i, j, k + 1, nx, ny) +
			    d_getval (u, ijk, i, j, k - 1, nx, ny))

		  - 30.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idz2) / 12.0);


    case 6:

      return ((2.0 * (d_getval (u, ijk, i + 3, j, k, nx, ny) +
		      d_getval (u, ijk, i - 3, j, k, nx, ny))

	       - 27.0 * (d_getval (u, ijk, i + 2, j, k, nx, ny) +
			 d_getval (u, ijk, i - 2, j, k, nx, ny)

			 - 10.0 * (d_getval (u, ijk, i + 1, j, k, nx, ny) +
				   d_getval (u, ijk, i - 1, j, k, nx, ny)))

	       - 490.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idx2 * g.i180

	      + (2.0 * (d_getval (u, ijk, i, j + 3, k, nx, ny) +
			d_getval (u, ijk, i, j - 3, k, nx, ny))

		 - 27.0 * (d_getval (u, ijk, i, j + 2, k, nx, ny) +
			   d_getval (u, ijk, i, j - 2, k, nx, ny)

			   - 10.0 * (d_getval (u, ijk, i, j + 1, k, nx, ny) +
				     d_getval (u, ijk, i, j - 1, k, nx, ny)))

		 - 490.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idy2 * g.i180

	      + (2.0 * (d_getval (u, ijk, i, j, k + 3, nx, ny) +
			d_getval (u, ijk, i, j, k - 3, nx, ny))

		 - 27.0 * (d_getval (u, ijk, i, j, k + 2, nx, ny) +
			   d_getval (u, ijk, i, j, k - 2, nx, ny)

			   - 10.0 * (d_getval (u, ijk, i, j, k + 1, nx, ny) +
				     d_getval (u, ijk, i, j, k - 1, nx, ny)))

		 - 490.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idz2 * g.i180);


    default:			// 8

      return ((-9.0 * (d_getval (u, ijk, i + 4, j, k, nx, ny) +
		       d_getval (u, ijk, i - 4, j, k, nx, ny))

	       + 128.0 * (d_getval (u, ijk, i + 3, j, k, nx, ny) +
			  d_getval (u, ijk, i - 3, j, k, nx, ny))

	       - 1008.0 * (d_getval (u, ijk, i + 2, j, k, nx, ny) +
			   d_getval (u, ijk, i - 2, j, k, nx, ny))

	       + 8064.0 * (d_getval (u, ijk, i + 1, j, k, nx, ny) +
			   d_getval (u, ijk, i - 1, j, k, nx, ny))

	       - 14350.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idx2 / 5040.0

	      + (-9.0 * (d_getval (u, ijk, i, j + 4, k, nx, ny) +
			 d_getval (u, ijk, i, j - 4, k, nx, ny))

		 + 128.0 * (d_getval (u, ijk, i, j + 3, k, nx, ny) +
			    d_getval (u, ijk, i, j - 3, k, nx, ny))

		 - 1008.0 * (d_getval (u, ijk, i, j + 2, k, nx, ny) +
			     d_getval (u, ijk, i, j - 2, k, nx, ny))

		 + 8064.0 * (d_getval (u, ijk, i, j + 1, k, nx, ny) +
			     d_getval (u, ijk, i, j - 1, k, nx, ny))

		 - 14350.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idy2 /
	      5040.0

	      + (-9.0 * (d_getval (u, ijk, i, j, k + 4, nx, ny) +
			 d_getval (u, ijk, i, j, k - 4, nx, ny))

		 + 128.0 * (d_getval (u, ijk, i, j, k + 3, nx, ny) +
			    d_getval (u, ijk, i, j, k - 3, nx, ny))

		 - 1008.0 * (d_getval (u, ijk, i, j, k + 2, nx, ny) +
			     d_getval (u, ijk, i, j, k - 2, nx, ny))

		 + 8064.0 * (d_getval (u, ijk, i, j, k + 1, nx, ny) +
			     d_getval (u, ijk, i, j, k - 1, nx, ny))

		 - 14350.0 * d_getval (u, ijk, i, j, k, nx, ny)) * idz2 /
	      5040.0);

    }

}



__device__ double
d_dulap (const dev_grid & g)
{

  const double s = g.idx2 + g.idy2 + g.idz2;

  switch (g.order)
    {

    case 2:

      return (-2.0 * s);

    case 4:

      return (-2.5 * s);

    case 6:

      return (-490.0 * s * g.i180);

    default:

      return (-205.0 * s / 72.0);

    }

}




//== equation operators (pow replaced by explicit products) ==//



__device__ double
d_pow7 (double x)
{

  double x2 = x * x;

  double x4 = x2 * x2;

  return (x4 * x2 * x);

}



__device__ double
d_pow8 (double x)
{

  double x2 = x * x;

  double x4 = x2 * x2;

  return (x4 * x4);

}



__device__ double
d_pow5 (double x)
{

  double x2 = x * x;

  return (x2 * x2 * x);

}



__device__ double
d_pow4 (double x)
{

  double x2 = x * x;

  return (x2 * x2);

}



// operator value at the point with linear index p (lap precomputed)

__device__ double
d_operator (const dev_grid & g, const dev_fields & f,
	    const int *ijk, int i, int j, int k, int p, double lap)
{

  const double u = f.u0[p];

  const double cu = f.c1[p] + u;


  switch (g.eq)
    {

    case DEV_POISSON:

      return (lap + u * u);

    case DEV_BRILL:

      return (lap + f.c0[p] * u);

    case DEV_PUNCTURES:

      return (lap + f.c0[p] / d_pow7 (cu));

    default:			// DEV_PUNCTURES_SF

      return (lap + f.c0[p] / d_pow7 (cu) + f.c2[p] * cu +
	      f.c3[p] * d_pow5 (cu));

    }

}



// derivative of the operator with respect to the centre value

__device__ double
d_duoperator (const dev_grid & g, const dev_fields & f, int p,
	      double dulap)
{

  const double u = f.u0[p];

  const double cu = f.c1[p] + u;


  switch (g.eq)
    {

    case DEV_POISSON:

      return (dulap + 2.0 * u);

    case DEV_BRILL:

      return (dulap + f.c0[p]);

    case DEV_PUNCTURES:

      return (dulap - 7.0 * f.c0[p] / d_pow8 (cu));

    default:

      return (dulap - 7.0 * f.c0[p] / d_pow8 (cu) + f.c2[p] +
	      5.0 * f.c3[p] * d_pow4 (cu));

    }

}




//== smoothing kernels: one launch per anti-diagonal ==//



// one thread per interior (j,k) column, kept small so the sweep's threads

// spread over many SMs; field pointers are distinct (__restrict__)

__global__ void __launch_bounds__ (64)
smooth_wf_kernel (dev_grid g, dev_fields f, const int *__restrict__ ijk,
		  int sd)
{

  const int i0 = g.bfx, i1 = g.nx - g.bfx;

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;

  const int nix = i1 - i0;

  const int nij = nix * (j1 - j0);


  // one thread per (j,k) pair of the interior cross-section; threads

  // whose (j,k) does not intersect the anti-diagonal return immediately

  const int nk = k1 - k0;

  const int tidx = blockIdx.x * blockDim.x + threadIdx.x;

  const int total = (j1 - j0) * nk;

  if (tidx >= total)

    return;


  const int j = j0 + tidx / nk;

  const int k = k0 + tidx % nk;

  const int i = sd - j - k;

  if (i < i0 || i >= i1)

    return;


  const int p = g.inter + (i - i0) + (j - j0) * nix + (k - k0) * nij;

  const int nx = g.nx, ny = g.ny;

  const double lap = d_lap (g, f.u0, ijk, i, j, k);

  const double op = d_operator (g, f, ijk, i, j, k, p, lap);

  const double dr = d_duoperator (g, f, p, d_dulap (g));

  const double rv = op - f.s0[p];

  f.r0[p] = rv;

  f.u0[p] = f.u0[p] - rv / dr;

}



__global__ void
residual_kernel (dev_grid g, dev_fields f, const int *ijk)
{

  const int i0 = g.bfx, i1 = g.nx - g.bfx;

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;

  const int nix = i1 - i0;

  const int nij = nix * (j1 - j0);


  const int tidx = blockIdx.x * blockDim.x + threadIdx.x;

  if (tidx >= nij * (k1 - k0))

    return;


  const int i = i0 + tidx % nix;

  const int j = j0 + (tidx / nix) % (j1 - j0);

  const int k = k0 + tidx / nij;

  const int p = g.inter + tidx;

  const int nx = g.nx, ny = g.ny;

  const double lap = d_lap (g, f.u0, ijk, i, j, k);

  f.r0[p] = d_operator (g, f, ijk, i, j, k, p, lap);

}



// reduction of |r| over the interior (single block; L-inf is exact)

__global__ void
norms_kernel (const double *r, int inter, int n, double *out)
{

  const int tid = threadIdx.x;

  const int nthreads = blockDim.x;

  double l1 = 0, l2 = 0, linf = 0;

  for (int q = inter + tid; q < n; q += nthreads)

    {

      const double fa = fabs (r[q]);

#ifndef OLLIPTIC_LINF_ONLY

      l1 += fa;

      l2 += fa * fa;

#endif

      if (fa > linf)

	linf = fa;

    }


  // block tree reduction (shared memory)

  __shared__ double s1[256], s2[256], si[256];

  s1[tid] = l1;

  s2[tid] = l2;

  si[tid] = linf;

  __syncthreads ();

  for (int h = nthreads / 2; h > 0; h >>= 1)
    {

      if (tid < h)
	{

	  s1[tid] += s1[tid + h];

	  s2[tid] += s2[tid + h];

	  if (si[tid + h] > si[tid])

	    si[tid] = si[tid + h];

	}

      __syncthreads ();

    }

  if (tid == 0)
    {

      out[0] = s1[0];

      out[1] = s2[0];

      out[2] = si[0];

    }

}




//== transfer (restriction / prolongation) ==//



__device__ double
d_lagrangepoly_x (double t, int i, int ni, int nf, double xi, double dx)
{

  double lp = 1.0;

  const double ti = xi + double (i) * dx;

  for (int j = ni; j < i; j++)

    lp *= (t - (xi + double (j) * dx)) / (ti - (xi + double (j) * dx));

  for (int j = i + 1; j <= nf; j++)

    lp *= (t - (xi + double (j) * dx)) / (ti - (xi + double (j) * dx));

  return (lp);

}



// interpolation from the source box (Linear / Lagrange)

__device__ double
d_interpol_in (const dev_transfer & d, double x, double y, double z)
{

  const int nx = d.s_nx, ny = d.s_ny;

  int i = d_find_i (x, d.s_xi, d.s_xl + (d.s_nx - 1) * d.s_dx, d.s_dx,
		    d.s_nx);

  int j = d_find_i (y, d.s_yi, d.s_yl + (d.s_ny - 1) * d.s_dy, d.s_dy,
		    d.s_ny);

  int k = d_find_i (z, d.s_zi, d.s_zl + (d.s_nz - 1) * d.s_dz, d.s_dz,
		    d.s_nz);

  const double xi_val = d.s_xi + double (i) * d.s_dx;

  const double yi_val = d.s_yi + double (j) * d.s_dy;

  const double zi_val = d.s_zi + double (k) * d.s_dz;

  if (d_dcomp (x, xi_val) && d_dcomp (y, yi_val) && d_dcomp (z, zi_val))

    return (d_getval (d.src, d.s_ijk, i, j, k, nx, ny));

  if (d.lagrange == 0)
    {

      // trilinear branch (Linear_Interpol_In)

      i = i == 0 ? 1 : i;

      j = j == 0 ? 1 : j;

      k = k == 0 ? 1 : k;

      const double dxf = (x - (d.s_xi + double (i - 1) * d.s_dx)) * 1.0 /
	d.s_dx;

      const double dyf = (y - (d.s_yi + double (j - 1) * d.s_dy)) * 1.0 /
	d.s_dy;

      const double dzf = (z - (d.s_zi + double (k - 1) * d.s_dz)) * 1.0 /
	d.s_dz;

      const double dxi = 1 - dxf;

      const double dyi = 1 - dyf;

      const double dzi = 1 - dzf;

      return (((d_getval (d.src, d.s_ijk, i - 1, j - 1, k - 1, nx, ny) * dxi
		+ d_getval (d.src, d.s_ijk, i, j - 1, k - 1, nx, ny) * dxf)
	       * dyi + (d_getval (d.src, d.s_ijk, i - 1, j, k - 1, nx, ny) *
			dxi + d_getval (d.src, d.s_ijk, i, j, k - 1, nx, ny) *
			dxf) * dyf) * dzi + ((d_getval (d.src, d.s_ijk, i - 1,
						       j - 1, k, nx, ny) *
					      dxi + d_getval (d.src, d.s_ijk,
							      i, j - 1, k,
							      nx, ny) * dxf)
					     * dyi + (d_getval (d.src, d.s_ijk,
								i - 1, j, k,
								nx, ny) * dxi +
						      d_getval (d.src, d.s_ijk,
								i, j, k, nx,
								ny) * dxf) *
					     dyf) * dzf);

    }

  // lagrange branch

  const int ord = d.ord;

  int ii = ord % 2 == 0 ? i - ord / 2 : i - (ord + 1) / 2;

  int ji = ord % 2 == 0 ? j - ord / 2 : j - (ord + 1) / 2;

  int ki = ord % 2 == 0 ? k - ord / 2 : k - (ord + 1) / 2;

  if (ii < 0)

    ii = 0;

  else if (ii + ord >= d.s_nx)

    ii = d.s_nx - ord - 1;

  if (ji < 0)

    ji = 0;

  else if (ji + ord >= d.s_ny)

    ji = d.s_ny - ord - 1;

  if (ki < 0)

    ki = 0;

  else if (ki + ord >= d.s_nz)

    ki = d.s_nz - ord - 1;


  // Lagrange weights: the polynomial for a given node depends only on its

  // position along its own axis, not on the other two indices, so the

  // (ord+1) x (ord+1) tensor product needs only 3*(ord+1) evaluations

  // instead of the (ord+1)^3 of the literal transcription (same terms,

  // same sum, only the redundant polynomial evaluations are hoisted)

  double wz[16], wy[16], wx[16];

  for (int K = 0; K <= ord; K++)

    wz[K] = d_lagrangepoly_x (z, ki + K, ki, ki + ord, d.s_zi, d.s_dz);

  for (int J = 0; J <= ord; J++)

    wy[J] = d_lagrangepoly_x (y, ji + J, ji, ji + ord, d.s_yi, d.s_dy);

  for (int I = 0; I <= ord; I++)

    wx[I] = d_lagrangepoly_x (x, ii + I, ii, ii + ord, d.s_xi, d.s_dx);


  double uk[16][16];

  for (int I = 0; I <= ord; I++)

    for (int J = 0; J <= ord; J++)
      {

	double acc = 0;

	for (int K = 0; K <= ord; K++)

	  acc += d_getval (d.src, d.s_ijk, ii + I, ji + J, ki + K, nx, ny) *
	    wz[K];

	uk[I][J] = acc;

      }

  double ujk[16];

  for (int I = 0; I <= ord; I++)
    {

      double acc = 0;

      for (int J = 0; J <= ord; J++)

	acc += uk[I][J] * wy[J];

      ujk[I] = acc;

    }

  double fxyz = 0;

  for (int I = 0; I <= ord; I++)

    fxyz += ujk[I] * wx[I];

  return (fxyz);

}



__global__ void
transfer_kernel (dev_transfer d)
{

  const int p = d.tb + blockIdx.x * blockDim.x + threadIdx.x;

  if (p >= d.te)

    return;


  const int i = d.tI[p];

  const int j = d.tJ[p];

  const int k = d.tK[p];

  const double x = d.t_xi + double (i) * d.t_dx;

  const double y = d.t_yi + double (j) * d.t_dy;

  const double z = d.t_zi + double (k) * d.t_dz;

  // the host's domain::Is_In accepts points up to 0.1 cell outside the

  // box on every side (xi - 0.1*dx <= x <= xf + 0.1*dx); that tolerance

  // must be reproduced here, otherwise points in that margin would be

  // zeroed instead of interpolated

  const double mx = 0.1 * d.s_dx;

  const double my = 0.1 * d.s_dy;

  const double mz = 0.1 * d.s_dz;

  if (d.s_nxl < x && x < d.s_nxh && d.s_nyl < y && y < d.s_nyh
      && d.s_nzl < z && z < d.s_nzh)

    d.dst[p] = d_interpol_in (d, x, y, z);

  else if (d.all_flag && d.s_xl - mx <= x && x <= d.s_xh + mx

	   && d.s_yl - my <= y && y <= d.s_yh + my

	   && d.s_zl - mz <= z && z <= d.s_zh + mz)

    d.dst[p] = d_interpol_in (d, x, y, z);

  else if (d.to_zero_flag)

    d.dst[p] = 0.0;

}




//== Robin boundary Newton ==//



// first derivative along axis (0/1/2), with the original boundary branches

// (dx2 for order 2, dx4 for orders 4/6/8)

__device__ double
d_d1 (const double *u, const int *ijk, int axis, int i, int j, int k,
      int nx, int ny, int nz, double hx, int order)
{

  // running index and limit along the derivative axis

  const int ci = (axis == 0) ? i : (axis == 1 ? j : k);

  const int nax = (axis == 0) ? nx : (axis == 1 ? ny : nz);

  const int nm = nax % 2 == 0 ? nax / 2 : (nax - 1) / 2;


  // neighbour fetch helper along the axis

#define DN(dz) d_getval (u, ijk, axis == 0 ? i + dz : i, \
                         axis == 1 ? j + dz : j, axis == 2 ? k + dz : k, \
                         nx, ny)

  const double uc = d_getval (u, ijk, i, j, k, nx, ny);


  if (order == 2)
    {

      if (ci == 0)

	return ((-3.0 * uc + 4.0 * DN (1) - DN (2)) * 0.5 * hx);

      else if (ci == nax - 1)

	return ((3.0 * uc - 4.0 * DN (-1) + DN (-2)) * 0.5 * hx);

      else

	return ((DN (1) - DN (-1)) * 0.5 * hx);

    }


  // order 4 (used for orders 4/6/8, mirrors function::Make)

  if (ci <= nm)

    return (-(25.0 * uc - 48.0 * DN (1) + 36.0 * DN (2) - 16.0 * DN (3)

	      + 3.0 * DN (4)) * hx / 12.0);

  else

    return ((25.0 * uc - 48.0 * DN (-1) + 36.0 * DN (-2) - 16.0 * DN (-3)

	     + 3.0 * DN (-4)) * hx / 12.0);

#undef DN

}



__device__ double
d_du1 (int axis, int i, int j, int k, int nx, int ny, int nz, double hx,
       int order)
{

  const int ci = (axis == 0) ? i : (axis == 1 ? j : k);

  const int nax = (axis == 0) ? nx : (axis == 1 ? ny : nz);

  if (order == 2)
    {

      if (ci == 0)

	return (-3.0 * 0.5 * hx);

      else if (ci == nax - 1)

	return (3.0 * 0.5 * hx);

      else

	return (0.0);

    }

  const int nm = nax % 2 == 0 ? nax / 2 : (nax - 1) / 2;

  if (ci <= nm)

    return (-25.0 * hx / 12.0);

  else

    return (25.0 * hx / 12.0);

}



__global__ void
boundary_kernel (dev_boundary b)
{

  const int p = b.tb + blockIdx.x * blockDim.x + threadIdx.x;

  if (p >= b.te)

    return;


  const int i = b.tI[p];

  const int j = b.tJ[p];

  const int k = b.tK[p];

  const double x = b.t_xi + double (i) * b.t_dx;

  const double y = b.t_yi + double (j) * b.t_dy;

  const double z = b.t_zi + double (k) * b.t_dz;

  const double x2 = x * x;

  const double y2 = y * y;

  const double z2 = z * z;

  const double r2 = x2 + y2 + z2;


  double sumop = 0;		// sum of the r2/pn * du/dn / coord terms

  double dsum = 0;		// sum of their diagonal derivatives


  for (int t = 0; t < b.nterms; t++)
    {

      const int ax = b.daxis[t];

      // d_d1/d_du1 take the inverse spacing, like the original idx members

      const double ihx = 1.0 / ((ax == 0) ? b.t_dx : (ax == 1 ? b.t_dy : b.t_dz));

      const double du = d_d1 (b.U, b.ijk, ax, i, j, k, b.nx, b.ny, b.nz,

			      ihx, b.dorder);

      const double coord = (ax == 0) ? x : (ax == 1 ? y : z);

      sumop += r2 * b.ipn * du / coord;

      dsum += r2 * b.ipn * d_du1 (ax, i, j, k, b.nx, b.ny, b.nz, ihx,

				  b.dorder) / coord;

    }



  if (b.update)
    {

      // Boundary_Face/Edge/Corner: one Newton step on U with partner S

      const double F = sumop + b.U[p] - b.P[p];

      const double dF = dsum + 1.0;

      b.U[p] = b.U[p] - F / dF;

    }

  else
    {

      // App_Boundary_Face/Edge/Corner: operator value into the partner R

      b.P[p] = sumop + b.U[p];

    }

}





//== host side ==//



static bool cuda_ready = false;



// kernel stream (graph capture cannot use the legacy default stream)

static cudaStream_t g_stream = 0;



// CUDA-graph cache: one graph per box holding all anti-diagonal launches

// of a sweep, replayed with a single cudaGraphLaunch

struct graph_entry
{

  dev_grid g;

  dev_fields f;

  const int *ijk;

  cudaGraphExec_t exec;

  int n_nodes;

};

static std::vector < graph_entry > graph_cache;

static long graph_captures = 0;

static long graph_replays = 0;



static bool
same_box (const graph_entry & e, const dev_grid & g, const dev_fields & f,

	  const int *ijk)
{

  return (e.g.nx == g.nx && e.g.ny == g.ny && e.g.nz == g.nz

	  && e.g.bfx == g.bfx && e.g.bfy == g.bfy && e.g.bfz == g.bfz

	  && e.g.order == g.order && e.g.eq == g.eq

	  && e.g.inter == g.inter && e.g.n == g.n

	  && e.ijk == ijk

	  && e.f.u0 == f.u0 && e.f.r0 == f.r0 && e.f.s0 == f.s0

	  && e.f.c0 == f.c0 && e.f.c1 == f.c1 && e.f.c2 == f.c2

	  && e.f.c3 == f.c3);

}





// per-call timing and counters, printed at exit

struct prof_counters
{

  long smooth_calls, smooth_diags;

  long residual_calls, transfer_calls, boundary_calls, norms_calls;

  long arr_calls;

  double smooth_time, residual_time, transfer_time, boundary_time;

  double arr_time;

  double norms_time;

};

static prof_counters prof;



static void
olliptic_cuda_profile_report ()
{

  printf ("Olliptic CUDA profile: norms=%.3fs | arrays=%ld calls %.3fs | "

	  "smooth=%ld calls (%ld diagonal launches,"

	  " %ld graph captures / %ld replays) %.3fs | residual=%ld calls"

	  " %.3fs | transfer=%ld calls %.3fs | boundary=%ld calls %.3fs\n",

	  prof.norms_time, prof.arr_calls, prof.arr_time,

	  prof.smooth_calls, prof.smooth_diags, graph_captures, graph_replays,

	  prof.smooth_time, prof.residual_calls, prof.residual_time,

	  prof.transfer_calls, prof.transfer_time,

	  prof.boundary_calls, prof.boundary_time);

}





static double
prof_now ()
{

  return std::chrono::duration_cast < std::chrono::duration < double >>
    (std::chrono::steady_clock::now ().time_since_epoch ()).count ();

}






// allocation shims used by garray

extern "C" void
olliptic_garray_alloc (void **ptr, size_t bytes)
{

  cudaError_t e = cudaMallocManaged (ptr, bytes);

  if (e != cudaSuccess)

    *ptr = NULL;

}



extern "C" void
olliptic_garray_free (void *ptr)
{

  cudaFree (ptr);

}





//== element-wise array operations on unified memory ==//

// The FAS cycles combine whole fields ((*W = *S - *R), (*U += *V), ...).

// Doing that with host loops faults every device-resident page back to the

// CPU; the kernels below perform the same update in place on the device.

// The arithmetic per element is identical to the host loop, so the result

// differs from the host path at most in the last bit (same operands, same

// operation, same order per element).



__global__ void
dev_add_k (double *__restrict__ a, const double *__restrict__ b, size_t n)
{

  const size_t i = size_t (blockIdx.x) * blockDim.x + threadIdx.x;

  const size_t stride = size_t (gridDim.x) * blockDim.x;

  for (size_t q = i; q < n; q += stride)

    a[q] += b[q];

}



__global__ void
dev_sub_k (double *__restrict__ a, const double *__restrict__ b, size_t n)
{

  const size_t i = size_t (blockIdx.x) * blockDim.x + threadIdx.x;

  const size_t stride = size_t (gridDim.x) * blockDim.x;

  for (size_t q = i; q < n; q += stride)

    a[q] -= b[q];

}



__global__ void
dev_scale_k (double *__restrict__ a, double s, size_t n)
{

  const size_t i = size_t (blockIdx.x) * blockDim.x + threadIdx.x;

  const size_t stride = size_t (gridDim.x) * blockDim.x;

  for (size_t q = i; q < n; q += stride)

    a[q] *= s;

}



__global__ void
dev_copy_k (double *__restrict__ a, const double *__restrict__ b, size_t n)
{

  const size_t i = size_t (blockIdx.x) * blockDim.x + threadIdx.x;

  const size_t stride = size_t (gridDim.x) * blockDim.x;

  for (size_t q = i; q < n; q += stride)

    a[q] = b[q];

}



__global__ void
dev_maxmin_k (const double *__restrict__ a, size_t n, int want_max,
	      double *out)
{

  const int tid = threadIdx.x;

  double m = -1e308;

  for (size_t q = tid; q < n; q += blockDim.x)

    m = (want_max ? (a[q] > m ? a[q] : m) : (-a[q] > -m ? -a[q] : m));

  __shared__ double s[256];

  s[tid] = m;

  __syncthreads ();

  for (int h = blockDim.x / 2; h > 0; h >>= 1)
    {

      if (tid < h)

        s[tid] = (want_max ? (s[tid + h] > s[tid] ? s[tid + h] : s[tid])
                  : (-s[tid + h] > -s[tid] ? -s[tid + h] : s[tid]));

      __syncthreads ();

    }

  if (tid == 0)

    out[0] = s[0];

}



static inline int
dev_blocks (size_t n)
{

  int b = int ((n + 255) / 256);

  return (b > 65535 ? 65535 : b);

}



extern "C" void
olliptic_dev_add (double *a, const double *b, size_t n)
{

  const double t0 = prof_now ();

  dev_add_k << < dev_blocks (n), 256, 0, g_stream >> > (a, b, n);

  cudaStreamSynchronize (g_stream);

  prof.arr_time += prof_now () - t0;

  prof.arr_calls++;

}



extern "C" void
olliptic_dev_sub (double *a, const double *b, size_t n)
{

  const double t0 = prof_now ();

  dev_sub_k << < dev_blocks (n), 256, 0, g_stream >> > (a, b, n);

  cudaStreamSynchronize (g_stream);

  prof.arr_time += prof_now () - t0;

  prof.arr_calls++;

}



extern "C" void
olliptic_dev_scale (double *a, double s, size_t n)
{

  dev_scale_k << < dev_blocks (n), 256, 0, g_stream >> > (a, s, n);

  cudaStreamSynchronize (g_stream);

}



extern "C" void
olliptic_dev_copy (double *a, const double *b, size_t n)
{

  // device-to-device copy keeps the pages where they are

  const double t0 = prof_now ();

  if (cudaMemcpyAsync (a, b, n * sizeof (double), cudaMemcpyDeviceToDevice,

		       g_stream) == cudaSuccess)

    {

      cudaStreamSynchronize (g_stream);

      prof.arr_time += prof_now () - t0;

      prof.arr_calls++;

      return;

    }

  cudaGetLastError ();

  dev_copy_k << < dev_blocks (n), 256, 0, g_stream >> > (a, b, n);

  cudaStreamSynchronize (g_stream);

  prof.arr_time += prof_now () - t0;

  prof.arr_calls++;

}



static double
dev_maxmin (const double *a, size_t n, int want_max)
{

  double *d_out = NULL;

  if (cudaMallocManaged (&d_out, sizeof (double)) != cudaSuccess)

    return (0.0);

  dev_maxmin_k << < 1, 256, 0, g_stream >> > (a, n, want_max, d_out);

  cudaStreamSynchronize (g_stream);

  const double r = d_out[0];

  cudaFree (d_out);

  return (r);

}



extern "C" double
olliptic_dev_max (const double *a, size_t n)
{

  return (dev_maxmin (a, n, 1));

}



extern "C" double
olliptic_dev_min (const double *a, size_t n)
{

  return (dev_maxmin (a, n, 0));

}





bool
olliptic_cuda_init ()
{

  if (cuda_ready)

    return (true);

  int ndev = 0;

  if (cudaGetDeviceCount (&ndev) != cudaSuccess || ndev < 1)

    return (false);

  cudaDeviceProp prop;

  if (cudaGetDeviceProperties (&prop, 0) != cudaSuccess)

    return (false);

  printf ("Olliptic CUDA: device 0 = %s (%.1f MiB), compute capability %d.%d\n",

	  prop.name, prop.totalGlobalMem / 1048576.0, prop.major, prop.minor);

  // non-blocking stream for all kernels (graph capture must not use the

  // legacy default stream)

  if (cudaStreamCreateWithFlags (&g_stream, cudaStreamNonBlocking)

      != cudaSuccess)

    g_stream = 0;

  cuda_ready = true;

  atexit (olliptic_cuda_profile_report);

  return (true);

}





dev_tables *
olliptic_cuda_domain_tables (void **slot, const int *h_ijk, const int *h_I,
			     const int *h_J, const int *h_K, int n)
{

  if (*slot != NULL)

    return ((dev_tables *) *slot);

  dev_tables *t = new dev_tables;

  t->n = n;

  cudaMallocManaged (&t->ijk, n * sizeof (int));

  cudaMallocManaged (&t->I, n * sizeof (int));

  cudaMallocManaged (&t->J, n * sizeof (int));

  cudaMallocManaged (&t->K, n * sizeof (int));

  memcpy (t->ijk, h_ijk, n * sizeof (int));

  memcpy (t->I, h_I, n * sizeof (int));

  memcpy (t->J, h_J, n * sizeof (int));

  memcpy (t->K, h_K, n * sizeof (int));

  *slot = t;

  return (t);

}





static void
launch_smooth_diagonal (const dev_grid & g, const dev_tables & t,

			const dev_fields & f, int sd)
{

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;

  const int total = (j1 - j0) * (k1 - k0);

  // one anti-diagonal holds only (j1-j0)*(k1-k0) threads (65^2 = 4225 for

  // the production grid): small blocks spread those threads over more SMs

  // instead of leaving most of the 36 SMs idle (OLLIPTIC_BLK overrides)

  static int threads = 0;

  if (threads == 0)
    {

      const char *e = getenv ("OLLIPTIC_BLK");

      threads = (e != NULL) ? atoi (e) : 64;

      if (threads < 32 || threads > 1024)

	threads = 64;

    }

  const int blocks = (total + threads - 1) / threads;

  smooth_wf_kernel << < blocks, threads, 0, g_stream >> > (g, f, t.ijk, sd);

}





// return (capturing on first use) the graph holding every anti-diagonal

// launch of one sweep for this box; the graph bakes in the field pointers,

// which are stable for the whole solve (garray buffers are allocated in

// Make and never moved), so it is captured once and replayed afterwards

static const graph_entry *
olliptic_cuda_smooth_graph (const dev_grid & g, const dev_tables & t,

			    const dev_fields & f, bool *ok)
{

  for (size_t q = 0; q < graph_cache.size (); q++)

    if (same_box (graph_cache[q], g, f, t.ijk))

      return (&graph_cache[q]);


  const int i0 = g.bfx, i1 = g.nx - g.bfx;

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;


  cudaGraph_t graph = NULL;

  if (cudaStreamBeginCapture (g_stream, cudaStreamCaptureModeThreadLocal)

      != cudaSuccess)

    {

      *ok = false;

      cudaGetLastError ();

      return (NULL);

    }

  int nodes = 0;

  for (int sd = i0 + j0 + k0; sd <= (i1 - 1) + (j1 - 1) + (k1 - 1); sd++)

    {

      launch_smooth_diagonal (g, t, f, sd);

      nodes++;

    }

  if (cudaStreamEndCapture (g_stream, &graph) != cudaSuccess || graph == NULL)

    {

      *ok = false;

      cudaGetLastError ();

      return (NULL);

    }


  graph_entry e;

  e.g = g;

  e.f = f;

  e.ijk = t.ijk;

  e.n_nodes = nodes;

  if (cudaGraphInstantiate (&e.exec, graph, 0) != cudaSuccess)

    {

      cudaGraphDestroy (graph);

      *ok = false;

      cudaGetLastError ();

      return (NULL);

    }

  cudaGraphDestroy (graph);

  graph_captures++;

  e.exec = e.exec;		// keep the handle

  graph_cache.push_back (e);

  *ok = true;

  return (&graph_cache.back ());

}





void
olliptic_cuda_smooth (const dev_grid & g, const dev_tables & t,

		      const dev_fields & f, double *norms)
{

  const int i0 = g.bfx, i1 = g.nx - g.bfx;

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;

  const double t0 = prof_now ();

  bool ok = true;

  const graph_entry *e = olliptic_cuda_smooth_graph (g, t, f, &ok);


  if (ok && e != NULL)

    {

      // one launch enqueues all ~270 anti-diagonal kernels of the sweep

      cudaGraphLaunch (e->exec, g_stream);

      graph_replays++;

    }

  else

    {

      // fallback: individual launches (also re-arms the graph for the

      // next call, which captures again)

      for (int sd = i0 + j0 + k0; sd <= (i1 - 1) + (j1 - 1) + (k1 - 1); sd++)

	launch_smooth_diagonal (g, t, f, sd);

    }

  prof.smooth_diags += (i1 - i0) + (j1 - j0) + (k1 - k0) - 2;

  cudaStreamSynchronize (g_stream);

  const double t1 = prof_now ();

  prof.smooth_time += t1 - t0;

  // norms 在调用方是主机栈数组，内核不能直接写；用 managed 缓冲承接后同步拷回
  // norms is a host stack array in the caller; the kernel writes a managed
  // buffer instead and the values are copied back after the synchronisation
  double *d_norms = NULL;

  if (cudaMallocManaged (&d_norms, 3 * sizeof (double)) == cudaSuccess)
    {

      norms_kernel << < 1, 256, 0, g_stream >> > (f.r0, g.inter, g.n,
						  d_norms);

      cudaStreamSynchronize (g_stream);

      norms[0] = d_norms[0];

      norms[1] = d_norms[1];

      norms[2] = d_norms[2];

      cudaFree (d_norms);

    }

  prof.norms_time += prof_now () - t1;

  prof.smooth_calls++;

}





void
olliptic_cuda_residual (const dev_grid & g, const dev_tables & t,

			const dev_fields & f, double *norms)
{

  const int i0 = g.bfx, i1 = g.nx - g.bfx;

  const int j0 = g.bfy, j1 = g.ny - g.bfy;

  const int k0 = g.bfz, k1 = g.nz - g.bfz;

  const int nix = i1 - i0;

  const int nij = nix * (j1 - j0);

  const int total = nij * (k1 - k0);

  const int threads = 256;

  const int blocks = (total + threads - 1) / threads;

  const double t0 = prof_now ();

  residual_kernel << < blocks, threads, 0, g_stream >> > (g, f, t.ijk);

  // 同上：norms 是主机指针，改由 managed 缓冲承接后拷回
  // same as above: norms is a host pointer, use a managed buffer
  double *d_norms = NULL;

  if (cudaMallocManaged (&d_norms, 3 * sizeof (double)) == cudaSuccess)
    {

      norms_kernel << < 1, 256, 0, g_stream >> > (f.r0, g.inter, g.n,
						  d_norms);

      cudaStreamSynchronize (g_stream);

      norms[0] = d_norms[0];

      norms[1] = d_norms[1];

      norms[2] = d_norms[2];

      cudaFree (d_norms);

    }

  prof.residual_time += prof_now () - t0;

  prof.residual_calls++;

}





void
olliptic_cuda_transfer (const dev_transfer & d)
{

  const int total = d.te - d.tb;

  if (total <= 0)

    return;

  const int threads = 256;

  const int blocks = (total + threads - 1) / threads;

  const double t0 = prof_now ();

  transfer_kernel << < blocks, threads, 0, g_stream >> > (d);

  cudaStreamSynchronize (g_stream);

  prof.transfer_time += prof_now () - t0;

  prof.transfer_calls++;

}





void
olliptic_cuda_boundary (const dev_boundary & b)
{

  const int total = b.te - b.tb;

  if (total <= 0)

    return;

  const int threads = 256;

  const int blocks = (total + threads - 1) / threads;

  const double t0 = prof_now ();

  boundary_kernel << < blocks, threads, 0, g_stream >> > (b);

  cudaStreamSynchronize (g_stream);

  prof.boundary_time += prof_now () - t0;

  prof.boundary_calls++;

}
