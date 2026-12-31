//=========================== Olliptic olliptic_cuda.h ===================//
//
//  Host-side interface of the CUDA kernels (OLLIPTIC_CUDA builds).
//
//============================ AMSS-NCKU 2026 ===========================//


#ifndef OLLIPTIC_CUDA_H

#define OLLIPTIC_CUDA_H



#ifdef OLLIPTIC_CUDA



// equations ported to the device (others fall back to the host)

enum dev_equation
{ DEV_POISSON, DEV_BRILL, DEV_PUNCTURES, DEV_PUNCTURES_SF,
  DEV_EQ_UNSUPPORTED
};



// per-box parameters shared by the interior point kernels

struct dev_grid
{

  int nx, ny, nz;		// box size including ghost zones

  int bfx, bfy, bfz;		// ghost width (order/2)

  int inter;			// linear start of the interior block

  int n;			// total number of points

  double idx, idy, idz;

  double idx2, idy2, idz2;

  double i180;

  int order;			// 2 / 4 / 6 / 8

  int eq;			// dev_equation

};



// variable / residual / source / coefficient fields of one box

struct dev_fields
{

  double *u0;			// variable (index var_index[0])

  double *r0;			// residual

  double *s0;			// source rho

  double *c0, *c1, *c2, *c3;	// coefficient fields (equation dependent)

};



// cached unified-memory copies of the domain index tables of one box

struct dev_tables
{

  int *ijk;			// standard (i,j,k) -> custom linear

  int *I, *J, *K;		// custom linear -> standard i/j/k

  int n;

};



// initialise the device; false when no usable GPU is present

bool olliptic_cuda_init ();



// unified copies of a box's four index tables (allocated on first use)

dev_tables *olliptic_cuda_domain_tables (void **slot, const int *h_ijk,
					    const int *h_I, const int *h_J,
					    const int *h_K, int n);
// one Gauss-Seidel-Newton sweep in anti-diagonal wavefront order;

// writes the residual and the raw norms (l1, l2, linf) in norms[3]

void olliptic_cuda_smooth (const dev_grid & g, const dev_tables & t,
			   const dev_fields & f, double *norms);



// residual evaluation (App_Ell_Operator); raw norms in norms[3]

void olliptic_cuda_residual (const dev_grid & g, const dev_tables & t,
			     const dev_fields & f, double *norms);



// grid transfer (function::Transferir): interpolate every target point of

// [tb,te) from the source box, with the original Is_In_Nb / Is_In / to_zero

// fallbacks

struct dev_transfer
{

  // target box

  double *dst;

  int tb, te;

  int *tI, *tJ, *tK;		// linear -> (i,j,k) tables of the target

  double t_xi, t_yi, t_zi;	// origins (x = xi + i*dx)

  double t_dx, t_dy, t_dz;


  // source box

  const double *src;

  const int *s_ijk;

  int s_nx, s_ny, s_nz;

  double s_xi, s_yi, s_zi, s_dx, s_dy, s_dz;

  double s_xl, s_xh, s_yl, s_yh, s_zl, s_zh;	// Is_In bounds

  double s_nxl, s_nxh, s_nyl, s_nyh, s_nzl, s_nzh;	// Is_In_Nb bounds


  int lagrange;			// 0 = linear, 1 = lagrange

  int ord;			// lagrange order

  int all_flag;

  int to_zero_flag;

};

void olliptic_cuda_transfer (const dev_transfer & d);



// Robin boundary Newton step for one boundary range (nterms = 1/2/3 terms:

// face / edge / corner); update = 1 writes U, update = 0 writes the

// boundary operator into P (App_Boundary_Operator)

struct dev_boundary
{

  double *U;			// field (read, written when update)

  double *P;			// partner: S for update, R for operator

  int update;

  int tb, te;

  int *tI, *tJ, *tK;

  double t_xi, t_yi, t_zi;

  double t_dx, t_dy, t_dz;

  const int *ijk;

  int nx, ny, nz;

  int daxis[3];			// 0/1/2 = derivative along x/y/z

  double ipn;

  int nterms;

  int dorder;			// 2 -> dx2 branches, 4/6/8 -> dx4 branches

  int dbg;			// nonzero prints the first point's terms


};

void olliptic_cuda_boundary (const dev_boundary & b);



#endif // OLLIPTIC_CUDA

#endif // OLLIPTIC_CUDA_H
