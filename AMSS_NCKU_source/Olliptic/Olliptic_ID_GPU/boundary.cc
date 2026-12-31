#include "elliptic.h"

#ifdef OLLIPTIC_CUDA
#include "olliptic_cuda.h"
#endif





void
elliptic::Set_Boundary ()
{




  if (source_names.size () > 0)
    {

      vars.Set_Iterator (source_names, BOUNDARY);

      do
	{

	  double x = vars.Get_x (source_names[0]);

	  double y = vars.Get_y (source_names[0]);

	  double z = vars.Get_z (source_names[0]);


	  for (size_t iv = 0; iv < var_names.size (); iv++)
	    {


	      if (boundary == ROBIN)

		vars.Set_val (boundary_coeff[iv], source_names);

	      else
		{
		  stringstream stage_var;

		  stage_var << iv;

		  vars.Set_val ((this->*Boundary[iv]) (x, y, z),
				"rho" + stage_var.str ());


		}
	    }



	}
      while (vars.End (source_names));
    }



  for (size_t i = 0; i < var_names.size (); i++)
    {

      vars.Set_Iterator (var_names[i], ALL);

      do
	{


	  double x = vars.Get_x (var_names[i]);

	  double y = vars.Get_y (var_names[i]);

	  double z = vars.Get_z (var_names[i]);


	  vars.Set_val ((this->*Boundary[i]) (x, y, z), var_names[i]);


	}
      while (vars.End (var_names[i]));

    }



}








#ifdef OLLIPTIC_CUDA

//== GPU Robin boundary ==//



// one kernel launch for the boundary range [tb,te); tb < 0 takes the range

// from the iterator of the given face

static void
Boundary_Cuda_Call (elliptic * E, function * U, function * P,

		    t_iterator face, int nterms, const int *axes,

		    size_t pn, int update, size_t order, int tb = -1,

		    int te = -1)
{

  if (tb < 0)
    {

      U->Set_Iterator (face);

      tb = U->Get_Index ();

      te = U->Get_Index_End ();

    }

  if (te <= tb)

    return;

  domain *dd = U->Get_domain ();

  dev_boundary b;

  b.U = U->Get_Data ();

  b.P = P->Get_Data ();

  b.update = update;

  b.tb = tb;

  b.te = te;

  dev_tables *t = olliptic_cuda_domain_tables (&dd->cuda_tables_ptr, dd->Get_ijk_ptr (),

					     dd->Get_I_ptr (),

					     dd->Get_J_ptr (),

					     dd->Get_K_ptr (),

					     dd->Get_N_pts ());

  b.tI = t->I;

  b.tJ = t->J;

  b.tK = t->K;

  b.t_xi = dd->Get_xi ();

  b.t_yi = dd->Get_yi ();

  b.t_zi = dd->Get_zi ();

  b.t_dx = dd->Get_dx ();

  b.t_dy = dd->Get_dy ();

  b.t_dz = dd->Get_dz ();

  b.ijk = t->ijk;

  b.nx = int (U->Get_nx ());

  b.ny = int (U->Get_ny ());

  b.nz = int (U->Get_nz ());

  for (int q = 0; q < nterms; q++)

    b.daxis[q] = axes[q];

  b.ipn = 1.0 / double (pn);

  b.nterms = nterms;

  // stencil order of this box (coarse levels use order 2)

  const size_t box_order = U->Get_domain ()->Get_order ();

  b.dorder = (box_order == 2) ? 2 : 4;

  b.dbg = 0;

  olliptic_cuda_boundary (b);

  (void) E;

}





// U-updating kernel for a whole face: the ghost layers are processed one

// after another (stencils couple layers), points of a layer in parallel

static void
Boundary_Cuda_Face_Layered (elliptic * E, function * U, function * P,

			    t_iterator face, int axis, size_t pn,

			    size_t order)
{

  U->Set_Iterator (face);

  const int te = U->Get_Index_End ();

  int tb = U->Get_Index ();

  if (te <= tb)

    return;

  domain *dd = U->Get_domain ();

  dev_tables *t = olliptic_cuda_domain_tables (&dd->cuda_tables_ptr, dd->Get_ijk_ptr (),

					     dd->Get_I_ptr (),

					     dd->Get_J_ptr (),

					     dd->Get_K_ptr (),

					     dd->Get_N_pts ());

  while (tb < te)
    {

      const int layer = (axis == 0) ? t->I[tb]
	: ((axis == 1) ? t->J[tb] : t->K[tb]);

      int p = tb + 1;

      while (p < te)
	{

	  const int lv = (axis == 0) ? t->I[p]
	    : ((axis == 1) ? t->J[p] : t->K[p]);

	  if (lv != layer)

	    break;

	  p++;

	}

      int a1[1];

      a1[0] = axis;

      Boundary_Cuda_Call (E, U, P, face, 1, a1, pn, 1, order, tb, p);

      tb = p;

    }

}



// GPU version of App_Bound (ROBIN): faces on the device, edges and corners

// on the host

void elliptic::App_Bound_Cuda (size_t ll, size_t ibox)
{

  for (size_t iv = 0; iv < var_names.size (); iv++)
    {

      function *U = vars.Get_function (ll, ibox, var_names[iv]);

      function *S = vars.Get_function (ll, ibox, source_names[iv]);

      size_t pn = falloff_n[iv];

      const int bxi = U->Get_domain ()->Get_Bound_Xi ();

      const int bxf = U->Get_domain ()->Get_Bound_Xf ();

      const int byi = U->Get_domain ()->Get_Bound_Yi ();

      const int byf = U->Get_domain ()->Get_Bound_Yf ();

      const int bzi = U->Get_domain ()->Get_Bound_Zi ();

      const int bzf = U->Get_domain ()->Get_Bound_Zf ();


      // faces on the device, layered in the original visit order

      if (bxi == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_XI, 0, pn, order);

      if (bxf == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_XF, 0, pn, order);

      if (byi == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_YI, 1, pn, order);

      if (byf == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_YF, 1, pn, order);

      if (bzi == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_ZI, 2, pn, order);

      if (bzf == -1) Boundary_Cuda_Face_Layered (this, U, S, FACE_ZF, 2, pn, order);


      // edges and corners stay on the host

      if (bxi == -1 && byi == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, U, EDGE_XIYI, pn, S);
      if (bxi == -1 && byf == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, U, EDGE_XIYF, pn, S);
      if (bxf == -1 && byi == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, U, EDGE_XFYI, pn, S);
      if (bxf == -1 && byf == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, U, EDGE_XFYF, pn, S);
      if (bxi == -1 && bzi == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_XIZI, pn, S);
      if (bxi == -1 && bzf == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_XIZF, pn, S);
      if (bxf == -1 && bzi == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_XFZI, pn, S);
      if (bxf == -1 && bzf == -1) Boundary_Edge (&function::Dx, &function::duDx, &function::Get_X, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_XFZF, pn, S);
      if (byi == -1 && bzi == -1) Boundary_Edge (&function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_YIZI, pn, S);
      if (byi == -1 && bzf == -1) Boundary_Edge (&function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_YIZF, pn, S);
      if (byf == -1 && bzi == -1) Boundary_Edge (&function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_YFZI, pn, S);
      if (byf == -1 && bzf == -1) Boundary_Edge (&function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, EDGE_YFZF, pn, S);

      if (bxi == -1 && byi == -1 && bzi == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XIYIZI, pn, S);
      if (bxi == -1 && byi == -1 && bzf == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XIYIZF, pn, S);
      if (bxf == -1 && byi == -1 && bzi == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XFYIZI, pn, S);
      if (bxf == -1 && byi == -1 && bzf == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XFYIZF, pn, S);
      if (bxi == -1 && byf == -1 && bzi == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XIYFZI, pn, S);
      if (bxi == -1 && byf == -1 && bzf == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XIYFZF, pn, S);
      if (bxf == -1 && byf == -1 && bzi == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XFYFZI, pn, S);
      if (bxf == -1 && byf == -1 && bzf == -1) Boundary_Corner (&function::Dx, &function::duDx, &function::Get_X, &function::Dy, &function::duDy, &function::Get_Y, &function::Dz, &function::duDz, &function::Get_Z, U, CORNER_XFYFZF, pn, S);

    }

}






// same enumeration for App_Boundary_Operator (operator value into R)

void elliptic::App_Boundary_Operator_Cuda (size_t ll, size_t ibox)
{

  for (size_t iv = 0; iv < var_names.size (); iv++)
    {

      function *U = vars.Get_function (ll, ibox, var_names[iv]);

      stringstream stage_var;

      stage_var << iv;

      function *R = vars.Get_function (ll, ibox, "r" + stage_var.str ());

      size_t pn = falloff_n[iv];

      const int bxi = U->Get_domain ()->Get_Bound_Xi ();

      const int bxf = U->Get_domain ()->Get_Bound_Xf ();

      const int byi = U->Get_domain ()->Get_Bound_Yi ();

      const int byf = U->Get_domain ()->Get_Bound_Yf ();

      const int bzi = U->Get_domain ()->Get_Bound_Zi ();

      const int bzf = U->Get_domain ()->Get_Bound_Zf ();


      int a1[1];

      if (bxi == -1) { a1[0]=0; Boundary_Cuda_Call (this, U, R, FACE_XI, 1, a1, pn, 0, order); }

      if (bxf == -1) { a1[0]=0; Boundary_Cuda_Call (this, U, R, FACE_XF, 1, a1, pn, 0, order); }

      if (byi == -1) { a1[0]=1; Boundary_Cuda_Call (this, U, R, FACE_YI, 1, a1, pn, 0, order); }

      if (byf == -1) { a1[0]=1; Boundary_Cuda_Call (this, U, R, FACE_YF, 1, a1, pn, 0, order); }

      if (bzi == -1) { a1[0]=2; Boundary_Cuda_Call (this, U, R, FACE_ZI, 1, a1, pn, 0, order); }

      if (bzf == -1) { a1[0]=2; Boundary_Cuda_Call (this, U, R, FACE_ZF, 1, a1, pn, 0, order); }


      int a2[2];

      if (bxi == -1 && byi == -1) { a2[0]=0; a2[1]=1; Boundary_Cuda_Call (this, U, R, EDGE_XIYI, 2, a2, pn, 0, order); }

      if (bxi == -1 && byf == -1) { a2[0]=0; a2[1]=1; Boundary_Cuda_Call (this, U, R, EDGE_XIYF, 2, a2, pn, 0, order); }

      if (bxf == -1 && byi == -1) { a2[0]=0; a2[1]=1; Boundary_Cuda_Call (this, U, R, EDGE_XFYI, 2, a2, pn, 0, order); }

      if (bxf == -1 && byf == -1) { a2[0]=0; a2[1]=1; Boundary_Cuda_Call (this, U, R, EDGE_XFYF, 2, a2, pn, 0, order); }

      if (bxi == -1 && bzi == -1) { a2[0]=0; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_XIZI, 2, a2, pn, 0, order); }

      if (bxi == -1 && bzf == -1) { a2[0]=0; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_XIZF, 2, a2, pn, 0, order); }

      if (bxf == -1 && bzi == -1) { a2[0]=0; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_XFZI, 2, a2, pn, 0, order); }

      if (bxf == -1 && bzf == -1) { a2[0]=0; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_XFZF, 2, a2, pn, 0, order); }

      if (byi == -1 && bzi == -1) { a2[0]=1; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_YIZI, 2, a2, pn, 0, order); }

      if (byi == -1 && bzf == -1) { a2[0]=1; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_YIZF, 2, a2, pn, 0, order); }

      if (byf == -1 && bzi == -1) { a2[0]=1; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_YFZI, 2, a2, pn, 0, order); }

      if (byf == -1 && bzf == -1) { a2[0]=1; a2[1]=2; Boundary_Cuda_Call (this, U, R, EDGE_YFZF, 2, a2, pn, 0, order); }


      int a3[3];

      a3[0]=0; a3[1]=1; a3[2]=2;

      if (bxi == -1 && byi == -1 && bzi == -1) Boundary_Cuda_Call (this, U, R, CORNER_XIYIZI, 3, a3, pn, 0, order);

      if (bxi == -1 && byi == -1 && bzf == -1) Boundary_Cuda_Call (this, U, R, CORNER_XIYIZF, 3, a3, pn, 0, order);

      if (bxf == -1 && byi == -1 && bzi == -1) Boundary_Cuda_Call (this, U, R, CORNER_XFYIZI, 3, a3, pn, 0, order);

      if (bxf == -1 && byi == -1 && bzf == -1) Boundary_Cuda_Call (this, U, R, CORNER_XFYIZF, 3, a3, pn, 0, order);

      if (bxi == -1 && byf == -1 && bzi == -1) Boundary_Cuda_Call (this, U, R, CORNER_XIYFZI, 3, a3, pn, 0, order);

      if (bxi == -1 && byf == -1 && bzf == -1) Boundary_Cuda_Call (this, U, R, CORNER_XIYFZF, 3, a3, pn, 0, order);

      if (bxf == -1 && byf == -1 && bzi == -1) Boundary_Cuda_Call (this, U, R, CORNER_XFYFZI, 3, a3, pn, 0, order);

      if (bxf == -1 && byf == -1 && bzf == -1) Boundary_Cuda_Call (this, U, R, CORNER_XFYFZF, 3, a3, pn, 0, order);

    }

}

#endif



void
elliptic::App_Symmetry (function * U)
{




  if (U->Get_domain ()->Get_Bound_Xf () == -2)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_x ();

      int nx = U->Get_domain ()->Get_Nx ();

      t_iterator bound[] = { FACE_XF,

	CORNER_XFYIZI,
	CORNER_XFYIZF,

	CORNER_XFYFZI,
	CORNER_XFYFZF,


	EDGE_XFYI,
	EDGE_XFYF,

	EDGE_XFZI,
	EDGE_XFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (2 * (nx - 1 - buf) - i, j, k);


	    }
	  while (U->End ());

	}


    }


  else
   if (U->Get_domain ()->Get_Bound_Xf () == -3)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_x ();

      int nx = U->Get_domain ()->Get_Nx ();

      int ny = U->Get_domain ()->Get_Nx ();

      t_iterator bound[] = { FACE_XF,

	CORNER_XFYIZI,
	CORNER_XFYIZF,

	CORNER_XFYFZI,
	CORNER_XFYFZF,


	EDGE_XFYI,
	EDGE_XFYF,

	EDGE_XFZI,
	EDGE_XFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (2 * (nx - 1 - buf) - i, ny - 1 - j, k);


	    }
	  while (U->End ());

	}


    }








  if (U->Get_domain ()->Get_Bound_Yf () == -2)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_y ();

      int ny = U->Get_domain ()->Get_Ny ();


      t_iterator bound[] = { FACE_YF,

	CORNER_XIYFZI,
	CORNER_XFYFZI,

	CORNER_XIYFZF,
	CORNER_XFYFZF,


	EDGE_XIYF,
	EDGE_XFYF,

	EDGE_YFZI,
	EDGE_YFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (i, 2 * (ny - 1 - buf) - j, k);


	    }
	  while (U->End ());

	}


    }


  else

   if (U->Get_domain ()->Get_Bound_Yf () == -3)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_y ();

      int ny = U->Get_domain ()->Get_Ny ();

      int nz = U->Get_domain ()->Get_Nz ();


      t_iterator bound[] = { FACE_YF,

	CORNER_XIYFZI,
	CORNER_XFYFZI,

	CORNER_XIYFZF,
	CORNER_XFYFZF,


	EDGE_XIYF,
	EDGE_XFYF,

	EDGE_YFZI,
	EDGE_YFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (i, 2 * (ny - 1 - buf) - j, nz - 1 - k);


	    }
	  while (U->End ());

	}


    }








  if (U->Get_domain ()->Get_Bound_Zf () == -2)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_z ();

      int nz = U->Get_domain ()->Get_Nz ();

      t_iterator bound[] = { FACE_ZF,

	CORNER_XIYIZF,
	CORNER_XFYIZF,

	CORNER_XIYFZF,
	CORNER_XFYFZF,


	EDGE_XIZF,
	EDGE_XFZF,

	EDGE_YIZF,
	EDGE_YFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (i, j, 2 * (nz - 1 - buf) - k);


	    }
	  while (U->End ());

	}


    }


  else
   if (U->Get_domain ()->Get_Bound_Zf () == -3)
    {


      int i,
        j,
        k;

      int buf = U->Get_domain ()->Get_buffer_z ();

      int nx = U->Get_domain ()->Get_Nx ();

      int nz = U->Get_domain ()->Get_Nz ();

      t_iterator bound[] = { FACE_ZF,

	CORNER_XIYIZF,
	CORNER_XFYIZF,

	CORNER_XIYFZF,
	CORNER_XFYFZF,


	EDGE_XIZF,
	EDGE_XFZF,

	EDGE_YIZF,
	EDGE_YFZF
      };


      for (size_t ib = 0; ib < 9; ib++)
	{

	  U->Set_Iterator (bound[ib]);

	  do
	    {


	      U->Get_MIndex (i, j, k);

	      *U = U->Get_val (nx - 1 - i, j, 2 * (nz - 1 - buf) - k);


	    }
	  while (U->End ());

	}


    }




  U->Sync ();



}





void elliptic::App_Bound (size_t ll, size_t ibox)
{

#ifdef OLLIPTIC_CUDA

  // GPU Robin boundary (OLLIPTIC_NO_GPU_BOUND forces the host path)

  if (Cuda_Box (ll, ibox) && boundary == ROBIN

      && getenv ("OLLIPTIC_NO_GPU_BOUND") == NULL)
    {

      App_Bound_Cuda (ll, ibox);

      return;

    }

#endif


  for (size_t iv = 0; iv < var_names.size (); iv++)
    {

      function *U = vars.Get_function (ll, ibox, var_names[iv]);

      function *S = vars.Get_function (ll, ibox, source_names[iv]);

      size_t pn = falloff_n[iv];

      if (boundary == ROBIN)

	{



	  if (U->Get_domain ()->Get_Bound_Xi () == -1)

	    Boundary_Face (&function::Dx,
			   &function::duDx,
			   &function::Get_X, U, FACE_XI, pn, S);



	  if (U->Get_domain ()->Get_Bound_Xf () == -1)

	    Boundary_Face (&function::Dx,
			   &function::duDx,
			   &function::Get_X, U, FACE_XF, pn, S);



	  if (U->Get_domain ()->Get_Bound_Yi () == -1)

	    Boundary_Face (&function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, FACE_YI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Yf () == -1)

	    Boundary_Face (&function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, FACE_YF, pn, S);





	  if (U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Face (&function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, FACE_ZI, pn, S);



	  if (U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Face (&function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, FACE_ZF, pn, S);





	  //  XY //

	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, EDGE_XIYI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, EDGE_XIYF, pn, S);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, EDGE_XFYI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dy,
			   &function::duDy,
			   &function::Get_Y, U, EDGE_XFYF, pn, S);




	  //  XZ //

	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_XIZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_XIZF, pn, S);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Edge (&function::Dx,
			   &function::duDx,
			   &function::Get_X,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_XFZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)
	    {

	      Boundary_Edge (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, EDGE_XFZF, pn, S);


	    }



	  //  YZ //

	  if (U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Edge (&function::Dy,
			   &function::duDy,
			   &function::Get_Y,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_YIZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Edge (&function::Dy,
			   &function::duDy,
			   &function::Get_Y,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_YIZF, pn, S);




	  if (U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Edge (&function::Dy,
			   &function::duDy,
			   &function::Get_Y,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_YFZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Edge (&function::Dy,
			   &function::duDy,
			   &function::Get_Y,
			   &function::Dz,
			   &function::duDz,
			   &function::Get_Z, U, EDGE_YFZF, pn, S);




	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XIYIZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XIYIZF, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XFYIZI, pn, S);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XFYIZF, pn, S);





	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XIYFZI, pn, S);




	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XIYFZF, pn, S);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XFYFZI, pn, S);





	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    Boundary_Corner (&function::Dx,
			     &function::duDx,
			     &function::Get_X,
			     &function::Dy,
			     &function::duDy,
			     &function::Get_Y,
			     &function::Dz,
			     &function::duDz,
			     &function::Get_Z, U, CORNER_XFYFZF, pn, S);


	}
      else
       if (boundary == DIRICHLET)

	{



	  U->Set_Iterator (BOUNDARY);
	  S->Set_Iterator (BOUNDARY);


	  do
	    {


	      *U = S->Get_val ();

	      S->Next ();



	    }
	  while (U->End ());




	}

      else
       if (boundary == ASYMPTOTIC)

	{


	  size_t i,j,k;

	  double x,y,z, r, coeffB;



	  i = U->Get_nx () / 2;

	  j = U->Get_ny () / 2;

	  k = U->Get_order () / 2;

	  x = U->Get_x (i, j, k);

	  y = U->Get_y (i, j, k);

	  z = U->Get_z (i, j, k);

	  r = sqrt (x * x + y * y + z * z);

	  coeffB = (U->Get_val (i, j, k) - S->Get_val (i, j, k)) * pow (r,double (pn));



	  U->Set_Iterator (BOUNDARY);
	  S->Set_Iterator (BOUNDARY);

	  do
	    {


	      x = U->Get_x ();

	      y = U->Get_y ();

	      z = U->Get_z ();


	      *U = coeffB / sqrt (x * x + y * y + z * z) + S->Get_val ();


	      S->Next ();



	    }
	  while (U->End ());










	}


      else
	{


	  cout << "Error: wrong boundary set" << endl;

	  exit (1);


	}
    }

}






void
Boundary_Face (double (function::*dxu) (void),
	       double (function::*du) (void),
	       double (function::*cd) (void),
	       function * U, t_iterator face, size_t pn, function * S)
{




  double ipn = 1.0 / double (pn);



  U->Set_Iterator (face);

  S->Set_Iterator (face);

  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;



      double F =
	r2 * ipn * (U->*dxu) () / (U->*cd) () + U->Get_val () - S->Get_val ();

      double dF = r2 * ipn * (U->*du) () / (U->*cd) () + 1.0;


      U->Set (U->Get_val () - F / dF);



      S->Next ();


    }
  while (U->End ());



}









void
Boundary_Edge (double (function::*dxu1) (void),
	       double (function::*du1) (void),
	       double (function::*cd1) (void),
	       double (function::*dxu2) (void),
	       double (function::*du2) (void),
	       double (function::*cd2) (void),
	       function * U, t_iterator face, size_t pn, function * S)
{




  double ipn = 1.0 / double (pn);




  U->Set_Iterator (face);

  S->Set_Iterator (face);

  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;


      double F = r2 * ipn * ((U->*dxu1) () / (U->*cd1) () +
			     (U->*dxu2) () / (U->*cd2) ()) + U->Get_val () -
	S->Get_val ();

      double dF = r2 * ipn * ((U->*du1) () / (U->*cd1) () +
			      (U->*du2) () / (U->*cd2) ()) + 1.0;




      U->Set (U->Get_val () - F / dF);




      S->Next ();

    }
  while (U->End ());



}







void
Boundary_Corner (double (function::*dxu1) (void),
		 double (function::*du1) (void),
		 double (function::*cd1) (void),
		 double (function::*dxu2) (void),
		 double (function::*du2) (void),
		 double (function::*cd2) (void),
		 double (function::*dxu3) (void),
		 double (function::*du3) (void),
		 double (function::*cd3) (void),
		 function * U, t_iterator face, size_t pn, function * S)
{



  double ipn = 1.0 / double (pn);



  U->Set_Iterator (face);

  S->Set_Iterator (face);


  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;


      double F = r2 * ipn * ((U->*dxu1) () / (U->*cd1) () +
			     (U->*dxu2) () / (U->*cd2) () +
			     (U->*dxu3) () / (U->*cd3) ()) + U->Get_val () -
	S->Get_val ();

      double dF = r2 * ipn * ((U->*du1) () / (U->*cd1) () +
			      (U->*du2) () / (U->*cd2) () +
			      (U->*du3) () / (U->*cd3) ()) + 1.0;

      U->Set (U->Get_val () - F / dF);



      S->Next ();
    }
  while (U->End ());






}








//==  Solo se aplica el operador no se ==//
//==  actualiza el valor de la funcion ==//





void
elliptic::App_Boundary_Operator (size_t ll, size_t ibox)
{

#ifdef OLLIPTIC_CUDA

  if (Cuda_Box (ll, ibox) && boundary == ROBIN

      && getenv ("OLLIPTIC_NO_GPU_BOUND") == NULL

      && getenv ("OLLIPTIC_NO_GPU_BNDOP") == NULL)
    {

      App_Boundary_Operator_Cuda (ll, ibox);

      return;

    }

#endif



  for (size_t iv = 0; iv < var_names.size (); iv++)
    {

      function *U = vars.Get_function (ll, ibox, var_names[iv]);

      stringstream stage_var;

      stage_var << iv;

      function *R = vars.Get_function (ll, ibox, "r" + stage_var.str ());


      size_t pn = falloff_n[iv];



      if (boundary == ROBIN)

	{



	  if (U->Get_domain ()->Get_Bound_Xi () == -1)

	    App_Boundary_Face (&function::Dx,
			       &function::duDx,
			       &function::Get_X, U, FACE_XI, pn, R);



	  if (U->Get_domain ()->Get_Bound_Xf () == -1)

	    App_Boundary_Face (&function::Dx,
			       &function::duDx,
			       &function::Get_X, U, FACE_XF, pn, R);



	  if (U->Get_domain ()->Get_Bound_Yi () == -1)

	    App_Boundary_Face (&function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, FACE_YI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Yf () == -1)

	    App_Boundary_Face (&function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, FACE_YF, pn, R);





	  if (U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Face (&function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, FACE_ZI, pn, R);



	  if (U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Face (&function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, FACE_ZF, pn, R);





	  //  XY //

	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, EDGE_XIYI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, EDGE_XIYF, pn, R);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, EDGE_XFYI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dy,
			       &function::duDy,
			       &function::Get_Y, U, EDGE_XFYF, pn, R);




	  //  XZ //

	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_XIZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_XIZF, pn, R);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Edge (&function::Dx,
			       &function::duDx,
			       &function::Get_X,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_XFZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)
	    {

	      App_Boundary_Edge (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, EDGE_XFZF, pn, R);


	    }



	  //  YZ //

	  if (U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Edge (&function::Dy,
			       &function::duDy,
			       &function::Get_Y,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_YIZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Edge (&function::Dy,
			       &function::duDy,
			       &function::Get_Y,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_YIZF, pn, R);




	  if (U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Edge (&function::Dy,
			       &function::duDy,
			       &function::Get_Y,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_YFZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Edge (&function::Dy,
			       &function::duDy,
			       &function::Get_Y,
			       &function::Dz,
			       &function::duDz,
			       &function::Get_Z, U, EDGE_YFZF, pn, R);




	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XIYIZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XIYIZF, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XFYIZI, pn, R);


	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yi () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XFYIZF, pn, R);





	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XIYFZI, pn, R);




	  if (U->Get_domain ()->Get_Bound_Xi () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XIYFZF, pn, R);




	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zi () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XFYFZI, pn, R);





	  if (U->Get_domain ()->Get_Bound_Xf () == -1 &&
	      U->Get_domain ()->Get_Bound_Yf () == -1 &&
	      U->Get_domain ()->Get_Bound_Zf () == -1)

	    App_Boundary_Corner (&function::Dx,
				 &function::duDx,
				 &function::Get_X,
				 &function::Dy,
				 &function::duDy,
				 &function::Get_Y,
				 &function::Dz,
				 &function::duDz,
				 &function::Get_Z, U, CORNER_XFYFZF, pn, R);


	}
      else
       if (boundary == DIRICHLET || boundary == ASYMPTOTIC)

	{



	  U->Set_Iterator (BOUNDARY);
	  R->Set_Iterator (BOUNDARY);

	  do
	    {



	      *R = U->Get_val ();




	      R->Next ();



	    }
	  while (U->End ());




	}



      else
	{


	  cout << "Error: wrong boundary set" << endl;

	  exit (1);


	}



      App_Symmetry (R);



    }



}







void
App_Boundary_Face (double (function::*dxu) (void),
		   double (function::*du) (void),
		   double (function::*cd) (void),
		   function * U, t_iterator face, size_t pn, function * R)
{




  double ipn = 1.0 / double (pn);



  U->Set_Iterator (face);

  R->Set_Iterator (face);

  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;

      *R = r2 * ipn * (U->*dxu) () / (U->*cd) () + U->Get_val ();



      R->Next ();


    }
  while (U->End ());



}









void
App_Boundary_Edge (double (function::*dxu1) (void),
		   double (function::*du1) (void),
		   double (function::*cd1) (void),
		   double (function::*dxu2) (void),
		   double (function::*du2) (void),
		   double (function::*cd2) (void),
		   function * U, t_iterator face, size_t pn, function * R)
{





  double ipn = 1.0 / double (pn);



  U->Set_Iterator (face);

  R->Set_Iterator (face);

  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;


      *R = r2 * ipn * ((U->*dxu1) () / (U->*cd1) () +
		       (U->*dxu2) () / (U->*cd2) ()) + U->Get_val ();





      R->Next ();

    }
  while (U->End ());



}







void
App_Boundary_Corner (double (function::*dxu1) (void),
		     double (function::*du1) (void),
		     double (function::*cd1) (void),
		     double (function::*dxu2) (void),
		     double (function::*du2) (void),
		     double (function::*cd2) (void),
		     double (function::*dxu3) (void),
		     double (function::*du3) (void),
		     double (function::*cd3) (void),
		     function * U, t_iterator face, size_t pn, function * R)
{





  double ipn = 1.0 / double (pn);


  U->Set_Iterator (face);

  R->Set_Iterator (face);


  do
    {


      double x2 = U->Get_x () * U->Get_x ();

      double y2 = U->Get_y () * U->Get_y ();

      double z2 = U->Get_z () * U->Get_z ();


      double r2 = x2 + y2 + z2;


      *R = r2 * ipn * ((U->*dxu1) () / (U->*cd1) () +
		       (U->*dxu2) () / (U->*cd2) () +
		       (U->*dxu3) () / (U->*cd3) ()) + U->Get_val ();





      R->Next ();
    }
  while (U->End ());






}
