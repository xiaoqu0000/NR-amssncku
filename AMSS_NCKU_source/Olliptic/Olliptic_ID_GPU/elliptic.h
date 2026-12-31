



//=========================== Olliptic elliptic.h =========================//
//  
//  Elliptic problem. (description... fill)     
//
//
//
//
//
//============================ Pablo Galaviz 2009 ========================//










#ifndef ELLIPTIC_H

#define ELLIPTIC_H



//============================ Standar libraries =========================//


#include <time.h>


//============================ Olliptic libraries =========================//

#include "function.h"

#include "interface.h"

#include "multigrid.h"


#ifdef OLLIPTIC_CUDA

#include "olliptic_cuda.h"

#endif




using namespace std;




class elliptic
{


  //== Grid functions ==//



  multigrid vars;


  vector < domain > D;



  vector < string > var_names;

  vector < size_t > var_index;


  vector < string > coeff_names;

  vector < size_t > coeff_index;

  
  vector < string > source_names;
    
  vector < string > aux_names;

  vector < string > total_names;



  ofstream stdout_file;

  string stdout_file_name;


  ofstream norm_file;

  string norm_file_name;

  size_t ps_case;

  size_t my_rank;

  size_t total_nodes;


  size_t levels;

  size_t mgrid_levels;

  size_t num_dom;

  size_t boxes;


  t_output output;

  size_t order;



  string dir_name;



  string tov_filename;


  t_method method;

  t_equation equation;

  t_boundary boundary;

  t_domain dom;


  bool print_1d;

  bool print_2d;

  bool print_3d;

  bool print_1dt;

  bool print_interpol;

  bool interpol_output;

  bool fit_approx;

  vector<double> u_at_p;



  double eps_coarse;

  double eps_solv;


  size_t nu1;

  size_t nu2;


  double ps_d1, ps_r0, ps_isigma, ps_phi0;

  double ps_e1, ps_e2, ps_de1;

  size_t it;

  size_t git;



  // smoothing mode from -sm: 0 = serial, 1 = partial, 2 = wavefront

  size_t omp_mode;



  // CUDA mode (-sm cuda): device kernels for large boxes, partial-OpenMP

  // host paths for the rest

  bool use_cuda;

  bool cuda_ready;

  int cuda_eq;			// dev_equation of the current problem

  size_t cuda_min_planes;	// minimum interior k-planes for the GPU





  // true when every operator uses star stencils only (wavefront requires it)

  bool star_only;



  vector < size_t > falloff_n;

  vector < double >boundary_coeff;


  double PI;


  size_t NumBH;

    vector < double >bhmp;

    vector < double >ADM_mass;

    vector < double >bhx;

    vector < double >bhy;

    vector < double >bhz;


    vector < double >bhpx;

    vector < double >bhpy;

    vector < double >bhpz;


    vector < double >bhsx;

    vector < double >bhsy;

    vector < double >bhsz;






  void App_Ell_Operator (size_t l, size_t i);

  double Smooth (size_t l, size_t i, size_t nu = 1);

  // lexicographic Gauss-Seidel-Newton sweep (serial mode)

  double Smooth_Serial (size_t l, size_t i, size_t nu = 1);



#ifdef OLLIPTIC_CUDA

  // GPU sweep in anti-diagonal wavefront order (cuda mode)

  double Smooth_Cuda (size_t l, size_t i, size_t nu = 1);

  // device launch parameters of one box

  dev_tables *Cuda_Fill_Params (size_t ll, size_t ibox, dev_grid & g,

				dev_fields & f);

  // true when the box's point kernels run on the device

  bool Cuda_Box (size_t ll, size_t ibox);

  // GPU Robin boundary (update U / build the boundary operator)

  void App_Bound_Cuda (size_t ll, size_t ibox);

  void App_Boundary_Operator_Cuda (size_t ll, size_t ibox);

#endif


  void App_Boundary_Operator (size_t l, size_t i);



  double FASN (size_t k, size_t k_top, bool Wcycle = true, size_t cycle = 0);



  void Set_Method ();

  void Set_Grids (size_t nx, size_t ny, size_t nz, double dx, double dy,
		  double dz);

  void Set_Equation ();

  void Set_Coefficients ();

  void Print_Coeff ();

  void Print_Pre_Cycle (size_t k, size_t ktop, double norm_k, size_t cycle);

  void Print_Post_Cycle (size_t k, size_t ktop, double norm_k, size_t cycle);

  void Print_Cycle (size_t k, size_t ktop, double norm_k, size_t cycle);

 

  void (elliptic::*solve_ell) ();


  typedef double (elliptic::*pt2funct) (double x, double y, double z);

    vector < pt2funct > Boundary;


  typedef double (elliptic::*pt2rhs) (size_t l, size_t ibox);
    vector < pt2rhs > Operator;

    vector < pt2rhs > duOperator;



  void Info_Punctures ();

  void Compute_ADM_Mass();


    public:~elliptic ()
  {
  };

  elliptic (interface * oll)
  {
    Make (oll);
  };




  void Make (interface * oll);





  void Set_Boundary ();





  void Print_Info ();

  void Print_Solution (double pd = 0.1,
		       double Lx = 1.0, double Ly = 1.0, double Lz = 1.0);



  void IO_bam (string file);

  void IO_Zcode (string file);




  void App_Bound (size_t l, size_t ibox);

  void App_Symmetry (function * U);




  void Gauss_Seidel ();

  void ApproximateID ();

  void Vcycle ();

  void Wcycle ();

  void FullMG ()
  {
  };


  void Get_Puncture_App();


  inline void Solve ()
  {
    return ((this->*solve_ell) ());
  }


  inline double OPERATOR (size_t lvar, size_t l, size_t ibox)
  {
    return ((this->*Operator[lvar]) (l, ibox));
  }

  inline double duOPERATOR (size_t lvar, size_t l, size_t ibox)
  {
    return ((this->*duOperator[lvar]) (l, ibox));
  }






//======================== rhs of elliptic operator =======================//





//======================== Poisson =======================//

  inline double poisson_OP (size_t l, size_t ibox)
  {

    return (vars.Lap (l, ibox, var_index[0]) + vars.Get_val(l, ibox, var_index[0])*vars.Get_val(l, ibox, var_index[0]));

  }

  inline double poisson_duOP (size_t l, size_t ibox)
  {


    return (vars.duLap (l, ibox, var_index[0])+2.0*vars.Get_val(l, ibox, var_index[0]));

  }




//======================== Brill =======================//


  inline double brill_OP (size_t l, size_t ibox)
  {

    return (vars.Lap (l, ibox, var_index[0]) +
	    vars.Get_val (l, ibox, coeff_index[0]) * vars.Get_val (l, ibox,
								   var_index
								   [0]));

  }


  inline double brill_duOP (size_t l, size_t ibox)
  {
    return (vars.duLap (l, ibox, var_index[0]) +
	    vars.Get_val (l, ibox, coeff_index[0]));

  }



//======================== Punctures =======================//



  inline double puncture_OP (size_t l, size_t ibox)
  {



    return (vars.Lap (l, ibox, var_index[0]) +  vars.Get_val (l, ibox, coeff_index[0]) / pow (vars.Get_val (l, ibox,coeff_index[1])+ vars.Get_val (l, ibox,var_index[0]), 7));

  }


  inline double puncture_duOP (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[0]) - 7.0 * vars.Get_val (l, ibox, coeff_index[0]) / pow (vars.Get_val (l, ibox,coeff_index[1]) +vars.Get_val (l, ibox,var_index[0]),8));


  }



//=================== Punctures + scalar field ====================//



  inline double puncture_SF_OP (size_t l, size_t ibox)
  {



    return vars.Lap(l, ibox, var_index[0]) +  vars.Get_val (l, ibox, coeff_index[0]) / pow (vars.Get_val (l, ibox,coeff_index[1])+ vars.Get_val (l, ibox,var_index[0]), 7) + vars.Get_val (l, ibox, coeff_index[2])*(vars.Get_val(l, ibox,coeff_index[1])+ vars.Get_val (l, ibox,var_index[0]))+ vars.Get_val (l, ibox, coeff_index[3])*pow(vars.Get_val (l, ibox,coeff_index[1])+ vars.Get_val (l, ibox,var_index[0]),5);

  }


  inline double puncture_SF_duOP (size_t l, size_t ibox)
  {

    return vars.duLap (l, ibox, var_index[0]) - 7.0 * vars.Get_val (l, ibox, coeff_index[0]) / pow (vars.Get_val (l, ibox,coeff_index[1]) +vars.Get_val (l, ibox,var_index[0]),8) + vars.Get_val (l, ibox, coeff_index[2])+ 5*vars.Get_val (l, ibox, coeff_index[3])*pow(vars.Get_val (l, ibox,coeff_index[1])+ vars.Get_val (l, ibox,var_index[0]),4);


  }




//================== Neutron Star Oscillations ID =======================//



  inline double NSO_OP (size_t l, size_t ibox)
  {


    return (vars.Lap (l, ibox, var_index[0]) +
	    vars.Get_val (l, ibox,coeff_index[0])*pow (vars.Get_val(l, ibox, var_index[0]), -3));

  }


  inline double NSO_duOP (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[0]) - 
	    3.0 * vars.Get_val (l, ibox, coeff_index[0]) * pow (vars.Get_val (l, ibox, var_index[0]),-4));


  }



//======================== Elliptic system =======================//


  inline double system_OP_u (size_t l, size_t ibox)
  {
    return (vars.Lap (l, ibox, var_index[0]) +
	    vars.Get_val (l, ibox, coeff_index[0]) * vars.Get_val (l, ibox,
								   var_index
								   [1]) *
	    pow (vars.Get_val (l, ibox, var_index[0]), 2));
  }


  inline double system_duOP_u (size_t l, size_t ibox)
  {
    return (vars.duLap (l, ibox, var_index[0]) +
	    2.0 * vars.Get_val (l, ibox, coeff_index[0]) * vars.Get_val (l,
									 ibox,
									 var_index
									 [1])
	    * vars.Get_val (l, ibox, var_index[0]));
  }




  inline double system_OP_v (size_t l, size_t ibox)
  {
    return (vars.Lap (l, ibox, var_index[1]) +
	    vars.Get_val (l, ibox,
			  coeff_index[1]) * pow (vars.Get_val (l, ibox,
							       var_index[0]),
						 2) * vars.Get_val (l, ibox,
								    var_index
								    [1]));
  }


  inline double system_duOP_v (size_t l, size_t ibox)
  {
    return (vars.duLap (l, ibox, var_index[1]) +
	    vars.Get_val (l, ibox,
			  coeff_index[1]) * pow (vars.Get_val (l, ibox,
							       var_index[0]),
						 2));
  }




//======================== Trumpet =======================//

  inline double trumpet_OP (size_t l, size_t ibox)
  {




    return (vars.Lap (l, ibox, var_index[0]) -
	    1.25 * (pow (vars.Dx (l, ibox, var_index[0]), 2) +
		    pow (vars.Dy (l, ibox, var_index[0]),
			 2) + pow (vars.Dz (l, ibox, var_index[0]),
				   2)) / vars.Get_val (l, ibox,
						       var_index[0]));





  }

  inline double trumpet_duOP (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[0]) -
	    1.25 * (2.0 * vars.Get_val (l, ibox, var_index[0]) *
		    (vars.Dx (l, ibox, var_index[0]) *
		     vars.duDx (l, ibox, var_index[0]) + vars.Dy (l, ibox,
								  var_index
								  [0]) *
		     vars.duDy (l, ibox, var_index[0]) + vars.Dz (l, ibox,
								  var_index
								  [0]) *
		     vars.duDz (l, ibox,
				var_index[0])) - (pow (vars.Dx (l, ibox,
								var_index[0]),
						       2) + pow (vars.Dy (l,
									  ibox,
									  var_index
									  [0]),
								 2) +
						  pow (vars.
						       Dz (l, ibox,
							   var_index[0]),
						       2))) /
	    pow (vars.Get_val (l, ibox, var_index[0]), 2));






  }






//======================== Bowen-York =======================//




  inline double BowenYork_OP_X (size_t l, size_t ibox)
  {

    return (vars.Lap (l, ibox, var_index[0]) +
	    4.0 * (vars.DDx (l, ibox, var_index[0]) +
		   vars.DDxy (l, ibox, var_index[1]) + vars.DDxy (l, ibox,
								  var_index
								  [2])) /
	    3.0);


  }

  inline double BowenYork_duOP_X (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[0]) +
	    4.0 * (vars.duDDx (l, ibox, var_index[0]) +
		   vars.duDDxy (l, ibox, var_index[1]) + vars.duDDxy (l, ibox,
								      var_index
								      [2])) /
	    3.0);


  }



  inline double BowenYork_OP_Y (size_t l, size_t ibox)
  {

    return (vars.Lap (l, ibox, var_index[1]) +
	    4.0 * (vars.DDxy (l, ibox, var_index[0]) +
		   vars.DDy (l, ibox, var_index[1]) + vars.DDyz (l, ibox,
								 var_index
								 [2])) / 3.0);


  }



  inline double BowenYork_duOP_Y (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[1]) +
	    4.0 * (vars.duDDxy (l, ibox, var_index[0]) +
		   vars.duDDy (l, ibox, var_index[1]) + vars.duDDyz (l, ibox,
								     var_index
								     [2])) /
	    3.0);


  }



  inline double BowenYork_OP_Z (size_t l, size_t ibox)
  {

    return (vars.Lap (l, ibox, var_index[2]) +
	    4.0 * (vars.DDxz (l, ibox, var_index[0]) +
		   vars.DDyz (l, ibox, var_index[1]) + vars.DDz (l, ibox,
								 var_index
								 [2])) / 3.0);


  }



  inline double BowenYork_duOP_Z (size_t l, size_t ibox)
  {

    return (vars.duLap (l, ibox, var_index[2]) +
	    4.0 * (vars.duDDxz (l, ibox, var_index[0]) +
		   vars.duDDyz (l, ibox, var_index[1]) + vars.duDDz (l, ibox,
								     var_index
								     [2])) /
	    3.0);


  }





//======================== Variables and functions =======================//





//============================== Brill waves =============================//


  double zero (double x, double y, double z)
  {
    return (0.0);
  }

  double one (double x, double y, double z)
  {
    return (1.0);
  }



  double scalar_phi_cI (double r)
  {
    return ps_phi0*tanh((r-ps_r0)*ps_isigma);
  }

  double d_scalar_phi_cI (double r)
  {
    return ps_d1/pow(cosh((r-ps_r0)*ps_isigma),4);
  }


  double scalar_phi_cII (double r)
  {
    return ps_phi0*exp(-(r-ps_r0)*(r-ps_r0)*ps_isigma);
  }

  double d_scalar_phi_cII (double r)
  {
    return ps_de1*(r-ps_r0)*(r-ps_r0)*exp(-2*ps_isigma*(r-ps_r0)*(r-ps_r0));
  }


  double scalar_phi_ground (double x){
    
    double l2=0.6;

    return (0.0481646*exp(-0.0581545*(x-1.8039e-08)*(x-1.8039e-08)/(l2))+0.298408*exp(-0.111412*(x+9.6741e-09)*(x+9.6741e-09)/l2)+ 0.42755*exp(-0.207156*(x-1.09822e-08)*(x-1.09822e-08)/l2)+0.204229*exp(-0.37742*(x+2.13778e-08)*(x+2.13778e-08)/l2)+0.021649*exp(-0.68406*(x-8.78608e-08)*(x-8.78608e-08)/l2))*l2;
    
  }


  double d_scalar_phi_ground (double x){
    
    double l2=10000;

    return M_PI*pow(-2*(0.0581545*(x-1.8039e-08)*0.0481646*exp(-0.0581545*(x-1.8039e-08)*(x-1.8039e-08)/(l2))+0.111412*(x+9.6741e-09)*0.298408*exp(-0.111412*(x+9.6741e-09)*(x+9.6741e-09)/l2)+0.207156*(x-1.09822e-08)* 0.42755*exp(-0.207156*(x-1.09822e-08)*(x-1.09822e-08)/l2)+0.37742*(x+2.13778e-08)*0.204229*exp(-0.37742*(x+2.13778e-08)*(x+2.13778e-08)/l2)+0.68406*(x-8.78608e-08)*0.021649*exp(-0.68406*(x-8.78608e-08)*(x-8.78608e-08)/l2))/(l2*l2),2);
    
  }


  double scalar_phi_cIV (double r)
  {
    return ps_phi0*0.5*(tanh((r+ps_r0)*ps_isigma)-tanh((r-ps_r0)*ps_isigma));
  }

  double d_scalar_phi_cIV (double r)
  {
    return ps_de1*0.25*pow(pow(1./cosh((r+ps_r0)*ps_isigma),2)-pow(1./cosh((r-ps_r0)*ps_isigma),2) ,2);
  }




  double brill (double x, double y, double z);


//============================= Gaussian test =============================//


  double Gaussian_source (double x, double y, double z);

  double Gaussian (double x, double y, double z);


//=============================== 1/r^2 test ==============================//


  double One_over_r2_source (double x, double y, double z);

  double One_over_r2 (double x, double y, double z);


//============================= Test function =============================//


  double test_funct (double x, double y, double z);

  double test_funct_source (double x, double y, double z);


//=================== Test function (for Robin boundary) ==================//


  double test_boundary (double x, double y, double z);

  double test_boundary_source (double x, double y, double z);


//===================== Test function (for 2 boxes) =======================//



  double test_mfunct (double x, double y, double z);

  double test_mfunct_source (double x, double y, double z);


//===================== Test function (non-linear) ========================//

  double Non_linear_source (double x, double y, double z);

  double Non_linear (double x, double y, double z);

  double Non_linear_b (double x, double y, double z);

  double Non_linear_c (double x, double y, double z);

  double Non_linear_d (double x, double y, double z);


//============================ Punctures ==================================//


  double punctures_b (double x, double y, double c);

  double punctures_c (double x, double y, double c);


//===================== Punctures_scalar_field =========================//


  double punctures_scalar_d (double x, double y, double c);

  double punctures_scalar_e (double x, double y, double c);

  double test_ps(double x, double y, double c);



//============================ NOS_ID ==================================//


  int chebycoe_Extremes( valarray<double> &u, int n, int inv ); 

  double chebyeva( double a, double b, valarray<double> &c, int m, double x ); 

  int set_TOV();

  double  plegendre(int l, int m, double theta);

  void computeSphericalHarmonic(double theta, double phi, double *Yr, double *Yi, int l, int m);

  void add_perturbation();

  double ffact(double n);

  double fact(double n);

//============================== Test system ==============================//


  double system_u_a (double x, double y, double z);

  double system_v_a (double x, double y, double z);



  double system_u_source (double x, double y, double z);

  double system_v_source (double x, double y, double z);



  double system_u (double x, double y, double z);

  double system_v (double x, double y, double z);



//================================== Trumpet ===================================//

  double Trumpet_source (double x, double y, double z);

  double Trumpet (double x, double y, double z);



//================================== Bowen-York ===================================//


  double Bowen_York_X1 (double x, double y, double z)
  {

    double r2 = x * x + y * y + z * z;

    if (r2 < 2 * numeric_limits < double >::epsilon ())

      r2 = 2 * numeric_limits < double >::epsilon ();

    return (-0.25 * x * y / (r2 * sqrt (r2)));

  }

  double Bowen_York_X2 (double x, double y, double z)
  {
    double r2 = x * x + y * y + z * z;

    if (r2 < 2 * numeric_limits < double >::epsilon ())

      r2 = 2 * numeric_limits < double >::epsilon ();


    return (-0.25 * (7.0 + y * y / r2) / sqrt (r2));


  }

  double Bowen_York_X3 (double x, double y, double z)
  {

    double r2 = x * x + y * y + z * z;

    if (r2 < 2 * numeric_limits < double >::epsilon ())

      r2 = 2 * numeric_limits < double >::epsilon ();

    return (-0.25 * x * z / (r2 * sqrt (r2)));

  }

//================================== End ===================================//

};





void Boundary_Face (double (function::*dxu) (void),
		    double (function::*du) (void),
		    double (function::*cd) (void),
		    function * U, t_iterator face, size_t pn, function * S);




void Boundary_Edge (double (function::*dxu1) (void),
		    double (function::*du1) (void),
		    double (function::*cd1) (void),
		    double (function::*dxu2) (void),
		    double (function::*du2) (void),
		    double (function::*cd2) (void),
		    function * U, t_iterator face, size_t pn, function * S);


void Boundary_Corner (double (function::*dxu1) (void),
		      double (function::*du1) (void),
		      double (function::*cd1) (void),
		      double (function::*dxu2) (void),
		      double (function::*du2) (void),
		      double (function::*cd2) (void),
		      double (function::*dxu3) (void),
		      double (function::*du3) (void),
		      double (function::*cd3) (void),
		      function * U, t_iterator face, size_t pn, function * S);











void App_Boundary_Face (double (function::*dxu) (void),
			double (function::*du) (void),
			double (function::*cd) (void),
			function * U,
			t_iterator face, size_t pn, function * R);




void App_Boundary_Edge (double (function::*dxu1) (void),
			double (function::*du1) (void),
			double (function::*cd1) (void),
			double (function::*dxu2) (void),
			double (function::*du2) (void),
			double (function::*cd2) (void),
			function * U,
			t_iterator face, size_t pn, function * R);


void App_Boundary_Corner (double (function::*dxu1) (void),
			  double (function::*du1) (void),
			  double (function::*cd1) (void),
			  double (function::*dxu2) (void),
			  double (function::*du2) (void),
			  double (function::*cd2) (void),
			  double (function::*dxu3) (void),
			  double (function::*du3) (void),
			  double (function::*cd3) (void),
			  function * U,
			  t_iterator face, size_t pn, function * R);




inline double
Khat (double a, double R, double M)
{
  double R2 = R * R;

  double a2 = a * a;

  return (0.25 *
	  (2 * a * (6.0 * M + 4.0 * R * (a2 - 1)) /
	   (2 * M + R * (a2 - 2 * a - 1)) + a2 - 1.0) / R2);
};



double a2R (double a, double M);


double r2a (double r, double M);


double rhs_arM (double a, double r, double M);


#endif
