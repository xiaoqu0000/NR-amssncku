//============================= Olliptic main.cc =========================//
//  
//  Olliptic (description... fill)     
//
//
//
//
//
//============================ Pablo Galaviz 2009 ========================//









//============================ Standar libraries =========================//


#include <math.h>

#include <chrono>

#include <fstream>

#include <iostream>

#include <string>

#include <sstream>

//#include <curses.h>


//============================= Olliptic classes =========================//


#include "interface.h"


#include "elliptic.h"



//=============================== MPI library ============================//


#ifdef OLLIN_MPI

#include <mpi.h>

#endif


//============================== End headers =============================//















using namespace std;


//================================== main ==================================//
//  (description of ... fill)
//
//
//
//================================== ---- ==================================//



int
main (int argc, char *argv[])
{




#ifdef OLLIN_MPI

  //== Initi MPI library ==//

  MPI::Init ();

#endif




#ifdef _OPENMP

  if (omp_get_max_threads () > OLLIPTIC_MAX_THREADS)

    {

      cout << "Error: OMP_NUM_THREADS (" << omp_get_max_threads ()

	   << ") exceeds the compiled limit " << OLLIPTIC_MAX_THREADS << endl;

      return (1);

    }

#endif


  chrono::steady_clock::time_point t_start = chrono::steady_clock::now ();

  chrono::steady_clock::time_point t_stage = chrono::steady_clock::now ();


  interface Oll (argc, argv);	//== Interface for read the parameters ==//



  elliptic E (&Oll);		//== Ellitic class with default parameters ==//



  double t_make = chrono::duration_cast < chrono::duration < double >>
    (chrono::steady_clock::now () - t_stage).count ();



  //== Print information about the problem to solve ==//

  E.Print_Info ();



  //== Solve the equation ==//


  t_stage = chrono::steady_clock::now ();

  E.Solve ();

  double t_solve = chrono::duration_cast < chrono::duration < double >>
    (chrono::steady_clock::now () - t_stage).count ();



  //== Print the solution



  t_stage = chrono::steady_clock::now ();

  E.Print_Solution (Oll.Get_double_par ("Dprint"),
		    Oll.Get_double_par ("Lx"),
		    Oll.Get_double_par ("Ly"), Oll.Get_double_par ("Lz"));


  
  if (Oll.Get_logic_par ("io_bam"))

    E.IO_bam (Oll.Get_string_par ("file_bam"));



  if (Oll.Get_logic_par ("io_Zcode"))

    E.IO_Zcode (Oll.Get_string_par ("file_bam"));


  double t_output = chrono::duration_cast < chrono::duration < double >>
    (chrono::steady_clock::now () - t_stage).count ();


  double t_total = chrono::duration_cast < chrono::duration < double >>
    (chrono::steady_clock::now () - t_start).count ();


  cout << endl

       << "Olliptic timing [s]: setup = " << t_make

       << ", solve = " << t_solve

       << ", output = " << t_output

       << ", total = " << t_total;

#ifdef _OPENMP

  cout << " (smooth_mode = " << Oll.Get_string_par ("smooth_mode")

       << ", threads = " << omp_get_max_threads () << ")";

#endif

  cout << endl;








#ifdef MPI_OLLIN

  //== Finish MPI ==//    

  MPI::COMM_WORLD.Barrier ();


  MPI::Finalize ();

#endif



  //== End ==//

  return (0);



}
