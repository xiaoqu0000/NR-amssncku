//=========================== Olliptic garray.h ==========================//
//
//  Array class for class function: the valarray<double> subset it uses
//  (operator[] / resize / += / -= / *= / max / min), allocated in CUDA
//  unified memory when OLLIPTIC_CUDA is defined.
//
//============================ AMSS-NCKU 2026 ===========================//


#ifndef GARRAY_H

#define GARRAY_H



#include <cstddef>

#include <cstdlib>

#include <cstring>

#include <cmath>

#include <new>



#ifdef OLLIPTIC_CUDA

extern "C"
{

// allocation shims (cudaMallocManaged / cudaFree)

  void olliptic_garray_alloc (void **ptr, size_t bytes);

  void olliptic_garray_free (void *ptr);



// element-wise array operations executed by device kernels

  void olliptic_dev_add (double *a, const double *b, size_t n);

  void olliptic_dev_sub (double *a, const double *b, size_t n);

  void olliptic_dev_scale (double *a, double s, size_t n);

  void olliptic_dev_copy (double *a, const double *b, size_t n);

  double olliptic_dev_max (const double *a, size_t n);

  double olliptic_dev_min (const double *a, size_t n);

}

// below this size a device launch costs more than the plain host loop

#define OLLIPTIC_DEV_MIN 4096

#endif



class garray
{


  double *a;

  size_t n;



  void release ()
  {

    if (a != NULL)
      {

#ifdef OLLIPTIC_CUDA

	olliptic_garray_free (a);

#else

	delete[]a;

#endif

	a = NULL;

      }

  }


public:


  garray ():a (NULL), n (0)
  {
  }


  // deep copy (executed on the device in the CUDA build)

  garray (const garray & other):a (NULL), n (0)
  {

    if (other.n > 0)
      {

	resize (other.n);

#ifdef OLLIPTIC_CUDA

	olliptic_dev_copy (a, other.a, n);

#else

	memcpy (a, other.a, n * sizeof (double));

#endif

      }

  }


  ~garray ()
  {

    release ();

  }


  garray & operator= (const garray & other)
  {

    if (this != &other)
      {

	resize (other.n);

	if (n > 0)

	  memcpy (a, other.a, n * sizeof (double));

      }

    return (*this);

  }


  void resize (size_t new_n)
  {

    if (new_n == n)

      return;

    if (new_n == 0)
      {

	release ();

	n = 0;

	return;

      }


    double *new_a = NULL;

#ifdef OLLIPTIC_CUDA

    olliptic_garray_alloc ((void **) &new_a, new_n * sizeof (double));

#else

    new_a = new double[new_n];

#endif

    if (new_a == NULL)

      throw std::bad_alloc ();


    const size_t keep = (n < new_n) ? n : new_n;

    if (a != NULL && keep > 0)

      memcpy (new_a, a, keep * sizeof (double));


    release ();

    a = new_a;

    n = new_n;

    // note: growth leaves the tail zero-initialised like valarray::resize

    if (keep < n)

      memset (a + keep, 0, (n - keep) * sizeof (double));

  }


  size_t size () const
  {

    return (n);

  }


  double &operator[] (size_t i)
  {

    return (a[i]);

  }


  const double &operator[] (size_t i) const
  {

    return (a[i]);

  }


  double *data ()
  {

    return (a);

  }


  const double *data () const
  {

    return (a);

  }


  garray & operator+= (const garray & other)
  {

#ifdef OLLIPTIC_CUDA

    if (n >= OLLIPTIC_DEV_MIN)
      {

	olliptic_dev_add (a, other.a, n);

	return (*this);

      }

#endif

    for (size_t i = 0; i < n; i++)

      a[i] += other.a[i];

    return (*this);

  }


  garray & operator-= (const garray & other)
  {

#ifdef OLLIPTIC_CUDA

    if (n >= OLLIPTIC_DEV_MIN)
      {

	olliptic_dev_sub (a, other.a, n);

	return (*this);

      }

#endif

    for (size_t i = 0; i < n; i++)

      a[i] -= other.a[i];

    return (*this);

  }


  garray & operator*= (const double u)
  {

#ifdef OLLIPTIC_CUDA

    if (n >= OLLIPTIC_DEV_MIN)
      {

	olliptic_dev_scale (a, u, n);

	return (*this);

      }

#endif

    for (size_t i = 0; i < n; i++)

      a[i] *= u;

    return (*this);

  }


  double max () const
  {

#ifdef OLLIPTIC_CUDA

    if (n >= OLLIPTIC_DEV_MIN)

      return (olliptic_dev_max (a, n));

#endif

    double m = a[0];

    for (size_t i = 1; i < n; i++)

      if (a[i] > m)

	m = a[i];

    return (m);

  }


  double min () const
  {

#ifdef OLLIPTIC_CUDA

    if (n >= OLLIPTIC_DEV_MIN)

      return (olliptic_dev_min (a, n));

#endif

    double m = a[0];

    for (size_t i = 1; i < n; i++)

      if (a[i] < m)

	m = a[i];

    return (m);

  }


};



#endif // GARRAY_H
