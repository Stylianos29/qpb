#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include <qpb_types.h>
#include <qpb_errors.h>
#include <qpb_globals.h>
#include <qpb_alloc.h>
#include <qpb_byte_order.h>
#include <qpb_spinor_field.h>
#include <qpb_spinor_linalg.h>
#include <qpb_gauge_field.h>
#include <qpb_comm_halo_spinor_field.h>
#include <qpb_timebc_set_gauge_field.h>
#include <qpb_dslash_wrappers.h>
#include <qpb_kernel_modes.h>

#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>

/* ========================================================================= *
 *  Low eigenmodes of the overlap kernel  X = gamma5 (D - rho)
 * ========================================================================= *
 *
 *  X depends on the gauge configuration (with its smearing, shifts and time
 *  BC), the Dslash operator, c_sw and rho.  It does not depend on the mass or
 *  on the approximation of sign(X), so one set of modes, built and stored once
 *  by mainprogs/kernel-modes, serves every overlap program that deflates the
 *  sign function.
 *
 *  Accuracy.  For a normalized v with r = X v - lambda v,
 *
 *      || sign(X) v - sign(lambda) v ||  <=  2 ||r|| / |lambda| ,
 *
 *  because only the components of v of the opposite sign contribute, and those
 *  eigenvalues are at least |lambda| away.  Hence the figure of merit used
 *  throughout is the relative residual ||r|| / |lambda|.
 *
 *  File format: no header; the modes one after the other in ascending
 *  |lambda|, each a global (t,z,y,x,spin,colour) array of big-endian complex
 *  doubles.  The number of modes follows from the file size, and the file can
 *  be read with any process geometry and for any smaller number of modes.
 * ========================================================================= */

/* The Ritz residuals are tested once every so many Lanczos vectors: the test
   diagonalizes the full tridiagonal matrix. */
#define LANCZOS_TEST_INTERVAL 10

/* Largest deviation of V^dag V from 1 accepted for stored modes. */
#define ORTHONORMALITY_LIMIT 1e-10


static void
X_op(qpb_spinor_field y, qpb_spinor_field x, qpb_kernel *kernel)
{
  void *dslash_args[4];

  dslash_args[0] = kernel->gauge_ptr;
  dslash_args[1] = &kernel->m_bare;
  dslash_args[2] = &kernel->clover;
  dslash_args[3] = &kernel->c_sw;

  kernel->g5_dslash_op(y, x, dslash_args);

  return;
}


/* Sets up X exactly as the overlap modules do: "gauge" is a qpb_gauge_field
   pointer for the Standard operator, to which the time BC
   (problem_params.timebc) is applied here on a copy, or a qpb_diagonal_links
   pointer for the Brillouin operator. */
void
qpb_kernel_init(qpb_kernel *kernel, void *gauge, qpb_clover_term clover,
		qpb_double rho, qpb_double c_sw)
{
  qpb_comm_halo_spinor_field_init();

  kernel->m_bare = -rho;
  kernel->c_sw = c_sw;
  kernel->clover = clover;

  switch(which_dslash_op)
    {
    case QPB_DSLASH_BRILLOUIN:
      kernel->gauge_ptr = gauge;
      kernel->g5_dslash_op = c_sw ? &qpb_gamma5_clover_bri_dslash
	                          : &qpb_gamma5_bri_dslash;
      break;
    case QPB_DSLASH_STANDARD:
      {
	qpb_gauge_field gauge_bc = qpb_gauge_field_init();
	qpb_timebc_set_gauge_field(gauge_bc, *(qpb_gauge_field *)gauge,
				   problem_params.timebc);
	kernel->gauge_ptr = qpb_alloc(sizeof(qpb_gauge_field));
	memcpy(kernel->gauge_ptr, &gauge_bc, sizeof(qpb_gauge_field));
	kernel->g5_dslash_op = c_sw ? &qpb_gamma5_clover_dslash
	                            : &qpb_gamma5_dslash;
      }
      break;
    }

  return;
}


void
qpb_kernel_finalize(qpb_kernel *kernel)
{
  if(which_dslash_op == QPB_DSLASH_STANDARD)
    {
      qpb_gauge_field_finalize(*(qpb_gauge_field *)kernel->gauge_ptr);
      free(kernel->gauge_ptr);
    }
  kernel->gauge_ptr = NULL;
  qpb_comm_halo_spinor_field_finalize();

  return;
}


/* lambda_i = <v_i, X v_i> / <v_i, v_i> and res_i = ||X v_i - lambda_i v_i|| /
   ||v_i|| of each mode, at one kernel application per mode.
   Returns the largest |<v_i, v_j> - delta_ij|. */
qpb_double
qpb_kernel_modes_check(qpb_spinor_field *V, qpb_double *lambda,
		       qpb_double *res, int n_modes, qpb_kernel *kernel)
{
  qpb_spinor_field w = qpb_spinor_field_init();
  qpb_spinor_field_set_zero(w);
  qpb_double dev = 0.;

  for(int i=0; i<n_modes; i++)
    {
      qpb_complex_double c;
      qpb_double norm, rr;

      X_op(w, V[i], kernel);
      qpb_spinor_xdotx(&norm, V[i]);
      qpb_spinor_xdoty(&c, V[i], w);
      lambda[i] = c.re/norm;
      qpb_spinor_axpy(w, (qpb_complex){-lambda[i], 0.}, V[i], w);
      qpb_spinor_xdotx(&rr, w);
      res[i] = sqrt(rr/norm);

      /* written so that a NaN in the modes is returned, not skipped */
      if(!(fabs(norm - 1.) <= dev))
	dev = fabs(norm - 1.);
      for(int j=0; j<i; j++)
	{
	  qpb_spinor_xdoty(&c, V[j], V[i]);
	  if(!(CNORM(c) <= dev))
	    dev = CNORM(c);
	}
    }

  qpb_spinor_field_finalize(w);
  return dev;
}


void
qpb_kernel_modes_print(qpb_double *lambda, qpb_double *res, int n_modes)
{
  print(" Kernel modes: eigenvalues of X / residuals ||X v - lambda v||:\n");
  for(int i=0; i<n_modes; i++)
    {
      print("   mode %3d: lambda = %+.12e, ||res|| = %e\n", i, lambda[i], res[i]);
    }
  return;
}


/* V_c <- sum_a V_a Q[a][order[c]], in place */
static void
rotate_modes(qpb_spinor_field *V, gsl_matrix_complex *Q, size_t *order, int n)
{
  qpb_complex_double *q = qpb_alloc(sizeof(qpb_complex_double)*n*n);
  for(int a=0; a<n; a++)
    for(int c=0; c<n; c++)
      {
	gsl_complex z = gsl_matrix_complex_get(Q, a, order[c]);
	q[c*n+a] = (qpb_complex_double){GSL_REAL(z), GSL_IMAG(z)};
      }

  int lvol = problem_params.l_vol;
#ifdef OPENMP
#pragma omp parallel
#endif
  {
    qpb_complex_double *x = qpb_alloc(sizeof(qpb_complex_double)*n);
#ifdef OPENMP
#pragma omp for
#endif
    for(int v=0; v<lvol; v++)
      for(int cs=0; cs<NC*NS; cs++)
	{
	  for(int a=0; a<n; a++)
	    x[a] = (qpb_complex_double){V[a].bulk[v][cs].re, V[a].bulk[v][cs].im};
	  for(int c=0; c<n; c++)
	    {
	      qpb_complex_double s = {0., 0.};
	      for(int a=0; a<n; a++)
		{
		  s.re += CMULR(x[a], q[c*n+a]);
		  s.im += CMULI(x[a], q[c*n+a]);
		}
	      V[c].bulk[v][cs].re = s.re;
	      V[c].bulk[v][cs].im = s.im;
	    }
	}
    free(x);
  }

  free(q);
  return;
}


/* Rotates the orthonormal basis V of an (almost) X-invariant subspace to the
   eigenvectors of X in it, in ascending |lambda|. */
static void
rotate_to_kernel_modes(qpb_spinor_field *V, int n, qpb_kernel *kernel)
{
  qpb_spinor_field w = qpb_spinor_field_init();
  qpb_spinor_field_set_zero(w);

  gsl_matrix_complex *W = gsl_matrix_complex_alloc(n, n);
  for(int j=0; j<n; j++)
    {
      X_op(w, V[j], kernel);
      for(int i=0; i<n; i++)
	{
	  qpb_complex_double c;
	  qpb_spinor_xdoty(&c, V[i], w);
	  gsl_matrix_complex_set(W, i, j, gsl_complex_rect(c.re, c.im));
	}
    }

  gsl_vector *eval = gsl_vector_alloc(n);
  gsl_matrix_complex *Q = gsl_matrix_complex_alloc(n, n);
  gsl_eigen_hermv_workspace *ws = gsl_eigen_hermv_alloc(n);
  gsl_eigen_hermv(W, eval, Q, ws);
  gsl_eigen_hermv_free(ws);

  size_t *order = qpb_alloc(sizeof(size_t)*n);
  for(int i=0; i<n; i++)
    {
      int j = i;
      for(; j>0 && fabs(gsl_vector_get(eval, order[j-1]))
	           > fabs(gsl_vector_get(eval, i)); j--)
	order[j] = order[j-1];
      order[j] = i;
    }

  rotate_modes(V, Q, order, n);

  free(order);
  gsl_vector_free(eval);
  gsl_matrix_complex_free(Q);
  gsl_matrix_complex_free(W);
  qpb_spinor_field_finalize(w);
  return;
}


/* Eigenvalues (ascending) and eigenvectors of the m x m Lanczos tridiagonal
   matrix: alpha[0..m-1] on the diagonal, beta[0..m-2] next to it. */
static void
tridiag_eigenvv(gsl_vector *eval, gsl_matrix *evec,
		qpb_double *alpha, qpb_double *beta, int m)
{
  gsl_matrix *T = gsl_matrix_calloc(m, m);
  for(int i=0; i<m; i++)
    gsl_matrix_set(T, i, i, alpha[i]);
  for(int i=0; i<m-1; i++)
    {
      gsl_matrix_set(T, i, i+1, beta[i]);
      gsl_matrix_set(T, i+1, i, beta[i]);
    }
  gsl_eigen_symmv_workspace *ws = gsl_eigen_symmv_alloc(m);
  gsl_eigen_symmv(T, eval, evec, ws);
  gsl_eigen_symmv_sort(eval, evec, GSL_EIGEN_SORT_VAL_ASC);
  gsl_eigen_symmv_free(ws);
  gsl_matrix_free(T);
  return;
}


/* Removes from x its components along basis[0..n-1], twice for stability. */
static void
orthogonalize(qpb_spinor_field x, qpb_spinor_field *basis, int n)
{
  for(int pass=0; pass<2; pass++)
    for(int i=0; i<n; i++)
      {
	qpb_complex_double c;
	qpb_spinor_xdoty(&c, basis[i], x);
	qpb_spinor_axpy(x, (qpb_complex){-c.re, -c.im}, basis[i], x);
      }
  return;
}


static void
normalize(qpb_spinor_field x)
{
  qpb_double norm;
  qpb_spinor_xdotx(&norm, x);
  qpb_spinor_ax(x, (qpb_complex){1./sqrt(norm), 0.}, x);
  return;
}


/* Builds the n_modes eigenmodes of X of lowest |lambda| into V (fields
   initialised by the caller), with their lambda and res = ||X v - lambda v||.

   Lanczos on X^2 with full re-orthogonalization, so every Lanczos vector is
   kept in memory (at most max_vectors).  With theta_i the Ritz values, s_{m,i}
   the last component of the i-th eigenvector of the tridiagonal matrix and
   n = n_modes, the pass ends when

       beta_m |s_{m,i}| / ( sqrt(theta_i) sqrt(theta_{n+1}) )  <  epsilon

   for i = 1..n.  beta_m |s_{m,i}| is the residual of X^2, known at no extra
   kernel application; (X + lambda_i)^{-1} turns it into that of X, which
   outside the span of V costs at most about 1/|lambda_{n+1}|.  (Dividing by
   theta_i instead would put the target below rounding error for exceptionally
   small modes.)  Then ||X v - lambda v|| / |lambda| < epsilon is verified
   explicitly; if a mode fails, the pass continues.

   An exactly degenerate eigenvalue is found only once, as in any Lanczos with
   a single start vector.  This matters for the unit gauge field only.

   Stops the program if max_vectors is reached first.
   Returns the number of Lanczos vectors; theta_next = theta_{n+1} is the lowest
   Ritz value of X^2 above the modes and theta_max the highest one. */
int
qpb_kernel_modes_build(qpb_spinor_field *V, qpb_double *lambda, qpb_double *res,
		       int n_modes, qpb_double epsilon, int max_vectors,
		       qpb_kernel *kernel, qpb_double *theta_next,
		       qpb_double *theta_max)
{
  int n = n_modes;
  if(n < 1)
    {
      error("Number of modes = %d must be positive, quiting\n", n);
      exit(QPB_PARAMETERS_ERROR);
    }
  if(max_vectors < n+1)
    {
      error("Lanczos max vectors = %d must be at least Number of modes + 1 = %d, "
	    "quiting\n", max_vectors, n+1);
      exit(QPB_PARAMETERS_ERROR);
    }
  if(!(epsilon > 0.) || !(epsilon < 1.))
    {
      error("Kernel modes epsilon = %e must be in (0, 1), quiting\n", epsilon);
      exit(QPB_PARAMETERS_ERROR);
    }

  /* Lanczos vectors, allocated only as far as the iteration reaches */
  qpb_spinor_field *lv = qpb_alloc(sizeof(qpb_spinor_field)*max_vectors);
  qpb_spinor_field av  = qpb_spinor_field_init();
  qpb_spinor_field tmp = qpb_spinor_field_init();
  qpb_spinor_field_set_zero(av);
  qpb_spinor_field_set_zero(tmp);
  qpb_double *alpha = qpb_alloc(sizeof(qpb_double)*max_vectors);
  qpb_double *beta  = qpb_alloc(sizeof(qpb_double)*max_vectors);

  lv[0] = qpb_spinor_field_init();
  qpb_spinor_field_set_random(lv[0]);
  normalize(lv[0]);

  int m = 0, converged = 0, worst = 0;
  qpb_double worst_res = 0.;

  while(!converged)
    {
      /* av = X^2 v_m - beta_{m-1} v_{m-1} - alpha_m v_m */
      X_op(tmp, lv[m], kernel);
      X_op(av,  tmp, kernel);
      if(m > 0)
	qpb_spinor_axpy(av, (qpb_complex){-beta[m-1], 0.}, lv[m-1], av);
      qpb_complex_double a;
      qpb_spinor_xdoty(&a, lv[m], av);
      alpha[m] = a.re;
      qpb_spinor_axpy(av, (qpb_complex){-alpha[m], 0.}, lv[m], av);
      orthogonalize(av, lv, m+1);
      qpb_double bb;
      qpb_spinor_xdotx(&bb, av);
      beta[m] = sqrt(bb);
      m++;

      if(m >= n+1 && (m % LANCZOS_TEST_INTERVAL == 0 || m == max_vectors))
	{
	  gsl_vector *eval = gsl_vector_alloc(m);
	  gsl_matrix *evec = gsl_matrix_alloc(m, m);
	  tridiag_eigenvv(eval, evec, alpha, beta, m);
	  *theta_next = gsl_vector_get(eval, n);
	  *theta_max  = gsl_vector_get(eval, m-1);

	  worst_res = 0.;
	  for(int i=0; i<n; i++)
	    {
	      qpb_double r = beta[m-1]*fabs(gsl_matrix_get(evec, m-1, i))
		/ sqrt(fabs(gsl_vector_get(eval, i))*(*theta_next));
	      if(!(r <= worst_res))
		{
		  worst_res = r;
		  worst = i;
		}
	    }
	  if(m % (2*LANCZOS_TEST_INTERVAL) == 0)
	    {
	      print("   m = %4d, theta_1 = %e, theta_%d = %e, "
		    "max residual estimate = %e (target = %e)\n",
		    m, gsl_vector_get(eval, 0), n+1, *theta_next,
		    worst_res, epsilon);
	    }

	  if(worst_res < epsilon)
	    {
	      /* lift:  V_c = sum_i evec[i][c] v_i */
	      for(int c=0; c<n; c++)
		{
		  qpb_spinor_field_set_zero(V[c]);
		  for(int i=0; i<m; i++)
		    qpb_spinor_axpy(V[c],
				    (qpb_complex){gsl_matrix_get(evec, i, c), 0.},
				    lv[i], V[c]);
		  orthogonalize(V[c], V, c);
		  normalize(V[c]);
		}
	      rotate_to_kernel_modes(V, n, kernel);

	      qpb_double dev = qpb_kernel_modes_check(V, lambda, res, n, kernel);
	      converged = (dev <= ORTHONORMALITY_LIMIT);
	      worst_res = 0.;
	      for(int i=0; i<n; i++)
		{
		  qpb_double r = res[i]/fabs(lambda[i]);
		  if(!(r < epsilon))
		    converged = 0;
		  if(!(r <= worst_res))
		    {
		      worst_res = r;
		      worst = i;
		    }
		}
	    }

	  gsl_vector_free(eval);
	  gsl_matrix_free(evec);
	}

      if(converged)
	break;

      if(m == max_vectors)
	{
	  error(" Kernel modes: reached Lanczos max vectors = %d without reaching "
		"eps = %e (mode %d: ||res||/|lambda| = %e), quiting\n",
		max_vectors, epsilon, worst, worst_res);
	  exit(QPB_PARAMETERS_ERROR);
	}

      /* next Lanczos vector */
      lv[m] = qpb_spinor_field_init();
      if(beta[m-1] < 1e-12)
	{
	  /* invariant subspace: go on with a fresh random direction */
	  qpb_spinor_field_set_random(lv[m]);
	  normalize(lv[m]);
	  orthogonalize(lv[m], lv, m);
	  normalize(lv[m]);
	}
      else
	{
	  qpb_spinor_ax(lv[m], (qpb_complex){1./beta[m-1], 0.}, av);
	}
    }

  for(int i=0; i<m; i++)
    qpb_spinor_field_finalize(lv[i]);
  free(lv);
  qpb_spinor_field_finalize(av);
  qpb_spinor_field_finalize(tmp);
  free(alpha);
  free(beta);

  return m;
}


/* ------------------------------- file I/O -------------------------------- */

/* Stops all processes if any of them saw an MPI-IO error. */
static void
stop_on_io_error(int ierr, char fname[], const char *what)
{
  int failed = (ierr != MPI_SUCCESS), any_failed;
  MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if(any_failed)
    {
      error("%s: %s returned in error\n", fname, what);
      exit(QPB_FILE_ERROR);
    }
  return;
}


/* Size of one mode in the file, in bytes */
static MPI_Offset
mode_size()
{
  MPI_Offset size = 2*NC*NS*sizeof(double);
  for(int d=0; d<ND; d++)
    size *= problem_params.g_dim[d];
  return size;
}


/* The part of one mode that this process holds: "site" is the data of one
   lattice site, "local" the local sites within the global lattice. */
static void
mode_types_init(MPI_Datatype *site, MPI_Datatype *local)
{
  int starts[ND], l_dim[ND], g_dim[ND];
  for(int d=0; d<ND; d++)
    {
      starts[d] = problem_params.coords[d]*problem_params.l_dim[d];
      l_dim[d] = problem_params.l_dim[d];
      g_dim[d] = problem_params.g_dim[d];
    }
  MPI_Type_contiguous(2*NC*NS, MPI_DOUBLE, site);
  MPI_Type_commit(site);
  MPI_Type_create_subarray(ND, g_dim, l_dim, starts, MPI_ORDER_C, *site, local);
  MPI_Type_commit(local);
  return;
}


static void
temporary_name(char *tmp_name, size_t size, char fname[])
{
  if(snprintf(tmp_name, size, "%s.tmp", fname) >= (int)size)
    {
      error("%s: file name too long\n", fname);
      exit(QPB_FILE_ERROR);
    }
  return;
}


/* Stops the program if the modes file cannot be created.  To be called before
   the build, so that a wrong path does not cost a whole Lanczos pass. */
void
qpb_kernel_modes_test_writable(char fname[])
{
  char tmp_name[QPB_MAX_STRING+8];
  temporary_name(tmp_name, sizeof(tmp_name), fname);

  int ierr = MPI_SUCCESS;
  if(am_master)
    {
      FILE *fp = fopen(tmp_name, "w");
      if(fp == NULL)
	ierr = MPI_ERR_FILE;
      else
	{
	  fclose(fp);
	  remove(tmp_name);
	}
    }
  stop_on_io_error(ierr, tmp_name, "creating the file");
  return;
}


/* Writes to "<fname>.tmp" and renames it once complete, so that an interrupted
   job never leaves a partial file under the final name. */
void
qpb_kernel_modes_write(qpb_spinor_field *V, int n_modes, char fname[])
{
  char tmp_name[QPB_MAX_STRING+8];
  temporary_name(tmp_name, sizeof(tmp_name), fname);

  MPI_Datatype site, local;
  mode_types_init(&site, &local);

  MPI_File fhandle;
  int ierr = MPI_File_open(MPI_COMM_WORLD, tmp_name,
			   MPI_MODE_WRONLY | MPI_MODE_CREATE,
			   MPI_INFO_NULL, &fhandle);
  stop_on_io_error(ierr, tmp_name, "MPI_File_open()");
  ierr = MPI_File_set_size(fhandle, 0);
  stop_on_io_error(ierr, tmp_name, "MPI_File_set_size()");

  int lvol = problem_params.l_vol;
  size_t n_doubles = (size_t)lvol*NC*NS*2;
  double *buffer = qpb_alloc(n_doubles*sizeof(double));

  for(int i=0; i<n_modes; i++)
    {
      for(int v=0; v<lvol; v++)
	for(int cs=0; cs<NC*NS; cs++)
	  {
	    buffer[((size_t)v*NC*NS + cs)*2]     = V[i].bulk[v][cs].re;
	    buffer[((size_t)v*NC*NS + cs)*2 + 1] = V[i].bulk[v][cs].im;
	  }
      if(!qpb_is_bigendian())
	qpb_byte_swap_double(buffer, n_doubles);

      ierr = MPI_File_set_view(fhandle, i*mode_size(), site, local, "native",
			       MPI_INFO_NULL);
      stop_on_io_error(ierr, tmp_name, "MPI_File_set_view()");
      MPI_Status status;
      ierr = MPI_File_write_all(fhandle, buffer, lvol, site, &status);
      stop_on_io_error(ierr, tmp_name, "MPI_File_write_all()");
    }
  free(buffer);

  MPI_Offset size = 0;
  ierr = MPI_File_get_size(fhandle, &size);
  if(size != n_modes*mode_size())
    ierr = MPI_ERR_FILE;
  stop_on_io_error(ierr, tmp_name, "checking the size of the written file");
  ierr = MPI_File_close(&fhandle);
  stop_on_io_error(ierr, tmp_name, "MPI_File_close()");
  MPI_Type_free(&local);
  MPI_Type_free(&site);

  ierr = MPI_SUCCESS;
  if(am_master && rename(tmp_name, fname) != 0)
    ierr = MPI_ERR_FILE;
  stop_on_io_error(ierr, fname, "renaming the temporary file");
  return;
}


/* Reads the first n_modes modes of the file into V (fields initialised by the
   caller).  Stops the program if the file holds fewer. */
void
qpb_kernel_modes_read(qpb_spinor_field *V, int n_modes, char fname[])
{
  MPI_File fhandle;
  int ierr = MPI_File_open(MPI_COMM_WORLD, fname, MPI_MODE_RDONLY,
			   MPI_INFO_NULL, &fhandle);
  stop_on_io_error(ierr, fname, "MPI_File_open()");

  MPI_Offset size = 0;
  ierr = MPI_File_get_size(fhandle, &size);
  stop_on_io_error(ierr, fname, "MPI_File_get_size()");
  if(size % mode_size() != 0)
    {
      error("%s: size is not a whole number of modes of this lattice, quiting\n",
	    fname);
      exit(QPB_FILE_ERROR);
    }
  if(size < n_modes*mode_size())
    {
      error("%s: holds %d modes, %d requested, quiting\n", fname,
	    (int)(size/mode_size()), n_modes);
      exit(QPB_FILE_ERROR);
    }

  MPI_Datatype site, local;
  mode_types_init(&site, &local);

  int lvol = problem_params.l_vol;
  size_t n_doubles = (size_t)lvol*NC*NS*2;
  double *buffer = qpb_alloc(n_doubles*sizeof(double));

  for(int i=0; i<n_modes; i++)
    {
      ierr = MPI_File_set_view(fhandle, i*mode_size(), site, local, "native",
			       MPI_INFO_NULL);
      stop_on_io_error(ierr, fname, "MPI_File_set_view()");
      MPI_Status status;
      ierr = MPI_File_read_all(fhandle, buffer, lvol, site, &status);
      stop_on_io_error(ierr, fname, "MPI_File_read_all()");

      if(!qpb_is_bigendian())
	qpb_byte_swap_double(buffer, n_doubles);
      for(int v=0; v<lvol; v++)
	for(int cs=0; cs<NC*NS; cs++)
	  {
	    V[i].bulk[v][cs].re = buffer[((size_t)v*NC*NS + cs)*2];
	    V[i].bulk[v][cs].im = buffer[((size_t)v*NC*NS + cs)*2 + 1];
	  }
    }
  free(buffer);

  ierr = MPI_File_close(&fhandle);
  stop_on_io_error(ierr, fname, "MPI_File_close()");
  MPI_Type_free(&local);
  MPI_Type_free(&site);
  return;
}


/* Reads n_modes modes and verifies that they are eigenmodes of THIS kernel,
   which a file made with another configuration, shift, time BC, rho, c_sw or
   Dslash operator fails.  Stops the program if ||X v - lambda v|| / |lambda| of
   any mode exceeds the tolerance.  It cannot tell whether a lower mode is
   missing from the file. */
void
qpb_kernel_modes_load(qpb_spinor_field *V, qpb_double *lambda, int n_modes,
		      char fname[], qpb_double tolerance, qpb_kernel *kernel)
{
  qpb_double *res = qpb_alloc(sizeof(qpb_double)*n_modes);

  qpb_kernel_modes_read(V, n_modes, fname);
  qpb_double dev = qpb_kernel_modes_check(V, lambda, res, n_modes, kernel);
  qpb_kernel_modes_print(lambda, res, n_modes);

  if(!(dev <= ORTHONORMALITY_LIMIT))
    {
      error("%s: modes are not orthonormal (deviation = %e), quiting\n",
	    fname, dev);
      exit(QPB_FILE_ERROR);
    }
  for(int i=0; i<n_modes; i++)
    if(!(res[i] <= tolerance*fabs(lambda[i])))
      {
	error("%s: mode %d has ||res||/|lambda| = %e, above %e: not an eigenmode "
	      "of this kernel to the accuracy of the inner solver, quiting\n",
	      fname, i, res[i]/fabs(lambda[i]), tolerance);
	exit(QPB_FILE_ERROR);
      }

  free(res);
  return;
}
