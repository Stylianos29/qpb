#include <qpb.h>

/*
  Computes the eigenmodes of lowest |lambda| of the overlap kernel
  X = γ5 (D - rho) and stores them in a file, from which the overlap programs
  can deflate their sign function ("Kernel modes file" key) instead of running
  their own Lanczos.

  X, hence the file, is fixed by the configuration with its smearing, shifts
  and time BC, the Dslash operator, c_sw and rho.  The gauge keys are those of
  the overlap invert programs, so that both build the same X.  See
  lib/qpb_kernel_modes.c for the method, the accuracy and the file format.
*/

enum {
  CONF_ILDG,
  CONF_RAW_32,
  CONF_RAW_64,
} conf_format;

enum {
  CONF_SMEARING_STOUT,
  CONF_SMEARING_APE,
} conf_smearing_type;

enum qpb_operators which_dslash_op;

void
usage(char *argv[])
{
  fprintf(stderr, "Usage: %s geom=NZ,NY,NX PARAM_FILE\n", argv[0]);
  return;
}

int
main(int argc, char *argv[])
{
  /* calls MPI_Init() */
  qpb_msg_passing_init(&argc, &argv);

  /* check and parse command line arguments */
  if(argc != 3)
    {
      usage(argv);
      exit(QPB_ARGS_ERROR);
    }
  char *geom = argv[1];
  int procs[ND-1];
  if(strcmp(strtok(geom, "="), "geom")
     != 0)
    {
      usage(argv);
      exit(QPB_ARGS_ERROR);
    }
  for(int i=0; i<ND-1; i++)
    {
      procs[i] = atoi(strtok(NULL, ","));
    }

  /* parse parameter (input) file */
  char aux_string[QPB_MAX_STRING];
  qpb_init_parser(argv[2]);

  int g_dim[ND];
  if(sscanf(qpb_parse("Dimensions"), "%d %d %d %d",
	    g_dim, g_dim+1, g_dim+2, g_dim+3)!=ND)
    {
      error("error parsing for %s\n",
	      "Dimensions");
      exit(QPB_PARSER_ERROR);
    }
  if(sscanf(qpb_parse("Conf"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n",
	    "Conf");
      exit(QPB_PARSER_ERROR);
    }
  enum qpb_field_init_opts conf_opt;
  if(strcmp(aux_string, "file") == 0)
    conf_opt = QPB_FILE;
  else if(strcmp(aux_string, "unit") == 0)
    conf_opt = QPB_UNIT;
  else
    {
      error("%s: option should be one of: ", "Conf");
      error("%s, ", "unit");
      error("%s\n", "file");
      exit(QPB_PARSER_ERROR);
    };
  char conf_file[QPB_MAX_STRING];
  switch(conf_opt)
    {
    case QPB_ZERO:
      break;
    case QPB_UNIT:
      break;
    case QPB_FILE:
      if(sscanf(qpb_parse("Conf file"), "%s",
		conf_file)!=1)
	{
	  error("error parsing for %s\n",
		"Conf file");
	  exit(QPB_PARSER_ERROR);
	}
      if(sscanf(qpb_parse("Conf format"), "%s",
		aux_string)!=1)
	{
	  error("error parsing for %s\n",
		"Conf format");
	  exit(QPB_PARSER_ERROR);
	}
      if(strcmp(aux_string, "ildg") == 0)
	conf_format = CONF_ILDG;
      else if(strcmp(aux_string, "raw_32") == 0)
	conf_format = CONF_RAW_32;
      else if(strcmp(aux_string, "raw_64") == 0)
	conf_format = CONF_RAW_64;
      else
	{
	  error("%s: option should be one of: ", "Conf format");
	  error("%s, ", "raw_32");
	  error("%s, ", "raw_64");
	  error("%s\n", "ildg");
	  exit(QPB_PARSER_ERROR);
	}
      break;
    case QPB_RAND:
      break;
    }

  char *conf_smearing_name, *conf_smearing_param_name;
  if(sscanf(qpb_parse("Conf smearing type"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n",
	    "Conf smearing type");
      exit(QPB_PARSER_ERROR);
    }
  if(strcmp(aux_string, "APE") == 0)
    {
      conf_smearing_type = CONF_SMEARING_APE;
      conf_smearing_name = "APE";
      conf_smearing_param_name = "alpha";
    }
  else if(strcmp(aux_string, "Stout") == 0)
    {
      conf_smearing_type = CONF_SMEARING_STOUT;
      conf_smearing_name = "Stout";
      conf_smearing_param_name = "rho";
    }
  else
    {
      error("%s: option should be one of: ", "Conf smearing type");
      error("%s, ", "APE");
      error("%s\n", "Stout");
      exit(QPB_PARSER_ERROR);
    };

  qpb_double conf_smearing_param;
  sprintf(aux_string, "%s smearing %s", conf_smearing_name, conf_smearing_param_name);
  if(sscanf(qpb_parse(aux_string), "%lf", &conf_smearing_param)!=1)
    {
      error("error parsing for %s\n",
	    aux_string);
      exit(QPB_PARSER_ERROR);
    }

  int conf_smearing_niter;
  sprintf(aux_string, "%s smearing iterations", conf_smearing_name);
  if(sscanf(qpb_parse(aux_string), "%d", &conf_smearing_niter)!=1)
    {
      error("error parsing for %s\n",
	    aux_string);
      exit(QPB_PARSER_ERROR);
    }

  int shifts[ND];
  if(sscanf(qpb_parse("Gauge shifts"), "%d %d %d %d",
	    shifts, shifts+1, shifts+2, shifts+3)!=ND)
    {
      error("error parsing for %s\n",
	      "Shifts");
      exit(QPB_PARSER_ERROR);
    }
  if(shifts[0]<0 ||
     shifts[1]<0 ||
     shifts[2]<0 ||
     shifts[3]<0)
    {
      error("only provide positive shifts, quitting\n");
      exit(QPB_PARAMETERS_ERROR);
    }

  if(shifts[0] > g_dim[0]-1 ||
     shifts[1] > g_dim[1]-1 ||
     shifts[2] > g_dim[2]-1 ||
     shifts[3] > g_dim[3]-1)
    {
      error("shift(s) go beyond lattice length(s), quitting\n");
      exit(QPB_PARAMETERS_ERROR);
    }

  unsigned int seed;
  if(sscanf(qpb_parse("Random seed"), "%u", &seed)!=1)
    {
      error("error parsing for %s\n",
	    "Random seed");
      exit(QPB_PARSER_ERROR);
    }

  if(sscanf(qpb_parse("Dslash operator"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n",
	    "Dslash operator");
      exit(QPB_PARSER_ERROR);
    }
  /* which_dslash_op is a global */
  if(strcmp(aux_string, "Brillouin") == 0)
    which_dslash_op = QPB_DSLASH_BRILLOUIN;
  else if(strcmp(aux_string, "Standard") == 0)
    which_dslash_op = QPB_DSLASH_STANDARD;
  else
    {
      error("%s: option should be one of: ", "Dslash operator");
      error("%s, ", "Brillouin");
      error("%s\n", "Standard");
      exit(QPB_PARSER_ERROR);
    };

  qpb_double rho;
  if(sscanf(qpb_parse("rho"), "%lf", &rho)!=1)
    {
      error("error parsing for %s\n",
	    "rho");
      exit(QPB_PARSER_ERROR);
    }

  qpb_double c_sw;
  if(sscanf(qpb_parse("c_sw"), "%lf", &c_sw)!=1)
    {
      error("error parsing for %s\n",
	    "c_sw");
      exit(QPB_PARSER_ERROR);
    }

  qpb_double timebc;
  if(sscanf(qpb_parse("BC in time"), "%lf", &timebc)!=1)
    {
      error("error parsing for %s\n",
	    "BC in time");
      exit(QPB_PARSER_ERROR);
    }

  if(timebc != 1 && which_dslash_op == QPB_DSLASH_BRILLOUIN)
    {
      error("\n WARNING: Arbitrary boundary conditions in time are only implemented for Standard Operator\n");
      error(" WARNING: overriding to periodic (setting BC in time = 1)\n\n");
      timebc = 1;
    }

  int n_modes;
  if(sscanf(qpb_parse("Number of modes"), "%d", &n_modes)!=1)
    {
      error("error parsing for %s\n",
	    "Number of modes");
      exit(QPB_PARSER_ERROR);
    }
  if(n_modes < 1)
    {
      error("Number of modes = %d must be positive, quitting\n", n_modes);
      exit(QPB_PARAMETERS_ERROR);
    }

  /* The library checks the ranges of the next two */
  qpb_double modes_epsilon;
  if(sscanf(qpb_parse("Kernel modes epsilon"), "%lf", &modes_epsilon)!=1)
    {
      error("error parsing for %s\n",
	    "Kernel modes epsilon");
      exit(QPB_PARSER_ERROR);
    }

  int Lanczos_max_vectors;
  if(sscanf(qpb_parse("Lanczos max vectors"), "%d", &Lanczos_max_vectors)!=1)
    {
      error("error parsing for %s\n",
	    "Lanczos max vectors");
      exit(QPB_PARSER_ERROR);
    }

  char modes_file[QPB_MAX_STRING];
  if(sscanf(qpb_parse("Kernel modes file"), "%s", modes_file)!=1)
    {
      error("error parsing for %s\n",
	    "Kernel modes file");
      exit(QPB_PARSER_ERROR);
    }

  qpb_finalize_parser();

  /* initialize cartesian grid and index tables */
  qpb_init(g_dim, procs);

  print(" (Lt, Lz, Ly, Lx) = (%2d,%2d,%2d,%2d)\n",
	problem_params.g_dim[0],
	problem_params.g_dim[1],
	problem_params.g_dim[2],
	problem_params.g_dim[3]);
  print(" Processes = (1,%2d,%2d,%2d)\n", procs[0], procs[1], procs[2]);
  int nthreads = 1;
#ifdef OPENMP
#pragma omp parallel
  nthreads = omp_get_num_threads();
#endif
  print(" Threads per process = %2d\n", nthreads);
  switch(conf_opt)
    {
    case QPB_ZERO:
      print(" Gauge field = Zeros\n");
      break;
    case QPB_UNIT:
      print(" Gauge field = Unit\n");
      break;
    case QPB_FILE:
      if(conf_format == CONF_ILDG)
	{
	  print(" Gauge field (ildg) = %s\n", conf_file);
	}
      else if(conf_format == CONF_RAW_32)
	{
	  print(" Gauge field (raw_32) = %s\n", conf_file);
	}
      else if(conf_format == CONF_RAW_64)
	{
	  print(" Gauge field (raw_64) = %s\n", conf_file);
	}
      break;
    case QPB_RAND:
      print(" Gauge field = Random\n");
      break;
    }
  print(" %s %s = %g\n", conf_smearing_name, conf_smearing_param_name, conf_smearing_param);
  print(" %s iterations = %d\n", conf_smearing_name, conf_smearing_niter);
  print(" Conf shifts = %d %d %d %d\n", shifts[0], shifts[1], shifts[2], shifts[3]);
  print(" BC in time = %g\n", timebc);
  switch(which_dslash_op)
    {
    case QPB_DSLASH_BRILLOUIN:
      print(" Dslash operator is Brillouin\n");
      break;
    case QPB_DSLASH_STANDARD:
      print(" Dslash operator is Standard\n");
      break;
    }
  print(" Clover param = %g\n", c_sw);
  print(" rho = %g\n", rho);
  print(" Number of modes = %d\n", n_modes);
  print(" Kernel modes epsilon = %e\n", modes_epsilon);
  print(" Lanczos max vectors = %d\n", Lanczos_max_vectors);
  print(" Kernel modes file = %s\n", modes_file);

  qpb_kernel_modes_test_writable(modes_file);

  qpb_rng_init(seed);
  problem_params.timebc = timebc;

  /* allocate gauge field */
  qpb_gauge_field gauge = qpb_gauge_field_init();

  /* read in configuration */
  switch(conf_opt)
    {
    case QPB_ZERO:
      break;
    case QPB_UNIT:
      qpb_gauge_field_set_unit(gauge);
      break;
    case QPB_FILE:
      if(conf_format == CONF_RAW_32)
	{
	  qpb_read_raw32_gauge(gauge, conf_file);
	}
      else if(conf_format == CONF_RAW_64)
	{
	  qpb_read_raw64_gauge(gauge, conf_file);
	}
      else if(conf_format == CONF_ILDG)
	{
	  qpb_read_ildg_gauge(gauge, conf_file);
	}
      break;
    case QPB_RAND:
      break;
    }

  /* Calculate plaquette */
  qpb_double plaquette = qpb_plaquette(gauge);
  print(" Plaquette = %12.8f\n", plaquette);

  /* Smear the gauge field */
  qpb_gauge_field smearedgauge = qpb_gauge_field_init();
  if(conf_smearing_niter != 0)
    {
      qpb_double t = qpb_stop_watch(0);
      print(" %s smear gauge field...\n", conf_smearing_name);
      switch(conf_smearing_type)
	{
	case CONF_SMEARING_APE:
	  qpb_apesmear_niter(smearedgauge, gauge, conf_smearing_param, conf_smearing_niter);
	  break;
	case CONF_SMEARING_STOUT:
	  qpb_stoutsmear_niter(smearedgauge, gauge, conf_smearing_param, conf_smearing_niter);
	  break;
	}
      plaquette = qpb_plaquette(smearedgauge);
      t = qpb_stop_watch(t);
      print(" Plaquette = %12.8f, %g sec\n", plaquette, t);
    }
  else
    {
      qpb_gauge_field_copy(smearedgauge, gauge);
    }
  qpb_gauge_field_finalize(gauge);

  /* Shift it */
  qpb_gauge_field_shift(smearedgauge, shifts);

  /* Clover term */
  qpb_clover_term clover_term = qpb_clover_term_init();
  qpb_clover_term_get(clover_term, smearedgauge);

  qpb_diagonal_links diagonal_links;
  void *kernel_links = NULL;
  switch(which_dslash_op)
    {
    case QPB_DSLASH_BRILLOUIN:
      diagonal_links = qpb_diagonal_links_init();
      int project_diagonal_links = 0;
      qpb_diagonal_links_get(diagonal_links, smearedgauge, project_diagonal_links);
      kernel_links = &diagonal_links;
      break;
    case QPB_DSLASH_STANDARD:
      kernel_links = &smearedgauge;
      break;
    }

  qpb_kernel kernel;
  qpb_kernel_init(&kernel, kernel_links, clover_term, rho, c_sw);

  qpb_spinor_field *modes = qpb_alloc(sizeof(qpb_spinor_field)*n_modes);
  for(int i=0; i<n_modes; i++)
    modes[i] = qpb_spinor_field_init();
  qpb_double *lambda = qpb_alloc(sizeof(qpb_double)*n_modes);
  qpb_double *res = qpb_alloc(sizeof(qpb_double)*n_modes);
  qpb_double theta_next, theta_max;

  qpb_double t = qpb_stop_watch(0);
  int n_vectors = qpb_kernel_modes_build(modes, lambda, res, n_modes, modes_epsilon,
					 Lanczos_max_vectors, &kernel,
					 &theta_next, &theta_max);
  t = qpb_stop_watch(t);

  qpb_kernel_modes_print(lambda, res, n_modes);
  print(" X^2 Ritz values: theta_%d = %.12e, theta_max = %.12e\n",
	n_modes+1, theta_next, theta_max);
  print(" Total number of Lanczos algorithm iterations = %d\n", n_vectors);
  print(" Kernel modes built in t = %f sec\n", t);

  t = qpb_stop_watch(0);
  qpb_kernel_modes_write(modes, n_modes, modes_file);
  t = qpb_stop_watch(t);
  print(" Kernel modes written in t = %f sec\n", t);

  /* clean up */
  for(int i=0; i<n_modes; i++)
    qpb_spinor_field_finalize(modes[i]);
  free(modes);
  free(lambda);
  free(res);
  qpb_kernel_finalize(&kernel);
  if(which_dslash_op == QPB_DSLASH_BRILLOUIN)
    qpb_diagonal_links_finalize(diagonal_links);
  qpb_gauge_field_finalize(smearedgauge);
  qpb_clover_term_finalize(clover_term);
  qpb_rng_finalize();
  qpb_finalize();
  return 0;
}
