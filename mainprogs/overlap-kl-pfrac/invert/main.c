#include <qpb.h>

enum {
  INVERT_VECTORS,
  INVERT_PROPAGATOR
} invert_mode;

enum {
  CONF_ILDG,
  CONF_RAW_32,
  CONF_RAW_64,
} conf_format;

enum {
  CONF_SMEARING_STOUT,
  CONF_SMEARING_APE,
} conf_smearing_type;

enum {
  BICGSTAB,
  CG,
  MSCG,
  BICGGAMMA5
} solver;

enum {
  SOURCE_POINT,
  SOURCE_ZERO,
  SOURCE_STOCH,
  SOURCE_FILE
} source_opt;

enum {
  SOURCE_NOT_SMEARED,
  SOURCE_SMEARED
} source_smearing;

enum {
  STOCH_SOURCE_Z4,
  STOCH_SOURCE_Z4_T,
  STOCH_SOURCE_UNIFORM
} stochastic_source;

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
  if(sscanf(qpb_parse("Invert mode"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n", 
	    "Invert mode");
      exit(QPB_PARSER_ERROR);
    }
  if(strcmp(aux_string, "propagator") == 0)
    {
      invert_mode = INVERT_PROPAGATOR;  
    }
  else if(strcmp(aux_string, "vectors") == 0)
    {
      invert_mode = INVERT_VECTORS;
    }
  else
    {
      error("%s: option should be one of: ", "Invert mode");
      error("%s, ", "propagator"); 
      error("%s\n", "vectors"); 
      exit(QPB_PARSER_ERROR);
    };

  int n_spinors;
  switch(invert_mode)
    {
    case INVERT_VECTORS:
      if(sscanf(qpb_parse("Number of vectors"), "%d", &n_spinors)!=1)
	{
	  error("error parsing for %s\n",
		"Number of vectors");
	  exit(QPB_PARSER_ERROR);
	}
      break;
    case INVERT_PROPAGATOR:
	    n_spinors = 12;
      break;
    }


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
	  error("%s, ", "raw"); 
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
      conf_smearing_name = strdup("APE");
      conf_smearing_param_name = strdup("alpha");      
    }
  else if(strcmp(aux_string, "Stout") == 0)
    {
      conf_smearing_type = CONF_SMEARING_STOUT;
      conf_smearing_name = strdup("Stout");
      conf_smearing_param_name = strdup("rho");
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
  
  qpb_double mass;
  if(sscanf(qpb_parse("mass"), "%lf", &mass)!=1)
    {
      error("error parsing for %s\n",
	    "mass");
      exit(QPB_PARSER_ERROR);
    }
    
  qpb_double rho;
  if(sscanf(qpb_parse("rho"), "%lf", &rho)!=1)
    {
      error("error parsing for %s\n",
	    "rho");
      exit(QPB_PARSER_ERROR);
    }

  if(sscanf(qpb_parse("KL class"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n", 
	    "KL class");
      exit(QPB_PARSER_ERROR);
    }

  enum qpb_kl_classes kl_class;
  if(strcmp(aux_string, "11") == 0)
    kl_class = KL_CLASS_11;
  else
    {
      error("%s: option currently supports: ", "KL class");
      error("%s\n", "11"); 
      exit(QPB_PARSER_ERROR);
    }
  
  int kl_iters;
  if(sscanf(qpb_parse("KL iters"), "%d", &kl_iters)!=1)
    {
      error("error parsing for %s\n", 
	    "KL iters");
      exit(QPB_PARSER_ERROR);
    }
  if(kl_iters<1)
    {
      error("only provide positive integer values for KL iters, quiting\n");
      exit(QPB_PARAMETERS_ERROR);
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

  if(sscanf(qpb_parse("Source"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n", 
	    "Source");
      exit(QPB_PARSER_ERROR);
    }
  if(strcmp(aux_string, "zero") == 0)
    source_opt = SOURCE_ZERO;
  else if(strcmp(aux_string, "point") == 0)
    source_opt = SOURCE_POINT;
  else if(strcmp(aux_string, "file") == 0)
    source_opt = SOURCE_FILE;
  else if(strcmp(aux_string, "stochastic") == 0)
    source_opt = SOURCE_STOCH;
  else
    {
      error("%s: option should be one of: ", "Source");
      error("%s, ", "zero"); 
      error("%s, ", "point"); 
      error("%s, ", "read"); 
      error("%s\n", "stochastic"); 
      exit(QPB_PARSER_ERROR);
    };

  if(sscanf(qpb_parse("Source smearing"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n", 
	    "Source smearing");
      exit(QPB_PARSER_ERROR);
    }

  if(strcmp(aux_string, "yes") == 0)
    source_smearing = SOURCE_SMEARED;
  else if(strcmp(aux_string, "no") == 0)
    source_smearing = SOURCE_NOT_SMEARED;
  else
    {
      error("%s: option should be one of: ", "Source smearing");
      error("%s, ", "yes"); 
      error("%s\n", "no"); 
      exit(QPB_PARSER_ERROR);
    };

  int n_gauss, n_conf_smearing_gauss;
  qpb_double delta_gauss, param_conf_smearing_gauss;
  switch(source_smearing)
    {
    case SOURCE_SMEARED:
      if(sscanf(qpb_parse("Gaussian smearing iterations"), "%d", &n_gauss)!=1)
	{
	  error("error parsing for %s\n", 
		"Gaussian smearing iterations");
	  exit(QPB_PARSER_ERROR);	  
	}

      if(sscanf(qpb_parse("Gaussian smearing delta"), "%lf", &delta_gauss)!=1)
	{
	  error("error parsing for %s\n", 
		"Gaussian smearing delta");
	  exit(QPB_PARSER_ERROR);	  
	}

      sprintf(aux_string, "Gaussian smearing %s iterations", conf_smearing_name);
      if(sscanf(qpb_parse(aux_string), "%d", &n_conf_smearing_gauss)!=1)
	{
	  error("error parsing for %s\n", 
		aux_string);
	  exit(QPB_PARSER_ERROR);	  
	}

      sprintf(aux_string, "Gaussian smearing %s %s", conf_smearing_name, conf_smearing_param_name);
      if(sscanf(qpb_parse(aux_string), "%lf", &param_conf_smearing_gauss)!=1)
	{
	  error("error parsing for %s\n", 
		aux_string);
	  exit(QPB_PARSER_ERROR);	  
	}
      break;

    case SOURCE_NOT_SMEARED:
      break;
    }

  char source_file[QPB_MAX_STRING];
  int source_coords[n_spinors][ND+2];
  switch(source_opt)
    {      
    case SOURCE_POINT:
      switch(invert_mode)
	{
	case INVERT_VECTORS:
	  /* Read point-source coords for each spinor */
	  for(int s=0; s<n_spinors; s++)
	    {
	      sprintf(aux_string, "Point source %d coords", s);
	      if(sscanf(qpb_parse(aux_string), /* t, z, y, x, spin, col */
			"%d %d %d %d %d %d", 
			source_coords[s],
			source_coords[s]+1,
			source_coords[s]+2,
			source_coords[s]+3,
			source_coords[s]+4,
			source_coords[s]+5)!=6)
		{
		  error("error parsing for %s\n",
			aux_string);
		  exit(QPB_PARSER_ERROR);
		}
	    }
	  break;
	case INVERT_PROPAGATOR:
	  if(sscanf(qpb_parse("Point source coords"), /* t, z, y, x */
		    "%d %d %d %d", 
		    source_coords[0],
		    source_coords[0]+1,
		    source_coords[0]+2,
		    source_coords[0]+3)!=4)
	    {
	      error("error parsing for %s\n",
		    "Point source coords");
	      exit(QPB_PARSER_ERROR);
	    }
	  for(int s=0; s<n_spinors; s++) /* n_spinors == 12 in INVERT_PROPAGATOR mode */
	    {
	      int col = s%NC;
	      int sp = s/NC;
	      source_coords[s][0] = source_coords[0][0];
	      source_coords[s][1] = source_coords[0][1];
	      source_coords[s][2] = source_coords[0][2];
	      source_coords[s][3] = source_coords[0][3];
	      source_coords[s][4] = sp;
	      source_coords[s][5] = col;
	    }
	  break;	  
	}
      break;
    case SOURCE_FILE:
      if(sscanf(qpb_parse("Source file"), "%s", source_file)!=1)
	{
	  error("error parsing for %s\n", 
		  "Source file");
	  exit(QPB_PARSER_ERROR);
	}
      break;
    case SOURCE_STOCH:
      if(sscanf(qpb_parse("Stochastic source type"), "%s", aux_string)!=1)
	{
	  error("error parsing for %s\n", 
		"Stochastic source type");
	  exit(QPB_PARSER_ERROR);
	}
      else if(strcmp(aux_string, "Z4") == 0)
	{
	  stochastic_source = STOCH_SOURCE_Z4;  
	}
      else if(strcmp(aux_string, "Z4-T") == 0)
	{
	  stochastic_source = STOCH_SOURCE_Z4_T;  
	  if(sscanf(qpb_parse("Z4 source time"), "%d", source_coords[0])!=1)
	    {
	      error("error parsing for %s\n",
		    "Z4 source time");
	      exit(QPB_PARSER_ERROR);
	    }
	}
      else if(strcmp(aux_string, "uniform") == 0)
	{
	  stochastic_source = STOCH_SOURCE_UNIFORM;
	}
      else
	{
	  error("%s: option should be one of: ", "Stochastic source type");
	  error("%s, ", "Z4"); 
	  error("%s, ", "Z4-T"); 
	  error("%s\n", "uniform"); 
	  exit(QPB_PARSER_ERROR);
	}
      break;      
    case SOURCE_ZERO:
      break;
    }


  int numb_shifts;
  qpb_double *ms_shifts = NULL;

  if(sscanf(qpb_parse("Outer solver"), "%s", aux_string)!=1)
    {
      error("error parsing for %s\n", 
	    "Outer solver");
      exit(QPB_PARSER_ERROR);
    }
  if(strcmp(aux_string, "bicgstab") == 0)
    {
      solver = BICGSTAB;
      numb_shifts = 1;
    }
  else if(strcmp(aux_string, "cg") == 0)
    {
      solver = CG;
      numb_shifts = 1;
    }
  else if(strcmp(aux_string, "bicgg5") == 0)
    {
      solver = BICGGAMMA5;
      numb_shifts = 1;
    }
  else if(strcmp(aux_string, "mscg") == 0)
    {
      solver = MSCG;

      if(sscanf(qpb_parse("Number of shifts"), "%d", &numb_shifts)!=1)
	{
	  error("error parsing for %s\n",
		"Number of shifts");
	  exit(QPB_PARSER_ERROR);
	}
      
      ms_shifts = malloc(sizeof(qpb_double)*numb_shifts);
      for(int i=1; i<=numb_shifts; i++)
	{
	  sprintf(aux_string, "Shift %d", i);
	  if(sscanf(qpb_parse(aux_string), "%lf", &ms_shifts[i-1])!=1)
	    {
	      error("error parsing for %s\n",
		    aux_string);
	      exit(QPB_PARSER_ERROR);
	    }
	}
    }
  else
    {
      error("%s: option should be one of: ", "Outer solver");
      error("%s, ", "bicgstab"); 
      error("%s, ", "cg"); 
      error("%s, ", "bicgg5");
      error("%s\n", "mscg"); 
      exit(QPB_PARSER_ERROR);
    };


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

  qpb_double c_sw;
  if(sscanf(qpb_parse("c_sw"), "%lf", &c_sw)!=1)
    {
      error("error parsing for %s\n",
	    "c_sw");
      exit(QPB_PARSER_ERROR);
    }
  qpb_double outer_epsilon;
  if(sscanf(qpb_parse("Outer solver epsilon"), "%lf", &outer_epsilon)!=1)
    {
      error("error parsing for %s\n",
	    "Outer solver epsilon");
      exit(QPB_PARSER_ERROR);
    }
  int outer_max_iters;
  if(sscanf(qpb_parse("Outer solver max iters"), "%d", &outer_max_iters)!=1)
    {
      error("error parsing for %s\n",
	    "Outer solver max iters");
      exit(QPB_PARSER_ERROR);
    }
  qpb_double ms_epsilon;
  if(sscanf(qpb_parse("Inner solver epsilon"), "%lf", &ms_epsilon)!=1)
    {
      error("error parsing for %s\n",
	    "Inner solver epsilon");
      exit(QPB_PARSER_ERROR);
    }
  int ms_max_iters;
  if(sscanf(qpb_parse("Inner solver max iters"), "%d", &ms_max_iters)!=1)
    {
      error("error parsing for %s\n",
	    "Inner solver max iters");
      exit(QPB_PARSER_ERROR);
    }

  /* Deflation subspace build: the Lanczos pass that produces the low modes of
     X^2 runs until the retained Ritz values are stable to this tolerance. */
  qpb_double Lanczos_epsilon;
  if(sscanf(qpb_parse("Lanczos epsilon"), "%lf", &Lanczos_epsilon)!=1)
    {
      error("error parsing for %s\n",
	    "Lanczos epsilon");
      exit(QPB_PARSER_ERROR);
    }
  int Lanczos_max_vectors;
  if(sscanf(qpb_parse("Lanczos max vectors"), "%d", &Lanczos_max_vectors)!=1)
    {
      error("error parsing for %s\n",
	    "Lanczos max vectors");
      exit(QPB_PARSER_ERROR);
    }
  if(Lanczos_max_vectors < 2 || Lanczos_max_vectors > QPB_KL_DEFL_MAX_VECTORS)
    {
      error("Lanczos max vectors = %d out of range [2, %d], quiting\n",
	    Lanczos_max_vectors, QPB_KL_DEFL_MAX_VECTORS);
      exit(QPB_PARAMETERS_ERROR);
    }

  int use_preconditioning;
  char prec_toggle[256];
  if(sscanf(qpb_parse("Preconditioning"), "%s", prec_toggle) != 1)
    {
      error("error parsing for %s\n", "Preconditioning");
      exit(QPB_PARSER_ERROR);
    }
  if(strcmp(prec_toggle, "yes") == 0)
    use_preconditioning = 1;
  else if(strcmp(prec_toggle, "no") == 0)
    use_preconditioning = 0;
  else
    {
      error("valid options for Preconditioning are yes or no\n");
      exit(QPB_PARAMETERS_ERROR);
    }
  qpb_double prec_epsilon = 0;
  int prec_max_iter = 0;
  qpb_double prec_ms_epsilon = 0.0;
  if(use_preconditioning)
  {
    if(sscanf(qpb_parse("Preconditioner solver epsilon"), "%lf", &prec_epsilon)!=1)
      {
        error("error parsing for %s\n",
        "Preconditioner solver epsilon");
        exit(QPB_PARSER_ERROR);
      }
    if(prec_epsilon <= 0 || prec_epsilon >= 1)
      {
        error("Preconditioner solver epsilon must be in (0, 1), quitting\n");
        exit(QPB_PARAMETERS_ERROR);
      }
    if(sscanf(qpb_parse("Preconditioner MSCG epsilon"), "%lf", &prec_ms_epsilon) != 1)
      {
          error("error parsing for %s\n", "Preconditioner MSCG epsilon");
          exit(QPB_PARSER_ERROR);
      }
    if(prec_ms_epsilon <= 0 || prec_ms_epsilon >= 1)
      {
        error("Preconditioner MSCG epsilon must be in (0, 1), quitting\n");
        exit(QPB_PARAMETERS_ERROR);
      }
    if(sscanf(qpb_parse("Preconditioner max iters"), "%d", &prec_max_iter)!=1)
      {
        error("error parsing for %s\n",
        "Preconditioner max iters");
        exit(QPB_PARSER_ERROR);
      }
    if(prec_max_iter < 1)
      {
        error("only provide positive integer values for Preconditioner max iters, quitting\n");
        exit(QPB_PARAMETERS_ERROR);
      }
  }

  char sol_file[QPB_MAX_STRING];
  if(sscanf(qpb_parse("Solution file"), "%s", sol_file)!=1)
    {
      error("error parsing for %s\n",
	    "Solution file");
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

  qpb_double scaling_factor;
  if(sscanf(qpb_parse("Scaling factor"), "%lf", &scaling_factor)!=1)
  {
    error("error parsing for %s\n", "Mu");
    exit(QPB_PARSER_ERROR);
  }

  qpb_double prec_scaling_factor;
  if(sscanf(qpb_parse("Preconditioner scaling factor"), "%lf",
            &prec_scaling_factor)!=1)
  {
    error("error parsing for %s\n", "Preconditioner scaling factor");
    exit(QPB_PARSER_ERROR);
  }

  /* Optional: "Deflation = off" skips the low-mode deflation build entirely
     (whatever QPB_DEFL_K is); "on" or no key keeps the default behaviour. */
  int defl_off = 0;
  char *defl_switch = qpb_parse_optional("Deflation");
  if(defl_switch != NULL)
    {
      char defl_word[QPB_MAX_STRING];
      if(sscanf(defl_switch, "%s", defl_word)!=1)
	{
	  error("error parsing for %s\n", "Deflation");
	  exit(QPB_PARSER_ERROR);
	}
      if(strcmp(defl_word, "off") == 0)
	defl_off = 1;
      else if(strcmp(defl_word, "on") != 0)
	{
	  error("%s: option should be one of: ", "Deflation");
	  error("%s, ", "on");
	  error("%s\n", "off");
	  exit(QPB_PARSER_ERROR);
	}
    }
  /* Optional: "Deflation k = K" deflates exactly K low modes of X^2 in the
     sign function (K = 0 still runs the Lanczos, for the spectral data); no
     key keeps the compile-time QPB_DEFL_K.  Contradicts "Deflation = off". */
  int defl_k_on = 0;
  int defl_k = 0;
  char *defl_k_value = qpb_parse_optional("Deflation k");
  if(defl_k_value != NULL)
    {
      defl_k_on = 1;
      if(sscanf(defl_k_value, "%d", &defl_k)!=1)
	{
	  error("error parsing for %s\n", "Deflation k");
	  exit(QPB_PARSER_ERROR);
	}
    }
  if(defl_k_on && defl_off)
    {
      error("Deflation k contradicts Deflation = off, quiting\n");
      exit(QPB_PARAMETERS_ERROR);
    }
  if(defl_k_on)
    {
      /* validates k against its hard maximum; stops on error */
      qpb_overlap_kl_pfrac_set_deflation_k(defl_k);
      if(Lanczos_max_vectors < defl_k+1)
	{
	  error("Lanczos max vectors = %d must be at least Deflation k + 1"
		" = %d, quiting\n", Lanczos_max_vectors, defl_k+1);
	  exit(QPB_PARAMETERS_ERROR);
	}
    }
  if(defl_off)
    qpb_overlap_kl_pfrac_disable_deflation();

  /* Optional: "Low-mode start = on" starts every preconditioner (L1) BiCGStab
     from the minimal-residual guess over the lowest modes of D^dag D at the
     preconditioner's KL order; "off" or no key keeps the plain zero start. */
  int lm_on = 0;
  int lm_modes = 0;
  qpb_double lm_epsilon = 0.;
  int lm_max_vectors = 0;
  char *lm_switch = qpb_parse_optional("Low-mode start");
  if(lm_switch != NULL)
    {
      char lm_word[QPB_MAX_STRING];
      if(sscanf(lm_switch, "%s", lm_word)!=1)
	{
	  error("error parsing for %s\n", "Low-mode start");
	  exit(QPB_PARSER_ERROR);
	}
      if(strcmp(lm_word, "on") == 0)
	lm_on = 1;
      else if(strcmp(lm_word, "off") != 0)
	{
	  error("%s: option should be one of: ", "Low-mode start");
	  error("%s, ", "on");
	  error("%s\n", "off");
	  exit(QPB_PARSER_ERROR);
	}
    }
  if(lm_on)
    {
      if(!use_preconditioning)
	{
	  error("Low-mode start = on needs Preconditioning = yes, quiting\n");
	  exit(QPB_PARAMETERS_ERROR);
	}
      if(sscanf(qpb_parse("Low modes"), "%d", &lm_modes)!=1)
	{
	  error("error parsing for %s\n", "Low modes");
	  exit(QPB_PARSER_ERROR);
	}
      if(sscanf(qpb_parse("Low-mode Lanczos epsilon"), "%lf", &lm_epsilon)!=1)
	{
	  error("error parsing for %s\n", "Low-mode Lanczos epsilon");
	  exit(QPB_PARSER_ERROR);
	}
      if(sscanf(qpb_parse("Low-mode Lanczos max vectors"), "%d",
		&lm_max_vectors)!=1)
	{
	  error("error parsing for %s\n", "Low-mode Lanczos max vectors");
	  exit(QPB_PARSER_ERROR);
	}
      /* range checks (stop, never clamp) live in the library setter */
      qpb_overlap_kl_pfrac_set_lowmode_start(lm_modes, lm_epsilon,
					     lm_max_vectors);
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
  switch(source_smearing)
    {
    case SOURCE_SMEARED:
      print(" Will smear source\n");
      print(" Gaussian smearing = (%f, %d)\n", delta_gauss, n_gauss);
      print(" Gaussian source %s smearing = (%f, %d)\n", conf_smearing_name, param_conf_smearing_gauss, n_conf_smearing_gauss);
      break;
      
    case SOURCE_NOT_SMEARED:
      break;
    }

  switch(source_opt)
    {
    case SOURCE_POINT:
      switch(invert_mode)
	{
	case INVERT_VECTORS:
	  for(int s=0; s<n_spinors; s++)
	    print(" Point source coords (t, z, y, x, mu, col) = (%d, %d, %d, %d, %d, %d)\n",
		  source_coords[s][0], source_coords[s][1], source_coords[s][2], source_coords[s][3],
		  source_coords[s][4], source_coords[s][5]);
	  break;
	case INVERT_PROPAGATOR:
	  print(" Point source coords (t, z, y, x) = (%d, %d, %d, %d)\n",
		source_coords[0][0], source_coords[0][1], source_coords[0][2], source_coords[0][3]);
	  break;	  
	}
      break;
    case SOURCE_FILE:
      print(" Will read source from: %s\n", source_file);
      break;
    case SOURCE_STOCH:
      print(" Will generate a stochastic source\n");
      break;
    case SOURCE_ZERO:
      print(" Will set source to zero\n");      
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
  print(" mass = %.2f\n", mass);  
  print(" Clover param = %g\n", c_sw);
  print(" rho = %.2f\n", rho);
  print(" KL class = %d\n", 11);
  print(" KL iters = %d\n", kl_iters);
  print(" Mu = %.3f\n", scaling_factor);
  print(" Preconditioner Mu = %.3f\n", prec_scaling_factor);
  switch(solver)
  {
  case BICGSTAB:
    print(" Solver = BiCGStab \n");
    break;
  case CG:
    print(" Solver = CG\n");
    break;
  case BICGGAMMA5:
    print(" Solver = BiCGγ5\n");
    break;
  case MSCG:
    print(" Solver = msCG\n");
    for(int i=0; i<numb_shifts; i++)
    {
      print("\tShift %d = %10g\n", i+1, ms_shifts[i]);
    }
    break;
  }
  print(" Outer solver epsilon = %e\n", outer_epsilon);
  print(" Outer max solver iters = %d\n", outer_max_iters);
  print(" Inner solver epsilon = %e\n", ms_epsilon);
  print(" Inner max solver iters = %d\n", ms_max_iters);
  print(" Lanczos epsilon = %e\n", Lanczos_epsilon);
  print(" Lanczos max vectors = %d\n", Lanczos_max_vectors);
  if(defl_off)
    {
      print(" Deflation = off\n");
    }
  if(defl_k_on)
    {
      print(" Deflation k = %d\n", defl_k);
    }
  if(use_preconditioning) {
    print(" Preconditioning = yes\n");
    print(" Preconditioner solver epsilon = %e\n", prec_epsilon);
    print(" Preconditioner MSCG epsilon = %e\n", prec_ms_epsilon);
    print(" Preconditioner max iters = %d\n", prec_max_iter);
    if(lm_on) {
      print(" Low-mode start = on\n");
      print(" Low modes = %d\n", lm_modes);
      print(" Low-mode Lanczos epsilon = %e\n", lm_epsilon);
      print(" Low-mode Lanczos max vectors = %d\n", lm_max_vectors);
    }
  } else {
    print(" Preconditioning = no\n");
  }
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

  /* CONF_SMEARING smear the gauge field */
  qpb_gauge_field smearedgauge = qpb_gauge_field_init();
  if(conf_smearing_niter != 0)
    {

      qpb_double t = qpb_stop_watch(0);
      print(" %s smear gauge field...\n", conf_smearing_name);
      switch(conf_smearing_type) {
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

  /* Shift it */
  qpb_gauge_field_shift(smearedgauge, shifts);
  qpb_gauge_field_shift(gauge, shifts);

  /* Clover term */
  qpb_clover_term clover_term = qpb_clover_term_init();
  qpb_clover_term_get(clover_term, smearedgauge);

  /* Allocate source and solution spinor */
  qpb_spinor_field *source;
  qpb_spinor_field *sol;
  source = qpb_alloc(sizeof(qpb_spinor_field)*n_spinors);
  sol = qpb_alloc(sizeof(qpb_spinor_field)*n_spinors*numb_shifts);
  for(int i=0; i<n_spinors; i++)
    {
      source[i] = qpb_spinor_field_init();
      for(int j=0; j<numb_shifts; j++)
	sol[j+i*numb_shifts] = qpb_spinor_field_init();
    }
  
  switch(source_opt)
    {
    case SOURCE_ZERO:
      for(int i=0; i<n_spinors; i++)
	qpb_spinor_field_set_zero(source[i]);
      break;
    case SOURCE_POINT:
      for(int i=0; i<n_spinors; i++)
	qpb_spinor_field_set_delta(source[i], 
				   source_coords[i], 
				   source_coords[i][4],
				   source_coords[i][5]);
      break;
    case SOURCE_FILE:
      if(n_spinors == 1)
	{
	  qpb_read_spinor(source[0], source_file);
	}
      else
	{
	  error(" reading spinors in propagator mode not implemented\n");
	  exit(QPB_FILE_ERROR);
	}
      break;
    case SOURCE_STOCH:
      switch(stochastic_source)
	{
	case STOCH_SOURCE_UNIFORM:
	  for(int i=0; i<n_spinors; i++)
	    qpb_spinor_field_set_random(source[i]);
	  break;
	case STOCH_SOURCE_Z4:
	  for(int i=0; i<n_spinors; i++)
	    qpb_spinor_field_set_z4(source[i]);
	  break;
	case STOCH_SOURCE_Z4_T:
	  for(int i=0; i<n_spinors; i++)
	    qpb_spinor_field_set_z4t(source[i], source_coords[0][0]);
	  break;
	}
      break;
    }

  switch(source_smearing)
    {
    case SOURCE_SMEARED:
      /* for(int i=0; i<n_spinors; i++) */
      /* 	qpb_spinor_field_set_delta(source[i],  */
      /* 				   source_coords[i],  */
      /* 				   source_coords[i][4], */
      /* 				   source_coords[i][5]); */
      {
      qpb_gauge_field gauss_gauge = qpb_gauge_field_init();
      /* 3D smear the gauge field for gaussian source */
      if(n_conf_smearing_gauss != 0)
	{
	  print(" 3D-%s smear gauge field...\n", conf_smearing_name);
	  switch(conf_smearing_type) {
	  case CONF_SMEARING_APE:
	    qpb_apesmear_3d_niter(gauss_gauge, gauge, param_conf_smearing_gauss, n_conf_smearing_gauss);
	    break;
	  case CONF_SMEARING_STOUT:
	    qpb_stoutsmear_3d_niter(gauss_gauge, gauge, param_conf_smearing_gauss, n_conf_smearing_gauss);
	    break;
	  }
	  plaquette = qpb_plaquette(gauss_gauge);
	  qpb_double p3d = qpb_plaquette_3d(gauss_gauge);

	  print(" Plaquette (3D) = %10.8f (%10.8f)\n", plaquette, p3d);
	}
      else
	{
	  qpb_gauge_field_copy(gauss_gauge, gauge);
	}
      
      qpb_gauss_smear_init();
      qpb_spinor_field aux = qpb_spinor_field_init();
      for(int i=0; i<n_spinors; i++)
	{
	  qpb_spinor_xeqy(aux, source[i]);
	  qpb_gauss_smear_niter(source[i], aux, gauss_gauge, delta_gauss, n_gauss);
	}
      qpb_gauss_smear_finalize();
      qpb_gauge_field_finalize(gauss_gauge);

      qpb_spinor_field_finalize(aux);
      }
      break;

    case SOURCE_NOT_SMEARED:
      break;
    }

  /* for(int i=0; i<n_spinors; i++) */
  /*   qpb_write_n_spinor(source, n_spinors, "src"); */
  
  for(int i=0; i<n_spinors; i++)
    for(int j=0; j<numb_shifts; j++)
      qpb_spinor_field_set_zero(sol[j+i*numb_shifts]);

  qpb_diagonal_links diagonal_links;
  int iters = -2;
  void *solver_arg_links = NULL;

  switch(which_dslash_op) 
    {
    case QPB_DSLASH_BRILLOUIN:
      diagonal_links = qpb_diagonal_links_init();
      int project_diagonal_links = 0;
      qpb_diagonal_links_get(diagonal_links, smearedgauge, project_diagonal_links);
      solver_arg_links = &diagonal_links;
      break;
    case QPB_DSLASH_STANDARD:
      solver_arg_links = &smearedgauge;
      break;
    }


  qpb_double t = qpb_stop_watch(0);

  qpb_overlap_kl_pfrac_init(solver_arg_links, clover_term, kl_class, kl_iters,
                  rho, c_sw, mass, scaling_factor, prec_scaling_factor,
                  ms_epsilon, prec_ms_epsilon, ms_max_iters,
                  prec_epsilon, prec_max_iter,
                  Lanczos_epsilon, Lanczos_max_vectors);
  
  qpb_double t_overhead = qpb_stop_watch(t);
  print(" Total overhead time: %f sec\n", t_overhead);

  for(int i=0; i<n_spinors; i++)
  {
    print("\n");
    iters = qpb_bicgstab_overlap_kl_pfrac(sol[i], source[i], \
                                              outer_epsilon, outer_max_iters);
    print(" Done vector = %d / %d, iters = %d\n", i+1, n_spinors, iters);
  }
  t = qpb_stop_watch(t);

  print("\n");
  print(" CG done, %d vectors in t = %f sec\n", n_spinors, t);
  qpb_overlap_kl_pfrac_finalize();

  if(which_dslash_op == QPB_DSLASH_BRILLOUIN)
    qpb_diagonal_links_finalize(diagonal_links);
  
  for(int j=0; j<numb_shifts; j++)
    {
      qpb_spinor_field *aux = qpb_alloc(sizeof(qpb_spinor_field)*n_spinors);
      for(int i=0; i<n_spinors; i++)
	      aux[i] = sol[j+i*numb_shifts];

      qpb_write_n_spinor(aux, n_spinors, sol_file);

      free(aux);
    }

  /* clean up */
  for(int i=0; i<n_spinors; i++)
    {
      for(int j=0; j<numb_shifts; j++)
	      qpb_spinor_field_finalize(sol[j+i*numb_shifts]);

      qpb_spinor_field_finalize(source[i]);
    }
  free(sol);
  free(source);
  qpb_gauge_field_finalize(gauge);
  qpb_gauge_field_finalize(smearedgauge);
  qpb_clover_term_finalize(clover_term);
  qpb_rng_finalize();
  qpb_finalize();
  return 0;
}
