#ifndef _QPB_OVERLAP_ZOLOTAREV_H
#define _QPB_OVERLAP_ZOLOTAREV_H 1

#include <qpb_types.h>
#include <qpb_kl_defs.h>

/* Bounds of the sign-function deflation inputs ("Deflation k" and
   "Lanczos max vectors"); out-of-range values stop the program. */
#define QPB_ZOLOTAREV_DEFL_MAX_K           64  /* largest number of deflated modes */
#define QPB_ZOLOTAREV_DEFL_MAX_VECTORS   1024  /* Lanczos vectors kept in memory   */

void qpb_overlap_Zolotarev_init(void *, qpb_clover_term, int /*Zol_iters*/,
     qpb_double /*rho*/, qpb_double /*c_sw*/, qpb_double /*mass*/,
     qpb_double /*ms_epsilon*/, qpb_double /*prec_ms_epsilon*/, int /*ms_max_iter*/,
     qpb_double /*prec_epsilon*/, int /*prec_max_iter*/,
     int /*defl_k*/, qpb_double /*Lanczos_epsilon*/, int /*Lanczos_max_iters*/,
     int /*Lanczos_max_vectors*/,
     qpb_double /*delta_max*/, qpb_double /*delta_min*/);
int  qpb_bicgstab_overlap_Zolotarev(qpb_spinor_field, qpb_spinor_field, qpb_double, int);

void qpb_overlap_Zolotarev_finalize();

void qpb_gamma5_sign_function_of_X_Zolotarev(qpb_spinor_field, qpb_spinor_field);
void qpb_overlap_Zolotarev(qpb_spinor_field, qpb_spinor_field);
void qpb_gamma5_overlap_Zolotarev(qpb_spinor_field, qpb_spinor_field);
int qpb_congrad_overlap_Zolotarev(qpb_spinor_field, qpb_spinor_field, qpb_double, int);

#endif /* _QPB_OVERLAP_ZOLOTAREV_H */
