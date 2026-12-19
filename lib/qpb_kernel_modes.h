#ifndef _QPB_KERNEL_MODES_H
#define _QPB_KERNEL_MODES_H 1

#include <qpb_types.h>

/* The Hermitian kernel X = gamma5 (D - rho) of the overlap operator. */
typedef struct {
  void *gauge_ptr;         /* what g5_dslash_op acts on: qpb_gauge_field (Standard,
			      time BC already applied) or qpb_diagonal_links     */
  qpb_double m_bare;       /* -rho */
  qpb_double c_sw;
  qpb_clover_term clover;
  void (* g5_dslash_op)(qpb_spinor_field, qpb_spinor_field, void **);
} qpb_kernel;

void qpb_kernel_init(qpb_kernel *, void * /*gauge*/, qpb_clover_term,
     qpb_double /*rho*/, qpb_double /*c_sw*/);
void qpb_kernel_finalize(qpb_kernel *);

int qpb_kernel_modes_build(qpb_spinor_field * /*V*/, qpb_double * /*lambda*/,
     qpb_double * /*res*/, int /*n_modes*/, qpb_double /*epsilon*/,
     int /*max_vectors*/, qpb_kernel *, qpb_double * /*theta_next*/,
     qpb_double * /*theta_max*/);
qpb_double qpb_kernel_modes_check(qpb_spinor_field * /*V*/,
     qpb_double * /*lambda*/, qpb_double * /*res*/, int /*n_modes*/, qpb_kernel *);
void qpb_kernel_modes_print(qpb_double * /*lambda*/, qpb_double * /*res*/,
     int /*n_modes*/);

void qpb_kernel_modes_test_writable(char * /*fname*/);
void qpb_kernel_modes_write(qpb_spinor_field * /*V*/, int /*n_modes*/,
     char * /*fname*/);
void qpb_kernel_modes_read(qpb_spinor_field * /*V*/, int /*n_modes*/,
     char * /*fname*/);
void qpb_kernel_modes_load(qpb_spinor_field * /*V*/, qpb_double * /*lambda*/,
     int /*n_modes*/, char * /*fname*/, qpb_double /*tolerance*/, qpb_kernel *);

#endif /* _QPB_KERNEL_MODES_H */
