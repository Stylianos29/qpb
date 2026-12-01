#ifndef _QPB_OVERLAP_KL_PFRAC_H
#define _QPB_OVERLAP_KL_PFRAC_H 1

#include <qpb_types.h>
#include <qpb_kl_defs.h>

/* Hard maxima for the deflation inputs.  A request above any of them is a
   parameter error that stops the program; it is never silently lowered. */
#define QPB_KL_DEFL_MAX_VECTORS 1024  /* Lanczos vectors kept in memory     */
#define QPB_KL_DEFL_MAX_K         64  /* k_max of the spectral target       */
#define QPB_KL_DEFL_MAX_LAMBDA   0.5  /* lambda_target of the target (|X|)  */
#define QPB_KL_LM_MAX_K           64  /* modes of the L1 low-mode start     */

/* scaling_factor (mu > 0) rescales the outer sign function, sign(X/sqrt(mu)),
   unless the optimum scaling is set (then it is ignored); prec_scaling_factor
   (> 0) rescales only the preconditioner levels. */
void qpb_overlap_kl_pfrac_init(void *, qpb_clover_term, enum qpb_kl_classes,
     int /*kl_iters*/, qpb_double /*rho*/, qpb_double /*c_sw*/,
     qpb_double /*mass*/, qpb_double /*scaling_factor*/,
     qpb_double /*prec_scaling_factor*/,
     qpb_double /*ms_epsilon*/, qpb_double /*prec_ms_epsilon*/, int /*ms_max_iters*/,
     qpb_double /*prec_epsilon*/, int /*prec_max_iter*/,
     qpb_double /*Lanczos_epsilon*/, int /*Lanczos_max_vectors*/);
void qpb_overlap_kl_pfrac_finalize();

/* Optional: call before init to choose k from the spectrum instead of the
   compile-time QPB_DEFL_K (smallest k with sqrt(theta_{k+1}) >= lambda_target,
   capped at k_max; lambda_target in |X| units).  Needs
   0 <= lambda_target <= QPB_KL_DEFL_MAX_LAMBDA, 0 <= k_max <= QPB_KL_DEFL_MAX_K. */
void qpb_overlap_kl_pfrac_set_deflation_target(qpb_double /*lambda_target*/,
                                               int /*k_max*/);

/* Optional: call before init to switch deflation off entirely -- no Lanczos
   build, no extra memory, plain sign function -- whatever QPB_DEFL_K is.
   Cannot be combined with a deflation target.  Lasts for one init/finalize
   cycle. */
void qpb_overlap_kl_pfrac_disable_deflation(void);

/* Optional: call before init to deflate exactly k modes instead of the
   compile-time QPB_DEFL_K.  0 <= k <= QPB_KL_DEFL_MAX_K; k = 0 still runs the
   Lanczos.  Cannot be combined with a deflation target or the off switch.
   Lasts for one init/finalize cycle. */
void qpb_overlap_kl_pfrac_set_deflation_k(int /*k*/);

/* Optional: call before init to replace the outer scaling_factor by the
   minimax optimum for the undeflated spectrum: with z_min = sqrt(theta_{k+1}),
   z_max = sqrt(theta_max) from the deflation Lanczos (always run; not with the
   off switch), mu = sqrt(theta_{k+1} theta_max)/sigma_opt^2, sigma_opt the root of
   exp(2p arcoth(sigma sqrt(kappa))) - exp(2p artanh(sigma/sqrt(kappa))) = 2,
   p = 2 kl_iters + 1, kappa = z_max/z_min.  The preconditioner levels keep
   prec_scaling_factor.  Lasts for one init/finalize cycle. */
void qpb_overlap_kl_pfrac_set_optimum_scaling(void);

/* Optional: call before init to start every L1 (preconditioner) BiCGStab
   from the minimal-residual guess over the k lowest modes of D_p^dag D_p,
   D_p = the L1 overlap (order kl_iters-1, solve mass).  The modes come from
   one Lanczos at init (Ritz-residual target Lanczos_epsilon, at most
   Lanczos_max_vectors vectors).  Needs the preconditioner on,
   1 <= k <= QPB_KL_LM_MAX_K, Lanczos_epsilon > 0 and
   k+1 <= Lanczos_max_vectors <= QPB_KL_DEFL_MAX_VECTORS.  Not calling it
   leaves the solver exactly as before.  Lasts for one init/finalize cycle. */
void qpb_overlap_kl_pfrac_set_lowmode_start(int /*k*/,
                                            qpb_double /*Lanczos_epsilon*/,
                                            int /*Lanczos_max_vectors*/);

void qpb_gamma5_sign_function_of_X_pfrac(qpb_spinor_field, qpb_spinor_field);
void qpb_overlap_kl_pfrac(qpb_spinor_field, qpb_spinor_field);
void qpb_gamma5_overlap_kl_pfrac(qpb_spinor_field, qpb_spinor_field);
void qpb_conjugate_overlap_kl_pfrac(qpb_spinor_field, qpb_spinor_field);
int qpb_bicgstab_overlap_kl_pfrac(qpb_spinor_field, qpb_spinor_field, qpb_double, int);

#endif /* _QPB_OVERLAP_KL_PFRAC_H */
