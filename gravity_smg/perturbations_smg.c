/** @file perturbations_smg.c Documented perturbations_smg module
 *
 * Emilio Bellini, Ignacy Sawicki, Miguel Zumalacarregui, 2024
 *
 * Additional functions for the perturbation module.
 * It contains all the hi_class related functions (_smg)
 * that are used by perturbations.c. In this way the main hi_class
 * modifications are stored here and the standard Class modules
 * remain cleaner.
 *
 * The following nomenclature has been adopted:
 *
 * -# all the functions end with "_smg" to make them easily
 *    recognizable
 * -# all the functions starting with "perturbations_" are
 *    directly called by perturbations.c or the hiclassy wrapper
 * -# all the functions that do not start with "perturbations_"
 *    are only used internally in perturbations_smg.c
 */

#include "perturbations_smg.h"


/**
 * It returns the alphas and the coefficients of the Einstein equations
 * that will be used to evaluate the perturbations and their initial
 * conditions. This function uses use_pert_var_deltaphi_smg to decide which
 * coefficients to output.
 *
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param pvecback         Input: pointer to background workspace
 * @return the error status
 */
int get_gravity_coefficients_smg(
                                 struct background * pba,
                                 struct perturbations * ppt,
                                 double * pvecback,
                                 double * delM2, double * M2, double * kin, double * bra,
                                 double * ten, double * run, double * beh, double * res,
                                 double * cD, double * cK, double * cB, double * cH, double * c0,
                                 double * c1, double * c2, double * c3, double * c4,
                                 double * c5, double * c6, double * c7, double * c8,
                                 double * c9, double * c10, double * c11, double * c12,
                                 double * c13, double * c14, double * c15, double * c16,
                                 double * res_p, double * cD_p, double * cB_p, double * cH_p,
                                 double * c0_p, double * c9_p, double * c10_p, double * c12_p,
                                 double * c13_p
                                 ){

  double a = pvecback[pba->index_bg_a];
  double H = pvecback[pba->index_bg_H];
  double Hp = pvecback[pba->index_bg_H_prime];
  double rho_tot = pvecback[pba->index_bg_rho_tot_wo_smg];
  double rho_smg = pvecback[pba->index_bg_rho_smg];

  *delM2 = pvecback[pba->index_bg_delta_M2_smg];
  *M2 = pvecback[pba->index_bg_M2_smg];
  *kin = pvecback[pba->index_bg_kineticity_smg];
  *bra = pvecback[pba->index_bg_braiding_smg];
  *ten = pvecback[pba->index_bg_tensor_excess_smg];
  *run = pvecback[pba->index_bg_M2_running_smg];
  *beh = pvecback[pba->index_bg_beyond_horndeski_smg];

  if (ppt->use_pert_var_deltaphi_smg == _TRUE_) {
    *res = 1.;
    *cD  = pvecback[pba->index_bg_kinetic_D_over_phiphi_smg];
    *cK  = pvecback[pba->index_bg_kineticity_over_phiphi_smg];
    *cB  = pvecback[pba->index_bg_braiding_over_phi_smg];
    *cH  = pvecback[pba->index_bg_beyond_horndeski_over_phi_smg];
    *c0  = pvecback[pba->index_bg_C0_smg];
    *c1  = pvecback[pba->index_bg_C1_smg];
    *c2  = pvecback[pba->index_bg_C2_smg];
    *c3  = pvecback[pba->index_bg_C3_smg];
    *c4  = pvecback[pba->index_bg_C4_smg];
    *c5  = pvecback[pba->index_bg_C5_smg];
    *c6  = pvecback[pba->index_bg_C6_smg];
    *c7  = pvecback[pba->index_bg_C7_smg];
    *c8  = pvecback[pba->index_bg_C8_smg];
    *c9  = pvecback[pba->index_bg_C9_smg];
    *c10 = pvecback[pba->index_bg_C10_smg];
    *c11 = pvecback[pba->index_bg_C11_smg];
    *c12 = pvecback[pba->index_bg_C12_smg];
    *c13 = pvecback[pba->index_bg_C13_smg];
    *c14 = pvecback[pba->index_bg_C14_smg];
    *c15 = pvecback[pba->index_bg_C15_smg];
    *c16 = pvecback[pba->index_bg_C16_smg];
    *res_p = 0.;
    *cD_p  = pvecback[pba->index_bg_kinetic_D_over_phiphi_prime_smg];
    *cB_p  = pvecback[pba->index_bg_braiding_over_phi_prime_smg];
    *cH_p  = pvecback[pba->index_bg_beyond_horndeski_over_phi_prime_smg];
    *c0_p  = pvecback[pba->index_bg_C0_prime_smg];
    *c9_p  = pvecback[pba->index_bg_C9_prime_smg];
    *c10_p = pvecback[pba->index_bg_C10_prime_smg];
    *c12_p = pvecback[pba->index_bg_C12_prime_smg];
    *c13_p = pvecback[pba->index_bg_C13_prime_smg];
  }
  else if (ppt->use_pert_var_deltaphi_smg == _FALSE_) {
    *res = -a*H;
    *cD  = pvecback[pba->index_bg_kinetic_D_smg];
    *cK  = pvecback[pba->index_bg_kineticity_smg];
    *cB  = pvecback[pba->index_bg_braiding_smg];
    *cH  = pvecback[pba->index_bg_beyond_horndeski_smg];
    *c0  = pvecback[pba->index_bg_A0_smg];
    *c1  = pvecback[pba->index_bg_A1_smg];
    *c2  = pvecback[pba->index_bg_A2_smg];
    *c3  = pvecback[pba->index_bg_A3_smg];
    *c4  = pvecback[pba->index_bg_A4_smg];
    *c5  = pvecback[pba->index_bg_A5_smg];
    *c6  = pvecback[pba->index_bg_A6_smg];
    *c7  = pvecback[pba->index_bg_A7_smg];
    *c8  = pvecback[pba->index_bg_A8_smg];
    *c9  = pvecback[pba->index_bg_A9_smg];
    *c10 = pvecback[pba->index_bg_A10_smg];
    *c11 = pvecback[pba->index_bg_A11_smg];
    *c12 = pvecback[pba->index_bg_A12_smg];
    *c13 = pvecback[pba->index_bg_A13_smg];
    *c14 = pvecback[pba->index_bg_A14_smg];
    *c15 = pvecback[pba->index_bg_A15_smg];
    *c16 = pvecback[pba->index_bg_A16_smg];
    *res_p = -a*(Hp + a*H*H);
    *cD_p  = pvecback[pba->index_bg_kinetic_D_prime_smg];
    *cB_p  = pvecback[pba->index_bg_braiding_prime_smg];
    *cH_p  = pvecback[pba->index_bg_beyond_horndeski_prime_smg];
    *c0_p  = pvecback[pba->index_bg_A0_prime_smg];
    *c9_p  = pvecback[pba->index_bg_A9_prime_smg];
    *c10_p = pvecback[pba->index_bg_A10_prime_smg];
    *c12_p = pvecback[pba->index_bg_A12_prime_smg];
    *c13_p = pvecback[pba->index_bg_A13_prime_smg];
  }
  else {
    printf("It was not possible to determine if oscillations of the background scalar field should be allowed or not.\n");
    return _FAILURE_;
  }

  return _SUCCESS_;
}


/**
 * Perform preliminary tests on gravity (smg) before solving for
 * the perturbations.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @return the error status
 */
int perturbations_tests_smg(
                            struct precision * ppr,
                            struct background * pba,
                            struct perturbations * ppt
                            ) {

  /* Define local variables */
  double k_min = ppt->k[ppt->index_md_scalars][0];
  double k_max = ppt->k[ppt->index_md_scalars][ppt->k_size[ppt->index_md_scalars]-1];
  double a_ini = ppr->a_ini_test_qs_smg;
  int first_index_back;
  double tau;
  short approx_k_min, approx_k_max;
  double mass2_qs, mass2_qs_p, rad2_qs, friction_qs, slope_qs;


  class_test(ppt->gauge == newtonian,
             ppt->error_message,
             "Asked for scalar modified gravity AND Newtonian gauge. Not yet implemented");

  /* The 00 reconstruction divides by 2-alpha_B. Choose the evolution
     equation before allocating any mode vectors. Scan the full background
     since the stability extrema only cover the stability-test interval. */
  if (ppt->has_scalars && !ppt->get_h_from_trace) {
    const double initial_bra = pba->background_table[pba->index_bg_braiding_smg];
    for (int i = 0; i < pba->bt_size; ++i) {
      const double bra = pba->background_table[i*pba->bg_size + pba->index_bg_braiding_smg];
      if (bra == 2. || (bra < 2.) != (initial_bra < 2.)) {
        ppt->get_h_from_trace = _TRUE_;
        fprintf(stderr, "WARNING: alpha_B reaches or crosses 2. Automatically enabling "
                "get_h_from_trace = yes to avoid singular reconstruction of h' from Einstein 00.\n");
        break;
      }
    }
  }

  class_test(ppr->a_ini_test_qs_smg < ppr->a_ini_over_a_today_default,
             ppt->error_message,
             "The initial time for testing the QS approximation (qs_smg) must be larger than the background initial time (a_ini_test_qs_smg>=a_ini_over_a_today_default).");

  if ( ppt->pert_initial_conditions_smg == gravitating_attr ) {
    class_test((ppt->has_cdi == _TRUE_) || (ppt->has_bi == _TRUE_) || (ppt->has_nid == _TRUE_) || (ppt->has_niv == _TRUE_),
               ppt->error_message,
               "Isocurvature initial conditions for early modified gravity (Gravitating Attractor) not implemented.");
  }


  if (ppt->method_qs_smg == automatic) {
    /* Check the full history since alpha_H can vanish at either endpoint. */
    if (ppt->has_scalars) {
      for (int i = 0; i < pba->bt_size; ++i) {
        if (pba->background_table[i*pba->bg_size + pba->index_bg_beyond_horndeski_smg] != 0.) {
          fprintf(stderr, "WARNING: Automatic QS for beyond-Horndeski models (nonzero alpha_H) "
                  "may require stricter thresholds than the defaults, especially for the Weyl potential. "
                  "Check accuracy against method_qs_smg = fully_dynamic.\n");
          break;
        }
      }
    }

    /*
    * At least at some initial time (ppr->a_ini_test_qs_smg) all k modes
    * should have the same qs_smg approximation status. This time is by
    * default much earlier than the usual times at which perturbations
    * start being integrated. This check is done to be sure there is a
    * moment in the evolution of the universe when nothing interesting
    * is happening. When, for each k mode, Class decides at which time
    * has to start the integration of the perturbations, it checks that
    * the qs_smg status is the same as the one found here. In case it is
    * not, it anticipate the initial time.
    */

    //Get background quantities at a_ini
    class_call(background_tau_of_z(pba,
                                   1./a_ini-1.,
                                   &tau),
               pba->error_message,
               ppt->error_message);

    //Approximation for k_min
    class_call(perturbations_qs_functions_at_tau_and_k_qs_smg(ppr, pba, ppt, k_min, tau,
               &mass2_qs, &mass2_qs_p, &rad2_qs, &friction_qs, &slope_qs, &approx_k_min),
               ppt->error_message, ppt->error_message);

    //Approximation for k_max
    class_call(perturbations_qs_functions_at_tau_and_k_qs_smg(ppr, pba, ppt, k_max, tau,
               &mass2_qs, &mass2_qs_p, &rad2_qs, &friction_qs, &slope_qs, &approx_k_max),
               ppt->error_message, ppt->error_message);

    class_test(approx_k_min != approx_k_max,
               ppt->error_message,
               "\n All the k modes should start evolving with the same type of initial conditions (either fully_dynamic or quasi_static).\n This is not the case at a = %e. Try to decrease a_ini_over_a_today_default.\n", ppr->a_ini_over_a_today_default);

    ppt->initial_approx_qs_smg = approx_k_min;

  }

  if (!((ppt->method_qs_smg == automatic) && (ppt->initial_approx_qs_smg==_TRUE_))) {
    /*
    * If scalar is dynamical or always quasi-static, test for stability
    * at the initial time. We do not need to have this test when we are
    * QS because of a trigger (through "automatic" method_qs). In such
    * a case we know that the mass is positive.
    */
    if( ppt->pert_initial_conditions_smg == gravitating_attr) {
      /*
      * If we are in gravitating_attr ICs, make sure the standard solution
      * is dominant at some early redshift. If it is not, curvature is not
      * conserved and we have lost the connection between the amplitude
      * from inflation and the initial amplitude supplied to hi_class.
      */
      class_call(test_ini_grav_ic_smg(ppr,
                                      pba,
                                      ppt),
                 ppt->error_message,
                 ppt->error_message);
    }
    else if( ppt->pert_initial_conditions_smg == ext_field_attr) {
      /*
      * If we have the ext_field_attr, test for tachyon instability
      * in radiation domination before pertubations initialisation.
      * If have it, fail, because we can't set the ICs properly.
      */
      class_call(test_ini_extfld_ic_smg(ppr,
                                        pba,
                                        ppt),
                 ppt->error_message,
                 ppt->error_message);
    }
  }

  return _SUCCESS_;
}


/**
 * Define _smg tp indices.
 *
 * @param ppt              Input/Output: pointer to perturbation structure
 * @param index_type       Input/Output: counter of how many tp variables are defined
 * @return the error status
 */
int perturbations_define_indices_tp_smg(
                                        struct perturbations * ppt,
				                                int * index_type
			                                  ) {

  class_define_index(ppt->index_tp_x_smg, ppt->has_source_x_smg, *index_type,1);
  class_define_index(ppt->index_tp_x_prime_smg, ppt->has_source_x_prime_smg, *index_type,1);

  return _SUCCESS_;
}


/**
 * Define _smg mt indices.
 *
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param index_mt         Input/Output: counter of how many mt variables are defined
 * @return the error status
 */
int perturbations_define_indices_mt_smg(
                                        struct perturbations_workspace * ppw,
  			                                int * index_mt
			                                  ) {

  class_define_index(ppw->index_mt_x_smg,_TRUE_,*index_mt,1);   /* x_smg (can be dynamical or not) */
  class_define_index(ppw->index_mt_x_prime_smg,_TRUE_,*index_mt,1);   /* x_smg' (can be dynamical or not) */
  class_define_index(ppw->index_mt_x_prime_prime_smg,_TRUE_,*index_mt,1);   /* x_smg'' (passed to integrator) */
  class_define_index(ppw->index_mt_rsa_p_smg,_TRUE_,*index_mt,1);   /**< correction to the evolution of ur and g species in radiation streaming approximation due to non-negligible pressure at late-times*/

  return _SUCCESS_;
}


/**
 * Define _smg ap indices.
 *
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param index_ap         Input/Output: counter of how many ap variables are defined
 * @return the error status
 */
int perturbations_define_indices_ap_smg(
                                        struct perturbations_workspace * ppw,
  			                                int * index_ap
			                                  ) {

  class_define_index(ppw->index_ap_qs_smg,_TRUE_,*index_ap,1); /* for QS approximation scheme */

  return _SUCCESS_;
}


/**
 * Define _smg pt indices.
 *
 * @param ppw              Input: pointer to perturbation workspace structure
 * @param ppv              Input/Output: pointer to perturbation vector structure
 * @param index_pt         Input/Output: counter of how many pt variables are defined
 * @return the error status
 */
int perturbations_define_indices_pt_smg(
                                        struct perturbations_workspace * ppw,
                                        struct perturbations_vector * ppv,
				                                int * index_pt
                                        ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  /* scalar field: integration indices are assigned only if fd (0) */
  if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0) {
    class_define_index(ppv->index_pt_x_smg,_TRUE_,*index_pt,1); /* dynamical scalar field perturbation */
    class_define_index(ppv->index_pt_x_prime_smg,_TRUE_,*index_pt,1); /* dynamical scalar field velocity */
  }

  return _SUCCESS_;
}


/**
 * Fill array of strings with the name of the 'k_output_values' functions
 * (transfer functions as a function of  time,for fixed values of k).
 * This is the smg part of perturbations_store_columntitles, and it
 * is appended to the same string.
 *
 * @param ppt  Input/Output: pointer to the perturbation structure
 * @return the error status
 */
int perturbations_prepare_k_output_smg(
				                               struct perturbations * ppt
                                       ) {

  if (ppt->use_pert_var_deltaphi_smg==_TRUE_) {
    class_store_columntitle(ppt->scalar_titles, "delta_phi_smg (sync)", _TRUE_);
    class_store_columntitle(ppt->scalar_titles, "delta_phi_prime_smg (sync)", _TRUE_);
    class_store_columntitle(ppt->scalar_titles, "delta_phi_prime_prime_smg (sync)", _TRUE_);
  }
  else {
    class_store_columntitle(ppt->scalar_titles, "V_x_smg (sync)", _TRUE_);
    class_store_columntitle(ppt->scalar_titles, "V_x_prime_smg (sync)", _TRUE_);
    class_store_columntitle(ppt->scalar_titles, "V_x_prime_prime_smg (sync)", _TRUE_);
  }

  /* Quasi-static functions smg*/
  class_store_columntitle(ppt->scalar_titles, "mass2_qs", _TRUE_);
  class_store_columntitle(ppt->scalar_titles, "mass2_qs_p", _TRUE_);
  class_store_columntitle(ppt->scalar_titles, "rad2_qs", _TRUE_);
  class_store_columntitle(ppt->scalar_titles, "friction_qs", _TRUE_);
  class_store_columntitle(ppt->scalar_titles, "slope_qs", _TRUE_);

  return _SUCCESS_;
}


/**
 * When testing the code or a cosmological model, it can be useful to
 * output perturbations at each step of integration (and not just the
 * delta's at each source sampling point, which is achieved simply by
 * asking for matter transfer functions). Then this function can be
 * passed to the generic_evolver routine.
 * This is the smg part of perturbations_print_variables, and it
 * is appended to the same string.
 *
 * By default, instead of passing this function to generic_evolver,
 * one passes a null pointer. Then this function is just not used.
 *
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param tau              Input: conformal time
 * @param dataptr          Input/Output: table of data
 * @param ptr_storeidx     Input/Output: index of perturbations
 * @param error_message    Output: error message
 *
 */
int perturbations_print_variables_smg(
                                      struct precision * ppr,
                                      struct background * pba,
                                      struct perturbations * ppt,
                                      struct perturbations_workspace * ppw,
                                      double k,
                                      double tau,
                                      double * dataptr,
                                      int * ptr_storeidx
                                      ) {

  int storeidx = *ptr_storeidx;

  double mass2_qs=0., mass2_qs_p=0., rad2_qs=0., friction_qs=0., slope_qs=0.;
  short approx;

  double x_smg = ppw->pvecmetric[ppw->index_mt_x_smg];
  double x_prime_smg = ppw->pvecmetric[ppw->index_mt_x_prime_smg];
  double x_prime_prime_smg = ppw->pvecmetric[ppw->index_mt_x_prime_prime_smg];

  class_call(perturbations_qs_functions_at_tau_and_k_qs_smg(ppr, pba, ppt, k, tau,
             &mass2_qs, &mass2_qs_p, &rad2_qs, &friction_qs, &slope_qs, &approx),
             ppt->error_message, ppt->error_message);

  /* Scalar field smg*/
  class_store_double(dataptr, x_smg, _TRUE_, storeidx);
  class_store_double(dataptr, x_prime_smg, _TRUE_, storeidx);
  class_store_double(dataptr, x_prime_prime_smg, _TRUE_, storeidx);
  /* Quasi-static functions smg*/
  class_store_double(dataptr, mass2_qs, _TRUE_, storeidx);
  class_store_double(dataptr, mass2_qs_p, _TRUE_, storeidx);
  class_store_double(dataptr, rad2_qs, _TRUE_, storeidx);
  class_store_double(dataptr, friction_qs, _TRUE_, storeidx);
  class_store_double(dataptr, slope_qs, _TRUE_, storeidx);

  *ptr_storeidx = storeidx;

  return _SUCCESS_;
}


/**
 * Initial conditions for h_prime with the 00 Einstein equation
 * when get_h_from_trace == _TRUE_.
 *
 * @param pba              Input: pointer to background structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param eta              Input: metric perturbation eta
 * @param delta_rho_tot    Input: total density perturbation
 * @return the error status
 */
int perturbations_get_h_prime_ic_from_00_smg(
                                             struct background * pba,
                                             struct perturbations * ppt,
                                             struct perturbations_workspace * ppw,
                                             double k,
                                             double eta,
                                             double delta_rho_tot
                                             ) {

  double a = ppw->pvecback[pba->index_bg_a];
  double H = ppw->pvecback[pba->index_bg_H];
  double M2 = ppw->pvecback[pba->index_bg_M2_smg];
  double DelM2 = ppw->pvecback[pba->index_bg_delta_M2_smg];//M2-1
  double rho_tot = ppw->pvecback[pba->index_bg_rho_tot_wo_smg];
  double p_tot = ppw->pvecback[pba->index_bg_p_tot_wo_smg];
  double rho_smg = ppw->pvecback[pba->index_bg_rho_smg];
  double p_smg = ppw->pvecback[pba->index_bg_p_smg];
  double kin = ppw->pvecback[pba->index_bg_kineticity_smg];
  double bra = ppw->pvecback[pba->index_bg_braiding_smg];
  class_test(bra == 2., pba->error_message,
             "Cannot initialize h' from Einstein 00 at alpha_B = 2 for k=%g, a=%g.", k, a);
  const int qs_flags[] = _VALUES_QS_SMG_FLAGS_;
  if (qs_flags[ppw->approx[ppw->index_ap_qs_smg]]) {
    /* There are no integrated field slots in QS. Initialise the metric
     * from the radiation solution, as in the superhorizon QS test. */
    ppw->pv->y[ppw->pv->index_pt_h_prime_from_trace] =
      (2.*k*k*eta + 3.*a*a*delta_rho_tot/M2)/(a*H);
    return _SUCCESS_;
  }
  if (ppt->use_pert_var_deltaphi_smg) {
    const double *bg = ppw->pvecback;
    const double Hc = a*H;
    ppw->pv->y[ppw->pv->index_pt_h_prime_from_trace] = 4./(2.-bra)*(
      1.5*delta_rho_tot*a/H/M2 + (1.+bg[pba->index_bg_beyond_horndeski_smg])*k*k*eta/Hc
      - bg[pba->index_bg_C14_smg]*ppw->pv->y[ppw->pv->index_pt_x_prime_smg]
      - (bg[pba->index_bg_C15_smg]*k*k/Hc + bg[pba->index_bg_C16_smg]*Hc)
        *ppw->pv->y[ppw->pv->index_pt_x_smg]);
    return _SUCCESS_;
  }
  ppw->pv->y[ppw->pv->index_pt_h_prime_from_trace] = (-4. * pow(H, -1) * pow(k, 2) * eta / a - 6. * pow(H, -1) * pow(M2, -1) * delta_rho_tot * a + 2. * H * (3. * bra + kin) * ppw->pv->y[ppw->pv->index_pt_x_prime_smg] * a + (2. * bra * pow(k, 2) + (-18. + 15. * bra + 2. * kin) * rho_smg * pow(a, 2) + (-18. * DelM2 + 15. * bra * M2 + 2. * kin * M2) * rho_tot * pow(M2, -1) * pow(a, 2) + (-2. * DelM2 + bra * M2) * 9. * pow(M2, -1) * p_tot * pow(a, 2) + 9. * (-2. + bra) * p_smg * pow(a, 2)) * ppw->pv->y[ppw->pv->index_pt_x_smg]) * pow(-2. + bra, -1);

  return _SUCCESS_;
}


/**
 * Scalar Einstein equations.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param pth              Input: pointer to thermodynamics structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param tau              Input: conformal time
 * @param y                Input: vector of perturbations (those integrated over time) (already allocated)
 * @return the error status
 */
int perturbations_einstein_scalar_smg(
                                      struct precision * ppr,
                                      struct background * pba,
                                      struct thermodynamics * pth,
                                      struct perturbations * ppt,
                                      struct perturbations_workspace * ppw,
                                      double k,
                                      double tau,
                                      double * y
                                      ) {

  double shear_g = 0.;
  double shear_idr = 0.;
  double k2 = k*k;
  double a = ppw->pvecback[pba->index_bg_a];
  double a_prime_over_a = ppw->pvecback[pba->index_bg_H]*a;

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  double H, delM2, M2, kin, bra, ten, run, beh;
  double res, cD, cK, cB, cH;
  double c0, c1, c2, c3, c4, c5, c6, c7, c8;
  double c9, c10, c11, c12, c13, c14, c15, c16;
  double c0_p, c9_p, c10_p, c12_p, c13_p;
  double res_p, cD_p, cB_p, cH_p;

  H = ppw->pvecback[pba->index_bg_H];

  /* Define background coefficients. This function uses
  use_pert_var_deltaphi_smg to decide which coefficients to output.
  */
  class_call(
    get_gravity_coefficients_smg(
      pba, ppt, ppw->pvecback,
      & delM2, & M2, & kin, & bra, & ten, & run, & beh, & res,
      & cD, & cK, & cB, & cH, & c0, & c1, & c2, & c3,
      & c4, & c5, & c6, & c7, & c8, & c9, & c10, & c11,
      & c12, & c13, & c14, & c15, & c16,  & res_p, & cD_p, & cB_p,
      & cH_p, & c0_p, & c9_p, & c10_p, & c12_p, & c13_p
    ),
    ppt->error_message,
    ppt->error_message);


  /* Get eta from the integrator */
  ppw->pvecmetric[ppw->index_mt_eta] = y[ppw->pv->index_pt_eta];

  /* Get h' from the integrator. This is the right place because in QS
  the scalar field depends on h' (only if h' comes from the integrator,
  otherwise it has been diagonalised) */
  if (ppt->get_h_from_trace == _TRUE_) {
    ppw->pvecmetric[ppw->index_mt_h_prime] = y[ppw->pv->index_pt_h_prime_from_trace];
  }

  /* Get scalar field perturbations */
  if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == _TRUE_) {
    /* Get scalar field perturbations from QS expressions. This function
    hides a bit of complexity. If (ppt->get_h_from_trace == _TRUE_),
    both x and x' depend on h' (simpler non-divergent expressions), otherwise
    they have been diagonalised (longer divergent expressions). */
    class_call(
      get_x_x_prime_qs_smg(
        ppr, pba, ppt, ppw, y, k,
        & ppw->pvecmetric[ppw->index_mt_x_smg],
        & ppw->pvecmetric[ppw->index_mt_x_prime_smg]
      ),
      ppt->error_message,
      ppt->error_message);
  }
  else if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == _FALSE_) {
    /* Get scalar field perturbations from the integrator */
    ppw->pvecmetric[ppw->index_mt_x_smg] = y[ppw->pv->index_pt_x_smg];
    ppw->pvecmetric[ppw->index_mt_x_prime_smg] = y[ppw->pv->index_pt_x_prime_smg];
  }
  else {
    printf("Scalar field equation: qs_smg approximation mode %i not recognized. should be quasi_static or fully_dynamic.\n",ppw->approx[ppw->index_ap_qs_smg]);
    return _FAILURE_;
  }

  if (ppt->get_h_from_trace == _FALSE_) {
    /* It is still possible to get h_prime through th 00 Einstein equation,
    but this generates a warning as it will be removed in future versions
    of hi_class. This is the right place, since h' depends on x and x'. */
    ppw->pvecmetric[ppw->index_mt_h_prime] =
    + 4.*(
      + 3./2.*ppw->delta_rho*a/H/M2
      + (1. + beh)*k2*ppw->pvecmetric[ppw->index_mt_eta]/a/H
      - c14*res*ppw->pvecmetric[ppw->index_mt_x_prime_smg]
      - res/a/H*(c15*k2 + c16*pow(a*H,2))*ppw->pvecmetric[ppw->index_mt_x_smg]
    )/(2. - bra);
  }

  /* Include streaming dark radiation in the momentum before solving
   * the coupled photon pressure and momentum constraints. */
  if ((pba->has_idr==_TRUE_)&&(ppw->approx[ppw->index_ap_rsa_idr] == (int)rsa_idr_on)) {

    class_call(perturbations_rsa_idr_delta_and_theta(ppr,pba,pth,ppt,k,y,a_prime_over_a,ppw->pvecthermo,ppw,ppt->error_message),
               ppt->error_message,
               ppt->error_message);

    ppw->rho_plus_p_theta += 4./3.*ppw->pvecback[pba->index_bg_rho_idr]*ppw->rsa_theta_idr;
  }

  if (ppw->approx[ppw->index_ap_rsa] == (int)rsa_on) {

    /* correction to the evolution of ur and g species in radiation streaming approximation due to non-negligible pressure at late-times */
    ppw->pvecmetric[ppw->index_mt_rsa_p_smg] =
    (
      + (cK/M2 - cD)*ppw->delta_p
      + 1./9.*(
        - H*(c2 + 2.*cD)*ppw->pvecmetric[ppw->index_mt_h_prime]/a
        + res*pow(H,2)*(c7*k2*pow(a*H,-2) + c6)*ppw->pvecmetric[ppw->index_mt_x_smg]
        + res*H*(2.*c5*k2*pow(a*H,-2) + c4)*ppw->pvecmetric[ppw->index_mt_x_prime_smg]/a
      )
      + 2./9.*k2*(cD - c1)*ppw->pvecmetric[ppw->index_mt_eta]*pow(a,-2)
    )/cD;

    /* The remaining pressure correction is F eta', since
     * 2 k^2 alpha - h' = 6 eta'. The RSA photon velocity itself depends
     * on this pressure through reionisation. Evaluate eta' at zero
     * correction, then solve P = P_base + F (eta'_0 - feedback P).
     * Never use alpha left over from a previous RHS evaluation. */
    if (c3 != 0. && ppr->radiation_streaming_approximation != rsa_null) {
      const double base = ppw->pvecmetric[ppw->index_mt_rsa_p_smg];
      const double momentum = ppw->rho_plus_p_theta;
      const double density = ppw->delta_rho;
      const double pressure = ppw->delta_p;
      const double F = 2./3.*c3*k2/(a*a*a*H*cD);
      double feedback = 0.;

      ppw->pvecmetric[ppw->index_mt_rsa_p_smg] = 0.;
      class_call(perturbations_rsa_delta_and_theta(ppr,pba,pth,ppt,k,y,a_prime_over_a,ppw->pvecthermo,ppw,ppt->error_message),
                 ppt->error_message, ppt->error_message);
      const double eta_prime_0 =
        1.5*ppw->rho_plus_p_theta/k2/M2*a*a
        - res*c0*a*H*ppw->pvecmetric[ppw->index_mt_x_smg]
        - 0.5*res*cB*ppw->pvecmetric[ppw->index_mt_x_prime_smg];

      /* Restore the totals before adding the final RSA contributions. */
      ppw->rho_plus_p_theta = momentum;
      ppw->delta_rho = density;
      ppw->delta_p = pressure;
      if (ppr->radiation_streaming_approximation == rsa_MD_with_reio) {
        feedback = 27.*pow(a,4)*ppw->pvecback[pba->index_bg_rho_g]
                   *ppw->pvecthermo[pth->index_th_dkappa]/(k2*k2*M2);
      }
      const double den = 1. + F*feedback;
      class_test(den == 0. || !isfinite(den), ppt->error_message,
                 "Singular RSA pressure correction at k=%g, a=%g.", k, a);
      ppw->pvecmetric[ppw->index_mt_rsa_p_smg] = (base + F*eta_prime_0)/den;
    }

    class_call(perturbations_rsa_delta_and_theta(ppr,pba,pth,ppt,k,y,a_prime_over_a,ppw->pvecthermo,ppw,ppt->error_message),
      ppt->error_message,
      ppt->error_message);
  }

  /* second equation involving total velocity */
  ppw->pvecmetric[ppw->index_mt_eta_prime] =
    + 3./2.*ppw->rho_plus_p_theta/k2/M2*pow(a,2)
    - res*c0*a*H*ppw->pvecmetric[ppw->index_mt_x_smg]
    - 1./2.*res*cB*ppw->pvecmetric[ppw->index_mt_x_prime_smg];


  /* Here we are storing deviations from the first (00) einstein equation.
  This is to check that h' and the other variables are being properly
  integrated and as a friction term for the third einstein equation (h'') */
  ppw->pvecmetric[ppw->index_mt_einstein00] =
    + 2.*(1. + beh)*k2*pow(a,-2)*ppw->pvecmetric[ppw->index_mt_eta]
    + 3.*ppw->delta_rho/M2
    - H/a*(2. - bra)/2.*ppw->pvecmetric[ppw->index_mt_h_prime]
    - 2.*res*pow(H,2)*(c16 + c15*k2*pow(a*H,-2))*ppw->pvecmetric[ppw->index_mt_x_smg]
    - 2.*res*c14*H*ppw->pvecmetric[ppw->index_mt_x_prime_smg]/a;


  /* alpha = (h'+6eta')/2k^2 */
  ppw->pvecmetric[ppw->index_mt_alpha] =
  (
    + ppw->pvecmetric[ppw->index_mt_h_prime]
    + 6.*ppw->pvecmetric[ppw->index_mt_eta_prime]
  )/2./k2;

  /* third equation involving total pressure */
  ppw->pvecmetric[ppw->index_mt_h_prime_prime] =
  (
    - 9.*cK*ppw->delta_p*pow(a,2)/M2
    + 2.*c1*k2*ppw->pvecmetric[ppw->index_mt_eta]
    + a*H*c2*ppw->pvecmetric[ppw->index_mt_h_prime]
    - 6.*c3*k2*ppw->pvecmetric[ppw->index_mt_eta_prime]/a/H
    - res*a*H*(
      + c4 + 2.*c5*k2*pow(a*H,-2)
    )*ppw->pvecmetric[ppw->index_mt_x_prime_smg]
    - res*(
      + c7*k2 + c6*pow(a*H,2)
    )*ppw->pvecmetric[ppw->index_mt_x_smg]
  )/cD;

  /* This corrects the third equation using the Einstein 00. It has to be
  read as a friction term that vanishes whenever the Hamiltonian constraint
  is satisfied. */
  if (ppt->get_h_from_trace == _TRUE_) {
    ppw->pvecmetric[ppw->index_mt_h_prime_prime] +=
      a*a*ppr->einstein00_friction*ppw->pvecmetric[ppw->index_mt_einstein00];
  }



  /* eventually, infer first-order tight-coupling approximation for photon
         shear, then correct the total shear */
  if (ppw->approx[ppw->index_ap_tca] == (int)tca_on) {

    if (pth->has_idm_g == _TRUE_) {
      shear_g = 16./45./(ppw->pvecthermo[pth->index_th_dkappa] + ppw->pvecthermo[pth->index_th_dmu_idm_g])*(y[ppw->pv->index_pt_theta_g]+k2*ppw->pvecmetric[ppw->index_mt_alpha]);
    }
    else {
      shear_g = 16./45./ppw->pvecthermo[pth->index_th_dkappa]*(y[ppw->pv->index_pt_theta_g]+k2*ppw->pvecmetric[ppw->index_mt_alpha]);
    }

    ppw->rho_plus_p_shear += 4./3.*ppw->pvecback[pba->index_bg_rho_g]*shear_g;

  }

  if (pth->has_idm_dr == _TRUE_) {
    if (ppw->approx[ppw->index_ap_tca_idm_dr] == (int)tca_idm_dr_on){

      shear_idr = 0.5*8./15./ppw->pvecthermo[pth->index_th_dmu_idm_dr]/ppt->alpha_idm_dr[0]*(y[ppw->pv->index_pt_theta_idr]+k2*ppw->pvecmetric[ppw->index_mt_alpha]);

      ppw->rho_plus_p_shear += 4./3.*ppw->pvecback[pba->index_bg_rho_idr]*shear_idr;
    }
  }


  /* fourth equation involving total shear */
  ppw->pvecmetric[ppw->index_mt_alpha_prime] =
    - 9./2.*ppw->rho_plus_p_shear/k2/M2*pow(a,2)
    + (1. + ten)*ppw->pvecmetric[ppw->index_mt_eta]
    - a*H*(2. + run)*ppw->pvecmetric[ppw->index_mt_alpha]
    - res*c8*ppw->pvecmetric[ppw->index_mt_x_smg]
    + res*cH*ppw->pvecmetric[ppw->index_mt_x_prime_smg]/a/H;


  /* scalar field equation. This is the right place to evaluate it, since when rsa is on the radiation density gets updated */
  if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == _FALSE_) {
    ppw->pvecmetric[ppw->index_mt_x_prime_prime_smg] =
    (
      + 9./2.*cB*ppw->delta_p*pow(a,2)/M2/res
      - c10*k2*ppw->pvecmetric[ppw->index_mt_eta]/res
      /* Combine h' - 2 k^2 alpha = -6 eta' and use the momentum
       * constraint. The k^2 x' terms cancel because c3 = cB cH.
       * This avoids subtracting large terms near a zero of x'. */
      + 2.*cH*c0*k2*ppw->pvecmetric[ppw->index_mt_x_smg]
      - 3.*cH*a*ppw->rho_plus_p_theta/(H*M2*res)
      - a*H/res*c9*ppw->pvecmetric[ppw->index_mt_h_prime]
      + (c13*k2 + c12*pow(a*H,2))*ppw->pvecmetric[ppw->index_mt_x_smg]
      + H*a*c11*ppw->pvecmetric[ppw->index_mt_x_prime_smg]
    )/cD;

    class_test(isnan(ppw->pvecmetric[ppw->index_mt_x_prime_prime_smg]),
        ppt->error_message, " Isnan x'' at a =%e !",a);
  }//end of fully_dynamic equation

  return _SUCCESS_;
}


/**
 * Tensor Einstein equations.
 *
 * @param pba              Input: pointer to background structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param tau              Input: conformal time
 * @param y                Input: vector of perturbations (those integrated over time) (already allocated)
 * @return the error status
 */
int perturbations_einstein_tensor_smg(
                                      struct background * pba,
                                      struct perturbations_workspace * ppw,
                                      double k,
                                      double tau,
                                      double * y
                                      ) {

  /* modified version if gravity is non-standard. Note that no curvature is allowed in this case */

  double k2 = k*k;
  double a_prime_over_a = ppw->pvecback[pba->index_bg_H]*ppw->pvecback[pba->index_bg_a];
  double M2 = ppw->pvecback[pba->index_bg_M2_smg];
  double run = ppw->pvecback[pba->index_bg_M2_running_smg];
  double c_t2 = (1. + ppw->pvecback[pba->index_bg_tensor_excess_smg]);

  ppw->pvecmetric[ppw->index_mt_gw_prime_prime] = -(2. + run)*a_prime_over_a*y[ppw->pv->index_pt_gwdot]-k2*c_t2*y[ppw->pv->index_pt_gw]+ppw->gw_source/M2;

  return _SUCCESS_;
}


/**
 * Compute derivative of all perturbations to be integrated for smg.
 *
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input: pointer to perturbation workspace structure
 * @param pv               Input: pointer to perturbation vector structure
 * @param dy               Output: vector of its derivatives (already allocated)
 * @param pvecmetric       Input: metric quantities
 * @return the error status
 */
int perturbations_derivs_smg(
                             struct perturbations * ppt,
                             struct perturbations_workspace * ppw,
                             struct perturbations_vector * pv,
                             double * dy,
                             double * pvecmetric
                             ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  class_test(ppt->gauge == newtonian,
      ppt->error_message,
      "asked for scalar field AND Newtonian gauge. Not yet implemented");

  //make sure that second order equations are being used
  if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0) {

    /** ---> scalar field velocity */
    dy[pv->index_pt_x_smg] =  pvecmetric[ppw->index_mt_x_prime_smg];

    /** ---> Scalar field acceleration (passes the value obtained in perturbations_einstein) */
    dy[pv->index_pt_x_prime_smg] =  pvecmetric[ppw->index_mt_x_prime_prime_smg];

  }

  return _SUCCESS_;
}


/**
 * The goal of this function is twofold:
 *  i) check that at the initial integration time the qs_smg status
 *     is the same as the one found at ppr->a_ini_test_qs_smg. In case
 *     it is not, do a loop to anticipate the time for IC. This is to
 *     avoid possibly important features happening between
 *     ppr->a_ini_test_qs_smg and the perturbations IC;
 * ii) if the method_qs_smg is automatic, determine at which time each
 *     k mode should switch approximation status.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param tau_ini          Input/Output: pointer to initial time
 * @param tau_end          Input: final time (today)
 * @return the error status
 */
int perturbations_get_approximation_qs_smg(
                                           struct precision * ppr,
                                           struct background * pba,
                                           struct perturbations * ppt,
                                           struct perturbations_workspace * ppw,
                                           double k,
                                           double * tau_ini,
                                           double tau_end
                                           ) {

  /* Define local variables */
  double tau_lower;
  double tau_upper = *tau_ini;
  int is_early_enough = _FALSE_;
  short approx;
  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;
  double mass2_qs, mass2_qs_p, rad2_qs, friction_qs, slope_qs;

  double schedule[sizeof(qs_array_smg)/sizeof(int)] = {0.};

  /* Loop to anticipate the initial integration time if the qs_smg
     state is different from ppt->initial_approx_qs_smg. This uses
     a bisection method between tau_lower and tau_upper.
  */
  if (ppt->method_qs_smg == automatic) {

    /* Get tau_lower */
    class_call(background_tau_of_z(pba,
                                   1./ppr->a_ini_test_qs_smg-1.,
                                   &tau_lower),
               pba->error_message,
               ppt->error_message);

    /* Main loop for antcipating the integration time */
    while (((tau_upper - tau_lower)/tau_lower > ppr->tol_tau_approx) && is_early_enough == _FALSE_) {
      class_call(perturbations_qs_functions_at_tau_and_k_qs_smg(ppr, pba, ppt, k, tau_upper,
                 &mass2_qs, &mass2_qs_p, &rad2_qs, &friction_qs, &slope_qs, &approx),
                 ppt->error_message, ppt->error_message);
      if (approx == ppt->initial_approx_qs_smg) {
        is_early_enough = _TRUE_;
      }
      else {
        tau_upper = 0.5*(tau_lower + tau_upper);
      }
    }
    *tau_ini = tau_upper;
  }


  /*
   * Find the intervals over which the approximation scheme for qs_smg
   * is constant. This is the main pipeline to decide the approximation
   * to be used at each time, eventually delaying it to take into
   * account the oscillations. The steps are the following:
   * - sample the proposed approximation and the decaying rate
   *   of the oscillations over time. To estimate the approximation
   *   to be used at each time step the mass and radiation triggers
   *   are taken into account. In addition, everything is set to fully
   *   dynamic if it happens after z_fd_qs_smg;
   * - shorten the scheme to retain only the times where the
   *   approximation changes;
   * - eventually delay the starting of the qs approximation using the
   *   previously calculated slope parameter to estimate the decaying
   *   rate of the oscillations;
   * - shorten again the scheme to retain only the times where the
   *   approximation changes;
   * - fit the scheme obtained to the implemented one.
   */
  if ((ppt->method_qs_smg == automatic) || (ppt->method_qs_smg == fully_dynamic_debug) || (ppt->method_qs_smg == quasi_static_debug)) {

    int size_sample = ppr->n_max_qs_smg;
    int size_array, size_scheme;
    double * samples;
    int * states;

    class_test(size_sample <= 0 || ppr->n_min_qs_smg <= 0 || *tau_ini >= tau_end,
               ppt->error_message, "Invalid sampling range for the QS schedule.");

    /* Keep the samples and the compressed intervals in two work buffers.
       The second compression can reuse the original sample storage. */
    class_alloc(samples, 4*sizeof(double)*size_sample, ppt->error_message);
    states = malloc(2*sizeof(int)*size_sample);
    class_test_except(states == NULL, ppt->error_message, free(samples),
                      "Could not allocate QS approximation states.");
    double * tau_sample = samples;
    double * slope_sample = tau_sample + size_sample;
    double * tau_array = slope_sample + size_sample;
    double * slope_array = tau_array + size_sample;
    int * approx_sample = states;
    int * approx_array = states + size_sample;

    class_call_except(sample_approximation_qs_smg(ppr, pba, ppt, k, *tau_ini, tau_end,
                                                 tau_sample, slope_sample, approx_sample, &size_sample),
                      ppt->error_message, ppt->error_message, free(states); free(samples));

    class_call_except(shorten_first_qs_smg(tau_sample, slope_sample, approx_sample, size_sample,
                                         tau_array, slope_array, approx_array, &size_array, tau_end),
                      ppt->error_message, ppt->error_message, free(states); free(samples));

    class_call_except(correct_with_slope_qs_smg(ppr, pba, ppt, *tau_ini, tau_end,
                                              tau_array, slope_array, approx_array, size_array),
                      ppt->error_message, ppt->error_message, free(states); free(samples));

    class_call_except(shorten_second_qs_smg(tau_array, approx_array, size_array,
                                          tau_sample, approx_sample, &size_scheme),
                      ppt->error_message, ppt->error_message, free(states); free(samples));

    class_call_except(fit_real_scheme_qs_smg(tau_end, approx_sample, tau_sample,
                                           size_scheme, schedule),
                      ppt->error_message, ppt->error_message, free(states); free(samples));
    free(states);
    free(samples);
  }

  /* Only publish a complete schedule. The caller frees it after building intervals. */
  class_alloc(ppw->tau_scheme_qs_smg, sizeof(schedule), ppt->error_message);
  memcpy(ppw->tau_scheme_qs_smg, schedule, sizeof(schedule));

  return _SUCCESS_;
}


/**
 * Given a list of times (precomputed in perturbations_get_approximation_qs_smg),
 * switch approximation status.
 *
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param tau              Input: conformal time
 * @return the error status
 */
int perturbations_switch_approximation_qs_smg(
                                              struct perturbations * ppt,
                                              struct perturbations_workspace * ppw,
                                              double tau
                                              ) {

  /* (d) quasi-static approximation
   * the switch times are previously calculated
   * Here it assigns the approxiamtion status to the time tau
   */

  if (ppt->method_qs_smg == automatic) {

   if (tau >= ppw->tau_scheme_qs_smg[6]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_6;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[5]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_qs_5;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[4]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_4;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[3]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_qs_3;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[2]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_2;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[1]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_qs_1;
   }
   else if (tau >= ppw->tau_scheme_qs_smg[0]) {
     ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_0;
   }
  }
  else if ((ppt->method_qs_smg == quasi_static) || (ppt->method_qs_smg == quasi_static_debug)) {
   ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_qs_1;
  }
  else if ((ppt->method_qs_smg == fully_dynamic) || (ppt->method_qs_smg == fully_dynamic_debug)) {
   ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_0;
  }
  else {
   ppw->approx[ppw->index_ap_qs_smg] = (int)qs_smg_fd_0;
  }

  return _SUCCESS_;
}


/* Both mass^2 and its conformal derivative are affine in k^2. */
enum qs_column_smg {
  qs_mass0, qs_mass2, qs_prime0, qs_prime2, qs_rad, qs_friction,
  qs_slope0, qs_inv_aH, qs_columns
};

static int qs_coefficients_smg(struct background * pba, struct perturbations * ppt,
                               double * pvecback, double * row) {
  double delM2, M2, kin, bra, ten, run, beh;
  double res, cD, cK, cB, cH;
  double c0, c1, c2, c3, c4, c5, c6, c7, c8;
  double c9, c10, c11, c12, c13, c14, c15, c16;
  double c0_p, c9_p, c10_p, c12_p, c13_p;
  double res_p, cD_p, cB_p, cH_p;
  double a, H, rho_tot, p_tot, rho_smg, p_smg, rho_r;

  a = pvecback[pba->index_bg_a];
  H = pvecback[pba->index_bg_H];
  rho_r = pvecback[pba->index_bg_rho_g];
  if (pba->has_ur)
    rho_r += pvecback[pba->index_bg_rho_ur];
  rho_tot = pvecback[pba->index_bg_rho_tot_wo_smg];
  p_tot = pvecback[pba->index_bg_p_tot_wo_smg];
  rho_smg = pvecback[pba->index_bg_rho_smg];
  p_smg = pvecback[pba->index_bg_p_smg];

  class_call(get_gravity_coefficients_smg(
                  pba, ppt, pvecback,
                  &delM2, &M2, &kin, &bra, &ten, &run, &beh, &res,
                  &cD, &cK, &cB, &cH, &c0, &c1, &c2, &c3,
                  &c4, &c5, &c6, &c7, &c8, &c9, &c10, &c11,
                  &c12, &c13, &c14, &c15, &c16, &res_p, &cD_p, &cB_p,
                  &cH_p, &c0_p, &c9_p, &c10_p, &c12_p, &c13_p
                  ),
             ppt->error_message, ppt->error_message);

  const double gradient = c13 + 2.*c0*cH;
  const double inv_aH2 = pow(a*H,-2);
  row[qs_mass0] = -c12/cD;
  row[qs_mass2] = -gradient*inv_aH2/cD;
  row[qs_prime0] = (-c12_p + c12*cD_p/cD)/cD;
  row[qs_prime2] = (-2.*cH*c0_p - c13_p + gradient*cD_p/cD - 2.*c0*cH_p
                    - gradient*(rho_tot + rho_smg + 3.*p_tot + 3.*p_smg)*a/H)*inv_aH2/cD;
  row[qs_rad] = 3.*pow(H,4)*pow(rho_r,-2)*pow(a*H,2);
  row[qs_friction] = -c11/cD;
  row[qs_slope0] = 1. - 2.*row[qs_friction] + 3.*(p_tot + p_smg)/(rho_tot + rho_smg);
  row[qs_inv_aH] = 1./(a*H);
  return _SUCCESS_;
}

/* Spline the coefficients in conformal time on the native background grid.
   The second half of the allocation holds the spline second derivatives. */
int perturbations_qs_table_init_smg(struct background * pba,
                                    struct perturbations * ppt) {
  if (ppt->method_qs_smg != automatic &&
      ppt->method_qs_smg != fully_dynamic_debug &&
      ppt->method_qs_smg != quasi_static_debug)
    return _SUCCESS_;

  /* The initial background row can have zero kinetic normalization
     (e.g. a frozen canonical scalar). Leave that first interval to the
     direct evaluator rather than splining through a singular endpoint. */
  const int rows = pba->bt_size - 1;
  if (rows < 3)
    return _SUCCESS_;

  const size_t size = (size_t)rows * qs_columns;
  double * table;
  class_alloc(table, 2*size*sizeof(double), ppt->error_message);
  for (int i = 0; i < rows; ++i) {
    double * row = table + i*qs_columns;
    class_call_except(qs_coefficients_smg(pba, ppt, pba->background_table + (i+1)*pba->bg_size, row),
                      ppt->error_message, ppt->error_message, free(table));
    /* Singular coefficients outside the integration range must not
       contaminate the spline. Fall back to direct evaluation in this case. */
    for (int j = 0; j < qs_columns; ++j) {
      if (!isfinite(row[j])) {
        free(table);
        return _SUCCESS_;
      }
    }
  }
  class_call_except(array_spline_table_lines(pba->tau_table + 1, rows, table, qs_columns,
                                             table + size, _SPLINE_EST_DERIV_, ppt->error_message),
                    ppt->error_message, ppt->error_message, free(table));
  ppt->qs_table_smg = table;
  return _SUCCESS_;
}

/* Only schedule scans use the shared table. Standalone diagnostics and
   initial-condition tests evaluate the coefficients at the requested time. */
static int perturbations_qs_evaluate_smg(
    struct precision * ppr, struct background * pba, struct perturbations * ppt,
    double k, double tau, double tau_fd, double * pvecback,
    enum interpolation_method inter_mode, int * last_index,
    double * mass2, double * mass2_p, double * rad2, double * friction,
    double * slope, short * approx) {

  double row[qs_columns];
  const double k2 = k*k;
  if (pvecback != NULL) {
    class_call(background_at_tau(pba, tau, normal_info, inter_mode, last_index, pvecback),
               pba->error_message, ppt->error_message);
    class_call(qs_coefficients_smg(pba, ppt, pvecback, row),
               ppt->error_message, ppt->error_message);
  }
  else {
    double * table = ppt->qs_table_smg;
    const int rows = pba->bt_size - 1;
    double * spline = table + rows*qs_columns;
    if (inter_mode == inter_normal) {
      class_call(array_interpolate_spline(pba->tau_table + 1, rows, table, spline,
                                          qs_columns, tau, last_index, row, qs_columns, ppt->error_message),
                 ppt->error_message, ppt->error_message);
    }
    else {
      class_call(array_interpolate_spline_growing_closeby(pba->tau_table + 1, rows, table, spline,
                                                          qs_columns, tau, last_index, row, qs_columns, ppt->error_message),
                 ppt->error_message, ppt->error_message);
    }
  }

  *mass2 = row[qs_mass0] + k2*row[qs_mass2];
  *mass2_p = row[qs_prime0] + k2*row[qs_prime2];
  *rad2 = row[qs_rad]*(*mass2)/k2;
  *friction = row[qs_friction];
  *slope = -0.25*(row[qs_slope0] - (*mass2_p)/(*mass2)*row[qs_inv_aH]);
  *approx = (tau <= tau_fd &&
             *mass2 > pow(ppr->trigger_mass_qs_smg,2) &&
             *rad2 > pow(ppr->trigger_rad_qs_smg,2));

  return _SUCCESS_;
}


/**
 * Calculate the functions necessary for the qs_smg approximation
 * scheme at k and tau. The approximation value returned is
 * independent of the history of the perturbations, i.e. corrections
 * due to damped oscillations are not taken into account.
 *
 * This is used both in:
 * - the algorithm for the qs_smg scheme
 * - as a standalone function to debug
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param k                Input: k mode
 * @param tau              Input: conformal time
 * @param mass2            Output: squared mass of the scalar field
 * @param mass2_p          Output: derivative of the squared mass of the scalar field
 * @param rad2             Output: squared "radiation" mass
 * @param friction         Output: friction term
 * @param slope            Output: slope of oscillations term
 * @param approx           Output: approximation status qs_smg (0->FD, 1->QS)
 * @return the error status
 */
int perturbations_qs_functions_at_tau_and_k_qs_smg(
                                                   struct precision * ppr,
                                                   struct background * pba,
                                                   struct perturbations * ppt,
                                                   double k,
                                                   double tau,
                                                   double *mass2,
                                                   double *mass2_p,
                                                   double *rad2,
                                                   double *friction,
                                                   double *slope,
                                                   short *approx
                                                   ) {

  double tau_fd;
  double * pvecback;
  int last_index = 0;

  class_call(background_tau_of_z(pba, ppr->z_fd_qs_smg, &tau_fd),
             pba->error_message, ppt->error_message);
  class_alloc(pvecback, pba->bg_size*sizeof(double), ppt->error_message);
  class_call_except(perturbations_qs_evaluate_smg(ppr, pba, ppt, k, tau, tau_fd,
                                                  pvecback, inter_normal, &last_index,
                                                  mass2, mass2_p, rad2, friction, slope, approx),
                    ppt->error_message, ppt->error_message, free(pvecback));
  free(pvecback);
  return _SUCCESS_;
}


/**
 * Verbose messages for the qs_smg approximation scheme.
 *
 * @param ppw    Input: pointer to perturbation workspace structure
 * @param k                Input: k mode
 * @param tau_switch       Input: time at which qs_smg approximation is changed
 * @param ap_ini           Input: pointer to the initial qs_smg state
 * @param ap_end           Input: pointer to the final qs_smg state
 * @return the error status
 */
int perturbations_verbose_qs_smg(
                                 struct perturbations_workspace * ppw,
                                 double k,
                                 double tau_switch,
                                 int * ap_ini,
                                 int * ap_end
                                 ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  if ((qs_array_smg[ap_ini[ppw->index_ap_qs_smg]]==1) &&
      (qs_array_smg[ap_end[ppw->index_ap_qs_smg]]==0)) {
    fprintf(stdout,"Mode k=%e: will switch off the quasi_static approximation smg (1 -> 0) at tau=%e\n",k,tau_switch);
  }
  if ((qs_array_smg[ap_ini[ppw->index_ap_qs_smg]]==0) &&
      (qs_array_smg[ap_end[ppw->index_ap_qs_smg]]==1)) {
    fprintf(stdout,"Mode k=%e: will switch on the quasi_static approximation smg (0 -> 1) at tau=%e\n",k,tau_switch);
  }

  return _SUCCESS_;
}


/**
 * Refresh x and x' before leaving QS. Interpolated source evaluations can
 * leave the metric workspace at an earlier time than the interval endpoint.
 * Call while ppw->approx and the integration vector still describe the old interval.
 */
int perturbations_refresh_qs_smg(struct perturbations_parameters_and_workspace * ppaw,
                                 double tau,
                                 const int * pa_new) {
  struct perturbations_workspace * ppw = ppaw->ppw;
  const int qs_flags[] = _VALUES_QS_SMG_FLAGS_;
  const int index_qs = ppw->index_ap_qs_smg;

  if (qs_flags[ppw->approx[index_qs]] && !qs_flags[pa_new[index_qs]]) {
    return perturbations_derivs(tau, ppw->pv->y, ppw->pv->dy, ppaw, ppaw->ppt->error_message);
  }

  return _SUCCESS_;
}


/**
 * Transfer the scalar perturbation state across approximation switches.
 *
 * @param ppw              Input: pointer to perturbation workspace structure
 * @param ppv              Input/Output: pointer to perturbation vector structure
 * @param pa_old           Input: previous approximation status
 * @return the error status
 */
int perturbations_vector_init_qs_smg(
                                     struct perturbations_workspace * ppw,
                                     struct perturbations_vector * ppv,
                                     int * pa_old
                                     ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  const int was_qs = qs_array_smg[pa_old[ppw->index_ap_qs_smg]];
  const int is_qs = qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]];
  const struct perturbations_vector *old = ppw->pv;

  /* CLASS switches one approximation at a time. At a QS transition only
   * x and x' enter or leave the vector. Copy both contiguous ranges around
   * them to retain all active hierarchies (photons, idr, ur and ncdm),
   * independently of their current multipole and momentum truncations. */
  if (was_qs != is_qs) {
    const struct perturbations_vector *fd = is_qs ? old : ppv;
    const int first = fd->index_pt_x_smg;
    const int after = fd->index_pt_x_prime_smg + 1;

    memcpy(ppv->y, old->y, first * sizeof(double));
    memcpy(ppv->y + (is_qs ? first : after),
           old->y + (was_qs ? first : after),
           (fd->pt_size - after) * sizeof(double));
  }

  if (was_qs && !is_qs) {
    ppv->y[ppv->index_pt_x_smg] = ppw->pvecmetric[ppw->index_mt_x_smg];
    ppv->y[ppv->index_pt_x_prime_smg] = ppw->pvecmetric[ppw->index_mt_x_prime_smg];
  }
  else if (!is_qs) {
    ppv->y[ppv->index_pt_x_smg] = ppw->pv->y[ppw->pv->index_pt_x_smg];
    ppv->y[ppv->index_pt_x_prime_smg] = ppw->pv->y[ppw->pv->index_pt_x_prime_smg];
  }

  return _SUCCESS_;
}


/**
 * Synchronous pressure derivative used by both QS constraints:
 *   delta_p' = -source/3 - 2*weight*h'/9.
 * For free radiation weight = rho_r and source = 4*aH*delta_rho_r + Q_r.
 * Keep these separate from the radiation density in the QS switching test.
 * As before, neglect baryon thermal pressure derivatives and any additional
 * dark energy fluids. Streaming species use the pre-RSA source convention.
 */
static void qs_pressure_derivative_smg(const struct background *pba,
                                       const struct perturbations_workspace *ppw,
                                       const double *y, double k,
                                       double *weight, double *source) {
  const struct perturbations_vector *pv = ppw->pv;
  const double *bg = ppw->pvecback;
  const double a = bg[pba->index_bg_a];
  const double aH = a*bg[pba->index_bg_H];

  *weight = bg[pba->index_bg_rho_g];
  if (pba->has_ur)
    *weight += bg[pba->index_bg_rho_ur];
  *source = ppw->rho_plus_p_theta_r + 4.*aH*ppw->delta_rho_r;

  if (pba->has_idr) {
    const double rho = bg[pba->index_bg_rho_idr];
    *weight += rho;
    if (ppw->approx[ppw->index_ap_rsa_idr] == (int)rsa_idr_off)
      *source += rho*(4.*aH*y[pv->index_pt_delta_idr] + 4./3.*y[pv->index_pt_theta_idr]);
  }
  if (pba->has_dr) {
    const int i = pv->index_pt_F0_dr;
    *weight += bg[pba->index_bg_rho_dr];
    *source += pow(pba->H0/(a*a),2)*(4.*aH*y[i] + k*y[i+1])
      - a*pba->Gamma_dcdm*bg[pba->index_bg_rho_dcdm]*y[pv->index_pt_delta_dcdm];
  }

  if (!pba->has_ncdm) return;
  int i = pv->index_pt_psi0_ncdm1;
  for (int n=0; n<pba->N_ncdm; ++n) {
    const double am2 = pow(a*pba->M_ncdm[n],2);
    const double factor = pba->factor_ncdm[n]/pow(a,4);
    const int stride = pv->l_max_ncdm[n]+1;
    if (ppw->approx[ppw->index_ap_ncdmfa] == (int)ncdmfa_on) {
      /* Differentiate delta_p = ca2 * delta_rho with the same closure
       * as perturbations_total_stress_energy. D denotes d/d ln a.
       * D pseudo_p = -7 pseudo_p + 3 integral(q^8/epsilon^5)/3. */
      const double rho = bg[pba->index_bg_rho_ncdm1+n];
      const double p = bg[pba->index_bg_p_ncdm1+n];
      const double pseudo = bg[pba->index_bg_pseudo_p_ncdm1+n];
      const double dp = pseudo-5.*p;
      const double enthalpy = rho+p;
      const double ca2 = -dp/(3.*enthalpy);
      double moment = 0.;
      for (int j=0; j<pba->q_size_ncdm_bg[n]; ++j) {
        const double q = pba->q_ncdm_bg[n][j];
        const double eps = sqrt(q*q+am2);
        const double u = q*q/eps;
        moment += pba->w_ncdm_bg[n][j]*u*u*u*u/eps;
      }
      const double dpseudo = -7.*pseudo + factor*moment;
      const double dca2 = (5.*dp-dpseudo)/(3.*enthalpy) + 3.*ca2*(1.+ca2);
      *weight += -0.75*dp;
      *source += 3.*(ca2*enthalpy*y[i+1]
                     + aH*(3.*ca2*(1.+ca2)-dca2)*rho*y[i]);
      i += stride;
    }
    else {
      /* Differentiate a^-4 q^4 Psi_0/epsilon at fixed comoving q.
       * Retain the discrete metric source of the Boltzmann hierarchy
       * instead of integrating by parts on a different momentum grid. */
      double streaming = 0., metric = 0.;
      for (int j=0; j<pv->q_size_ncdm[n]; ++j, i+=stride) {
        const double q = pba->q_ncdm[n][j];
        const double eps = sqrt(q*q+am2);
        const double v = q/eps;
        const double w = pba->w_ncdm[n][j]*q*q*q*v;
        streaming += w*(aH*(5.-v*v)*y[i] + k*v*y[i+1]);
        metric += w*pba->dlnf0_dlnq_ncdm[n][j];
      }
      *weight -= factor*metric/4.;
      *source += factor*streaming;
    }
  }
}

/* Pressure sources are supplied separately so the initial radiation test
 * does not read species hierarchies before they have been initialised. */
static int solve_qs_smg(struct background *pba, struct perturbations *ppt,
                        struct perturbations_workspace *ppw, double k,
                        double pressure_weight, double pressure_source,
                        double *x_qs_smg, double *x_prime_qs_smg) {
  double k2 = k*k;
  double rho_tot, rho_smg, p_tot, p_smg;
  double a, H, delM2, M2, kin, bra, ten, run, beh;
  double res, cD, cK, cB, cH;
  double c0, c1, c2, c3, c4, c5, c6, c7, c8;
  double c9, c10, c11, c12, c13, c14, c15, c16;
  double c0_p, c9_p, c10_p, c12_p, c13_p;
  double res_p, cD_p, cB_p, cH_p;
  double x_qs_smg_num, x_qs_smg_den;
  double x_prime_qs_smg_num, x_prime_qs_smg_den;

  a = ppw->pvecback[pba->index_bg_a];
  H = ppw->pvecback[pba->index_bg_H];
  rho_tot = ppw->pvecback[pba->index_bg_rho_tot_wo_smg];
  rho_smg = ppw->pvecback[pba->index_bg_rho_smg];
  p_tot = ppw->pvecback[pba->index_bg_p_tot_wo_smg];
  p_smg = ppw->pvecback[pba->index_bg_p_smg];

  class_call(
          get_gravity_coefficients_smg(
                  pba, ppt, ppw->pvecback,
                  &delM2, &M2, &kin, &bra, &ten, &run, &beh, &res,
                  &cD, &cK, &cB, &cH, &c0, &c1, &c2, &c3,
                  &c4, &c5, &c6, &c7, &c8, &c9, &c10, &c11,
                  &c12, &c13, &c14, &c15, &c16, &res_p, &cD_p, &cB_p,
                  &cH_p, &c0_p, &c9_p, &c10_p, &c12_p, &c13_p
                  ),
          ppt->error_message,
          ppt->error_message);

  /* This is the expression for the scalar field in the quasi static approximation */
  if (ppt->get_h_from_trace == _TRUE_) {
    /* Scalar field in QS with h' */
    x_qs_smg_num =
      - 9./2.*cB*pow(H,-2)*ppw->delta_p/M2
      + c10*k2*pow(a*H,-2)*ppw->pvecmetric[ppw->index_mt_eta]
      + 3.*cH*pow(H,-3)*pow(a,-1)*ppw->rho_plus_p_theta/M2
      + c9*pow(a*H,-1)*ppw->pvecmetric[ppw->index_mt_h_prime];
    
    x_qs_smg_den = c12*res + (c13 + 2.*c0*cH)*pow(H,-2)*k2*res*pow(a,-2);

  }
  else {
    /* Scalar field in QS without h' */
    x_qs_smg_num =
      + ((c4*c9 + c12*cD)*(-1.)/4.*c9*pow(H,-2)*pow(M2,-1) + (4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*(-1.)/8.*c9*pow(H,-4)*k2*pow(M2,-1)*pow(a,-2))*ppw->delta_rho
      + (-1.)/2.*c14*c9*cD*cH*pow(H,-4)*k2*pow(M2,-1)*ppw->rho_plus_p_shear*pow(a,-2)
      + pressure_source*1./4.*c14*c9*cB*cD*pow(H,-3)*pow(M2,-1)*pow(a,-1)
      + (((-2.)*c10 + bra*c10 + (-4.)*c9 + (-4.)*beh*c9)*(4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*1./48.*pow(H,-4)*pow(k2,2)*pow(a,-4) + (4.*c14*c9*cD*H*M2*c10_p + (-4.)*c10*c14*cD*H*M2*c9_p + (-4.)*c10*c14*cB*cD*pressure_weight*a + 2.*c10*c14*c9*cD*rho_tot*M2*a + 2.*c10*c14*c9*cD*rho_smg*M2*a + (-4.)*c10*c14*c2*c9*pow(H,2)*M2*a + (-2.)*c10*c4*c9*pow(H,2)*M2*a + bra*c10*c4*c9*pow(H,2)*M2*a + 8.*c1*c14*pow(c9,2)*pow(H,2)*M2*a + (-4.)*c4*pow(c9,2)*pow(H,2)*M2*a + (-4.)*beh*c4*pow(c9,2)*pow(H,2)*M2*a + (-2.)*c10*c12*cD*pow(H,2)*M2*a + bra*c10*c12*cD*pow(H,2)*M2*a + (-4.)*c12*c9*cD*pow(H,2)*M2*a + (-4.)*beh*c12*c9*cD*pow(H,2)*M2*a + 6.*c10*c14*c9*cD*M2*p_tot*a + 6.*c10*c14*c9*cD*M2*p_smg*a)*1./24.*pow(H,-4)*k2*pow(M2,-1)*pow(a,-3))*ppw->pvecmetric[ppw->index_mt_eta]
      + (((-24.)*c5*c9*cB + 12.*bra*c5*c9*cB + 36.*c3*c9*pow(cB,2) + (-18.)*bra*c3*c9*pow(cB,2) + (-12.)*c13*cB*cD + 6.*bra*c13*cB*cD + (-6.)*c10*pow(cB,2)*cD + 3.*bra*c10*pow(cB,2)*cD + (-16.)*c14*c9*cD*cH + (-24.)*c0*cB*cD*cH + 12.*bra*c0*cB*cD*cH)*(-1.)/32.*pow(H,-4)*k2*pow(M2,-1)*pow(a,-2) + (4.*c14*cB*cD*H*M2*c9_p + (-4.)*c14*c9*cD*H*M2*cB_p + 4.*c14*pow(cB,2)*cD*pressure_weight*a + (-2.)*c14*c9*cB*cD*rho_tot*M2*a + (-2.)*c14*c9*cB*cD*rho_smg*M2*a + 4.*c14*c2*c9*cB*pow(H,2)*M2*a + 2.*c4*c9*cB*pow(H,2)*M2*a + (-1.)*bra*c4*c9*cB*pow(H,2)*M2*a + 2.*c12*cB*cD*pow(H,2)*M2*a + (-1.)*bra*c12*cB*cD*pow(H,2)*M2*a + (-8.)*c14*c9*cB*cD*pow(H,2)*M2*a + 4.*run*c14*c9*cB*cD*pow(H,2)*M2*a + (-8.)*c14*pow(c9,2)*cK*pow(H,2)*M2*a + (-6.)*c14*c9*cB*cD*M2*p_tot*a + (-6.)*c14*c9*cB*cD*M2*p_smg*a)*3./16.*pow(H,-4)*pow(M2,-2)*pow(a,-1))*ppw->delta_p
      + (((-2.) + bra)*(4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*1./16.*cH*pow(H,-5)*k2*pow(M2,-1)*pow(a,-3) + (4.*c14*cD*cH*H*M2*c9_p + (-4.)*c14*c9*cD*H*M2*cH_p + 4.*c14*cB*cD*cH*pressure_weight*a + (-4.)*c14*c9*cD*cH*rho_tot*M2*a + (-4.)*c14*c9*cD*cH*rho_smg*M2*a + 12.*c14*c3*pow(c9,2)*pow(H,2)*M2*a + (-2.)*c10*c14*c9*cD*pow(H,2)*M2*a + 4.*c14*c2*c9*cH*pow(H,2)*M2*a + 2.*c4*c9*cH*pow(H,2)*M2*a + (-1.)*bra*c4*c9*cH*pow(H,2)*M2*a + 2.*c12*cD*cH*pow(H,2)*M2*a + (-1.)*bra*c12*cD*cH*pow(H,2)*M2*a + 8.*c14*c9*cD*cH*pow(H,2)*M2*a + 4.*run*c14*c9*cD*cH*pow(H,2)*M2*a + (-12.)*c14*c9*cD*cH*M2*p_tot*a + (-12.)*c14*c9*cD*cH*M2*p_smg*a)*(-1.)/8.*pow(H,-5)*pow(M2,-2)*pow(a,-2))*ppw->rho_plus_p_theta;

    x_qs_smg_den = ((-2.)*c13 + bra*c13 + (-4.)*c15*c9 + (-4.)*c0*cH + 2.*bra*c0*cH)*(4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*1./48.*pow(H,-4)*pow(k2,2)*res*pow(a,-4) + (4.*c12*c14*c9*cD*H*M2*res_p + 4.*c14*c9*cD*H*M2*c12_p*res + (-4.)*c12*c14*cD*H*M2*c9_p*res + (-4.)*c12*c14*cB*cD*pressure_weight*res*a + (-2.)*c12*c14*c9*cD*rho_tot*M2*res*a + (-2.)*c12*c14*c9*cD*rho_smg*M2*res*a + (-4.)*c12*c14*c2*c9*pow(H,2)*M2*res*a + (-2.)*c12*c4*c9*pow(H,2)*M2*res*a + bra*c12*c4*c9*pow(H,2)*M2*res*a + (-4.)*c16*c4*pow(c9,2)*pow(H,2)*M2*res*a + 4.*c14*c6*pow(c9,2)*pow(H,2)*M2*res*a + (-2.)*pow(c12,2)*cD*pow(H,2)*M2*res*a + bra*pow(c12,2)*cD*pow(H,2)*M2*res*a + (-4.)*c12*c16*c9*cD*pow(H,2)*M2*res*a + (-6.)*c12*c14*c9*cD*M2*p_tot*res*a + (-6.)*c12*c14*c9*cD*M2*p_smg*res*a)*1./24.*pow(H,-2)*pow(M2,-1)*pow(a,-1) + (8.*c13*c14*c9*cD*H*M2*res_p + 16.*c0*c14*c9*cD*cH*H*M2*res_p + 16.*c14*c9*cD*cH*H*M2*c0_p*res + 8.*c14*c9*cD*H*M2*c13_p*res + (-8.)*c13*c14*cD*H*M2*c9_p*res + (-16.)*c0*c14*cD*cH*H*M2*c9_p*res + 16.*c0*c14*c9*cD*H*M2*cH_p*res + (-8.)*c13*c14*cB*cD*pressure_weight*res*a + (-16.)*c0*c14*cB*cD*cH*pressure_weight*res*a + 4.*c13*c14*c9*cD*rho_tot*M2*res*a + 8.*c0*c14*c9*cD*cH*rho_tot*M2*res*a + 4.*c13*c14*c9*cD*rho_smg*M2*res*a + 8.*c0*c14*c9*cD*cH*rho_smg*M2*res*a + (-8.)*c13*c14*c2*c9*pow(H,2)*M2*res*a + (-4.)*c13*c4*c9*pow(H,2)*M2*res*a + 2.*bra*c13*c4*c9*pow(H,2)*M2*res*a + (-8.)*c12*c5*c9*pow(H,2)*M2*res*a + 4.*bra*c12*c5*c9*pow(H,2)*M2*res*a + (-48.)*c0*c14*c3*pow(c9,2)*pow(H,2)*M2*res*a + (-8.)*c15*c4*pow(c9,2)*pow(H,2)*M2*res*a + (-16.)*c16*c5*pow(c9,2)*pow(H,2)*M2*res*a + 8.*c14*c7*pow(c9,2)*pow(H,2)*M2*res*a + 12.*c12*c3*c9*cB*pow(H,2)*M2*res*a + (-6.)*bra*c12*c3*c9*cB*pow(H,2)*M2*res*a + 24.*c16*c3*pow(c9,2)*cB*pow(H,2)*M2*res*a + (-8.)*c12*c13*cD*pow(H,2)*M2*res*a + 4.*bra*c12*c13*cD*pow(H,2)*M2*res*a + 8.*c0*c10*c14*c9*cD*pow(H,2)*M2*res*a + (-8.)*c12*c15*c9*cD*pow(H,2)*M2*res*a + (-8.)*c13*c16*c9*cD*pow(H,2)*M2*res*a + (-2.)*c10*c12*cB*cD*pow(H,2)*M2*res*a + bra*c10*c12*cB*cD*pow(H,2)*M2*res*a + (-4.)*c10*c16*c9*cB*cD*pow(H,2)*M2*res*a + (-16.)*c0*c14*c2*c9*cH*pow(H,2)*M2*res*a + (-8.)*c0*c4*c9*cH*pow(H,2)*M2*res*a + 4.*bra*c0*c4*c9*cH*pow(H,2)*M2*res*a + (-16.)*c0*c12*cD*cH*pow(H,2)*M2*res*a + 8.*bra*c0*c12*cD*cH*pow(H,2)*M2*res*a + (-16.)*c0*c16*c9*cD*cH*pow(H,2)*M2*res*a + 12.*c13*c14*c9*cD*M2*p_tot*res*a + 24.*c0*c14*c9*cD*cH*M2*p_tot*res*a + 12.*c13*c14*c9*cD*M2*p_smg*res*a + 24.*c0*c14*c9*cD*cH*M2*p_smg*res*a)*1./48.*pow(H,-4)*k2*pow(M2,-1)*pow(a,-3);

  }

  *x_qs_smg = x_qs_smg_num/x_qs_smg_den;

  /* scalar field derivative equation
   * In order to estimate it we followed this procedure:
   * - we calculated analytically the time derivative of the x_smg equation
   * - we split delta_p' into its source and h' terms in qs_pressure_derivative_smg
   * - we used the Einstein equations to get rid of eta', h'', alpha'
   * The result is approximated when rsa is on since the velocity of radiation gets updated only after
   * this call in perturbations_einstein */

  if (ppt->get_h_from_trace == _TRUE_) {
  /* Numerator of the scalar field derivative in QS with h' */
  x_prime_qs_smg_num = (-3.)*cD*cH*pow(H,-3)*k2*pow(M2,-1)*ppw->rho_plus_p_shear*res*pow(a,-1) + pressure_source*3./2.*cB*cD*pow(H,-2)*pow(M2,-1)*res + (c10*cD*res_p + (-1.)*cD*c10_p*res + (-2.)*c1*c9*H*res*a)*(-1.)*pow(H,-2)*k2*ppw->pvecmetric[ppw->index_mt_eta]*pow(a,-2) + ((-2.)*cD*cH*H*res_p + 2.*cD*H*cH_p*res + cD*cH*rho_tot*res*a + cD*cH*rho_smg*res*a + (-6.)*c3*c9*pow(H,2)*res*a + c10*cD*pow(H,2)*res*a + (-4.)*cD*cH*pow(H,2)*res*a + (-2.)*run*cD*cH*pow(H,2)*res*a + 3.*cD*cH*p_tot*res*a + 3.*cD*cH*p_smg*res*a)*3./2.*pow(H,-4)*pow(M2,-1)*ppw->rho_plus_p_theta*pow(a,-1) + ((-2.)*c9*cD*H*M2*res_p + 2.*cD*H*M2*c9_p*res + 2.*cB*cD*pressure_weight*res*a + (-1.)*c9*cD*rho_tot*M2*res*a + (-1.)*c9*cD*rho_smg*M2*res*a + 2.*c2*c9*pow(H,2)*M2*res*a + (-3.)*c9*cD*M2*p_tot*res*a + (-3.)*c9*cD*M2*p_smg*res*a)*1./2.*pow(H,-2)*pow(M2,-1)*ppw->pvecmetric[ppw->index_mt_h_prime]*pow(a,-1) + ((2.*cD*cH*c0_p + cD*c13_p + 2.*c0*cD*cH_p + (-6.)*c0*c3*c9*H*a + c7*c9*H*a + c0*c10*cD*H*a)*(-1.)*pow(H,-2)*k2*pow(res,2)*pow(a,-2) + (cD*H*c12_p + (-1.)*c12*cD*rho_tot*a + (-1.)*c12*cD*rho_smg*a + c6*c9*pow(H,2)*a + (-3.)*c12*cD*p_tot*a + (-3.)*c12*cD*p_smg*a)*(-1.)*pow(H,-1)*pow(res,2))*ppw->pvecmetric[ppw->index_mt_x_smg] + (3.*cD*cH*pow(H,-3)*k2*pow(M2,-1)*res*pow(a,-1) + (cB*cD*res_p + (-1.)*cD*cB_p*res + (-2.)*cB*cD*H*res*a + run*cB*cD*H*res*a + (-2.)*c9*cK*H*res*a)*9./2.*pow(H,-2)*pow(M2,-1))*ppw->delta_p;

  /* Denominator of the scalar field derivative in QS with h' */
  x_prime_qs_smg_den = (c4*c9 + c12*cD)*pow(res,2) + (4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*1./2.*pow(H,-2)*k2*pow(res,2)*pow(a,-2);

  }
  else {
    /* Numerator of the scalar field derivative in QS without h' */
    x_prime_qs_smg_num = (((-2.)*c13 + bra*c13 + (-4.)*c15*c9 + (-4.)*c0*cH + 2.*bra*c0*cH)*(-1.)/2.*cD*cH*pow(H,-5)*pow(k2,2)*pow(M2,-1)*res*pow(a,-3) + ((-2.)*c12 + bra*c12 + (-4.)*c16*c9)*(-1.)/2.*cD*cH*pow(H,-3)*k2*pow(M2,-1)*res*pow(a,-1))*ppw->rho_plus_p_shear + ((-2.)*c12 + bra*c12 + (-4.)*c16*c9)*pressure_source*1./4.*cB*cD*pow(H,-2)*pow(M2,-1)*res + ((-2.)*c13 + bra*c13 + (-4.)*c15*c9 + (-4.)*c0*cH + 2.*bra*c0*cH)*pressure_source*1./4.*cB*cD*pow(H,-4)*k2*pow(M2,-1)*res*pow(a,-2) + (((-2.)*c13 + bra*c13 + (-4.)*c15*c9 + (-4.)*c0*cH + 2.*bra*c0*cH)*1./2.*cD*cH*pow(H,-5)*pow(k2,2)*pow(M2,-1)*res*pow(a,-3) + ((-6.)*c13*cB*cD*H*M2*res_p + 3.*bra*c13*cB*cD*H*M2*res_p + (-12.)*c0*cB*cD*cH*H*M2*res_p + 6.*bra*c0*cB*cD*cH*H*M2*res_p + (-12.)*cB*cD*cH*H*M2*c0_p*res + 6.*bra*cB*cD*cH*H*M2*c0_p*res + (-6.)*cB*cD*H*M2*c13_p*res + 3.*bra*cB*cD*H*M2*c13_p*res + (-12.)*c15*cB*cD*H*M2*c9_p*res + 6.*c13*cD*H*M2*cB_p*res + (-3.)*bra*c13*cD*H*M2*cB_p*res + 12.*c15*c9*cD*H*M2*cB_p*res + 12.*c0*cD*cH*H*M2*cB_p*res + (-6.)*bra*c0*cD*cH*H*M2*cB_p*res + (-12.)*c0*cB*cD*H*M2*cH_p*res + 6.*bra*c0*cB*cD*H*M2*cH_p*res + (-12.)*c15*pow(cB,2)*cD*pressure_weight*res*a + 6.*c15*c9*cB*cD*rho_tot*M2*res*a + 6.*c15*c9*cB*cD*rho_smg*M2*res*a + (-12.)*c15*c2*c9*cB*pow(H,2)*M2*res*a + 36.*c0*c3*c9*cB*pow(H,2)*M2*res*a + (-18.)*bra*c0*c3*c9*cB*pow(H,2)*M2*res*a + (-6.)*c7*c9*cB*pow(H,2)*M2*res*a + 3.*bra*c7*c9*cB*pow(H,2)*M2*res*a + (-6.)*c0*c10*cB*cD*pow(H,2)*M2*res*a + 3.*bra*c0*c10*cB*cD*pow(H,2)*M2*res*a + 12.*c13*cB*cD*pow(H,2)*M2*res*a + (-6.)*bra*c13*cB*cD*pow(H,2)*M2*res*a + (-6.)*run*c13*cB*cD*pow(H,2)*M2*res*a + 3.*bra*run*c13*cB*cD*pow(H,2)*M2*res*a + 24.*c15*c9*cB*cD*pow(H,2)*M2*res*a + (-12.)*run*c15*c9*cB*cD*pow(H,2)*M2*res*a + (-4.)*c12*cD*cH*pow(H,2)*M2*res*a + 2.*bra*c12*cD*cH*pow(H,2)*M2*res*a + (-8.)*c16*c9*cD*cH*pow(H,2)*M2*res*a + 24.*c0*cB*cD*cH*pow(H,2)*M2*res*a + (-12.)*bra*c0*cB*cD*cH*pow(H,2)*M2*res*a + (-12.)*run*c0*cB*cD*cH*pow(H,2)*M2*res*a + 6.*bra*run*c0*cB*cD*cH*pow(H,2)*M2*res*a + 12.*c13*c9*cK*pow(H,2)*M2*res*a + (-6.)*bra*c13*c9*cK*pow(H,2)*M2*res*a + 24.*c15*pow(c9,2)*cK*pow(H,2)*M2*res*a + 24.*c0*c9*cH*cK*pow(H,2)*M2*res*a + (-12.)*bra*c0*c9*cH*cK*pow(H,2)*M2*res*a + 18.*c15*c9*cB*cD*M2*p_tot*res*a + 18.*c15*c9*cB*cD*M2*p_smg*res*a)*1./4.*pow(H,-5)*k2*pow(M2,-2)*pow(a,-2) + ((-2.)*c12*cB*cD*H*M2*res_p + bra*c12*cB*cD*H*M2*res_p + (-2.)*cB*cD*H*M2*c12_p*res + bra*cB*cD*H*M2*c12_p*res + (-4.)*c16*cB*cD*H*M2*c9_p*res + 2.*c12*cD*H*M2*cB_p*res + (-1.)*bra*c12*cD*H*M2*cB_p*res + 4.*c16*c9*cD*H*M2*cB_p*res + (-4.)*c16*pow(cB,2)*cD*pressure_weight*res*a + 2.*c12*cB*cD*rho_tot*M2*res*a + (-1.)*bra*c12*cB*cD*rho_tot*M2*res*a + 2.*c16*c9*cB*cD*rho_tot*M2*res*a + 2.*c12*cB*cD*rho_smg*M2*res*a + (-1.)*bra*c12*cB*cD*rho_smg*M2*res*a + 2.*c16*c9*cB*cD*rho_smg*M2*res*a + (-4.)*c16*c2*c9*cB*pow(H,2)*M2*res*a + (-2.)*c6*c9*cB*pow(H,2)*M2*res*a + bra*c6*c9*cB*pow(H,2)*M2*res*a + 4.*c12*cB*cD*pow(H,2)*M2*res*a + (-2.)*bra*c12*cB*cD*pow(H,2)*M2*res*a + (-2.)*run*c12*cB*cD*pow(H,2)*M2*res*a + bra*run*c12*cB*cD*pow(H,2)*M2*res*a + 8.*c16*c9*cB*cD*pow(H,2)*M2*res*a + (-4.)*run*c16*c9*cB*cD*pow(H,2)*M2*res*a + 4.*c12*c9*cK*pow(H,2)*M2*res*a + (-2.)*bra*c12*c9*cK*pow(H,2)*M2*res*a + 8.*c16*pow(c9,2)*cK*pow(H,2)*M2*res*a + 6.*c12*cB*cD*M2*p_tot*res*a + (-3.)*bra*c12*cB*cD*M2*p_tot*res*a + 6.*c16*c9*cB*cD*M2*p_tot*res*a + 6.*c12*cB*cD*M2*p_smg*res*a + (-3.)*bra*c12*cB*cD*M2*p_smg*res*a + 6.*c16*c9*cB*cD*M2*p_smg*res*a)*3./4.*pow(H,-3)*pow(M2,-2))*ppw->delta_p + ((2.*c12*c9*cD*H*M2*res_p + 2.*c9*cD*H*M2*c12_p*res + (-2.)*c12*cD*H*M2*c9_p*res + (-2.)*c12*cB*cD*pressure_weight*res*a + (-1.)*c12*c9*cD*rho_tot*M2*res*a + (-1.)*c12*c9*cD*rho_smg*M2*res*a + (-2.)*c12*c2*c9*pow(H,2)*M2*res*a + 2.*c6*pow(c9,2)*pow(H,2)*M2*res*a + (-3.)*c12*c9*cD*M2*p_tot*res*a + (-3.)*c12*c9*cD*M2*p_smg*res*a)*1./2.*pow(H,-3)*pow(M2,-2) + (2.*c13*c9*cD*H*M2*res_p + 4.*c0*c9*cD*cH*H*M2*res_p + 4.*c9*cD*cH*H*M2*c0_p*res + 2.*c9*cD*H*M2*c13_p*res + (-2.)*c13*cD*H*M2*c9_p*res + (-4.)*c0*cD*cH*H*M2*c9_p*res + 4.*c0*c9*cD*H*M2*cH_p*res + (-2.)*c13*cB*cD*pressure_weight*res*a + (-4.)*c0*cB*cD*cH*pressure_weight*res*a + c13*c9*cD*rho_tot*M2*res*a + 2.*c0*c9*cD*cH*rho_tot*M2*res*a + c13*c9*cD*rho_smg*M2*res*a + 2.*c0*c9*cD*cH*rho_smg*M2*res*a + (-2.)*c13*c2*c9*pow(H,2)*M2*res*a + (-12.)*c0*c3*pow(c9,2)*pow(H,2)*M2*res*a + 2.*c7*pow(c9,2)*pow(H,2)*M2*res*a + 2.*c0*c10*c9*cD*pow(H,2)*M2*res*a + (-4.)*c0*c2*c9*cH*pow(H,2)*M2*res*a + 3.*c13*c9*cD*M2*p_tot*res*a + 6.*c0*c9*cD*cH*M2*p_tot*res*a + 3.*c13*c9*cD*M2*p_smg*res*a + 6.*c0*c9*cD*cH*M2*p_smg*res*a)*1./2.*pow(H,-5)*k2*pow(M2,-2)*pow(a,-2))*ppw->delta_rho + (((-2.)*c10*c12*cD*H*M2*res_p + bra*c10*c12*cD*H*M2*res_p + (-4.)*c12*c9*cD*H*M2*res_p + (-4.)*beh*c12*c9*cD*H*M2*res_p + 2.*c12*cD*H*M2*c10_p*res + (-1.)*bra*c12*cD*H*M2*c10_p*res + 4.*c16*c9*cD*H*M2*c10_p*res + (-2.)*c10*cD*H*M2*c12_p*res + bra*c10*cD*H*M2*c12_p*res + (-4.)*c9*cD*H*M2*c12_p*res + (-4.)*beh*c9*cD*H*M2*c12_p*res + 4.*c12*cD*H*M2*c9_p*res + 4.*beh*c12*cD*H*M2*c9_p*res + (-4.)*c10*c16*cD*H*M2*c9_p*res + 4.*c12*cB*cD*pressure_weight*res*a + 4.*beh*c12*cB*cD*pressure_weight*res*a + (-4.)*c10*c16*cB*cD*pressure_weight*res*a + 2.*c10*c12*cD*rho_tot*M2*res*a + (-1.)*bra*c10*c12*cD*rho_tot*M2*res*a + 2.*c12*c9*cD*rho_tot*M2*res*a + 2.*beh*c12*c9*cD*rho_tot*M2*res*a + 2.*c10*c16*c9*cD*rho_tot*M2*res*a + 2.*c10*c12*cD*rho_smg*M2*res*a + (-1.)*bra*c10*c12*cD*rho_smg*M2*res*a + 2.*c12*c9*cD*rho_smg*M2*res*a + 2.*beh*c12*c9*cD*rho_smg*M2*res*a + 2.*c10*c16*c9*cD*rho_smg*M2*res*a + 4.*c1*c12*c9*pow(H,2)*M2*res*a + (-2.)*bra*c1*c12*c9*pow(H,2)*M2*res*a + 4.*c12*c2*c9*pow(H,2)*M2*res*a + 4.*beh*c12*c2*c9*pow(H,2)*M2*res*a + (-4.)*c10*c16*c2*c9*pow(H,2)*M2*res*a + (-2.)*c10*c6*c9*pow(H,2)*M2*res*a + bra*c10*c6*c9*pow(H,2)*M2*res*a + 8.*c1*c16*pow(c9,2)*pow(H,2)*M2*res*a + (-4.)*c6*pow(c9,2)*pow(H,2)*M2*res*a + (-4.)*beh*c6*pow(c9,2)*pow(H,2)*M2*res*a + 6.*c10*c12*cD*M2*p_tot*res*a + (-3.)*bra*c10*c12*cD*M2*p_tot*res*a + 6.*c12*c9*cD*M2*p_tot*res*a + 6.*beh*c12*c9*cD*M2*p_tot*res*a + 6.*c10*c16*c9*cD*M2*p_tot*res*a + 6.*c10*c12*cD*M2*p_smg*res*a + (-3.)*bra*c10*c12*cD*M2*p_smg*res*a + 6.*c12*c9*cD*M2*p_smg*res*a + 6.*beh*c12*c9*cD*M2*p_smg*res*a + 6.*c10*c16*c9*cD*M2*p_smg*res*a)*(-1.)/6.*pow(H,-3)*k2*pow(M2,-1)*pow(a,-2) + ((-2.)*c10*c13*cD*H*M2*res_p + bra*c10*c13*cD*H*M2*res_p + (-4.)*c13*c9*cD*H*M2*res_p + (-4.)*beh*c13*c9*cD*H*M2*res_p + (-4.)*c0*c10*cD*cH*H*M2*res_p + 2.*bra*c0*c10*cD*cH*H*M2*res_p + (-8.)*c0*c9*cD*cH*H*M2*res_p + (-8.)*beh*c0*c9*cD*cH*H*M2*res_p + (-4.)*c10*cD*cH*H*M2*c0_p*res + 2.*bra*c10*cD*cH*H*M2*c0_p*res + (-8.)*c9*cD*cH*H*M2*c0_p*res + (-8.)*beh*c9*cD*cH*H*M2*c0_p*res + 2.*c13*cD*H*M2*c10_p*res + (-1.)*bra*c13*cD*H*M2*c10_p*res + 4.*c15*c9*cD*H*M2*c10_p*res + 4.*c0*cD*cH*H*M2*c10_p*res + (-2.)*bra*c0*cD*cH*H*M2*c10_p*res + (-2.)*c10*cD*H*M2*c13_p*res + bra*c10*cD*H*M2*c13_p*res + (-4.)*c9*cD*H*M2*c13_p*res + (-4.)*beh*c9*cD*H*M2*c13_p*res + 4.*c13*cD*H*M2*c9_p*res + 4.*beh*c13*cD*H*M2*c9_p*res + (-4.)*c10*c15*cD*H*M2*c9_p*res + 8.*c0*cD*cH*H*M2*c9_p*res + 8.*beh*c0*cD*cH*H*M2*c9_p*res + (-4.)*c0*c10*cD*H*M2*cH_p*res + 2.*bra*c0*c10*cD*H*M2*cH_p*res + (-8.)*c0*c9*cD*H*M2*cH_p*res + (-8.)*beh*c0*c9*cD*H*M2*cH_p*res + 4.*c13*cB*cD*pressure_weight*res*a + 4.*beh*c13*cB*cD*pressure_weight*res*a + (-4.)*c10*c15*cB*cD*pressure_weight*res*a + 8.*c0*cB*cD*cH*pressure_weight*res*a + 8.*beh*c0*cB*cD*cH*pressure_weight*res*a + (-2.)*c13*c9*cD*rho_tot*M2*res*a + (-2.)*beh*c13*c9*cD*rho_tot*M2*res*a + 2.*c10*c15*c9*cD*rho_tot*M2*res*a + (-4.)*c0*c9*cD*cH*rho_tot*M2*res*a + (-4.)*beh*c0*c9*cD*cH*rho_tot*M2*res*a + (-2.)*c13*c9*cD*rho_smg*M2*res*a + (-2.)*beh*c13*c9*cD*rho_smg*M2*res*a + 2.*c10*c15*c9*cD*rho_smg*M2*res*a + (-4.)*c0*c9*cD*cH*rho_smg*M2*res*a + (-4.)*beh*c0*c9*cD*cH*rho_smg*M2*res*a + 4.*c1*c13*c9*pow(H,2)*M2*res*a + (-2.)*bra*c1*c13*c9*pow(H,2)*M2*res*a + 4.*c13*c2*c9*pow(H,2)*M2*res*a + 4.*beh*c13*c2*c9*pow(H,2)*M2*res*a + (-4.)*c10*c15*c2*c9*pow(H,2)*M2*res*a + 12.*c0*c10*c3*c9*pow(H,2)*M2*res*a + (-6.)*bra*c0*c10*c3*c9*pow(H,2)*M2*res*a + (-2.)*c10*c7*c9*pow(H,2)*M2*res*a + bra*c10*c7*c9*pow(H,2)*M2*res*a + 8.*c1*c15*pow(c9,2)*pow(H,2)*M2*res*a + 24.*c0*c3*pow(c9,2)*pow(H,2)*M2*res*a + 24.*beh*c0*c3*pow(c9,2)*pow(H,2)*M2*res*a + (-4.)*c7*pow(c9,2)*pow(H,2)*M2*res*a + (-4.)*beh*c7*pow(c9,2)*pow(H,2)*M2*res*a + (-2.)*c0*pow(c10,2)*cD*pow(H,2)*M2*res*a + bra*c0*pow(c10,2)*cD*pow(H,2)*M2*res*a + (-4.)*c0*c10*c9*cD*pow(H,2)*M2*res*a + (-4.)*beh*c0*c10*c9*cD*pow(H,2)*M2*res*a + 8.*c0*c1*c9*cH*pow(H,2)*M2*res*a + (-4.)*bra*c0*c1*c9*cH*pow(H,2)*M2*res*a + 8.*c0*c2*c9*cH*pow(H,2)*M2*res*a + 8.*beh*c0*c2*c9*cH*pow(H,2)*M2*res*a + (-6.)*c13*c9*cD*M2*p_tot*res*a + (-6.)*beh*c13*c9*cD*M2*p_tot*res*a + 6.*c10*c15*c9*cD*M2*p_tot*res*a + (-12.)*c0*c9*cD*cH*M2*p_tot*res*a + (-12.)*beh*c0*c9*cD*cH*M2*p_tot*res*a + (-6.)*c13*c9*cD*M2*p_smg*res*a + (-6.)*beh*c13*c9*cD*M2*p_smg*res*a + 6.*c10*c15*c9*cD*M2*p_smg*res*a + (-12.)*c0*c9*cD*cH*M2*p_smg*res*a + (-12.)*beh*c0*c9*cD*cH*M2*p_smg*res*a)*(-1.)/6.*pow(H,-5)*pow(k2,2)*pow(M2,-1)*pow(a,-4))*ppw->pvecmetric[ppw->index_mt_eta] + ((4.*c12*cD*cH*H*M2*res_p + (-2.)*bra*c12*cD*cH*H*M2*res_p + 4.*cD*cH*H*M2*c12_p*res + (-2.)*bra*cD*cH*H*M2*c12_p*res + 8.*c16*cD*cH*H*M2*c9_p*res + (-4.)*c12*cD*H*M2*cH_p*res + 2.*bra*c12*cD*H*M2*cH_p*res + (-8.)*c16*c9*cD*H*M2*cH_p*res + 8.*c16*cB*cD*cH*pressure_weight*res*a + (-6.)*c12*cD*cH*rho_tot*M2*res*a + 3.*bra*c12*cD*cH*rho_tot*M2*res*a + (-8.)*c16*c9*cD*cH*rho_tot*M2*res*a + (-6.)*c12*cD*cH*rho_smg*M2*res*a + 3.*bra*c12*cD*cH*rho_smg*M2*res*a + (-8.)*c16*c9*cD*cH*rho_smg*M2*res*a + 12.*c12*c3*c9*pow(H,2)*M2*res*a + (-6.)*bra*c12*c3*c9*pow(H,2)*M2*res*a + 24.*c16*c3*pow(c9,2)*pow(H,2)*M2*res*a + (-2.)*c10*c12*cD*pow(H,2)*M2*res*a + bra*c10*c12*cD*pow(H,2)*M2*res*a + (-4.)*c10*c16*c9*cD*pow(H,2)*M2*res*a + 8.*c16*c2*c9*cH*pow(H,2)*M2*res*a + 4.*c6*c9*cH*pow(H,2)*M2*res*a + (-2.)*bra*c6*c9*cH*pow(H,2)*M2*res*a + 8.*c12*cD*cH*pow(H,2)*M2*res*a + (-4.)*bra*c12*cD*cH*pow(H,2)*M2*res*a + 4.*run*c12*cD*cH*pow(H,2)*M2*res*a + (-2.)*bra*run*c12*cD*cH*pow(H,2)*M2*res*a + 16.*c16*c9*cD*cH*pow(H,2)*M2*res*a + 8.*run*c16*c9*cD*cH*pow(H,2)*M2*res*a + (-18.)*c12*cD*cH*M2*p_tot*res*a + 9.*bra*c12*cD*cH*M2*p_tot*res*a + (-24.)*c16*c9*cD*cH*M2*p_tot*res*a + (-18.)*c12*cD*cH*M2*p_smg*res*a + 9.*bra*c12*cD*cH*M2*p_smg*res*a + (-24.)*c16*c9*cD*cH*M2*p_smg*res*a)*1./4.*pow(H,-4)*pow(M2,-2)*pow(a,-1) + ((-4.)*c13*cD*cH*H*M2*res_p + 2.*bra*c13*cD*cH*H*M2*res_p + (-8.)*c0*cD*pow(cH,2)*H*M2*res_p + 4.*bra*c0*cD*pow(cH,2)*H*M2*res_p + (-8.)*cD*pow(cH,2)*H*M2*c0_p*res + 4.*bra*cD*pow(cH,2)*H*M2*c0_p*res + (-4.)*cD*cH*H*M2*c13_p*res + 2.*bra*cD*cH*H*M2*c13_p*res + (-8.)*c15*cD*cH*H*M2*c9_p*res + 4.*c13*cD*H*M2*cH_p*res + (-2.)*bra*c13*cD*H*M2*cH_p*res + 8.*c15*c9*cD*H*M2*cH_p*res + (-8.)*c15*cB*cD*cH*pressure_weight*res*a + 2.*c13*cD*cH*rho_tot*M2*res*a + (-1.)*bra*c13*cD*cH*rho_tot*M2*res*a + 8.*c15*c9*cD*cH*rho_tot*M2*res*a + 4.*c0*cD*pow(cH,2)*rho_tot*M2*res*a + (-2.)*bra*c0*cD*pow(cH,2)*rho_tot*M2*res*a + 2.*c13*cD*cH*rho_smg*M2*res*a + (-1.)*bra*c13*cD*cH*rho_smg*M2*res*a + 8.*c15*c9*cD*cH*rho_smg*M2*res*a + 4.*c0*cD*pow(cH,2)*rho_smg*M2*res*a + (-2.)*bra*c0*cD*pow(cH,2)*rho_smg*M2*res*a + (-12.)*c13*c3*c9*pow(H,2)*M2*res*a + 6.*bra*c13*c3*c9*pow(H,2)*M2*res*a + (-24.)*c15*c3*pow(c9,2)*pow(H,2)*M2*res*a + 2.*c10*c13*cD*pow(H,2)*M2*res*a + (-1.)*bra*c10*c13*cD*pow(H,2)*M2*res*a + 4.*c10*c15*c9*cD*pow(H,2)*M2*res*a + (-8.)*c15*c2*c9*cH*pow(H,2)*M2*res*a + (-4.)*c7*c9*cH*pow(H,2)*M2*res*a + 2.*bra*c7*c9*cH*pow(H,2)*M2*res*a + (-8.)*c13*cD*cH*pow(H,2)*M2*res*a + 4.*bra*c13*cD*cH*pow(H,2)*M2*res*a + (-4.)*run*c13*cD*cH*pow(H,2)*M2*res*a + 2.*bra*run*c13*cD*cH*pow(H,2)*M2*res*a + (-16.)*c15*c9*cD*cH*pow(H,2)*M2*res*a + (-8.)*run*c15*c9*cD*cH*pow(H,2)*M2*res*a + (-16.)*c0*cD*pow(cH,2)*pow(H,2)*M2*res*a + 8.*bra*c0*cD*pow(cH,2)*pow(H,2)*M2*res*a + (-8.)*run*c0*cD*pow(cH,2)*pow(H,2)*M2*res*a + 4.*bra*run*c0*cD*pow(cH,2)*pow(H,2)*M2*res*a + 6.*c13*cD*cH*M2*p_tot*res*a + (-3.)*bra*c13*cD*cH*M2*p_tot*res*a + 24.*c15*c9*cD*cH*M2*p_tot*res*a + 12.*c0*cD*pow(cH,2)*M2*p_tot*res*a + (-6.)*bra*c0*cD*pow(cH,2)*M2*p_tot*res*a + 6.*c13*cD*cH*M2*p_smg*res*a + (-3.)*bra*c13*cD*cH*M2*p_smg*res*a + 24.*c15*c9*cD*cH*M2*p_smg*res*a + 12.*c0*cD*pow(cH,2)*M2*p_smg*res*a + (-6.)*bra*c0*cD*pow(cH,2)*M2*p_smg*res*a)*(-1.)/4.*pow(H,-6)*k2*pow(M2,-2)*pow(a,-3))*ppw->rho_plus_p_theta;

  /* Denominator of the scalar field derivative in QS without h' */
  x_prime_qs_smg_den = ((-2.)*c13 + bra*c13 + (-4.)*c15*c9 + (-4.)*c0*cH + 2.*bra*c0*cH)*(4.*c5*c9 + (-6.)*c3*c9*cB + 2.*c13*cD + c10*cB*cD + 4.*c0*cD*cH)*1./12.*pow(H,-4)*pow(k2,2)*pow(res,2)*pow(a,-4) + (4.*c12*c14*c9*cD*H*M2*res_p + 4.*c14*c9*cD*H*M2*c12_p*res + (-4.)*c12*c14*cD*H*M2*c9_p*res + (-4.)*c12*c14*cB*cD*pressure_weight*res*a + (-2.)*c12*c14*c9*cD*rho_tot*M2*res*a + (-2.)*c12*c14*c9*cD*rho_smg*M2*res*a + (-4.)*c12*c14*c2*c9*pow(H,2)*M2*res*a + (-2.)*c12*c4*c9*pow(H,2)*M2*res*a + bra*c12*c4*c9*pow(H,2)*M2*res*a + (-4.)*c16*c4*pow(c9,2)*pow(H,2)*M2*res*a + 4.*c14*c6*pow(c9,2)*pow(H,2)*M2*res*a + (-2.)*pow(c12,2)*cD*pow(H,2)*M2*res*a + bra*pow(c12,2)*cD*pow(H,2)*M2*res*a + (-4.)*c12*c16*c9*cD*pow(H,2)*M2*res*a + (-6.)*c12*c14*c9*cD*M2*p_tot*res*a + (-6.)*c12*c14*c9*cD*M2*p_smg*res*a)*1./6.*pow(H,-2)*pow(M2,-1)*res*pow(a,-1) + (8.*c13*c14*c9*cD*H*M2*res_p + 16.*c0*c14*c9*cD*cH*H*M2*res_p + 16.*c14*c9*cD*cH*H*M2*c0_p*res + 8.*c14*c9*cD*H*M2*c13_p*res + (-8.)*c13*c14*cD*H*M2*c9_p*res + (-16.)*c0*c14*cD*cH*H*M2*c9_p*res + 16.*c0*c14*c9*cD*H*M2*cH_p*res + (-8.)*c13*c14*cB*cD*pressure_weight*res*a + (-16.)*c0*c14*cB*cD*cH*pressure_weight*res*a + 4.*c13*c14*c9*cD*rho_tot*M2*res*a + 8.*c0*c14*c9*cD*cH*rho_tot*M2*res*a + 4.*c13*c14*c9*cD*rho_smg*M2*res*a + 8.*c0*c14*c9*cD*cH*rho_smg*M2*res*a + (-8.)*c13*c14*c2*c9*pow(H,2)*M2*res*a + (-4.)*c13*c4*c9*pow(H,2)*M2*res*a + 2.*bra*c13*c4*c9*pow(H,2)*M2*res*a + (-8.)*c12*c5*c9*pow(H,2)*M2*res*a + 4.*bra*c12*c5*c9*pow(H,2)*M2*res*a + (-48.)*c0*c14*c3*pow(c9,2)*pow(H,2)*M2*res*a + (-8.)*c15*c4*pow(c9,2)*pow(H,2)*M2*res*a + (-16.)*c16*c5*pow(c9,2)*pow(H,2)*M2*res*a + 8.*c14*c7*pow(c9,2)*pow(H,2)*M2*res*a + 12.*c12*c3*c9*cB*pow(H,2)*M2*res*a + (-6.)*bra*c12*c3*c9*cB*pow(H,2)*M2*res*a + 24.*c16*c3*pow(c9,2)*cB*pow(H,2)*M2*res*a + (-8.)*c12*c13*cD*pow(H,2)*M2*res*a + 4.*bra*c12*c13*cD*pow(H,2)*M2*res*a + 8.*c0*c10*c14*c9*cD*pow(H,2)*M2*res*a + (-8.)*c12*c15*c9*cD*pow(H,2)*M2*res*a + (-8.)*c13*c16*c9*cD*pow(H,2)*M2*res*a + (-2.)*c10*c12*cB*cD*pow(H,2)*M2*res*a + bra*c10*c12*cB*cD*pow(H,2)*M2*res*a + (-4.)*c10*c16*c9*cB*cD*pow(H,2)*M2*res*a + (-16.)*c0*c14*c2*c9*cH*pow(H,2)*M2*res*a + (-8.)*c0*c4*c9*cH*pow(H,2)*M2*res*a + 4.*bra*c0*c4*c9*cH*pow(H,2)*M2*res*a + (-16.)*c0*c12*cD*cH*pow(H,2)*M2*res*a + 8.*bra*c0*c12*cD*cH*pow(H,2)*M2*res*a + (-16.)*c0*c16*c9*cD*cH*pow(H,2)*M2*res*a + 12.*c13*c14*c9*cD*M2*p_tot*res*a + 24.*c0*c14*c9*cD*cH*M2*p_tot*res*a + 12.*c13*c14*c9*cD*M2*p_smg*res*a + 24.*c0*c14*c9*cD*cH*M2*p_smg*res*a)*1./12.*pow(H,-4)*k2*pow(M2,-1)*res*pow(a,-3);

  }

  *x_prime_qs_smg = x_prime_qs_smg_num/x_prime_qs_smg_den;

  return _SUCCESS_;
}

/**
 * Return the scalar field perturbation and its derivative
 * in the QS regime.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input: pointer to perturbation workspace structure
 * @param y                Current perturbation state
 * @param k                Input: k mode
 * @param x_qs_smg         Output: quasi static scalar field
 * @param x_prime_qs_smg   Output: quasi static scalar field derivative
 * @return the error status
 */
int get_x_x_prime_qs_smg(
                         struct precision * ppr,
                         struct background * pba,
                         struct perturbations * ppt,
                         struct perturbations_workspace * ppw,
                         const double * y,
                         double k,
                         double * x_qs_smg,
                         double * x_prime_qs_smg
                         ){

  double weight, source;
  qs_pressure_derivative_smg(pba, ppw, y, k, &weight, &source);
  return solve_qs_smg(pba, ppt, ppw, k, weight, source, x_qs_smg, x_prime_qs_smg);
}


/**
 * Sample the approximation status over the evolution of the perturbations.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param k                Input: k mode
 * @param tau_ini          Input: initial conformal time
 * @param tau_end          Input: final conformal time
 * @param tau_sample       Output: sample of conformal time
 * @param slope_sample     Output: sample of the slope of the oscillations
 * @param approx_sample    Output: sample of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_sample      Output: size of the sample
 * @return the error status
 */
int sample_approximation_qs_smg(
                                struct precision * ppr,
                                struct background * pba,
                                struct perturbations * ppt,
                                double k,
                                double tau_ini,
                                double tau_end,
                                double * tau_sample,
                                double * slope_sample,
                                int * approx_sample,
                                int *size_sample
                                ) {

  /* Definition of local variables */
  double mass2_qs, mass2_qs_p, rad2_qs, friction_qs, slope_qs;
  short approx;
  double tau = tau_ini;
  double delta_tau = (tau_end - tau_ini)/ppr->n_max_qs_smg;
  int count = 0;
  int last_index = 0;
  double tau_fd;
  double * pvecback = NULL;

  class_call(background_tau_of_z(pba, ppr->z_fd_qs_smg, &tau_fd),
             pba->error_message, ppt->error_message);
  if (ppt->qs_table_smg == NULL || tau_ini < pba->tau_table[1]) {
    class_alloc(pvecback, pba->bg_size*sizeof(double), ppt->error_message);
  }

  while (tau < tau_end && count < *size_sample) {

    /* Keep the original time grid and its first sample past the cutoff.
       The remaining interval is fully dynamical and its slope is unused. */
    if (tau > tau_fd) {
      tau_sample[count] = tau;
      slope_sample[count] = 0.;
      approx_sample[count] = _FALSE_;
      count++;
      break;
    }

    class_call_except(perturbations_qs_evaluate_smg(ppr, pba, ppt, k, tau, tau_fd,
                                                    pvecback, count == 0 ? inter_normal : inter_closeby,
                                                    &last_index, &mass2_qs, &mass2_qs_p, &rad2_qs,
                                                    &friction_qs, &slope_qs, &approx),
                      ppt->error_message, ppt->error_message, free(pvecback));

    tau_sample[count] = tau;
    slope_sample[count] = slope_qs;
    approx_sample[count] = approx;

    delta_tau = fabs(2.*mass2_qs/mass2_qs_p)/sqrt(ppr->n_min_qs_smg*ppr->n_max_qs_smg);
    delta_tau = MIN(delta_tau, (tau_end - tau_ini)/ppr->n_min_qs_smg);
    delta_tau = MAX(delta_tau, (tau_end - tau_ini)/ppr->n_max_qs_smg);

    tau += delta_tau;
    count += 1;

  }

  free(pvecback);
  *size_sample = count;

  return _SUCCESS_;

}


/**
 * Shorten the smg_qs approximation scheme to keep only
 * one element per approximation switch.
 *
 * @param tau_sample       Input: sample of conformal time
 * @param slope_sample     Input: sample of the slope of the oscillations
 * @param approx_sample    Input: sample of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_sample      Input: size of the sample
 * @param tau_array        Output: shortened array of conformal time
 * @param slope_array      Output: shortened array of the slope of the oscillations
 * @param approx_array     Output: shortened array of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_array       Output: size of the shortened array
 * @return the error status
 */
int shorten_first_qs_smg(
                         double * tau_sample,
                         double * slope_sample,
                         int * approx_sample,
                         int size_sample,
                         double * tau_array,
                         double * slope_array,
                         int * approx_array,
                         int *size_array,
                         double tau_end
                         ) {

  int i, j, count = 0;
  int last_switch = 0;
  int this_switch = 0;
  double slope_weighted;

  tau_array[0] = tau_sample[0];
  approx_array[0] = approx_sample[0];

  for (i = 1; i < size_sample; i++) {
    if (approx_sample[i] != approx_array[count]) {

      count += 1;
      // Shorten approximation scheme
      approx_array[count] = approx_sample[i];

      // Shorten time
      if (approx_array[count-1] < approx_array[count]) {
              this_switch = i;
      }
      else {
              this_switch = i-1;
      }
      tau_array[count] = tau_sample[this_switch];

      // Shorten slope
      slope_weighted = 0.;
      for (j = last_switch; j < this_switch; j++) {
              slope_weighted += slope_sample[j]*(tau_sample[j+1] - tau_sample[j]);
      }
      const double duration = tau_sample[this_switch] - tau_sample[last_switch];
      slope_array[count-1] = duration > 0. ? slope_weighted/duration : 0.;
      last_switch = this_switch;
    }
  }

  // Shorten slope last element
  slope_weighted = 0.;
  for (i = last_switch; i < size_sample-1; i++) {
    slope_weighted += slope_sample[i]*(tau_sample[i+1] - tau_sample[i]);
  }
  slope_array[count] = (slope_weighted + slope_sample[size_sample-1]*(tau_end - tau_sample[size_sample-1]))/(tau_end - tau_sample[last_switch]);

  *size_array = count + 1;

  return _SUCCESS_;

}


/**
 * For each time at which the qs_smg approximation scheme should change
 * FD->QS, delay the transition to take into account the damping of the
 * oscillations.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param tau_ini          Input: initial conformal time
 * @param tau_end          Input: final conformal time
 * @param tau_array        Input/Output: array of conformal time
 * @param slope_array      Input: array of the slope of the oscillations
 * @param approx_array     Input/Output: array of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_array       Input/Output: size of the array
 * @return the error status
 */
int correct_with_slope_qs_smg(
                              struct precision * ppr,
                              struct background * pba,
                              struct perturbations * ppt,
                              double tau_ini,
                              double tau_end,
                              double * tau_array,
                              double * slope_array,
                              int * approx_array,
                              int size_array
                              ) {

  for (int i = 1; i < size_array; i++) {
    if (approx_array[i-1] != 0 || approx_array[i] != 1)
      continue;

    /* Only decaying oscillations can settle into the QS solution. */
    const double slope = slope_array[i];
    if (!isfinite(slope) || slope <= 0.) {
      approx_array[i] = 0;
      continue;
    }

    double z_start, tau_final;
    const double next_tau = (i+1 < size_array) ? tau_array[i+1] : tau_end;
    class_call(background_z_of_tau(pba, tau_array[i], &z_start),
               pba->error_message, ppt->error_message);

    /* a_final = a_start * eps^(-1/slope). Check the bound in log space
       before taking the power or requesting a time beyond today. */
    const double eps = ppr->eps_s_qs_smg;
    if (!(eps > 0. && eps <= 1.) || -log(eps) >= slope*log1p(z_start)) {
      approx_array[i] = 0;
      continue;
    }

    const double z_final = (1. + z_start)*pow(eps, 1./slope) - 1.;
    if (z_final <= 0.) {
      approx_array[i] = 0;
      continue;
    }
    class_call(background_tau_of_z(pba, z_final, &tau_final),
               pba->error_message, ppt->error_message);

    if (tau_final < next_tau)
      tau_array[i] = MAX(tau_array[i], tau_final);
    else
      approx_array[i] = 0;
  }

  return _SUCCESS_;

}


/**
 * Shorten the smg_qs approximation scheme to keep only
 * one element per approximation switch.
 * This is done after correcting with the slope.
 *
 * @param tau_array        Input: array of conformal time
 * @param approx_array     Input: array of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_array       Input: size of the array
 * @param tau_scheme       Output: shortened scheme of conformal time
 * @param approx_scheme    Output: shortened scheme of the approximation status qs_smg (0->FD, 1->QS)
 * @param size_scheme      Output: size of the shortened scheme
 * @return the error status
 */
int shorten_second_qs_smg(
                          double * tau_array,
                          int * approx_array,
                          int size_array,
                          double * tau_scheme,
                          int * approx_scheme,
                          int *size_scheme
                          ) {

  tau_scheme[0] = tau_array[0];
  approx_scheme[0] = approx_array[0];
  int i, j = 0;

  for (i = 0; i < size_array; i++) {
    if (approx_array[i] != approx_scheme[j]) {
      j += 1;
      approx_scheme[j] = approx_array[i];
      tau_scheme[j] = tau_array[i];
    }
  }

  *size_scheme = j + 1;

  return _SUCCESS_;

}


/**
 * Fit the qs_smg scheme obtained with the implemented one.
 *
 * @param tau_end          Input: final conformal time
 * @param approx_scheme    Input: scheme of the approximation status qs_smg (0->FD, 1->QS)
 * @param tau_scheme       Input: scheme of conformal time
 * @param size_scheme      Input: size of the scheme
 * @param tau_scheme       Output: times at which qs_smg changes status
 * @return the error status
 */
int fit_real_scheme_qs_smg(
                           double tau_end,
                           int * approx_scheme,
                           double * tau_scheme,
                           int size_scheme,
                           double * tau_export
                           ) {

  /* Definition of local variables */
  int implemented_scheme[] = _VALUES_QS_SMG_FLAGS_;
  int size_implemented_scheme = sizeof(implemented_scheme)/sizeof(int);

  int i, j;
  int start_position = 0;
  short scheme_fits = _FALSE_;

  //   // DEBUG: print the implemented scheme
  //   int count;
  //   printf("1 - Implemented scheme = {");
  //   for (count = 0; count < size_implemented_scheme; count++) {
  //     printf("%d", implemented_scheme[count]);
  //     if (count < size_implemented_scheme - 1) {
  //       printf(", ");
  //     }
  //   }
  //   printf("}\n");
  //   // DEBUG: print the real scheme
  //   printf("2 - Real scheme        = {");
  //   for (count = 0; count < size_scheme; count++) {
  //     printf("%d", approx_scheme[count]);
  //     if (count < size_scheme - 1) {
  //       printf(", ");
  //     }
  //   }
  //   printf("}\n");

  while (scheme_fits == _FALSE_) {

    /* Check if the real approximation scheme fits the implemented one */
    for (i = 0; i < size_implemented_scheme - size_scheme + 1; i++) {
      j = 0;
      while (j < size_scheme - 1) {
        if (approx_scheme[j] == implemented_scheme[i + j]) {
          j += 1;
        }
        else {
          break;
        }
      }
      if ((j == size_scheme - 1) && (approx_scheme[j] == implemented_scheme[i + j])) {
        start_position = i;
        scheme_fits = _TRUE_;
        break;
      }
    }

    /* Shorten the real approximation scheme */
    if (scheme_fits == _FALSE_) {
            if ((approx_scheme[size_scheme - 2]==0) && (approx_scheme[size_scheme - 1]==1)) {
                    size_scheme += -1;
            }
            else if ((approx_scheme[size_scheme - 3]==0) && (approx_scheme[size_scheme - 2]==1) && (approx_scheme[size_scheme - 1]==0)) {
                    size_scheme += -2;
            }
    }
  }

  /* Generate the vector of times at which the approximation switches */
  for (i = 0; i < size_implemented_scheme; i++) {
    tau_export[i] = -1.;
  }

  for (i = 0; i < size_scheme; i++) {
    tau_export[start_position + i] = tau_scheme[i];
  }

  for (i = start_position + size_scheme; i < size_implemented_scheme; i++) {
    tau_export[i] = tau_end + 1.; // The +1 is here to make the final elements larger than everything else
  }

  //   // DEBUG: print the fitted scheme
  //   printf("3 - Fitted scheme      = {");
  //   for (count = 0; count < size_scheme; count++) {
  //     printf("%d", approx_scheme[count]);
  //     if (count < size_scheme - 1) {
  //       printf(", ");
  //     }
  //   }
  //   printf("}\n");
  //   // DEBUG: print the real tau switches
  //   printf("4 - Real tau           = {");
  //   for (count = 0; count < size_scheme; count++) {
  //     printf("%.1e", tau_scheme[count]);
  //     if (count < size_scheme - 1) {
  //       printf(", ");
  //     }
  //   }
  //   printf("}\n");
  //   // DEBUG: print the tau switches after the fitting
  //   printf("5 - Fitted tau         = {");
  //   for (count = 0; count < size_implemented_scheme; count++) {
  //     printf("%.1e", tau_export[count]);
  //     if (count < size_implemented_scheme - 1) {
  //       printf(", ");
  //     }
  //   }
  //   printf("}\n");

  return _SUCCESS_;

}


/* External-field attractor in V_x. The radiation constraints have already
 * been used to eliminate the metric sources, so the homogeneous coefficients
 * are not simply -A11/D and -A12/D. Use the same equation for the early
 * tachyon test and for all adiabatic and isocurvature amplitudes. */
static void external_field_coefficients_smg(
    const struct background *pba, const double *bg, double ic_regulator_smg,
    double *friction_out, double *mass_out, double *A1_out) {
  const double H = bg[pba->index_bg_H];
  const double Omx = bg[pba->index_bg_rho_smg]/(H*H);
  const double wx = bg[pba->index_bg_p_smg]/bg[pba->index_bg_rho_smg];
  const double M2 = bg[pba->index_bg_M2_smg];
  const double kin = bg[pba->index_bg_kineticity_smg];
  const double bra = bg[pba->index_bg_braiding_smg];
  const double Dd = bg[pba->index_bg_kinetic_D_smg];
  const double cs2num = bg[pba->index_bg_cs2num_smg];
  /* Preserve the Horndeski projection of the original ICs even for GLPV. */
  const double A1 = bg[pba->index_bg_A1_smg] + 3.*bra*(
      bg[pba->index_bg_beyond_horndeski_smg]*(1.+bg[pba->index_bg_M2_running_smg])
      + bg[pba->index_bg_beyond_horndeski_prime_smg]/(bg[pba->index_bg_a]*H));
  const double A4 = bg[pba->index_bg_A4_smg];
  const double A6 = bg[pba->index_bg_A6_smg];
  const double A9 = bg[pba->index_bg_A9_smg];
  const double friction = (bra-2.)*bg[pba->index_bg_A11_smg] - 4.*A9*bg[pba->index_bg_A14_smg];
  const double mass = (2.-bra)*bg[pba->index_bg_A12_smg] + 4.*A9*bg[pba->index_bg_A16_smg];

  double reg_rescaled = ic_regulator_smg*(fabs(bra)+fabs(kin)+fabs(A1)); //rescale the regulator to be proportional to the alphas

  double den1 = (2.*(-2 + bra)*(kin + A1));
  if(reg_rescaled>0 && (fabs(den1)<reg_rescaled)) {
    den1 = copysign(reg_rescaled,den1);
  }

  double B1_smg = (bra/Dd)*(bra/den1)*((-6 + kin)*A1 + A4);
  B1_smg +=  (3*pow(bra,3))*(A1/Dd)/den1;
  B1_smg += 2*(cs2num/Dd)*(3*bra*kin + pow(kin,2) - A4)/(2.*(-2. + bra)*(kin + A1));
  B1_smg += 2*(2*A9*A4/Dd + (kin/Dd)*(A1*(2.*A9) - friction) - A1/Dd*friction)/den1;
  B1_smg -= 2*(bra/Dd)*((kin*A1/(kin + A1) - 3*A1*(2.*A9)/(kin + A1) + A4/(kin + A1))/(2.*(-2 + bra)));

  double den2 = (4.*(-2 + bra)*M2*(kin + A1));
  if(reg_rescaled>0 && (fabs(den2)<reg_rescaled)) {
    den2 = copysign(reg_rescaled,den2);
  }

  double B2_smg =  8*M2*(A9*A6/Dd + kin*mass/2./Dd);
  B2_smg += 4*(A1/Dd)*(M2*mass + (2.*A9)*(12 - 12*Omx + M2*(-12 + kin + Omx*(3 - 9*wx))));
  B2_smg += 2*(bra/Dd)*bra*(M2*A6 + A1*(12 - 12*Omx + M2*(-30 + kin + 6*Omx*(1 - 3*wx))));
  B2_smg += 3*pow(bra,3)*M2*(A1/Dd)*(6 + Omx*(-1 + 3*wx));
  B2_smg += 2*(cs2num/Dd)*(2*M2*pow(kin,2) - 2*M2*A6 + 3*kin*(8 - 8*Omx + M2*(-8 + Omx*(2 - 6*wx) + bra*(6 + Omx*(-1 + 3*wx)))));
  B2_smg -= 2*(bra/Dd)*(2*M2*A6 + A1*(24 - 24*Omx + M2*(2*kin - 3*(8 + 2*Omx*(-1 + 3*wx) + (2.*A9)*(6 + Omx*(-1 + 3*wx))))));
  B2_smg /= den2;

  *friction_out = B1_smg;
  *mass_out = B2_smg;
  *A1_out = A1;
}

/* For h proportional to tau^n, the particular solution scales as tau^(n+1).
 * The source normalisation here assumes a metric amplitude of 1/2. */
static double calc_extfld_ampl_smg(const struct background *pba, const double *bg,
                                   int nexpo, double ic_regulator_smg) {
  double B1_smg, B2_smg, A1;
  external_field_coefficients_smg(pba, bg, ic_regulator_smg, &B1_smg, &B2_smg, &A1);
  const double kin = bg[pba->index_bg_kineticity_smg];
  const double bra = bg[pba->index_bg_braiding_smg];
  const double Dd = bg[pba->index_bg_kinetic_D_smg];
  const double cs2num = bg[pba->index_bg_cs2num_smg];
  const double Omx = bg[pba->index_bg_rho_smg]/pow(bg[pba->index_bg_H],2);
  const double A2 = bg[pba->index_bg_A2_smg];
  const double A9 = bg[pba->index_bg_A9_smg];
  double den3 = ((2. * Omx)*(kin + A1));
  double reg_rescaled = ic_regulator_smg*(fabs(bra)+fabs(kin)+fabs(A1))*Omx;
  if(reg_rescaled>0 && (fabs(den3)<reg_rescaled)) {
    den3 = copysign(reg_rescaled,den3);
  }
  double B3num_smg = ((-(((-2. + bra) * bra + 4 * A9) *
  ((-2. + bra) * A1 - 2 * A2 + 2 * Dd * (-1. + nexpo))) +
  cs2num * (-2 * (-2. + bra) * kin - 4 * A2 + 4 * Dd * (-1. + nexpo))) *
  nexpo) / den3;

  double B3denom_smg = 4*(Dd/Omx)*(-2 + bra);

  double B3_smg = B3num_smg/B3denom_smg;

  reg_rescaled = ic_regulator_smg*(fabs(B1_smg)+fabs(B2_smg));
  double den4 = B1_smg + B2_smg + nexpo + B1_smg*nexpo + pow(nexpo,2);

  if(reg_rescaled>0 && (fabs(den4)<reg_rescaled)) {
    den4 = copysign(reg_rescaled,den4);
  }

  return -B3_smg/den4;
}

/* Superhorizon external-field solution in the delta_phi basis.
 * In radiation domination h ~ tau^n, Hc = aH ~ 1/tau. Write u = delta_phi,
 * v = u'/Hc. At leading order the 00 and trace equations give
 *   P + (1+alpha_H) E = (2-alpha_B) n h/2 + 2 C14 v + 2 C16 u
 *   -K P + C1 E = n [D(n-1)-C2] h + C4 v + C6 u
 * with P = 9 delta_p/(M2 H^2), E = 2 k^2 eta/Hc^2 and K,D in field units.
 * Eliminate (B P - C10 E)/2 in the scalar equation. No division by phi'. */
struct field_ic_smg {
  double friction, mass, source;
};

static int field_ic_coefficients_smg(const struct background *pba, const double *bg,
                                     int n, struct field_ic_smg *ic, ErrorMsg error) {
  const double K = bg[pba->index_bg_kineticity_over_phiphi_smg];
  const double D = bg[pba->index_bg_kinetic_D_over_phiphi_smg];
  const double B = bg[pba->index_bg_braiding_over_phi_smg];
  const double bra = bg[pba->index_bg_braiding_smg];
  const double F = 1. + bg[pba->index_bg_beyond_horndeski_smg];
  const double C1 = bg[pba->index_bg_C1_smg];
  const double C10 = bg[pba->index_bg_C10_smg];
  const double det = C1 + F*K;
  class_test(det == 0. || D == 0., error,
             "Singular delta_phi attractor at a=%g (D=%g, determinant=%g).",
             bg[pba->index_bg_a], D, det);
  const double energy = (B*C1 - C10*K)/(2.*det);
  const double trace = -(B*F + C10)/(2.*det);
  ic->friction = -(bg[pba->index_bg_C11_smg] + 2.*energy*bg[pba->index_bg_C14_smg]
                   + trace*bg[pba->index_bg_C4_smg])/D;
  ic->mass = -(bg[pba->index_bg_C12_smg] + 2.*energy*bg[pba->index_bg_C16_smg]
               + trace*bg[pba->index_bg_C6_smg])/D;
  ic->source = n*(-bg[pba->index_bg_C9_smg] + energy*(2.-bra)/2.
                  + trace*(D*(n-1.) - bg[pba->index_bg_C2_smg]))/D;
  class_test(!isfinite(ic->source) || !isfinite(ic->friction) || !isfinite(ic->mass),
             error, "Non-finite delta_phi attractor coefficients at a=%g.", bg[pba->index_bg_a]);
  return _SUCCESS_;
}

/* Estimate the local time dependence of the driving term from the two
 * bracketing background rows. The source need not scale as tau in field
 * units (e.g. it scales as tau^4 for a thawing canonical field). */
static int field_ic_source_smg(const struct background *pba, const double *bg, int n,
                               struct field_ic_smg *ic, double *slope, double *deriv,
                               ErrorMsg error) {
  const double loga = log(bg[pba->index_bg_a]);
  int lo = 0, hi = pba->bt_size-1;
  while (hi-lo > 1) {
    int mid = lo + (hi-lo)/2;
    if (pba->loga_table[mid] <= loga) lo = mid;
    else hi = mid;
  }
  struct field_ic_smg left, right;
  class_call(field_ic_coefficients_smg(pba, bg, n, ic, error), error, error);
  class_call(field_ic_coefficients_smg(pba, pba->background_table + lo*pba->bg_size, n, &left, error), error, error);
  class_call(field_ic_coefficients_smg(pba, pba->background_table + hi*pba->bg_size, n, &right, error), error, error);
  const double step = pba->loga_table[hi]-pba->loga_table[lo];
  *deriv = (right.source-left.source)/step;
  *slope = (left.source != 0. && right.source != 0. && signbit(left.source)==signbit(right.source))
    ? (log(fabs(right.source))-log(fabs(left.source)))/step : NAN;
  return _SUCCESS_;
}

static int set_external_field_ic_smg(struct precision *ppr, struct background *pba,
                                     struct perturbations *ppt, struct perturbations_workspace *ppw,
                                     double tau, int n, double h, int add) {
  const double *bg = ppw->pvecback;
  const double Hc = bg[pba->index_bg_a]*bg[pba->index_bg_H];
  double u, up;
  if (ppt->use_pert_var_deltaphi_smg) {
    struct field_ic_smg ic;
    double slope, deriv;
    class_call(field_ic_source_smg(pba, bg, n, &ic, &slope, &deriv, ppt->error_message),
               ppt->error_message, ppt->error_message);
    /* At a source zero use S(a) = S0 + dS/dln(a) (a/a0-1), rather
     * than a singular logarithmic derivative. Solve each power separately. */
    const int linear = !isfinite(slope);
    u = up = 0.;
    for (int j=0; j <= linear; ++j) {
      const double q = n + (linear ? j : slope);
      const double source = linear ? (j ? deriv : ic.source-deriv) : ic.source;
      if (source == 0.) continue;
      double den = q*(q-1.+ic.friction) + ic.mass;
      const double floor = ppr->pert_ic_regulator_smg*(fabs(ic.friction)+fabs(ic.mass));
      if (fabs(den) < floor) den = copysign(floor,den);
      class_test(den == 0., ppt->error_message, "Resonant delta_phi attractor for n=%d.", n);
      const double term = h*source/den;
      u += term;
      up += Hc*q*term;
    }
  }
  else {
    u = 2.*h*tau*calc_extfld_ampl_smg(pba, bg, n, ppr->pert_ic_regulator_smg);
    up = (n+1)*Hc*u;
  }
  const int ix = ppw->pv->index_pt_x_smg;
  const int ip = ppw->pv->index_pt_x_prime_smg;
  ppw->pv->y[ix] = u + (add ? ppw->pv->y[ix] : 0.);
  ppw->pv->y[ip] = up + (add ? ppw->pv->y[ip] : 0.);
  return _SUCCESS_;
}

/**
 * Adiabatic initial conditions.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param ptr_eta          Input: curvature eta
 * @param ptr_delta_ur     Input: density neutrinos
 * @param ptr_theta_ur     Input: velocity neutrinos
 * @param ptr_shear_ur     Input: shear neutrinos
 * @param ptr_l3_ur        Input: l3 massless neutrinos
 * @param ptr_delta_dr     Input: density decaying radiation
 * @param tau              Input: conformal time
 * @param k                Input: k mode
 * @param fracnu           Input: neutrino to radiation fraction
 * @param om               Input: matter to radiation fraction
 * @param rho_r            Input: background radiation density
 * @return the error status
 */
int perturbations_adiabatic_ic_smg(
                                   struct precision * ppr,
                                   struct background * pba,
                                   struct perturbations * ppt,
                                   struct perturbations_workspace * ppw,
                                   double * ptr_eta,
                                   double * ptr_delta_ur,
                                   double * ptr_theta_ur,
                                   double * ptr_shear_ur,
                                   double * ptr_l3_ur,
                                   double * ptr_delta_dr,
                                   double tau,
                                   double k,
                                   double fracnu,
                                   double om,
                                   double rho_r
                                   ) {

  double eta = *ptr_eta;
  double delta_ur = *ptr_delta_ur;
  double theta_ur = *ptr_theta_ur;
  double shear_ur = *ptr_shear_ur;
  double l3_ur = *ptr_l3_ur;
  double delta_dr = *ptr_delta_dr;

  /* (k tau)^2, (k tau)^3 */
  double ktau_two=k*k*tau*tau;
  double ktau_three=k*tau*ktau_two;

  double s2_squared = 1.-3.*pba->K/k/k;

  double a,a_prime_over_a;

  double dt=0., Omx=0., wx=0., kin=0., bra=0., bra_p=0., ten=0., run=0., M2=0.,DelM2=0.;
  double cs2num=0., cs2num_p=0.;
  double amplitude;
  double rho_smg=0., rho_tot=0., p_tot=0., p_smg=0., H=0.,Hprime=0;
  double g1=0., g2=0., g3=0.;
  double x_smg=0.,xp_smg=0.,delta_rho_r=0.;

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  H = ppw->pvecback[pba->index_bg_H];
  Hprime = ppw->pvecback[pba->index_bg_H_prime];
  a = ppw->pvecback[pba->index_bg_a];
  a_prime_over_a = a*H;
  rho_tot = ppw->pvecback[pba->index_bg_rho_tot_wo_smg];
  p_tot = ppw->pvecback[pba->index_bg_p_tot_wo_smg];

  // Read in the initial values of all background params: alphas, Omx, w

  //perturbation to time variable

  dt = -1/(4.*ppw->pvecback[pba->index_bg_H])*ppw->pv->y[ppw->pv->index_pt_delta_g];


  rho_smg = ppw->pvecback[pba->index_bg_rho_smg];
  p_smg = ppw->pvecback[pba->index_bg_p_smg];

  wx = p_smg/rho_smg;
  Omx = rho_smg/pow(H,2);
  kin = ppw->pvecback[pba->index_bg_kineticity_smg];
  bra = ppw->pvecback[pba->index_bg_braiding_smg];
  bra_p = ppw->pvecback[pba->index_bg_braiding_prime_smg];
  run = ppw->pvecback[pba->index_bg_M2_running_smg];
  ten = ppw->pvecback[pba->index_bg_tensor_excess_smg];
  cs2num = ppw->pvecback[pba->index_bg_cs2num_smg];
  cs2num_p = ppw->pvecback[pba->index_bg_cs2num_prime_smg];
  M2 = ppw->pvecback[pba->index_bg_M2_smg];
  DelM2 = ppw->pvecback[pba->index_bg_delta_M2_smg];//M2-1


  /* NOTE: initial conditions are computed for EFT Horndeski. Beyond horndeski and background scalar field oscillations could be added */

  if (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0) {

    /* Initial conditions for the *dynamical* scalar field in the adiabatic mode
    * 1) gravitating_attr: Self-consistent Gravitating Attractor
    *    We allow the scalar to contribute the gravitational field during RD (can happen if Omx or alphas large at early times)
    *    and solve radiation-scalar system together.
    *    We make the assumption that  wx=1/3 and OmX is constant and constant alphas.
    *    Parameters smaller c.f. others can change in time.
    *    Scalar field can give rise to mode faster than standard adiabatic, which we test for and reject.
    *    Note that the scalar affects the gravitational potentials here,
    *    so we recompute eta and the velocities of the UR matter
    *
    * 2) Single clock
      * x_smg = delta_phi/phi_dot
    * phi(t,x) = phi(tau+delta tau(x))
    * This leads to very simple expressions:
    * x_smg = delta tau = delta_cdm/a_prime_over_a and x_prime_smg = 0
    *
    * 3) kineticity only IC: x_smg = (k tau)^2
    * from x_smg'' = 2 (a H)^2 x_smg
    *
    * 4) zero IC: x_smg = 0, x_smg'= 0. Good for checking the relevance of ICs.
    *
    * 5) ext_field_attr: External-field Attractor
    *    This assumes that OmX and all the alphas are small initially,
    *    so we are allowed arbitrary w. The scalar does not influence
    *    the gravitational potentials early on (i.e. evolves in an external field), so we only need to set the
    *    initial condition for x_smg but not the other fields.
    *    Appropriate for usual MG with no contribution at early times.
    */

    if (ppt->pert_initial_conditions_smg == gravitating_attr) {
      /*  ICs in case of large alphas in RD, when the scalar field affects the gravitational field.
       *  Exact for constant alpha models. We are allowed large Omx provided w=1/3 (tracker).
       *  In principle, can use for general alpha/Omx, but the expressions miss contributions from w!=1/3,
       *  so the amplitude will be somewhat off.
       *  Large alphas => large fifth forces, which can backreact on gravitiational potential.
       *  General soluton has

               h = (k tau)^(2+dnh);  x_smg = amplitude * (k tau)^2 tau^dnv

       *  If run=0, there is a solution with dnh = dnv = 0, but there may be faster-growing modes,
       *  which will end up dominating and do not conserve curvature superhorizon.
       *  We have already checked for their presence at some fiducial z_ref (line ~210) and failed
       *  if this is the case.
       *
       *  If we have got this far, then we let perturbations run, since any instability would
       *  have apeared as a rusult of evolving alphas after the z_ref test above.
       *  We recompute the power law in case the values of alphas have changed.
       *
       *  If run!=0, no conservation of zeta (at best approximate) or polynomial attractor.
       *  For small enough run, dnh!=dnv!=0 and we can find an approximate solution.
       *  Note that zeta is not conserved when Planck mass evolves!
       */

        //  Calculate the coefficients of polynomial for exponent of the h and x_smg evolution:
        //  These parts are common to the coefficients coming from both the x_smg and h equations.

        // Note: The denominators in the expressions below can be zero. We try to trap this and regulate.
        // We assume that M*^2>0 and D>0 which are tested for in the background routine.
        // Doing this gives wrong ICs, but it's better than segmentation faults.

        // declare additional vars for grac attr initial conditions
        double A_x_smg, A_v_nu_smg, A_sigma_nu_smg, A1_eta_smg, A2_eta_smg;
        double n_nosource_smg, n_fastest_smg, dnv, dnh, dn, eps_smg;
        double c0, c1, c2, c3, c0hp, c1hp, c2hp, c0vp, c1vp, c2vp;
        double sols[3];
        double den1,den2, ic_regulator_smg;
        int    complex,i;

        ic_regulator_smg =  ppr->pert_ic_regulator_smg; //read in the minimum size that will get regulated
        ic_regulator_smg *= fabs(kin)+fabs(bra)+fabs(ten); //scale it to be proportional to the alphas

        c3  =   1.;

        c2  =   5. + 2.*run;

        den1 = (3*bra*ten + kin*(2 + ten));
        if(ic_regulator_smg>0 && (fabs(den1)<ic_regulator_smg)){
          den1 = copysign(ic_regulator_smg,den1);
        }

        c1  =   (9*pow(bra,3)*pow(1 + DelM2,2)*(6 + 5*run)*ten + 3*pow(bra,2)*(1 + DelM2)*(-12*(-1 + Omx)*(-3 + run)*ten +
                (1 + DelM2)*kin*(6 + 5*run)*(2 + ten)) + 6*bra*(-24*(-1 + Omx)*(DelM2 + Omx)*ten + (1 + DelM2)*kin*
                (12*(-1 + Omx) + (-2 + 6*DelM2 + 8*Omx + 5*(1 + DelM2)*run)*ten)) + 2*kin*((1 + DelM2)*kin*
                (2*(2 + 3*DelM2 + Omx) + 5*(1 + DelM2)*run)*(2 + ten) - 12*(-1 + Omx)*((1 + DelM2)*run*ten + 2*(DelM2 + Omx)
                *(2 + ten))))/ (pow(1 + DelM2,2)*(3*pow(bra,2) + 2*kin)*den1);

        c0  =   (24*(-1 + Omx)*run*(4*kin*Omx - 3*pow(bra,2)*(-2 + ten) - DelM2*(3*pow(bra,2) + 2*kin)*(-2 + ten) +
                2*kin*(-2 + Omx)*ten + 6*bra*(-1 + Omx)*ten))/(pow(1 + DelM2,2)*(3*pow(bra,2) + 2*kin)*den1);


        // When run!=0, h and x_smg do not evolve with the same power law. There are O(run) differences to the
        // coefficients when the smg + radiation system at k->0 is expressed purely as an ODE for x_smg vs the ODE for h.
        // The corrections to the above are below.

        den2 =   ((-6*bra*(1 + DelM2) + pow(bra,2)*(1 + DelM2) + 8*(DelM2 + Omx))*(4*(DelM2 + Omx) - 2*(2 + DelM2 - Omx)*ten +
                bra*(1 + DelM2)*(1 + ten)));
        if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
        }

        c2vp  = (2*(-1 + Omx)*run*(32*(DelM2 + Omx) + 16*(-1 + Omx)*ten + pow(bra,2)*(1 + DelM2)*(2 + ten) - 2*bra*(1 + DelM2)*(4 + ten)))/
                den2;

        c1vp  = (2*(-1 + Omx)*run*(3*pow(bra,3)*pow(1 + DelM2,2)*ten*(14 + 9*ten) + 16*(-6*(DelM2 + Omx)*ten*(-2*(DelM2 + Omx) +
                (2 + DelM2 - Omx)*ten) + (1 + DelM2)*kin*(2 + ten)*(6*(DelM2 + Omx) + (-1 + 2*DelM2 + 3*Omx)*ten)) -
                2*bra*(1 + DelM2)*(kin*(2 + ten)*(4*(7 + 6*DelM2 - Omx) + (17 + 15*DelM2 - 2*Omx)*ten) - 12*ten*(8*(DelM2 + Omx) +
                (4 + 9*DelM2 + 5*Omx)*ten)) + pow(bra,2)*(1 + DelM2)*(-6*ten*(34 + 26*DelM2 - 8*Omx + (27 + 23*DelM2 - 4*Omx)*ten) +
                (1 + DelM2)*kin*(24 + 26*ten + 7*pow(ten,2)))))/(den1*den2);

        den2  = (bra + 4*Omx - 4*ten + bra*ten + 2*Omx*ten + DelM2*(4 + bra - 2*ten + bra*ten));
        if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
        }
        c0vp  = (4*(-1 + Omx)*(3*pow(bra,2) + 8*kin - bra*kin + DelM2*(3*pow(bra,2) - bra*(-12 + kin) + 8*kin) + 12*bra*Omx)*run*
                (-6*(-2 + ten)*ten + kin*(2 + 3*ten + pow(ten,2)) + 3*bra*(-4 + ten + 2*pow(ten,2))))/((1 + DelM2)*(3*pow(bra,2) + 2*kin)*
                den1*den2);

        den2  = 4.*(9.*bra*(1. + DelM2) + (1. + DelM2)*kin - 12.*(DelM2 + Omx))*(3.*pow(bra,2.)*
                (1. + DelM2) + 2.*kin*(DelM2 + Omx))*(-6.*(DelM2 + Omx)*(-2. + ten) + 9.*bra*(1. + DelM2)*(-1. + ten) + 2.*(1. + DelM2)*
                kin*(1. + ten));
        if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
        }

        c2hp  =  ((-1. + Omx)*run*(27.*pow(bra,4)*pow(1. + DelM2,2.)*ten*(432. - 373.*ten + 6.*pow(ten,2.)) + 9.*pow(bra,3.)*(1. + DelM2)*
                (864.*(DelM2 + Omx)*(-2. + ten)*ten + (1. + DelM2)*kin*(864. - 698.*ten - 329.*pow(ten,2.) + 6.*pow(ten,3.))) -
                3.*pow(bra,2.)*(1. + DelM2)*kin*(3456.*(DelM2 + Omx) - 4320.*(DelM2 + Omx)*ten + 6.*(1. + 446.*DelM2 + 445.*Omx)*
                pow(ten,2.) - 36.*(DelM2 + Omx)*pow(ten,3.) + (1. + DelM2)*kin*(768. + 227.*ten - 259.*pow(ten,2.) + 12.*pow(ten,3.))) -
                2.*pow(kin,2.)*(-6.*(DelM2 + Omx)*(-768.*(DelM2 + Omx) + (-1. + 191.*DelM2 + 192.*Omx)*pow(ten,2.)) + pow(1. + DelM2,2.)*
                pow(kin,2.)*(-14. - 19.*ten - 4.*pow(ten,2.) + pow(ten,3.)) - (1. + DelM2)*kin*(-384.*(DelM2 + Omx) +
                (1. - 851.*DelM2 - 852.*Omx)*ten + (1. - 317.*DelM2 - 318.*Omx)*pow(ten,2.) + 6.*(DelM2 + Omx)*pow(ten,3.))) -
                6.*bra*kin*(-1152.*pow(DelM2 + Omx,2.)*(-2. + ten)*ten + pow(1. + DelM2,2.)*pow(kin,2.)*(-32. - 99.*ten - 40.*pow(ten,2.) +
                3.*pow(ten,3.)) - (1. + DelM2)*kin*(1440.*(DelM2 + Omx) - 2.*(1. + 325.*DelM2 + 324.*Omx)*ten + (1. - 905.*DelM2 - 906.*Omx)*
                pow(ten,2.) + 12.*(DelM2 + Omx)*pow(ten,3.)))))/(den2*den1);

        c1hp  = ((-1 + Omx)*run*(135*pow(bra,4)*pow(1 + DelM2,3)*ten*(288 - 229*ten + 6*pow(ten,2)) + 9*pow(bra,3)*
                pow(1 + DelM2,2)*(2880*(DelM2 + Omx)*(-2 + ten)*ten + (1 + DelM2)*kin*(3744 - 1780*ten - 1855*pow(ten,2) +
                66*pow(ten,3))) + 2*kin*(3456*pow(DelM2 + Omx,3)*(-2 + ten)*ten + 6*(1 + DelM2)*kin*(DelM2 + Omx)*(-2112*(DelM2 + Omx) -
                4*(1 + 25*DelM2 + 24*Omx)*ten + 3*(-1 + 95*DelM2 + 96*Omx)*pow(ten,2)) - pow(1 + DelM2,3)*pow(kin,3)*
                (-14 - 19*ten - 4*pow(ten,2) + pow(ten,3)) + pow(1 + DelM2,2)*pow(kin,2)*(-528*(DelM2 + Omx) +
                (1 - 1523*DelM2 - 1524*Omx)*ten + (1 - 545*DelM2 - 546*Omx)*pow(ten,2) + 18*(DelM2 + Omx)*pow(ten,3))) +
                3*pow(bra,2)*pow(1 + DelM2,2)*kin*((1 + DelM2)*kin*(-1296 - 2087*ten - 449*pow(ten,2) + 36*pow(ten,3)) +
                6*(-3072*(DelM2 + Omx) + 1532*(DelM2 + Omx)*ten + (-5 + 28*DelM2 + 33*Omx)*pow(ten,2) + 18*(DelM2 + Omx)*pow(ten,3))) -
                6*bra*(1 + DelM2)*kin*(576*pow(DelM2 + Omx,2)*(-4 + 5*ten) + pow(1 + DelM2,2)*pow(kin,2)*(-4 - 61*ten - 32*pow(ten,2) +
                pow(ten,3)) - (1 + DelM2)*kin*(3552*(DelM2 + Omx) - 4*(1 + 121*DelM2 + 120*Omx)*ten - (1 + 1279*DelM2 + 1278*Omx)*
                pow(ten,2) + 36*(DelM2 + Omx)*pow(ten,3)))))/(den2*(1 + DelM2)*den1);

        den2  = (9*bra*(-1 + ten) + 2*(kin + 6*Omx + kin*ten - 3*Omx*ten) + DelM2*(9*bra*(-1 + ten) +
                2*(6 + kin - 3*ten + kin*ten)));
        if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
        }

        c0hp  =  -((-1 + Omx)*run*(9*pow(bra,3)*(-288 + 98*ten + 119*pow(ten,2) + 6*pow(ten,3)) + 6*bra*(288*Omx*(-2 + ten)*
                ten + pow(kin,2)*(16 + 85*ten + 48*pow(ten,2) + 3*pow(ten,3)) + kin*(288*Omx + (314 - 216*Omx)*ten -
                (163 + 246*Omx)*pow(ten,2) - 12*(-1 + Omx)*pow(ten,3))) + 3*pow(bra,2)*(kin*(-480 + 335*ten + 383*pow(ten,2) +
                18*pow(ten,3)) - 6*(-192*Omx + 48*(-3 + Omx)*ten + (85 + 83*Omx)*pow(ten,2) + 6*(-1 + Omx)*pow(ten,3))) +
                2*kin*(6*ten*(-192*Omx + (-1 + 97*Omx)*ten) + pow(kin,2)*(18 + 29*ten + 12*pow(ten,2) + pow(ten,3)) -
                kin*(192*Omx + (-107 + 300*Omx)*ten + (31 + 114*Omx)*pow(ten,2) + 6*(-1 + Omx)*pow(ten,3))) +
                DelM2*(9*pow(bra,3)*(-288 + 98*ten + 119*pow(ten,2) + 6*pow(ten,3)) + 2*kin*(576*(-2 + ten)*ten -
                kin*(192 + 193*ten + 145*pow(ten,2)) + pow(kin,2)*(18 + 29*ten + 12*pow(ten,2) + pow(ten,3))) +
                6*bra*(288*(-2 + ten)*ten + kin*(288 + 98*ten - 409*pow(ten,2)) + pow(kin,2)*(16 + 85*ten +
                48*pow(ten,2) + 3*pow(ten,3))) + 3*pow(bra,2)*(-144*(-8 - 4*ten + 7*pow(ten,2)) + kin*(-480 + 335*ten +
                383*pow(ten,2) + 18*pow(ten,3))))))/(2.*(1 + DelM2)*(3*pow(bra,2) + 2*kin)*den1*den2);


        // Solve cubic to find exponents for h and x_smg. Find mode closest to adiabatic.
        // Ignore any new faster modes, since they will have appeared at some point since
        // the inital test and therefore we should accept the slow leakage into them
        // as part of the actual solution.

        rf_solve_poly_3(c3,c2+c2hp,c1+c1hp,c0+c0hp,sols,&complex);

        dnh = sols[0];    //want closest to zero
        for (i=0; i<3;i+=1){
          if (fabs(sols[i]) < fabs(dnh)){
            dnh = sols[i];
          }
        }

        rf_solve_poly_3(c3,c2+c2vp,c1+c1vp,c0+c0vp,sols,&complex);

        dnv = sols[0];    //want closest to zero
        for (i=0; i<3;i+=1){
          if (fabs(sols[i]) < fabs(dnv)){
            dnv = sols[i];
          }
        }


      if (ppt->perturbations_verbose > 6)
          printf("Mode k=%e: ICs: grows with tau^3+nv with approx. nv=%f, while h -- with nh=%f at a=%e. dM=%f\n",k,dnv,dnh,a,DelM2);

      // Now we can set the initial ratio of amplitudes for x_smg and h.The expression is left with dnh/dnv terms implicit.

      //  The amplitude of x_smg and other field seems to be better approximated by using a weighed average
      //  between dnh and dnv, instead of the initial estimate. Store the dnv in dn for setting V_prime.
      //  Note that this is totally empirical.

      dn=dnv;
      dnv=(2*dnv+3*dnh)/5.;

      den2 = (2.*(3*pow(bra,3)*(2*(2 + run)*
                    (3 + 2*run - 3*ten) + pow(dnv,3)*(2 + ten) + pow(dnv,2)*(16 + 7*ten + run*(3 + ten)) +
                    dnv*(36 + pow(run,2) + 10*ten + run*(16 + 3*ten))) + pow(bra,2)*(6*pow(dnv,3)*(run - ten) -
                    dnv*kin*(2 + run)*(1 + ten) + 6*pow(dnv,2)*(-4*Omx + pow(run,2) - run*(-5 + ten) - (5 + 2*Omx)*ten) +
                    6*dnv*(-12 + 2*(-5 + Omx)*run + pow(run,2) + (-3 + 2*Omx)*run*ten - 2*Omx*(8 + 3*ten)) -
                    4*(54 + 12*Omx + 21*pow(run,2) - 6*(9 + Omx)*ten + kin*(2 + run)*(1 + ten) -
                    3*run*(-29 + 4*Omx + (6 + 4*Omx)*ten))) + 2*bra*((4 + dnv)*kin*(3*(2 + run)*(1 + ten) +
                    pow(dnv,2)*(2 + ten) + dnv*(8 + 3*ten + run*(3 + ten))) + 12*((-1 + 8*Omx + dnv*(-1 + 2*Omx))*
                    pow(run,2) + 6*Omx*(4 - 3*ten) + dnv*(4*Omx + 3*ten - 5*Omx*ten) + run*(4 + 22*Omx + 3*ten -
                    12*Omx*ten + dnv*(-3 + 7*Omx + ten - 2*Omx*ten)))) + 4*(pow(dnv,3)*kin*(run - ten) +
                    pow(dnv,2)*kin*(-4*Omx + pow(run,2) - run*(-5 + ten) - 5*ten - 2*Omx*ten) - 8*(Omx*(kin + 12*Omx)*run +
                    (-3 + 6*Omx)*pow(run,2) + (3 + (-6 + kin)*Omx)*run*ten + 2*Omx*(kin + 6*Omx + kin*ten - 3*Omx*ten)) +
                    2*dnv*(-12*(-1 + Omx)*Omx*(run - ten) + kin*(2*pow(run,2) - 2*(5*Omx + ten + 3*Omx*ten) -
                    run*(-2 + Omx + (2 + Omx)*ten)))) + pow(DelM2,2)*(-96*(2 + run)*(2 + run - ten) +
                    4*(4 + dnv)*kin*(pow(dnv,2)*(run - ten) - 2*(2 + run)*(1 + ten) + dnv*(-4 + run + pow(run,2) - 3*ten -
                    run*ten)) + 3*pow(bra,3)*(2*(2 + run)*(3 + 2*run - 3*ten) + pow(dnv,3)*(2 + ten) +
                    pow(dnv,2)*(16 + 7*ten + run*(3 + ten)) + dnv*(36 + pow(run,2) + 10*ten + run*(16 + 3*ten))) +
                    2*bra*(pow(dnv,3)*kin*(2 + ten) + 12*(2 + run)*(12 + kin + 7*run - 9*ten + kin*ten) +
                    pow(dnv,2)*kin*(16 + 7*ten + run*(3 + ten)) + dnv*(12*(2 + run)*(2 + run - ten) +
                    kin*(38 + 15*run + 18*ten + 7*run*ten))) + pow(bra,2)*(6*pow(dnv,2)*(-4 + pow(run,2) -
                    run*(-5 + ten) - 7*ten) + 6*pow(dnv,3)*(run - ten) - 4*(2 + run)*(33 + kin + 21*run - 30*ten + kin*ten) -
                    dnv*(kin*(2 + run)*(1 + ten) + 6*(28 - pow(run,2) + 6*ten + run*(8 + ten))))) + 2*DelM2*(-48*(dnv*(-1 + Omx)*
                    (run - ten) + 2*Omx*(2 + run)*(2 + run - ten)) + 4*(4 + dnv)*kin*(pow(dnv,2)*(run - ten) - (1 + Omx)*(2 + run)*
                    (1 + ten) + dnv*(-2*(1 + Omx) + run + pow(run,2) - (2 + Omx)*ten - run*ten)) + 3*pow(bra,3)*(2*(2 + run)*
                    (3 + 2*run - 3*ten) + pow(dnv,3)*(2 + ten) + pow(dnv,2)*(16 + 7*ten + run*(3 + ten)) + dnv*(36 + pow(run,2) +
                    10*ten + run*(16 + 3*ten))) + pow(bra,2)*(6*pow(dnv,3)*(run - ten) - dnv*kin*(2 + run)*(1 + ten) +
                    6*pow(dnv,2)*(-2*(1 + Omx) + pow(run,2) - run*(-5 + ten) - (6 + Omx)*ten) + 6*dnv*(-4*(5 + 2*Omx) + pow(run,2) -
                    3*(1 + Omx)*ten + run*(-9 + Omx + (-2 + Omx)*ten)) - 4*(60 + 6*Omx + 21*pow(run,2) - 57*ten - 3*Omx*ten +
                    kin*(2 + run)*(1 + ten) - 3*run*(-27 + 2*Omx + 2*(4 + Omx)*ten))) + 2*bra*(pow(dnv,3)*kin*(2 + ten) +
                    pow(dnv,2)*kin*(16 + 7*ten + run*(3 + ten)) + 12*((3 + 4*Omx)*pow(run,2) + kin*(2 + run)*(1 + ten) -
                    3*(1 + Omx)*(-4 + 3*ten) + run*(15 + 11*Omx - 3*ten - 6*Omx*ten)) + dnv*(6*(4 + 4*Omx + run +
                    2*Omx*pow(run,2) + Omx*run*(7 - 2*ten) + ten - 5*Omx*ten) + kin*(38 + 18*ten + run*(15 + 7*ten)))))));

      if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
      }

      amplitude  =  -((2 + dnv)*(pow(bra,3)*(2 + run)*(1 + ten) + (8 - 6*bra + pow(bra,2))*pow(DelM2,2)*(2 + run)*
                    (4 + bra + 2*run - 2*ten + bra*ten) + 2*pow(bra,2)*(-6 + 4*Omx + run + pow(run,2) +
                    2*(-5 + Omx)*ten - 4*run*ten) + 16*((-1 + 2*Omx)*pow(run,2) + 2*Omx*(2*Omx + (-2 + Omx)*ten) +
                    run*(4*Omx + ten - 2*Omx*ten)) - 4*bra*(8*Omx + 3*pow(run,2) + 2*(-6 + Omx)*ten -
                    run*(-16 + 6*Omx + ten + 4*Omx*ten)) + 2*DelM2*(pow(bra,3)*(2 + run)*(1 + ten) +
                    2*pow(bra,2)*(-4 + 2*Omx + run + pow(run,2) - 9*ten + Omx*ten - 4*run*ten) +
                    16*(4*Omx + Omx*pow(run,2) - 2*ten + run*(2 + 2*Omx - Omx*ten)) - 4*bra*(4 + 4*Omx + 3*pow(run,2) -
                    11*ten + Omx*ten - run*(-13 + 3*Omx + 3*ten + 2*Omx*ten)))))/den2;


      // Now we use the above result to calculate the initial conditions for the all fields

      /* eta (grav. potential) = curvature perturbation on super-horizon scales.
      * When h is normalised to C (ktau)^2+dnh we actually have
      * eta = 2C(A1_eta_smg + A2_eta_smg*(k tau)^2)tau^dnh since the x_smg perturbation gravitates
      * We are going to redefine the amplitude of h and all the other species by dividing
      * by A1_eta_smg to keep eta equal to thecurvature perturbation at large scales, curv,
      * to avoid degeneracy betwen early modified gravity and A_S.
      * So we have
      *  eta = curv ( 1 + A2_eta_smg/A1_eta_smg * (k tau)^2)
      *
      * You can see that all these terms consist of a slightly corrected standard result
      * (with modifications for Omx and DelM2 and dnh) plus a new term which is amplitude calculated
      * above times a coefficients of order bra, Omx, i.e. irrelevant when no early MG
      */

      den1 = (kin*(2 + ten) + 3*bra*(-run + ten));
      if(ic_regulator_smg>0 && (fabs(den1)<ic_regulator_smg)){
          den1 = copysign(ic_regulator_smg,den1);
      }
      den2 = (4.*(30*(1 + DelM2) + 5*(1 + DelM2)*dnv*(5 + dnv) - 8*fracnu*(-1 + Omx)));
      if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)){
          den2 = copysign(ic_regulator_smg,den2);
      }


      A1_eta_smg  =  ((2 + dnh)*(-(bra*(1 + DelM2)*kin) + 12*bra*(DelM2 + Omx) + 3*pow(bra,2)*(1 + DelM2)*(1 + dnh + run) +
                      2*(1 + DelM2)*kin*(4 + dnh + run)))/(8.*(1 + DelM2)*den1) +
                      (amplitude*((1 + DelM2)*pow(kin,2)*(4 + dnv) + 3*bra*(1 + DelM2)*kin*(14 + 3*dnv) -
                      72*bra*(DelM2 + Omx) - 18*pow(bra,2)*(1 + DelM2)*(-3 + run) - 12*kin*((4 + dnv)*(DelM2 + Omx) +
                      (1 + DelM2)*run)))/(4.*(1 + DelM2)*den1);

      A2_eta_smg  =   ((5 + 4*fracnu)*(-1 + Omx))/(6.*(30*(1 + DelM2) + 5*(1 + DelM2)*dnh*(5 + dnh) -
                      8*fracnu*(-1 + Omx))) + (5*amplitude*(3 + dnv)*(bra*(1 + DelM2)*(4 + dnv) -
                      4*(DelM2 + Omx)))/den2;

      eta = ppr->curvature_ini * (1. + A2_eta_smg/A1_eta_smg*ktau_two);

      if(ppt->perturbations_verbose > 8)
        printf("       ampl = %e, eta A1 = %e (%e), A2 = %e (%e), ktau^2 = %e, curv = %e \n",amplitude,A1_eta_smg,1.,A2_eta_smg,
                 -1./12./(15.+4.*fracnu)*(5.+4.*s2_squared*fracnu - (16.*fracnu*fracnu+280.*fracnu+325)/10./(2.*fracnu+15.)*tau*om),
                 ktau_two, ppr->curvature_ini );

      // Initial conditions for MG scalar assuming that we have standard adiabatic attractor
      //  Note thatthe derivative is set using the real dnv calculated initially.

      ppw->pv->y[ppw->pv->index_pt_x_smg]  = 0.5*amplitude*ktau_two*tau*(ppr->curvature_ini)/A1_eta_smg;
      ppw->pv->y[ppw->pv->index_pt_x_prime_smg] = (3+dn)*a*ppw->pvecback[pba->index_bg_H]*ppw->pv->y[ppw->pv->index_pt_x_smg];


      // Correct all shear-free species by reducing amplitude by A1_eta_smg and  the velocities for dn

      ppw->pv->y[ppw->pv->index_pt_delta_g] /= A1_eta_smg;
      ppw->pv->y[ppw->pv->index_pt_theta_g] /= A1_eta_smg/3*(3+dnh);
      ppw->pv->y[ppw->pv->index_pt_delta_b] /= A1_eta_smg;
      ppw->pv->y[ppw->pv->index_pt_theta_b] /= A1_eta_smg/3*(3+dnh);
      if (pba->has_cdm == _TRUE_)
      ppw->pv->y[ppw->pv->index_pt_delta_cdm] /= A1_eta_smg;
      if (pba->has_dcdm == _TRUE_)
        ppw->pv->y[ppw->pv->index_pt_delta_dcdm] /= A1_eta_smg;
      if (pba->has_fld == _TRUE_) {
        ppw->pv->y[ppw->pv->index_pt_delta_fld] /= A1_eta_smg;
        ppw->pv->y[ppw->pv->index_pt_theta_fld] /= A1_eta_smg/3*(3+dnh);
      }
      if (pba->has_scf == _TRUE_) {
        ppw->pv->y[ppw->pv->index_pt_phi_scf] /= A1_eta_smg;
        ppw->pv->y[ppw->pv->index_pt_phi_prime_scf] /= A1_eta_smg/3*(3+dnh);
      }
      if ((pba->has_ur == _TRUE_) || (pba->has_ncdm == _TRUE_) || (pba->has_dr == _TRUE_)) {
      // Species with shear have a corrected initial condition

        A_v_nu_smg  =   (amplitude*(-(bra*(1 + DelM2)*(4 + dnv)) + 4*(DelM2 + Omx)))/(30*(1 + DelM2) +
                        5*(1 + DelM2)*dnv*(5 + dnv) - 8*fracnu*(-1 + Omx)) + (-9*(1 + DelM2)*dnh*(5 + dnh) +
                        8*fracnu*(-1 + Omx) - 2*(23 + 27*DelM2 + 4*Omx))/(12.*(3 + dnh)*(30*(1 + DelM2) +
                        5*(1 + DelM2)*dnh*(5 + dnh) - 8*fracnu*(-1 + Omx)));

        A_sigma_nu_smg =  (amplitude*(3 + dnv)*(bra*(1 + DelM2)*(4 + dnv) - 4*(DelM2 + Omx)))/(30*(1 + DelM2) +
                          5*(1 + DelM2)*dnv*(5 + dnv) - 8*fracnu*(-1 + Omx)) + ((1 + DelM2)*dnh*(5 + dnh) +
                          2*(2 + 3*DelM2 + Omx))/(3.*(30*(1 + DelM2) + 5*(1 + DelM2)*dnh*(5 + dnh) -
                          8*fracnu*(-1 + Omx)));



        delta_ur = ppw->pv->y[ppw->pv->index_pt_delta_g]; /* has already been rescaled above! */

        theta_ur =  A_v_nu_smg/A1_eta_smg* k*ktau_three* ppr->curvature_ini;
        // /36./(4.*fracnu+15.) * (4.*fracnu+11.+12.*s2_squared-3.*(8.*fracnu*fracnu+50.*fracnu+275.)/20./(2.*fracnu+15.)*tau*om) * ppr->curvature_ini * s2_squared; /* velocity of ultra-relativistic neutrinos/relics, modified */ //TBC

        shear_ur =  A_sigma_nu_smg/A1_eta_smg* ktau_two * ppr->curvature_ini;
        // /(45.+12.*fracnu) * (3.*s2_squared-1.) * (1.+(4.*fracnu-5.)/4./(2.*fracnu+15.)*tau*om) * ppr->curvature_ini;//TBC /s2_squared; /* shear of ultra-relativistic neutrinos/relics */  //TBC:0

        //TODO: needs to be modified? (ask ILS)
        l3_ur = ktau_three/A1_eta_smg*2./7./(12.*fracnu+45.)* ppr->curvature_ini;//ILS

        if(ppt->perturbations_verbose > 8)
            printf("       fracnu = %e, A_v_nu = %e (%e), A_sigma_nu = %e (%e), th_ur/th_g = %e, x_smg/vm = %e\n", fracnu, A_v_nu_smg,
                     -1./36./(4.*fracnu+15.) * (4.*fracnu+11.+12.*s2_squared-3.*(8.*fracnu*fracnu+50.*fracnu+275.)/20./(2.*fracnu+15.)*tau*om),
                     A_sigma_nu_smg,
                     1./(45.+12.*fracnu) * (3.*s2_squared-1.) * (1.+(4.*fracnu-5.)/4./(2.*fracnu+15.)*tau*om),
                     theta_ur/ppw->pv->y[ppw->pv->index_pt_theta_g],k*k*ppw->pv->y[ppw->pv->index_pt_x_smg]/ppw->pv->y[ppw->pv->index_pt_theta_g]);
        if(pba->has_dr == _TRUE_) delta_dr = delta_ur;}
      // end neutrino part
      if(ppt->perturbations_verbose > 5)
        printf("Mode k=%e: Adiabatic mode gravitating_attr IC for early smg: ",k);
    }
    //end of gravitation_attr ICs

    if (ppt->pert_initial_conditions_smg == kin_only) {
      ppw->pv->y[ppw->pv->index_pt_x_smg] = ktau_two * dt;
      ppw->pv->y[ppw->pv->index_pt_x_prime_smg] = 2 * k * k * tau * dt;
      if (ppt->perturbations_verbose > 5)
        printf("Mode k=%e: Adiabatic mode kin_only IC for smg: ", k);
    }

    if (ppt->pert_initial_conditions_smg == single_clock) {
      // single_clock IC given with respect to photons (because there are always photons)
      ppw->pv->y[ppw->pv->index_pt_x_smg] = -1 / (4. * ppw->pvecback[pba->index_bg_H]) * ppw->pv->y[ppw->pv->index_pt_delta_g];
      // Single clock IC => x^prime = 0
      ppw->pv->y[ppw->pv->index_pt_x_prime_smg] = 0.;
      if (ppt->perturbations_verbose > 5)
        printf("Mode k=%e: Adiabatic mode single clock IC for smg: ", k);
    }

    if (ppt->pert_initial_conditions_smg == zero) {
      ppw->pv->y[ppw->pv->index_pt_x_smg] = 0.;
      ppw->pv->y[ppw->pv->index_pt_x_prime_smg] = 0. ;

      if(ppt->perturbations_verbose > 5)
        printf("Mode k=%e: Aduabatic model zero IC for smg: ",k);
    }

    if (ppt->pert_initial_conditions_smg == ext_field_attr) {

      class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, 2,
                                            0.5*ktau_two*ppr->curvature_ini, _FALSE_),
                 ppt->error_message, ppt->error_message);

      if(ppt->perturbations_verbose > 5)
        printf("Mode k=%e: Adiabatic mode ext_field_attr IC for smg: ",k);

    }
    // End external-field attractor ICs

    /* The gravitating eigenmode and the clock prescriptions specify a
     * displacement in time. Apply it only to these modes, before the 00
     * constraint. The external-field solution already gives the field. */
    if (ppt->use_pert_var_deltaphi_smg &&
        (ppt->pert_initial_conditions_smg == gravitating_attr ||
         ppt->pert_initial_conditions_smg == single_clock ||
         ppt->pert_initial_conditions_smg == kin_only)) {
      const double phi_p = ppw->pvecback[pba->index_bg_phi_prime_smg];
      const double phi_pp = ppw->pvecback[pba->index_bg_phi_prime_prime_smg];
      const int ix = ppw->pv->index_pt_x_smg;
      const int ip = ppw->pv->index_pt_x_prime_smg;
      ppw->pv->y[ip] = -phi_pp*ppw->pv->y[ix] - phi_p*ppw->pv->y[ip];
      ppw->pv->y[ix] *= -phi_p;
    }

    x_smg = ppw->pv->y[ppw->pv->index_pt_x_smg];
    xp_smg = ppw->pv->y[ppw->pv->index_pt_x_prime_smg];

  }
  //end adiabatic mode dynamical ICs for smg
  else {
    //  Adiabatic mode Quasi-Static initial conditions

    /*  We reach here if initialisation for a mode happens in quasi-static conditions.
    Before, we already have made sure that the initialisation happens early enough so that
    all modes are either quasi-static or dynamical. Here we test that if they are QS, the initial
    superhorizon configuration is not too different from GR. If it were, then we can't trust
    that the curvature perturbation is conserved and therefore cannot connect
    the amplitude at initialisation with that of primordial power spectrum.

    Roughly, the QS solution for x_smg is given by

      ((D cs^2 k^2 +M^2 a^2 )x_smg_QS = coeff1 * k^2 eta + coeff2 * delta_rad

    while the effect of this is given by the (0i) Einstein equation

    eta' = theta_rad + coeff3* x_smg

    We know that the standard solution for eta' is k^2*tau, so we will require that the QS solution
    at the scale of initialisation is no more than an order 1 correction to that. If this test is failed
    then quit with error. If it is passed, we don't actually change any ICs, since all matter species are standard
    and the x_smg/x_smg' are assigned in perturbations_einstein
    */

    double delta_g = 0., delta_rho = 0., delta_rho_r = 0., delta_p = 0;
    double rho_plus_p_theta = 0., rho_plus_p_theta_r = 0.;
    double contribfromx = 0., contribfromtheta = 0., contribratio = 0.;

    // Approximate that all radiation has same delta/theta as photons and that pressure is 1/3 of radiation density

    delta_g = ppw->pv->y[ppw->pv->index_pt_delta_g];
    delta_rho = rho_r * delta_g;
    delta_rho_r = delta_rho;
    delta_p = delta_rho / 3.;
    rho_plus_p_theta = 4. / 3. * rho_r * ppw->pv->y[ppw->pv->index_pt_theta_g];
    rho_plus_p_theta_r = rho_plus_p_theta;

    if (ppt->use_pert_var_deltaphi_smg) {
      /* Use the evolution solver with the same leading radiation sources.
       * The field is algebraic in QS and has no slots in the initial y. */
      double metric[3] = {eta, (2.*k*k*eta + 3.*a*a*delta_rho/M2)/a_prime_over_a, 0.};
      struct perturbations_workspace initial = {0};
      initial.pvecback = ppw->pvecback;
      initial.pvecmetric = metric;
      initial.index_mt_eta = 0;
      initial.index_mt_h_prime = 1;
      initial.index_mt_x_smg = 2;
      initial.delta_rho = delta_rho;
      initial.delta_p = delta_p;
      initial.rho_plus_p_theta = rho_plus_p_theta;
      class_call(solve_qs_smg(pba, ppt, &initial, k, rho_r,
                              rho_plus_p_theta + 4.*a_prime_over_a*delta_rho,
                              &metric[2], &xp_smg),
                 ppt->error_message, ppt->error_message);
      x_smg = metric[2];
      contribfromx = -ppw->pvecback[pba->index_bg_C0_smg]*a_prime_over_a*x_smg
                     - 0.5*ppw->pvecback[pba->index_bg_braiding_over_phi_smg]*xp_smg;
      class_test(!isfinite(contribfromx), ppt->error_message,
                 "Non-finite delta_phi QS initial condition at k=%g, a=%g.", k, a);
    }
    else {
      /* Eliminate h' with the 00 constraint in the V_x basis. The QS
       * denominator is cs2num*(k/aH)^2 - mass. Primes denote conformal time. */
      const double A9 = ppw->pvecback[pba->index_bg_A9_smg];
      const double A9_p = ppw->pvecback[pba->index_bg_A9_prime_smg];
      const double A12 = ppw->pvecback[pba->index_bg_A12_smg];
      const double A16 = ppw->pvecback[pba->index_bg_A16_smg];
      const double mass = (2.-bra)*A12/2. + 2.*A9*A16;
      const double mass_p = ((2.-bra)*ppw->pvecback[pba->index_bg_A12_prime_smg] - bra_p*A12)/2.
                          + 2.*(A9_p*A16 + A9*ppw->pvecback[pba->index_bg_A16_prime_smg]);

      x_smg = (4. * cs2num * pow(k, 2) * M2 * eta + 6. * (2.*A9) * delta_rho * pow(a, 2) +
                ((-2.) + bra) * 9. * bra * delta_p * pow(a, 2)) *
               1. / 4. * pow(H, -1) * pow(M2, -1) * pow(a, -1) * pow(cs2num * pow(k, 2) + (-1.) * pow(H, 2) * mass * pow(a, 2), -1);

      g1 = cs2num * pow(k / (a * H), 2) - mass;

      g2 =  (2. - bra) * (g1 + (3. * bra + kin) * bra * rho_r * pow(H, -2) * pow(M2, -1) -
            bra * cs2num * pow(k / (a * H), 2) / 2.) / 2. - 3. / 4. * (3. * bra + kin) * (rho_tot + p_tot) *
            pow(H, -2) * (2.*A9) * pow(M2, -1);

      g3 = -(2. * (2. - bra) * bra * rho_r - 3. * (rho_tot + p_tot) * (2.*A9)) * (18. - 18. * (rho_tot + p_tot) * pow(H, -2) * pow(M2, -1) - 15. * bra - 2. * kin + 9. * (2. - bra) * (p_tot + p_smg) * pow(H, -2) -
            2. * bra * pow(k / (a * H), 2)) * pow(H, -2) * pow(M2, -1) + 2. * (2. - bra) * cs2num * (5. - bra - 3. * (rho_tot + p_tot) * pow(M2, -1) * pow(H, -2) + 9. * (p_tot + p_smg) * pow(H, -2)) * pow(k / (a * H), 2) +
            4. * (2. - bra) * (pow(k / (a * H), 2) * cs2num_p - mass_p) / (a * H);

      xp_smg = 3. / 2. * (pow(2. - bra, 2) * bra * pow(H, -2) * pow(M2, -1) * delta_rho_r +
                (3. / 2. * (2. - bra) * cs2num * (p_tot + p_smg) * pow(H, -2) - pow(H, -2) * (2.*A9) * (p_tot + rho_tot) / M2 +
                (2. - bra) * pow(H, -1) * cs2num_p / a / 3. + (2. - bra) * cs2num / 2. - cs2num * g3 / g1 / 12. +
                2. / 3. * (2. - bra) * bra * rho_r * pow(H, -2) / M2) * pow(k / (a * H), 2) * eta + (2. - bra) * (cs2num - (2.*A9)) * pow(M2 * a, -1) * pow(H, -3) * rho_plus_p_theta / 2. +
                3. / 2. * (2. - bra) * ((2. - bra) * (-7. + 2. * run) / 4. * bra + 1. / 8. * bra * g3 / g1 - (2.*A9) -
                9. / 4. * (2. - bra) * bra * (p_tot + p_smg) * pow(H, -2) - (1. - bra) * pow(a * H, -1) * bra_p) * pow(H, -2) * pow(M2, -1) * delta_p +
                ((2. - bra) * bra * rho_r * pow(H, -2) * pow(M2, -1) - g3 / g1 * (2.*A9) / 8. - (6. * rho_tot / M2 - (2. - bra - 4. * run + 2. * bra * run) * pow(H, 2)) / 4. * pow(H, -2) * (2.*A9) -
                3. / 4. * (2. / M2 - 6. + 3. * bra) * pow(H, -2) * (2.*A9) * p_tot + 9. / 4. * (2. - bra) * pow(H, -2) * (2.*A9) * p_smg + (2. - bra) / 2. * pow(H, -1) * (2.*A9_p) * pow(a, -1)) * pow(M2, -1) * pow(H, -2) * delta_rho +
                pow(2. - bra, 2) * bra * pow(H, -3) * pow(M2 * a, -1) * rho_plus_p_theta_r / 4.) * pow(g2, -1);

      // Now test to make sure that x_smg_QS contribution to (0i) equation is small compared with that from radiation
      // If fail -> quit

      contribfromx = a * H / 2. * bra * xp_smg + (a * Hprime + pow(a_prime_over_a, 2) / 2. * bra +
                      3. * a * a / (2. * M2) * 4. / 3. * rho_r) * x_smg;
    }
    contribfromtheta = 3. * a * a * rho_plus_p_theta / (2. * k * k * M2);
    contribratio = fabs(contribfromx / contribfromtheta);

    class_test(ppr->pert_qs_ic_tolerance_test_smg > 0 && (contribratio > ppr->pert_qs_ic_tolerance_test_smg),
                ppt->error_message,
                "\n     Cannot set adiabatic initial conditions for smg pertubations: quasi-static configuration with large correction of gravity required superhorizon. Loss of connection to priordial power spectrum. \n");

    // If contribratio small enough, don't fail and start evolving perturbations.
    // x_smg/x_smg' get set in perturbations_einstein_smg!

    if (ppt->perturbations_verbose > 5) {
      printf("\nMode k=%e: Quasi-static ICs for smg: ", k);
    }
  };

  //print the scalar's IC values, whatever the ICs
  if(ppt->perturbations_verbose > 5)
    printf(" x_smg = %e, x_smg'= %e \n", x_smg, xp_smg);

  *ptr_eta = eta;
  *ptr_delta_ur = delta_ur;
  *ptr_theta_ur = theta_ur;
  *ptr_shear_ur = shear_ur;
  *ptr_l3_ur = l3_ur;
  *ptr_delta_dr = delta_dr;

  return _SUCCESS_;
}


/*  Note on smg and isocurvature:
    *   if we have "zero" or "single_clock" ICs for SMG, then  leave x_smg
        and x_prime_smg at the initalisation value of 0
        and let it find a proper solution.
    *   grav_attr isocurvature would backreact and has NOT been implemented.
        We have already failed earlier if it is asked for.

    *   Only need to implement ext_field_attr.
        We assume that there is no backreaction of x_smg onto the other species
        and therefore the other species' isocurvature ICs do not change.
        However, x_smg is determined by a particular solution of the
        evolution equation with a source h scaling with a different exponent
        for each isocurvature mode type

        We only take the leading-order power-law in om
        since we start very deep in RD

        The calc_extfld_ampl_smg function produces the amplitude for x_smg
        on the assumption that the normalisation is  h = 1/2 * tau^n
        We correct for this normalisation by using coeff_isocurv_smg
        defining is according to the normalisation in BMT99
        adjusted for the CLASS redefinition. However, for NID and NIV,
        we need to find the leading order term in h which is not
        from fracb

TODO: In principle should also test if sg is initialised as QS whether gravity is modified already, just like
        we do for adiabatic modes.
TODO: Gravitating attractor isocurvature modes.

*/

/**
 * Cdm isocurvature initial conditions.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param tau              Input: conformal time
 * @param k                Input: k mode
 * @param fraccdm          Input: cdm to radiation fraction
 * @param om               Input: matter to radiation fraction
 * @return the error status
 */
int perturbations_isocurvature_cdm_ic_smg(
                                          struct precision * ppr,
                                          struct background * pba,
                                          struct perturbations * ppt,
                                          struct perturbations_workspace * ppw,
                                          double tau,
                                          double k,
                                          double fraccdm,
                                          double om
                                          ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  //only set ICs for smg if have smg, we are in exernal field attractor and we are *not* quasi-static
  if((ppt->pert_initial_conditions_smg==ext_field_attr) && (qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0)) {
    /* NOTE: initial conditions are computed for EFT Horndeski. Beyond horndeski and background scalar field oscillations could be added */

    double coeff_isocurv_smg;

    int nexpo= 1;

    coeff_isocurv_smg = ppr->entropy_ini*fraccdm*om;

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _FALSE_),
               ppt->error_message, ppt->error_message);

    if(ppt->perturbations_verbose > 5)
    {
     printf("Mode k=%e: CDI mode ext_field_attr IC for smg: ",k);
     printf(" x_smg = %e, x_smg'= %e \n",ppw->pv->y[ppw->pv->index_pt_x_smg],ppw->pv->y[ppw->pv->index_pt_x_prime_smg]);
    }
  }

  return _SUCCESS_;
}


/**
 * Baryon isocurvature initial conditions.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param tau              Input: conformal time
 * @param k                Input: k mode
 * @param fracb            Input: baryon to radiation fraction
 * @param om               Input: matter to radiation fraction
 * @return the error status
 */
int perturbations_isocurvature_b_ic_smg(
                                        struct precision * ppr,
                                        struct background * pba,
                                        struct perturbations * ppt,
                                        struct perturbations_workspace * ppw,
                                        double tau,
                                        double k,
                                        double fracb,
                                        double om
                                        ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  //only set ICs for smg if have smg, we are in exernal field attractor and we are *not* quasi-static
  if((ppt->pert_initial_conditions_smg==ext_field_attr)&&(qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0)) {
    /* NOTE: initial conditions are computed for EFT Horndeski. Beyond horndeski and background scalar field oscillations could be added */
    double coeff_isocurv_smg;

    int nexpo= 1;

    coeff_isocurv_smg = ppr->entropy_ini*fracb*om;

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _FALSE_),
               ppt->error_message, ppt->error_message);



    if(ppt->perturbations_verbose > 5)
    {
      printf("Mode k=%e: BI mode ext_field_attr IC for smg: ",k);
      printf(" x_smg = %e, x_smg'= %e \n",ppw->pv->y[ppw->pv->index_pt_x_smg],ppw->pv->y[ppw->pv->index_pt_x_prime_smg]);
    }
  }

  return _SUCCESS_;
}


/**
 * Neutrino density isocurvature initial conditions.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param tau              Input: conformal time
 * @param k                Input: k mode
 * @param fracnu           Input: neutrinos to radiation fraction
 * @param fracg            Input: photons to radiation fraction
 * @param fracb            Input: baryon to radiation fraction
 * @param om               Input: matter to radiation fraction
 * @return the error status
 */
int perturbations_isocurvature_urd_ic_smg(
                                          struct precision * ppr,
                                          struct background * pba,
                                          struct perturbations * ppt,
                                          struct perturbations_workspace * ppw,
                                          double tau,
                                          double k,
                                          double fracnu,
                                          double fracg,
                                          double fracb,
                                          double om
                                          ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  //only set ICs for smg if have smg, we are in exernal field attractor and we are *not* quasi-static
  if((ppt->pert_initial_conditions_smg==ext_field_attr)&&(qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0)) {

    /* NOTE: initial conditions are computed for EFT Horndeski. Beyond horndeski and background scalar field oscillations could be added */
    double coeff_isocurv_smg;

    // Dominant higher-order correction to BMT99 in the limit fracb*om*tau<<(k*tau)^2:
    // h = -fracnu/(36*(15+4*fracnu)) * (k*tau)^4

    int nexpo= 3;

    coeff_isocurv_smg = ppr->entropy_ini * fracb*fracnu/fracg/10.*k*k * om/4;

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _FALSE_),
               ppt->error_message, ppt->error_message);

    nexpo=4; //next-order term (tau^4) similar in size for h as tau^3 if start late

    coeff_isocurv_smg = ppr->entropy_ini * k*k*fracnu/1152.*
                        (-32.*k*k/(15.+4.*fracnu)- 9.*fracb*(fracb+fracg)*om*om/fracg/fracg);

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _TRUE_),
               ppt->error_message, ppt->error_message);


    if(ppt->perturbations_verbose > 5)
    {
      printf("Mode k=%e: NID mode ext_field_attr IC for smg: ",k);
      printf(" x_smg = %e, x_smg'= %e \n", ppw->pv->y[ppw->pv->index_pt_x_smg],ppw->pv->y[ppw->pv->index_pt_x_prime_smg]);
    }
  }

  return _SUCCESS_;
}


/**
 * Neutrino velocity isocurvature initial conditions.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @param ppw              Input/Output: pointer to perturbation workspace structure
 * @param tau              Input: conformal time
 * @param k                Input: k mode
 * @param fracnu           Input: neutrinos to radiation fraction
 * @param fracg            Input: photons to radiation fraction
 * @param fracb            Input: baryon to radiation fraction
 * @param om               Input: matter to radiation fraction
 * @return the error status
 */
int perturbations_isocurvature_urv_ic_smg(
                                          struct precision * ppr,
                                          struct background * pba,
                                          struct perturbations * ppt,
                                          struct perturbations_workspace * ppw,
                                          double tau,
                                          double k,
                                          double fracnu,
                                          double fracg,
                                          double fracb,
                                          double om
                                          ) {

  int qs_array_smg[] = _VALUES_QS_SMG_FLAGS_;

  //only set ICs for smg if have smg, we are in exernal field attractor and we are *not* quasi-static
  if((pba->has_smg == _TRUE_)&&(ppt->pert_initial_conditions_smg==ext_field_attr)&&(qs_array_smg[ppw->approx[ppw->index_ap_qs_smg]] == 0)) {
    /* NOTE: initial conditions are computed for EFT Horndeski. Beyond horndeski and background scalar field oscillations could be added */

    double coeff_isocurv_smg;

    int nexpo=2;

    coeff_isocurv_smg = ppr->entropy_ini * 9./32. *k*om*fracnu*fracb/fracg;

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _FALSE_),
               ppt->error_message, ppt->error_message);

    nexpo=3; //next-order term (tau^3) similar in size for h as tau^2 if start late

    coeff_isocurv_smg = ppr->entropy_ini * fracnu *
                        ( -3.*om*om*k/160.*fracb*(3*fracb+5*fracg)/fracg/fracg -4*k*k*k/15./(5.+4.*fracnu) );

    class_call(set_external_field_ic_smg(ppr, pba, ppt, ppw, tau, nexpo,
                                          coeff_isocurv_smg*pow(tau,nexpo), _TRUE_),
               ppt->error_message, ppt->error_message);

    if(ppt->perturbations_verbose > 5)
    {
      printf("Mode k=%e: NIV mode ext_field_attr IC for smg: ",k);
      printf(" x_smg = %e, x_smg'= %e \n",ppw->pv->y[ppw->pv->index_pt_x_smg],ppw->pv->y[ppw->pv->index_pt_x_prime_smg]);
    }
  }

  return _SUCCESS_;
}


/**
 * Test for stability of solutions in RD before initialisation of
 * perturbations: if standard solution not stable, cannot set ICs properly.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @return the error status
 */
int test_ini_grav_ic_smg(
                         struct precision * ppr,
                         struct background * pba,
                         struct perturbations * ppt
                         ) {
  // test stability of gravitating_attr ICs

  double kin, bra, run, ten, DelM2, Omx, wx;
  double c3, c2, c1,c0, den1, den2, ic_regulator_smg;
  double tau_ini, z_ref;
  int i;
  double fastest_growth, wouldbe_adiab;
  double * pvecback;
  int first_index_back;
  double sols[3];
  int complex;

  class_alloc(pvecback,pba->bg_size*sizeof(double),ppt->error_message);

  z_ref = ppr->pert_ic_ini_z_ref_smg;

  class_call(background_tau_of_z(pba, z_ref,&tau_ini),
             pba->error_message,
             ppt->error_message);

  class_call(background_at_tau(pba,
                               tau_ini,
                               long_info,
                               inter_normal,
                               &first_index_back,
                               pvecback),
             pba->error_message,
             ppt->error_message);

  // define alphas
  wx = pvecback[pba->index_bg_p_smg]/pvecback[pba->index_bg_rho_smg];
  Omx = pvecback[pba->index_bg_rho_smg]/pow(pvecback[pba->index_bg_H],2);
  kin = pvecback[pba->index_bg_kineticity_smg];
  bra = pvecback[pba->index_bg_braiding_smg];
  run = pvecback[pba->index_bg_M2_running_smg];
  ten = pvecback[pba->index_bg_tensor_excess_smg];
  DelM2 = pvecback[pba->index_bg_delta_M2_smg];//M2-1

  /* Determine the solutions
   *
   *   h = C * tau^2+x
   *
   * where n is the solution of
   *
   *   c3 x^3 + c2 x^2 + c1 x + c0 = 0
   *
   * Note: if complex solutions then take the real part for the test
   * These solutions are exact when run=0. If not, then they are approximate.
   * These coefficients were obtain by solving the radiation+smg system
   * to obtain a 5th-order ODE for h. Removing two gauge modes, leaves
   * a cubic with three solutions relevant in the k->0 limit.
   * Note that we approximate the ci to O(run).
   */

  // Note: The denominators in the expressions below can be zero. We try to trap this and regulate.
  // We assume that M*^2>0 and D>0 which are tested for in the background routine.
  // Doing this gives wrong ICs, but it's better than segmentation faults.

  ic_regulator_smg =  ppr->pert_ic_regulator_smg;//  read in the minimum size that will get regulated
  ic_regulator_smg *= fabs(kin)+fabs(bra)+fabs(ten); //  scale it relative to the alphas

  c3  =   1.;

  c2  =   5. + 2.*run;

  den1 = (3.*bra*ten + kin*(2. + ten));

  if(ic_regulator_smg>0 &&(fabs(den1)<ic_regulator_smg)) {
    den1 = copysign(ic_regulator_smg,den1);
  }

  den2 =  4.*(9.*bra*(1. + DelM2) + (1. + DelM2)*kin - 12.*(DelM2 + Omx))*(3.*pow(bra,2.)*(1. + DelM2) + 2.*kin*(DelM2 + Omx))*(-6.*(DelM2 + Omx)*(-2. + ten) + 9.*bra*(1. + DelM2)*(-1. + ten) + 2.*(1. + DelM2)*kin*(1. + ten));

  if(ic_regulator_smg>0 &&(fabs(den2)<ic_regulator_smg)) {
    den2 = copysign(ic_regulator_smg,den2);
  }

  c2  +=  ((-1. + Omx)*run*(27.*pow(bra,4)*pow(1. + DelM2,2.)*ten*(432. - 373.*ten + 6.*pow(ten,2.)) + 9.*pow(bra,3.)*(1. + DelM2)*
  (864.*(DelM2 + Omx)*(-2. + ten)*ten + (1. + DelM2)*kin*(864. - 698.*ten - 329.*pow(ten,2.) + 6.*pow(ten,3.))) -
  3.*pow(bra,2.)*(1. + DelM2)*kin*(3456.*(DelM2 + Omx) - 4320.*(DelM2 + Omx)*ten + 6.*(1. + 446.*DelM2 + 445.*Omx)*
  pow(ten,2.) - 36.*(DelM2 + Omx)*pow(ten,3.) + (1. + DelM2)*kin*(768. + 227.*ten - 259.*pow(ten,2.) + 12.*pow(ten,3.))) -
  2.*pow(kin,2.)*(-6.*(DelM2 + Omx)*(-768.*(DelM2 + Omx) + (-1. + 191.*DelM2 + 192.*Omx)*pow(ten,2.)) + pow(1. + DelM2,2.)*
  pow(kin,2.)*(-14. - 19.*ten - 4.*pow(ten,2.) + pow(ten,3.)) - (1. + DelM2)*kin*(-384.*(DelM2 + Omx) +
  (1. - 851.*DelM2 - 852.*Omx)*ten + (1. - 317.*DelM2 - 318.*Omx)*pow(ten,2.) + 6.*(DelM2 + Omx)*pow(ten,3.))) -
  6.*bra*kin*(-1152.*pow(DelM2 + Omx,2.)*(-2. + ten)*ten + pow(1. + DelM2,2.)*pow(kin,2.)*(-32. - 99.*ten - 40.*pow(ten,2.) +
  3.*pow(ten,3.)) - (1. + DelM2)*kin*(1440.*(DelM2 + Omx) - 2.*(1. + 325.*DelM2 + 324.*Omx)*ten + (1. - 905.*DelM2 - 906.*Omx)*
  pow(ten,2.) + 12.*(DelM2 + Omx)*pow(ten,3.)))))/(den2*den1);

  c1  =   (9*pow(bra,3)*pow(1 + DelM2,2)*(6 + 5*run)*ten + 3*pow(bra,2)*(1 + DelM2)*(-12*(-1 + Omx)*(-3 + run)*ten +
  (1 + DelM2)*kin*(6 + 5*run)*(2 + ten)) + 6*bra*(-24*(-1 + Omx)*(DelM2 + Omx)*ten + (1 + DelM2)*kin*
  (12*(-1 + Omx) + (-2 + 6*DelM2 + 8*Omx + 5*(1 + DelM2)*run)*ten)) + 2*kin*((1 + DelM2)*kin*
  (2*(2 + 3*DelM2 + Omx) + 5*(1 + DelM2)*run)*(2 + ten) - 12*(-1 + Omx)*((1 + DelM2)*run*ten + 2*(DelM2 + Omx)
  *(2 + ten))))/(pow(1 + DelM2,2)*(3*pow(bra,2) + 2*kin)*den1);

  den2 = 4.*(1 + DelM2)*(9*bra*(1 + DelM2) + (1 + DelM2)*kin - 12*(DelM2 + Omx))*
  (3*pow(bra,2)*(1 + DelM2) + 2*kin*(DelM2 + Omx))*(-6*(DelM2 + Omx)*(-2 + ten) + 9*bra*(1 + DelM2)*(-1 + ten) +
  2*(1 + DelM2)*kin*(1 + ten));

  if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)) {
    den2 = copysign(ic_regulator_smg,den2);
  }

  c1  +=  ((-1 + Omx)*run*(135*pow(bra,4)*pow(1 + DelM2,3)*ten*(288 - 229*ten + 6*pow(ten,2)) + 9*pow(bra,3)*
  pow(1 + DelM2,2)*(2880*(DelM2 + Omx)*(-2 + ten)*ten + (1 + DelM2)*kin*(3744 - 1780*ten - 1855*pow(ten,2) +
  66*pow(ten,3))) + 2*kin*(3456*pow(DelM2 + Omx,3)*(-2 + ten)*ten + 6*(1 + DelM2)*kin*(DelM2 + Omx)*(-2112*(DelM2 + Omx) -
  4*(1 + 25*DelM2 + 24*Omx)*ten + 3*(-1 + 95*DelM2 + 96*Omx)*pow(ten,2)) - pow(1 + DelM2,3)*pow(kin,3)*
  (-14 - 19*ten - 4*pow(ten,2) + pow(ten,3)) + pow(1 + DelM2,2)*pow(kin,2)*(-528*(DelM2 + Omx) +
  (1 - 1523*DelM2 - 1524*Omx)*ten + (1 - 545*DelM2 - 546*Omx)*pow(ten,2) + 18*(DelM2 + Omx)*pow(ten,3))) +
  3*pow(bra,2)*pow(1 + DelM2,2)*kin*((1 + DelM2)*kin*(-1296 - 2087*ten - 449*pow(ten,2) + 36*pow(ten,3)) +
  6*(-3072*(DelM2 + Omx) + 1532*(DelM2 + Omx)*ten + (-5 + 28*DelM2 + 33*Omx)*pow(ten,2) + 18*(DelM2 + Omx)*pow(ten,3))) -
  6*bra*(1 + DelM2)*kin*(576*pow(DelM2 + Omx,2)*(-4 + 5*ten) + pow(1 + DelM2,2)*pow(kin,2)*(-4 - 61*ten - 32*pow(ten,2) +
  pow(ten,3)) - (1 + DelM2)*kin*(3552*(DelM2 + Omx) - 4*(1 + 121*DelM2 + 120*Omx)*ten - (1 + 1279*DelM2 + 1278*Omx)*
  pow(ten,2) + 36*(DelM2 + Omx)*pow(ten,3)))))/(den2*den1);


  c0  =   (24*(-1 + Omx)*run*(4*kin*Omx - 3*pow(bra,2)*(-2 + ten) - DelM2*(3*pow(bra,2) + 2*kin)*(-2 + ten) +
  2*kin*(-2 + Omx)*ten + 6*bra*(-1 + Omx)*ten))/(pow(1 + DelM2,2)*(3*pow(bra,2) + 2*kin)*den1);

  den2 = (9*bra*(-1 + ten) + 2*(kin + 6*Omx + kin*ten - 3*Omx*ten) + DelM2*(9*bra*(-1 + ten) +
  2*(6 + kin - 3*ten + kin*ten)));

  if(ic_regulator_smg>0 && (fabs(den2)<ic_regulator_smg)) {
    den2 = copysign(ic_regulator_smg,den2);
  }

  c0  +=  -((-1 + Omx)*run*(9*pow(bra,3)*(-288 + 98*ten + 119*pow(ten,2) + 6*pow(ten,3)) + 6*bra*(288*Omx*(-2 + ten)*
  ten + pow(kin,2)*(16 + 85*ten + 48*pow(ten,2) + 3*pow(ten,3)) + kin*(288*Omx + (314 - 216*Omx)*ten -
  (163 + 246*Omx)*pow(ten,2) - 12*(-1 + Omx)*pow(ten,3))) + 3*pow(bra,2)*(kin*(-480 + 335*ten + 383*pow(ten,2) +
  18*pow(ten,3)) - 6*(-192*Omx + 48*(-3 + Omx)*ten + (85 + 83*Omx)*pow(ten,2) + 6*(-1 + Omx)*pow(ten,3))) +
  2*kin*(6*ten*(-192*Omx + (-1 + 97*Omx)*ten) + pow(kin,2)*(18 + 29*ten + 12*pow(ten,2) + pow(ten,3)) -
  kin*(192*Omx + (-107 + 300*Omx)*ten + (31 + 114*Omx)*pow(ten,2) + 6*(-1 + Omx)*pow(ten,3))) +
  DelM2*(9*pow(bra,3)*(-288 + 98*ten + 119*pow(ten,2) + 6*pow(ten,3)) + 2*kin*(576*(-2 + ten)*ten -
  kin*(192 + 193*ten + 145*pow(ten,2)) + pow(kin,2)*(18 + 29*ten + 12*pow(ten,2) + pow(ten,3))) +
  6*bra*(288*(-2 + ten)*ten + kin*(288 + 98*ten - 409*pow(ten,2)) + pow(kin,2)*(16 + 85*ten +
  48*pow(ten,2) + 3*pow(ten,3))) + 3*pow(bra,2)*(-144*(-8 - 4*ten + 7*pow(ten,2)) + kin*(-480 + 335*ten +
  383*pow(ten,2) + 18*pow(ten,3))))))/(2.*(1 + DelM2)*(3*pow(bra,2) + 2*kin)*den1*den2);

  // Solve cubic to find the three solutions
  rf_solve_poly_3(c3,c2,c1,c0,sols,&complex);

  if (ppt->perturbations_verbose > 1) {
    printf("\nGravitating attractor ICs give growing modes at z=%e: \n (Approximate) polynomial",z_ref);
    printf(" solutions h ~ (k_tau)^n (complex = %i) with exponents: \n",complex);
  }

  fastest_growth = sols[0]; //want fastest
  wouldbe_adiab = sols[0]; //want closest to zero
  for (i=0; i<3; i+=1) {
    if (sols[i]  > fastest_growth) {
      fastest_growth = sols[i];
    }
    if (fabs(sols[i]) < fabs(wouldbe_adiab)) {
      wouldbe_adiab = sols[i];
    }
    if (ppt->perturbations_verbose > 1) {
      printf("   n_%i = %f\n",i, 2+sols[i]);
    }
  }
  if (ppt->perturbations_verbose > 1) {
    printf("  fastest growing mode n = %f\n",2+fastest_growth);
    printf("  mode closest to standard adiabatic solution, n=%f\n",2+wouldbe_adiab);
    printf("  omx = %e, dM* = %e\n",Omx,DelM2);
  }

  // Check that would-be adiabatic mode is actually the fastest mode, otherwise
  // the would-be adiabatic attractor destabilises to the fastest mode, i.e. we cannot assume that the curvature was
  // conserved between inflation and the beginning of hi_class and therefore there is no
  // relation between the inflational amplitude A_S and the parameter we use for normalisation of curvature.

  /* We don't need this: te closest to zero mode actually conserves eta/zeta in any case
     class_test_except(ppr->pert_ic_tolerance_smg>0 && (fabs(wouldbe_adiab) > ppr->pert_ic_tolerance_smg),
          ppt->error_message,
          free(pvecback),
          "\n   Cannot set initial conditions for early_smg: adiabatic mode h ~ tau^2 lost, h ~ tau^n with n = %f",2+wouldbe_adiab);
  */

  if (fabs(fastest_growth)>fabs(wouldbe_adiab)) {
    class_test_except(ppr->pert_ic_tolerance_smg>0 && (fabs(fastest_growth) > ppr->pert_ic_tolerance_smg),
                      ppt->error_message,
                      free(pvecback),
                      "\n   Cannot set initial conditions for early_smg:\n    There does exist a mode where curvature is conserved n=%f, but solution destabilises to a faster-growing non-conserving mode with n=%f.",2+wouldbe_adiab,2+fastest_growth);
  }

  free(pvecback);

  // If we get here, then initialise modes and evolve them!

  return _SUCCESS_;

}


/**
 * Test for tachyonic instability of x_smg in RD before initialisation of
 * perturbations: if not stable, cannot set ICs properly.
 *
 * @param ppr              Input: pointer to precision structure
 * @param pba              Input: pointer to background structure
 * @param ppt              Input: pointer to perturbation structure
 * @return the error status
 */
int test_ini_extfld_ic_smg(
                           struct precision * ppr,
                           struct background * pba,
                           struct perturbations * ppt
                           ) {

  double B1_smg, B2_smg, A1;
  double tau_ini, z_ref;
  double x_growth_smg;
  double * pvecback;
  int first_index_back;

  class_alloc(pvecback,pba->bg_size*sizeof(double),ppt->error_message);

  z_ref = ppr->pert_ic_ini_z_ref_smg;

  class_call(background_tau_of_z(pba, z_ref,&tau_ini),
             pba->error_message,
             ppt->error_message);

  class_call(background_at_tau(pba,
                               tau_ini,
                               long_info,
                               inter_normal,
                               &first_index_back,
                               pvecback),
             pba->error_message,
             ppt->error_message);

  double forced_exponent = 3.;
  if (ppt->use_pert_var_deltaphi_smg) {
    struct field_ic_smg ic;
    double slope, deriv;
    class_call_except(field_ic_source_smg(pba, pvecback, 2, &ic, &slope, &deriv, ppt->error_message),
                      ppt->error_message, ppt->error_message, free(pvecback));
    B1_smg = ic.friction;
    B2_smg = ic.mass;
    forced_exponent = 2. + (isfinite(slope) ? slope : 0.);
  }
  else {
    external_field_coefficients_smg(pba, pvecback, 0., &B1_smg, &B2_smg, &A1);
  }

  x_growth_smg = 0.5*(1.-B1_smg);

  if (1.-2.*B1_smg + B1_smg*B1_smg -4.*B2_smg >=0) {
    x_growth_smg += 0.5*sqrt(1. -2.*B1_smg + B1_smg*B1_smg -4.*B2_smg);
  }

  if (ppt->perturbations_verbose > 1) {
    printf("\nExternal field attractor ICs at z=%e. Standard solution for grav. field, h = (k tau)^2.\n",z_ref);
    if(x_growth_smg<=forced_exponent) {
      printf("  smg evolves on standard attractor in external field with x_smg proportional to tau^%g.\n\n",forced_exponent);
    }
    else{
      printf("  tachyonic instability in smg dominates, x_smg = k^2 tau^n with n=%f.\n",x_growth_smg);
      printf("  smg is sensitive to its initial conditions at end of inflation.\n");
    }
  }

  class_test_except(ppr->pert_ic_tolerance_smg>0 && (x_growth_smg > forced_exponent+ppr->pert_ic_tolerance_smg),
                    ppt->error_message,
                    free(pvecback),
                    "\n   Cannot set initial conditions for smg: tachyonic instability dominates superhorizon attractor.\n");

  free(pvecback);

  // If we get here, then initialise modes and evolve them!

  return _SUCCESS_;
}
