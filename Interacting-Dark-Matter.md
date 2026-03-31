The general equations of motion are derived in an abstract, metric- and gauge-independent way in the comprehensively annotated `Mathematica` notebook `xPert.nb`. To implement the equations into `CLASS`, the equations had to be expressed for a flat Friedmann–Lemaître background and the Newtonian gauge. We choose the Newtonian gauge because it offers the advantage of being numerically stable even if the DM density should vanish. To express the equations in a metric- and gauge-dependent way, we use `xPand` and present all derivations in `xPand.nb`. Here, we present how the equation from `xPand.nb` are implemented in `CLASS`.

# Dark Matter Mass
The interacting DM model has a DM mass given by
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]/2
```
and is implemented in `background.c` as
```C
pvecback[pba->index_bg_rho_cdm] = pba->Omega0_cdm * H0_sq / a3 * pba->cdm_f_phi0_inv / (1.0 + exp(2.0 * pba->cdm_c * pvecback_B[pba->index_bi_phi_scf]));
```
## Underflow Prevention
In `C`, the double $\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]$ underflows for $\mathfrak{c}\phi\gtrsim18$. On the one hand, the swampland conjectures predict $\mathfrak{c}\sim\mathcal{O}\left(1\right)$ and $\Delta\phi\lesssim10$, yet they make no statement about the absolute value of $\phi$. To avoid this purely numerical and not physical issue of underflow error, we use the identity
```math
\frac{1}{1+\exp(2\mathfrak{c}\phi)} = \frac{1-\tanh(\mathfrak{c}\phi)}{2}.
```
Unfortunately, this is a bit slower to compute, as it involves an exponential function and a fraction thereof, yet we trade speed for stability and reliability here.

## DM Normalisation
The dark matter mass $m0$ does not occur in `CLASS`, only the dark matter energy density $\rho_{DM}$. We must make sure that $\rho_{DM}(a=1) = \Omega_{0,DM} * H_0^2$, as otherwise, $\Omega_{0,DM}$ changes its meaning: instead of being the relative dark matter energy density today, it would be the relative dark matter energy density today multiplied by a factor $\frac{1-\tanh(\mathfrak{c}\phi_0)}{2}$.
Unfortunately, we do not know à priori which value $\phi_0$ will have. The value it reaches depends on the cosmic evolution, i.e. the dynamics. And the dynamics depend on the overall factor of DM normalisation. Therefore, we implemented a shooting method to obtain this value:
```C
{
    int need_cdm_renorm = (pba->model_cdm == 2 && pba->cdm_c != 0.0);
    double *pvecback_integration_saved = NULL;
    int cdm_renorm_max_iter = 50;
    double cdm_renorm_tol = 1.e-5;

    /* Secant method state: store previous (f, R=G(f)-f) pair */
    double secant_f_prev = 0.0, secant_R_prev = 0.0;

    /* When cdm_c == 0, f(phi) = (1-tanh(0))/2 = 0.5 for all phi,
       so f(phi_0) = 0.5 is known analytically — no iteration needed. */
    if (pba->model_cdm == 2 && pba->cdm_c == 0.0)
    {
      pba->cdm_f_phi0 = 0.5;
      pba->cdm_f_phi0_inv = 2.0;
    }

    /* Save ICs for reset across convergence iterations */
    if (need_cdm_renorm)
    {
      class_alloc(pvecback_integration_saved, pba->bi_size * sizeof(double),
                  pba->error_message);
      memcpy(pvecback_integration_saved, pvecback_integration,
             pba->bi_size * sizeof(double));
    }

    /** - perform the integration (possibly multiple times for CDM renorm) */
    for (int cdm_iter = 0;; cdm_iter++)
    {

      /* Reset ICs for iterations > 0 */
      if (cdm_iter > 0)
        memcpy(pvecback_integration, pvecback_integration_saved,
               pba->bi_size * sizeof(double));

      /* KBL: Reset derivative evaluation counter for stiffness detection */
      bpaw.derivs_call_count = 0;

      class_call_except(generic_evolver(background_derivs,
                                        loga_ini,
                                        loga_final,
                                        pvecback_integration,
                                        used_in_output,
                                        pba->bi_size,
                                        &bpaw,
                                        ppr->tol_background_integration,
                                        ppr->smallest_allowed_variation,
                                        background_timescale, //'evaluate_timescale', required by evolver_rk but not by ndf15
                                        ppr->background_integration_stepsize,
                                        pba->loga_table,
                                        pba->bt_size,
                                        background_sources,
                                        NULL, //'print_variables' in evolver_rk could be set, but, not required
                                        pba->error_message),
                        pba->error_message,
                        pba->error_message,
                        free(pvecback);
                        free(pvecback_integration); free(used_in_output); free(pvecback_integration_saved));

      /* Convergence check for CDM renormalization */
      if (!need_cdm_renorm)
        break; /* no renormalization: single pass */

      {
        double phi_0 = pba->background_table[(pba->bt_size - 1) * pba->bg_size + pba->index_bg_phi_scf];

        /* f(phi_0) = 1/(1+exp(2*c*phi_0)) == (1-tanh(c*phi_0))/2
         * (identity verified in Mathematica).
         * Using the exp form because (1-tanh)/2 underflows to 0 for c*phi_0 > 19
         * in double precision, while 1/(1+exp) is accurate for c*phi_0 up to ~354. */
        double exp_2c_phi0 = exp(2.0 * pba->cdm_c * phi_0);
        double f_new = 1.0 / (1.0 + exp_2c_phi0); /* = G(f_cur) */
        double f_cur = pba->cdm_f_phi0;
        double R_cur = f_new - f_cur; /* residual R(f_cur) = G(f_cur) - f_cur */

        class_test(f_new <= 0.0 || !isfinite(f_new), pba->error_message,
                   "CDM renormalization: f(phi_0) = %e non-positive or non-finite (phi_0=%e, c=%e)",
                   f_new, phi_0, pba->cdm_c);

        double rel_change = fabs(R_cur / f_cur);

        if (pba->background_verbose > 2)
          printf("  CDM renorm iter %d: f_cur=%.10e, G(f)=%.10e, R=%.4e, rel=%.4e, phi_0=%.6e\n",
                 cdm_iter + 1, f_cur, f_new, R_cur, rel_change, phi_0);

        if (rel_change < cdm_renorm_tol)
        {
          pba->cdm_f_phi0 = f_new;
          pba->cdm_f_phi0_inv = 1.0 + exp_2c_phi0; /* = 1/f(phi_0), for the hot path */
          if (pba->background_verbose > 1)
            printf(" -> CDM renorm converged: %d iter, f=%.10e, phi_0=%.6e\n",
                   cdm_iter + 1, f_new, phi_0);
          break;
        }

        class_test(cdm_iter >= cdm_renorm_max_iter, pba->error_message,
                   "CDM renormalization failed to converge after %d iterations (rel_change=%e, f_new=%e, f_old=%e)",
                   cdm_renorm_max_iter, rel_change, f_new, pba->cdm_f_phi0);

        /* Update strategy:
         * iter 0: full step f1 = G(f0), to seed the secant method
         * iter 1: full step f2 = G(f1), giving two (f, R) pairs
         * iter >= 2: secant method on R(f) = G(f) - f = 0
         *   f_{n+1} = f_n - R_n * (f_n - f_{n-1}) / (R_n - R_{n-1})
         * Safeguard: reject if f_{n+1} <= 0, > 1, or non-finite;
         * fall back to midpoint (f_cur + f_new) / 2 in that case. */
        {
          double f_next;

          if (cdm_iter >= 2)
          {
            /* Secant step */
            double dR = R_cur - secant_R_prev;
            double df = f_cur - secant_f_prev;
            if (fabs(dR) > 1e-30 * fabs(R_cur))
            {
              f_next = f_cur - R_cur * df / dR;
              /* Safeguard: must be physical */
              if (f_next <= 0.0 || f_next > 1.0 || !isfinite(f_next))
              {
                f_next = 0.5 * (f_cur + f_new); /* fallback: midpoint */
                if (pba->background_verbose > 2)
                  printf("  Secant safeguard: f_next=%.10e (midpoint)\n", f_next);
              }
              else if (pba->background_verbose > 2)
              {
                printf("  Secant step: f_next=%.10e\n", f_next);
              }
            }
            else
            {
              f_next = f_new; /* degenerate dR: full step */
            }
          }
          else
          {
            /* iter 0 or 1: full step to seed secant */
            f_next = f_new;
          }

          /* Store current (f, R) as "previous" for next secant step */
          secant_f_prev = f_cur;
          secant_R_prev = R_cur;

          pba->cdm_f_phi0 = f_next;
          pba->cdm_f_phi0_inv = 1.0 / f_next;
        }
      }
    }

    if (pvecback_integration_saved != NULL)
      free(pvecback_integration_saved);
  }
```


# Klein–Gordon Equation
## Background Order
The Klein–Gordon equation (KGE) is modified if the DM mass depends on the scalar field. The correct KGE is
```math
\ddot{\phi}+2aH\dot{\phi}+a^2 V\prime+a^2\rho\prime=0.
```
This is a second-order ordinary differential equation (ODE). Numerically, it is more performative to split this into a system of two first-order ODEs. Furthermore, it is also faster to express time derivatives in terms of $e$-folds, i.e. to express time derivatives as derivatives with respect to the logarithm of the scale factor, i.e. 
```math
\frac{\partial}{\partial t}=aH\frac{\partial}{\partial{\ln a}}.
```
We obtain the following system of first-order ODEs for the Klein–Gordon equation:
```math
\frac{\partial\phi}{\partial{\ln a}}=\frac{\dot{\phi}}{aH}
```
```math
\frac{\partial\dot{\phi}}{\partial{\ln a}}=-2\dot{\phi}-\frac{a}{H}\left(V^\prime+\rho^\prime\right).
```
This is implemented in `background.c` as:
```C
  if (pba->has_scf == _TRUE_)
  {
    /** - Scalar field equation: \f$ \phi'' + 2 a H \phi' + a^2 (dV + rho') = 0 \f$  (note H is wrt cosmological time)
        written as \f$ d\phi/dlna = phi' / (aH) \f$ and \f$ d\phi'/dlna = -2*phi' - (a/H) (dV + rho_prime) \f$ */
    dy[pba->index_bi_phi_scf] = y[pba->index_bi_phi_prime_scf] / a / H;
    /** - Use the pre-computed effective derivative pvecback[index_bg_dV_scf]
        (= V'_pure + coupling) from background_functions() above,
        avoiding a redundant dV_p_scf() switch + coupling_scf() evaluation. */
    if (pba->model_cdm == 2)
    {
      dy[pba->index_bi_phi_prime_scf] = -2 * y[pba->index_bi_phi_prime_scf] - a * pvecback[pba->index_bg_dV_scf] / H - a * rho_cdm_prime(pba, y[pba->index_bi_phi_scf], pvecback) / H; // rho_cdm_prime is part of the Klein–Gordon equation
    }
    else
    {
      dy[pba->index_bi_phi_prime_scf] = -2 * y[pba->index_bi_phi_prime_scf] - a * pvecback[pba->index_bg_dV_scf] / H;
    }

    /** - Check for NaN/Inf in scalar field derivatives (can happen for extreme parameter combinations) */
    class_test(isnan(dy[pba->index_bi_phi_scf]) || isinf(dy[pba->index_bi_phi_scf]) ||
                   isnan(dy[pba->index_bi_phi_prime_scf]) || isinf(dy[pba->index_bi_phi_prime_scf]),
               error_message,
               "NaN or Inf in scalar field background derivatives at a=%e, phi=%e, phi_prime=%e. "
               "This typically indicates extreme/unphysical scalar field parameters.",
               a, y[pba->index_bi_phi_scf], y[pba->index_bi_phi_prime_scf]);
  }
```
with `rho_cdm_prime` defined as
```C
double rho_cdm_prime(
    struct background *pba,
    double phi,
    double *pvecback)
{
  if (pba->model_cdm == 2) // Interacting DM model
  {
    return -pba->cdm_c * (1. + tanh(pba->cdm_c * phi)) * pvecback[pba->index_bg_rho_cdm];
  }
  // else if (pba->model_cdm == 1) // Hubbleian DM model: rho_cdm_prime is wrt the scalar field, since it's for the coupling. d rho / d H is not coupled to the scalar field.
  // {
  //   return 0.0; // pvecback[pba->index_bg_rho_cdm] / pvecback[pba->index_bg_H] * pvecback[pba->index_bg_H_prime];
  // }
  else
    return 0.;
}
```

## Klein–Gordon Perturbations
The perturbed Klein–Gordon equation is given by
```math
0=\left(-\rho{\prime\prime}-V{\prime\prime}+\square\right)\delta\phi-m\prime\cdot\delta_n+\left(\frac{1}{2}\nabla_\mu h^\nu_\nu-\nabla_\nu h^\nu_\mu\right)\nabla^\mu\phi-h^{\mu\nu}\nabla_{\mu\nu}\phi
```
with $\delta_n$ the dark matter number density perturbation and $h_{\mu\nu}$ the metric perturbation.

To implement this equation into `CLASS`, we have to express the equation in the Newtonian gauge. The Newtonian gauge presents the complication that a derivative of the [metric perturbation](https://github.com/kabeleh/iDM/wiki/Metric-Perturbations) $`\Psi`$ appears, which is not implemented in `CLASS`. We decided to solve this numerically, rather than changing the code about metric perturbations, and introduced the scalar field momentum $p=\dot{\delta\phi}-\Psi\dot{\phi}$. If we take the time-derivative of the scalar field momentum, we obtain $\dot{p}=\ddot{\delta\phi}-\dot{\Psi}\dot{\phi}-\Psi\ddot{\phi}$. This contains the term $\ddot{\phi}$ from our perturbed Klein–Gordon equation, and allows us to express the second-order Klein–Gordon ODE as the following system of two first-order ODEs:
```math
\dot {\delta\phi} = p + \varphi\dot{\phi}
```
```math
\dot{p} = \ddot{\delta\phi} - \dot{\Psi}\dot{\phi} -\Psi\ddot{\phi}
```
```math
\quad=-2 \mathcal{H} p-\left(a^2V{\prime\prime}+a^2m{\prime\prime}n-\partial_i\partial^i\right)\delta\phi-a^2m\prime\delta n+3\dot{\varphi}\dot{\phi}-a^2\Psi\left(V\prime+m\prime n \right)
```
This is implemented in `pertubrations.c` as 
```C

    if (pba->has_scf == _TRUE_)
    {

      /** - ----> field value */

      dy[pv->index_pt_phi_scf] = y[pv->index_pt_mom_scf] + pvecback[pba->index_bg_phi_prime_scf] * pvecmetric[ppw->index_mt_psi];

      /** - ----> Klein Gordon equation **/

      dy[pv->index_pt_mom_scf] = -2. * a_prime_over_a * y[pv->index_pt_mom_scf]                             //-2Hp
                                 - y[pv->index_pt_phi_scf] * (k2 + a2 * pvecback[pba->index_bg_ddV_scf])    // -(k^2 + a^2 d^2V) delta_phi
                                 - metric_continuity * pvecback[pba->index_bg_phi_prime_scf]                // +3 Psi_prime * phi_prime (Psi in xPand = phi in CLASS)
                                 - 2 * a2 * pvecmetric[ppw->index_mt_psi] * pvecback[pba->index_bg_dV_scf]; // -2a^2 Psi V' (phi in xPand = psi in CLASS)
      if (pba->model_cdm == 2)                                                                              // KBL: for interacting DM, additional terms appear in the KG perturbation equation
      {
        cosh_c_phi = cosh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]);
        tanh_c_phi = tanh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]);                                                                                                                                                                                                                                                                                                                                                                  // this is used 4 times. Compute it once and reuse it for performance boost.
        dy[pv->index_pt_mom_scf] += -a2 * (pvecback[pba->index_bg_rho_cdm] * ((16 * pba->cdm_c * pba->cdm_c * cosh_c_phi * sinh(pba->cdm_c * pvecback[pba->index_bg_phi_scf])) / (6 * cosh_c_phi * cosh_c_phi + 2 * cosh_c_phi * cosh(3 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]) - 2 * sinh(2 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]) - sinh(4 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]))) * y[pv->index_pt_phi_scf] // -a^2 m'' n delta_phi
                                           - pba->cdm_c * (1 + tanh_c_phi) * pvecback[pba->index_bg_rho_cdm] * y[pv->index_pt_delta_cdm]                                                                                                                                                                                                                                                                                                  // -a^2 m' delta_n, using m'/m = c (1 + tanh(c phi)) and delta_cdm = delta_n/n
                                           + 2 * pvecmetric[ppw->index_mt_psi] * pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh_c_phi)));                                                                                                                                                                                                                                                                                     //-2a^2 psi *  m' n, Psi in CLASS = phi in xPand
      }
    }
```
In order to avoid calling `cosh()` and `tanh()` six time for each evaluation, we added the variables
```C
double cosh_c_phi = cosh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]);
double tanh_c_phi = tanh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]); 
```
In the second-last line, we expressed $`-a^2m\prime\delta n`$ as $`-a^2mn\frac{m\prime}{m}\frac{\delta n}{n}`$ to make use of `rho_cdm` (to get $m_0$) and `delta_cdm`$=\frac{\delta n}{n}$.

For consistency, we remove the scalar field velocity entirely from the source code and expressed all equations in terms of the scalar field momentum, i.e. we used $p=\dot{\delta\phi}-\Psi\dot{\phi}$. This change makes the code slightly shorter in several places, since it cancels $\Psi\dot{\phi}$-terms that appear, for instance, in the Einstein source terms.

# Einstein Source Equations
The scalar field and dark matter density and pressure (perturbations) are derived from the stress–energy tensor. `CLASS` uses the formalism by Ma & Bertschinger ([arXiv:astro-ph/9506072](https://arxiv.org/abs/astro-ph/9506072)), which derives the Einstein source equations from the traceless stress–energy tensor $`\Sigma_\mu^\nu=T_\mu^\nu-\delta_\mu^\nu T_\rho^\rho/3`$.

From the $T_0^0$-term we obtain the dark matter density $\rho=mn$ and its perturbation $\delta\rho_{DM}\frac{1}{3}\left(m\delta_n+nm\prime\delta\phi\right)$ with $n$ the DM number density and $m$ the DM mass, and the scalar field density $\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}^2}{a^2}+V\left(\phi\right)\right)$ with its perturbation $\delta\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}\delta\dot{\phi}}{a^2}-\frac{\dot{\phi}^2\dot{\Psi}}{a^2}+\delta\phi V\prime\right)$, which we express in terms of the scalar field momentum $p = \dot {\delta\phi} - \Psi\dot{\phi}$ as $\delta\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}p}{a^2}+\delta\phi V\prime\right)$.

## $`\bar{\rho}`$ and $`\bar{p}`$
In `CLASS`, the dark matter density is implemented in `background.c` as presented at the beginning of this page. The scalar field background density remains unchanged compared to the non-interacting case, i.e. with the kinetic energy term `double KE = phi_prime * phi_prime / (2 * a2);` we have
```C
pvecback[pba->index_bg_rho_scf] = (KE + V_phi) / 3.; // energy of the scalar field
```
The same holds for the scalar field background pressure:
```C
pvecback[pba->index_bg_p_scf] = (KE - V_phi) / 3.;   // pressure of the scalar field
```

`CLASS` would then go on and add those contributions to the radiation and matter density as a split into a relativist and a non-relativistic contribution:
```C
    rho_r += 3. * pvecback[pba->index_bg_p_scf];                                   // field pressure contributes radiation
    rho_m += pvecback[pba->index_bg_rho_scf] - 3. * pvecback[pba->index_bg_p_scf]; // the rest contributes matter
```
We assume that this behaviour makes sense if there is for example an additional scalar field present in the early Universe. However, in our case the scalar field is dark energy, which constitutes its very own (and dominant!) class of energy contribution. _With_ the contribution, i.e. if not commented out, $\Omega_m\sim3$, which is of course way too much. Therefore, we commented out those contributions.

## $`\delta{\rho}`$ and $`\delta{p}`$
Changes are necessary to `perturbations.c`:

### Dark Matter Mass Density
Since there is no DM mass term $m$ implemented in `CLASS`, we express $nm\prime=\frac{nm\prime}{nm}nm=\frac{m\prime}{m}\rho$ and implement the dark matter mass density perturbation $\delta\rho_{DM}=\frac{1}{3}\left(m\delta_n+nm\prime\delta\phi\right)$ as
```C
/* cdm contribution */
    if (pba->has_cdm == _TRUE_)
    {
      ppw->delta_rho += ppw->pvecback[pba->index_bg_rho_cdm] * y[ppw->pv->index_pt_delta_cdm]; // contribution to total perturbed stress-energy
      if (pba->model_cdm == 1)                                                                 // Hubbleian DM model KBL
      {
        ppw->delta_rho += ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pvecback[pba->index_bg_H_prime] / ppw->pvecback[pba->index_bg_H];
      }
      else if (pba->model_cdm == 2)
      {
        ppw->delta_rho += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
      }
      /* else standard CDM */
      if (ppt->gauge == newtonian)
        ppw->rho_plus_p_theta = ppw->rho_plus_p_theta + ppw->pvecback[pba->index_bg_rho_cdm] * y[ppw->pv->index_pt_theta_cdm]; // contribution to total perturbed stress-energy

      ppw->rho_plus_p_tot += ppw->pvecback[pba->index_bg_rho_cdm];

      if (ppt->has_source_delta_m == _TRUE_)
      {
        delta_rho_m += ppw->pvecback[pba->index_bg_rho_cdm] * y[ppw->pv->index_pt_delta_cdm]; // contribution to delta rho_matter
        if (pba->model_cdm == 1)                                                              // Hubbleian DM model KBL
        {
          delta_rho_m += ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pvecback[pba->index_bg_H_prime] / ppw->pvecback[pba->index_bg_H];
        }
        else if (pba->model_cdm == 2)
        {
          delta_rho_m += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
        }
        rho_m += ppw->pvecback[pba->index_bg_rho_cdm];
      }
      if ((ppt->has_source_delta_m == _TRUE_) || (ppt->has_source_theta_m == _TRUE_))
      {
        if (ppt->gauge == newtonian)
          rho_plus_p_theta_m += ppw->pvecback[pba->index_bg_rho_cdm] * y[ppw->pv->index_pt_theta_cdm]; // contribution to [(rho+p)theta]_matter
        rho_plus_p_m += ppw->pvecback[pba->index_bg_rho_cdm];
      }
    }
```
### Scalar Field Density Perturbations
The scalar field density perturbation in terms of the scalar field momentum $\delta\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}p}{a^2}+\delta\phi V\prime\right)$ is implemented as
```C
delta_rho_scf = 1. / 3. *
                        (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_mom_scf] + ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf]); // KBL: This is the correct form also for interacting DM.
```
### Scalar Field Pressure Perturbations
The scalar field pressure perturbations can be expressed in terms of the scalar field momentum as $\delta P_\phi=\frac{1}{3}\left(\frac{\dot{\phi}p}{a^2}-\delta\phi V\prime\right)$ and is implemented in `perturbations.c` for the Newtonian gauge as
```C
delta_p_scf = 1. / 3. *
                      (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_mom_scf] - ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf]); // KBL: This is the correct form also for interacting DM.
      
```


# Velocity Dispersion Equation
From the stress–energy tensor $`T^{\mu \nu}  = \frac{2}{\sqrt{-g}}\frac{\delta\left(\sqrt{-g} L \right)}{\delta g_ {\mu \nu}}`$ we can obtain a vector equation from the conservation equation $`\nabla_\mu T^{\mu \nu}=0`$. However, vector perturbations are not implemented in `CLASS`. Nevertheless, we can take the derivative of this equation to obtain a scalar equation: the velocity dispersion.
```math
0=\partial_\eta\theta+\mathcal{H}\theta+\Box\Psi+\frac{m^\prime}{m}\left(\theta\dot{\phi}+\Box\delta\phi\right).
```
In `CLASS`, we implement this equation as
```C
dy[pv->index_pt_theta_cdm] = -a_prime_over_a * y[pv->index_pt_theta_cdm] + metric_euler; /* cdm velocity */
        // KBL scalar field interaction contribution
        if (pba->model_cdm == 2)
        {
          dy[pv->index_pt_theta_cdm] += (pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * (-k2 * y[pv->index_pt_phi_scf] + y[pv->index_pt_theta_cdm] * pvecback[pba->index_bg_phi_prime_scf]);
        }
```