# Dark Matter Mass
The interacting DM model has a DM mass given by
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]
```
and is implemented in `background.c` as
```C
pvecback[pba->index_bg_rho_cdm] = pba->Omega0_cdm * pow(pba->H0, 2) / pow(a, 3) * (1 - tanh(pba->cdm_c * pvecback_B[pba->index_bi_phi_scf]));
```
# Background Equations of Motion
The general equations of motion are derived in an abstract, metric-independent way in the comprehensively annotated `Mathematica` notebook `xPert.nb`. To implement the equations into `CLASS`, the equations had to be expressed for a flat metric and a gauge. To achieve this, we have a second `Mathematica` notebook, using `xPand`, where we can choose a metric as well as a gauge to express our equations.

We implemented everything in the Newtonian gauge, as this one allows for a numerically vanishing dark matter mass. The Newtonian gauge assures numerical stability in this edge case. Furthermore, time derivatives are expressed as derivatives with respect to the logarithm of the scale factor, as it is computationally favourable to compute in terms of $e$-foldings, i.e. the replacement 
```math
\frac{\partial}{\partial t}=aH\frac{\partial}{\partial{\ln a}}
```
has to be taken into account.

## Klein–Gordon Equation
The Klein–Gordon equation (KGE) is modified if the DM mass depends on the scalar field. The correct KGE is
```math
\ddot{\phi}+2aH\dot{\phi}+a^2 V\prime+a^2\rho\prime=0.
```
This is a second-order ordinary differential equation (ODE). Numerically, it is more performative to split this into a system of two first-order ODEs. Furthermore, it is also faster to express time derivatives in terms of $e$-folds, i.e. to use
```math
\frac{\partial}{\partial t}=aH\frac{\partial}{\partial{\ln a}}.
```
This yields
```math
\frac{\partial\phi}{\partial{\ln a}}=\frac{\dot{\phi}}{aH}
```

```math
\frac{\partial\dot{\phi}}{\partial{\ln a}}=-2\dot{\phi}-\frac{a}{H}\left(V^\prime+\rho^\prime\right)
```
and is implemented in `background.c` as follows:
```C
  if (pba->has_scf == _TRUE_)
  {
    /** - Scalar field equation: \f$ \phi'' + 2 a H \phi' + a^2 (dV + rho') = 0 \f$  (note H is wrt cosmological time)
        written as \f$ d\phi/dlna = phi' / (aH) \f$ and \f$ d\phi'/dlna = -2*phi' - (a/H) (dV + rho_prime) \f$ */
    dy[pba->index_bi_phi_scf] = y[pba->index_bi_phi_prime_scf] / a / H;
    if (pba->model_cdm == 2)
    {
      dy[pba->index_bi_phi_prime_scf] = -2 * y[pba->index_bi_phi_prime_scf] - a * dV_scf(pba, y[pba->index_bi_phi_scf], pvecback) / H // KBL: Added pvecback in dV_scf for coupling
                                        - a * rho_cdm_prime(pba, y[pba->index_bi_phi_scf], pvecback) / H;                             // rho_cdm_prime is part of the Klein–Gordon equation
    }
    else
    {
      dy[pba->index_bi_phi_prime_scf] = -2 * y[pba->index_bi_phi_prime_scf] - a * dV_scf(pba, y[pba->index_bi_phi_scf], pvecback) / H;
    }
  }
```

# Perturbations
We derive all perturbation equation in the commented `Mathematica` notebooks `xpert.nb` (in a metric- and gauge-independent abstract form) and `xPand.nb` (where we choose a flat Friedmann–Lemaître background and the Newtonian gauge). Here, we demonstrate the implementations into `CLASS`.

## Klein–Gordon Perturbations
The perturbed Klein–Gordon equation is given by
```math
0=\left(-\rho{\prime\prime}-V{\prime\prime}+\square\right)\delta\phi-m\prime\cdot\delta_n+\left(\frac{1}{2}\nabla_\mu h^\nu_\nu-\nabla_\nu h^\nu_\mu\right)\nabla^\mu\phi-h^{\mu\nu}\nabla_{\mu\nu}\phi
```
with $\delta_n$ the dark matter number density perturbation and $h_{\mu\nu}$ the metric perturbation.

To implement this equation into `CLASS`, we have to express the equation in a gauge. We choose the Newtonian gauge, which offers the advantage of being numerically stable even if the DM density should vanish, yet presents the complication that a derivative of the [metric perturbation](https://github.com/kabeleh/iDM/wiki/Metric-Perturbations) $`\Psi`$ appears, which is not implemented in `CLASS`. We decided to solve this numerically, rather than changing the code about metric perturbations, and introduced the scalar field momentum $p=\dot{\delta\phi}-\Psi\dot{\phi}$. If we take the time-derivative of the scalar field momentum, we obtain $\dot{p}=\ddot{\delta\phi}-\dot{\Psi}\dot{\phi}-\Psi\ddot{\phi}$. This contains the term $\ddot{\phi}$ from our perturbed Klein–Gordon equation, and allows us to express the second-order Klein–Gordon ODE as the following system of two first-order ODEs:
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
dy[pv->index_pt_phi_scf] = y[pv->index_pt_mom_scf] + pvecback[pba->index_bg_phi_prime_scf] * pvecmetric[ppw->index_mt_psi];

      /** - ----> Klein Gordon equation **/

      dy[pv->index_pt_mom_scf] = -2. * a_prime_over_a * y[pv->index_pt_mom_scf]                          //-2Hp
                                 - y[pv->index_pt_phi_scf] * (k2 + a2 * pvecback[pba->index_bg_ddV_scf]) // -(k^2 + a^2 d^2V) delta_phi
                                 - metric_continuity * pvecback[pba->index_bg_phi_prime_scf]             // +3 Psi * phi_prime (Psi in xPand = phi in CLASS)
                                 - a2 * pvecmetric[ppw->index_mt_psi] * pvecback[pba->index_bg_dV_scf];  // -a^2 Psi V' (phi in xPand = psi in CLASS)
      if (pba->model_cdm == 2)                                                                           // KBL: for interacting DM, additional terms appear in the KG perturbation equation
      {
        dy[pv->index_pt_mom_scf] += -a2 * (pvecback[pba->index_bg_rho_cdm] * ((16 * pba->cdm_c * pba->cdm_c * cosh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]) * sinh(pba->cdm_c * pvecback[pba->index_bg_phi_scf])) / (6 * cosh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]) * cos(pba->cdm_c * pvecback[pba->index_bg_phi_scf]) + 2 * cosh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]) * cos(3 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]) - 2 * sinh(2 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]) - sinh(4 * pba->cdm_c * pvecback[pba->index_bg_phi_scf]))) * y[pv->index_pt_phi_scf] // -a^2 m'' n delta_phi
                                           - 2 * pba->cdm_c / (1 + cosh(2 * pba->cdm_c * pvecback[pba->index_bg_phi_scf])) * y[pv->index_pt_delta_cdm]                                                                                                                                                                                                                                                                                                                                                                                                                                                  // -a^2 m' delta_n);
                                           + 2 * pvecmetric[ppw->index_mt_psi] * pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * pvecback[pba->index_bg_phi_scf]))));                                                                                                                                                                                                                                                                                                                                                                                                           //-2a^2 psi * (V' + m' n), Psi in CLASS = phi in xPand
      }
```
For consistency, we remove the scalar field velocity entirely from the source code and expressed all equations in terms of the scalar field momentum, i.e. we used $p=\dot{\delta\phi}-\Psi\dot{\phi}$. This change makes the code slightly shorter in several places, since it cancels $\Psi\dot{\phi}$-terms that would be there otherwise. For example, the change in scalar field density and pressure change from 
```C
delta_rho_scf = 1. / 3. *
                        (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_phi_prime_scf] + ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf] - 1. / a2 * pow(ppw->pvecback[pba->index_bg_phi_prime_scf], 2) * psi); 
delta_p_scf = 1. / 3. *
                      (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_phi_prime_scf] - ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf] - 1. / a2 * pow(ppw->pvecback[pba->index_bg_phi_prime_scf], 2) * psi);
```
to
```C
delta_rho_scf = 1. / 3. *
                        (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_mom_scf] + ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf]);
delta_p_scf = 1. / 3. *
                      (1. / a2 * ppw->pvecback[pba->index_bg_phi_prime_scf] * y[ppw->pv->index_pt_mom_scf] - ppw->pvecback[pba->index_bg_dV_scf] * y[ppw->pv->index_pt_phi_scf]);
      
```
This agrees with our derivation of the scalar field and dark matter density and pressure terms, which we derive in `Mathematica`. These terms stem from the stress–energy tensor. `CLASS` uses the formalism by Ma & Bertschinger (arXiv:astro-ph/9506072), which derives those terms—the Einstein source equations—from the traceless stress–energy tensor $`\Sigma_\mu^\nu=T_\mu^\nu-\delta_\mu^\nu T_\rho^\rho/3`$.
### Einstein Source Equations
From the $T_0^0$ term we obtain the dark matter density $\rho=mn$ and its perturbation $\delta\rho_{DM}\frac{1}{3}\left(m\delta_n+nm\prime\delta\phi\right)$ with $n$ the DM number density and $m$ the DM mass, and the scalar field density $\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}^2}{a^2}+V\left(\phi\right)\right)$ with its perturbation $\delta\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}\delta\dot{\phi}}{a^2}-\frac{\dot{\phi}^2\dot{\Psi}}{a^2}+\delta\phi V\prime\right)$, which we express in terms of the scalar field momentum $p = \dot {\delta\phi} - \Psi\dot{\phi}$ as $\delta\rho_\phi=\frac{1}{3}\left(\frac{\dot{\phi}p}{a^2}+\delta\phi V\prime\right)$.

In `CLASS`, the dark matter density is implemented in `background.c` as presented at the beginning of this page, and the scalar field background density remains unchanged compared to the non-interacting case, i.e.
```C
pvecback[pba->index_bg_rho_scf] = (phi_prime * phi_prime / (2 * a * a) + V_scf(pba, phi)) / 3.;
```
However, changes are necessary for the perturbations:

The dark matter mass density perturbation $\delta\rho_{DM}=\frac{1}{3}\left(m\delta_n+nm\prime\delta\phi\right)$ is implemented as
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
Since there is no DM mass term $m$ implemented in `CLASS`, we express $nm\prime=\frac{nm\prime}{nm}nm=\frac{m\prime}{m}\rho$.

## Velocity Dispersion Equation
From the stress–energy tensor $`T^{\mu \nu}  = \frac{2}{\sqrt{-g}}\frac{\delta\left(\sqrt{-g} L \right)}{\delta g_ {\mu \nu}}`$ we can obtain a vector equation from the conservation equation $`\nabla_\mu T^{\mu \nu}=0`$. However, vector perturbations are not implemented in `CLASS`. Nevertheless, we can take the derivative of this equation to obtain a scalar equation: the velocity dispersion.
```math
0=\partial_\eta\theta+\mathcal{H}\theta+\Box\varphi+\frac{m^\prime}{m}\left(\theta\dot{\phi}+\Box\delta\phi\right).
```
In `CLASS`, we implement this equation as
```C
dy[pv->index_pt_theta_cdm] = -a_prime_over_a * y[pv->index_pt_theta_cdm] + metric_euler; /* cdm velocity */
        // KBL scalar field interaction contribution
        if (pba->model_cdm == 2)
        {
          dy[pv->index_pt_theta_cdm] += (pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * (k2 * y[pv->index_pt_phi_scf] + y[pv->index_pt_theta_cdm] * pvecback[pba->index_bg_phi_prime_scf]);
        }
```

```C
if (pba->has_cdm == _TRUE_)
      {
        delta_cdm += ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pv->y[ppw->pv->index_pt_delta_cdm];
        if (pba->model_cdm == 1) // Hubbleian DM model KBL
        {
          delta_cdm += ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pvecback[pba->index_bg_H_prime] / ppw->pvecback[pba->index_bg_H];
        }
        else if (pba->model_cdm == 2) // interacting DM model
        {
          delta_cdm += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
        }
        rho_cdm += ppw->pvecback[pba->index_bg_rho_cdm];
      }
```
```C
ppw->delta_rho += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
delta_rho_m += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
```
```C
_set_source_(ppt->index_tp_delta_cdm) += y[ppw->pv->index_pt_phi_scf] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf])));
```
```C
dy[pv->index_pt_theta_cdm] += k2 * y[pv->index_pt_phi_scf] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) - y[pv->index_pt_theta_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * pvecback[pba->index_bg_phi_prime_scf];
```