# Dark Matter Mass
The interacting DM model has a DM mass given by
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]
```
and is implemented in `background.c` as
```C
pvecback[pba->index_bg_rho_cdm] = pba->Omega0_cdm * pow(pba->H0, 2) / pow(a, 3) * (1 - tanh(pba->cdm_c * pvecback_B[pba->index_bi_phi_scf]));
```
# Equations of Motion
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
We derive all perturbation equation in the commented `Mathematica` notebooks. Here, we demonstrate the implementations into `CLASS`.
The perturbed Klein–Gordon equation is given by
```math
0=\left(-\rho{\prime\prime}-V{\prime\prime}+\square\right)\delta\phi-m\prime\cdot\delta_n+\left(\frac{1}{2}\nabla_\mu h^\nu_\nu-\nabla_\nu h^\nu_\mu\right)\nabla^\mu\phi-h^{\mu\nu}\nabla_{\mu\nu}\phi
```
with $\delta_n$ the dark matter number density perturbation and $h_{\mu\nu}$ the metric perturbation. To implement this equation into `CLASS`, we have to express the equation in a gauge. We choose the Newtonian gauge, which has the advantage of being numerically stable even if the DM density should vanish, yet present the complication that a time derivative of the metric perturbation `\Psi` appears, which is not implemented in `CLASS`.

`pertubrations.c`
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