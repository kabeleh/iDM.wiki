The interacting DM model has a DM mass given by
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]
```
and is implemented in `background.c` as
```C
pvecback[pba->index_bg_rho_cdm] = pba->Omega0_cdm * pow(pba->H0, 2) / pow(a, 3) * (1 - tanh(pba->cdm_c * pvecback_B[pba->index_bi_phi_scf]));
```

# Background Equations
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
    /** - Scalar field equation: \f$ \phi'' + 2 a H \phi' + a^2 dV = 0 \f$  (note H is wrt cosmological time)
        written as \f$ d\phi/dlna = phi' / (aH) \f$ and \f$ d\phi'/dlna = -2*phi' - (a/H) dV \f$ */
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

# Pertubrations
We derive all perturbation equation in the commented `Mathematica` notebooks. Here, we demonstrate the implementations into `CLASS`.
The perturbed Klein–Gordon equation

`pertubrations.c`
```C
delta_cdm += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
ppw->delta_rho += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
delta_rho_m += ppw->pvecback[pba->index_bg_rho_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * ppw->pv->y[ppw->pv->index_pt_phi_scf];
```
```C
_set_source_(ppt->index_tp_delta_cdm) += y[ppw->pv->index_pt_phi_scf] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf])));
```
```C
dy[pv->index_pt_theta_cdm] += k2 * y[pv->index_pt_phi_scf] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) - y[pv->index_pt_theta_cdm] * (-pba->cdm_c * (1 + tanh(pba->cdm_c * ppw->pvecback[pba->index_bg_phi_scf]))) * pvecback[pba->index_bg_phi_prime_scf];
```