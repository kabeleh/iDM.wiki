# Hubbleian Dark Matter
This model is inspired by swampland conjectures. By combining the weak gravity conjecture with the Festina Lente Bound, a constraint on the dark matter mass of $`m\geq\sqrt{3}H`$ can be obtained:

```math
m^4\gtrsim6\left(gqM_\textnormal{P} H\right)^2
```
```math
    m\leq\sqrt{2}gq\left(M_{\textnormal{P};d}\right)^{\frac{d-2}{2}}
```
```math
    \Rightarrow m\leq\sqrt{\frac{2}{6}}\frac{m^2}{H}
```
```math
    \Rightarrow m\geq\sqrt{3}H
```
We take this as inspiration for the Ansatz that $`m=\sqrt{3}H`$. To implement this it into `CLASS` comes with a slight complication: $H$ depends on $\rho_\textnormal{CDM}$ itself. To find the correct value, we use an iterative approach that saturates when $H$ has the correct value. To achieve this, we added the following code above the line `pvecback[pba->index_bg_H] = sqrt(rho_tot - pba->K / a / a);` in `background.c`:

```C
  if (pba->has_cdm == _TRUE_ && pba->model_cdm == 1)
  {
    /* KBL
     * rho_CDM can only be computed after H is known, for which rho_tot is needed
     * Since H depends on rho_CDM and rho_CDM depends on H, we must find the correct value iteratively
     */
    const double tol = 1.0e-12; // in the synchronous gauge, the minimum CDM value is e-10, so we should at least be that precises
    const int max_iter = 100;   // avoid infinite loops
    int iter = 0;
    double rho_cdm_old = 0;
    double temp_H = sqrt(fmax(0.0, rho_tot - pba->K / a / a));
    if (temp_H <= 0.0)
    {
      temp_H = pba->H0;
    }
    double rho_cdm_new = sqrt(3) * pba->Omega0_cdm * temp_H * pba->H0 / pow(a, 3);
    double temp_rho_tot = rho_tot;
    while (iter < max_iter && fabs(rho_cdm_new - rho_cdm_old) >= tol)
    {
      temp_rho_tot = temp_rho_tot - rho_cdm_old + rho_cdm_new;
      rho_cdm_old = sqrt(3) * pba->Omega0_cdm * temp_H * pba->H0 / pow(a, 3);
      temp_H = sqrt(temp_rho_tot - pba->K / a / a);
      rho_cdm_new = sqrt(3) * pba->Omega0_cdm * temp_H * pba->H0 / pow(a, 3);
      iter++;
    }
    rho_tot += rho_cdm_new;
    pvecback[pba->index_bg_rho_cdm] = rho_cdm_new;
    p_tot += 0.;
    rho_m += pvecback[pba->index_bg_rho_cdm];
    // printf(" Converged for rho_cdm in %d iterations to %e while H=%e \n", iter, rho_cdm_new, temp_H);
  }
```

## Perturbations
The DM perturbations are given by $\delta\rho=\rho_\text{CDM}\left(\frac{\delta n}{n}+\frac{m^\prime}{m}H^\prime\right)$ and implemented as the contribution `ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pvecback[pba->index_bg_H_prime] / ppw->pvecback[pba->index_bg_H];` to `delta_cdm`, `ppw->delta_rho`, and `delta_rho_m`.