This model is inspired by swampland conjectures. By combining the weak gravity conjecture with the Festina Lente Bound, a constraint on the dark matter mass of $`m\geq\sqrt{3}H`$ can be obtained:

```math
m^4\gtrsim6\left(gqM H\right)^2
```
```math
    m\leq\sqrt{2}gq\left(M\right)^{\frac{d-2}{2}}
```
```math
    \Rightarrow m\leq\sqrt{2/6}\frac{m^2}{H}
```
```math
    \Rightarrow m\geq\sqrt{3}H
```
We take this as inspiration for the Ansatz that $`m=\sqrt{3}H`$. To implement this it into `CLASS` comes with a slight complication: $H$ depends on the DM density $\rho$ itself. To find the correct value, we use an iterative approach that saturates when $H$ has the correct value. In order to achieve this, we added the following code above the line `pvecback[pba->index_bg_H] = sqrt(rho_tot - pba->K / a / a);` in `background.c`:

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

# Perturbations
The DM perturbations are given by
```math
\delta\rho=\rho\left(\frac{\delta n}{n}+\frac{m\prime}{m}H\prime\right)
```
and implemented as the contribution
```C
ppw->pvecback[pba->index_bg_rho_cdm] * ppw->pvecback[pba->index_bg_H_prime] / ppw->pvecback[pba->index_bg_H];
```
to `delta_cdm`, `ppw->delta_rho`, and `delta_rho_m` in `perturbations.c`.

## Velocity Dispersion Equation
From the stress–energy tensor $`T^{\mu \nu}  = \frac{2}{\sqrt{-g}}\frac{\delta\left(\sqrt{-g} L \right)}{\delta g_ {\mu \nu}}`$ we can obtain a vector equation from the conservation equation $`\nabla_\mu T^{\mu \nu}=0`$. However, vector perturbations are not implemented in `CLASS`. Nevertheless, we can take the derivative of this equation to obtain a scalar equation: the velocity dispersion.
```math
0=\partial_\eta\theta+\mathcal{H}\theta+\Box\Psi
+\frac{\mathcal{H}^\prime}{\mathcal{H}}\left(-\Psi^\prime-3\Phi^\prime+\theta\right)
-\left(\frac{\mathcal{H}^\prime}{\mathcal{H}}\right)^2\left(1-2\Psi\right)
+2\mathcal{H}^\prime\left(1-2\Psi\right)
+\frac{\mathcal{H}^{\prime\prime}}{\mathcal{H}}\left(1-2\Psi\right).
```
In `CLASS`, we implement this equation as
```C
dy[pv->index_pt_theta_cdm] = -a_prime_over_a * y[pv->index_pt_theta_cdm] + metric_euler; /* cdm velocity */
        if (pba->model_cdm == 1)
        {
          // HDM contribution
          dy[pv->index_pt_theta_cdm] -= (a_primeprime_over_a - pow(a_prime_over_a, 2)) / a_prime_over_a * (y[pv->index_pt_theta_cdm] - 4 * ppw->pvecmetric[ppw->index_mt_phi_prime])                                                                                       // H'/H(-Psi'-3Phi'+Theta);
                                        - pow((a_primeprime_over_a - pow(a_prime_over_a, 2)) / a_prime_over_a, 2) * (1 - 2 * pvecmetric[ppw->index_mt_psi])                                                                                                                //-(H'/H)^2(1-2Psi)
                                        + (a_primeprime_over_a - pow(a_prime_over_a, 2)) * (2 - 4 * pvecmetric[ppw->index_mt_psi])                                                                                                                                         //+2H'(1-2Psi)
                                        + (1 - 2 * pvecmetric[ppw->index_mt_psi]) / 2 / pvecback[pba->index_bg_rho_tot] * (                                                                                                                                                //(1-2Psi)/2rho_tot * [ ... ]
                                                                                                                              -3 * (pvecback[pba->index_bg_rho_tot] + pvecback[pba->index_bg_p_tot]) * (a_primeprime_over_a - pow(a_prime_over_a, 2))                      //-3(rho_tot+p_tot)H'
                                                                                                                              - 3 * a_prime_over_a * pvecback[pba->index_bg_p_tot_prime]                                                                                   //-3H p_tot'
                                                                                                                              + 9 * pow(a_prime_over_a, 2) * (pvecback[pba->index_bg_rho_tot] + pvecback[pba->index_bg_p_tot])                                             //+9H^2(rho_tot+p_tot)
                                                                                                                              - 9 * pow(a_prime_over_a, 2) * pow(pvecback[pba->index_bg_p_tot] + pvecback[pba->index_bg_rho_tot], 2) / pvecback[pba->index_bg_rho_tot] / 2 //-9H^2(rho_tot+p_tot)^2/2rho_tot
                                                                                                                          );
        }
```
In `CLASS`, the quantity $\Psi^\prime$ is not implemented. However, for pressureless dark matter $\Psi=\Phi$, and accordingly $\Psi^\prime=\Phi^\prime$ holds.

Furthermore, we used $H=\frac{a^\prime}{a}$ and $`H^\prime=\frac{a^{\prime\prime}}{a}-\left(\frac{a^\prime}{a}\right)^2`$ to use the `a_prime_over_a` and `a_primeprime_over_a` quantities from `CLASS` directly.

For the second derivative of the Hubble parameter, we used the first and second Friedmann equation (the continuity equation), to express $\frac{H^{\prime\prime}}{H}$ in terms of the density and the pressure:
We start with the first Friedmann equation
```math
H^2=\rho/3
```
and take the time derivative to find
```math
H^\prime=\rho^\prime/6H.
```
Then, we take the second time derivative of this quantity, which yields
```math
H^{\prime\prime}=\frac{\rho^{\prime\prime}}{6H}-\frac{\rho^{\prime}H^{\prime}}{6H^2}.
```
Dividing by $H$ yields
```math
\frac{H^{\prime\prime}}{H}=\frac{\rho^{\prime\prime}}{2\rho}-\frac{\left(\rho^{\prime}\right)^2}{4\rho^2}.
```
Next, we use the continuity equation $`\rho^\prime=-3H\left(\rho+p\right)`$ and take the time derivative, which yields
```math
\rho^{\prime\prime}=-3H^\prime\left(\rho+p\right)-3H\left(\rho^\prime+p^\prime\right).
```
Bringing everything together then yields the quantity we implemted in `CLASS`:
```math
\frac{H^{\prime\prime}}{H}=\frac{-3H^\prime\left(\rho+p\right)}{2\rho}-\frac{3Hp^\prime}{2\rho}+\frac{9H^2\left(\rho+p\right)}{2\rho}-\frac{9H^2\left(\rho+p\right)^2}{4\rho^2}.
```