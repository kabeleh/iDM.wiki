# Motivation

Quintessence models can exhibit tracking behaviour at early times, where the equation of state satisfies $\omega_\phi = \omega_{\text{background}}$ and the energy density **tracks** the energy density of the background, which we assume to be radiation dominated at early times in our implementation. If an attractor exists, we can solve for the initial conditions $\phi_{\text{ini}}$ and $\dot{\phi}_{\text{ini}}$. This avoids shooting and saves some computation time in the MCMC.

# Derivation

The tracking condition follows from [Copeland et al. (1998, arXiv:gr-qc/9711068)](https://arxiv.org/abs/gr-qc/9711068). For a tracking attractor, the scalar field energy density is related to the background via:

$$\rho_\phi = \rho_{\text{background}} \frac{3\gamma}{\lambda^2(1 - 3\gamma/\lambda^2)},$$

where $\gamma = 1 + \omega$ is the adiabatic index of the background ($\gamma = 4/3$ for radiation), and $\lambda = -V'/V$ is the dimensionless slope of the potential.

From the attractor condition $\dot{\phi}^2 = 2V(1 + \omega)/(1 - \omega)$, we derive:

$$\phi_{\text{ini}}^\prime = a\sqrt{\rho_{\text{tracking}}(1 + \omega)}.$$

For the field value $\phi_{\text{ini}}$, we solve:

$$2V(\phi) = \rho_{\text{tracking}}(1 - \omega)$$

This is potential-dependent and may not always yield closed-form solutions. In our `Mathematica` notebook `Attractor Solutions.nb` we derive the large- and small-field attractors, which we implement or approximate in `background.c` in `CLASS`.

# Implementation

The implementation is controlled by the flag `attractor_ic_scf`. When enabled, it computes $\phi_{\text{ini}}$ and $\phi_{\text{ini}}^\prime$ based on the potential type.

## Setup
We first retrieve the potential parameters from the user input and set the background to be radiation dominated.
```C
      double c1 = pba->scf_parameters[0];
      double c2 = pba->scf_parameters[1];
      double c3 = pba->scf_parameters[2];
      double c4 = pba->scf_parameters[3];

      double scf_gamma = 4. / 3.;        // radiation domination
      double omega_background = 1. / 3.; // radiation domination

      double rho_background = rho_rad; // assuming only radiation at initial time
      double rho_tracking = 0.;
```
## Potential-Specific Branches
Each potential has their own attractor solution (or no tracking behaviour).
### Power-Law Potential
```math
V=c^{4 - p} \phi^p
```
This potential does not have an attractor solution, as
```math
\Gamma=\frac{VV^{\prime\prime}}{\left(V^\prime\right)^2}=\frac{p-1}{p}<1.
```
Therefore, the initial conditions have to be provided, instead of using an attractor.

### Cosine Potential
```math
V=c_1\cos\left(c_2 \phi\right)
```
This potential does not have an attractor solution, as
```math
\Gamma=\frac{VV^{\prime\prime}}{\left(V^\prime\right)^2}=-\cot\left(c_2\phi\right)^2\leq0.
```
Therefore, the initial conditions have to be provided, instead of using an attractor.