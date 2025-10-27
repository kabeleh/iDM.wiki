In order to be able to assess the model using Markov chain Monte Carlo (MCMC) via `MontePython`, the free variables need to be accessible through the python wrapper, i.e. additional input parameters are necessary. I created the following additional parameters to be set by the user / `MontePython`:
```C
  int model_cdm; // CDM model (0:standard, 1: Hubbleian, 2: interacting with DE) //KBL
  double cdm_c;  // constant in the hyperbolic CDM model //KBL
```
* `model_cdm` can take three values: 
* * 0, which is the default value and corresponds to CDM
* * 1, which corresponds to Hubbleian DM and is set by using any word that starts with _h_ or _H_
* * 2, which correponds to DM that depends on the scalar field and is set by any word that starts with _i_ or _I_

`cdm_c` corresponds to the constant in the expression
```math
m_{\tanh}\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\left(\phi-\phi_0\right)\right)\right]
```