To assess the model using `MontePython`, the free variables need to be accessible through the python wrapper, i.e. additional input parameters are necessary. I created the following additional parameters in `input.c` to be set by the user in the `*.ini`-file respectively by `MontePython` through the python wrapper:
```C
int model_cdm; // CDM model (0:standard, 1: Hubbleian, 2: interacting)
double cdm_c;  // constant in the hyperbolic DM model
```
`model_cdm` can take three values: 
* 0, which is the default value and corresponds to CDM
* 1, which corresponds to Hubbleian DM and is set by using any word that starts with _h_ or _H_ in the `*.ini`-file
* 2, which corresponds to DM that depends on the scalar field and is set by any word that starts with _i_ or _I_ in the `*.ini`-file

`cdm_c` corresponds to the constant $\mathfrak{c}$ in the expression
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right].
```

Furthermore, I implemented changes to the scalar field parameters, which also govern the generalised coupling between DM and DE. For scalar fields, `CLASS` takes all input parameters as a comma-separated list from a single line. I extended this line to obtain all 4 free constants in the scalar field potential, the 6 free coupling parameters between DM and DE, as well as the initial field values for $\phi$ and $\phi^\prime$:
```C
#        The scalar field parameters are given as a list of parameters with the following format:
#        [0]     = c_1
#        [1]     = c_2
#        [2]     = c_3
#        [3]     = c_4
#        [4]     = q_1 (coupling)
#        [5]     = q_2
#        [6]     = q_3
#        [7]     = q_4
#        [8]     = coupling_exponent_1
#        [9]     = coupling_exponent_2
#        [10]    = phi_ini
#        [11]    = phi_prime_ini
scf_parameters = 1.0, 2.0, 3.0, 4.0, 0.1, 0.2, 0.3, 0.4, 1e-1, 1e-2, 10.0, 1.0
```
