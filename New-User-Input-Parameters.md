To assess the model using `MontePython`, the free variables need to be accessible through the python wrapper, i.e. additional input parameters are necessary. I created the following additional parameters in `input.c` to be set by the user in the `*.ini`-file respectively by `MontePython` through the python wrapper:
```C
  int model_cdm; // CDM model (0:standard, 1: Hubbleian, 2: interacting with DE) //KBL
  double cdm_c;  // constant in the hyperbolic CDM model //KBL
```
`model_cdm` can take three values: 
* 0, which is the default value and corresponds to CDM
* 1, which corresponds to Hubbleian DM and is set by using any word that starts with _h_ or _H_
* 2, which corresponds to DM that depends on the scalar field and is set by any word that starts with _i_ or _I_

`cdm_c` corresponds to the constant in the expression
```math
m\left(\phi\right)=m_0\left[1-\tanh\left(\mathfrak{c}\phi\right)\right]
```

Furthermore, I implemented changes to the scalar field parameters, which also govern the generalised coupling between DM and DE.