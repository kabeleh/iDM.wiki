`CLASS` tends to perform many computations like
```C
pow(pba->H0, 2) / pow(a, 4)
```
that require fetching data from a struct and calling a function like `pow()` that are less optimisable by the compiler than a simple multiplication (as those function also provide additional checks and safeguards). To slightly speed up those computations, I defined new variables like
```C
double a2 = a * a;
double a3 = a2 * a;
double a4 = a3 * a;
double H0_sq = pba->H0 * pba->H0;
```
and substituted those in the code.