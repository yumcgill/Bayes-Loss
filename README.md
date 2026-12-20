This repository contains the R code used to implement the simulation studies:

<<<<<<< HEAD
**Nonparametric Bayesian inference for loss-defined parameters, with application to treatment effects**  by Yu Luo, David A. Stephens, Daniel J. Graham, Emma J. McCoy
=======
**Non-parametric Bayesian causal inference via loss functions: computation and validation**  by Yu Luo, David A. Stephens, Daniel J. Graham, Emma J. McCoy
>>>>>>> 7a991b4dec8d80d3e68f66e64a310b37c5c43106

The code is organized by simulation studies corresponding to the examples presented in the paper, together with additional experiments assessing the validity and calibration of the Gibbs posterior.

## Validity check
The ```Validity check/``` folder contains code for calibration experiments for checking the validity of the proposed generalized Bayesian loss-based method.

## Example 1
The ```Example 1/``` folder contains code for implementing Example 1.

 + Simulates data under the Example 1 data-generating process.
 + Computes posterior distributions using the proposed Bayesian loss function.

## Example 2
The ```Example 2/``` folder contains code for implementing Example 2.

 + Simulates data under the Example 3 data-generating process.
 + Compares the proposed method with flexible modeling approaches.
