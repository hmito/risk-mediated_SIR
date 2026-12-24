This is the Supplementary File of "Risk-mediated transmission dynamics govern epidemic trajectories beyond physical mobility".

This program requires R, R packages "Rcpp", "tidyverse", "lhs", and "rmarkdown". Please read the analysis section carefully for the required conditions.

The Rcpp package requires a C++20 compiler. Additionally, this program requires the supplied C++ library "hmLib" (v4_06_05 with a local patch; https://github.com/hmito/hmLib). Place it under the same directory with the other files.

You can generate regional figures and results by running "Main.Rmd" after specifying the required data. Note that all calculation can took more than few days depending on the machine power.
