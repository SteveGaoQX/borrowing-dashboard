###################################################################################################
Instructions for running "R_code_find_calibration_parameter.R", for finding the 
calibration parameter z_1-c/2, as described in Nikolakopoulos et al, 
"Dynamic borrowing through adaptive power priors that control type I error"
###################################################################################################

*** The program comes with no guarantee and authors are encouraged to doublecheck with the theiry described in the paper ***

The program is designed to find the calibration parameter z_1-c/2, so that the type I error is controled at a desirable level a_D
It is meant for a single group of observation from a normal distribution with known variance and a prior for the mean.
It is meant for the case when the assumptions mentioned in the manuscript are met and the new trial has power >50% for the
treatment effect found in the historical study.

***Instructions

1) Open the file in R. 
2) First run the function "find.S", located in the lower part of the script
3) Afterwards you can find z_1-c/2, for different prior means, a_D, prior and new sample sizes, and level of "significance"
4) The function also calculates type I error for full borrowing (gamma = 1 in the power prior formulation), and also notifies the user
whether the mentioned assumptions are met

