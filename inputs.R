# EC705b Assignment 5. Example inputs for testing both methods.
assignment5_inputs <- list(alpha = 0.5, beta = 1, w = 2)
# the optimization problem we are considering is:
# max( E[c^alpha - beta * l ^ e] ) subject to c = wl
# <==> ...by linearity of expectation....
# max( (wl)^alpha - E[beta * l ^ e] ) subject to l >= 0
# ...we are given that the CDF of e is such that by differetiating the CDF we get PDF = 2(e-2)
# So the expected value of beta * l ^ e = integral from 2 to 3 of (l ^ e) * 2(e-2) de.
# ...plug back into our max problem and we have...
# max( (wl)^alpha - integral from 2 to 3 of (l ^ e) * 2(e-2) de ) subject to l >= 0
# ...we need to evaluate the not-so-nice integral numerically so that we can iterate through different values of l 
#to find the optimal l that maximizes the objective function.
# ...understanding the set-up, we begin solving numerically with TWO approachs!

# Method 1: Gaussian Quadrature
#...Like the general rieman sums for integrals (and midpoint and trapezoid rules), 
# Gaussian quadrature is also a numerical integration method! 
# It strategically chooses both evaluation points and weights to maximize polynomial exactness.
#...And as mentioned in the lecture, "Compare accuracy at the same evaluation budget. Gaussian quadrature is very
#efficient for this smooth function." Lecture 7 page 39. So this is our first approach to solving the integral in our optimization problem.

install.packages("statmod")
library(statmod) #installing and using statmod package for Gaussian quadrature gives us the nodes and weights
rule <- statmod::gauss.quad(2L, kind = "legendre")
# ...rescale to [2,3] using change of variables from lecture 7 page 37...
# this step is pretty straightforward; recenter and rescale based on length of interval
nodes <- 0.5 * rule$nodes + 2.5
weights <- 0.5 * rule$weights
# now let's construct the big function to optimize
first_part <- function(l) {
    return((assignment5_inputs$w * l) ^ assignment5_inputs$alpha)
}
second_part <- function(l) {
    return(assignment5_inputs$beta * sum(weights * (l ^ nodes) * 2 * (nodes - 2)))
}
objective_function <- function(l) {
    return(first_part(l) - second_part(l))
}
#test a few values of l to see if the objective function is working as expected
test_l_values <- c(0, 0.5, 1, 2, 3, 4)
sapply(test_l_values, objective_function) # [1]   0.0000000   0.8402312   0.4142136  -4.4283514 -16.8318630 -39.3608740
# it seems from our quick test that max appears to be somewhere between 0.5 and 1!
optimize(objective_function, c(0,10), maximum = TRUE) # no need to go higher than 10 
#since the objective function is decreasing after l=1, so we can restrict our search to [0,10]
#we can also show this by taking derivatives, but we will skip that step here...
optimal_l = optimize(objective_function, c(0,10), maximum = TRUE)$maximum
optimal_expected_utility = optimize(objective_function, c(0,10), maximum = TRUE)$objective
optimal_consumption = optimal_l * assignment5_inputs$w
c(optimal_consumption, optimal_l, optimal_expected_utility) # [1] 1.0853535 0.5426767 0.8436863
# And we're done with the first approach!

##############################################

# Method 2: Monte Carlo Simulation
