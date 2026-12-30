# 1. Quadrature Hand-check
# Quadrature. Calculate the mean of epsilon by hand from the density. 
# Use your Gauss-Legendre nodes, weights, and density on [2, 3] to check that mean. 
# Use at least two nodes for this check.
library(statmod)
rule <- statmod::gauss.quad(2, kind = "legendre")
nodes <- 0.5 * rule$nodes + 2.5
weights <- 0.5 * rule$weights
f <- function(e) { 2 * (e - 2 )}
# ...recall the integral in our optimization problem is integral from 2 to 3 of (l ^ e) * 2(e-2) de,
# but here we are estimating E(e) = integral from 2 to 3 of e * 2(e-2) de, 
# and we can use the same nodes and weights to estimate this integral as well.
sum(weights * nodes * f(nodes)) # = 2.666667
# ...we can also check this result by calculating the integral analytically:
integrate(function(e) { e * 2 * (e - 2) }, lower = 2, upper = 3) # = 2.666667
# ...and by hand, we can calculate the integral as follows:
# integral from 2 to 3 of e * 2(e-2) de = integral from 2 to 3 of (2e^2 - 4e) de =
# [2/3 * e^3 - 2e^2] from 2 to 3 = (2/3 * 27 - 18) - (2/3 * 8 - 8) = (18 - 18) - (16/3 - 8) 
# = 0 - (-8/3) = 8/3 = 2.666667 as well! 

#Everything matches, and we know this is the correct answer,
# because the method is exact for polynomials of degree 3 or less (since we have n=2), 
# and the integrand is a polynomial of degree 2!


# 2. Inverse CDF Hand-check
# Inverse CDF. Choose one probability strictly between 0 and 1 and solve G(epsilon) = u by hand. 
# Check your inverse-CDF code at that probability and at one endpoint.

# let's choose u = 0.5, which is strictly between 0 and 1. We want to solve G(epsilon) = u, where G is the CDF of epsilon.
# G(epsilon) = (epsilon - 2)^2, so we want to solve (epsilon - 2)^2 = 0.5. Taking the square root of both sides
# gives us epsilon - 2 = sqrt(0.5) or epsilon - 2 = -sqrt(0.5). Solving for epsilon gives us epsilon = 2 + sqrt(0.5) or epsilon = 2 - sqrt(0.5).
# Since epsilon is defined on [2, 3], we discard the negative solution and keep epsilon = 2 + sqrt(0.5) as our solution.
# Let's check our inverse-CDF code at u = 0.5:
inverse_cdf <- function(u) {
  return(2 + sqrt(u))
}
inverse_cdf(0.5) # = 2.707107 
2 + sqrt(0.5) # = 2.707107, which matches our hand-calculated solution!
#check an endpoint, say u = 0:
inverse_cdf(0) # = 2, which is the lower endpoint of epsilon
# and just in case, another...
# At u = 1, solving (epsilon - 2)^2 = 1 gives
# epsilon = 3, since epsilon belongs to [2, 3].
inverse_cdf(1) # = 3, which is the upper endpoint of epsilon! We're good to go!

# 3. Expected Utility Hand-check
# Expected utility. Set l = 1 and use the values in inputs.R. Compute consumption and expected utility by hand. 
# Compare that value with the output of both expectation functions at l = 1.

# Computing consumption and expected utility by hand:
source("inputs.R")
l <- 1
consumption <- l * assignment5_inputs$w
expected_utility_hand <- sqrt(consumption) - assignment5_inputs$beta
expected_utility_quadrature <- objective_function(1)
expected_utility_mc <- objective_function_mc(1)
c(expected_utility_hand, expected_utility_quadrature, expected_utility_mc)
# [1] 0.4142136 0.4142136 0.4142136
# Everything matches! The hand-calculated expected utility is the same as the output of both expectation functions at l = 1.