# 1. Quadrature Hand-check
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

