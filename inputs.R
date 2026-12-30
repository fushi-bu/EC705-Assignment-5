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
# ...understanding the set-up, we begin solving numerically with TWO approachs!

# Method 1: Gaussian Quadrature
#...Like the general rieman sums for integrals (and midpoint and trapezoid rules), 
# Gaussian quadrature is also a numerical integration method! 
# It strategically chooses both evaluation points and weights to maximize polynomial exactness
