# EC705b Assignment 5. Example inputs for testing both methods.
assignment5_inputs <- list(alpha = 0.5, beta = 1, w = 2)
R.version.string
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
packageVersion("statmod")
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
# And we're done with the first approach! Now for the checks...

# 1. Check feasibility and the relevant optimality conditions for each returned solution
c(optimal_consumption, optimal_l, optimal_expected_utility) # are all greater than 0, so feasible is good.
optimal_consumption - optimal_l * assignment5_inputs$w # 0, so the constraint is satisfied.
derivative_of_first_part <- function(l) {
    return(assignment5_inputs$alpha * assignment5_inputs$w^assignment5_inputs$alpha * l^(assignment5_inputs$alpha - 1))
}
derivative_of_second_part <- function(l) {
    return(assignment5_inputs$beta * sum(weights * 2 * (nodes - 2) * nodes * (l ^ (nodes - 1))))
}
derivative_of_first_part(optimal_l) - derivative_of_second_part(optimal_l) # basically 0, so the first order condition is satisfied.

# 2. Compare the objective at the reported labor choice and at a nearby feasible choice on each available side.
h <- 0.01
a <- optimal_l - h
b <- optimal_l + h
c(objective_function(a), objective_function(optimal_l), objective_function(b))
# [1] 0.8434960 0.8436863 0.8434954, nearby values are lower than the optimal value, good!

# 3. When using a finite search interval, explain your bounds and check sensitivity to them.
#here we are using [0,10] as our search interval for l. We can justify this choice by noting that the objective function is decreasing after l=1, 
#so we can restrict our search to [0,10]. Could even be [0,2], so let's check
c(optimize(objective_function, c(0,2), maximum = TRUE)$objective, 
    optimize(objective_function, c(0,3), maximum = TRUE)$objective,
    optimize(objective_function, c(0,4), maximum = TRUE)$objective,
    optimize(objective_function, c(0,5), maximum = TRUE)$objective,
    optimize(objective_function, c(0,10), maximum = TRUE)$objective,
    optimise(objective_function, c(0,1000), maximum = TRUE)$objective
) # [1] 0.8436863 0.8436863 0.8436863 0.8436863 0.8436863 0.8436863
# all the same, so we can conclude that our choice of [0,10] is reasonable and not sensitive to the upper bound.

# 4. Increase the number of Gauss-Legendre nodes and rerun the solve.
rule <- statmod::gauss.quad(10L, kind = "legendre")
nodes <- 0.5 * rule$nodes + 2.5
weights <- 0.5 * rule$weights
second_part <- function(l) {
    return(assignment5_inputs$beta * sum(weights * (l ^ nodes) * 2 * (nodes - 2)))
} #putting this here again to update the function, but we could've just made the function more adpatable to
#node changes by introducing an n argument to the function, but this is fine for now.
objective_function <- function(l) {
    return(first_part(l) - second_part(l))
}
optimal_l = optimize(objective_function, c(0,10), maximum = TRUE)$maximum
optimal_expected_utility = optimize(objective_function, c(0,10), maximum = TRUE)$objective
optimal_consumption = optimal_l * assignment5_inputs$w
c(optimal_consumption, optimal_l, optimal_expected_utility)
# not good to reuse variable names, but we are just checking two results semi-by-hand for simplicity.
#...as long as we are careful in running code in order.
#[1] 1.0851650 0.5425825 0.8437715 (More nodes, more precise)
#...compare with before:
#[1] 1.0853535 0.5426767 0.8436863 (Less nodes, less precise)
#...very similar results even with 10 nodes instead of 2, so our method is very stable for this utility function!


##############################################

# Method 2: Monte Carlo Simulation
# ...Monte Carlo simulation is a numerical integration method that uses random sampling to estimate.
# The parameter of interest is E(l ^ e) = integral from 2 to 3 of (l ^ e) * 2(e-2) de (expected value of l ^ e). 
# Instead of estimating the integral like we just did, we can estimate the expected value by simulating random draws of e from its distribution and taking
# the average of beta * l ^ e over those draws!

# We have the CDF, so we may use the inverse transform method to generate random draws of e from its distribution.
#...from lecture 7 slide 42, we can use the inverse transform method to generate random draws from a distribution given its CDF.
#solving for the inverse CDF, we have:
inverse_cdf <- function(u) {
  return(2 + sqrt(u))
}
# Getting our sample of epsilon values from the inverse CDF method:
set.seed(705)
N <- 10000
u <- runif(N)
e_samples <- inverse_cdf(u)

#we can keep the first part of the objective function the same, but we need to change the second part to use our simulated samples of epsilon instead of using quadrature.
second_part_mc <- function(l) {
  return(assignment5_inputs$beta * mean(l ^ e_samples))
}
objective_function_mc <- function(l) {
  return(first_part(l) - second_part_mc(l))
}

#recall our test values of l from before and compare the two approaches:
test_l_values <- c(0, 0.5, 1, 2, 3, 4)
sapply(test_l_values, objective_function_mc)
sapply(test_l_values, objective_function)
# [1]   0.0000000   0.8402026   0.4142136  -4.4303692 -16.8716075 -39.5459337
# [1]   0.0000000   0.8403315   0.4142136  -4.4321688 -16.8761523 -39.5511999
# roughly the same, but not exactly the same since we are using random draws in the Monte Carlo simulation.
# notice also that for l = 1, the objective function is exactly the same since l ^ e = 1 for all e, so the expected value of l ^ e is also 1.
# everythig is matching up, we're pretty good to go!

optimize(objective_function_mc, c(0,10), maximum = TRUE) # no need to go higher than 10 same reason as before
optimal_l_mc = optimize(objective_function_mc, c(0,10), maximum = TRUE)$maximum
optimal_expected_utility_mc = optimize(objective_function_mc, c(0,10), maximum = TRUE)$objective
optimal_consumption_mc = optimal_l_mc * assignment5_inputs$w
c(optimal_consumption_mc, optimal_l_mc, optimal_expected_utility_mc)
# [1] 1.0851047 0.5425524 0.8436365
# And we're done with the second approach! Now for the checks...

# 1. Check feasibility and the relevant optimality conditions for each returned solution.
# comparing results from both methods:
c(optimal_consumption, optimal_l, optimal_expected_utility) - c(optimal_consumption_mc, optimal_l_mc, optimal_expected_utility_mc)
# [1] 6.032548e-05 3.016274e-05 1.350157e-04
# given the extremely close similarity between both, we know for sure that feasbility is still satisifed.
# optimiality should also be satisfied, but let's check the first order condition just in case:
# the only thing that changes is the second part of the objective function, so we only need to modify the second part of the function.

second_part_derivative_mc  <- function(l) {
    return(assignment5_inputs$beta * mean(e_samples * (l ^ (e_samples - 1))))
}
derivative_of_first_part(optimal_l_mc) - second_part_derivative_mc(optimal_l_mc) # again its basically 0, so the first order condition is satisfied.  

# 2. Compare the objective at the reported labor choice and at a nearby feasible choice on each available side
h <- 0.01
a <- optimal_l_mc - h
b <- optimal_l_mc + h
c(objective_function_mc(a), objective_function_mc(optimal_l_mc), objective_function_mc(b))
#[1] 0.8434463 0.8436365 0.8434457 
# again, like above, nearby values are lower than the optimal value, good!

# 3. When using a finite search interval, explain your bounds and check sensitivity to them.
# identical to the quadrature method, we are using [0,10] as our search interval for l. We can justify this choice by noting that the objective function is decreasing after l=1,
# etc...similar explanation as above!

# 4. For Monte Carlo, increase the number of draws and repeat the solve with a new seed.
set.seed(20040325)
N <- 10000000
u <- runif(N)
e_samples <- inverse_cdf(u)
optimal_l_mc = optimize(objective_function_mc, c(0,10), maximum = TRUE)$maximum
optimal_expected_utility_mc = optimize(objective_function_mc, c(0,10), maximum = TRUE)$objective
optimal_consumption_mc = optimal_l_mc * assignment5_inputs$w
c(optimal_consumption_mc, optimal_l_mc, optimal_expected_utility_mc)
# [1] 1.0851683 0.5425841 0.8437756 (N greater, more precise)
# ...compare with before:
# [1] 0.8434463 0.8436365 0.8434457  (N smaller, less precise)


##########################################################

# Checking the differences between the two methods:
# For the quadrature method, we have:
# [1] 1.0851650 0.5425825 0.8437715 (More nodes, more precise)
# For the Monte Carlo method, we have:
# [1] 1.0851683 0.5425841 0.8437756 (N greater, more precise)

# Yes, for the more precise results, the two methods are very close to each other, 
# which is a good sign that both methods are working correctly and producing similar results for this optimization problem!
# And we are done!