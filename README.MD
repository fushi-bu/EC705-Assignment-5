# Assignment 5: Labor Supply under Stochastic Preferences

**Due:** Wednesday, December 9, 2026, at 11:59 p.m. Boston time

Files in this repo: `instructions.txt` (the full assignment text), `inputs.R` (a sample parameter set), and `validation-note-template.txt`. Consult the slides presented in class (Lecture 7) for more details.

## Task

Combine optimization with Gauss-Legendre quadrature and Monte Carlo. Given `alpha`, `beta`, and `w`, numerically obtain the agent's optimal labor `l` and consumption `c`.

## The model

An agent's utility depends on consumption `c`, labor supply `l`, and a preference shock `epsilon`:

```
U(c, l; epsilon) = c^alpha - beta * l^epsilon
```

The parameters satisfy `0 < alpha < 1` and `beta > 0`. The wage `w > 0` is given. The agent chooses labor `l >= 0` and consumes `c = w * l`.

The shock changes the elasticity of labor disutility. Its CDF is

```
G(epsilon) = 0                  for epsilon < 2
           = (epsilon - 2)^2    for 2 <= epsilon <= 3
           = 1                  for epsilon > 3.
```

The agent chooses labor and consumption before seeing the shock. Choose one feasible plan to maximize expected utility:

```
max_{c, l} E[ U(c, l; epsilon) ]    s.t.  c = w * l
```

Substitute `c = w * l` to reduce the optimization to one variable, labor `l >= 0`.

## Two versions of expected utility

1. **Gauss-Legendre quadrature.** Obtain the density from `G`. At each candidate labor choice, integrate utility times the density on `[2, 3]` using Gauss-Legendre quadrature. You may use `statmod::gauss.quad()` to generate the nodes and weights on `[-1, 1]`. Rescale them to `[2, 3]` using the change of variable from Lecture 7, slide 37.
2. **Monte Carlo using the inverse CDF.** Find the inverse of `G` and use it to transform uniform draws into draws of `epsilon` (Lecture 7, slides 42-44). Estimate expected utility by averaging the utility across the draws. Draw the sample before optimization and keep it fixed while the optimizer compares candidate labor choices.

Implement both approaches in R. Use the same model parameters for the two methods. Your code should accept `alpha`, `beta`, and `w` as inputs. A sample parameter set is available in `inputs.R`.

## Results and checks

Report the chosen labor, consumption, and expected utility from each method. Verify that the two methods yield approximately the same choices and expected utility. Explain the size of any differences.

## Hand checks

Work out the expected results by hand and then test the same R routines used in your solution. Include the executable checks in your code. In the validation note, show each input and calculation, the expected and actual values, and the tolerance you used. If a check fails, explain what you found and how you resolved it.

1. **Quadrature.** Calculate the mean of `epsilon` by hand from the density. Use your Gauss-Legendre nodes, weights, and density on `[2, 3]` to check that mean. Use at least two nodes for this check.
2. **Inverse CDF.** Choose one probability strictly between 0 and 1 and solve `G(epsilon) = u` by hand. Check your inverse-CDF code at that probability and at one endpoint.
3. **Expected utility.** Set `l = 1` and use the values in `inputs.R`. Compute consumption and expected utility by hand. Compare that value with the output of both expectation functions at `l = 1`.

## Solver checks

Check feasibility and the relevant optimality conditions for each returned solution. Compare the objective at the reported labor choice and at a nearby feasible choice on each available side. Keep the sample fixed when checking the Monte Carlo objective. When using a finite search interval, explain your bounds and check sensitivity to them.

Increase the number of Gauss-Legendre nodes and rerun the solve. For Monte Carlo, increase the number of draws and repeat the solve with a new seed. Record the settings so someone else can reproduce your results.

## Submission and AI use

Submit your R code, a short write-up, and a validation note using `validation-note-template.txt`. Include the command to run your code from a fresh R session and the R and package versions used. Report your hand checks and AI use in the validation note.

AI assistance is permitted and optional. State whether you used AI. If you did, name the tool, describe the help you received, say what you used or changed, and explain how you checked it. Be ready to explain your code and repeat a hand check with a different input.
