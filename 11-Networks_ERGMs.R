# =============================================================================
# INTRO TO ERGMs: WHO FOLLOWS WHOM IN CONGRESS?
#
# Question: among members of Congress, who follows whom on social media?
#   - Homophily:   do Democrats follow Democrats and Republicans follow
#                  Republicans? Does gender matter too?
#   - Popularity:  are senior members followed more often?
#   - Reciprocity: are follows returned?
#
# Plan:
#   1. Simulate data (so the script runs without any files)
#   2. Describe the network
#   3. Fit a simple ERGM (dyad-independent)
#   4. Check it against a logistic regression
#   5. Interpret the coefficients
#   6. Fit a dependence ERGM (reciprocity, triangles) and check fit
# =============================================================================

library(network)
library(ergm)

set.seed(42)

# =============================================================================
# 1. SIMULATE DATA
# =============================================================================
# We write the true effects ourselves, so students can check whether the
# models recover them.

n <- 50  # number of legislators

# Node table: one row per legislator
legislators <- data.frame(
  id        = 1:n,
  party     = sample(c("Democrat", "Republican"), n, replace = TRUE),
  gender    = sample(c("F", "M"), n, replace = TRUE),
  seniority = rnorm(n)   # standardised number of terms served
)

# Start from an empty directed network and attach the node attributes
net0 <- network.initialize(n, directed = TRUE)
net0 %v% "party"     <- legislators$party
net0 %v% "gender"    <- legislators$gender
net0 %v% "seniority" <- legislators$seniority

# TRUE coefficients (log-odds), in the same order as the terms below
true_coef <- c(edges = -3, party = 1.5, gender = 0.3,
               seniority = 0.5, mutual = 1.5)

# Draw one network from an ERGM with these coefficients
# (an edge i -> j means "i follows j")
net <- simulate(
  net0 ~ edges + nodematch("party") + nodematch("gender") +
    nodeicov("seniority") + mutual,
  coef = unname(true_coef),
  nsim = 1,
  seed = 42
)

# =============================================================================
# 2. DESCRIBE THE NETWORK
# =============================================================================

A <- as.matrix(net)   # adjacency matrix: row = follower, column = followed

cat("Legislators:", n, "| Follow ties:", network.edgecount(net), "\n")
cat("Density:", round(network.density(net), 3), "\n")

# Share of ties that are reciprocated
cat("Share of reciprocated ties:", round(sum(A * t(A)) / sum(A), 3), "\n")

# Share of ties that stay within the party
same_party <- outer(legislators$party, legislators$party, "==")
cat("Share of within-party ties:", round(sum(A * same_party) / sum(A), 3), "\n")

# Plot: colour = party, size = number of followers received
# If R says "figure margins too large", enlarge the Plots pane or run
# dev.off() first. The par() call below also shrinks the margins.
par(mar = c(1, 1, 2, 1))
plot(net,
     vertex.col = ifelse(legislators$party == "Democrat", "royalblue", "firebrick"),
     vertex.cex = 0.8 + 0.2 * colSums(A),
     main = "Follow network in Congress")

# =============================================================================
# 3. SIMPLE ERGM (DYAD-INDEPENDENT)
# =============================================================================
# Each possible tie (i -> j) is modelled on its own, as a logit.
#
# Terms:
#   edges                 intercept: baseline log-odds of a tie
#   nodematch(...)        tie is more likely if the two legislators share the
#                         attribute (homophily)
#   nodeicov("seniority") effect of the RECEIVER's seniority ("i" = in-ties)
#                         (nodeocov would be the follower's own seniority)

e1 <- ergm(
  net ~ edges +
    nodematch("party") +
    nodematch("gender") +
    nodeicov("seniority"),
  estimate = "MPLE"   # fast and exact when ties are modelled independently
)

summary(e1)

# =============================================================================
# 4. CHECK: ERGM = LOGISTIC REGRESSION
# =============================================================================
# With dyad-independent terms, the ERGM is a logit on all ordered pairs.

d <- expand.grid(s = 1:n, r = 1:n)
d <- d[d$s != d$r, ]                       # no self-ties
d$tie          <- A[cbind(d$s, d$r)]
d$same_party   <- as.integer(legislators$party[d$s]  == legislators$party[d$r])
d$same_gender  <- as.integer(legislators$gender[d$s] == legislators$gender[d$r])
d$r_seniority  <- legislators$seniority[d$r]

g1 <- glm(tie ~ same_party + same_gender + r_seniority,
          data = d, family = binomial())

# The two columns should be identical
print(round(cbind(ERGM = coef(e1), Logit = coef(g1)), 3))

# =============================================================================
# 5. INTERPRETATION
# =============================================================================
# Coefficients are log-odds. Exponentiate for odds ratios.
round(exp(coef(e1)), 2)

# Predicted probability of a follow between two legislators of different
# gender and an average receiver (seniority = 0): same party vs other party
b <- coef(e1)
cat("\nP(follow | other party):", round(plogis(b["edges"]), 3), "\n")
cat("P(follow | same party): ",
    round(plogis(b["edges"] + b["nodematch.party"]), 3), "\n")

# Compare with the TRUE values: party = 1.5, gender = 0.3, seniority = 0.5.
# The estimates are somewhat off because this model ignores reciprocity.

# =============================================================================
# 6. DEPENDENCE ERGM
# =============================================================================
# Now ties may depend on other ties:
#   mutual            reciprocity (i -> j makes j -> i more likely)
#   gwesp             triangles (the followed of my followed become followed)
# These terms require MCMC, which is slower and can fail to converge.
# The data contains reciprocity but no triangle effect, so expect a clear
# mutual coefficient (true value 1.5) and a gwesp coefficient near zero.

RUN_DEPENDENCE <- TRUE

if (RUN_DEPENDENCE) {
  
  e2 <- ergm(
    net ~ edges +
      nodematch("party") +
      nodematch("gender") +
      nodeicov("seniority") +
      mutual +
      gwesp(0.25, fixed = TRUE),
    control = control.ergm(seed = 42)
  )
  
  summary(e2)
  
  # The next plots need more room. dev.new() opens a separate, larger
  # window and avoids the "figure margins too large" error.
  dev.new(width = 10, height = 8)
  par(mar = c(4, 4, 2, 1))
  
  # Convergence: trace plots should look like noise around a stable mean,
  # not like trends.
  mcmc.diagnostics(e2)
  
  # Goodness of fit: does the model reproduce network features it was not
  # fitted to (degree and shared-partner distributions)?
  gof_e2 <- gof(e2, GOF = ~ idegree + odegree + espartners)
  print(gof_e2)
  plot(gof_e2)
}

# =============================================================================
# EXERCISES
# =============================================================================
# 1. Set the true party coefficient to 0 in section 1. Does e1 recover it?
# 2. Change n to 25, then 100. What happens to the standard errors?
# 3. Add nodeocov("seniority") to e1. Do senior members follow more?
# 4. Drop mutual from e2. How do the other coefficients change?
