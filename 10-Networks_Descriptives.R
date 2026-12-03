# =============================================================================
# DESCRIBING A NETWORK BEFORE MODELLING IT: WHO FOLLOWS WHOM IN CONGRESS?
#
# Same network and questions as ergm_class.R:
#   - Homophily:   do members follow their own party (and gender) more than
#                  chance would predict?
#   - Popularity:  are senior members followed more often?
#   - Reciprocity: are follows returned?
#
# Descriptive statistics come first. They show what the network looks like
# and which effects are worth putting into an ERGM.
#
# Plan:
#   1. Simulate the data (identical to ergm_class.R)
#   2. Network-level statistics
#   3. Homophily: observed vs expected ties
#   4. Party-to-party densities
#   5. Centrality by party
#   6. Popularity: seniority and followers
#   7. Reciprocity
#   8. Plot the network
# =============================================================================

library(network)
library(ergm)     # used here only to simulate the data
library(igraph)   # used for the descriptive statistics

set.seed(42)

# =============================================================================
# 1. SIMULATE DATA (same code and seed as ergm_class.R, so same network)
# =============================================================================

n <- 50  # number of legislators

legislators <- data.frame(
  id        = 1:n,
  party     = sample(c("Democrat", "Republican"), n, replace = TRUE),
  gender    = sample(c("F", "M"), n, replace = TRUE),
  seniority = rnorm(n)   # standardised number of terms served
)

net0 <- network.initialize(n, directed = TRUE)
net0 %v% "party"     <- legislators$party
net0 %v% "gender"    <- legislators$gender
net0 %v% "seniority" <- legislators$seniority

true_coef <- c(edges = -3, party = 1.5, gender = 0.3,
               seniority = 0.5, mutual = 1.5)

# An edge i -> j means "i follows j"
net <- simulate(
  net0 ~ edges + nodematch("party") + nodematch("gender") +
    nodeicov("seniority") + mutual,
  coef = unname(true_coef),
  nsim = 1,
  seed = 42
)

# Adjacency matrix: row = follower, column = followed
A <- as.matrix(net)

# Convert to an igraph object, which has many descriptive functions
g <- graph_from_adjacency_matrix(A, mode = "directed")
V(g)$party     <- legislators$party
V(g)$gender    <- legislators$gender
V(g)$seniority <- legislators$seniority

# =============================================================================
# 2. NETWORK-LEVEL STATISTICS
# =============================================================================

cat("\n--- Network-level statistics ---\n")

net_stats <- data.frame(
  nodes          = vcount(g),
  ties           = ecount(g),
  density        = round(edge_density(g), 3),         # ties / possible ties
  reciprocity    = round(reciprocity(g), 3),          # share of ties returned
  mean_degree    = round(mean(degree(g, mode = "in")), 2),
  isolates       = sum(degree(g) == 0),
  components     = components(g, mode = "weak")$no,
  transitivity   = round(transitivity(as.undirected(g), type = "global"), 3)
)
print(t(net_stats))   # transposed so it reads top to bottom

# Reading guide:
#   density       small values are typical for social networks
#   reciprocity   far above density means ties are returned (-> mutual term)
#   transitivity  share of closed triangles (-> gwesp term)

# =============================================================================
# 3. HOMOPHILY: OBSERVED VS EXPECTED
# =============================================================================
# If ties ignored party, the share of within-party ties would equal the share
# of within-party POSSIBLE pairs. A larger observed share indicates homophily.

homophily <- function(attribute) {
  same <- outer(attribute, attribute, "==")   # TRUE if same attribute value
  diag(same) <- FALSE                         # no self-ties
  c(observed = sum(A * same) / sum(A),        # share of ties that are same
    expected = sum(same) / (n * (n - 1)))     # share of possible pairs that are
}

cat("\n--- Homophily: share of within-group ties ---\n")
cat("\nParty:\n");  print(round(homophily(legislators$party), 3))
cat("\nGender:\n"); print(round(homophily(legislators$gender), 3))

# =============================================================================
# 4. PARTY-TO-PARTY DENSITIES
# =============================================================================
# Density for each direction: Dem -> Dem, Dem -> Rep, Rep -> Dem, Rep -> Rep.

party <- legislators$party

# Number of observed ties in each direction
ties_by_direction <- table(follower = party[row(A)[A == 1]],
                           followed = party[col(A)[A == 1]])

# Number of possible ties in each direction (no self-ties)
n_party  <- as.vector(table(party))
possible <- outer(n_party, n_party)
diag(possible) <- diag(possible) - n_party

cat("\n--- Ties by direction (rows = follower, columns = followed) ---\n")
print(ties_by_direction)

cat("\n--- Density by direction ---\n")
print(round(ties_by_direction / possible, 3))

# =============================================================================
# 5. CENTRALITY BY PARTY
# =============================================================================
# Centrality measures how prominent each legislator is in the network.
#   in-degree:   number of followers (popularity)
#   out-degree:  number of accounts followed (activity)
#   betweenness: how often a member lies on shortest paths between others

cent <- data.frame(
  party       = V(g)$party,
  indegree    = degree(g, mode = "in"),
  outdegree   = degree(g, mode = "out"),
  betweenness = betweenness(g, directed = TRUE, normalized = TRUE)
)

cat("\n--- Mean centrality by party ---\n")
cent_means <- aggregate(. ~ party, data = cent, FUN = mean)
cent_means[, -1] <- round(cent_means[, -1], 3)   # round numeric columns only
print(cent_means)

# Do the parties differ in popularity? Welch two-sample t-test.
print(t.test(indegree ~ party, data = cent))

# Compare the distributions
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (m in c("indegree", "outdegree", "betweenness")) {
  boxplot(cent[[m]] ~ cent$party, main = m, xlab = "", ylab = "",
          col = c("royalblue", "firebrick"))
}
par(mfrow = c(1, 1))

# =============================================================================
# 6. POPULARITY: SENIORITY AND FOLLOWERS
# =============================================================================

cat("\n--- Seniority and number of followers ---\n")
print(cor.test(legislators$seniority, cent$indegree))

par(mar = c(4, 4, 2, 1))
plot(legislators$seniority, cent$indegree,
     col = ifelse(party == "Democrat", "royalblue", "firebrick"),
     pch = 19, xlab = "Seniority (standardised)",
     ylab = "Followers received (in-degree)",
     main = "Are senior members followed more?")
abline(lm(cent$indegree ~ legislators$seniority), lty = 2)

# =============================================================================
# 7. RECIPROCITY
# =============================================================================
# Share of follows that are returned, within and across parties.

mutual_tie <- A * t(A)                         # 1 if i -> j and j -> i
same_party <- outer(party, party, "==")

cat("\n--- Share of ties that are reciprocated ---\n")
cat("Within party:", round(sum(mutual_tie * same_party) /
                             sum(A * same_party), 3), "\n")
cat("Across party:", round(sum(mutual_tie * !same_party) /
                             sum(A * !same_party), 3), "\n")

# =============================================================================
# 8. PLOT THE NETWORK
# =============================================================================
# Colour = party, size = followers received, black edges cross party lines.

ends_mat <- as_edgelist(g, names = FALSE)
cross    <- party[ends_mat[, 1]] != party[ends_mat[, 2]]

set.seed(42)   # the layout algorithm is random
par(mar = c(1, 1, 2, 1))
plot(g,
     layout = layout_with_fr(g),
     vertex.color = ifelse(party == "Democrat", "royalblue", "firebrick"),
     vertex.size = 4 + 1.5 * cent$indegree,
     vertex.label = NA,
     edge.arrow.size = 0.3,
     edge.color = ifelse(cross, "black", adjustcolor("grey70", 0.6)),
     main = "Follow network in Congress")
legend("bottomleft", bty = "n", cex = 0.8,
       legend = c("Democrat", "Republican", "Cross-party follow",
                  "Within-party follow"),
       pch = c(19, 19, NA, NA), lty = c(NA, NA, 1, 1),
       col = c("royalblue", "firebrick", "black", "grey70"))

# =============================================================================
# EXERCISES
# =============================================================================
# 1. In ergm_class.R, set the true party coefficient to 0 and re-run both
#    scripts. What happens to the observed vs expected within-party share?
# 2. Set the true mutual coefficient to 0. Does reciprocity still exceed density?
# 3. Which descriptive statistic would suggest adding nodeicov("seniority")
#    to an ERGM?
# 4. Compute the observed vs expected share for gender. Does it support
#    adding nodematch("gender")?
