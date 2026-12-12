#' Simulates Small-World GGM Data
#'
#' @description
#' Simulates data from a Gaussian Graphical Model (GGM) with a small-world
#' network structure. The generative process proceeds in three stages. First,
#' a ring lattice is constructed in which each node is connected to the
#' \code{neighbors + 1} nearest nodes on each side of the ring, where
#' \code{neighbors} is derived from \code{nodes} and \code{density}. Second, the lattice is randomly pruned to the target
#' \code{density}, introducing degree heterogeneity from the outset. Third,
#' edges are rewired with probability \code{rewire}, where rewired edges are
#' placed preferentially on node pairs with higher combined degree (degree-
#' weighted rewiring). This approach produces more realistic degree
#' distributions than standard Watts-Strogatz rewiring while preserving
#' the local clustering structure of the lattice. Edge weights are assigned
#' by structural priority: edges retained from the pruned lattice receive
#' larger partial correlation weights based on their original neighbor
#' distance, grounded in the empirical observation that shorter-distance
#' connections tend to carry stronger weights in psychometric networks.
#' The resulting network is used to generate multivariate normal (or skewed)
#' data. Parameters do not have default values (except
#' \code{negative_proportion}, \code{snr}, \code{skew}, \code{skew_range},
#' \code{target_condition}, \code{max_correlation}, \code{max_iterations},
#' \code{seed}, and \code{sign_balance}) and must each be set.
#' See Details and Examples to get started.
#'
#' @param nodes Numeric (length = 1).
#' Number of nodes in the network.
#' Minimum of three nodes. The total number of nodes should be between 8
#' and 54 to remain within the range of the empirical networks used to fit
#' the Weibull parameter model; values outside this range are accepted but
#' extrapolate the model and give a warning.
#'
#' @param density Numeric (length = 1).
#' Target edge density of the network after pruning the initial ring lattice.
#' Controls the number of nearest neighbors \code{k} on each side of the
#' ring (\code{neighbors}) via \eqn{k = \mathrm{round}((\text{nodes} \times
#' \frac{\text{nodes}-1}{2} \times \text{density}) / \text{nodes})}, subject
#' to a maximum of \eqn{\lfloor (\text{nodes}-1)/2 \rfloor} and a minimum of
#' 2. A ring lattice that connects each node to the \code{k + 1} nearest
#' nodes on each side is first generated and then pruned to this density,
#' introducing degree heterogeneity before rewiring.
#' Must be between 0 and 1. A minimum density sufficient to maintain a
#' connected graph is enforced; values below this threshold will produce an
#' informative error.
#'
#' @param rewire Numeric (length = 1).
#' Probability of rewiring each edge. Unlike the standard Watts-Strogatz
#' model, rewired edges are placed using degree-weighted random selection:
#' node pairs with higher combined degree have a greater probability of
#' receiving a rewired edge (see Details). Values near 0 preserve the
#' pruned lattice structure; values near 1 produce approximately random
#' networks. The small-world regime typically occurs at intermediate values
#' (roughly 0.01 to 0.30). Must be between 0 and 1.
#'
#' @param snr Numeric (length = 1).
#' Signal-to-noise ratio of the absolute partial correlation weights,
#' defined as \eqn{\bar{|w|} / \mathrm{SD}(|w|)}. Values less than 1
#' produce wider, more heterogeneous weight distributions; values greater
#' than 1 produce narrower, more homogeneous distributions. Empirically
#' observed SNR values ranged from 0.648 to 1.712; values outside this range
#' are accepted but will trigger a warning, as will a combination of
#' \code{nodes} and \code{snr} whose predicted edge weight distribution cannot
#' fall within the empirical bounds.
#'
#' The SNR applies to the distribution of \emph{all possible} edges, before
#' edges are selected for the network (as in the empirical partial correlation
#' matrices the model was fit to). Edge selection favors larger weights
#' (mirroring regularized estimation), so the SNR of the edges retained in the
#' simulated network is typically higher than the value specified here, and
#' increasingly so in sparser networks. Defaults to \code{1}.
#'
#' @param negative_proportion Numeric (length = 1).
#' Proportion of edges that are negative (inhibitory).
#' Must be between 0 and 0.50. The upper bound of 0.50 is a mathematical
#' constraint of the sign-flipping procedure used to assign negative edges
#' (see Details). If not provided, a value is sampled from a truncated
#' normal distribution reflecting the empirical distribution of the
#' proportion of negative edges among the edges selected by regularized
#' (EBICglasso) and Bayesian (BGGM) estimation across 194 psychometric
#' networks: mean = 0.19, SD = 0.14, bounded to \eqn{[0, 0.50]}.
#'
#' @param sample_size Numeric (length = 1).
#' Number of observations to generate from the population multivariate
#' normal distribution.
#'
#' @param skew Numeric (length = 1 or \code{nodes}).
#' Skew applied to each variable after generation from the multivariate
#' normal. Can be a single value (applied to all variables) or one value
#' per variable. Values are rounded to the nearest increment of 0.05 in
#' the range \eqn{[-2, 2]}. Defaults to \code{0} (no skew).
#'
#' @param skew_range Numeric (length = 2).
#' If provided, a skew value is drawn for each variable from the values in
#' this range (in increments of 0.05), overriding \code{skew}. Both values
#' must be between -2 and 2.
#'
#' @param target_condition Numeric (length = 1).
#' Target condition number (computed via \code{\link{kappa}} with \code{exact = TRUE}) of the
#' population correlation matrix. When the population correlation matrix is not
#' positive definite or its condition number exceeds this target, the network is
#' conditioned: the smallest ridge penalty \eqn{\lambda} added to the (unit)
#' diagonal of the precision matrix that makes the matrix positive definite and
#' brings the condition number to the target is found via root-finding
#' (\code{\link{uniroot}}; the approach follows Peeters et al., 2020).
#' Conditioning multiplies all edge weights by the same factor,
#' \eqn{1 / (1 + \lambda)}, returned as \code{convergence$shrinkage}, and draws
#' are not rejected for their condition number. The Weibull parameters returned
#' are those the edge weights were generated from, before conditioning. Lower
#' values give better-conditioned (more stable) matrices with more shrinkage of
#' the edge weights. The default of \code{20} lies between the median condition
#' numbers of the EBICglasso and BGGM networks (13 to 16) and of the sample
#' correlation matrices (23) of the empirical networks. Values up to \code{100}
#' are accepted but not recommended. Defaults to \code{20}.
#'
#' @param max_correlation Numeric (length = 1).
#' Maximum allowed absolute pairwise correlation in the population
#' correlation matrix (\code{population_correlation}). Any draw with an
#' absolute correlation greater than \code{max_correlation} is rejected and a
#' new attempt is made. Must be between 0 and 1. Defaults to \code{0.80}.
#'
#' @param max_iterations Numeric (length = 1).
#' Maximum number of attempts to find (1) a connected network structure,
#' (2) a network satisfying the small-world screening criterion, and (3) a
#' valid set of edge weights. The error message reports a frequency table
#' of rejection reasons to assist with diagnosing convergence failures.
#' Pruning the lattice to a connected graph is attempted up to
#' \code{max_iterations} times per attempt. Defaults to \code{100}.
#'
#' @param seed Numeric (length = 1).
#' Seed for reproducible results. The same \code{seed} gives the same results
#' (and does not change the random number stream of the R session).
#' Defaults to \code{NULL} (random seed)
#'
#' @param sign_balance Numeric (length = 1).
#' Probability that an edge keeps the sign implied by the node flips (see
#' Details), between 0 and 1. A value of \code{1} gives a structurally balanced
#' network, in which every triangle has an even number of negative edges (the
#' product of the signs of every triangle is positive), because all negative
#' edges arise from flipping nodes. A value of \code{0} draws the sign of each
#' edge independently (negative with probability
#' \code{negative_proportion}), so triangles are balanced only as often as
#' expected by chance. Values in between redraw the signs of a proportion
#' \code{1 - sign_balance} of the edges independently. Structurally balanced
#' networks are the hardest case for a positive definite precision matrix, so
#' lower values need ridge conditioning less often and shrink the edge weights
#' less. If not provided, a value is sampled from the empirical distribution of
#' the excess of balanced triangles over chance in the EBICglasso and BGGM
#' networks estimated for 194 psychometric datasets (EBICglasso networks are
#' mostly balanced; BGGM networks resemble independent signs), which is wide
#' (mean = 0.59, range = 0 to 1)
#'
#' @details
#' \strong{Lattice generation and pruning}
#'
#' The generative process begins by constructing a ring lattice in which each
#' node is connected to the nodes within ring distance \code{neighbors + 1}
#' (\code{neighbors + 1} nodes on each side of the ring). The
#' \code{+1} overshoot ensures the lattice always has more edges than the
#' target density, guaranteeing that pruning can proceed. The lattice is
#' then randomly pruned to the target \code{density} by removing edges
#' uniformly at random, subject to the constraint that the pruned graph
#' remains connected. Because removal is random, different nodes lose
#' different numbers of edges, producing a heterogeneous degree distribution
#' before any rewiring occurs. This heterogeneity provides a non-uniform
#' prior for the subsequent degree-weighted rewiring step.
#'
#' \strong{Degree-weighted rewiring}
#'
#' Each edge in the pruned lattice is independently selected for rewiring
#' with probability \code{rewire}. For each selected edge \eqn{(i, j)},
#' node \eqn{i} is kept fixed and the \eqn{j} endpoint is redirected to a
#' new target node. Valid targets are restricted to node pairs involving
#' node \eqn{i} that (1) are not currently connected, and (2) have never
#' been occupied during the current rewiring pass (i.e., were absent in
#' the original pruned lattice). Among valid targets, the new endpoint is
#' selected with probability proportional to \eqn{\sqrt{d_i + d_k}}, where
#' \eqn{d_i} and \eqn{d_k} are the current degrees of the two nodes in
#' the candidate pair. The square-root transformation moderates the
#' rich-get-richer tendency of linear preferential attachment, producing
#' degree heterogeneity consistent with the empirical range of psychometric
#' networks without generating extreme hubs. Node degrees are updated
#' incrementally after each rewire so that subsequent rewiring steps
#' reflect the current graph state.
#'
#' \strong{Edge weight assignment}
#'
#' Edge weights are assigned by ranking edges according to their distance
#' in the pruned lattice before rewiring. Edges retained from the pruned
#' lattice receive their original neighbor distance (1 = nearest neighbor,
#' 2 = second nearest, etc.); rewired edges are assigned a distance of
#' \code{neighbors + 1}, placing them at the bottom of the priority order.
#' Ties in distance are broken at random.
#' Absolute edge weights are drawn from a Weibull distribution whose
#' parameters are predicted from the network size and signal-to-noise ratio
#' using a Seemingly Unrelated Regression (SUR) model fitted
#' to 194 empirical psychometric networks (Huth et al., 2025). The sorted
#' (descending) Weibull weights are then mapped onto the distance ranking
#' so that the largest weights go to the shortest-distance edges. This
#' assignment is grounded in the empirical observation that shorter-distance
#' local connections tend to carry larger partial correlation weights in
#' psychometric networks.
#'
#' \strong{Negative edge assignment}
#'
#' Negative edges are introduced by flipping the signs of a subset of
#' nodes — multiplying all edges incident to those nodes by -1. The number
#' of nodes to flip is derived from \code{negative_proportion} via the
#' inversion formula \eqn{(1 - \sqrt{1 - 2p}) / 2}, where \eqn{p} is the
#' target proportion of negative edges. This formula assumes that an edge
#' is negative if and only if exactly one of its endpoints is flipped,
#' giving an expected negative proportion of \eqn{2 \cdot (k/n) \cdot
#' (1 - k/n)} for \eqn{k} flipped nodes out of \eqn{n} total. The formula
#' requires \eqn{p \leq 0.50}, which is why \code{negative_proportion} is
#' bounded at 0.50. The number of flipped nodes is rounded, so very small
#' proportions can result in no negative edges.
#'
#' Flipping nodes alone gives a structurally balanced signed network, which
#' has the same eigenvalues as the corresponding all-positive network and so
#' is the hardest case for a positive definite precision matrix. Empirical
#' networks are balanced to varying degrees (see \code{sign_balance}), so
#' each edge keeps the sign from the flips with probability
#' \code{sign_balance} and otherwise has its sign redrawn independently
#' (negative with probability \code{negative_proportion}). The proportion of
#' negative edges is therefore approximately \code{negative_proportion} for
#' any \code{sign_balance}.
#'
#' @return Returns a list of class \code{"pn_simulate"} with the same structure
#' as \code{simulate_factors} in \{latentFactoR\} containing (see
#' \code{\link{add_population_error}} to add population error):
#'
#' \item{data}{Numeric matrix of dimension \code{sample_size x nodes}
#' containing the simulated observations drawn from the population GGM.
#' Rows are cases; columns are variables named \code{V01}, \code{V02},
#' etc. Values are continuous (or skewed continuous when \code{skew != 0}).
#' To produce ordinal data, pass the columns through
#' \code{\link{categorize}}.}
#'
#' \item{population_correlation}{Population correlation matrix derived from the
#' GGM via \code{pcor2cor}}
#'
#' \item{parameters}{
#' A list containing the parameters used to generate the data:
#' \itemize{
#'   \item \code{nodes} --- Number of nodes (as supplied)
#'   \item \code{network} --- Population partial correlation matrix (the GGM
#'   edge weight matrix), with zeros for absent edges
#'   \item \code{density} --- Target edge density (as supplied)
#'   \item \code{neighbors} --- Number of nearest neighbors \code{k} on each
#'   side of the ring derived from \code{nodes} and \code{density}; the
#'   initial ring lattice connects nodes within ring distance
#'   \code{neighbors + 1} before pruning
#'   \item \code{rewire} --- Edge rewiring probability (as supplied)
#'   \item \code{negative_proportion} --- Proportion of negative edges,
#'   either as supplied or as sampled from the empirical distribution
#'   \item \code{sign_balance} --- Probability that an edge keeps the sign
#'   from the node flips, either as supplied or as sampled from the empirical
#'   distribution
#'   \item \code{weibull} --- Named numeric vector of length 2 giving the
#'   Weibull \code{shape} and \code{scale} parameters of the absolute edge
#'   weight distribution of all possible edges that the edge weights were
#'   drawn from (before the selection of edges for the network and before any
#'   ridge conditioning, which rescales the weights by \code{convergence$shrinkage}).
#'   \item \code{omega} --- Smallworldness omega statistic of the generated
#'   network (Telesford et al., 2011). Values near zero indicate small-world
#'   structure; negative values indicate lattice-like structure; positive
#'   values indicate random-like structure (see \code{\link[psychNetwoRk]{smallworldness}}).
#'   The regular (lattice) reference is the pruned ring lattice that the
#'   network was generated from (before rewiring), so \code{omega} reflects
#'   how far the network moved from its generating lattice (a network with
#'   almost no rewiring is near zero or negative). This differs from
#'   \code{\link[psychNetwoRk]{smallworldness}} called on \code{network}, which
#'   by default uses a degree-preserving lattice from
#'   \code{\link[psychNetwoRk]{proxswap_lattice}}; the two values are
#'   therefore not comparable (the proxswap reference gave omega about 0.3
#'   higher on average in simulations). The pruned lattice is not returned;
#'   use \code{smallworldness(network, method = "omega")} for a reference that
#'   depends only on the returned network. Random reference graphs are
#'   generated with the default 100 iterations
#'   \item \code{Q} --- Newman-Girvan modularity of the population network
#'   (\code{network}) computed via \code{igraph::modularity} on absolute edge
#'   weights, using the community partition returned by
#'   \code{igraph::cluster_leiden} with \code{objective_function =
#'   "modularity"}. Because \code{cluster_leiden} is a heuristic algorithm,
#'   \code{Q} reflects a high-quality but not necessarily optimal partition.
#'   Values near zero indicate absence of community structure, consistent
#'   with the network theory of psychopathology.
#'   \item \code{sample_size} --- Number of simulated observations
#'   \item \code{skew} --- Named numeric vector of per-variable skew values
#'   actually applied (after rounding and possible resampling)
#'   \item \code{convergence} --- Iteration and conditioning diagnostics:
#'   \itemize{
#'     \item \code{iterations} --- Number of sampling attempts needed to find
#'     a valid network
#'     \item \code{rejections} --- Character vector recording the rejection
#'     reason for each failed attempt. Common reasons include disconnected
#'     graph structure and maximum correlation exceeding
#'     \code{max_correlation}
#'     \item \code{lambda} --- Ridge penalty \eqn{\lambda} added to the unit diagonal of the
#'     precision matrix to ensure positive definiteness and the target condition
#'     number (edge weights are multiplied by \eqn{1 / (1 + \lambda)}); \code{NA} if
#'     no conditioning was required
#'     \item \code{shrinkage} --- Factor that all edge weights were multiplied by
#'     through ridge conditioning (1 if no conditioning was required)
#'     \item \code{condition} --- Condition number of the final population
#'     correlation matrix \code{population_correlation}
#'   }
#' }
#' }
#'
#' @examples
#' # Basic small-world network (moderate density, moderate rewiring)
#' result <- simulate_smallworld(
#'   nodes = 20,
#'   density = 0.30,
#'   rewire = 0.20,
#'   sample_size = 500
#' )
#'
#' # Lattice-like structure (low rewiring preserves local connectivity)
#' result <- simulate_smallworld(
#'   nodes = 20,
#'   density = 0.30,
#'   rewire = 0.01,
#'   sample_size = 500
#' )
#'
#' # Random-like structure (high rewiring destroys lattice regularity)
#' result <- simulate_smallworld(
#'   nodes = 20,
#'   density = 0.30,
#'   rewire = 0.80,
#'   sample_size = 500
#' )
#'
#' # Fix the proportion of negative edges
#' result <- simulate_smallworld(
#'   nodes = 20,
#'   density = 0.30,
#'   rewire = 0.20,
#'   sample_size = 500,
#'   negative_proportion = 0.20
#' )
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @references
#' \strong{Simulation approach for small-world networks} \cr
#' Christensen, A. P., Choi, J., Yang, H., & Xue, L. (2026).
#' Adaptive regularization via extreme value distributions for Gaussian
#' graphical models (arXiv:2609.05678). \emph{arXiv}.
#' \doi{10.48550/arXiv.2609.05678}
#'
#' \strong{Seminal introduction to the Watts-Strogatz small-world model} \cr
#' Watts, D. J., & Strogatz, S. H. (1998).
#' Collective dynamics of 'small-world' networks.
#' \emph{Nature}, \emph{393}(6684), 440--442.
#'
#' \strong{Logic for weight assignments} \cr
#' Muldoon, S. F., Bridgeford, E. W., & Bassett, D. S. (2016).
#' Small-world propensity and weighted brain networks.
#' \emph{Scientific Reports}, \emph{6}(1), 22057.
#'
#' \strong{Analytical approximation of random-graph average path length} \cr
#' Newman, M. E. J., Strogatz, S. H., & Watts, D. J. (2001).
#' Random graphs with arbitrary degree distributions and their applications.
#' \emph{Physical Review E}, \emph{64}(2), 026118.
#'
#' \strong{Empirical network data used to fit the Weibull SUR model} \cr
#' Huth, K. B. S., Haslbeck, J. M. B., Keetelaar, S., Van Holst, R. J., &
#' Marsman, M. (2025). Statistical evidence in psychological networks.
#' \emph{Nature Human Behaviour}.
#' \doi{10.1038/s41562-025-02314-2}
#'
#' \strong{Ridge regularization to a condition number} \cr
#' Peeters, C. F., van de Wiel, M. A., & van Wieringen, W. N. (2020).
#' The spectral condition number plot for regularization parameter evaluation.
#' \emph{Computational Statistics}, \emph{35}(2), 629--646.
#'
#' @export
#'
# Simulate Small-world GGM data ----
# Updated 04.12.2026
simulate_smallworld <- function(
    nodes, density, rewire, snr = 1, negative_proportion,
    sample_size, skew = 0, skew_range = NULL,
    target_condition = 20, max_correlation = 0.80,
    max_iterations = 100, seed = NULL, sign_balance
)
{

  # Set seed (reproducible results)
  seed_token <- seed_start(seed)
  on.exit(seed_end(seed_token), add = TRUE)

  # Check for missing negative proportion
  # (empirical values, bounded to [0, 0.50]; needs to be capped at 0.50
  # due to flipping variables)
  if(missing(negative_proportion)){
    negative_proportion <- default_negative_proportion(0.50)
  }

  # Check for missing sign balance
  # (empirical values from the EBICglasso and BGGM networks)
  if(missing(sign_balance)){
    sign_balance <- default_sign_balance()
  }

  # Check for input errors
  simulate_smallworld_errors(
    nodes, density, rewire, snr, negative_proportion, sign_balance, sample_size,
    skew, skew_range, target_condition, max_correlation, max_iterations
  )

  # Set neighbors
  neighbors <- get_neighbors(nodes, density)

  # Create lattice network
  lattice <- lattice_generate(nodes, neighbors + 1)

  # Obtain lower triangle
  lower_triangle <- lower.tri(lattice)

  # Generate structure and weights (rejected attempts are retried)
  loop <- simulation_loop(
    attempt = function(){

      # Prune lattice
      pruned_lattice <- prune2density(lattice, density, nodes, lower_triangle, max_iterations)

      # Small-world adjacency
      A <- smallworld_generate(pruned_lattice, rewire, lower_triangle)

      # Check adjacency
      if(!igraph::is_connected(convert2igraph(A))){
        stop("Could not find structure where every node was connected.", call. = FALSE)
      }

      # Get weights
      c(
        smallworld_weights(
          A, pruned_lattice, nodes, neighbors,
          snr, negative_proportion, sign_balance, target_condition,
          max_correlation, lower_triangle
        ),
        list(pruned_lattice = pruned_lattice)
      )

    },
    max_iterations = max_iterations, structure = "small-world"
  )
  output <- loop$output
  iter <- loop$iterations
  rejections <- loop$rejections
  pruned_lattice <- output$pruned_lattice

  # Generate data
  data_output <- simulate_data(
    n = sample_size, p = nodes, R = output$R, skew = skew, skew_range = skew_range
  )

  # Estimate modularity using optimal modularity detection
  igraph_network <- convert2igraph(abs(output$network))

  # Populate results
  # (same elements and order as `simulate_factors` in {latentFactoR})
  results <- list(
    data = data_output$data,
    population_correlation = output$R,
    parameters = list(
      nodes = nodes,
      network = output$network,
      density = density,
      neighbors = neighbors,
      rewire = rewire,
      negative_proportion = negative_proportion,
      sign_balance = sign_balance,
      weibull = output$params,
      omega = smallworldness(
        network = output$network, lattice = pruned_lattice, method = "omega"
      ),
      Q = igraph::modularity(
        igraph_network, igraph::cluster_leiden(
          igraph_network, objective_function =  "modularity"
        )$membership
      ),
      sample_size = sample_size,
      skew = data_output$skew,
      convergence = list(
        iterations = iter,
        rejections = rejections,
        lambda = output$lambda,
        shrinkage = output$shrinkage,
        condition = output$condition
      )
    )
  )

  # Add class
  class(results) <- "pn_simulate"

  # Return results
  return(results)

}

# Bug checking ----
# nodes = 20; density = 0.50; rewire = 0.10
# negative_proportion = 0.35; sign_balance = 0.50; sample_size = 1000
# skew = 0; skew_range = NULL; snr = 1
# target_condition = 20;
# max_correlation = 0.80; max_iterations = 100

#' @noRd
# Errors ----
# Updated 04.12.2026
simulate_smallworld_errors <- function(
    nodes, density, rewire, snr, negative_proportion, sign_balance, sample_size,
    skew, skew_range, target_condition, max_correlation, max_iterations
)
{

  # Errors for 'nodes'
  typeof_error(nodes, "numeric", "simulate_smallworld")
  length_error(nodes, 1, "simulate_smallworld")
  range_error(nodes, c(3, Inf), "simulate_smallworld")
  whole_number_error(nodes, "simulate_smallworld")

  # Warn outside of the range of the empirical networks
  if(nodes < 8 || nodes > 54){
    warning(
      paste0(
        "The number of nodes (", nodes, ") is outside of the range of the ",
        "empirical networks used to fit the Weibull parameter model (8-54); ",
        "edge weights are extrapolated"
      ), call. = FALSE
    )
  }

  # Errors for 'density'
  typeof_error(density, "numeric", "simulate_smallworld")
  length_error(density, 1, "simulate_smallworld")
  range_error(density, c(0, 1), "simulate_smallworld")

  # Minimum edges required for a connected graph
  min_edges <- nodes - 1
  target_edges <- round(density * (nodes * (nodes - 1) / 2))

  # Check for whether connected graph is possible
  if(target_edges < min_edges){
    stop(
      paste0(
        "Target density (", round(density, 3), ") is too low to maintain ",
        "a connected graph for ", nodes, " nodes. ",
        "Minimum required density: ", round(min_edges / (nodes * (nodes - 1) / 2), 3)
      ), call. = FALSE
    )
  }

  # Errors for 'rewire'
  typeof_error(rewire, "numeric", "simulate_smallworld")
  length_error(rewire, 1, "simulate_smallworld")
  range_error(rewire, c(0, 1), "simulate_smallworld")

  # Errors for 'sign_balance'
  typeof_error(sign_balance, "numeric", "simulate_smallworld")
  length_error(sign_balance, 1, "simulate_smallworld")
  range_error(sign_balance, c(0, 1), "simulate_smallworld")

  # Shared errors
  check_simulation_inputs(
    nodes, snr, negative_proportion, 0.50, sample_size,
    skew, skew_range, target_condition, max_correlation, max_iterations,
    "simulate_smallworld"
  )

}

#' @noRd
# Get number of neighbors based on density ----
# Updated 08.03.2026
get_neighbors <- function(nodes, density)
{

  # Degrees of freedom
  half_df <- (nodes - 1) / 2

  # Total edges with density
  edges <- nodes * half_df * density

  # Return with minimum neighbor check
  return(
    max(
      min(
        max(round(edges / nodes), 1), # neighbors implied by the density
        floor(half_df) # at most half of the other nodes
      ), 2 # at least two neighbors
    )
  )

}

#' @noRd
# Generate lattice ----
# Updated 10.12.2026
lattice_generate <- function(nodes, neighbors)
{

  # Set up distance matrix
  distance_matrix <- ring_distance(nodes)

  # Convert distance matrix to zeros and ones
  distance_matrix[] <- as.numeric(distance_matrix <= neighbors)

  # Ensure zero diagonal
  diag(distance_matrix) <- 0

  # Return lattice
  return(distance_matrix)

}

#' @noRd
# Prune neighbors to density ----
# Updated 13.04.2026
prune2density <- function(lattice, density, nodes, lower_triangle, max_attempts = 100)
{

  # Store original lattice
  original_lattice <- lattice

  # Initialize lower triangle
  lattice_copy <- original_lattice[lower_triangle]

  # Compute target edges
  target_edges <- round(
    density * (nodes * (nodes - 1) / 2)
  )

  # Initialize connectedness
  connected <- FALSE
  attempts <- 0

  # Connectedness loop
  while(!connected){

    # Check for maximum attempts
    attempts <- attempts + 1
    if(attempts > max_attempts){
      stop("Could not prune the lattice to a connected graph at the target density", call. = FALSE)
    }

    # Initialize lower lattice
    lattice_lower <- lattice_copy

    # Obtain current edges
    nonzero <- which(lattice_lower != 0)
    current_edges <- length(nonzero)

    # Obtain number of nodes to remove
    remove_edges <- current_edges - target_edges

    # Check for whether edges is zero or negative
    if(remove_edges < 1){
      return(lattice)
    }

    # Select edges and remove them
    lattice_lower[shuffle(nonzero, remove_edges)] <- 0

    # Reconstruct lattice
    lattice[] <- 0
    lattice[lower_triangle] <- lattice_lower
    lattice <- lattice + t(lattice)

    # Check connectedness
    connected <- igraph::is_connected(convert2igraph(lattice))

  }

  # Return lattice
  return(lattice)

}

#' @noRd
# Generate smallworld ----
# Updated 16.03.2026
smallworld_generate <- function(lattice, rewire, lower_triangle)
{

  # Obtain degree
  degree <- colSums(lattice, na.rm = TRUE)

  # Create sparse network data frame
  sparse_lattice <- sparse_network(lattice)

  # Add degrees
  sparse_lattice$degree <- outer(degree, degree, "+")[lower_triangle]

  # Determine rewired edges
  current_edges <- sparse_lattice$weight != 0
  edge_indices <- which(current_edges)
  valid_targets <- which(!current_edges)
  rewire_edges <- edge_indices[runif_xoshiro(length(edge_indices)) < rewire]
  n_rewire <- length(rewire_edges)

  # Check for no rewiring
  if(n_rewire > 0){

    # Loop over edges to rewire
    for(edge in rewire_edges){

      # Check for no more updates
      if(length(valid_targets) == 0){
        break
      }

      # Get edge indices
      node_i <- sparse_lattice$row[edge]
      node_j <- sparse_lattice$col[edge]

      # Get candidate edges
      candidate_edges <- intersect(
        which((sparse_lattice$row == node_i) | (sparse_lattice$col == node_i)),
        valid_targets
      )

      # Check for candidate edges
      if(length(candidate_edges) == 0){
        next
      }

      # Get weights based on degree
      zero_degree <- sqrt(sparse_lattice$degree[candidate_edges])

      # Get rewire location
      location <- weighted_shuffle(x = candidate_edges, size = 1, prob = zero_degree / sum(zero_degree))

      # Update edges
      sparse_lattice$weight[edge] <- 0
      sparse_lattice$weight[location] <- 1

      # Get rewired index
      rewired_j <- swiftelse(
        sparse_lattice$row[location] == node_i,
        sparse_lattice$col[location],
        sparse_lattice$row[location]
      )

      # Obtain indices
      node_j_index <- (sparse_lattice$row == node_j) | (sparse_lattice$col == node_j)
      rewired_j_index <- (sparse_lattice$row == rewired_j) | (sparse_lattice$col == rewired_j)

      # Update degrees
      sparse_lattice$degree[node_j_index] <- sparse_lattice$degree[node_j_index] - 1
      sparse_lattice$degree[rewired_j_index] <- sparse_lattice$degree[rewired_j_index] + 1

      # Update valid_targets
      valid_targets <- setdiff(valid_targets, location)

    }

  }

  # Obtain nonzeros
  nonzero_network <- sparse_lattice[sparse_lattice$weight == 1,]

  # Rebuild network
  lattice[] <- 0
  lattice[cbind(nonzero_network$row, nonzero_network$col)] <-
  lattice[cbind(nonzero_network$col, nonzero_network$row)] <- 1


  # Return network
  return(lattice)

}

#' @noRd
# Smallworld weight generation ----
# Updated 06.12.2026
smallworld_weights <- function(
    A, lattice, nodes, neighbors,
    snr, negative_proportion, sign_balance, target_condition,
    max_correlation, lower_triangle
)
{

  # Set up distance matrix
  distance_matrix <- ring_distance(nodes)

  # Set edges
  lattice_edges <- lattice == 1
  A_edges <- A == 1

  # Distances in the small-world network: edges retained from the pruned
  # lattice keep their ring distance; rewired edges are assigned a distance
  # of `neighbors + 1` (the bottom of the priority order)
  smallworld <- (lattice_edges & A_edges) * distance_matrix
  smallworld[!lattice_edges & A_edges] <- neighbors + 1

  # Obtain nonzero edges
  nonzero <- A[lower_triangle] != 0

  # Initialize network
  network <- matrix(0, nrow = nodes, ncol = nodes)

  # Generate edges (returned edges are sorted)
  edges <- generate_edges(nonzero = sum(nonzero), p = nodes, blocks = Inf, snr = snr)

  # Set weights order (ties broken at random)
  # Follows: Muldoon, Bridgeford, & Bassett's (2016) implementation
  weight_order <- rank_random(smallworld[lower_triangle][nonzero])
  network[lower_triangle][nonzero] <- edges[weight_order]
  network <- network + t(network) # make symmetric

  # Get signs
  network <- determine_signs(network, nodes, negative_proportion, sign_balance)

  # Add names
  dimnames(network) <- list(node_names(nodes), node_names(nodes))

  # Population correlations, conditioning, and validity checks
  return(
    condition_and_validate(
      network, attr(edges, "params"), target_condition, max_correlation, lower_triangle
    )
  )

}

#' @noRd
# Determine balance of signs ----
# Flipping nodes gives a structurally balanced signed network (every cycle has
# an even number of negative edges), which has the same spectrum as an
# all-positive network and so is the hardest case for positive definiteness.
# Each edge keeps the sign from the node flips with probability `sign_balance`;
# otherwise its sign is drawn independently (negative with probability
# `negative_proportion`). `sign_balance = 1` is the fully balanced network and
# `sign_balance = 0` is independent signs
# Updated 03.12.2026
determine_signs <- function(network, nodes, negative_proportion, sign_balance = 1)
{

  # Check for zero negative weights
  if(negative_proportion == 0){
    return(network)
  }

  # Convert negative_proportion (edge-level) to node flip proportion
  flip_proportion <- (1 - sqrt(1 - 2 * negative_proportion)) / 2
  flip_number <- round(nodes * flip_proportion)

  # Number of flipped nodes (at most half of the nodes)
  flip_number <- min(flip_number, floor(nodes / 2))

  # Flip nodes
  if(flip_number > 0){

    # Determine node indices
    index <- shuffle(seq_len(nodes), flip_number)

    # Flip nodes
    network[index,] <- -network[index,]
    network[,index] <- -network[,index]

  }

  # Redraw the signs of a proportion of edges independently
  if(sign_balance < 1){

    # Obtain the edges (lower triangle) and the edges to redraw
    edges <- which(lower.tri(network) & network != 0)
    redraw <- edges[runif_xoshiro(length(edges)) < (1 - sign_balance)]

    # Check for edges to redraw
    if(length(redraw) > 0){

      # Redraw signs
      network[redraw] <- abs(network[redraw]) *
        swiftelse(runif_xoshiro(length(redraw)) < negative_proportion, -1, 1)

      # Make symmetric
      network[upper.tri(network)] <- t(network)[upper.tri(network)]

    }

  }

  # Return the network
  return(network)

}