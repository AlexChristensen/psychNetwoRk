#' Simulates Stochastic Block Model Data
#'
#' @description
#' Simulates data from a Gaussian Graphical Model (GGM) with a stochastic
#' block model (SBM) structure. Nodes are partitioned into communities, with
#' edge density controlled separately within and between communities via a
#' \code{blocks x blocks} density matrix. Absolute edge weights are drawn from
#' a Weibull distribution whose parameters are predicted from the network size
#' and signal-to-noise ratio using a Seemingly Unrelated
#' Regression (SUR) model fitted to 194 empirical psychometric networks
#' (Huth et al., 2025). With a single block (\code{blocks = 1}), edge weights
#' are instead drawn from a log-normal distribution centered on the mean partial
#' correlation implied by a unidimensional latent factor model, which shrinks
#' with the number of nodes, and \code{snr} has no effect on them (see \code{blocks}). The
#' resulting population partial correlation matrix is used to generate
#' multivariate normal (or skewed) data.
#'
#' A \code{diffusion} parameter controls the minimum proportion of the
#' strongest edges that are reserved for within-community positions. Because
#' the remaining edges are shuffled randomly, the effective within-community
#' advantage will generally exceed \code{1 - diffusion}; see Details.
#'
#' Parameters do not have default values (except \code{snr},
#' \code{negative_proportion}, \code{diffusion}, \code{diffusion_range},
#' \code{skew}, \code{skew_range}, \code{target_condition},
#' \code{max_correlation}, \code{max_iterations}, and \code{seed}) and must
#' each be set. See Details and Examples to get started.
#'
#' @param nodes Numeric (length = 1 or \code{blocks}).
#' Number of nodes per community block. Can be a single value applied to all
#' blocks, or a vector of length \code{blocks} specifying each block's size
#' individually. Minimum of three nodes per block. The total number of nodes
#' (\code{sum(nodes)}) should be between 8 and 54 to remain within the range
#' of the empirical networks used to fit the Weibull parameter model; values
#' outside this range are accepted but extrapolate the model and give a warning.
#'
#' @param blocks Numeric (length = 1).
#' Number of community blocks. With more than one block, absolute edge weights
#' follow the Weibull distribution described in \code{snr}. With
#' \code{blocks = 1} (a unidimensional network), edge weights are instead
#' generated to resemble the partial correlations of a unidimensional latent
#' factor model, without specifying factor loadings. Under a unidimensional
#' factor model, every partial correlation lies between zero and its
#' zero-order correlation (van Bork et al., 2018) and the partial correlations
#' shrink toward zero as the number of variables increases (Waldorp & Marsman,
#' 2021). With a mean zero-order correlation \eqn{\bar{r}} among
#' \eqn{p = } \code{sum(nodes)} variables, the mean partial correlation is
#' \deqn{\bar{\rho} = \frac{\bar{r}}{1 + (p - 2)\bar{r}},}
#' which is exact for equal loadings and keeps the mean node strength,
#' \eqn{(p - 1)\bar{\rho}}, below one. Once per network, \eqn{\bar{r}} is drawn
#' from \eqn{U(0.25, 0.49)} (the zero-order correlations of loadings between
#' 0.50 and 0.70). The dispersion \eqn{\sigma} (\code{sdlog}) is fixed at
#' 0.05, obtained from the partial correlations of unidimensional structures
#' simulated with \{latentFactoR\}, and does not depend on the number of
#' variables. Absolute weights of all possible edges are then drawn from a
#' log-normal distribution with expected value \eqn{\bar{\rho}},
#' \eqn{\exp(\log\bar{\rho} - \sigma^2 / 2 + \sigma Z)} with
#' \eqn{Z \sim N(0, 1)}. Weights are therefore always positive and become
#' weaker as \code{nodes} increases. They do not depend on \code{snr}, the
#' Weibull model is not used, and the warnings about the range of the
#' empirical networks for \code{nodes} and \code{snr} are not given. Edge
#' selection (see \code{snr}), the maximum weight check, and ridge conditioning
#' are applied in the same way as with multiple blocks.
#'
#' @param density_matrix Matrix (dim = \code{blocks x blocks}).
#' A symmetric numeric matrix specifying edge probabilities within and between
#' community blocks. Diagonal entry \eqn{[i,i]} gives the within-block edge
#' probability for community \eqn{i}; off-diagonal entry \eqn{[i,j]}
#' (\eqn{i \neq j}) gives the between-block edge probability for the pair of
#' communities \eqn{i} and \eqn{j}. All entries must be in \eqn{[0, 1]} and
#' the matrix must be symmetric (i.e., \code{density_matrix[i,j] ==
#' density_matrix[j,i]}). See Details for construction guidance.
#'
#' @param snr Numeric (length = 1).
#' Signal-to-noise ratio of the absolute partial correlation weights,
#' defined as \eqn{\bar{|w|} / \mathrm{SD}(|w|)}. This ratio governs the
#' shape and scale of the Weibull distribution used to generate edge weights:
#' values below 1 produce wider, more heterogeneous weight distributions;
#' values above 1 produce narrower, more homogeneous distributions. Note that
#' the same SNR can arise from different combinations of mean and standard
#' deviation (e.g., mean = 0.05, SD = 0.05 and mean = 0.15, SD = 0.15 both
#' give SNR = 1), so SNR alone does not determine the absolute magnitude of
#' edge weights, which is additionally governed by \code{nodes}
#' via \code{\link{weibull_parameters}}. \strong{Only used when
#' \code{blocks > 1}}: with \code{blocks = 1}, edge weights do not come from
#' the Weibull distribution and \code{snr} does not change them (see
#' \code{blocks}), although the inputs are still checked against the empirical
#' bounds below. Empirically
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
#' Proportion of all edges that are negative (inhibitory connections). Only
#' between-community edges can be negative (all within-community edges are
#' positive), so each between-community edge is independently signed negative
#' with probability \code{negative_proportion} divided by the proportion of
#' edges that are between communities (a Bernoulli draw per edge), and the
#' realized proportion varies around the specified value. A warning is given
#' when the specified value exceeds the proportion of edges that are between
#' communities (all between-community edges are then negative). Must be
#' between 0 and 1. If not provided, a value is sampled from a truncated normal
#' distribution reflecting the empirical distribution of the proportion of
#' negative edges among the edges selected by regularized (EBICglasso) and
#' Bayesian (BGGM) estimation across 194 psychometric networks: mean = 0.19,
#' SD = 0.14, bounded to \eqn{[0, 0.60]}.
#'
#' @param diffusion Numeric (length = 1).
#' Controls the minimum proportion of the top-ranked edges (by absolute
#' weight) that are guaranteed to be placed within communities rather than
#' distributed freely across the network. Specifically, \code{1 - diffusion}
#' of the within-community edges are reserved for the highest-weight draws;
#' the remaining edges (both within- and between-community) are filled from
#' a randomly shuffled pool. Because shuffled edges can land within communities
#' by chance, the actual proportion of top edges that end up within communities
#' will on average exceed \code{1 - diffusion}. Lower values of
#' \code{diffusion} (e.g., \code{0.10}) therefore produce stronger community
#' contrast than higher values (e.g., \code{0.90}), but \code{diffusion}
#' should be interpreted as a floor on within-community weight concentration,
#' not an exact control. Defaults to \code{0}. Must be between 0 and 1.
#'
#' @param diffusion_range Numeric (length = 2).
#' If provided, overrides \code{diffusion} by drawing the diffusion proportion
#' uniformly from this interval on each call. Useful for introducing
#' replication-to-replication variability in community contrast. For example,
#' \code{diffusion_range = c(0.05, 0.20)} samples a value between 5\% and
#' 20\% on each draw. The same floor interpretation applies as for
#' \code{diffusion}. Both values must be between 0 and 1.
#'
#' @param sample_size Numeric (length = 1).
#' Number of observations to generate from the population multivariate
#' distribution.
#'
#' @param skew Numeric (length = 1 or \code{sum(nodes)}).
#' Skew applied to each variable after generation from the multivariate
#' normal. Can be a single value applied to all variables, or one value per
#' variable. Values are rounded to the nearest 0.05 increment and must be
#' in \eqn{[-2, 2]}. Defaults to \code{0} (no skew).
#'
#' @param skew_range Numeric (length = 2).
#' If provided, overrides \code{skew} by drawing a skew value independently
#' for each variable from the values in this interval (in increments of 0.05).
#' Both values must be in \eqn{[-2, 2]}.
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
#' Maximum number of attempts to find a connected network with valid edge
#' weights before stopping with an error. The error message reports a
#' frequency table of rejection reasons to assist with diagnosing convergence
#' failures. Defaults to \code{100}.
#'
#' @param seed Numeric (length = 1).
#' Seed for reproducible results. The same \code{seed} gives the same results
#' (and does not change the random number stream of the R session).
#' Defaults to \code{NULL} (random seed)
#'
#' @details
#' \strong{Constructing \code{density_matrix}}
#'
#' The \code{density_matrix} is a \code{blocks x blocks} symmetric matrix
#' where entry \eqn{[i,i]} gives the within-block edge probability for
#' community \eqn{i}, and entry \eqn{[i,j]} (for \eqn{i \neq j}) gives the
#' between-block edge probability for communities \eqn{i} and \eqn{j}. The
#' simplest construction uses a uniform off-diagonal density with
#' block-specific diagonals:
#'
#' \preformatted{
#' # Uniform within (0.90) and between (0.20) density for 3 blocks
#' dm <- matrix(0.20, nrow = 3, ncol = 3)
#' diag(dm) <- 0.90
#' }
#'
#' For asymmetric community structure, each diagonal entry can differ:
#'
#' \preformatted{
#' # Varying within-block density per community
#' dm <- matrix(0.20, nrow = 3, ncol = 3)
#' diag(dm) <- c(0.85, 0.90, 0.95)
#' }
#'
#' For full pairwise control over between-block densities, specify the
#' complete symmetric matrix directly:
#'
#' \preformatted{
#' dm <- matrix(c(
#'   0.90, 0.20, 0.10,
#'   0.20, 0.85, 0.30,
#'   0.10, 0.30, 0.95
#' ), nrow = 3, ncol = 3)
#' }
#'
#' \strong{Diffusion and within-community weight concentration}
#'
#' The \code{diffusion} parameter does not exactly fix the proportion of
#' top-ranked edges placed within communities. Instead, \code{1 - diffusion}
#' of the within-community edge slots are filled deterministically from the
#' highest-weight draws. The remaining edge slots (within- and
#' between-community alike) are filled from a randomly shuffled pool of
#' lower-ranked weights, meaning some additional high-weight edges will land
#' within communities by chance. The realized within-community weight
#' advantage will therefore always be at least as large as implied by
#' \code{1 - diffusion}, and typically larger. The \code{Q} field in the
#' returned \code{parameters} list (Newman-Girvan modularity) provides a
#' post-hoc summary of the actual community contrast achieved.
#'
#' The highest-weight (reserved) edges are balanced across communities rather
#' than being shuffled across the whole network: each community receives a
#' share of the reserved edges proportional to its number of within-community
#' edges, and the reserved weights are interleaved so that every community
#' receives a similar mix of strong and weaker weights. This prevents a
#' community from being left with only weak within-community edges by chance.
#'
#' \strong{Minimum within-community edges}
#'
#' Within-community edges are sampled from the diagonal of
#' \code{density_matrix}. To avoid communities that are nearly empty by
#' chance (particularly with few nodes per block), every community is
#' guaranteed at least \code{nodes - 1} within-community edges (or all
#' possible edges, whichever is smaller). When a sampled community has fewer
#' edges, edges are added at random from its absent edges. For very low
#' within-community densities, this floor may raise the realized density above
#' the requested value.
#'
#' @return Returns a list of class \code{"pn_simulate"} with the same structure
#' as \code{simulate_factors} in \{latentFactoR\} containing (see
#' \code{\link{add_population_error}} to add population error):
#'
#' \item{data}{Numeric matrix of dimension \code{sample_size x sum(nodes)}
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
#'   \item \code{blocks} --- Number of community blocks
#'   \item \code{nodes} --- Integer vector of length \code{blocks} giving the
#'   number of nodes per block (scalar input is expanded to this length)
#'   \item \code{network} --- Population partial correlation matrix (the GGM
#'   edge weight matrix), with zeros for absent edges
#'   \item \code{membership} --- Named integer vector of length
#'   \code{sum(nodes)} giving the community block assignment (1 to
#'   \code{blocks}) for each node
#'   \item \code{density_matrix} --- The \code{blocks x blocks} density matrix
#'   as supplied
#'   \item \code{negative_proportion} --- The proportion of all edges
#'   requested to be negative (only between-community edges can be negative),
#'   either as supplied or as sampled from the empirical distribution
#'   \item \code{diffusion} --- Numeric vector of length 2 giving the
#'   within-block reservation range as a proportion of within-community edges,
#'   on the internal scale used by the sampler (i.e., \code{range(1 -
#'   diffusion)} or \code{range(1 - diffusion_range)}). Both values are equal
#'   when \code{diffusion} is scalar. Note this is the complement of the
#'   user-supplied \code{diffusion} value and represents the fraction of
#'   within-community slots filled from the top-ranked draws.
#'   \item \code{weibull} --- Named numeric vector of length 2 giving the
#'   Weibull \code{shape} and \code{scale} parameters of the absolute edge
#'   weight distribution of all possible edges that the edge weights were
#'   drawn from (before the selection of edges for the network and before any
#'   ridge conditioning, which rescales the weights by \code{convergence$shrinkage}).
#'   With \code{blocks = 1}, the edge weights were not drawn from this
#'   distribution (see \code{blocks}), so these values are only the Weibull
#'   parameters that were sampled for \code{nodes} and \code{snr} and are not
#'   a description of the simulated weights.
#'   \item \code{omega} --- Smallworldness omega statistic of the generated
#'   network (Telesford et al., 2011). Values near zero indicate small-world
#'   structure; negative values indicate lattice-like structure; positive
#'   values indicate random-like structure (see \code{\link[psychNetwoRk]{smallworldness}}).
#'   Computed with \code{smallworldness(network, method = "omega")}, which uses
#'   a degree-preserving lattice from \code{\link[psychNetwoRk]{proxswap_lattice}}
#'   and 100 random reference graphs (unlike \code{simulate_smallworld}, which
#'   uses the pruned lattice that the network was generated from)
#'   \item \code{Q} --- Newman-Girvan modularity of the population network
#'   (\code{network}) with respect to the block membership, computed via
#'   \code{igraph::modularity} on absolute edge weights. Provides a summary
#'   of the community contrast actually achieved after weight assignment and
#'   any ridge conditioning.
#'   \item \code{sample_size} --- Number of simulated observations
#'   \item \code{skew} --- Named numeric vector of per-variable skew values
#'   actually applied (after rounding and possible resampling)
#'   \item \code{convergence} --- Iteration and conditioning diagnostics:
#'   \itemize{
#'     \item \code{iterations} --- Number of sampling attempts needed to find a
#'     valid network (including graph structure and edge weight draws)
#'     \item \code{rejections} --- Character vector of length
#'     \code{max_iterations} recording the rejection reason for each failed
#'     attempt; entries for successful or unused iterations are empty strings.
#'     Common reasons include disconnected graph structure and maximum
#'     correlation exceeding \code{max_correlation}.
#'     \item \code{lambda} --- Ridge penalty \eqn{\lambda} added to the unit diagonal of the
#'     precision matrix to ensure positive definiteness and the target condition
#'     number (edge weights are multiplied by \eqn{1 / (1 + \lambda)}); \code{NA} if
#'     no conditioning was required
#'     \item \code{shrinkage} --- Factor that all edge weights were multiplied by
#'     through ridge conditioning (1 if no conditioning was required)
#'     \item \code{condition} --- Condition number of the final population
#'     correlation matrix \code{population_correlation}, computed via \code{kappa} with
#'     \code{exact = TRUE}
#'   }
#' }
#' }
#'
#' @examples
#' # Construct density matrix for 3 blocks with uniform densities
#' dm <- matrix(0.20, nrow = 3, ncol = 3)
#' diag(dm) <- 0.90
#'
#' # Basic 3-block simulation with equal-sized communities
#' result <- simulate_sbm(
#'   nodes = 6, # 6 nodes per block = 18 total
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm
#' )
#' \donttest{
#' # Unequal block sizes
#' result <- simulate_sbm(
#'   nodes = c(4, 6, 8), # 18 total nodes
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm
#' )
#'
#' # Varying within-block density per community
#' dm_varying <- matrix(0.20, nrow = 3, ncol = 3)
#' diag(dm_varying) <- c(0.85, 0.90, 0.95)
#'
#' result <- simulate_sbm(
#'   nodes = 6,
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm_varying
#' )
#'
#' # Full pairwise between-block density control
#' dm_pairwise <- matrix(c(
#'   0.90, 0.20, 0.10,
#'   0.20, 0.85, 0.30,
#'   0.10, 0.30, 0.95
#' ), nrow = 3, ncol = 3)
#'
#' result <- simulate_sbm(
#'   nodes = 6,
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm_pairwise
#' )
#'
#' # Fix the proportion of negative edges (between-community edges only)
#' result <- simulate_sbm(
#'   nodes = 6,
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm,
#'   negative_proportion = 0.20
#' )
#'
#' # Introduce variability in diffusion across replications
#' result <- simulate_sbm(
#'   nodes = 6,
#'   blocks = 3,
#'   sample_size = 500,
#'   density_matrix = dm,
#'   diffusion_range = c(0.30, 0.70)
#' )
#' }
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @references
#' \strong{Simulation approach for stochastic block model networks} \cr
#' Christensen, A. P., & Choi, J. (2026).
#' Network accuracy across levels of analysis using stochastic block models.
#' \emph{Psychological Methods}.
#' \doi{10.1037/met0000853}
#'
#' \strong{Seminal introduction to Stochastic Block Models} \cr
#' Holland, P. W., Laskey, K. B., & Leinhardt, S. (1983).
#' Stochastic blockmodels: First steps.
#' \emph{Social Networks}, \emph{5}(2), 109--137.
#'
#' \strong{Empirical network data used to fit the Weibull SUR model} \cr
#' Huth, K. B. S., Haslbeck, J. M. B., Keetelaar, S., Van Holst, R. J., &
#' Marsman, M. (2025). Statistical evidence in psychological networks.
#' \emph{Nature Human Behaviour}.
#' \doi{10.1038/s41562-025-02314-2}
#'
#' \strong{Partial correlations implied by unidimensional factor models} \cr
#' van Bork, R., Grasman, R. P. P. P., & Waldorp, L. J. (2018).
#' Unidimensional factor models imply weaker partial correlations than
#' zero-order correlations.
#' \emph{Psychometrika}, \emph{83}(2), 443--452.
#' \doi{10.1007/s11336-018-9607-z}
#'
#' Waldorp, L., & Marsman, M. (2021).
#' Relations between networks, regression, partial correlation, and the latent
#' variable model.
#' \emph{Multivariate Behavioral Research}.
#' \doi{10.1080/00273171.2021.1938959}
#'
#' \strong{Ridge regularization to a condition number} \cr
#' Peeters, C. F., van de Wiel, M. A., & van Wieringen, W. N. (2020).
#' The spectral condition number plot for regularization parameter evaluation.
#' \emph{Computational Statistics}, \emph{35}(2), 629--646.
#'
#' @export
#'
# Simulate SBM GGM data ----
# Updated 12.12.2026
simulate_sbm <- function(
    nodes, blocks, density_matrix,
    snr = 1, diffusion = 0, diffusion_range = NULL,
    negative_proportion, sample_size,
    skew = 0, skew_range = NULL,
    target_condition = 20, max_correlation = 0.80,
    max_iterations = 100, seed = NULL
)
{

  # Set seed (reproducible results)
  seed_token <- seed_start(seed)
  on.exit(seed_end(seed_token), add = TRUE)

  # Check for missing negative proportion
  # (empirical values, bounded to [0, 0.60])
  if(missing(negative_proportion)){
    negative_proportion <- default_negative_proportion(0.60)
  }

  # Check for input errors
  ## Returns updated nodes to ensure same length as blocks
  nodes <- simulate_sbm_errors(
    nodes, blocks, density_matrix,
    snr, negative_proportion, sample_size, skew, skew_range,
    diffusion, diffusion_range,
    target_condition, max_correlation, max_iterations
  )

  # Check for single block
  if(blocks == 1){
    diffusion <- negative_proportion <- 0
  }

  # Determine total number of nodes
  total_nodes <- sum(nodes)

  # Get community sequence
  community_sequence <- seq_len(blocks)

  # Set membership
  membership <- sort(rep(community_sequence, times = nodes))

  # Set up membership matrix
  membership_matrix <-  outer(membership, membership, "==")

  # Obtain lower triangle
  lower_triangle <- lower.tri(membership_matrix)

  # Generate structure and weights (rejected attempts are retried)
  loop <- simulation_loop(
    attempt = function(){

      # Get block matrix
      block_matrix <- generate_sbm(
        membership_matrix, blocks, membership, density_matrix, lower_triangle
      )

      # Check block matrix
      if(!igraph::is_connected(convert2igraph(block_matrix))){
        stop("Could not find structure where every node was connected.", call. = FALSE)
      }

      # Get weights
      sbm_weights(
        blocks, block_matrix, membership, membership_matrix,
        snr, total_nodes, negative_proportion,
        diffusion, diffusion_range, target_condition,
        max_correlation, lower_triangle
      )

    },
    max_iterations = max_iterations, structure = "SBM"
  )
  output <- loop$output
  iter <- loop$iterations
  rejections <- loop$rejections

  # Warn if the proportion of negative edges is not reachable
  # (only between-community edges can be negative)
  if(negative_proportion > output$negative_available){
    warning(
      paste0(
        "`negative_proportion` (", round(negative_proportion, 3), ") cannot be ",
        "reached: only ", round(output$negative_available, 3), " of the edges are ",
        "between communities (the only edges that can be negative), so every ",
        "between-community edge was set negative"
      ), call. = FALSE
    )
  }

  # Generate data
  data_output <- simulate_data(
    n = sample_size, p = total_nodes, R = output$R, skew = skew, skew_range = skew_range
  )

  # Populate results
  # (same elements and order as `simulate_factors` in {latentFactoR})
  results <- list(
    data = data_output$data,
    population_correlation = output$R,
    parameters = list(
      blocks = blocks,
      nodes = nodes,
      network = output$network,
      membership = output$membership,
      density_matrix = density_matrix,
      negative_proportion = negative_proportion,
      diffusion = output$diffusion,
      weibull = output$params,
      omega = smallworldness(network = output$network, method = "omega"),
      Q = igraph::modularity(convert2igraph(abs(output$network)), output$membership),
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
# nodes = 6; blocks = 3; sample_size = 1000
# density_matrix = matrix(0.20, nrow = blocks, ncol = blocks)
# diag(density_matrix) <- 0.90
# snr = 1; negative_proportion = 0.35
# skew = 0; skew_range = NULL
# diffusion = 0.05; diffusion_range = NULL
# target_condition = 20;
# max_correlation = 0.80; max_iterations = 100

#' @noRd
# Errors ----
# Updated 10.12.2026
simulate_sbm_errors <- function(
    nodes, blocks, density_matrix,
    snr, negative_proportion, sample_size, skew, skew_range,
    diffusion, diffusion_range,
    target_condition, max_correlation, max_iterations
)
{

  # Errors for 'blocks'
  typeof_error(blocks, "numeric", "simulate_sbm")
  length_error(blocks, 1, "simulate_sbm")
  range_error(blocks, c(1, Inf), "simulate_sbm")
  whole_number_error(blocks, "simulate_sbm")

  # Errors for 'nodes'
  typeof_error(nodes, "numeric", "simulate_sbm")
  length_error(nodes, c(1, blocks), "simulate_sbm")
  range_error(nodes, c(3, Inf), "simulate_sbm")
  whole_number_error(nodes, "simulate_sbm")

  # Ensure 'nodes' is the length of blocks
  if(length(nodes) != blocks){
    nodes <- rep(nodes, blocks)
  }

  # Warn outside of the range of the empirical networks
  # (not with one block: edge weights do not come from the Weibull model)
  if(blocks > 1 && (sum(nodes) < 8 || sum(nodes) > 54)){
    warning(
      paste0(
        "The total number of nodes (", sum(nodes), ") is outside of the range of the ",
        "empirical networks used to fit the Weibull parameter model (8-54); ",
        "edge weights are extrapolated"
      ), call. = FALSE
    )
  }

  # Object error for 'density_matrix'
  object_error(density_matrix, c("matrix", "data.frame", "tibble"), "simulate_sbm")

  # Check for matrix
  if(get_object_type(density_matrix) != "matrix"){
    density_matrix <- as.matrix(as.data.frame(density_matrix))
  }

  # Errors for 'density_matrix'
  typeof_error(density_matrix, "numeric", "simulate_sbm")
  length_error(density_matrix, blocks * blocks, "simulate_sbm")
  range_error(density_matrix, c(0, 1), "simulate_sbm")

  # Symmetric error for 'density_matrix'
  if(!is_symmetric(density_matrix)){
    stop("`simulate_sbm` can only handle symmetric 'density_matrix' input.", call. = FALSE)
  }

  # Errors for 'diffusion'
  typeof_error(diffusion, "numeric", "simulate_sbm")
  length_error(diffusion, 1, "simulate_sbm")
  range_error(diffusion, c(0, 1), "simulate_sbm")

  # Errors for 'diffusion_range'
  if(!is.null(diffusion_range)){
    typeof_error(diffusion_range, "numeric", "simulate_sbm")
    length_error(diffusion_range, 2, "simulate_sbm")
    range_error(diffusion_range, c(0, 1), "simulate_sbm")
  }

  # Shared errors
  check_simulation_inputs(
    sum(nodes), snr, negative_proportion, 1, sample_size,
    skew, skew_range, target_condition, max_correlation, max_iterations,
    "simulate_sbm", weibull = blocks > 1
  )

  # Return updated nodes
  return(nodes)

}

#' @noRd
# Generate SBM ----
# Updated 10.12.2026
generate_sbm <- function(
    block_matrix, blocks, membership, density_matrix, lower_triangle
)
{

  # Set upper triangles to FALSE
  block_matrix[!lower_triangle] <- FALSE

  # Set up lower block matrix
  for(i in seq_len(blocks)){

    # Get community index
    community_index <- membership == i

    # Get block edges (possible edges)
    possible_block <- community_block <- block_matrix[community_index, community_index]

    # Compute probabilities
    community_block[possible_block] <- runif_xoshiro(sum(possible_block)) < density_matrix[i,i]

    # Enforce floor on the number of within-block edges
    # (at least the number needed to connect the block: nodes - 1)
    edge_floor <- min(sum(community_index) - 1, sum(possible_block))
    edge_deficit <- edge_floor - sum(community_block)

    # Check for deficit
    if(edge_deficit > 0){

      # Randomly add edges from the absent edges
      absent_edges <- which(possible_block & !community_block)
      community_block[shuffle(absent_edges, size = edge_deficit)] <- TRUE

    }

    # Insert block back into block matrix
    block_matrix[community_index, community_index] <- community_block

    # Check for off-blocks
    if(i != blocks){

      # Set off-block
      for(j in (i + 1):blocks){

        # Get off-block index
        off_index <- membership == j

        # Get block edges
        off_block <- block_matrix[off_index, community_index]

        # Set index
        not_index <- !off_block

        # Compute probabilities
        off_block[not_index] <- runif_xoshiro(sum(not_index)) < density_matrix[i,j]

        # Insert block back into block matrix
        block_matrix[off_index, community_index] <- off_block

      }

    }

  }

  # Return block matrix
  return(block_matrix + t(block_matrix))

}

#' @noRd
# SBM weight generation ----
# Updated 06.12.2026
sbm_weights <- function(
    blocks, block_matrix, membership, membership_matrix,
    snr, total_nodes, negative_proportion,
    diffusion, diffusion_range, target_condition,
    max_correlation, lower_triangle
)
{

  # Check for diffusion range (validated in `simulate_sbm_errors`)
  if(!is.null(diffusion_range)){
    diffusion <- diffusion_range
  }else{
    diffusion <- c(diffusion, diffusion)
  }

  # Reverse diffusion
  diffusion <- range(1 - diffusion)

  # Set lower triangles
  block_lower <- block_matrix[lower_triangle]
  membership_lower <- membership_matrix[lower_triangle]

  # Generate edges (returned edges are sorted)
  total_edges <- sum(block_lower)
  edges <- generate_edges(nonzero = total_edges, p = total_nodes, blocks = blocks, snr = snr)

  # Obtain edges
  within_index <- membership_lower & block_lower
  total_within <- sum(within_index)

  # Set diffusion parameter
  within_reserved <- round(total_within * runif_xoshiro(1, min = diffusion[1], max = diffusion[2]))
  within_random <- total_within - within_reserved
  random_sequence <- seq_len(within_random)

  # Top edges guaranteed to go into communities
  reserved_index <- seq_len(within_reserved)

  # Identify between-community edges
  between_sequence <- total_edges - within_reserved
  between_index <- swiftelse(
    within_random > 0,
    seq_len(between_sequence)[-random_sequence],
    seq_len(between_sequence)
  )
  n_between <- length(between_index)

  # Remaining edge weights
  ## (avoid negative indexing; -integer(0) would drop every edge when none are reserved)
  remaining_weights <- shuffle(edges[seq_along(edges) > within_reserved])

  # Proportion of edges that can be negative (only between-community edges
  # are negative, so at most `n_between / total_edges` of all edges)
  negative_available <- n_between / total_edges

  # Check that there is between weights to assign
  if(n_between > 0){

    # Probability that a between-community edge is negative such that
    # `negative_proportion` of ALL edges is negative (capped at one)
    between_negative <- min(1, negative_proportion / negative_available)

    # Get signs
    signs <- swiftelse(runif_xoshiro(n_between) < between_negative, -1, 1)

    # Set between-community edges
    block_matrix[lower_triangle][!membership_lower & block_lower] <-
    shuffle(remaining_weights[between_index]) * signs

  }

  # Obtain community membership of each within-community edge
  within_block <- membership[col(membership_matrix)[lower_triangle][within_index]]

  # Initialize within-community weights
  within_weights <- numeric(total_within)
  filled <- logical(total_within)

  # Balance reserved (top) edges across communities
  if(within_reserved > 0){

    # Apportion reserved edges to communities in proportion to their
    # number of within-community edges (largest remainder method)
    block_total <- tabulate(within_block, nbins = max(membership))
    expected <- within_reserved * block_total / total_within
    quota <- floor(expected)
    remainder <- within_reserved - sum(quota)
    if(remainder > 0){
      fraction <- expected - quota
      add_index <- order(-fraction, runif_xoshiro(length(quota)))[seq_len(remainder)]
      quota[add_index] <- quota[add_index] + 1
    }

    # Interleave communities across the ranked reserved weights using
    # evenly spaced, randomly offset ranks (stratified round-robin) so
    # each community receives a similar share of strong weights
    slot_block <- rep(seq_along(quota), quota)
    slot_rank <- (sequence(quota) - runif_xoshiro(length(quota))[slot_block]) / quota[slot_block]
    slot_block <- slot_block[order(slot_rank)]

    # Assign reserved weights to randomly selected edges within each community
    reserved_weights <- edges[reserved_index]
    block_edges <- split(seq_len(total_within), factor(within_block, levels = seq_along(quota)))
    for(i in which(quota > 0)){
      selected <- shuffle(block_edges[[i]], size = quota[i])
      within_weights[selected] <- reserved_weights[slot_block == i]
      filled[selected] <- TRUE
    }

  }

  # Fill remaining within-community edges with randomly selected weights
  within_weights[!filled] <- shuffle(remaining_weights[random_sequence])

  # Set within-community edges
  block_matrix[lower_triangle][within_index] <- within_weights

  # Set upper triangle to zero
  block_matrix[!lower_triangle] <- 0

  # Make symmetric
  network <- block_matrix + t(block_matrix)

  # Add names to network
  names(membership) <- row.names(network) <- colnames(network) <- node_names(total_nodes)

  # Population correlations, conditioning, and validity checks
  output <- condition_and_validate(
    network, attr(edges, "params"), target_condition, max_correlation, lower_triangle
  )

  # Return results
  return(
    c(
      output,
      list(
        membership = membership, diffusion = diffusion,
        negative_available = negative_available
      )
    )
  )

}

