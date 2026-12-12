#' @title psychNetwoRk-package
#'
#' @description Simulates multivariate normal data from Gaussian graphical
#' models (GGMs) with realistic psychometric network structure, and provides
#' tools to analyze them.
#'
#' \strong{Simulation}
#'
#' \itemize{
#'
#' \item \code{\link{simulate_sbm}} --- Stochastic block model networks
#'
#' \item \code{\link{simulate_smallworld}} --- Small-world networks
#'
#' \item \code{\link{add_population_error}} --- Adds population (model) error
#' so that the true network fits at a target value of a fit index
#'
#' \item \code{\link{categorize}} --- Categorizes continuous data with skew
#'
#' \item \code{\link{weibull_parameters}} --- Weibull parameters of edge weight
#' distributions calibrated to empirical psychometric networks
#'
#' }
#'
#' \strong{Analysis}
#'
#' \itemize{
#'
#' \item \code{\link{estimate_sbm}} --- Estimates the block membership of a
#' weighted network
#'
#' \item \code{\link{network_fit}} --- Traditional fit indices of a network
#'
#' \item \code{\link{smallworldness}} --- Small-worldness metrics
#'
#' \item \code{\link{proxswap_lattice}} --- Degree-preserving ring lattice
#'
#' }
#'
#' @author Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @useDynLib psychNetwoRk, .registration = TRUE
#'
#' @importFrom methods is
#' @importFrom stats approx cov2cor optim optimize pchisq ppoints qchisq qnorm setNames uniroot
#' @importFrom utils capture.output data
#'
"_PACKAGE"
#psychNetwoRk----
