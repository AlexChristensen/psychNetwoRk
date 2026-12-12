#' Skew Tables
#'
#' Tables for skew based on the number of categories (2, 3, 4, 5, or 6) in the data
#'
#' @name skew_tables
#'
#' @docType data
#'
#' @usage data(skew_tables)
#'
#' @format A list (length = 5) with elements \code{two}, \code{three},
#' \code{four}, \code{five}, and \code{six}. Each element is a numeric matrix
#' of thresholds on the standard normal scale with one row per threshold
#' (\code{categories - 1} rows) and one column per skew value from -2 to 2 in
#' increments of 0.05 (81 columns named \code{"-2.00"} to \code{"2.00"}).
#' Used internally by \code{\link{categorize}}
#'
#' @keywords datasets
#'
#' @examples
#' data("skew_tables")
#'
NULL
