#' Categorize Continuous Data
#'
#' Categorizes continuous data based on Garrido, Abad and Ponsoda (2011; see references).
#' Categorical data with 2 to 6 categories can include skew between -2 to 2 in
#' increments of 0.05
#'
#' @param data Numeric (length = n).
#' A vector of continuous data with \emph{n} values.
#' With 2 to 6 categories, the thresholds are on the standard normal scale, so
#' \code{data} should be standardized (mean of 0 and standard deviation of 1),
#' such as the columns of \code{data} from \code{\link{simulate_sbm}} or
#' \code{\link{simulate_smallworld}} without skew.
#' For matrices, use \code{apply}
#'
#' @param categories Numeric (length = 1).
#' Number of categories to create (a whole number of at least 2).
#' Between 2 and 6 categories can be used with skew. With more than 6
#' categories, the data are cut into equal-width intervals with
#' \code{\link[base]{cut}} and \code{skew_value} is not applied
#'
#' @param skew_value Numeric (length = 1).
#' Value of skew.
#' Ranges between -2 to 2 in increments of 0.05 (values outside of this range
#' give an error).
#' Skews not in this sequence will be converted to
#' the nearest value in this sequence.
#' Defaults to \code{0} or no skew
#'
#' @return An integer vector of length \code{n} with values from \code{1} to
#' \code{categories}, giving the category assignment for each observation.
#' Category \code{1} corresponds to the lowest values of \code{data} and
#' category \code{categories} to the highest. When \code{categories > 6},
#' \code{\link[base]{cut}} is used and skew is not applied.
#'
#' @examples
#' # Dichotomous data (no skew)
#' dichotomous <- categorize(
#'   data = rnorm(1000),
#'   categories = 2
#' )
#'
#' # Dichotomous data (with positive skew)
#' dichotomous_skew <- categorize(
#'   data = rnorm(1000),
#'   categories = 2,
#'   skew_value = 1.25
#' )
#'
#' # 5-point Likert scale (no skew)
#' five_likert <- categorize(
#'   data = rnorm(1000),
#'   categories = 5
#' )
#'
#' # 5-point Likert scale (negative skew)
#' five_likert <- categorize(
#'   data = rnorm(1000),
#'   categories = 5,
#'   skew_value = -0.45
#' )
#'
#' @author
#' Maria Dolores Nieto Canaveras <mnietoca@nebrija.es>,
#' Luis Eduardo Garrido <luisgarrido@pucmm.edu>,
#' Hudson Golino <hfg9s@virginia.edu>,
#' Alexander P. Christensen <alexpaulchristensen@gmail.com>
#'
#' @references
#' Garrido, L. E., Abad, F. J., & Ponsoda, V. (2011). \cr
#' Performance of Velicer’s minimum average partial factor retention method with categorical variables. \cr
#' \emph{Educational and Psychological Measurement}, \emph{71}(3), 551-570.
#'
#' Golino, H., Shi, D., Christensen, A. P., Garrido, L. E., Nieto, M. D., Sadana, R., ... & Martinez-Molina, A. (2020).
#' Investigating the performance of exploratory graph analysis and traditional techniques to identify the number of latent factors: A simulation and tutorial.
#' \emph{Psychological Methods}, \emph{25}(3), 292-320.
#'
#' @export
#'
# Categorization function
# Updated 23.03.2023
categorize <- function(data, categories, skew_value = 0)
{

  # Check inputs
  typeof_error(data, "numeric", "categorize")
  typeof_error(categories, "numeric", "categorize")
  length_error(categories, 1, "categorize")
  range_error(categories, c(2, Inf), "categorize")
  whole_number_error(categories, "categorize")
  typeof_error(skew_value, "numeric", "categorize")
  length_error(skew_value, 1, "categorize")
  range_error(skew_value, c(-2, 2), "categorize")

  # Possible skew values
  possible_skews <- seq(-2, 2, 0.05)

  # Check if skew is in possible values
  if(!skew_value %in% possible_skews){

    # Round to hundredths digit
    skew <- round(skew_value, 2)

    # Get differences
    skew_difference <- abs(skew - possible_skews)

    # Get skew
    skew_value <- possible_skews[which.min(skew_difference)]

  }

  # Load skew tables
  skew_tables <- get(data(
    "skew_tables",
    package = "psychNetwoRk",
    envir = environment()
  ))

  # Check for categories greater than 6
  if(categories > 6){

    # Make categorical using `cut` (skew will be zero)
    skewed_data <- as.integer(cut(data, breaks = categories))

  }else{

    # Switch categories to character
    categories <- switch(
      as.character(categories),
      "2" = "two",
      "3" = "three",
      "4" = "four",
      "5" = "five",
      "6" = "six"
    )

    # Obtain skew table
    skew_table <- skew_tables[[categories]]

    # Sometimes R will treat numeric zeros
    # as having negatives (seriously, why?)
    # This fix prevents R from making
    # 0 = "-0.00" and ensures 0 = "0.00"
    if(skew_value == 0){
      skew_value <- abs(skew_value)
    }

    # Obtain skew values
    skew_values <- skew_table[,formatC(
      skew_value, digits = 2,
      format = "f", flag = "0"
    )]

    # Add skew to data (see `utils-latentFactoR` for function)
    skewed_data <- skew_single_variable(
      data = data, skew_values = skew_values
    )


  }

  # Return categorized data (integer categories)
  return(as.integer(skewed_data))

}
