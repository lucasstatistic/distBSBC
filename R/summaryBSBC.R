#' Summary Method for BSBC Model Fits
#'
#' Provides a summary of a single fitted BSBC model or a comparison table for
#' multiple fitted BSBC models.
#'
#' @param fit_list A single object returned by \code{estimBSB} (class \code{"BSBC"})
#'   or a list of model fits (class \code{"BSBC_list"} when \code{copula="all"} was used).
#' @param digits An integer specifying the number of decimal places for rounding.
#' @return Prints the summary/comparison table to the console (invisibly returns the comparison data frame if a list is provided).
#' @export
summaryBSBC <- function(fit_list, digits = 4) {
  
  if (inherits(fit_list, "BSBC")) {
    fit <- fit_list
    cat("=== BIVARIATE MODEL SUMMARY ===\n")
    cat("Marginal Distribution:", fit$dist, "\n")
    cat("Copula:", fit$copula, "\n")
    cat("Convergence:", ifelse(fit$fit$convergence==0,"Successful","Issues (Check Message)"), "\n")
    if(fit$fit$convergence!=0) cat("Message:", fit$fit$message,"\n")
    cat("Log-Likelihood:", round(-fit$fit$objective,digits), "\n")
    cat("AIC:", round(fit$AIC,digits), "\n")
    cat("BIC:", round(fit$BIC,digits), "\n\n")
    cat("PARAMETER ESTIMATES:\n")
    print(fit$table)
    
    # Note: Requires 'y' data to be available in the environment for correlation calculation
    # Since 'y' is not passed into the summary function, we cannot accurately calculate
    # the sample correlations here. It is better to rely on the correlations printed
    # in the estimBSB function or require 'y' as an argument.
    # For now, we will assume the data 'y' is available in the global environment
    # or rely on the user to check the output of estimBSB.
    # cat("\nSample Kendall's tau:", round(cor(y[,1], y[,2], method="kendall"), 3), "\n")
    # cat("Sample Pearson's rho:", round(cor(y[,1], y[,2], method="pearson"), 3), "\n")
    
  } else if (inherits(fit_list, "BSBC_list")) {
    cat("=== MODEL COMPARISON ===\n")
    comp_df <- do.call(rbind, lapply(fit_list, function(x) {
      data.frame(Copula     = x$copula,
                 Dist       = x$dist,
                 Converged  = (x$fit$convergence==0),
                 LogLik     = round(-x$fit$objective,digits),
                 AIC        = round(x$AIC,digits),
                 BIC        = round(x$BIC,digits),
                 stringsAsFactors = FALSE)
    }))
    print(comp_df[order(comp_df$AIC),]) # Print sorted by AIC
    invisible(comp_df) # Invisibly return the comparison data frame
  } else {
    stop("Invalid input format for summary.BSBC. Must be a single BSBC fit object or a list of BSBC fits.")
  }
}
