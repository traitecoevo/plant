##' @title Create a TF24f Plant or Node
##' @param s A \code{\link{TF24f_Model}} object
##' @keywords internal
##' @rdname TF24f_Individual
TF24f_Individual <- function(s=TF24f_Model()) {
  Individual("TF24f", "TF24_Env")(s)
}

##' @title Set up a TF24f system with default or specified parameters
##' @description Set up a model system with default or specified parameters.
##' @inheritParams FF16_Parameters
##' @keywords internal
##' @rdname TF24f_Parameters
TF24f_Parameters <- function(...) {
  Parameters("TF24f","TF24_Env")(...)
}

#' @importFrom rlang .data
#' @rdname expand_state
TF24f_expand_state <- function(results) {
  expand_state_by_allometry(results, TF24f_strategy_expand_allometry)
}
