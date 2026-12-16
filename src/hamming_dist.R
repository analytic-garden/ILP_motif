#' Compute the Hamming distance between two vectors.
#'
#' @param v1 - a vector
#' @param v2 - a vector
#'
#' @returns the cound of mismatches between the vectors
#' 
hamming_dist <- function(v1, v2) {
  if(length(v1) != length(v2)) {
    stop("Vectors must be the same length")
  }
  
  return(sum(v1 != v2))
}