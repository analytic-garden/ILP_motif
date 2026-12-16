#' Create some random motif substrings.
#'
#' @param base_motif - a list. Base_motif[[1]] is a vector of characters  
#' @param num_motifs - an integer, the number of substrings to generate
#' @param substitution_rate - a list of vectors. 
#'                            Each element of the list consists of an integer 
#'                            indicating the number of substitutions and the 
#'                            substitution probability.
#' @param alphabet - a vector of letters to draw substrings from.
#'
#' @returns a list, each list element is a vector of letters from alphabet.
#' 
generate_random_motifs <- function(base_motif, num_motifs, 
                                   substitution_rate,
                                   alphabet = c("A", "C", "G", "T")) {
  motifs <- vector("list", length = num_motifs)
  
  # separate the substitution count from the probabilities.
  subs <- c()
  probs <- c()
  for(i in 1:length(substitution_rate)) {
    subs[i] <- substitution_rate[[i]][1]
    probs[i] <- substitution_rate[[i]][2]
  }
  
  for(i in 1:num_motifs) {
    motif <- base_motif[[1]]
    substitutions <- sample(subs, 1, prob = probs/sum(probs))
    
    for(j in 1:substitutions) {
      pos <- sample(length(base_motif[[1]]), 1)
      r <- sample(alphabet, 1)
      while(r == motif[pos]) {   # make sure we actually substitute a new letter
        r <- sample(alphabet, 1)
      }
      motif[pos] <- r  # substitution
    }
    motifs[[i]] <- motif
  }
  
  return(motifs)
}