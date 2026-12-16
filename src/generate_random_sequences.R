#' Generate random sequences from an alphabet.
#'
#' @param num_seqs - an integer, the number of sequences to generate
#' @param seq_len - an integer, the length of each sequence
#' @param alphabet - a vector of possible choices for sequence letters
#'
#' @returns a list of sequences. Each element of the list is a vector length
#'          of seq_len of characters drawn uniformly from alphabet.
#'          
generate_random_sequences <- function(num_seqs = 6, seq_len = 50,
                                      alphabet = c("A", "C", "G", "T")) {
  seqs <- replicate(num_seqs,
              sample(alphabet, size = seq_len, replace = TRUE),
              simplify = FALSE)
  
  return(seqs)
}