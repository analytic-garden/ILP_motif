#' Make a collection of all possible site positions for later 
#' Hamming distance calculations.
#'
#' @param seqs - a list of sequences returned by insert_motifs_in_seqs
#' @param motif_len - an integer, the length of each motif substring.
#'
#' @returns a list of subsequences each of length motif_len.
#' 
generate_all_sites <- function(seqs, motif_len) {
  W <- vector("list", length = length(seqs))
  
  for(i in 1:length(seqs)) {
    L <- length(seqs[[i]]) - motif_len + 1 # possible motif positions

    W[[i]] <- vector("list", length = L)
    for(j in 1:L) {
      W[[i]][[j]] <- seqs[[i]][j:(j + motif_len - 1)]
    }
  }

  return(W)
}