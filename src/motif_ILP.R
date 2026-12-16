library(dplyr)

# setup parameters
base_motif <- list(c("A", "T", "T", "A", "C", "G", "A", "G", "G", "G"))
motif_len <- length(base_motif[[1]])
num_seqs <- 6
seq_len <- 40
substitution_rate <- list(c(0, 0.2), c(1, 0.5), c(2, 0.3))

# generate sequences and solve
seqs <- generate_random_sequences(num_seqs, seq_len)
motifs <- generate_random_motifs(base_motif, num_seqs, substitution_rate)
seqs_pos_list <- insert_motifs_in_seqs(seqs, motifs)
W <- generate_all_sites(seqs_pos_list$seqs, motif_len)
soln <- ILP(W, motif_len)

# print the solution
print("Objective value:")
print(soln$result$objective_value)
cat("\n")

print("Planted positions:")
print(seqs_pos_list$positions)
cat("\n")

print("ILP soloution:")
soln$solution |>
  filter(value > 0) |>
  arrange(i) |>
  print()
