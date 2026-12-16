#' Solve the ILP
#'
#' @param W - list of vectors of characters produced by generate_all_sites
#' @param motif_len - an integer, the length of each substring
#'
#' @returns a two element list
#'          result - an ompr object containing results of solve_model
#'          solution - an ompr object containing the final results for each
#'                    variable.
#'                    
ILP <- function(W, motif_len = 10) {
  library(ROI.plugin.glpk)
  library(ompr)
  library(ompr.roi)
  
  N <- length(W)      # number of sequences
  L <- length(W[[1]])   # assumes all sequences are the same length
  
  i_index <- seq(1, N-1)
  k_index <- seq(2, N)

  model <- MILPModel() |>
    # setup variables
    add_variable(x[i,j],
                 i = 1:N, j=1:L,
                 type = "binary") |>
    add_variable(y[i,j,k,l],
                 i = i_index, j = 1:L, k = k_index, l = 1:L,
                 type = "binary") |>
    # the objective function - minimize Hamming distance
    set_objective(sum_over(hamming_dist(W[[i]][[j]], W[[k]][[l]]) *  y[i,j,k,l], 
                           i=i_index, j=1:L, k=k_index, l=1:L),
                  sense = "min") |>
    # constraints
    # one and only one non-zero x for each sequence
    add_constraint(sum_over(x[i,j], j = 1:L) == 1, i = 1:N) |>
    # compare positions in different sequences
    add_constraint(sum_over(y[i,j,k,l], l=1:L) == x[i,j], 
                   j=1:L, i = i_index, k=k_index) |>
    add_constraint(sum_over(y[i,j,k,l], j=1:L) == x[k,l], 
                   l = 1:L, i=i_index, k=k_index)
  
  # solve it
  result <- solve_model(model, 
                        with_ROI(solver = "glpk", verbose = FALSE))
  soln <- get_solution(result, x[i,j])
    
  return(list(result = result, solution = soln))
}