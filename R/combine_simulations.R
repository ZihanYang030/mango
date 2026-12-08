#' function: combine_simulations
#' @details helper function, combines two permutation results using two different reference types
#' @param simulation_results_1 result 1, using reference type 1
#' @param simulation_results_2 result 2, using reference type 2
#' @param image_name single image for analysis (for filtering purpose)
#' @param reference_cell_1 first reference cell type
#' @param reference_cell_2 second reference cell type
#' @param query_from_sim2 query type from simulation result 2 to be merged
#' @returns merged simulation results to be input into `plot_combined_reference_query_interactions`
#' @export

combine_simulations <- function(simulation_results_1, 
                                simulation_results_2, 
                                image_name = "Image1", 
                                reference_cell_1 = "A",
                                reference_cell_2 = "B", 
                                query_from_sim2 = "C") {
  
  n <- length(simulation_results_1[["results_by_image"]][[image_name]][["scales"]])
  
  query_cells <- simulation_results_1[["results_by_image"]][[image_name]][["interaction_names"]]
  n_query_cells <- length(simulation_results_1[["results_by_image"]][[image_name]][["interaction_names"]])
  
  interaction_list <- c()
  
  for (i in 1:n) {
    scale <- simulation_results_1[["results_by_image"]][[image_name]][["scales"]][[i]]
    scale <- as.character(scale)
    
    for (j in 1:n_query_cells) {
      current_query <- query_cells[[j]]
      
      # in the separate analysis results, each interaction is named by its query type
      # rename the interactions to reference-query
      if (current_query != "combined") {
        current_inter <- paste(reference_cell_1, current_query, sep = "-")
      } else if (current_query == "combined") {
        current_inter <- paste(c(reference_cell_1, query_cells[1:n_query_cells-1]), collapse = "-")
      }
      
      simulation_results_1[["results_by_image"]][[image_name]][["results_by_scale"]][[scale]][["interactions"]][[current_inter]] <- 
        simulation_results_1[["results_by_image"]][[image_name]][["results_by_scale"]][[scale]][["interactions"]][[current_query]]
      
      simulation_results_1[["results_by_image"]][[image_name]][["results_by_scale"]][[scale]][["interactions"]][[current_query]] <- NULL
      
      interaction_list <- append(interaction_list, current_inter)
    }
    
    current_inter <- paste(reference_cell_2, query_from_sim2, sep = "-")
    
    simulation_results_1[["results_by_image"]][[image_name]][["results_by_scale"]][[scale]][["interactions"]][[current_inter]] <-
      simulation_results_2[["results_by_image"]][[image_name]][["results_by_scale"]][[scale]][["interactions"]][[query_from_sim2]]
    
    interaction_list <- append(interaction_list, current_inter)
    interaction_list <- unique(interaction_list)
    
    simulation_results_1[["results_by_image"]][[image_name]][["interaction_names"]] <- interaction_list
  }
  
  return(simulation_results_1)
}