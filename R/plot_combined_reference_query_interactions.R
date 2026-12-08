#' function: plot_combined_reference_query_interactions
#' @details plotting function for the combined permutation results
#' @param multiscale_results combined results from two reference types
#' @param sce_obj SpatialExperiment or SingleCellExperiment object
#' @param type_column cell type column
#' @param image image name, input as character string
#' @param significance_threshold default 0.05. in the function, the threshold is corrected for multiple testing
#' @param title plot title
#' @param show_error show standard error bar
#' @param custom_colors optional, input a custom color panel
#' @returns trendline plot for combined simulation results
#' @import ggplot2
#' @importFrom dplyr %>% group_by summarise mutate n
#' @importFrom stats sd qnorm
#' @export

plot_combined_reference_query_interactions <- function(multiscale_results, 
                                                       sce_obj = NULL, 
                                                       type_column = NULL,
                                                       image = "image_1",
                                                       significance_threshold = 0.05,
                                                       title = "Multi-scale Multi Cell Types Analysis",
                                                       show_error = TRUE,
                                                       custom_colors = NULL) {
  
  scales <- multiscale_results[["results_by_image"]][[image]][["scales"]]

  # Prepare data frame for plotting
  plot_data <- data.frame()
  
  # Process each scale
  for (i in seq_along(scales)) {
    scale <- scales[i]
    scale_result <- multiscale_results[["results_by_image"]][[image]][["results_by_scale"]][[i]]  # use index instead of name
    
    # Process each interaction type
    for (interaction_name in multiscale_results[["results_by_image"]][[image]][["interaction_names"]]) {

      # get ses-scores for this interaction at this scale
      ses_scores <- scale_result$interactions[[interaction_name]]$ses_scores
      obs_df <- data.frame(scale = scale, SES = ses_scores, interaction = interaction_name, stringsAsFactors = FALSE)
      
      obs_df <- obs_df[is.finite(obs_df$SES), ]
      
      plot_data <- rbind(plot_data, obs_df)
    }
  }
  
  if (nrow(plot_data) == 0) {stop("no data remaining after subsetting. Check your cell_subset parameter.") }
  
  # Set color grouping - ALWAYS use interaction for coloring to distinguish lines
  plot_data$color_group <- plot_data$interaction
  
  # Calculate summary statistics (median and 1.5*IQR) for each scale and interaction
  summary_data <- plot_data %>%
    group_by(scale, interaction) %>%
    summarise(
      mean_SES = mean(SES, na.rm = TRUE),
      std_SES = sd(SES, na.rm = TRUE),
      se_SES = std_SES / sqrt(length(SES)),
      #color_group = interaction,
      n_points = n(),
      .groups = 'drop'
    ) %>%
    mutate(color_group = interaction)
  

  p <- ggplot()
  
  # Add error bars if requested
  if (show_error && nrow(summary_data) > 0) {
    summary_data_clean <- summary_data[is.finite(summary_data$mean_SES) & 
                                         is.finite(summary_data$std_SES) & 
                                         is.finite(summary_data$se_SES) &
                                         summary_data$std_SES >= 0, ]
    
    cat("Clean summary data rows:", nrow(summary_data_clean), "\n")
    
    p <- p + 
      geom_errorbar(
        data = summary_data_clean,
        aes(x = scale,
            ymin = mean_SES - se_SES,
            ymax = mean_SES + se_SES,
            color = color_group),
        position = position_dodge(width = 50), 
        width = (max(scales) - min(scales)) * 0.02,
        linewidth = 0.5,
        alpha = 0.7
      )
  }
  
  # Add trend lines
  summary_data_clean <- summary_data[is.finite(summary_data$mean_SES), ]
  
  if (nrow(summary_data_clean) > 0) {
    p <- p + 
      geom_line(
        data = summary_data_clean,
        aes(x = scale, y = mean_SES, color = color_group, group = interaction),
        linetype = "solid",
        linewidth = 1
      ) +
      geom_point(
        data = summary_data_clean,
        aes(x = scale, y = mean_SES, color = color_group),
        size = 2
      )
  }

  # Create significance thresholds
  n_tests <- length(multiscale_results[["results_by_image"]][[image]][["interaction_names"]])
  significance_threshold <- significance_threshold / n_tests
  sig_threshold_ses <- qnorm(1 - significance_threshold/2)

  # Add horizontal lines for significance
  p <- p + 
    geom_hline(yintercept = 0, color = "black", linewidth = 0.6) +
    geom_hline(yintercept = sig_threshold_ses, color = "red", 
               linewidth = 0.6, linetype = "dotted") +
    geom_hline(yintercept = -sig_threshold_ses, color = "red", 
               linewidth = 0.6, linetype = "dotted")
  
  # Add custom colors if specified
  if (!is.null(custom_colors)) {
    p <- p + scale_color_manual(values = custom_colors)
  } else {
    # Use default ggplot colors or specify 
    n_interactions <- length(unique(plot_data$interaction))
    if (n_interactions <= 4) {
      # Use some nice default colors for up to 4 interactions
      default_colors <- c("#F9C74F", "#67a8cd", "#ff9d9f", "#cdb6da", "#a2d2e7", "#cf9f88",
                          "#6fb3a8", "#b3e19b", "#EBD7A5", "#f36569", "#ff8831", "#ffec99",
                          "#A6CA83", "#9e83f8", "#ffc17f", "#466399", "#ED729B", "#C09D9B",
                          "#fbabff", "#aa6dea", "#b0a079", "#92f1e8", "#dff7a5", "#b7cbb5",
                          "#e07a5f", "#BD9E39", "#006073", "#099396", "#33A02C", "#d28f38")
      p <- p + scale_color_manual(values = default_colors[1:n_interactions])
    }
  }
  
  # Add labels and theme
  p <- p + 
    labs(
      title = title,
      x = "Scale",
      y = "SES-score",
      color = "Interaction"  # always label as "Interaction" since that's what we're coloring by
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(size = 18, color = "black", 
                                 angle = 45, vjust = 1, hjust = 1),
      axis.text.y = element_text(size = 18, color = "black"),
      axis.title.y = element_text(size = 22),
      axis.title.x = element_text(size = 20),
      plot.title = element_text(size = 20),
      panel.grid.major = element_line(linewidth = 0.1, colour = "gray90"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      legend.position = "bottom",
      legend.title = element_text(size = 18),
      legend.text = element_text(size = 16)) +
    guides(color = guide_legend(nrow = 2, byrow = TRUE))
  
  # Set appropriate scale for x-axis
  p <- p + scale_x_continuous(breaks = scales)
  
  return(p)
}