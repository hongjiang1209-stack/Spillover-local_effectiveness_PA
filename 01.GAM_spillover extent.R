#### Script run on the University of York HPC, Viking2.
#### Purpose: estimate regional protected area spillover extent using a GAM.
#### The manuscript results use the default basis dimension in s(distance).

# Configuration -----------------------------------------------------------

directory <- "."

message("Loading libraries")
library(ggplot2)
library(mgcv)
message("Libraries loaded")

Countries <- c("US", "AF", "AU", "EU", "SA", "TH")
Countries_print <- c(
  "Contiguous United States",
  "Ethiopia",
  "Australia",
  "France",
  "Argentina",
  "Thailand"
)

# Read the array index from a command line argument. If no argument is
# supplied, use the SLURM array environment variable.
get_array_index <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) >= 1L) {
    index <- suppressWarnings(as.integer(args[1L]))
    if (!is.na(index)) {
      return(index)
    }
  }
  
  slurm_index <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
  if (nzchar(slurm_index)) {
    index <- suppressWarnings(as.integer(slurm_index))
    if (!is.na(index)) {
      return(index)
    }
  }
  
  stop(
    "A valid array index is required. Supply an integer from 1 to ",
    length(Countries),
    " as a command line argument or through SLURM_ARRAY_TASK_ID."
  )
}

array_index <- get_array_index()

if (!array_index %in% seq_along(Countries)) {
  stop(
    "Array index must be between 1 and ",
    length(Countries),
    ". Received: ",
    array_index
  )
}

Country_name <- Countries[array_index]
Country_print <- Countries_print[array_index]

folder_save <- file.path(directory, "result_nobox")
dir.create(folder_save, recursive = TRUE, showWarnings = FALSE)

# Helper functions --------------------------------------------------------

get_smooth_statistics <- function(mod_gam) {
  smooth_table <- summary(mod_gam$gam)$s.table
  
  if (is.null(smooth_table) || nrow(smooth_table) == 0L) {
    return(list(edf = NA_real_, p_value = NA_real_))
  }
  
  p_column <- if ("p-value" %in% colnames(smooth_table)) {
    "p-value"
  } else {
    colnames(smooth_table)[ncol(smooth_table)]
  }
  
  list(
    edf = as.numeric(smooth_table[1L, "edf"]),
    p_value = as.numeric(smooth_table[1L, p_column])
  )
}

get_significance_label <- function(p_value) {
  if (is.na(p_value)) {
    return("")
  }
  if (p_value <= 0.001) {
    return("***")
  }
  if (p_value <= 0.01) {
    return("**")
  }
  if (p_value <= 0.05) {
    return("*")
  }
  " Not significant"
}

calculate_first_derivative <- function(mod_gam, distance, epsilon = 1e-5) {
  newdata_minus <- data.frame(distance = distance - epsilon)
  newdata_plus <- data.frame(distance = distance + epsilon)
  
  lp_minus <- predict(
    mod_gam$gam,
    newdata = newdata_minus,
    type = "lpmatrix"
  )
  lp_plus <- predict(
    mod_gam$gam,
    newdata = newdata_plus,
    type = "lpmatrix"
  )
  
  derivative <- ((lp_plus - lp_minus) / (2 * epsilon)) %*%
    coef(mod_gam$gam)
  
  as.numeric(derivative)
}

identify_first_turning_point <- function(
    distance,
    derivative,
    tolerance = 1e-8
) {
  if (length(distance) != length(derivative)) {
    stop("distance and derivative must have the same length.")
  }
  
  derivative_clean <- derivative
  derivative_clean[abs(derivative_clean) < tolerance] <- 0
  
  # Ignore exact zeros when comparing signs. This prevents a short numerical
  # plateau from being counted as two separate turning points.
  nonzero_index <- which(is.finite(derivative_clean) & derivative_clean != 0)
  
  if (length(nonzero_index) < 2L) {
    return(NA_real_)
  }
  
  nonzero_sign <- sign(derivative_clean[nonzero_index])
  sign_change <- which(diff(nonzero_sign) != 0)
  
  if (length(sign_change) == 0L) {
    return(NA_real_)
  }
  
  # The threshold is the first grid distance after the derivative changes sign.
  threshold_index <- nonzero_index[sign_change[1L] + 1L]
  as.numeric(distance[threshold_index])
}

plot_gam_result <- function(
    mod_gam,
    distance_grid,
    country_code,
    country_label,
    output_path,
    file_name
) {
  prediction_data <- data.frame(distance = distance_grid)
  
  prediction <- predict(
    mod_gam$gam,
    newdata = prediction_data,
    type = "response",
    se.fit = TRUE
  )
  
  prediction_data$fit <- as.numeric(prediction$fit)
  prediction_data$se <- as.numeric(prediction$se.fit)
  prediction_data$lower <- prediction_data$fit - 1.96 * prediction_data$se
  prediction_data$upper <- prediction_data$fit + 1.96 * prediction_data$se
  
  prediction_data$derivative <- calculate_first_derivative(
    mod_gam = mod_gam,
    distance = distance_grid
  )
  
  threshold <- identify_first_turning_point(
    distance = prediction_data$distance,
    derivative = prediction_data$derivative
  )
  
  smooth_statistics <- get_smooth_statistics(mod_gam)
  significance_label <- get_significance_label(smooth_statistics$p_value)
  
  threshold_text <- if (is.na(threshold)) {
    "No turning point identified"
  } else {
    paste0("Threshold = ", formatC(threshold, format = "f", digits = 1), " km")
  }
  
  plot_subtitle <- paste0(
    country_label,
    "  ",
    threshold_text,
    significance_label
  )
  
  base_plot <- ggplot(
    prediction_data,
    aes(x = distance, y = fit)
  ) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      fill = "#e4945d",
      colour = NA,
      alpha = 0.2
    ) +
    geom_line(
      colour = "#C55A11",
      linewidth = 1
    ) +
    scale_y_continuous(
      name = "Change in natural and semi-natural land cover proportion (%)"
    ) +
    labs(
      x = "Distance from PA boundary (km)",
      subtitle = plot_subtitle
    ) +
    theme(
      legend.position = "none",
      text = element_text(family = "Arial", colour = "black", size = 14),
      axis.text = element_text(family = "Arial", colour = "black", size = 14),
      axis.title = element_text(family = "Arial", colour = "black", size = 14),
      plot.subtitle = element_text(
        family = "Arial",
        colour = "black",
        size = 12
      )
    )
  
  plot_with_threshold <- base_plot
  if (!is.na(threshold)) {
    plot_with_threshold <- plot_with_threshold +
      geom_vline(
        xintercept = threshold,
        linetype = "longdash",
        colour = "black",
        linewidth = 0.5
      )
  } else {
    warning("No turning point was identified for ", country_label, ".")
  }
  
  ggsave(
    filename = file.path(output_path, file_name),
    plot = plot_with_threshold,
    width = 4,
    height = 4,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(output_path, paste0("NoV_", file_name)),
    plot = base_plot,
    width = 4,
    height = 4,
    dpi = 300
  )
  
  prediction_file <- file.path(
    output_path,
    paste0("GAM_predictions_auto_k_", country_code, ".csv")
  )
  write.csv(prediction_data, prediction_file, row.names = FALSE)
  
  threshold_summary <- data.frame(
    country_code = country_code,
    country = country_label,
    threshold_km = threshold,
    threshold_km_reported = if (is.na(threshold)) NA_real_ else round(threshold, 1),
    smooth_edf = smooth_statistics$edf,
    smooth_p_value = smooth_statistics$p_value,
    stringsAsFactors = FALSE
  )
  
  threshold_file <- file.path(
    output_path,
    paste0("GAM_threshold_auto_k_", country_code, ".csv")
  )
  write.csv(threshold_summary, threshold_file, row.names = FALSE)
  
  invisible(
    list(
      prediction_data = prediction_data,
      threshold = threshold,
      smooth_edf = smooth_statistics$edf,
      smooth_p_value = smooth_statistics$p_value,
      plot_with_threshold = plot_with_threshold,
      plot_without_threshold = base_plot
    )
  )
}

# Main analysis -----------------------------------------------------------

message(Country_print, " started")

input_file <- file.path(
  directory,
  paste0("Zonal_individual_", Country_name, "_inline.rds")
)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

message("Reading ", input_file)
data <- readRDS(input_file)

required_columns <- c("variation", "distance", "Group_ID")
missing_columns <- setdiff(required_columns, colnames(data))

if (length(missing_columns) > 0L) {
  stop(
    "The input data are missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

data <- data[
  is.finite(data$distance) &
    data$distance > 0 &
    is.finite(data$variation) &
    !is.na(data$Group_ID),
  ,
  drop = FALSE
]

if (nrow(data) == 0L) {
  stop("No valid observations remain after filtering.")
}

data$Group_ID <- factor(data$Group_ID)

message(
  "Fitting the default k GAM to ",
  format(nrow(data), big.mark = ","),
  " observations from ",
  length(unique(data$Group_ID)),
  " PA groups."
)

# Main model used in the manuscript. Leaving k unspecified applies the
# mgcv default basis dimension for s(distance).
mod_gam <- gamm(
  variation ~ s(distance),
  random = list(Group_ID = ~1),
  data = data,
  method = "REML"
)

print(summary(mod_gam$gam))
gam.check(mod_gam$gam)

output_path <- file.path(folder_save, Country_name)
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  mod_gam,
  file = file.path(output_path, paste0("GAM_auto_k_", Country_name, ".rds"))
)

distance_grid <- seq(0.5, 20, by = 0.01)

result <- plot_gam_result(
  mod_gam = mod_gam,
  distance_grid = distance_grid,
  country_code = Country_name,
  country_label = Country_print,
  output_path = output_path,
  file_name = paste0("PA_all_randomID_auto_k_", Country_name, ".jpg")
)

message(
  Country_print,
  " finished. Estimated threshold: ",
  if (is.na(result$threshold)) {
    "not identified"
  } else {
    paste0(formatC(result$threshold, format = "f", digits = 2), " km")
  }
)