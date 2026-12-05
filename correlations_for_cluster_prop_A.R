# Libraries ----
library(cowplot)
library(ggplot2)
library(S4Vectors)
library(stringr)
library(dplyr)
library(scales)
library(DescTools)
library(SpatialExperiment)


# Read data and set up ----
setwd("~/R/reproduce_all_code_data")
metric_df_list <- readRDS("SD2_metric_df_list.RDS")
parameters_df <- readRDS("SD2_parameters_df.RDS")


# Functions for plotting-----
# The only change:
# arrangement_shape_fig <- plot_grid(title, arrangement_shape_fig, ncol = 1, rel_heights = c(0.02, 1))  BECOMES
# arrangement_shape_fig <- plot_grid(title, arrangement_shape_fig, ncol = 1, rel_heights = c(0.04, 1))    0.02 --> 0.04 

# Subset metric_df_list and parameters_df
add_pair_to_metric_df <- function(metric_df, metric) {
  
  if (metric %in% c("EBSAC", "EBP_AUC")) {
    # For EBSAC and EBP_AUC, assume pair is the same as cell_types for consistency
    metric_df$pair <- gsub(',', '/', metric_df$cell_types)
  }
  else if (metric %in% c("ANE_AUC")) {
    # For ANE_AUC, assume pair is the same as target_cell_type for consistency (as target is of form A,B already)
    metric_df$pair <- gsub(',', '/', metric_df$target)
  }
  else {
    # Add reference-target column
    metric_df$pair <- paste(metric_df$reference, metric_df$target, sep = "/")
  } 
  return(metric_df)
}

get_parameters <- function(arrangement, shape) {
  parameters <- c()
  
  # Add other parameters specific to arrangement and shape
  if (arrangement == "mixed") {
    parameters <- c(parameters, "cluster_prop_A")
  }
  else if (arrangement == "ringed") {
    parameters <- c(parameters, "ring_width_factor")        
  }
  else if (arrangement == "separated") {
    parameters <- c(parameters, "distance")
  }
  
  if (shape == "ellipsoid") {
    parameters <- c(parameters, "E_volume")
  }
  else if (shape == "network") {
    parameters <- c(parameters, "N_width")
  }
  
  # All plots include bg_prop_A and bg_prop_B as parameters
  parameters <- c(parameters, "bg_prop_A", "bg_prop_B")
  
  return(parameters)
}

combine_metric_and_parameters_df <- function(metric_df, parameters_df) {
  pairs <- unique(metric_df$pair)
  metric_and_parameters_df <- data.frame()
  for (slice in unique(metric_df$slice)) {
    metric_and_parameters_df <- rbind(metric_and_parameters_df, 
                                      cbind(metric_df[metric_df$slice == slice, ], 
                                            parameters_df[rep(1:nrow(parameters_df), each = length(pairs)), ]))
  }
  return(metric_and_parameters_df)
}

get_corr_df_3D_and_2D_vs_parameters_for_non_gradient_metrics <- function(metric_df_list, parameters_df, metric) {
  
  corr_df <- data.frame()
  
  # For nicer tick labels
  sci_clean_threshold <- function(x) {
    x[!(x %in% range(x, na.rm = T))] <- NA
    
    sapply(x, function(v) {
      if (is.na(v)) return("")
      
      if (abs(v) < 1000) {
        return(as.character(v))
      }
      
      # scientific notation with 1 decimal place
      s <- formatC(v, format = "e", digits = 1)   # e.g. "1.5e+03"
      
      # remove "+" in exponent
      s <- gsub("e\\+", "e", s)
      
      # split mantissa and exponent
      parts <- strsplit(s, "e")[[1]]
      mant <- parts[1]
      exp  <- parts[2]
      
      # remove trailing .0 (so 1.0e3 → 1e3)
      mant <- sub("\\.0$", "", mant)
      
      # remove leading zeros in exponent
      exp <- sub("^0+", "", exp)
      
      paste0(mant, "e", exp)
    })
  }
  
  # Define parameters
  arrangements <- c("mixed", "ringed", "separated")
  shapes <- c("ellipsoid", "network")
  
  # Subset the metric_df_list
  metric_df <- metric_df_list[[metric]]
  
  # Remove Inf rows
  metric_df <- metric_df[!is.infinite(metric_df[[metric]]), ]
  
  # Add 'pair' column to metric_df
  metric_df <- add_pair_to_metric_df(metric_df, metric)
  
  pairs <- "A/B"
  
  # Make 'slice' column categorical
  metric_df$slice <- as.character(metric_df$slice)
  
  # Add to parameters_df
  parameters_df$distance <- 450 - parameters_df$cluster1_x_coord # 450 is the x-coordinate of cluster2
  parameters_df$E_volume <- (4 / 3) * pi * parameters_df$E_radius_x * parameters_df$E_radius_y * parameters_df$E_radius_z
  
  # Update parameters_df
  parameters_df$variable_parameter[parameters_df$variable_parameter == "E_radius_x"] <- "E_volume"
  parameters_df$variable_parameter[parameters_df$variable_parameter == "cluster1_x_coord"] <- "distance"
  
  # Combine metric_df with parameters_df
  metric_df <- combine_metric_and_parameters_df(metric_df, parameters_df)
  
  # Subset for A/B
  metric_df <- metric_df[metric_df$pair == "A/B", ]
  
  # Update metric (remove _AUC from specific metrics)
  colnames(metric_df)[colnames(metric_df) == metric] <- sub("_AUC$", "", metric)
  metric <- sub("_AUC$", "", metric)
  
  for (arrangement in arrangements) {
    for (shape in shapes) {
      
      # Get a merged arrangement shape variable
      arrangement_shape <- paste(arrangement, shape, sep = "_")
      
      # Subset metric_df for arrangement and shape
      metric_arrangement_shape_df <- metric_df[metric_df$arrangement == arrangement & metric_df$shape == shape, ]
      
      # Get parameters
      parameters <- get_parameters(arrangement, shape)
      
      for (pair in pairs) {
        # Subset for pair
        metric_arrangement_shape_pair_df <- metric_arrangement_shape_df[metric_arrangement_shape_df$pair == pair, ]
        
        for (parameter in parameters) {
          # Subset for parameter
          plot_df <- metric_arrangement_shape_pair_df[metric_arrangement_shape_pair_df$variable_parameter == parameter, ]

          df <- plot_df[plot_df$slice == "0", ]
          
          # Keep only complete pairs
          df <- df[complete.cases(df[, c(parameter, metric)]), ]
          
          if (nrow(df) >= 3) {
            corr_result <- cor.test(
              df[[parameter]],
              df[[metric]],
              method = "spearman"
            )
            
            spear_corr = corr_result$estimate
            p_val = corr_result$p.value
          } else {
            corr_result <- NA
            spear_corr = NA
            p_val = NA
          }

          corr_df <- rbind(corr_df, data.frame(metric = metric, arrangement = arrangement, shape = shape, parameter = parameter, spear_corr = spear_corr, p_val = p_val))
        
        }
      }
    }
  }
  
  return(corr_df) 
}

# Running the functions ----
metrics <- c("AMD",
             "ANC_AUC", "ACIN_AUC", "ANE_AUC",
             "MS_AUC", "NMS_AUC",
             "CK_AUC", "CL_AUC", "CG_AUC",
             "FCO_AUC",
             "PBP_AUC", "EBP_AUC", "PBSAC", "EBSAC")

setwd("~/R/reproduce_all_code_data")


corr_df <- data.frame()

for (metric in metrics) {
  
  corr_df <- rbind(corr_df, get_corr_df_3D_and_2D_vs_parameters_for_non_gradient_metrics(metric_df_list,
                                                                                         parameters_df,
                                                                                         metric))
  
}

write.csv(corr_df[corr_df$parameter == "cluster_prop_A", ], "corr_for_cluster_prop_A.csv")
