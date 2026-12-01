# install.packages('tidyverse')
# install.packages('ggplot2')
# install.packages('readr')
# install.packages('dplyr)
# install.packages('pROC')

library(tidyverse)
library(ggplot2)
library(readr)
library(dplyr)
library(readr)
library(pROC)

#### creating confusion matricies ####
# loading in files
score_calls <- as.data.frame(read_tsv('./results/scoring/scores_callsweep.tsv'))

# first -> making confusion matrices
cm_maker <- function(score_calls, threshold, tool_name, cmu_value) {
  data <- score_calls %>% filter(tool == tool_name & truth_min_umis == threshold & call_min_umis == cmu_value) # accessing row
  # extracting the TP, FP, FN, and TN from score calls
  tp <- data$TP  # True Positive
  fp <- data$FP  # False Positive
  fn <- data$FN  # False Negative
  tn <- data$TN  # True Negative

  cm_df <- data.frame(
    Actual = factor(c("Positive", "Negative", "Positive", "Negative"), 
                    levels = c("Negative", "Positive")),
    Predicted = factor(c("Positive", "Positive", "Negative", "Negative"), 
                       levels = c("Positive", "Negative")),
    Count = c(tp, fp, fn, tn),
    Label = c("TP", "FP", "FN", "TN")
  )
  print(cm_df)
  plot <- ggplot(cm_df, aes(x = Predicted, y = Actual, fill = Count)) +
    geom_tile(color = "white", linewidth = 1.5) +
    geom_text(aes(label = paste0(Label, "\n", Count)), size = 6, fontface = "bold") +
    scale_fill_gradient(low = "#e8f1fa", high = "#1f78b4") +
    coord_equal() +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank()
      #legend.position = "none"
    ) +
    labs(
      title = paste0("Confusion Matrix: ",tool_name, '-', data$label),
      x = "Predicted Viral Read Presence per Cell",
      y = "Actual Viral Read Presence per Cell"
    ) + 
  theme(
    axis.title = element_text(size = 16),   
    plot.title = element_text(size = 18),   
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),  
    axis.title.y = element_text(margin = margin(r = 15)), # bringing the axes slightly farther away
    axis.title.x = element_text(margin = margin(t = 15))
  )
  return(plot)
}

# making cm for each tool
spq_cm <- cm_maker(score_calls, threshold = 1, tool = 'scPathoQuant', cmu_value = 1)
dvsc_cm <- cm_maker(score_calls, threshold = 1, tool = 'DVsc', cmu_value = 1)
vt_cm <- cm_maker(score_calls, threshold = 1, tool = 'ViralTrack', cmu_value=1)
pt_cm <- cm_maker(score_calls, threshold = 1, tool = 'PathogenTrack',cmu_value = 1)


#### plotting roc curves ####

# function to read in the tool call tsvs
read_counts <- function(path) {
  read_tsv(path, show_col_types = FALSE) %>% mutate(barcode = sub("-.*", "", barcode)) %>% group_by(barcode) %>% summarise(hiv_umis = sum(hiv_umis), .groups = "drop")  # drops duplicate barcodes 
}

# reading in the truth infected and uninfected data
ti <- read_counts("./results/scoring/truth_SRR6825024_25M.tsv")
tu <- read_counts("./results/scoring/truth_SRR6825026_25M.tsv")

# function that matches up the tool calls and the truth call per barcode
# if a barcode is not present in the truth dataset, the umi count is 0
join_scores <- function(truth, tool, sample) {
  truth %>%
    rename(truth_umis = hiv_umis) %>%
    left_join(rename(tool, tool_umis = hiv_umis), by = "barcode") %>%
    mutate(tool_umis = coalesce(tool_umis, 0), sample = sample)
}

# function to create roc objects for each cell at each threshold value
make_roc <- function(cells, t) {
  d <- cells %>%
    # filtering for rows where the number of truth umis is greater than our set threshold to be considered infected, or less than the treshold to be considered uninfected 
    filter((sample == "infected"   & truth_umis >= t) |
             (sample == "uninfected" & truth_umis <  t)) %>%
    mutate(label = as.integer(sample == "infected")) # creating a binary column for infected (1) vs uninfected (0)
  # calculates auc
  roc <- roc(response = d$label, predictor = d$tool_umis,
             levels = c(0, 1), direction = "<", quiet = TRUE)
  return(roc)
}


# function to plot roc curve for each tool at different truth threshold values
roc_plotter <- function(tool_name, ti, tu) {
  ci_path <- paste0("~/host_pathogen_scrna_benchmarking/results/scoring/calls_", tool_name, '_SRR6825024_25M.tsv')
  ci <- read_counts(ci_path)
  cu_path <- paste0("~/host_pathogen_scrna_benchmarking/results/scoring/calls_", tool_name, '_SRR6825026_25M.tsv')
  cu <- read_counts(cu_path)
  #combining the infected and uninfected into one df
  cells <- bind_rows(
    join_scores(ti, ci, "infected"),
    join_scores(tu, cu, "uninfected")
  )
  
  truth_thresholds <- c(1, 2, 5) # how many umis need to be counted to be considered positive
  
  rocs <- lapply(truth_thresholds, function(t) make_roc(cells, t))
  names(rocs) <- paste0("truth >= ", truth_thresholds) # naming each element of the list based on the truth thresholds
  
  # creating an auc table with confidence intervals
  auc_table <- bind_rows(lapply(names(rocs), function(n) {
    # ci.auc computes the confidence interval for auc calculation
    ci_auc <- as.numeric(ci.auc(rocs[[n]]))   # lower, estimate, upper
    data.frame(truth = n, AUC = ci_auc[2], lo = ci_auc[1], hi = ci_auc[3],
               n_pos = length(rocs[[n]]$cases), n_neg = length(rocs[[n]]$controls))}))
  
  # creating a dataframe holding fpr and tpr data for plotting from the roc objects
  roc_df <- bind_rows(lapply(names(rocs), function(n) {
    r <- rocs[[n]] # roc data for each truth threshold
    data.frame(truth = n, FPR = 1 - r$specificities, TPR = r$sensitivities, threshold = r$thresholds) # extracts FPR, TPR and threshold values from the roc object 
  })) %>% arrange(truth, FPR, TPR) # orders the values by increasing FPR for plotting 
  
  # having a tool umi call >=1 is binarized as positive, <1 is negative. This corresponds to a threshold of 0.5 from the roc object 
  op_pts <- roc_df %>% filter(threshold == 0.5)
  
  # setting the legend labels to be the truth thresholds + including rounded AUC
  legend_labels <- setNames(sprintf("%s (AUC = %.3f)", auc_table$truth, auc_table$AUC),auc_table$truth)
  
  # plotting the roc curve
  p <- ggplot(roc_df, aes(FPR, TPR, color = truth)) +
    geom_step(linewidth = 1) +
    geom_point(data = op_pts, size = 3) + # adding the op_pts to mark where the call_min = 1
    geom_abline(linetype = "dashed", color = "grey50") +
    scale_color_discrete(labels = legend_labels) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = paste0('ROC Curve for ', tool_name),
         x = "False positive rate", 
         y = "True positive rate (sensitivity)",
         color = NULL,
         caption = "Points mark call_min = 1. Score = tool HIV UMIs per cell.") + theme_minimal()
  # zooming in to the low fpr region (more variability there)
  p_zoom <- p +
    coord_cartesian(xlim = c(0, 0.05), ylim = c(0, 1)) + # coord_cartesian stops data from being dropped
    labs(caption = "Zoomed to FPR <= 0.05. Points mark call_min = 1.")
  return(list(roc_curve = p, roc_zoomed = p_zoom))
}

spq_roc_curves <- roc_plotter('ScPathoQuant',ti,tu)
dvsc_roc_curves <- roc_plotter('DVsc', ti, tu)
pathogen_track_curves <- roc_plotter('PathogenTrack',ti,tu)
viral_track_curves <- roc_plotter('ViralTrack',ti,tu)

#### creating plots for time and space complexity ####
times <- as.data.frame(read_tsv('./results/timing.tsv'))
View(times)

# goal -> making a graph that includes each tool and how the time increases per read subset
read_subsets <- c('HIV_inf1_25M','HIV_uninf1_25M','HIV_inf1_5M','HIV_uninf1_5M','HIV_inf1_10M','HIV_uninf1_10M')
tool_run <- c('dvsc_snakemake','scpathoquant_run','viraltrack_scanning','viraltrack_demux','pathogentrack_run')
# creating a column for reads (int) to be used for plotting
subset_runs <- times %>% filter(dataset %in% read_subsets & stage %in% tool_run) %>% mutate(reads = case_when(str_ends(dataset, "25M") ~ 25, str_ends(dataset, "10M") ~ 10, str_ends(dataset, "5M") ~ 5))

# since viral track was split into two parts, summing those times and max_rss_kb together
viraltrack_total <- subset_runs %>% filter(tool == "ViralTrack", stage %in% c("viraltrack_scanning", "viraltrack_demux")) %>%
  group_by(dataset) %>% summarise(across(where(is.numeric) & !any_of(c("reads", "rep", "threads")),~ sum(.x, na.rm = TRUE)), reads = first(reads), tool = "ViralTrack", stage = "total", rep = first(rep), .groups = "drop")


# creating a dataframe for plotting -> adding a helper column for infected and uninfected for linetype
plot_df <- subset_runs %>% bind_rows(viraltrack_total) %>%
  mutate(infection_status = case_when(str_detect(dataset, regex("uninf", ignore_case = TRUE)) ~ "Uninfected", str_detect(dataset, regex("inf", ignore_case = TRUE)) ~ "Infected")) %>% filter((tool == "ViralTrack" & stage == "total") | (tool != "ViralTrack" & stage != "total")) %>%
distinct(tool, dataset, stage, elapsed_s, .keep_all = TRUE)


# plotting time complexity 
time_plot <- ggplot(plot_df, aes(x = reads, y = elapsed_s / 60, color = tool,linetype = infection_status, group = interaction(tool, infection_status))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(
    breaks = c(5, 10, 25),
    labels = c("5M", "10M", "25M")
  ) +
  labs(
    title = 'Elapsed Time by Tool',
    x = "Number of reads (millions)",
    y = "Elapsed time (minutes)",
    color = "Tool",
    linetype = "Dataset"
  ) +
  theme_classic()
time_plot

# plotting space complexity
space_plot <- ggplot(
  plot_df,
  aes(x = reads, y = max_rss_kb / 1024^2, # making it into GB
    color = tool,
    linetype = infection_status,
    group = interaction(tool, infection_status))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = c(5, 10, 25), labels = c("5M", "10M", "25M")) +
  labs(
    title = 'Memory Complexity by Tool',
    x = "Number of reads (millions)",
    y = "Maximum memory usage (GB)",
    color = "Tool",
    linetype = "Dataset"
  ) +
  theme_classic()
space_plot


#### saving all of the plots ####
ggsave("./results/figures/time_complexity.png", plot = time_plot, width = 20, height = 5, dpi = 300)
ggsave("./results/figures/memory_complexity.png", plot = space_plot, width = 20, height = 5, dpi = 300)
ggsave("./results/figures/spq_confusion_matrix.png", plot = spq_cm, width = 20, height = 5, dpi = 300)
ggsave("./results/figures/dvsc_confusion_matrix.png", plot = dvsc_cm, width = 20, height = 5, dpi = 300)
ggsave("./results/figures/vt_confusion_matrix.png", plot = vt_cm, width = 20, height = 5, dpi = 300)
ggsave("./results/figures/pt_confusion_matrix.png", plot = pt_cm, width = 20, height = 5, dpi = 300)



