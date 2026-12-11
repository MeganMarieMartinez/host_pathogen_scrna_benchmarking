# install.packages('tidyverse')
# install.packages('ggplot2')
# install.packages('readr')
# install.packages('dplyr')

library(tidyverse)
library(ggplot2)
library(readr)
library(dplyr)
library(readr)

#### sensitivity and FPR analysis:  creating confusion matricies ####
# loading in files
score_calls <- as.data.frame(read_tsv('./results/scoring/scores_callsweep.tsv'))

# first -> making confusion matrices
cm_maker <- function(score_calls, threshold, tool_name, cmu_value) {
  data <- score_calls %>% filter(tool == tool_name & truth_min_umis == threshold & call_min_umis == cmu_value & label == '25M') # accessing row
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


#### creating plots for time and space complexity ####
times <- as.data.frame(read_tsv('./results/timing.tsv'))

# goal -> making a graph that includes each tool and how the time increases per read subset
read_subsets <- c('HIV_inf1_25M','HIV_uninf1_25M','HIV_inf1_5M','HIV_uninf1_5M','HIV_inf1_10M','HIV_uninf1_10M')
tool_run <- c('dvsc_snakemake','scpathoquant_run','viraltrack_scanning','viraltrack_demux','pathogentrack_run')
# creating a column for reads (int) to be used for plotting
subset_runs <- times %>% filter(dataset %in% read_subsets & stage %in% tool_run) %>% mutate(reads = case_when(str_ends(dataset, "25M") ~ 25, str_ends(dataset, "10M") ~ 10, str_ends(dataset, "5M") ~ 5))

# since viral track was split into two parts, its times are summed and its peak memory (max_rss_kb) is the max of the two parts
viraltrack_total <- subset_runs %>%
  filter(tool == "ViralTrack",
         stage %in% c("viraltrack_scanning", "viraltrack_demux")) %>%
  group_by(dataset) %>%
  summarise(
    across(where(is.numeric) & !any_of(c("reads", "rep", "threads", "max_rss_kb")),
           ~ sum(.x, na.rm = TRUE)),
    max_rss_kb = max(max_rss_kb, na.rm = TRUE), # taking the max rss from the two steps
    reads = first(reads),
    tool  = "ViralTrack",
    stage = "total",
    rep   = first(rep),
    .groups = "drop"
  )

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
  aes(x = reads, y = max_rss_kb / 1024^2, # making it into GiB
    color = tool,
    linetype = infection_status,
    group = interaction(tool, infection_status))) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = c(5, 10, 25), labels = c("5M", "10M", "25M")) +
  labs(
    title = 'Memory Complexity by Tool',
    x = "Number of reads (millions)",
    y = "Maximum memory usage (GiB)",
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



#### fitting linear models to check time complexity scaling ####
runtime_fit_pt <- lm(elapsed_s ~ reads, data = plot_df %>% filter(tool == 'PathogenTrack'))
runtime_fit_spq <- lm(elapsed_s ~ reads, data = plot_df %>% filter(tool == 'ScPathoQuant'))
runtime_fit_vt <- lm(elapsed_s ~ reads, data = plot_df %>% filter(tool == 'ViralTrack'))
runtime_fit_dvsc <- lm(elapsed_s ~ reads, data = plot_df %>% filter(tool == 'DVsc'))

#### fitting linear models to check memory complexity scaling ####
memory_fit_pt <- lm(max_rss_kb ~ reads, data = plot_df %>% filter(tool == 'PathogenTrack'))
memory_fit_spq <- lm(max_rss_kb ~ reads, data = plot_df %>% filter(tool == 'ScPathoQuant'))
memory_fit_vt <- lm(max_rss_kb ~ reads, data = plot_df %>% filter(tool == 'ViralTrack'))
memory_fit_dvsc <- lm(max_rss_kb~ reads, data = plot_df %>% filter(tool == 'DVsc'))

##### tables were made by hand by extracting the p-value and adjusted R-squared value from each linear model fit ####