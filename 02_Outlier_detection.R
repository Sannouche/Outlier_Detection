# R Script: Full FST-Recombination Analysis Pipeline

# -------------------
# Load required libraries
# -------------------
library(data.table)
library(tidyverse)
library(zoo)

# -------------------
# Step 1: Load Data
# -------------------
recomb <- fread("/project/lbernatchez/users/sadel35/2025-05-06_Outlier_detection/02_infos/recombination_map_Rastas2016_100kb.txt", header = FALSE)  # Should contain chr, start, end, mean_r2
fst <- fread("/project/lbernatchez/users/sadel35/2025-05-06_Outlier_detection/03_Fst/Fresh_v_Salt.weir.fst")  # Should contain CHROM, POS, WEIR_AND_COCKERHAM_FST

# Format columns
colnames(fst) <- c("chrom", "pos", "fst")
fst <- fst %>% mutate(snp = paste0(chrom, "_", pos))

# -------------------
# Step 2: Assign SNPs to recombination windows
# -------------------
# Convert to data.table and rename columns for foverlaps
setDT(fst)
setDT(recomb)
fst[, `:=`(start_pos = pos, end_pos = pos)]
colnames(recomb) <- c("chrom", "start", "end", "mean_r2")

# Set keys
setkey(recomb, chrom, start, end)
setkey(fst, chrom, start_pos, end_pos)

# Use foverlaps to assign each SNP to its 20kb window
snp_window <- foverlaps(fst, recomb, by.x = c("chrom", "start_pos", "end_pos"),
                        by.y = c("chrom", "start", "end"), type = "within")

# Create window ID
snp_window[, window_id := paste(chrom, start, end, sep = ":")]
# -------------------
# Step 3: Summarize SNPs per window
# -------------------
snp_window <- snp_window %>% 
  group_by(chrom, start, end) %>%
  mutate(snp_count = n()) %>%
  ungroup()

# -------------------
# Step 4: Filter to windows with >10 SNPs
# -------------------
filtered_data <- snp_window %>% filter(snp_count > 10)

# -------------------
# Step 5: Create 5 bins with equal number of windows after filtering
# -------------------

# Identify unique windows that passed the SNP filter
unique_windows <- filtered_data %>%
  select(chrom, start, end, mean_r2) %>%
  distinct() %>%
  arrange(mean_r2)

# Calculate how many windows per bin
n_windows <- nrow(unique_windows)
bin_size <- floor(n_windows / 5)

# Assign bin labels
unique_windows <- unique_windows %>%
  mutate(bin_index = row_number(),
         recomb_bin = case_when(
           bin_index <= bin_size ~ "low",
           bin_index <= 2 * bin_size ~ "medium-low",
           bin_index <= 3 * bin_size ~ "medium",
           bin_index <= 4 * bin_size ~ "medium-high",
           TRUE ~ "high"
         )) %>%
  select(-bin_index)

# Now that recomb_bin is created, join back with the filtered data
filtered_data <- filtered_data %>%
  left_join(unique_windows, by = c("chrom", "start", "end"))


# -------------------
# Step 6: Process each bin independently
# -------------------
process_bin <- function(df_bin, bin_label) {
  threshold <- quantile(df_bin$fst, 0.95, na.rm = TRUE)
  df_bin <- df_bin %>% mutate(outlier = ifelse(fst > threshold, "outlier", "background"))

  outlier_counts <- df_bin %>%
    filter(outlier == "outlier") %>%
    group_by(chrom, start, end) %>%
    summarise(count_outliers = n(), .groups = 'drop')

  df_bin <- df_bin %>%
    left_join(outlier_counts, by = c("chrom", "start", "end")) %>%
    mutate(count_outliers = replace_na(count_outliers, 0),
           count_snps = snp_count)

  df_bin <- df_bin %>%
    select(chrom, start, end, count_snps, count_outliers, recomb_bin) %>%
    unique()

  # Step 6b: Perform binomial test
  df_bin$p_value <- mapply(function(k, n) {
    sum(dbinom(k:n, n, 0.05))
  }, df_bin$count_outliers, df_bin$count_snps)

  return(df_bin)
}

# Apply to each bin
bin_low <- process_bin(filtered_data %>% filter(recomb_bin == "low"), "low")
bin_mlow <- process_bin(filtered_data %>% filter(recomb_bin == "medium-low"), "medium-low")
bin_med <- process_bin(filtered_data %>% filter(recomb_bin == "medium"), "medium")
bin_mhigh <- process_bin(filtered_data %>% filter(recomb_bin == "medium-high"), "medium-high")
bin_high <- process_bin(filtered_data %>% filter(recomb_bin == "high"), "high")

# -------------------
# Step 7: Combine all bins and write output
# -------------------
all_bins <- bind_rows(bin_low, bin_mlow, bin_med, bin_mhigh, bin_high)

fwrite(all_bins, "final_fst_recomb_enrichment_results.txt", sep = "\t")