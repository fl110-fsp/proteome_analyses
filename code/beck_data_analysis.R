library(dplyr)
library(stringr)

lcms_data <- readxl::read_xlsx("data/CALC-msb201182-sup-0002.xlsx", sheet = 1, skip = 1)

lcms_data <- lcms_data %>%
  dplyr::mutate(`copies per cell` = as.numeric(stringr::str_remove(`copies per cell`, ">"))) %>% 
  dplyr::mutate(`copies per cell` = replace_na(`copies per cell`, 500)) %>% 
  dplyr::mutate(protein_probability = .$`copies per cell` / sum(.$`copies per cell`)) %>% 
  dplyr::mutate(protein_reads = protein_probability * 40000000) %>% 
  dplyr::mutate(total_reads = cumsum(protein_reads))

p1 <- lcms_data %>% 
  ggplot(aes(x = forcats::fct_reorder(SP_id, protein_probability, .desc = TRUE), y = protein_probability)) + 
  geom_point(shape = 21, color = "black", fill = "salmon", alpha = 0.5) + 
  scale_y_log10() +
  labs(x = "Protein", y = "Probability", title = "Cell line data") +
  theme_bw() + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank())
ggsave(filename = "figures/2025-07-01_beck2011-probabilities.png", device = "png", width = 11, height = 8)


beck_reads <- calculate_coupon_collector_reads(molecules = lcms_data$protein_probability)


p2 <- df_mw %>% 
  dplyr::mutate(probability_concentration = Conc_pg_L / sum(Conc_pg_L)) %>%
  dplyr::mutate(protein_reads = probability_concentration * 40000000) %>% 
  dplyr::mutate(total_reads = cumsum(protein_reads)) %>%
  ggplot(aes(x = forcats::fct_reorder(Gene, probability_concentration, .desc = TRUE), y = probability_concentration)) + 
  geom_point(shape = 21, color = "black", fill = "lightblue", size = 2, alpha = 0.5) + 
  scale_y_log10() + 
  labs(x = "Protein", y = "Probability", title = "Blood data") +
  theme_bw() + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank())
ggsave(filename = "figures/2025-07-01_blood-probabilities.png", device = "png", width = 11, height = 8)

p3 <- p1 + p2
ggsave(plot = p3, 
       filename = "figures/2025-07-01_probabilities-combined.png", 
       device = "png", 
       width = 11, 
       height = 8)


xxx$unseen_predictions %>% 
  ggplot(aes(x = forcats::fct_reorder(Gene, predicted_log_concentration, .desc = TRUE), y = predicted_log_concentration)) + 
  geom_point(shape = 21, fill = "lightpink", size = 2) + 
  labs(x = "Un-measured Protein", y = "Predicted concentration (log-scale)", title = "XGBoost Predicted concentration") +
  theme_bw() + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank())
ggsave(filename = "figures/2025-07-01_xgboost-predicted-concentration.png", device = "png", width = 11, height = 8)


xxx$unseen_predictions %>% 
  dplyr::mutate(log_concentration = predicted_log_concentration, group = "unseen") %>% 
  dplyr::bind_rows(xxx$prediction_results$training_data %>% 
                     dplyr::bind_rows(xxx$prediction_results$test_data) %>% 
                     dplyr::select(Gene, log_concentration) %>% 
                     dplyr::mutate(group = "measured")) %>% 
  ggplot(aes(x = forcats::fct_reorder(Gene, log_concentration, .desc = TRUE), y = log_concentration, fill = group)) +
  geom_point(shape = 21, size = 1, color = "black", alpha = 0.3) + 
  labs(x = "Protein", y = "log(concentration)", fill = "Protein group") +
  theme_bw() + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank())
ggsave(filename = "figures/2025-07-01_concentration-distribution-all.png", device = "png", width = 11, height = 8)


##### SQUIGGLES ####
# a single squiggle example
df_mw_clean <- df_mw %>% 
  dplyr::filter(!is.na(sequence))

idx <- sample(nrow(df_mw_clean), size = 1)

psquig <- predict_squiggle_from_sequence(protein_seq = df_mw_clean$sequence[idx], k = 5)
p1 <- plot_squiggle(psquig)
p1 + labs(title = paste0("Protein: ", df_mw_clean$Gene[idx]))
ggsave(filename = "figures/2025-07-01_example-squiggle.png", device = "png", height = 8, width = 11)


## predict protein from squiggle
all_squigs <- vector(mode = "list", length = nrow(df_mw_clean))

for(i in 1:length(all_squigs)) {
  
  y1 <- predict_squiggle_from_sequence(protein_seq = df_mw_clean$sequence[i], k = 5, model_type = "advanced")
  all_squigs[[i]] <- list(squiggle_data = y1,
                          protein_id = df_mw_clean$Gene[i])
  
}



