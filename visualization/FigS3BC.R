rm(list = ls())
library(tidyverse)
library(data.table)
library(openxlsx)
library(sjmisc)
library(ggsci)
library(scales)
library(ggrepel)
library(purrr)
library(grid)
select <- dplyr::select

setwd("workpath")

re_sig <- 
  read.xlsx("external_validation/external_validation_sig_metabolites.xlsx")

# AD 2022 ROSMAP -----
## amyloid ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),
         !is.na(beta_AD2022_amy),
         name_Metabolon_ROSMAP!="glucose") %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(sig = p_AD2022_amy < 0.05)
dim(dat_plot)

(col_pal=pal_nejm("default",alpha=0.8)(8))
scales::show_col(col_pal)
table(dat_plot$Class)
class_col = c("Acylcarnitines" = col_pal[1],
              "Aminoacids" = col_pal[2],
              "Biogenic Amines" = col_pal[3],
              # "Glycerides" = col_pal[4],
              "Glycerophospholipids" = col_pal[5],
              "Sphingolipids" = col_pal[6],
              # "Cholesterol Esters" = col_pal[7],
              "Sugars" = col_pal[8])

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_amylsqrt,
  dat_plot$beta_AD2022_amy,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))

summary(dat_plot$Beta_amylsqrt)
summary(dat_plot$beta_AD2022_amy)
# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_amylsqrt, y = beta_AD2022_amy) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, 
              se = TRUE, color = "#333333", fill = "#BDBDBD", 
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col,limits = names(class_col),
                    breaks=names(class_col),drop=F)+
  scale_x_continuous(limits = c(-0.25, 0.25)) +
  scale_y_continuous(limits = c(-0.86, 0.86)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of amyloid \n(Batra_2022_ROSMAP)",
       fill = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_AD2022_ROSMAP_amy.pdf",
       width = 5,height = 4)

## tau ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_tangsqrt),
         !is.na(beta_AD2022_tau),
         name_Metabolon_ROSMAP!="glucose") %>% 
  filter(fdr_tangsqrt < 0.05) %>% 
  select(com_id,Compounds,Class,Beta_tangsqrt,beta_AD2022_tau,p_AD2022_tau) |> 
  mutate(sig = p_AD2022_tau < 0.05)
dim(dat_plot)

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_tangsqrt,
  dat_plot$beta_AD2022_tau,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))

summary(dat_plot$Beta_tangsqrt)
summary(dat_plot$beta_AD2022_tau)
# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_tangsqrt, y = beta_AD2022_tau) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, 
              se = TRUE, color = "#333333", fill = "#BDBDBD", 
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.3, 0.3)) +
  scale_y_continuous(limits = c(-7.1, 7.1)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Effect size of tau tangles\n(Current study)",
       y = "Effect size of tau tangles\n(Batra_2022_ROSMAP)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_AD2022_ROSMAP_tau.pdf",
       width = 5,height = 4)

## legend -----
# Create dummy data containing all classes
legend_df <- data.frame(
  Class = factor(names(class_col), levels = names(class_col)),
  x = seq_along(class_col),
  y = 1
)

p_lgd <- ggplot(legend_df, aes(x = x, y = y, fill = Class)) +
  geom_point(
    shape = 21,
    size = 4,
    color = "black",
    stroke = 0.4,
    alpha = 0.9
  ) +
  scale_fill_manual(
    values = class_col,
    breaks = names(class_col),
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      nrow = 3,
      byrow = TRUE
    )
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 12)
  )

# Extract legend
p_legend <- ggpubr::get_legend(p_lgd)

# Export
pdf("External_validation/scatter_individual_met/scatter_plot_legend.pdf",
    width = 4, height = 1.5)
grid::grid.draw(p_legend)
dev.off()

# AD 2024 Mayo -----
## amyloid ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),
         !is.na(beta_AD2024_mayo),
         name_Metabolon_Mayo!="glucose") %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_AD2024_mayo < 0.05)
dim(dat_plot)

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_amylsqrt,
  dat_plot$beta_AD2024_mayo,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
# cor_label <- sprintf("Metabolite N = %d",n_met)

summary(dat_plot$Beta_amylsqrt)
summary(dat_plot$beta_AD2024_mayo)
# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_amylsqrt, y = beta_AD2024_mayo) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x,
              se = TRUE, color = "#333333", fill = "#BDBDBD",
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.25, 0.25)) +
  scale_y_continuous(limits = c(-3.2, 3.2)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of AD \n(Batra_2024_Mayo)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_AD2024_Mayo_amy.pdf",
       width = 5,height = 4)

## tau ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_tangsqrt),
         !is.na(beta_AD2024_mayo),
         name_Metabolon_Mayo!="glucose") %>% 
  filter(fdr_tangsqrt<0.05) %>%  
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_AD2024_mayo < 0.05)
dim(dat_plot)

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_tangsqrt,
  dat_plot$beta_AD2024_mayo,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))

summary(dat_plot$Beta_tangsqrt)
summary(dat_plot$beta_AD2024_mayo)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_tangsqrt, y = beta_AD2024_mayo) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, 
              se = TRUE, color = "#333333", fill = "#BDBDBD", 
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.30, 0.30)) +
  scale_y_continuous(limits = c(-5, 5)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of tau tangles\n(Current study)",
       y = "Effect size of AD \n(Batra_2024_Mayo)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_AD2024_Mayo_tau.pdf",
       width = 5,height = 4)

# PBio 2024 Knight -----
## amyloid ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),
         !is.na(beta_PBio2024_knight),
         name_Metabolon_knight!="glucose") %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_PBio2024_knight < 0.05)
dim(dat_plot)

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_amylsqrt,
  dat_plot$beta_PBio2024_knight,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
# cor_label <- sprintf("Metabolite N = %d",n_met)

summary(dat_plot$Beta_amylsqrt)
summary(dat_plot$beta_PBio2024_knight)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_amylsqrt, y = beta_PBio2024_knight) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x,
              se = TRUE, color = "#333333", fill = "#BDBDBD",
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.25, 0.25)) +
  scale_y_continuous(limits = c(-0.15, 0.15)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of AD \n(Eteleeb_2024_Knight)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_PBio2024_Knight_amy.pdf",
       width = 5,height = 4)

## tau ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_tangsqrt),
         !is.na(beta_PBio2024_knight),
         name_Metabolon_Mayo!="glucose") %>% 
  filter(fdr_tangsqrt<0.05) %>%  
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_PBio2024_knight < 0.05)
dim(dat_plot)

# 2. Pearson correlation
cor_res <- cor.test(
  dat_plot$Beta_tangsqrt,
  dat_plot$beta_PBio2024_knight,
  method = "pearson")

r <- unname(cor_res$estimate)
p <- cor_res$p.value
n_met <- nrow(dat_plot)

cor_label <- sprintf(
  "Metabolite N = %d\nPearson r = %.2f\n P = %s",
  n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))

summary(dat_plot$Beta_tangsqrt)
summary(dat_plot$beta_PBio2024_knight)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_tangsqrt, y = beta_PBio2024_knight) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, 
              se = TRUE, color = "#333333", fill = "#BDBDBD", 
              linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.30, 0.30)) +
  scale_y_continuous(limits = c(-0.1, 0.1)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of tau tangles \n(Current study)",
       y = "Effect size of AD \n(Eteleeb_2024_Knight)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_PBio2024_Knight_tau.pdf",
       width = 5,height = 4)

# PLOS Med BLSA -----
## amyloid ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),!is.na(beta_PLOSMed_cerad)) %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(sig = p_PLOSMed_cerad < 0.05)
dim(dat_plot)

# 2. Pearson correlation
# cor_res <- cor.test(
#   dat_plot$Beta_amylsqrt,
#   dat_plot$beta_PLOSMed_cerad,
#   method = "pearson")
# 
# r <- unname(cor_res$estimate)
# p <- cor_res$p.value
n_met <- nrow(dat_plot)

# cor_label <- sprintf(
#   "Metabolite N = %d\nPearson r = %.2f\n P = %s",
#   n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
cor_label <- sprintf("Metabolite N = %d",n_met)

summary(dat_plot$Beta_amylsqrt)
summary(dat_plot$beta_PLOSMed_cerad)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_amylsqrt, y = beta_PLOSMed_cerad) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.17, 0.17)) +
  scale_y_continuous(limits = c(-0.05, 0.05)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of CERAD \n(Varma_2018_BLSA)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_BLSA_amy.pdf",
       width = 5,height = 4)

## tau ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_tangsqrt),!is.na(beta_PLOSMed_braak)) %>% 
  filter(fdr_tangsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_PLOSMed_braak < 0.05)
dim(dat_plot)

# 2. Pearson correlation
# cor_res <- cor.test(
#   dat_plot$Beta_tangsqrt,
#   dat_plot$beta_PLOSMed_braak,
#   method = "pearson")
# 
# r <- unname(cor_res$estimate)
# p <- cor_res$p.value
n_met <- nrow(dat_plot)

# cor_label <- sprintf(
#   "Metabolite N = %d\nPearson r = %.2f\n P = %s",
#   n_met,r, ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
cor_label <- sprintf("Metabolite N = %d",n_met)

summary(dat_plot$Beta_tangsqrt)
summary(dat_plot$beta_PLOSMed_braak)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_tangsqrt, y = beta_PLOSMed_braak) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  # geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, 
  #             se = TRUE, color = "#333333", fill = "#BDBDBD", 
  #             linewidth = 0.9, alpha = 0.2 ) +
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.22, 0.22)) +
  scale_y_continuous(limits = c(-0.05, 0.05)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label, 
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of tau tangles \n(Current study)",
       y = "Effect size of Braak \n(Varma_2018_BLSA)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_BLSA_tau.pdf",
       width = 5,height = 4)

# NeuroAging ROSMAP -----
## amy vs. amy ------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),!is.na(beta_NeuAging_amy)) %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_NeuAging_amy < 0.05)
dim(dat_plot)

n_met <- nrow(dat_plot)
cor_label <- sprintf("Metabolite N = %d",n_met)

summary(dat_plot$Beta_amylsqrt)
summary(dat_plot$beta_NeuAging_amy)

# 3. Scatter plot
p_scatter <- 
  ggplot(dat_plot, aes(x = Beta_amylsqrt, y = beta_NeuAging_amy) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.21, 0.21)) +
  scale_y_continuous(limits = c(-0.66, 0.66)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label,
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of amyloid \n(Huo_2020_ROSMAP)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_NeuroAging2020_amy_vs_amy.pdf",
       width = 5,height = 4)

## amy vs globalAD------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_amylsqrt),!is.na(beta_NeuAging_globalADPath)) %>% 
  filter(fdr_amylsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_NeuAging_globalADPath < 0.05)
dim(dat_plot)

dat_plot$Beta_amylsqrt
dat_plot$beta_NeuAging_globalADPath
n_met <- nrow(dat_plot)
cor_label <- sprintf("Metabolite N = %d",n_met)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_amylsqrt, y = beta_NeuAging_globalADPath) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.21, 0.21)) +
  scale_y_continuous(limits = c(-0.35, 0.35)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label,
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of amyloid \n(Current study)",
       y = "Effect size of global AD pathology \n(Huo_2020_ROSMAP)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_NeuroAging2020_amy_vs_globalAD.pdf",
       width = 5,height = 4)


## tau vs globalAD------
dat_plot <- re_sig %>%
  filter(!is.na(Beta_tangsqrt),!is.na(beta_NeuAging_globalADPath)) %>% 
  filter(fdr_tangsqrt<0.05) %>% 
  mutate(class2=case_when(
    Class=="Aminoacids" ~ "Aminoacids",
    Class=="Glycerophospholipids" ~ "Glycerophospholipids",
    TRUE ~ "Other class"),
    sig = p_NeuAging_globalADPath < 0.05)
dim(dat_plot)

dat_plot$Beta_tangsqrt
dat_plot$beta_NeuAging_globalADPath
n_met <- nrow(dat_plot)
cor_label <- sprintf("Metabolite N = %d",n_met)

# 3. Scatter plot
p_scatter <- 
  ggplot( dat_plot, aes(x = Beta_tangsqrt, y = beta_NeuAging_globalADPath) ) + 
  geom_hline(yintercept = 0, linetype = "dashed")+
  geom_vline(xintercept = 0, linetype = "dashed")+
  geom_point(
    aes(fill = Class),
    shape = 21, color = "black",
    size = 6, stroke = 0.4, alpha = 0.9) +
  geom_text(
    data = subset(dat_plot, sig),
    aes(label = "*"),
    color = "white",
    size = 6,
    fontface = "bold",
    vjust = 0.8,
    hjust = 0.5
  ) +
  scale_fill_manual(values = class_col)+
  scale_x_continuous(limits = c(-0.17, 0.17)) +
  scale_y_continuous(limits = c(-0.35, 0.35)) +
  annotate( "text", x = -Inf, y = Inf, label = cor_label,
            hjust = -0.1, vjust = 1.3, size = 4.2 ) +
  labs(x = "Effect size of tau tangles \n(Current study)",
       y = "Effect size of global AD pathology \n(Huo_2020_ROSMAP)",
       color = "Class") +
  theme_classic(base_size = 13) +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "none",
        legend.direction = "horizontal",
        legend.title = element_text(face = "bold"),
        legend.justification = "center")
print(p_scatter)
ggsave("External_validation/scatter_individual_met/scatter_NeuroAging2020_tau_vs_globalAD.pdf",
       width = 5,height = 4)


