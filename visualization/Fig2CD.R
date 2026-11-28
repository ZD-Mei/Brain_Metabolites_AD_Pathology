rm(list = ls())
library(tidyverse)
library(data.table)
library(openxlsx)
library(sjmisc)
library(grid)
library(gridExtra)
library(ComplexHeatmap)
library(pheatmap)
library(RColorBrewer)
library(circlize)
library(ComplexUpset)
library(RColorBrewer)
library(ggsci)
library(scales)
library(ggrepel)


setwd("workpath")
select <- dplyr::select

load("data/dat_combine_all.RData")
re_brain_all <- read.xlsx("results/brain_mets_outcome/brain_mets_outcome.xlsx")

# Results filter ------
outcome1 <- c("tangsqrt","amylsqrt") # ,"cogng_demog_slope"
head(re_brain_all);dim(re_brain_all)
length(unique(re_brain_all$com_id)) #177
re_brain_sig <- re_brain_all %>% 
  filter(outcome %in% outcome1) %>%
  filter(fdr<0.05)
length(unique(re_brain_sig$com_id)) # 63
table(re_brain_sig$Class)
write.xlsx(re_brain_sig,
           "results/brain_mets_outcome/ad_pathology_sig_metabolites.xlsx")

re_brain_sig_dedup <- re_brain_sig %>% 
  filter(!duplicated(com_id))
table(re_brain_sig_dedup$Class)

(ad_path_mets_list <- unique(re_brain_sig$com_id))
write_lines(ad_path_mets_list, "lists/ad_path_mets_list.txt")


re_brain_ad_met <- re_brain_all %>% 
  filter(outcome %in% c("amylsqrt", "tangsqrt", "cogng_demog_slope")) %>% 
  filter(com_id %in% unique(re_brain_sig$com_id)) %>% 
  group_by(outcome) %>% 
  mutate(
    fdr = case_when(
      outcome %in% c("amylsqrt", "tangsqrt") ~ fdr,
      outcome == "cogng_demog_slope" ~ p.adjust(P, method = "BH")
    )
  ) %>% 
  ungroup()
head(re_brain_ad_met)

re_brain_cog <- re_brain_ad_met %>% 
  filter(outcome=="cogng_demog_slope")
table(re_brain_cog$fdr<0.05)

# External validation ------
re_rep <- 
  read.xlsx("external_validation/external_validation_sig_metabolites.xlsx")
head(re_rep);dim(re_rep) # 64
re_rep <- re_rep %>% 
  filter(name_Metabolon_ROSMAP!="glucose" | is.na(name_Metabolon_ROSMAP)) %>% 
  select(com_id,tier_AnyOutcome_external,tier_AnyOutcome_ROSMAP,tier_AnyOutcome_all) %>% 
  rename(Independent_replication = tier_AnyOutcome_external,
         ROSMAP_replication = tier_AnyOutcome_ROSMAP,
         Overall_replication = tier_AnyOutcome_all)

table(re_rep$Independent_replication)
table(re_rep$ROSMAP_replication)
table(re_rep$Overall_replication)

# ComplexHeatmap vertical ------
dat_beta <- re_brain_ad_met %>% 
  select(Compounds,outcome,Beta) %>% 
  pivot_wider(values_from = Beta,names_from = outcome) %>% 
  column_to_rownames(var = "Compounds") #%>%  rotate_df(.)
head(dat_beta);dim(dat_beta) # 3/63

summary(dat_beta$amylsqrt)
summary(dat_beta$tangsqrt)
summary(dat_beta$cogng_demog_slope)

dat_p <- re_brain_ad_met %>% 
  select("Compounds","outcome","fdr") %>% 
  pivot_wider(values_from = fdr,names_from = outcome) %>% 
  column_to_rownames(var = "Compounds") #%>% rotate_df(.)
head(dat_p);dim(dat_p) # 3/63

dat_sig <- re_brain_ad_met %>% 
  mutate(sig.sign=case_when(
    fdr <0.05 ~ "#",
    fdr>=0.05 & P<0.05 ~ "*",
    P>=0.05 ~ ""
  )) %>% 
  select("Compounds","outcome","sig.sign") %>% 
  pivot_wider(values_from = sig.sign,names_from = outcome) %>% 
  column_to_rownames(var = "Compounds") #%>% rotate_df(.)
head(dat_sig);dim(dat_sig)

cbind(colnames(dat_beta),colnames(dat_p))
cbind(rownames(dat_beta),rownames(dat_p))

sig_mets_info <- brain_targeted_info %>% 
  filter(com_id %in% unique(re_brain_sig$com_id))
identical(rownames(dat_beta),sig_mets_info$Compounds) # T

sig_mets_info <- sig_mets_info %>% 
  left_join(re_rep,by="com_id")

(col_pal=pal_nejm("default",alpha=0.8)(8))
scales::show_col(col_pal)

validation_col <- c(
  "Successful replication" = "#238B45",
  "Directional consistent" = "#A1D99B",
  "Inconsistent evidence"  = "#E67E22",
  "No external dataset"    = "#E5E5E5"
)

class_anno = rowAnnotation(
  Independent_replication = sig_mets_info$Independent_replication,
  ROSMAP_replication = sig_mets_info$ROSMAP_replication,
  Class=sig_mets_info$Class,
  col = list(Class = c("Acylcarnitines" = col_pal[1],
                       "Aminoacids" = col_pal[2],
                       "Biogenic Amines" = col_pal[3],
                       "Glycerides" = col_pal[4],
                       "Glycerophospholipids" = col_pal[5],
                       "Sphingolipids" = col_pal[6],
                       # "Cholesterol Esters" = col_pal[7],
                       "Sugars" = col_pal[8]),
             Independent_replication = validation_col,
             ROSMAP_replication = validation_col),
  simple_anno_size_adjust = TRUE,
  annotation_width = unit(c(8, 8, 8), "mm"),
  gap = unit(c(1,2),"mm"),
  annotation_name_gp = gpar(fontsize=18),
  annotation_name_rot = 45)
draw(class_anno)

table(abs(dat_beta)>0.3)
red_blue <- rev(brewer.pal(n=11,name="RdBu"))
breaklist <- seq(-0.3,0.3,by=0.001)
col_pals = colorRampPalette(red_blue)(length(breaklist))
col_fun1 <- colorRamp2(breaklist, col_pals)

breaklist2 <- seq(-0.03,0.03,by=0.0001)
col_pals2 <- colorRampPalette(red_blue)(length(breaklist2))
col_fun2 <- colorRamp2(breaklist2, col_pals2)

dat_beta1 <- dat_beta[,-3]
table(abs(dat_beta1)>0.3)
dat_beta1[dat_beta1 > 0.3] <- 0.3
dat_beta1[dat_beta1 < -0.3] <- -0.3

dat_beta2 <- dat_beta[,3,drop=FALSE]
table(dat_beta2 > 0.03)
table(dat_beta2 < -0.03)
dat_beta2[dat_beta2 > 0.03] = 0.03
dat_beta2[dat_beta2 < -0.03] = -0.03


dat_p1 <- dat_p[,-3]
dat_p2 <- dat_p[,3,drop=FALSE]

dat_sig1 <- dat_sig[,-3]
dat_sig2 <- dat_sig[,3,drop=FALSE]

cell_size <- unit(6, "mm")

ht1 = Heatmap(dat_beta1,name = "Beta for AD Pathology",
              col = col_fun1,
              column_names_rot = 45,
              cluster_rows = TRUE,
              cluster_columns = FALSE,
              clustering_method_columns = "ward.D2",
              width = ncol(dat_beta1) * cell_size * 3,
              height = nrow(dat_beta1) * cell_size * 1.2,
              column_labels = c("Amyloid-β\nburden","Tau tangle\ndensity"),
              row_names_gp = gpar(fontsize=18),
              column_names_gp = gpar(fontsize=20),
              cell_fun = function(j, i, x, y, width, height, fill) {
                if (dat_sig1[i,j] == "#") {
                  grid.text("#",x,y,
                            gp=gpar(fontsize = 15,col="black"))
                } else if (dat_sig1[i,j] == "*") {
                  grid.text("*",x,y-unit(0.2/nrow(dat_beta1),"npc"),
                            gp=gpar(fontsize = 22,col="black"))
                } 
                grid.rect(x, y, width, height, 
                          gp = gpar(col = "grey60", fill = NA, lwd = 1))})
ht1

ht2 = Heatmap(dat_beta2,name = "Beta for Cognitive decline",
              col = col_fun2,
              column_names_rot = 45,
              width = ncol(dat_beta2) * cell_size * 3,
              height = nrow(dat_beta2) * cell_size * 1.2,
              right_annotation = class_anno,
              column_labels = c("Cognitive decline"),
              row_names_gp = gpar(fontsize=18),
              column_names_gp = gpar(fontsize=20),
              cell_fun = function(j, i, x, y, width, height, fill) {
                # row_id <- row_order(ht2)[i]
                # col_id <- column_order(ht2)[j]
                if (dat_sig2[i,j] == "#") {
                  grid.text("#",x,y,
                            gp=gpar(fontsize = 15,col="black"))
                } else if (dat_sig2[i,j] == "*") {
                  grid.text("*",x,y-unit(0.2/nrow(dat_beta2),"npc"),
                            gp=gpar(fontsize = 22,col="black"))
                }
                grid.rect(x, y, width, height, 
                          gp = gpar(col = "grey60", fill = NA, lwd = 1))})
ht2

ht_list = ht1 + ht2
ht_list

pdf("figures/heatmap_cognitive_ad_pathology_vertical.pdf",
    width = 6,height = 20)
draw(ht_list,
     # row_dend_side = "right",
     # clustering_method_rows = "complete",
     # padding = unit(c(0.5,1.8,0.2,0.5),"cm"), # bottom, left, top, right
     show_heatmap_legend = FALSE)
dev.off()

lgd1 = Legend(col_fun = col_fun1, 
              at = c(-0.3,-0.15,0,0.15,0.3),
              title = "Beta for \nAD pathology",
              title_gp = gpar(fontsize=8,fontface="bold"),
              labels_gp = gpar(col="black",fontsize=7),
              title_position = "topleft")
lgd2 = Legend(col_fun = col_fun2,
              at = c(-0.03,-0.015,0,0.015,0.03),
              title = "Beta for \ncognitive decline",
              title_gp = gpar(fontsize=8,fontface="bold"),
              labels_gp = gpar(col="black",fontsize=7),
              title_position = "topleft")

Class = c("Acylcarnitines" = col_pal[1],
          "Aminoacids" = col_pal[2],
          "Biogenic Amines" = col_pal[3],
          # "Glycerides" = col_pal[4],
          "Glycerophospholipids" = col_pal[5],
          "Sphingolipids" = col_pal[6],
          # "Cholesterol Esters" = col_pal[7],
          "Sugars" = col_pal[8])

validation_legend <- Legend(
  title = "Validation evidence",
  at = names(validation_col),
  title_gp = gpar(fontsize = 8, fontface = "bold"),
  labels_gp = gpar(col = "black", fontsize = 7),
  legend_gp = gpar(fill = validation_col),
  title_position = "topleft"
)

class_legend <- Legend(
  title = "Class",
  at = names(Class),
  title_gp = gpar(fontsize=8,fontface="bold"),
  labels_gp = gpar(col="black",fontsize=7),
  legend_gp = gpar(fill = Class))

lgd_list <- packLegend(lgd1, lgd2, class_legend, validation_legend,
                       direction = "vertical")

pdf("figures/heatmap_cognitive_ad_pathology_legend.pdf",
    width = 2,height = 5)
draw(lgd_list)
dev.off()

# ComplexUpset ------
amyloid <- re_brain_ad_met %>% 
  filter(outcome=="amylsqrt"&fdr<0.05) %>% pull(com_id)
tau <- re_brain_ad_met %>% 
  filter(outcome=="tangsqrt"&fdr<0.05) %>% pull(com_id)
cog  <- re_brain_ad_met %>% 
  filter(outcome=="cogng_demog_slope" & fdr<0.05) %>% pull(com_id)
all_met <- unique(c(amyloid, tau, cog))
df <- tibble(
  metabolite = all_met,
  `Amyloid-β`= as.integer(all_met %in% amyloid),
  `Tau tangles`  = as.integer(all_met %in% tau),
  `Cognitive decline` = as.integer(all_met %in% cog)
)
head(df)
# write.xlsx(df,"results/protein_motor_components_for_upset.xlsx")

set_colors <- c(
  `Amyloid-β` = "#CF7B6B",
  `Tau tangles` = "#6C9FC3",
  `Cognitive decline` = "#86AAA3"
)

p_upset <- 
  ComplexUpset::upset(
  df,
  intersect = c("Amyloid-β", "Tau tangles", "Cognitive decline"),
  sort_intersections_by = "degree",
  # sort_intersections = "ascending",
  sort_sets = "ascending",
  set_sizes = upset_set_size(position = 'right'),
  name = "Intersection size",
  height_ratio = 0.4,
  width_ratio = 0.3,
  base_annotations = list(
    'Intersection size' = intersection_size(
      text = list(size = 5),
      fill = "grey30"
    )
  ),
  queries = list(
    upset_query(set = "Amyloid-β", fill = "#CF7B6B"),
    upset_query(set = "Tau tangles", fill = "#6C9FC3"), 
    upset_query(set = "Cognitive decline", fill = "#86AAA3")
  ),
  themes = upset_modify_themes(
    list(
      'intersections_matrix' = theme(
        axis.text.y = element_text(size = 15,colour = "black"),
        axis.title.x = element_blank(),
        panel.grid = element_blank()
      ),
      'Intersection size' = theme(
        axis.text.y = element_text(size = 13,color="black"),
        axis.title.y = element_text(size = 15,color = "black"),
        axis.line.x.bottom = element_line(linewidth = 0.6),
        axis.line.y.left = element_line(linewidth = 0.6),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
      ),
      'sets' = theme(
        axis.text.x = element_text(size = 13,color = "black"),
        axis.text.y = element_blank(),
        axis.title = element_text(size = 15,color = "black"),
        panel.grid = element_blank()
      )
    )
  )
) +
  theme(
    axis.line = element_line(color = "black"),
    panel.grid = element_blank()
  )
print(p_upset)

pdf("figures/upset_amyloid_tau_cog.pdf",height = 4,width = 7)
print(p_upset)
dev.off()
