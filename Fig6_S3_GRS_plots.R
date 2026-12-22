library(ggradar)
library(dplyr)
library(ggplot2)
library(tidyr)
library(data.table)

df <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/all_grs_data_for_plot.txt")
np <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_one_rep.txt")
db<- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_one_rep.txt")

ref_grs1 <- df %>% filter(status == "AAb- ND") %>% pull(T1D_GRS1)
ref_grs2 <- df %>% filter(status == "AAb- ND") %>% pull(T1D_GRS2)
ref_aagrs <- df %>% filter(status == "AAb- ND") %>% pull(AAGRS)
ref_grs2x <- df %>% filter(status == "AAb- ND") %>% pull(T1D_GRS2X)
ref_t1grs <- df %>% filter(status == "AAb- ND") %>% pull(T1GRS)
ref_t2d <- df %>% filter(status == "AAb- ND") %>% pull(T2D_GRS)
ref_cd <- df %>% filter(status == "AAb- ND") %>% pull(CD)


ecdf_grs1 <- ecdf(ref_grs1)
ecdf_grs2 <- ecdf(ref_grs2)
ecdf_aagrs <- ecdf(ref_aagrs)
ecdf_grs2x <- ecdf(ref_grs2x)
ecdf_t1grs <- ecdf(ref_t1grs)
ecdf_t2d <- ecdf(ref_t2d)
ecdf_cd <- ecdf(ref_cd)


df2 <- df %>%
       mutate( T1D_GRS1_norm = 100 * ecdf_grs1(T1D_GRS1),
               T1D_GRS2_norm = 100 * ecdf_grs2(T1D_GRS2),
	       AAGRS_norm = 100 * ecdf_aagrs(AAGRS),
	       T1D_GRS2X_norm = 100 * ecdf_grs2x(T1D_GRS2X),
	       T1GRS_norm = 100 * ecdf_t1grs(T1GRS),
	       T2D_GRS_norm = 100 * ecdf_t2d(T2D_GRS),
	       CD_norm = 100 * ecdf_cd(CD)
	       )


sem <- function(x) {
   qt(0.975, df = length(x) - 1) * sd(x) / sqrt(length(x))
   }

df2.db <- df2[df2$donor_id %in% db$ID,]
df2.np <- df2[df2$donor_id %in% np$ID,]


df2.mean <- df2 %>%
               group_by(status) %>%
	       summarize(N=n(),
	        	 T1D_GRS1 = mean(T1D_GRS1_norm),
	                 T1D_GRS2 = mean(T1D_GRS2_norm),
			 AAGRS = mean(AAGRS_norm),
			 T1D_GRS2X = mean(T1D_GRS2X_norm),
			 T1GRS = mean(T1GRS_norm),
			 T2D_GRS = mean(T2D_GRS_norm),
			 CD = mean(CD_norm),
			 T1D_GRS1_sd = sem(T1D_GRS1_norm),
	                 T1D_GRS2_sd = sem(T1D_GRS2_norm),
			 AAGRS_sd = sem(AAGRS_norm),
			 T1D_GRS2X_sd = sem(T1D_GRS2X_norm),
			 T1GRS_sd = sem(T1GRS_norm),
			 T2D_GRS_sd = sem(T2D_GRS_norm),
			 CD_sd = sem(CD_norm))

df3.mean <- df2.mean %>%
           mutate(group = case_when(
	        status == "AAb- ND" ~ "AAb- ND",
		status == "AAb- FDR" ~ "AAb- 1DR",
		status == "AAb- SDR" ~ "AAb- 2DR",
		status == "AAb- High HbA1c (>=5.7)" ~ "AAb- High HbA1c",
		status == "1AAb+" ~ "sAAb+",
		status == ">=2AAb+" ~ "mAAb+",
		status == "T1D" ~ "T1D",
		status == "T2D" ~ "T2D",
                TRUE ~ "Other"))

df3.mean$group <- factor(df3.mean$group, c("AAb- ND", "AAb- 1DR", "AAb- 2DR",
                                           "AAb- High HbA1c", "sAAb+", "mAAb+",
                                           "T1D","T2D","Other"))




#lcols <- c("#000000","#E69F00","#0072B2","#D55D00","#009E73","#999999","#CC7AA7","#56B4E9","#CCCCCC")
lcols <- c("#000000","#E69F00","#0072B2","#D55D00","#009E73","#999999","#CC7AA7","#56B4E9")

df3.mean2 <- df3.mean[,c("group","T1D_GRS1","T1D_GRS2","AAGRS","T1D_GRS2X","T1GRS","T2D_GRS","CD")]

names(df3.mean2) <- c("Status","T1D-GRS1","T1D-GRS2","T1D-AA-GRS","T1D-GRS2X","T1GRS","T2D-GRS","CD-GRS")

radar.plt <- ggradar(plot.data = df3.mean2,
                     values.radar = c("0","50","100"),
		     grid.min = 0,
		     grid.mid = 50,
		     grid.max = 100,
		     axis.label.size = 6,
		     grid.label.size = 6,
		     group.line.width = 1.5,
		     group.point.size = 3,
		     base.size = 8,
		     background.circle.colour = "white",
		     group.colours = lcols)



pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_GRS_spiderplot_7_GRSs_all.pdf", width=12, height=8)
print(radar.plt)
dev.off()




# T1D-GRSX vs T2D-GRS



plt.2d <- ggplot(df3.mean, aes(x=T1D_GRS2X, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1D_GRS2X - T1D_GRS2X_sd, xmax=T1D_GRS2X + T1D_GRS2X_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1D_GRS2X, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1D-GRS2X (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1DGRS2X_vs_T2DGRS_all.pdf")
print(plt.2d)
dev.off()



plt.2da <- ggplot(df3.mean, aes(x=T1GRS, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1GRS - T1GRS_sd, xmax=T1GRS + T1GRS_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1GRS, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1GRS (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1GRS_vs_T2DGRS_all.pdf")
print(plt.2da)
dev.off()

##############################################################################################################


df2.mean.db <- df2.db %>%
               group_by(status) %>%
	       summarize(T1D_GRS1 = mean(T1D_GRS1_norm),
	                 T1D_GRS2 = mean(T1D_GRS2_norm),
			 AAGRS = mean(AAGRS_norm),
			 T1D_GRS2X = mean(T1D_GRS2X_norm),
			 T1GRS = mean(T1GRS_norm),
			 T2D_GRS = mean(T2D_GRS_norm),
			 CD = mean(CD_norm),
			 T1D_GRS1_sd = sem(T1D_GRS1_norm),
	                 T1D_GRS2_sd = sem(T1D_GRS2_norm),
			 AAGRS_sd = sem(AAGRS_norm),
			 T1D_GRS2X_sd = sem(T1D_GRS2X_norm),
			 T1GRS_sd = sem(T1GRS_norm),
			 T2D_GRS_sd = sem(T2D_GRS_norm),
			 CD_sd = sem(CD_norm))

df3.mean.db <- df2.mean.db %>%
           mutate(group = case_when(
	        status == "AAb- ND" ~ "AAb- ND",
		status == "AAb- FDR" ~ "AAb- 1DR",
		status == "AAb- SDR" ~ "AAb- 2DR",
		status == "AAb- High HbA1c (>=5.7)" ~ "AAb- High HbA1c",
		status == "1AAb+" ~ "sAAb+",
		status == ">=2AAb+" ~ "mAAb+",
		status == "T1D" ~ "T1D",
		status == "T2D" ~ "T2D",
                TRUE ~ "Other"))

df3.mean.db$group <- factor(df3.mean.db$group, c("AAb- ND", "AAb- 1DR", "AAb- 2DR",
                                           "AAb- High HbA1c", "sAAb+", "mAAb+",
                                           "T1D","T2D","Other"))




#lcols <- c("#000000","#E69F00","#0072B2","#D55D00","#009E73","#999999","#CC7AA7","#56B4E9","#CCCCCC")
lcols <- c("#000000","#E69F00","#0072B2","#D55D00","#009E73","#999999","#CC7AA7","#56B4E9")

df3.mean2.db <- df3.mean.db[,c("group","T1D_GRS1","T1D_GRS2","AAGRS","T1D_GRS2X","T1GRS","T2D_GRS","CD")]

names(df3.mean2.db) <- c("Status","T1D-GRS1","T1D-GRS2","T1D-AA-GRS","T1D-GRS2X","T1GRS","T2D-GRS","CD-GRS")

radar.plt <- ggradar(plot.data = df3.mean2.db,
                     values.radar = c("0","50","100"),
		     grid.min = 0,
		     grid.mid = 50,
		     grid.max = 100,
		     axis.label.size = 6,
		     grid.label.size = 6,
		     group.line.width = 1.5,
		     group.point.size = 3,
		     base.size = 8,
		     background.circle.colour = "white",
		     group.colours = lcols)



pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_GRS_spiderplot_7_GRSs_DiaBank.pdf", width=12, height=8)
print(radar.plt)
dev.off()




# T1D-GRSX vs T2D-GRS



plt.2d <- ggplot(df3.mean.db, aes(x=T1D_GRS2X, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1D_GRS2X - T1D_GRS2X_sd, xmax=T1D_GRS2X + T1D_GRS2X_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1D_GRS2X, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1D-GRS2X (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1DGRS2X_vs_T2DGRS_DiaBank.pdf")
print(plt.2d)
dev.off()



plt.2da <- ggplot(df3.mean.db, aes(x=T1GRS, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1GRS - T1GRS_sd, xmax=T1GRS + T1GRS_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1GRS, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1GRS (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1GRS_vs_T2DGRS_DiaBank.pdf")
print(plt.2da)
dev.off()

##############################################################################################################


df2.mean.np <- df2.np %>%
               group_by(status) %>%
	       summarize(T1D_GRS1 = mean(T1D_GRS1_norm),
	                 T1D_GRS2 = mean(T1D_GRS2_norm),
			 AAGRS = mean(AAGRS_norm),
			 T1D_GRS2X = mean(T1D_GRS2X_norm),
			 T1GRS = mean(T1GRS_norm),
			 T2D_GRS = mean(T2D_GRS_norm),
			 CD = mean(CD_norm),
			 T1D_GRS1_sd = sd(T1D_GRS1_norm),
	                 T1D_GRS2_sd = sd(T1D_GRS2_norm),
			 AAGRS_sd = sd(AAGRS_norm),
			 T1D_GRS2X_sd = sd(T1D_GRS2X_norm),
			 T1GRS_sd = sd(T1GRS_norm),
			 T2D_GRS_sd = sd(T2D_GRS_norm),
			 CD_sd = sd(CD_norm))

df3.mean.np <- df2.mean.np %>%
           mutate(group = case_when(
	        status == "AAb- ND" ~ "AAb- ND",
		status == "AAb- FDR" ~ "AAb- 1DR",
		status == "AAb- SDR" ~ "AAb- 2DR",
		status == "AAb- High HbA1c (>=5.7)" ~ "AAb- High HbA1c",
		status == "1AAb+" ~ "sAAb+",
		status == ">=2AAb+" ~ "mAAb+",
		status == "T1D" ~ "T1D",
		status == "T2D" ~ "T2D",
                TRUE ~ "Other"))

df3.mean.np$group <- factor(df3.mean.np$group, c("AAb- ND", "AAb- 1DR", "AAb- 2DR",
                                           "AAb- High HbA1c", "sAAb+", "mAAb+",
                                           "T1D","T2D","Other"))




#lcols <- c("#000000","#E69F00","#0072B2","#D55D00","#009E73","#999999","#CC7AA7","#56B4E9")
lcols <- c("#000000","#009E73","#999999","#CC7AA7","#56B4E9")

df3.mean2.np <- df3.mean.np[,c("group","T1D_GRS1","T1D_GRS2","AAGRS","T1D_GRS2X","T1GRS","T2D_GRS","CD")]

names(df3.mean2.np) <- c("Status","T1D-GRS1","T1D-GRS2","T1D-AA-GRS","T1D-GRS2X","T1GRS","T2D-GRS","CD-GRS")

radar.plt <- ggradar(plot.data = df3.mean2.np,
                     values.radar = c("0","50","100"),
		     grid.min = 0,
		     grid.mid = 50,
		     grid.max = 100,
		     axis.label.size = 6,
		     grid.label.size = 6,
		     group.line.width = 1.5,
		     group.point.size = 3,
		     base.size = 8,
		     background.circle.colour = "white",
		     group.colours = lcols)



pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_GRS_spiderplot_7_GRSs_nPOD.pdf", width=12, height=8)
print(radar.plt)
dev.off()




# T1D-GRSX vs T2D-GRS



plt.2d <- ggplot(df3.mean.np, aes(x=T1D_GRS2X, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1D_GRS2X - T1D_GRS2X_sd, xmax=T1D_GRS2X + T1D_GRS2X_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1D_GRS2X, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1D-GRS2X (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1DGRS2X_vs_T2DGRS_nPOD.pdf")
print(plt.2d)
dev.off()



plt.2da <- ggplot(df3.mean.np, aes(x=T1GRS, y=T2D_GRS, color=group)) +
	  geom_hline(yintercept=50, linetype="dashed") + geom_vline(xintercept=50, linetype="dashed") +
          geom_errorbar(aes(y=T2D_GRS, xmin = T1GRS - T1GRS_sd, xmax=T1GRS + T1GRS_sd), width=0, orientation="y", linewidth=1) +
	  geom_errorbar(aes(x=T1GRS, ymin = T2D_GRS - T2D_GRS_sd, ymax=T2D_GRS + T2D_GRS_sd), width=0, orientation="x", linewidth=1) +
	  geom_point(size=4) + scale_color_manual(values = lcols) +
	  labs(x="T1GRS (percentile)", y="T2D-PRS (percentile)") + theme_minimal() + theme(text=element_text(size=14))
	  
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_T1GRS_vs_T2DGRS_nPOD.pdf")
print(plt.2da)
dev.off()

##############################################################################################################














#######################################################################################################################




### plot T1D vs ND for GRS2, GRS2X, T1GRS (raw, normed)

pheno <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/phenotypes_with_subancestry.txt")

df2$IND_ID <- paste0(df2$sample_id, "_", df2$sample_id)

df2.pheno <- merge(df2, pheno, by="IND_ID", all.x=T)

df2.pheno <- df2.pheno[,c("IND_ID","sample_id","T1D_GRS1","AAGRS","T1D_GRS2",
                          "T2D_GRS","T1GRS","T1D_GRS2X","CD","status","T1D_GRS1_norm",
			  "T1D_GRS2_norm","AAGRS_norm","T1D_GRS2X_norm","T1GRS_norm",
			  "T2D_GRS_norm","CD_norm","status","inferred_ancestry")]

df2.meta <- df2.pheno[,c("IND_ID","sample_id","status","inferred_ancestry")]

df2.raw <- df2.pheno[,c("IND_ID","sample_id","T1D_GRS1","AAGRS","T1D_GRS2",
                          "T2D_GRS","T1GRS","T1D_GRS2X","CD")]
			  
df2.norm <- df2.pheno[,c("IND_ID","sample_id","T1D_GRS1_norm",
			  "T1D_GRS2_norm","AAGRS_norm","T1D_GRS2X_norm","T1GRS_norm",
			  "T2D_GRS_norm","CD_norm")]

df2.raw.long <- df2.raw %>% pivot_longer(cols = c("T1D_GRS1","AAGRS","T1D_GRS2",
                          "T2D_GRS","T1GRS","T1D_GRS2X","CD"),
			                 names_to="GRS",
					 values_to = "score")
df2.norm.long <- df2.norm %>% pivot_longer(cols = c("T1D_GRS1_norm","AAGRS_norm","T1D_GRS2_norm",
                          "T2D_GRS_norm","T1GRS_norm","T1D_GRS2X_norm","CD_norm"),
			                 names_to="GRS",
					 values_to = "score")

df.raw.long2 <- merge(df2.raw.long, df2.meta, by=c("IND_ID","sample_id"))
df.norm.long2 <- merge(df2.norm.long, df2.meta, by=c("IND_ID","sample_id"))

df.raw.long2 <- df.raw.long2[df.raw.long2$status %in% c("AAb- ND","T1D"),]
df.norm.long2 <- df.norm.long2[df.norm.long2$status %in% c("AAb- ND","T1D"),]


library(ggplot2)
library(ggpubr)
library(rstatix)

plot_boxplot_grs <- function(df, grs) {
      df2 <- df[df$GRS == grs,]
      df2 <- df2[df2$inferred_ancestry %in% c("EUR","AFR","AMR"),]
      stat_within_ancestry <- df2 %>%
                              group_by(inferred_ancestry) %>%
  		              t_test(score ~ status) %>%
			      add_significance() %>%
			      add_xy_position(x = "inferred_ancestry", dodge = 0.8)
      stat_across_cases <- df2 %>%
                         filter(status=="T1D") %>%
			 t_test(score ~ inferred_ancestry) %>%
			 add_significance() %>%
			 add_xy_position(x="inferred_ancestry", step.increase = 0.15)

     bp <- ggboxplot(df2, x="status", y="score", fill="status", palette="jco", facet.by="inferred_ancestry") +
           stat_compare_means(method = "kruskal.test", label.y=max(df2$score) * 0.95)

      bp
}

plot.list <- list()
plot.list[["GRS1_raw"]] <- plot_boxplot_grs(df.raw.long2, "T1D_GRS1")
plot.list[["GRS1_norm"]] <- plot_boxplot_grs(df.norm.long2, "T1D_GRS1_norm")

plot.list[["AAGRS_raw"]] <- plot_boxplot_grs(df.raw.long2, "AAGRS")
plot.list[["AAGRS_norm"]] <- plot_boxplot_grs(df.norm.long2, "AAGRS_norm")

plot.list[["GRS2_raw"]] <- plot_boxplot_grs(df.raw.long2, "T1D_GRS2")
plot.list[["GRS2_norm"]] <- plot_boxplot_grs(df.norm.long2, "T1D_GRS2_norm")

plot.list[["GRS2X_raw"]] <- plot_boxplot_grs(df.raw.long2, "T1D_GRS2X")
plot.list[["GRS2X_norm"]] <- plot_boxplot_grs(df.norm.long2, "T1D_GRS2X_norm")

plot.list[["T1GRS_raw"]] <- plot_boxplot_grs(df.raw.long2, "T1GRS")
plot.list[["T1GRS_norm"]] <- plot_boxplot_grs(df.norm.long2, "T1GRS_norm")

plot.list[["T2D_raw"]] <- plot_boxplot_grs(df.raw.long2, "T2D_GRS")
plot.list[["T2D_norm"]] <- plot_boxplot_grs(df.norm.long2, "T2D_GRS_norm")

plot.list[["CD_raw"]] <- plot_boxplot_grs(df.raw.long2, "CD")
plot.list[["CD_norm"]] <- plot_boxplot_grs(df.norm.long2, "CD_norm")




pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS1_raw.pdf")
print(plot.list[["GRS1_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS2_raw.pdf")
print(plot.list[["GRS2_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_AAGRS_raw.pdf")
print(plot.list[["AAGRS_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS2X_raw.pdf")
print(plot.list[["GRS2X_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_T1GRS_raw.pdf")
print(plot.list[["T1GRS_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_T2D_raw.pdf")
print(plot.list[["T2D_raw"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_CD_raw.pdf")
print(plot.list[["CD_raw"]])
dev.off()

pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS1_norm.pdf")
print(plot.list[["GRS1_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS2_norm.pdf")
print(plot.list[["GRS2_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_AAGRS_norm.pdf")
print(plot.list[["AAGRS_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_GRS2X_norm.pdf")
print(plot.list[["GRS2X_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_T1GRS_norm.pdf")
print(plot.list[["T1GRS_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_T2D_norm.pdf")
print(plot.list[["T2D_norm"]])
dev.off()
pdf("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/GRS_boxplots_CD_norm.pdf")
print(plot.list[["CD_norm"]])
dev.off()


library(ggplot2)
library(emmeans)
library(ggsignif)


plot_grs <- function(df, grs, grs.label, min.y, step) {
    df2 <- df[df$inferred_ancestry %in% c("EUR","AFR","AMR"),]
    df2$status_anc <- paste0(df2$inferred_ancestry, " ", df2$status)
    df2a <- df2[df2$GRS == grs,]

    df2a$status_anc <- factor(df2a$status_anc, levels=c("EUR T1D","EUR AAb- ND","AFR T1D","AFR AAb- ND","AMR T1D","AMR AAb- ND"))
    df2a$inferred_ancestry <- factor(df2a$inferred_ancestry, levels = c("EUR","AFR","AMR"))

    posthoc <- df2a %>%
	   dunn_test(score ~ status_anc, p.adjust.method="fdr", effect.size=T) %>%
	   p_format(p.col = "p.adj", digits=2, accuracy=0.0001, leading.zero=T, new.col=T) %>%
	   add_significance()

    posthoc2 <- posthoc[posthoc$group1 == "EUR T1D" &  posthoc$group2 == "EUR AAb- ND" |
	            posthoc$group1 == "AFR T1D" &  posthoc$group2 == "AFR AAb- ND" |
		    posthoc$group1 == "AMR T1D" &  posthoc$group2 == "AMR AAb- ND" |
		    posthoc$group1 == "EUR T1D" &  posthoc$group2 == "AFR T1D" |
	            posthoc$group1 == "EUR T1D" &  posthoc$group2 == "AMR T1D" |
		    posthoc$group1 == "AFR T1D" &  posthoc$group2 == "AMR T1D", ]

    posthoc2 <- posthoc2 %>% add_xy_position(x="status_anc", step.increase=step)
    #min.y <- min(posthoc2$y.position)

    posthoc2$y.position <- ifelse(posthoc2$group1 == "EUR T1D" &  posthoc2$group2 == "EUR AAb- ND", min.y, posthoc2$y.position)
    posthoc2$y.position <- ifelse(posthoc2$group1 == "AFR T1D" &  posthoc2$group2 == "AFR AAb- ND", min.y, posthoc2$y.position)
    posthoc2$y.position <- ifelse(posthoc2$group1 == "AMR T1D" &  posthoc2$group2 == "AMR AAb- ND", min.y, posthoc2$y.position)
    posthoc2$y.position <- ifelse(posthoc2$group1 == "EUR T1D" &  posthoc2$group2 == "AFR T1D", min.y + step, posthoc2$y.position)
    posthoc2$y.position <- ifelse(posthoc2$group1 == "EUR T1D" &  posthoc2$group2 == "AMR T1D", min.y + step*2 , posthoc2$y.position)
    posthoc2$y.position <- ifelse(posthoc2$group1 == "AFR T1D" &  posthoc2$group2 == "AMR T1D", min.y + step, posthoc2$y.position)

  
  
    pltX <- ggplot(df2a, aes(x=status_anc, y=score, fill=inferred_ancestry)) +
        geom_boxplot(outlier.color=NULL) + theme_minimal(base_size=14) +
	labs(x="Clincal status", y=grs.label) +
	scale_x_discrete(labels = c("T1D","AAb- ND","T1D","AAb- ND","T1D","AAb- ND")) +
        scale_fill_manual(values = c("#186BF0","#F73B3B","#FFBF00")) +
        stat_pvalue_manual(posthoc2, label="p.adj.format", size=4) +
	coord_cartesian(clip="off")

    pltX
}


b.plots <- list()
b.plots[["T1D_GRS1"]] <- plot_grs(df.raw.long2, "T1D_GRS1", "T1D-GRS1", 0.35, 0.05)
b.plots[["T1D_GRS2"]] <- plot_grs(df.raw.long2, "T1D_GRS2", "T1D-GRS2", 21, 2.5)
b.plots[["T1D_GRS2X"]] <- plot_grs(df.raw.long2, "T1D_GRS2X", "T1D-GRS2X", 21, 2.5)
b.plots[["T1D_AAGRS"]] <- plot_grs(df.raw.long2, "AAGRS", "T1D-AA-GRS", 13.5, 1.5)
b.plots[["T1GRS"]] <- plot_grs(df.raw.long2, "T1GRS", "T1GRS", 1.1, 0.2)
b.plots[["T2D_GRS"]] <- plot_grs(df.raw.long2, "T2D_GRS", "T2D-PRS", 23.5, 0.6)
b.plots[["CD_GRS"]] <- plot_grs(df.raw.long2, "CD", "CD-PRS", 10, 1.5)


pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1D_GRS1_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T1D_GRS1"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1D_GRS2_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T1D_GRS2"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1D_GRS2X_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T1D_GRS2X"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1D_AAGRS_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T1D_AAGRS"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1GRS_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T1GRS"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T2D_GRS_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["T2D_GRS"]])
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/CD_GRS_T1D_vs_ND_EUR_AFR_AMR.pdf")
print(b.plots[["CD_GRS"]])
dev.off()
