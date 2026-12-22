library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)


scores <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/figure_output/T1GRS_DiaBank/T1GRS_DiaBank_ONLY__feature_complexity_by_subject.csv")
#meta <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS//demographics_design_file.txt")
meta <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/demographics_design_file.txt")

meta$sample_id <- ifelse(meta$sample_id == "5000", "nPOD-5000", meta$sample_id)
meta$sample_id <- ifelse(meta$sample_id == "5000-Diabank", "5000", meta$sample_id)
meta$sample_id <- ifelse(meta$sample_id == "903985", "3985", meta$sample_id)

scores2 <- merge(scores, meta, by.x="donorID", by.y="sample_id", all.x=T)


scores2$status <- paste0(scores2$repository, "|", scores2$clinical_status_for_plots)

scores2$status <- factor(scores2$status,
                         levels=c("DiaBank|AAb- ND","nPOD|AAb- ND",
			          "DiaBank|AAb- High HbA1c","nPOD|AAb- High HbA1c",
				  "DiaBank|AAb- 1DR","DiaBank|AAb- 2DR",
				  "DiaBank|sAAb+","nPOD|sAAb+",
				  "DiaBank|mAAb+","nPOD|mAAb+",
				  "DiaBank|T1D","nPOD|T1D",
				  "DiaBank|T2D","nPOD|T2D"))




#scores2$status <- factor(scores2$clinical_status_for_plots, levels=c("AAb- ND","AAb- High HbA1c","AAb- 1DR", "AAb- 2DR" ,"sAAb+","mAAb+","T1D", "T2D"))


library(rstatix)
posthoc <- scores2 %>%
               dunn_test(complexity_score ~ status, p.adjust.method="fdr", effect.size=T) %>%
	       p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
	       add_significance()  %>% add_xy_position(x="status", step.increase = 1)


plt <- ggplot(scores2, aes(x=status, y=complexity_score)) + geom_boxplot()+ theme_minimal() +
       labs( x="Status", y="Complexity score") + theme_minimal(base_size=16)
       ##+  stat_pvalue_manual(posthoc, label = "p.adj.format", size = 4.5)

              
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/complexity_score_by_status_by_repo.pdf")
print(plt)
dev.off()

posthoc_flat <- data.frame(lapply(posthoc, as.character), stringsAsFactors=FALSE)

write.table(posthoc_flat, "/blue/brusko/jrbnewman/DiaBank_GWAS/complexity_score_dunn_test_results_by_repo.csv",
            sep="\t", row.names=F)
	   



t1grs <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/figure_output/T1GRS_DiaBank/T1GRS_DiaBank_ONLY__T1GRS_scores_and_probabilities.csv")


t1grs2 <- merge(t1grs, meta, by.x="ID", by.y="sample_id", all.x=T)

t1grs2$status <- paste0(scores2$repository, "|", scores2$clinical_status_for_plots)
t1grs2$status <- factor(t1grs2$status, levels=c("DiaBank|AAb- ND","nPOD|AAb- ND",
			          "DiaBank|AAb- High HbA1c","nPOD|AAb- High HbA1c",
				  "DiaBank|AAb- 1DR","DiaBank|AAb- 2DR",
				  "DiaBank|sAAb+","nPOD|sAAb+",
				  "DiaBank|mAAb+","nPOD|mAAb+",
				  "DiaBank|T1D","nPOD|T1D",
				  "DiaBank|T2D","nPOD|T2D"))

#t1grs2$status <- factor(scores2$clinical_status_for_plots, levels=c("AAb- ND","AAb- High HbA1c","AAb- 1DR", "AAb- 2DR" ,"sAAb+","mAAb+","T1D", "T2D"))
#t1grs2$status <- factor(t1grs2$status, levels=c("AAb- ND","AAb- High HbA1c","AAb- 1DR", "AAb- 2DR" ,"sAAb+","mAAb+","T1D", "T2D"))

long <- t1grs2 %>% pivot_longer(cols = c("T1GRS_ALL","T1GRS_MHC","T1GRS_nonMHC"),
                                names_to = "T1GRS_component",
				values_to = "score")


long.all <- long[long$T1GRS_component == "T1GRS_ALL",]
long.hla <- long[long$T1GRS_component == "T1GRS_MHC",]
long.non <- long[long$T1GRS_component == "T1GRS_nonMHC",]


posthoc.all <- long.all %>% dunn_test(score ~ status, p.adjust.method="fdr", effect.size=T) %>%
	       p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
	       add_significance()  %>% add_xy_position(x="status", step.increase = 2)

posthoc.hla <- long.hla %>% dunn_test(score ~ status, p.adjust.method="fdr", effect.size=T) %>%
	       p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
	       add_significance()  %>% add_xy_position(x="status", step.increase = 2)

posthoc.non <- long.non %>% dunn_test(score ~ status,  p.adjust.method="fdr", effect.size=T) %>%
	       p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
	       add_significance()  %>% add_xy_position(x="status", step.increase = 2)

plt.all <- ggplot(long.all, aes(x=status, y=score)) + geom_boxplot() + theme_minimal(base_size=16) +
           labs(x="Clinical group", y = "T1GRS score") +
  	   theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) 
#	   stat_pvalue_manual(posthoc.all, label = "p.adj.format", size = 4.5)
plt.hla <- ggplot(long.hla, aes(x=status, y=score)) + geom_boxplot() + theme_minimal(base_size=16) +
           labs(x="Clinical group", y = "T1GRS score") +
  	   theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) 
	   #stat_pvalue_manual(posthoc.hla, label = "p.adj.format", size = 4.5)
plt.non <- ggplot(long.non, aes(x=status, y=score)) + geom_boxplot() + theme_minimal(base_size=16) +
           labs(x="Clinical group", y = "T1GRS score") +
  	   theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
	   #+   #stat_pvalue_manual(posthoc.non, label = "p.adj.format", size = 4.5)

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1GRS_score_by_status_ALL_by_repo.pdf")
print(plt.all)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1GRS_score_by_status_nonHLA_by_repo.pdf")
print(plt.non)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/T1GRS_score_by_status_HLA_by_repo.pdf")
print(plt.hla)
dev.off()

posthoc.all_flat <- data.frame(lapply(posthoc.all, as.character), stringsAsFactors = FALSE)
posthoc.hla_flat <- data.frame(lapply(posthoc.hla, as.character), stringsAsFactors = FALSE)
posthoc.non_flat <- data.frame(lapply(posthoc.non, as.character), stringsAsFactors = FALSE)


write.table(posthoc.all_flat, "/blue/brusko/jrbnewman/DiaBank_GWAS/t1grs_all_score_dunn_test_results_by_repo.csv",
            sep="\t", row.names=F)
write.table(posthoc.hla_flat, "/blue/brusko/jrbnewman/DiaBank_GWAS/t1grs_HLA_score_dunn_test_results_by_repo.csv",
            sep="\t", row.names=F)
write.table(posthoc.non_flat, "/blue/brusko/jrbnewman/DiaBank_GWAS/t1grs_nonHLA_score_dunn_test_results_by_repo.csv",
            sep="\t", row.names=F)

