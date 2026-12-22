
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)
library(ggpubr)


chip2.anc <-  data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/text_output/all_inferred_ancestry.txt")
np.1rep <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all.txt")
np.1rep$IID <- paste0(np.1rep$ID,"_",np.1rep$ID)
names(chip2.anc) <- c("batch","V0","Assigned_Superpopulation.code","V1","V2","V3","V4","V5")
chip2.anc$IID <- paste0(chip2.anc$V0,"_",chip2.anc$V0)

npod1.anc2 <- chip2.anc[chip2.anc$IID %in% np.1rep$IID,]


inferred <- npod1.anc2[,c("V0","Assigned_Superpopulation.code")]
names(inferred) <- c("nPOD_id","inferred_population")




indata <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/hla_data.txt")
meta <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/demographics_design_file.txt")

sum1 <- indata %>%
group_by(nPOD_id) %>%
summarise(total_acc = sum(sum_probs, na.rm = TRUE),
		    n_loci = n())

sum1$accuracy <- sum1$total_acc / (2 * sum1$n_loci) * 100

sum2 <- merge(sum1, meta, by.x="nPOD_id", by.y="sample_id")
sum2 <- merge(sum2, inferred, by="nPOD_id", all.x=T)



sum2$clinical_status_expanded <- factor(sum2$clinical_status_expanded, levels = c("AAb- ND","AAb- High HbA1c","AAb- 1DR","AAb- 1DR High HbA1c","AAb- 2DR","AAb- 2DR High HbA1c",
			      	 				       	      	  "sAAb+","sAAb+ 1DR","sAAb+ 1DR High HbA1c","sAAb+ High HbA1c",
										  "mAAb+","mAAb+ 1DR","mAAb+ 1DR High HbA1c","mAAb+ 2DR","mAAb+ High HbA1c",
										  "T1D","T2D","Monogenic Diabetes","Gestational Diabetes",
										  "Cystic Fibrosis","Gastric Bypass","Transplant","Other - Diabetes"))

sum2$clinical_status_for_plots <- factor(sum2$clinical_status_for_plots, levels = c("AAb- ND","AAb- High HbA1c","AAb- 1DR","AAb- 2DR","sAAb+","mAAb+","T1D","T2D",
                                                                                    "Monogenic Diabetes","Gestational Diabetes","Cystic Fibrosis","Gastric Bypass",
										    "Transplant","Other - Diabetes","Other - No Diabetes"))
										    



sum2$reported_ancestry <- factor(sum2$reported_ancestry,
				 levels = c("American Indian/Alaskan Native","Asian","Black/African American",
                             "Hispanic/Latinx","Native Hawaiian/Other Pacific Islander",
                             "White/Caucasian","Multiracial","Unknown/Not Reported"))


posthoc.status <- sum2 %>%
dunn_test(accuracy ~ clinical_status_for_plots, ref.group = "AAb- ND", p.adjust.method="fdr", effect.size=T) %>%
p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero = T, new.col = T) %>%
add_significance() %>% add_xy_position(x="clinical_status_for_plots", step.increase=1)

posthoc.status2 <- sum2 %>%
dunn_test(accuracy ~ clinical_status_expanded, ref.group = "AAb- ND", p.adjust.method="fdr", effect.size=T) %>%
p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero = T, new.col = T) %>%
add_significance() %>% add_xy_position(x="clinical_status_expanded", step.increase=1)

posthoc.infer <- sum2 %>%
dunn_test(accuracy ~ inferred_population, ref.group = "EUR", p.adjust.method="fdr", effect.size=T) %>%
p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero = T, new.col = T) %>%
add_significance() %>% add_xy_position(x="inferred_population", step.increase=1)

posthoc.report <- sum2 %>%
dunn_test(accuracy ~ reported_ancestry, ref.group = "White/Caucasian", p.adjust.method="fdr", effect.size=T) %>%
p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero = T, new.col = T) %>%
add_significance() %>% add_xy_position(x="reported_ancestry", step.increase=0.5)


 plt.donor <- ggplot2::ggplot(sum2, aes(x="nPOD WES", y=accuracy)) +
                 geom_boxplot(outliers=FALSE) +  theme_minimal (base_size=16) +
                 ylab("Sample imputation accuracy (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) + ylim(50,NA) +
  coord_cartesian(clip = "off") 
                 
    plt.status <- ggplot2::ggplot(sum2, aes(x=clinical_status_for_plots, y=accuracy)) +
                 geom_boxplot(outliers=FALSE) +  theme_minimal (base_size=16) +
                 xlab("Clinical status") + ylab("Sample imputation accuracy (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))  +ylim(50,NA) +
  stat_pvalue_manual(posthoc.status, label = "p.adj.format", size = 4.5) + 
  coord_cartesian(clip = "off")
  
    plt.status2 <- ggplot2::ggplot(sum2, aes(x=clinical_status_expanded, y=accuracy)) +
                 geom_boxplot(outliers=FALSE) +  theme_minimal (base_size=16) +
                 xlab("Clinical status") + ylab("Sample imputation accuracy (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))  +ylim(50,NA) +
  stat_pvalue_manual(posthoc.status2, label = "p.adj.format", size = 4.5) + 
  coord_cartesian(clip = "off")

    plt.infer <- ggplot2::ggplot(sum2, aes(x=inferred_population, y=accuracy)) +
                 geom_boxplot(outliers=FALSE) +  theme_minimal (base_size=16) +
                 xlab("Inferred ancestry") + ylab("Sample imputation accuracy (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))  +ylim(50,NA) +
  stat_pvalue_manual(posthoc.infer, label = "p.adj.format", size = 4.5) + 
  coord_cartesian(clip = "off")

    plt.report <- ggplot2::ggplot(sum2, aes(x=reported_ancestry, y=accuracy)) +
                 geom_boxplot(outliers=FALSE) +  theme_minimal (base_size=16) +
                 xlab("Reported ancestry") + ylab("Sample imputation accuracy (%)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))  +ylim(50,NA) +
  stat_pvalue_manual(posthoc.report, label = "p.adj.format", size = 4.5) + 
coord_cartesian(clip = "off")



pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/HLA_accuracy_donor_all_repo_v2.pdf")
print(plt.donor)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/HLA_accuracy_by_status_all_repo_v2.pdf")
print(plt.status)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/HLA_accuracy_by_extended_status_all_repo_v2.pdf")
print(plt.status2)
dev.off()


pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/HLA_accuracy_by_inferred_ancestry_all_repo_v2.pdf")
print(plt.infer)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/HLA_accuracy_by_reported_ancestry_all_repo_v2.pdf")
print(plt.report)
dev.off()

sum2 %>% summarise(median = median(accuracy, na.rm = TRUE), mean=mean(accuracy, na.rm=TRUE), q1=quantile(accuracy, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))
sum2 %>% group_by(clinical_status_expanded) %>%  summarise(median = median(accuracy, na.rm = TRUE), q1=quantile(accuracy, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))
sum2 %>% group_by(clinical_status_for_plots) %>%  summarise(median = median(accuracy, na.rm = TRUE), q1=quantile(accuracy, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))
sum2 %>% group_by(inferred_population) %>%  summarise(median = median(accuracy, na.rm = TRUE), q1=quantile(accuracy, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))
sum2 %>% group_by(reported_ancestry) %>%  summarise(median = median(accuracy, na.rm = TRUE), q1=quantile(accuracy, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))


roz <- "median     mean       q1       q3
1 93.19375 88.70628 86.12813 99.78813
# A tibble: 14 × 4
   clinical_status_expanded median    q1    q3
   <fct>                     <dbl> <dbl> <dbl>
 1 AAb- ND                    90.0  81.2  99.6
 2 AAb- High HbA1c            88.6  84.3  94.3
 3 sAAb+                      90.3  87.5  99.2
 4 sAAb+ High HbA1c           87.3  81.1 100.0
 5 mAAb+                      97.9  91.7  99.3
 6 mAAb+ High HbA1c           99.6  93.7 100.0
 7 T1D                        98.7  87.4  99.9
 8 T2D                        96.6  90.1  99.9
 9 Monogenic Diabetes         95.7  90.7  99.8
10 Gestational Diabetes       79.6  77.4  84.7
11 Cystic Fibrosis            99.9  89.1  99.9
12 Gastric Bypass             96.8  96.1  97.4
13 Transplant                 79.9  60.0  94.8
14 Other - Diabetes           96.2  87.4 100.0
# A tibble: 13 × 4
   clinical_status_for_plots median    q1    q3
   <fct>                      <dbl> <dbl> <dbl>
 1 AAb- ND                     90.0  81.2  99.6
 2 AAb- High HbA1c             88.6  84.3  94.3
 3 sAAb+                       90.3  86.7  99.4
 4 mAAb+                       98.6  93.7 100.0
 5 T1D                         98.7  87.4  99.9
 6 T2D                         96.6  90.1  99.9
 7 Monogenic Diabetes          95.7  90.7  99.8
 8 Gestational Diabetes        79.6  77.4  84.7
 9 Cystic Fibrosis             99.9  89.1  99.9
10 Gastric Bypass              96.8  96.1  97.4
11 Transplant                  79.9  60.0  94.8
12 Other - Diabetes            96.2  87.4 100.0
13 Other - No Diabetes         93.2  80.0  93.6
# A tibble: 5 × 4
  inferred_population median    q1    q3
  <chr>                <dbl> <dbl> <dbl>
1 AFR                   86.4  74.0  91.1
2 AMR                   81.1  73.2  92.7
3 EAS                   75.0  74.6  87.4
4 EUR                   95.6  87.5  99.9
5 SAS                   91.7  86.9  91.7
# A tibble: 7 × 4
  reported_ancestry              median    q1    q3
  <fct>                           <dbl> <dbl> <dbl>
1 American Indian/Alaskan Native   70.0   0    74.8
2 Asian                            79.9  74.8  91.7
3 Black/African American           87.0  75.0  93.0
4 Hispanic/Latinx                  89.1  79.9  94.3
5 White/Caucasian                  97.7  87.5  99.9
6 Multiracial                      74.6  74.6  80.8
7 Unknown/Not Reported             86.1  86.1  86.1
"

print(roz)
