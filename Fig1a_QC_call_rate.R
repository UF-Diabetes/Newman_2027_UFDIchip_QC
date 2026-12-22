
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)

df <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/qc_call_rate_by_repo.txt")

db1 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_all.txt")
db2 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_one_rep.txt")
db3 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_perfect_rep.txt")
db4 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_no_rep.txt")
np1 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all.txt")
np2 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_one_rep.txt")
np3 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all_no_wes1.txt")
np4 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_one_rep_no_wes1.txt")

samples1 <- rbind(db1, np1)
samples2 <- rbind(db2, np2)
samples3 <- rbind(db3, np2)
samples4 <- rbind(db4, np2)
samples5 <- rbind(db1, np3)
samples6 <- rbind(db2, np4)
samples7 <- rbind(db3, np4)
samples8 <- rbind(db4, np4)

df$Repository <- factor(df$Repository, levels=c("DiaBank","nPOD"))

df.1 <- df[df$sampleID %in% samples1$ID,]
df.2 <- df[df$sampleID %in% samples2$ID,]
df.3 <- df[df$sampleID %in% samples3$ID,]
df.4 <- df[df$sampleID %in% samples4$ID,]
df.5 <- df[df$sampleID %in% samples5$ID,]
df.6 <- df[df$sampleID %in% samples6$ID,]
df.7 <- df[df$sampleID %in% samples7$ID,]
df.8 <- df[df$sampleID %in% samples8$ID,]


df.2 %>% wilcox_test(call_rate ~ Repository)


##  .y.       group1  group2    n1    n2 statistic     p
## * <chr>     <chr>   <chr>  <int> <int>     <dbl> <dbl>
## 1 call_rate DiaBank nPOD    5342   738  2032358. 0.171


set.seed(423)

plt1 <- ggplot(df.1, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test", ) +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt2 <- ggplot(df.2, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test", p.format.style="lancet") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt3 <- ggplot(df.3, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt4 <- ggplot(df.4, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt5 <- ggplot(df.5, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt6 <- ggplot(df.6, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt7 <- ggplot(df.7, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

plt8 <- ggplot(df.8, aes(x=Repository, y=call_rate)) +
        geom_violin(width=0.8, alpha=0.5, color="black", fill="#AAAAFF", trim=F) +
	geom_boxplot(width=0.15, color="black", alpha=0.7, outlier.shape=NA) +
	stat_compare_means(comparisons = list(c("DiaBank","nPOD")), label="p.format") +
	stat_compare_means(method="wilcox.test") +
	theme_minimal(base_size=18) +
	labs(title = "QC call rate", y = "Call rate (%)")+ ylim(95,100)

message("Showing QC call rate for all samples (inc all dups)")
df.1 %>%  group_by(Repository) %>%  summarise(median = median(call_rate, na.rm = TRUE), q1=quantile(call_rate, 0.25, na.rm=TRUE),q3=quantile(call_rate, 0.75, na.rm=TRUE))

message("Showing QC call rate for all samples (with 1 representative duplicate)")
df.2 %>%  group_by(Repository) %>%summarise(median = median(call_rate, na.rm = TRUE), q1=quantile(call_rate, 0.25, na.rm=TRUE),q3=quantile(call_rate, 0.75, na.rm=TRUE))

# Showing QC call rate for all samples (inc all dups)
#  Repository median    q1    q3
#  <fct>       <dbl> <dbl> <dbl>
#1 DiaBank      99.5  99.2  99.7
#2 nPOD         99.5  99.1  99.7
#Showing QC call rate for all samples (with 1 representative duplicate)
# A tibble: 2 × 4
#  Repository median    q1    q3
#  <fct>       <dbl> <dbl> <dbl>
#1 DiaBank      99.5  99.2  99.7
#2 nPOD         99.5  99.1  99.8
 




pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_all_v2.pdf")
print(plt1)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_one_rep_only_v2.pdf")
print(plt2)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_perfect_rep_only_v2.pdf")
print(plt3)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_perfect_no_reps_v2.pdf")
print(plt4)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_all_no_WES1_v2.pdf")
print(plt5)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_one_rep_only_no_WES1_v2.pdf")
print(plt6)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_perfect_rep_only_no_WES1_v2.pdf")
print(plt7)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/QC_call_rate_plot_DiaBank_vs_nPOD_perfect_no_reps_no_WES1_v2.pdf")
print(plt8)
dev.off()
