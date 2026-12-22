library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(stringr)
library(readr)
library(rstatix)
library(patchwork)


# read in all comparisons

file.paths <- list.files("/blue/brusko/jrbnewman/DiaBank_GWAS/text_output/nonref_concordance",
                         pattern = "\\.autosome_only.txt$",
			 full.names = TRUE)

snp.list <- list()
indel.list <- list()
for (i in 1:length(file.paths)) {
    snp <- tryCatch({read_lines(file.paths[[i]]) %>% str_subset("^GCsAF")})
    indel <- tryCatch({read_lines(file.paths[[i]]) %>% str_subset("^GCiAF")})
    if (length(snp) > 0) {
        snp.list[[i]] <- read.table(text=snp, sep="\t", header=FALSE, stringsAsFactors=FALSE)
	names(snp.list[[i]]) <- c("variant_type","num","AF","RR_match", "RA_match", "AA_match",
                                                         "RR_mismatch","RA_mismatch","AA_mismatch","dosage_r2","N")
	snp.list[[i]]$ID1 <- strsplit(basename(file.paths[[i]]), ".", fixed=TRUE)[[1]][2]
	snp.list[[i]]$ID2 <- strsplit(basename(file.paths[[i]]), ".", fixed=TRUE)[[1]][3]
	names(snp.list)[[i]] <- basename(file.paths[[i]])
	}
    if (length(indel) > 0) {
        indel.list[[i]] <- read.table(text=indel, sep="\t", header=FALSE, stringsAsFactors=FALSE)
	names(indel.list[[i]]) <- c("variant_type","num","AF","RR_match", "RA_match", "AA_match",
                                                         "RR_mismatch","RA_mismatch","AA_mismatch","dosage_r2","N")
	indel.list[[i]]$ID1 <- strsplit(basename(file.paths[[i]]), ".", fixed=TRUE)[[1]][2]
	indel.list[[i]]$ID2 <- strsplit(basename(file.paths[[i]]), ".", fixed=TRUE)[[1]][3]
	names(indel.list)[[i]] <- basename(file.paths[[i]])
    }
}

snp.all <- bind_rows(snp.list)
indel.all <- bind_rows(indel.list)

var.all <- rbind(snp.all, indel.all)



unique(var.all$AF)

var.all$AF2 <- ifelse(var.all$AF > 0.5, 1 - var.all$AF, var.all$AF)
var.all$MAF <- dplyr::case_when(
    var.all$AF2 == 0.00005  ~ "<0.01%",
    var.all$AF2 == 0.00055  ~ "0.01% - 0.1%",
    var.all$AF2 == 0.00550  ~ "0.1% - 1%",
    var.all$AF2 == 0.03000  ~ "1% - 5%",
    var.all$AF2 == 0.07500  ~ "5% - 10%",
    var.all$AF2 == 0.12500  ~ "10% - 15%",
    var.all$AF2 == 0.17500  ~ "15% - 20%",
    var.all$AF2 == 0.22500  ~ "20% - 25%",
    var.all$AF2 == 0.27500  ~ "25% - 30%",
    var.all$AF2 == 0.32500  ~ "30% - 35%",
    var.all$AF2 == 0.37500  ~ "35% - 40%",
    var.all$AF2 == 0.42500  ~ "40% - 45%",
    var.all$AF2 == 0.47500  ~ "45% - 50%",
    .default = "Unk"
    )
    





var.sum <- var.all %>%
	   summarize(.by = c(ID1, ID2, MAF),
###           summarize(.by = c(ID1, ID2),
		     RR_match = sum(RR_match, na.rm=T),
		     RA_match = sum(RA_match, na.rm=T),
		     AA_match = sum(AA_match, na.rm=T),
		     RR_mismatch = sum(RR_mismatch, na.rm=T),
		     RA_mismatch = sum(RA_mismatch, na.rm=T),
		     AA_mismatch = sum(AA_mismatch, na.rm=T),
		     dosage_r2 = mean(dosage_r2, na.rm=T),
		     N = sum(N, na.rm=T)
		     ) %>%
	   ungroup()

var.sum$NR_concordance = (var.sum$AA_match + var.sum$RA_match) / var.sum$N * 100




dups <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/techrep_pairs_for_concordance_by_repo.txt")

var.dups <- merge(var.sum, dups, by=c("ID1","ID2"))

var.dups2 <-  var.dups %>%
              summarize(.by = c(ID1,ID2,MAF,repository),
###              summarize(.by = c(ID1,ID2,repository),
	                NR_concordance_mean = mean(NR_concordance, na.rm = T),
			N_min = min(N),
			N_max = max(N)) %>%
			ungroup()

var.dups2 <- var.dups2[!(var.dups2$ID1 == "5356_5356" & var.dups2$ID2 == "5359_5359"),]
var.dups2 <- var.dups2[!(var.dups2$ID1 == "4110_4110" & var.dups2$ID2 == "4437_4437"),]

var.dups2$MAF <- factor(var.dups2$MAF, levels=c("<0.01%","0.01% - 0.1%","0.1% - 1%", "1% - 5%",
                                                 "5% - 10%","10% - 15%","15% - 20%" , "20% - 25%",
						 "25% - 30%", "30% - 35%","35% - 40%"  , "40% - 45%" ,  "45% - 50%"))

var.dups2.a <- var.dups2[var.dups2$repository == "DiaBank",]
var.dups2.b <- var.dups2[var.dups2$repository == "nPOD",]




posthoc.a <- var.dups2.a %>% dunn_test(NR_concordance_mean ~ MAF, ref.group = "45% - 50%", p.adjust.method="fdr", effect.size=T) %>%
               p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
               add_significance() %>% filter(p.adj < 0.05) %>% add_xy_position(x="MAF", step.increase = 10)
posthoc.b <- var.dups2.b %>% dunn_test(NR_concordance_mean ~ MAF, ref.group = "45% - 50%", p.adjust.method="fdr", effect.size=T) %>%
               p_format(p.col = "p.adj", digits=4, accuracy=0.0001, leading.zero =T, new.col = T) %>%
               add_significance() %>% filter(p.adj < 0.05) %>% add_xy_position(x="MAF", step.increase = 5)



pltA <- ggplot(var.dups2.a, aes(x=MAF, y=NR_concordance_mean)) +
        geom_boxplot(outlier.colour = NULL) + 
	theme_minimal(base_size=18) +
	labs(x="Repository", y="Non-reference genotype agreement (%)") +
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
         ylim(95,NA) +stat_pvalue_manual(posthoc.a, label = "p.adj.format", size = 4.5) + 
    coord_cartesian(clip = "off")



pltB <- ggplot(var.dups2.b, aes(x=MAF, y=NR_concordance_mean)) +
        geom_boxplot(outlier.colour = NULL) + 
	theme_minimal(base_size=18) +
	labs(x="Repository", y="Non-reference genotype agreement (%)") +
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
         ylim(95,NA) +stat_pvalue_manual(posthoc.b, label = "p.adj.format", size = 4.5) + 
    coord_cartesian(clip = "off")





pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nonref_concordance_by_status_by_repository_MAF_DiaBank.pdf")
print(pltA)
dev.off()
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nonref_concordance_by_status_by_repository_MAF_nPOD.pdf")
print(pltB)
dev.off()



roz <- var.dups2 %>%
  group_by(repository,MAF) %>%
  summarise(
    mean_val = mean(NR_concordance_mean, na.rm = TRUE),
    sd_val   = sd(NR_concordance_mean, na.rm = TRUE)
  )

print(roz, n=26)

   repository MAF          mean_val sd_val
   <chr>      <fct>           <dbl>  <dbl>
 1 DiaBank    <0.01%          100   0     
 2 DiaBank    0.01% - 0.1%     99.9 0.278 
 3 DiaBank    0.1% - 1%       100.0 0.0341
 4 DiaBank    1% - 5%          99.9 0.0469
 5 DiaBank    5% - 10%         99.9 0.0733
 6 DiaBank    10% - 15%        99.9 0.0802
 7 DiaBank    15% - 20%        99.9 0.0892
 8 DiaBank    20% - 25%        99.9 0.0923
 9 DiaBank    25% - 30%        99.9 0.0987
10 DiaBank    30% - 35%        99.9 0.0957
11 DiaBank    35% - 40%        99.9 0.104 
12 DiaBank    40% - 45%        99.9 0.104 
13 DiaBank    45% - 50%        99.9 0.104 
14 nPOD       <0.01%          100   0     
15 nPOD       0.01% - 0.1%     99.8 0.360 
16 nPOD       0.1% - 1%       100.0 0.0367
17 nPOD       1% - 5%          99.9 0.0224
18 nPOD       5% - 10%         99.9 0.0325
19 nPOD       10% - 15%        99.9 0.0309
20 nPOD       15% - 20%        99.9 0.0187
21 nPOD       20% - 25%        99.9 0.0342
22 nPOD       25% - 30%        99.9 0.0364
23 nPOD       30% - 35%        99.9 0.0418
24 nPOD       35% - 40%        99.8 0.0322
25 nPOD       40% - 45%        99.9 0.0423
26 nPOD       45% - 50%        99.9 0.0471







af <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/output/vcf/allele_freqs.frq")
gt <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/output/vcf/WES_plus_UFDIchip.merged_with_MAF.txt")
header <-data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/output/vcf/WES_plus_UFDIchip.merged_with_MAF.header.txt")


header2 <- header
header2$V6 <- header2$V7 <- header2$V8 <- header2$V9 <- NULL

names(gt) <- as.character(header2[1,])

dups <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/techrep_pairs_for_concordance_by_repo.txt")


concordance <- gt[,c(1:5)]

gt2 <- gt

for (r in 1:nrow(dups)) {
   ID1 <- dups$ID1[r]
   ID2 <- dups$ID2[r]
   name <- paste0(dups$type[r],"|",ID1,"|",ID2)
   gt2$roz1 <- ifelse(gt2[[ID1]] == "1/0", "0/1", gt2[[ID1]])
   gt2$roz2 <- ifelse(gt2[[ID2]] == "1/0", "0/1", gt2[[ID2]])
   concordance[[name]] <- ifelse(gt2$roz1 == "./." | gt2$roz2 == "./.",
                                 NA,
                                 ifelse(gt2$roz1 == gt2$roz2, 1, 0))



   }

dups
gt2 
concordance

concordance <- gt[,c(1:5)]

concordance

for (r in 1:nrow(dups)) {
   ID1 <- dups$ID1[r]
   ID2 <- dups$ID2[r]
   name <- paste0(repository,"|",ID1,"|",ID2)
   gt2$roz1 <- ifelse(gt2[[ID1]] == "1/0", "0/1", gt2[[ID1]])
   gt2$roz2 <- ifelse(gt2[[ID2]] == "1/0", "0/1", gt2[[ID2]])
   concordance[[name]] <- ifelse(gt2$roz1 == "./." | gt2$roz2 == "./.",
                                 NA,
                                 ifelse(gt2$roz1 == gt2$roz2, 1, 0))
   }

dups$repository

for (r in 1:nrow(dups)) {
   ID1 <- dups$ID1[r]
   ID2 <- dups$ID2[r]
   repo <- dups$repository[r]
   name <- paste0(repo,"|",ID1,"|",ID2)
   gt2$roz1 <- ifelse(gt2[[ID1]] == "1/0", "0/1", gt2[[ID1]])
   gt2$roz2 <- ifelse(gt2[[ID2]] == "1/0", "0/1", gt2[[ID2]])
   concordance[[name]] <- ifelse(gt2$roz1 == "./." | gt2$roz2 == "./.",
                                 NA,
                                 ifelse(gt2$roz1 == gt2$roz2, 1, 0))
   }
concordance
dxd.cols <- as.character(paste0(dup$repository,"|",dup$ID1,"|",dup$ID2))
dxd.cols <- as.character(paste0(dups$repository,"|",dups$ID1,"|",dups$ID2))
dxd.cols


con.list <- list()
for (col in dxd.cols) {
    con.list[[col]]$agreement <- mean(concordance[[col]], na.rm = TRUE) * 100
}


concordance2 <- bind_rows(con.list, .id = "comparates")

concordance2$set <- sapply(strsplit(concordance2$comparates, split = "|", fixed=TRUE), `[`, 1)
concordance2$ID1 <- sapply(strsplit(concordance2$comparates, split = "|", fixed=TRUE), `[`, 2)
concordance2$ID2 <- sapply(strsplit(concordance2$comparates, split = "|", fixed=TRUE), `[`, 3)

concordance2

concordance2 <- concordance2[!(concordance2$ID1 == "5356_5356" & concordance2$ID2 == "5359_5359"),]
concordance2 <- concordance2[!(concordance2$ID1 == "4110_4110" & concordance2$ID2 == "4437_4437"),]



plt <- ggplot(concordance2, aes(x=set, y=agreement)) +
        geom_boxplot(outlier.colour = NULL) + 
        theme_minimal(base_size=18) +
        labs(x="Repository", y="Complete genotype agreement (%)") +
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
         ylim(95,NA) +
  stat_compare_means(method="wilcox.test", label="p.format") + 
  coord_cartesian(clip = "off")

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/complete_concordance_by_status_by_repository.pdf")
print(plt)
dev.off()



concordance2 %>%
  group_by(set) %>%
  summarise(
    mean_val = mean(agreement, na.rm = TRUE),
    sd_val   = sd(agreement, na.rm = TRUE)
  )
