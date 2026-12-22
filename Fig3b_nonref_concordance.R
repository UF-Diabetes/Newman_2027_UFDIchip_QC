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
###	   summarize(.by = c(ID1, ID2, MAF),
           summarize(.by = c(ID1, ID2),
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
###              summarize(.by = c(ID1,ID2,MAF,repository),
              summarize(.by = c(ID1,ID2,repository),
	                NR_concordance_mean = mean(NR_concordance, na.rm = T),
			N_min = min(N),
			N_max = max(N)) %>%
			ungroup()

var.dups2 <- var.dups2[!(var.dups2$ID1 == "5356_5356" & var.dups2$ID2 == "5359_5359"),]
var.dups2 <- var.dups2[!(var.dups2$ID1 == "4110_4110" & var.dups2$ID2 == "4437_4437"),]

write.csv(var.dups2, "/blue/brusko/jrbnewman/DiaBank_GWAS/text_output/NR_concordance_data.csv")



plt <- ggplot(var.dups2, aes(x=repository, y=NR_concordance_mean)) +
        geom_boxplot(outlier.colour = NULL) + 
	theme_minimal(base_size=18) +
	labs(x="Repository", y="Non-reference genotype agreement (%)") +
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
         ylim(95,NA) +
  stat_compare_means(method="t.test", label="p.format") + 
  coord_cartesian(clip = "off")

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nonref_concordance_by_status_by_repository.pdf")
print(plt)
dev.off()



var.dups2 %>%
  group_by(repository) %>%
summarise(median = median(NR_concordance_mean, na.rm = TRUE), q1=quantile(call_rate, 0.25, na.rm=TRUE),q3=quantile(accuracy, 0.75, na.rm=TRUE))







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
