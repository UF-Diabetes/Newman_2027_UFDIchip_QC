library(data.table)
library(vcfR)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(stringr)


split_string_delim <- function(x, delimiter, n) {
    # Ensure input is character
    x <- as.character(x)

    # Split and extract n-th element
    sapply(strsplit(x, delimiter, fixed=TRUE), function(parts) {
        if(length(parts) >= n) {
            parts[[n]]
        } else {
           NA  # return NA if element doesn't exist
           }
        })
}


clinvar <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/clinvar_out.hg38_multianno.txt")
dbsnfp <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/dbnsfp_out.hg38_multianno.txt")
genome <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/gnomAD_genome_out.hg38_multianno.txt")
exome <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/gnomAD_exome_out.hg38_multianno.txt")
cadd.all <- list.files(path="/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/cadd17_out", pattern=".tsv.gz")

cadd.list <- list()
for (c in 1:length(cadd.all)) {
  cadd.list[[c]] <- data.table::fread(paste0("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/annovar_output/cadd17_out/",cadd.all[c]))
  cadd.list[[c]][["#Chrom"]] <- as.character(cadd.list[[c]][["#Chrom"]])
}

features <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/annovar2.avinput.variant_function", header=F)
exonic <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/annovar2.avinput.exonic_variant_function", header=F)
cadd <- dplyr::bind_rows(cadd.list)
names(cadd) <- c("Chr","Start","Ref","Alt","CADD_raw","CADD_phred")

vep <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/vep_output_for_WES_refseq.txt", skip="#Uploaded_variation")
vep$gene_symbol <- stringr::str_match(vep$Extra, "SYMBOL=([^;]+)")[, 2]

vep$hgvs_rna <- stringr::str_match(vep$Extra, "HGVSc=([^;]+)")[, 2]
vep$hgvs_prot <- stringr::str_match(vep$Extra, "HGVSp=([^;]+)")[, 2]
vep$hgvs_dna <-  stringr::str_match(vep$Extra, "HGVSg=([^;]+)")[, 2]
vep$canonical <- stringr::str_match(vep$Extra, "CANONICAL=([^;]+)")[, 2]






vep <- vep[,c("#Uploaded_variation","gene_symbol","Gene","Feature", "Consequence", "Amino_acids", "hgvs_rna","hgvs_prot","hgvs_dna", "canonical")]
vep <- unique(vep)

vep.bak <- vep
genes <- readLines("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/gene_list.txt")


vep <- vep[vep$canonical == "YES" & vep$gene_symbol %in% genes,]



names(vep) <- c("variant","gene_symbol","geneID","transcriptID","consequence","amino_acids", "hgvs_rna","hgvs_prot","hgvs_dna", "canonical")
vep$Chr <- split_string_delim(vep$variant, "_", 1)
vep$Start <- split_string_delim(vep$variant, "_", 2)
vep$Ref <- split_string_delim( split_string_delim(vep$variant, "_", 3), "/", 1)
vep$Alt <- split_string_delim( vep$variant, "/", 2)

vep.cons <- vep[,c("variant","consequence")]
vep.cons <- vep.cons %>% separate_longer_delim(consequence, delim = ",")


var.intron <- unique(vep.cons[vep.cons$consequence == "intron_variant",]$variant)
var.silent <- unique(vep.cons[vep.cons$consequence == "synonymous_variant",]$variant)
var.missense <- unique(vep.cons[vep.cons$consequence == "missense_variant",]$variant)
var.nonsense <- unique(vep.cons[vep.cons$consequence == "stop_gained",]$variant)
var.inframe.del <- unique(vep.cons[vep.cons$consequence == "inframe_deletion",]$variant)
var.5utr <- unique(vep.cons[vep.cons$consequence == "5_prime_UTR_variant",]$variant)
var.startlost <- unique(vep.cons[vep.cons$consequence == "start_lost",]$variant)
var.fs <- unique(vep.cons[vep.cons$consequence == "frameshift_variant",]$variant)
var.inframe.ins <- unique(vep.cons[vep.cons$consequence == "inframe_insertion",]$variant)
var.3utr <- unique(vep.cons[vep.cons$consequence == "3_prime_UTR_variant",]$variant)
var.stoploss <- unique(vep.cons[vep.cons$consequence == "stop_lost",]$variant)
var.exonic <- unique(vep.cons[vep.cons$consequence %in% c("synonymous_variant","missense_variant","stop_gained",
                                                          "inframe_deletion","non_coding_transcript_exon_variant","start_lost",
							  "frameshift_variant","coding_sequence_variant","inframe_insertion",
							  "stop_retained_variant","stop_lost","start_retained_variant"),]$variant)
var.splicesite <- unique(vep.cons[vep.cons$consequence %in% c("splice_region_variant","splice_donor_variant",
                                                              "splice_donor_5th_base_variant","splice_donor_region_variant",
							      "splice_acceptor_variant"),]$variant)




# Merge annotations
names(features) <- c("feature_type","gene_list","coords")
names(exonic) <- c("line","variant_type","transcript_list","coords")

features <- features |>  separate_wider_delim(cols=coords, delim = " ", names=c("Chr","Start","Stop","Ref","Alt"))
exonic <- exonic |>  separate_wider_delim(cols=coords, delim = " ", names=c("Chr","Start","Stop","Ref","Alt"))

features$Start <- as.integer(features$Start)
features$Stop <- NULL
exonic$Start <- as.integer(exonic$Start)
exonic$Stop <- NULL
features$Chr <- gsub("chr","", features$Chr)
exonic$Chr <- gsub("chr","", exonic$Chr)

features$variant <- paste0(features$Chr,"_",features$Start,"_",features$Ref,"/",features$Alt)
exonic$variant <- paste0(exonic$Chr,"_",exonic$Start,"_",exonic$Ref,"/",exonic$Alt)


exonic.ns <- unique(exonic[exonic$variant_type == "nonsynonymous SNV", "variant"])
exonic.syn <- unique(exonic[exonic$variant_type == "synonymous SNV", "variant"])
exonic.stopgain <- unique(exonic[exonic$variant_type == "stopgain", "variant"])
exonic.fs <- unique(exonic[exonic$variant_type == "frameshift substitution", "variant"])
exonic.nonfs <- unique(exonic[exonic$variant_type == "nonframshift substitution", "variant"])
exonic.stoploss <- unique(exonic[exonic$variant_type == "stoploss", "variant"])

features.exon <- unique(features[features$feature_type %in% c("exonic","ncRNA_exonic","exonic;splicing","ncRNA_exonic;splicing"), "variant"])
features.intron <- unique(features[features$feature_type %in% c("intronic","ncRNA_intronic"), "variant"])
features.3utr <- unique(features[features$feature_type %in% c("UTR3","UTR5;UTR3"), "variant"])
features.5utr <- unique(features[features$feature_type %in% c("UTR5","UTR5;UTR3"), "variant"])
features.splicing <- unique(features[features$feature_type %in% c("splicing","exonic;splicing","ncRNA_exonic;splicing"), "variant"])



# Gene list 



# Start with subsetting VEP data -- this is our baseline
#mody <- vep[vep$gene_symbol %in% genes,]
mody <- vep
mody$Start <- as.integer(mody$Start)

# merge in clinvar
mody <- merge(mody, clinvar, by=c("Chr","Start","Ref","Alt"), all.x=T)

#merge in cadd
mody <- merge(mody, cadd, by=c("Chr","Start","Ref","Alt"), all.x=T)

#merge in dbsnfp
mody <- merge(mody, dbsnfp, by=c("Chr","Start","Ref","Alt"), all.x=T)

#merge in genomic
mody <- merge(mody, genome, by=c("Chr","Start","Ref","Alt"), all.x=T)

#merge in exonic
mody <- merge(mody, exome, by=c("Chr","Start","Ref","Alt"), all.x=T)


# reduce columns

mody <- mody[,c("Chr","Start","Ref","Alt","variant","gene_symbol","geneID","transcriptID","consequence","hgvs_rna","hgvs_prot","hgvs_dna","canonical","CLNALLELEID","CLNDN","CLNDISDB","CLNREVSTAT","CLNSIG","CADD_raw.x","CADD_phred.x","SIFT_score","SIFT_converted_rankscore","SIFT_pred","Polyphen2_HDIV_score","Polyphen2_HDIV_rankscore","Polyphen2_HDIV_pred","Polyphen2_HVAR_score","Polyphen2_HVAR_rankscore","Polyphen2_HVAR_pred","LRT_score","LRT_converted_rankscore","LRT_pred","MutationTaster_score","MutationTaster_converted_rankscore","MutationTaster_pred","MutationAssessor_score","MutationAssessor_score_rankscore","MutationAssessor_pred","FATHMM_score","FATHMM_converted_rankscore","FATHMM_pred","PROVEAN_score","PROVEAN_converted_rankscore","PROVEAN_pred","VEST3_score","VEST3_rankscore","MetaSVM_score","MetaSVM_rankscore","MetaSVM_pred","MetaLR_score","MetaLR_rankscore","MetaLR_pred","M-CAP_score","M-CAP_rankscore","M-CAP_pred","CADD_raw.y","CADD_raw_rankscore","CADD_phred.y","DANN_score","DANN_rankscore","fathmm-MKL_coding_score","fathmm-MKL_coding_rankscore","fathmm-MKL_coding_pred","Eigen_coding_or_noncoding","Eigen-raw","Eigen-PC-raw","GenoCanyon_score","GenoCanyon_score_rankscore","integrated_fitCons_score","integrated_fitCons_score_rankscore","integrated_confidence_value","GERP++_RS","GERP++_RS_rankscore","gnomAD_genome_ALL","gnomAD_genome_AFR","gnomAD_genome_AMR","gnomAD_genome_ASJ","gnomAD_genome_EAS","gnomAD_genome_FIN","gnomAD_genome_NFE","gnomAD_genome_OTH","gnomAD_exome_ALL","gnomAD_exome_AFR","gnomAD_exome_AMR","gnomAD_exome_ASJ","gnomAD_exome_EAS","gnomAD_exome_FIN","gnomAD_exome_NFE","gnomAD_exome_OTH","gnomAD_exome_SAS")]


#merge in feature annotations
mody$flag_3UTR <- ifelse(mody$variant %in% features.3utr$variant, TRUE, FALSE)
mody$flag_5UTR <- ifelse(mody$variant %in% features.5utr$variant, TRUE, FALSE)
mody$flag_exon <- ifelse(mody$variant %in% features.exon$variant, TRUE, FALSE)
mody$flag_intron <- ifelse(mody$variant %in% features.intron$variant, TRUE, FALSE)
mody$flag_splicing <- ifelse(mody$variant %in% features.splicing$variant, TRUE, FALSE)

#merge in exonic annotations
mody$flag_frameshift_sub <- ifelse(mody$variant %in% exonic.fs$variant, TRUE, FALSE)
mody$flag_nonframeshift_sub <-  ifelse(mody$variant %in% exonic.nonfs$variant, TRUE, FALSE)
mody$flag_stopgain <-  ifelse(mody$variant %in% exonic.stopgain$variant, TRUE, FALSE)
mody$flag_stoploss <-  ifelse(mody$variant %in% exonic.stoploss$variant, TRUE, FALSE)
mody$flag_synonymous <-  ifelse(mody$variant %in% exonic.syn$variant, TRUE, FALSE)
mody$flag_nonsynonymous <-  ifelse(mody$variant %in% exonic.ns$variant, TRUE, FALSE)


mody$flag_intron_variant <- ifelse(mody$variant %in% var.intron, TRUE, FALSE)
mody$flag_silent_variant <- ifelse(mody$variant %in% var.silent, TRUE, FALSE)
mody$flag_missense_variant <- ifelse(mody$variant %in% var.missense, TRUE, FALSE)
mody$flag_nonsense_variant <- ifelse(mody$variant %in% var.nonsense, TRUE, FALSE)
mody$flag_inframe_del_variant <- ifelse(mody$variant %in% var.inframe.del, TRUE, FALSE)
mody$flag_5utr_variant <- ifelse(mody$variant %in% var.5utr, TRUE, FALSE)
mody$flag_start_lost_variant <- ifelse(mody$variant %in% var.startlost, TRUE, FALSE)
mody$flag_frameshift_variant <- ifelse(mody$variant %in% var.fs, TRUE, FALSE)
mody$flag_inframe_ins_variant <- ifelse(mody$variant %in% var.inframe.ins, TRUE, FALSE)
mody$flag_3utr_variant <- ifelse(mody$variant %in% var.3utr, TRUE, FALSE)
mody$flag_stop_lost_variant <- ifelse(mody$variant %in% var.stoploss, TRUE, FALSE)
mody$flag_exonic_variant <- ifelse(mody$variant %in% var.exonic, TRUE, FALSE)
mody$flag_splice_site_variant <- ifelse(mody$variant %in% var.splicesite, TRUE, FALSE)



mody$cadd_level <- ifelse((mody$CADD_phred.x == "." | is.na(mody$CADD_phred.x)),
                          "No CADD score",
			  ifelse(mody$CADD_phred.x >= 20, "CADD >= 20", "CADD < 20"))

af_cols <- c("gnomAD_genome_ALL","gnomAD_genome_AFR","gnomAD_genome_AMR",
             "gnomAD_genome_ASJ","gnomAD_genome_EAS","gnomAD_genome_FIN",
	     "gnomAD_genome_NFE","gnomAD_genome_OTH","gnomAD_exome_ALL",
	     "gnomAD_exome_AFR","gnomAD_exome_AMR","gnomAD_exome_ASJ",
             "gnomAD_exome_EAS","gnomAD_exome_FIN","gnomAD_exome_NFE",
	     "gnomAD_exome_OTH","gnomAD_exome_SAS")


mody2 <- mody %>%
         rowwise() %>%
	 mutate(min_maf = min(c_across(all_of(af_cols)), na.rm=TRUE),
	        max_maf = max(c_across(all_of(af_cols)), na.rm=TRUE)
		) %>%
		ungroup()

# flag maf
mody2$max_maf <- as.numeric(mody2$max_maf)
mody2$maf_level <- ifelse(is.na(mody2$max_maf), "MAF < 0.01%", ifelse(mody2$max_maf < 0.0001, "MAF < 0.01%", "MAF >= 0.01%"))
mody2$is_rare_deleterious <- ifelse(mody2$maf_level == "MAF < 0.01%" & mody2$cadd_level == "CADD >= 20", TRUE, FALSE)

mody2$is_autoimmune <- ifelse(mody2$gene_symbol %in% c("AIRE","FOXP3","ITCH","IL2RA","LRBA","SKAP2","STAT1","STAT3"), TRUE, FALSE)
mody2$is_mody_neo <- ifelse(mody2$gene_symbol %in% c("GCK","HNF1A","HNF4A","HNF1B","ABCC8","KCNJ11","INS"), TRUE, FALSE)
mody2$is_previous_gene <- ifelse(mody2$gene_symbol %in% c("KCNJ11","LMNA","HNF1A","GLIS3","INSR","GATA6"), TRUE, FALSE)


# read in merged VCF file
vcf <- vcfR::read.vcfR("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/output/vcf/cohort.filtered.norm.vcf.gz")

# subset samples
samples <- readLines("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/text_data/samples.txt")

samples <- samples[!samples %in%  c("6133","6355","6524","6210","6446")]

vcf2 <- vcf[ ,  c("FORMAT",samples)]



pos2keep <- unique(mody2[,c("Chr","Start","Ref","Alt")])
pos2keep$variant_coord <- paste0(pos2keep$Chr,":",pos2keep$Start,":",pos2keep$Ref,":",pos2keep$Alt)

# subset positions of interest
info <- as.data.frame(vcf2@fix[,c("CHROM","ID","POS","REF","ALT")])
info$variant_coord <- paste0(info$CHROM,":",info$POS,":",info$REF,":",info$ALT)
rows2keep <- which(info$variant_coord %in% pos2keep$variant_coord)

vcf3 <- vcf2[rows2keep, ]

pass <- which(vcf3@fix[, 'FILTER'] == 'PASS')
vcf4 <- vcf3[pass]

# convert genotypes to long format
vcf4_tidy <- vcfR2tidy(vcf4, single_frame = TRUE, toss_INFO_column=FALSE)
vcf4_long <- vcf4_tidy$dat[,c("CHROM","POS","ID","REF","ALT","QUAL","Indiv","gt_GT", "gt_GT_alleles")]

# Drop ref/ref and missing
vcf4_long2 <- vcf4_long[!vcf4_long$gt_GT %in% c("0/0","0|0","./.") & !is.na(vcf4_long$gt_GT),]


####### 


# Merge annotations

names(mody2)[1] <- "CHROM"
names(mody2)[2] <- "POS"
names(mody2)[3] <- "REF"
names(mody2)[4] <- "ALT"

vcf4_annot <- merge(vcf4_long2, mody2, by=c("CHROM","POS","REF","ALT"), all.x=T)

## Need to set up a dataframe with the following summaries for MODY/neonatal and autoimmune diabetes genes, all subset genes
## intron, 5utr, 3utr, splicing, silent, missense, nonsense, frameshift, inframe insertion, inframe deletion
## gnomAD freq <0.01% vs >= 0.01%
## CADD <20 vs >=20
## CADD >=20 + gnomAD freq < 0.01%

# subset annotated VCF

vcf5 <- vcf4_annot[,c("CHROM","POS","REF","ALT","ID","QUAL","Indiv","gt_GT",
                      "gt_GT_alleles","variant","gene_symbol","hgvs_rna",
		      "hgvs_prot","hgvs_dna" ,"canonical","flag_intron_variant",
		      "flag_silent_variant","flag_missense_variant","flag_nonsense_variant",
		      "flag_inframe_del_variant","flag_5utr_variant","flag_start_lost_variant",
		      "flag_frameshift_variant","flag_inframe_ins_variant","flag_3utr_variant",
		      "flag_stop_lost_variant","flag_exonic_variant","flag_splice_site_variant",
		      "cadd_level","maf_level","is_rare_deleterious","is_autoimmune",
		      "is_mody_neo","is_previous_gene")]
dim(vcf5)

vcf5 <- unique(vcf5)
dim(vcf5)

# going to try assign a SINGLE feature to each variant in order: exon > 3utr, 5utr, intron

vcf5$main_feature <- ifelse(vcf5$flag_exonic_variant == TRUE, "exon",
                            ifelse(vcf5$flag_3utr_variant == TRUE, "3UTR",
			    ifelse(vcf5$flag_5utr_variant == TRUE, "5UTR",
			    ifelse(vcf5$flag_intron_variant == TRUE, "intron", "other"))))
			    


check <- as.data.table(table(vcf5$flag_exonic_variant,vcf5$flag_3utr_variant, vcf5$flag_5utr_variant, vcf5$flag_intron_variant))

all.intron <- length(unique(vcf5[vcf5$main_feature == "intron",]$variant))
mody.intron <- length(unique(vcf5[vcf5$main_feature == "intron" & vcf5$is_mody_neo==TRUE,]$variant))
auto.intron <- length(unique(vcf5[vcf5$main_feature == "intron" & vcf5$is_autoimmune==TRUE,]$variant))
prev.intron <- length(unique(vcf5[vcf5$main_feature == "intron" & vcf5$is_previous_gene == TRUE,]$variant))
all.3utr <- length(unique(vcf5[vcf5$main_feature == "3UTR",]$variant))
mody.3utr <- length(unique(vcf5[vcf5$main_feature == "3UTR" & vcf5$is_mody_neo==TRUE,]$variant))
auto.3utr <- length(unique(vcf5[vcf5$main_feature == "3UTR" & vcf5$is_autoimmune==TRUE,]$variant))
prev.3utr <- length(unique(vcf5[vcf5$main_feature == "3UTR" & vcf5$is_previous_gene == TRUE,]$variant))
all.5utr <- length(unique(vcf5[vcf5$main_feature == "5UTR",]$variant))
mody.5utr <- length(unique(vcf5[vcf5$main_feature == "5UTR" & vcf5$is_mody_neo==TRUE,]$variant))
auto.5utr <- length(unique(vcf5[vcf5$main_feature == "5UTR" & vcf5$is_autoimmune==TRUE,]$variant))
prev.5utr <- length(unique(vcf5[vcf5$main_feature == "5UTR" & vcf5$is_previous_gene == TRUE,]$variant))
all.syn <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_silent_variant == TRUE,]$variant))
mody.syn <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_silent_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.syn <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_silent_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.syn <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_silent_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.mis <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_missense_variant == TRUE,]$variant))
mody.mis <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_missense_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.mis <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_missense_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.mis <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_missense_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.non <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_nonsense_variant == TRUE,]$variant))
mody.non <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_nonsense_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.non <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_nonsense_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.non <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_nonsense_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.del <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_del_variant == TRUE,]$variant))

mody.del <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_del_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.del <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_del_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.del <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_del_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.start <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_start_lost_variant == TRUE,]$variant))
mody.start <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_start_lost_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.start <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_start_lost_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.start <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_start_lost_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.fs <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_frameshift_variant == TRUE,]$variant))
mody.fs <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_frameshift_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.fs <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_frameshift_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.fs <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_frameshift_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.ins <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_ins_variant == TRUE,]$variant))
mody.ins <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_ins_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.ins <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_ins_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.ins <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_inframe_ins_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))
all.stop <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_stop_lost_variant == TRUE,]$variant))
mody.stop <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_stop_lost_variant == TRUE& vcf5$is_mody_neo==TRUE,]$variant))
auto.stop <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_stop_lost_variant == TRUE& vcf5$is_autoimmune==TRUE,]$variant))
prev.stop <- length(unique(vcf5[vcf5$main_feature == "exon" & vcf5$flag_stop_lost_variant == TRUE& vcf5$is_previous_gene == TRUE,]$variant))

plot.df <- data.frame( gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		        variant_type = c("Intron", "Intron", "Intron", "Intron",
			                 "5'UTR", "5'UTR", "5'UTR", "5'UTR",
					 "3'UTR", "3'UTR", "3'UTR", "3'UTR",
					 "Synonymous","Synonymous","Synonymous","Synonymous",
					 "Missense","Missense","Missense","Missense",
					 "Nonsense","Nonsense","Nonsense","Nonsense",
					 "Frameshift","Frameshift","Frameshift","Frameshift",
					 "In-frame insertion","In-frame insertion","In-frame insertion","In-frame insertion",
					 "In-frame deletion","In-frame deletion","In-frame deletion","In-frame deletion",
					 "Start lost","Start lost","Start lost","Start lost",
					 "Stop lost","Stop lost","Stop lost","Stop lost"),
			Count = c(all.intron, mody.intron, auto.intron, prev.intron,
			          all.5utr, mody.5utr, auto.5utr, prev.5utr,
				  all.3utr, mody.3utr, auto.3utr, prev.3utr,
			          all.syn, mody.syn, auto.syn, prev.syn,
				  all.mis, mody.mis, auto.mis, prev.mis,
				  all.non, mody.non, auto.non, prev.non,
				  all.fs, mody.fs, auto.fs, prev.fs,
				  all.ins, mody.ins, auto.ins, prev.ins,
				  all.del, mody.del, auto.del, prev.del,
				  all.start, mody.start, auto.start, prev.start,
 				  all.stop, mody.stop, auto.stop, prev.stop))

plot.df$gene_set <- factor(plot.df$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))
plot.df$variant_type <- factor(plot.df$variant_type, levels=c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense",
                                                                 "Frameshift","In-frame insertion","In-frame deletion",
								 "Start lost","Stop lost"))


#plot.df2 <- plot.df[plot.df$gene_set != "All" & plot.df$variant_type %in% c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense"),]
plot.df2 <- plot.df[plot.df$gene_set != "All",]

plt <- ggplot(plot.df2, aes(x = variant_type, y = Count, fill = gene_set)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "Variant type",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC")) +
  theme(text = element_text(size = 18))

plt

### rare path plots

rare.all <- length(unique(vcf5[vcf5$maf_level == "MAF < 0.01%" ,]$variant)) 
rare.mody <- length(unique(vcf5[vcf5$maf_level == "MAF < 0.01%" & vcf5$is_mody_neo == TRUE,]$variant))
rare.auto <- length(unique(vcf5[vcf5$maf_level == "MAF < 0.01%" & vcf5$is_autoimmune == TRUE,]$variant))
rare.prev <- length(unique(vcf5[vcf5$maf_level == "MAF < 0.01%" & vcf5$is_previous_gene == TRUE,]$variant))
common.all <- length(unique(vcf5[vcf5$maf_level == "MAF >= 0.01%" ,]$variant)) 
common.mody <- length(unique(vcf5[vcf5$maf_level == "MAF >= 0.01%" & vcf5$is_mody_neo == TRUE,]$variant))
common.auto <- length(unique(vcf5[vcf5$maf_level == "MAF >= 0.01%" & vcf5$is_autoimmune == TRUE,]$variant))
common.prev <- length(unique(vcf5[vcf5$maf_level == "MAF >= 0.01%" & vcf5$is_previous_gene == TRUE,]$variant))
high.all <- length(unique(vcf5[vcf5$cadd_level == "CADD >= 20" ,]$variant)) 
high.mody <- length(unique(vcf5[vcf5$cadd_level == "CADD >= 20" & vcf5$is_mody_neo == TRUE,]$variant))
high.auto <- length(unique(vcf5[vcf5$cadd_level == "CADD >= 20" & vcf5$is_autoimmune == TRUE,]$variant))
high.prev <- length(unique(vcf5[vcf5$cadd_level == "CADD >= 20" & vcf5$is_previous_gene == TRUE,]$variant))
low.all <- length(unique(vcf5[vcf5$cadd_level == "CADD < 20" ,]$variant)) 
low.mody <- length(unique(vcf5[vcf5$cadd_level == "CADD < 20" & vcf5$is_mody_neo == TRUE,]$variant))
low.auto <- length(unique(vcf5[vcf5$cadd_level == "CADD < 20" & vcf5$is_autoimmune == TRUE,]$variant))
low.prev <- length(unique(vcf5[vcf5$cadd_level == "CADD < 20" & vcf5$is_previous_gene == TRUE,]$variant))
path.all <- length(unique(vcf5[vcf5$is_rare_deleterious == TRUE ,]$variant)) 
path.mody <- length(unique(vcf5[vcf5$is_rare_deleterious == TRUE & vcf5$is_mody_neo == TRUE,]$variant))
path.auto <- length(unique(vcf5[vcf5$is_rare_deleterious == TRUE & vcf5$is_autoimmune == TRUE,]$variant))
path.prev <- length(unique(vcf5[vcf5$is_rare_deleterious == TRUE & vcf5$is_previous_gene == TRUE,]$variant))


# CADD high v low
df.cadd = data.frame(gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
                                  "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		     cadd_score = c("CADD < 20","CADD < 20","CADD < 20","CADD < 20",
		                  "CADD >= 20","CADD >= 20","CADD >= 20","CADD >= 20"),
		     Count = c(low.all, low.mody, low.auto, low.prev,
		               high.all, high.mody, high.auto, high.prev))
df.cadd$gene_set <- factor(df.cadd$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))

df.cadd2 <- df.cadd[df.cadd$gene_set != "All",]


plt2 <- ggplot(df.cadd2, aes(x = cadd_score, y = Count, fill = gene_set)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "CADD score",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC"))+
 theme(text = element_text(size = 18))


plt2


# MAF rare vs not rare
df.maf = data.frame(gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
                                  "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		    maf = c("MAF < 0.01%","MAF < 0.01%","MAF < 0.01%","MAF < 0.01%",
		            "MAF >= 0.01%","MAF >= 0.01%","MAF >= 0.01%","MAF >= 0.01%"),
		     Count = c(rare.all, rare.mody, rare.auto, rare.prev,
		               common.all, common.mody, common.auto, common.prev))
df.maf$gene_set <- factor(df.maf$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))

df.maf2 <- df.maf[df.maf$gene_set != "All",]

plt3 <- ggplot(df.maf2, aes(x = maf, y = Count, fill = gene_set)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "MAF",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC"))+
theme(text = element_text(size = 18))


plt3



# Count total number of high CADD + rare
df.path = data.frame(gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
                     Count = c(path.all, path.mody, path.auto, path.prev))

df.path$gene_set <- factor(df.path$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))

df.path2 <- df.path[df.path$gene_set != "All",]

library(scales)



plt4 <- ggplot(df.path2, aes(x = gene_set, y = Count, fill = gene_set)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "Gene set",
    y = "Number of variants"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC"))+
theme(text = element_text(size = 18)) +  scale_x_discrete(labels = label_wrap(14)) +
  theme(legend.position = "none")



plt4

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_type.png", width=1200, height=700)
print(plt)
dev.off()

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_CADD.png", width=700, height=700)
print(plt2)
dev.off()

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_MAF.png", width=700, height=700)
print(plt3)
dev.off()

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_pathogenic.png", width=500, height=700)
print(plt4)
dev.off()


# export table for supplement


full.table <- vcf4_annot

full.table$Heterozygosity <- ifelse(full.table$gt_GT %in% c("1/1","1|1"), "HMZ",
                                    ifelse(full.table$gt_GT %in% c("0/1","1/0","0|1","1|0"), "HTZ",
				    "OTHER"))

table(full.table$Heterozygosity)

full.table <- full.table[,c("Indiv","gene_symbol","hgvs_dna","hgvs_rna","hgvs_prot","consequence",
		            "Heterozygosity","gnomAD_genome_ALL","CADD_phred.x","SIFT_score","SIFT_pred",
			   "Polyphen2_HVAR_score","Polyphen2_HVAR_pred","CLNALLELEID","CLNDN","CLNSIG")]

names(full.table) <- c("nPOD_ID","Gene","HGVS DNA","HVGS RNA","HVGS Protein","Consequence","Heterozygosity",
                       "gnomAD allele frequency", "CADD score (PHRED)", "SIFT score", "SIFT prediction",
		       "PolyPhen-2 score (HVAR model)", "PolyPhen-2 prediction (HVAR model)", "ClinVar Allele ID",
		       "ClinVar trait", "ClinVar significance")

write.table(full.table, "/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/WES2_monogenic_diabetes_variant_table.csv",
            row.names=F, quote=F)


# plot CADD>20 MAF<0.0001 variants by feature type


vcf6 <- vcf5[vcf5$is_rare_deleterious == TRUE,]

all.intron <- length(unique(vcf6[vcf6$main_feature == "intron",]$variant))
mody.intron <- length(unique(vcf6[vcf6$main_feature == "intron" & vcf6$is_mody_neo==TRUE,]$variant))
auto.intron <- length(unique(vcf6[vcf6$main_feature == "intron" & vcf6$is_autoimmune==TRUE,]$variant))
prev.intron <- length(unique(vcf6[vcf6$main_feature == "intron" & vcf6$is_previous_gene == TRUE,]$variant))
all.3utr <- length(unique(vcf6[vcf6$main_feature == "3UTR",]$variant))
mody.3utr <- length(unique(vcf6[vcf6$main_feature == "3UTR" & vcf6$is_mody_neo==TRUE,]$variant))
auto.3utr <- length(unique(vcf6[vcf6$main_feature == "3UTR" & vcf6$is_autoimmune==TRUE,]$variant))
prev.3utr <- length(unique(vcf6[vcf6$main_feature == "3UTR" & vcf6$is_previous_gene == TRUE,]$variant))
all.5utr <- length(unique(vcf6[vcf6$main_feature == "5UTR",]$variant))
mody.5utr <- length(unique(vcf6[vcf6$main_feature == "5UTR" & vcf6$is_mody_neo==TRUE,]$variant))
auto.5utr <- length(unique(vcf6[vcf6$main_feature == "5UTR" & vcf6$is_autoimmune==TRUE,]$variant))
prev.5utr <- length(unique(vcf6[vcf6$main_feature == "5UTR" & vcf6$is_previous_gene == TRUE,]$variant))
all.syn <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_silent_variant == TRUE,]$variant))
mody.syn <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_silent_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.syn <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_silent_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.syn <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_silent_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.mis <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_missense_variant == TRUE,]$variant))
mody.mis <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_missense_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.mis <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_missense_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.mis <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_missense_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.non <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_nonsense_variant == TRUE,]$variant))
mody.non <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_nonsense_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.non <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_nonsense_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.non <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_nonsense_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.del <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_del_variant == TRUE,]$variant))

mody.del <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_del_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.del <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_del_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.del <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_del_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.start <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_start_lost_variant == TRUE,]$variant))
mody.start <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_start_lost_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.start <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_start_lost_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.start <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_start_lost_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.fs <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_frameshift_variant == TRUE,]$variant))
mody.fs <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_frameshift_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.fs <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_frameshift_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.fs <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_frameshift_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.ins <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_ins_variant == TRUE,]$variant))
mody.ins <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_ins_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.ins <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_ins_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.ins <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_inframe_ins_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))
all.stop <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_stop_lost_variant == TRUE,]$variant))
mody.stop <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_stop_lost_variant == TRUE& vcf6$is_mody_neo==TRUE,]$variant))
auto.stop <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_stop_lost_variant == TRUE& vcf6$is_autoimmune==TRUE,]$variant))
prev.stop <- length(unique(vcf6[vcf6$main_feature == "exon" & vcf6$flag_stop_lost_variant == TRUE& vcf6$is_previous_gene == TRUE,]$variant))

plot6.df <- data.frame( gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		        variant_type = c("Intron", "Intron", "Intron", "Intron",
			                 "5'UTR", "5'UTR", "5'UTR", "5'UTR",
					 "3'UTR", "3'UTR", "3'UTR", "3'UTR",
					 "Synonymous","Synonymous","Synonymous","Synonymous",
					 "Missense","Missense","Missense","Missense",
					 "Nonsense","Nonsense","Nonsense","Nonsense",
					 "Frameshift","Frameshift","Frameshift","Frameshift",
					 "In-frame insertion","In-frame insertion","In-frame insertion","In-frame insertion",
					 "In-frame deletion","In-frame deletion","In-frame deletion","In-frame deletion",
					 "Start lost","Start lost","Start lost","Start lost",
					 "Stop lost","Stop lost","Stop lost","Stop lost"),
			Count = c(all.intron, mody.intron, auto.intron, prev.intron,
			          all.5utr, mody.5utr, auto.5utr, prev.5utr,
				  all.3utr, mody.3utr, auto.3utr, prev.3utr,
			          all.syn, mody.syn, auto.syn, prev.syn,
				  all.mis, mody.mis, auto.mis, prev.mis,
				  all.non, mody.non, auto.non, prev.non,
				  all.fs, mody.fs, auto.fs, prev.fs,
				  all.ins, mody.ins, auto.ins, prev.ins,
				  all.del, mody.del, auto.del, prev.del,
				  all.start, mody.start, auto.start, prev.start,
 				  all.stop, mody.stop, auto.stop, prev.stop))

plot6.df$gene_set <- factor(plot6.df$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))
plot6.df$variant_type <- factor(plot6.df$variant_type, levels=c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense",
                                                                 "Frameshift","In-frame insertion","In-frame deletion",
								 "Start lost","Stop lost"))


plot6.df2 <- plot6.df[plot6.df$gene_set != "All" & plot6.df$variant_type %in% c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense"),]

plt6 <- ggplot(plot6.df2, aes(x = variant_type, y = Count, fill = gene_set)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "Variant type",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC")) +
  theme(text = element_text(size = 18))

plt6

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_type_CADD20_MAF00001.png", width=1200, height=700)
print(plt6)
dev.off()



phenotypes <- data.table::fread("/orange/brusko/jrbnewman/nPOD_WES/npod_wes_metadata.txt")

case <- phenotypes[phenotypes$clinical_group == "T1D",]$case_id
control <- phenotypes[phenotypes$clinical_group == "No Diabetes",]$case_id
other <- phenotypes[phenotypes$clinical_group != "T1D",]$case_id

vcf7 <- vcf5[vcf5$is_mody_neo == TRUE | vcf5$is_autoimmune == TRUE | vcf5$is_previous_gene == TRUE,]
vcf7$status <- "Other"
vcf7$status <- ifelse(vcf7$Indiv %in% case, "T1D", vcf7$status)
vcf7$status <- ifelse(vcf7$Indiv %in% control, "ND", vcf7$status)

case.genes <- unique(vcf7[vcf7$status == "T1D",]$gene_symbol)
control.genes <- unique(vcf7[vcf7$status == "ND",]$gene_symbol)
other.genes <- unique(vcf7[!vcf7$status %in% c("T1D","ND"),]$gene_symbol)

other.genes2 <- unique(vcf7[!vcf7$status %in% c("T1D","ND"),c("Indiv","gene_symbol","status")])
case.only.genes <- setdiff(case.genes, control.genes)
case.only.genes2 <- setdiff(case.only.genes, other.genes)

other.genes2 <- merge(other.genes2, phenotypes, by.x="Indiv", by.y="case_id")

table(other.genes2$gene_symbol, other.genes2$clinical_group)

vcf7a <- merge(vcf7, phenotypes, by.x="Indiv", by.y="case_id")
table(vcf7a$gene_symbol, vcf7a$clinical_group)

vcf7b <- vcf7a[vcf7a$is_rare_deleterious == TRUE,]

table(vcf7b$gene_symbol, vcf7b$clinical_group)



vcf5a <- merge(vcf5, phenotypes, by.x="Indiv", by.y="case_id")
table(vcf5a$gene_symbol, vcf5a$clinical_group)

vcf5b <- vcf5a[vcf5a$is_rare_deleterious == TRUE,]

check <- as.data.frame(table(vcf5b$gene_symbol, vcf5b$clinical_group))
con <- check[check$Var2 == "No Diabetes" & check$Freq == 0,]$Var1
cas <- check[check$Var2 == "T1D" & check$Freq > 0,]$Var1


genes2plot <- intersect(con,cas)

vcf8 <- vcf5[vcf5$gene_symbol %in% genes2plot,]

all.intron <- length(unique(vcf8[vcf8$main_feature == "intron",]$variant))
mody.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_mody_neo==TRUE,]$variant))
auto.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_autoimmune==TRUE,]$variant))
prev.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_previous_gene == TRUE,]$variant))
all.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR",]$variant))
mody.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_mody_neo==TRUE,]$variant))
auto.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_autoimmune==TRUE,]$variant))
prev.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_previous_gene == TRUE,]$variant))
all.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR",]$variant))
mody.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_mody_neo==TRUE,]$variant))
auto.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_autoimmune==TRUE,]$variant))
prev.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_previous_gene == TRUE,]$variant))
all.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE,]$variant))
mody.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE,]$variant))
mody.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE,]$variant))
mody.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE,]$variant))

mody.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE,]$variant))
mody.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE,]$variant))
mody.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE,]$variant))
mody.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE,]$variant))
mody.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))

plot8.df <- data.frame( gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		        variant_type = c("Intron", "Intron", "Intron", "Intron",
			                 "5'UTR", "5'UTR", "5'UTR", "5'UTR",
					 "3'UTR", "3'UTR", "3'UTR", "3'UTR",
					 "Synonymous","Synonymous","Synonymous","Synonymous",
					 "Missense","Missense","Missense","Missense",
					 "Nonsense","Nonsense","Nonsense","Nonsense",
					 "Frameshift","Frameshift","Frameshift","Frameshift",
					 "In-frame insertion","In-frame insertion","In-frame insertion","In-frame insertion",
					 "In-frame deletion","In-frame deletion","In-frame deletion","In-frame deletion",
					 "Start lost","Start lost","Start lost","Start lost",
					 "Stop lost","Stop lost","Stop lost","Stop lost"),
			Count = c(all.intron, mody.intron, auto.intron, prev.intron,
			          all.5utr, mody.5utr, auto.5utr, prev.5utr,
				  all.3utr, mody.3utr, auto.3utr, prev.3utr,
			          all.syn, mody.syn, auto.syn, prev.syn,
				  all.mis, mody.mis, auto.mis, prev.mis,
				  all.non, mody.non, auto.non, prev.non,
				  all.fs, mody.fs, auto.fs, prev.fs,
				  all.ins, mody.ins, auto.ins, prev.ins,
				  all.del, mody.del, auto.del, prev.del,
				  all.start, mody.start, auto.start, prev.start,
 				  all.stop, mody.stop, auto.stop, prev.stop))

plot8.df$gene_set <- factor(plot8.df$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))
plot8.df$variant_type <- factor(plot8.df$variant_type, levels=c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense",
                                                                 "Frameshift","In-frame insertion","In-frame deletion",
								 "Start lost","Stop lost"))


plot8.df2 <- plot8.df[plot8.df$gene_set == "All" & plot8.df$variant_type %in% c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense"),]

plt8 <- ggplot(plot8.df2, aes(x = variant_type, y = Count)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "Variant type",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC")) +
  theme(text = element_text(size = 18))

plt8

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_type_T1D_only_genes.png", width=1200, height=700)
print(plt8)
dev.off()



vcf8 <- vcf5[vcf5$gene_symbol %in% genes2plot & vcf5$is_rare_deleterious == TRUE,]

all.intron <- length(unique(vcf8[vcf8$main_feature == "intron",]$variant))
mody.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_mody_neo==TRUE,]$variant))
auto.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_autoimmune==TRUE,]$variant))
prev.intron <- length(unique(vcf8[vcf8$main_feature == "intron" & vcf8$is_previous_gene == TRUE,]$variant))
all.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR",]$variant))
mody.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_mody_neo==TRUE,]$variant))
auto.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_autoimmune==TRUE,]$variant))
prev.3utr <- length(unique(vcf8[vcf8$main_feature == "3UTR" & vcf8$is_previous_gene == TRUE,]$variant))
all.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR",]$variant))
mody.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_mody_neo==TRUE,]$variant))
auto.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_autoimmune==TRUE,]$variant))
prev.5utr <- length(unique(vcf8[vcf8$main_feature == "5UTR" & vcf8$is_previous_gene == TRUE,]$variant))
all.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE,]$variant))
mody.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.syn <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_silent_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE,]$variant))
mody.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.mis <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_missense_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE,]$variant))
mody.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.non <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_nonsense_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE,]$variant))

mody.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.del <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_del_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE,]$variant))
mody.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.start <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_start_lost_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE,]$variant))
mody.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.fs <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_frameshift_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE,]$variant))
mody.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.ins <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_inframe_ins_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))
all.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE,]$variant))
mody.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_mody_neo==TRUE,]$variant))
auto.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_autoimmune==TRUE,]$variant))
prev.stop <- length(unique(vcf8[vcf8$main_feature == "exon" & vcf8$flag_stop_lost_variant == TRUE& vcf8$is_previous_gene == TRUE,]$variant))

plot8.df <- data.frame( gene_set = c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
	   	       		    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release",
				    "All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"),
		        variant_type = c("Intron", "Intron", "Intron", "Intron",
			                 "5'UTR", "5'UTR", "5'UTR", "5'UTR",
					 "3'UTR", "3'UTR", "3'UTR", "3'UTR",
					 "Synonymous","Synonymous","Synonymous","Synonymous",
					 "Missense","Missense","Missense","Missense",
					 "Nonsense","Nonsense","Nonsense","Nonsense",
					 "Frameshift","Frameshift","Frameshift","Frameshift",
					 "In-frame insertion","In-frame insertion","In-frame insertion","In-frame insertion",
					 "In-frame deletion","In-frame deletion","In-frame deletion","In-frame deletion",
					 "Start lost","Start lost","Start lost","Start lost",
					 "Stop lost","Stop lost","Stop lost","Stop lost"),
			Count = c(all.intron, mody.intron, auto.intron, prev.intron,
			          all.5utr, mody.5utr, auto.5utr, prev.5utr,
				  all.3utr, mody.3utr, auto.3utr, prev.3utr,
			          all.syn, mody.syn, auto.syn, prev.syn,
				  all.mis, mody.mis, auto.mis, prev.mis,
				  all.non, mody.non, auto.non, prev.non,
				  all.fs, mody.fs, auto.fs, prev.fs,
				  all.ins, mody.ins, auto.ins, prev.ins,
				  all.del, mody.del, auto.del, prev.del,
				  all.start, mody.start, auto.start, prev.start,
 				  all.stop, mody.stop, auto.stop, prev.stop))

plot8.df$gene_set <- factor(plot8.df$gene_set, levels=c("All","MODY/neonatal diabetes","Autoimmune diabetes","Previous release"))
plot8.df$variant_type <- factor(plot8.df$variant_type, levels=c("Intron","5'UTR","3'UTR","Synonymous","Missense","Nonsense",
                                                                 "Frameshift","In-frame insertion","In-frame deletion",
								 "Start lost","Stop lost"))


plot8.df2 <- plot8.df[plot8.df$gene_set == "All" & plot8.df$variant_type %in% c("Missense","Nonsense"),]

plt8 <- ggplot(plot8.df2, aes(x = variant_type, y = Count)) +
       geom_col(position = position_dodge(width = 0.9)) + 
       geom_text(
       aes(label = Count), 
       position = position_dodge(width = 0.9), 
       vjust = -0.5 ) +
  theme_minimal() +
  labs(
    title = "Variants identified by WES",
    x = "Variant type",
    y = "Number of variants",
    fill = "Gene set"
  ) + scale_fill_manual(values = c("#0044CC","#FF8800","#CC00CC")) +
  theme(text = element_text(size = 18))

plt8

png("/orange/brusko/jrbnewman/nPOD_WES/nPOD_WES2_monogenic_variants_by_type_T1D_only_genes_CADD20_MAF00001.png", width=400, height=700)
print(plt8)
dev.off()





#     PMM2  NM_000303.3:c.415G>A
#    CTLA4  NM_005214.5:c.275G>T
#      FEV  NM_017521.3:c.551C>G
#      FEV  NM_017521.3:c.524T>G
#      FEV  NM_017521.3:c.335A>G
#     MC3R  NM_019888.3:c.658C>A
#     MC3R  NM_019888.3:c.778C>G
#    YIPF5   NM_030799.9:c.91A>G
#  PPP1R3A NM_002711.4:c.1170C>A
#  PPP1R3A  NM_002711.4:c.382G>C
#NP_000294.1:p.Glu139Lys  16:g.8811146G>A
# NP_005205.2:p.Gly92Val 2:g.203870751G>T
#NP_059991.1:p.Ser184Trp 2:g.218981833G>C
#NP_059991.1:p.Leu175Arg 2:g.218981860A>C
#NP_059991.1:p.Asn112Ser 2:g.218982049T>C
#NP_063941.3:p.Arg220Ser 20:g.56249501C>A
#NP_063941.3:p.Leu260Val 20:g.56249621C>G
# NP_110426.4:p.Ser31Gly 5:g.144169865T>C
#NP_002702.2:p.Cys390Ter 7:g.113879922G>T
# NP_002702.2:p.Ala128Pro 7:g.113918615C>G
