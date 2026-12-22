
library(dplyr)
library(ggplot2)
library(tidyr)
library(data.table)
library(ggpubr)
library(scatterplot3d)
library(patchwork)
chip.pca <- data.table::fread("/blue/brusko/jrbnewman/cawgi_test/pca_output/DiaBank_nPOD_PCA.sscore")
#chip.pca <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/text_output/DiaBank_PCA_projection.sscore")
chip2.anc <-  data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/text_output/all_inferred_ancestry.txt")
chip.anc <- data.table::fread("/orange/brusko/jrbnewman/DiaBank_GWAS/text_output/Samples_Ancestry_Estimation.swap.txt")
chip.samples <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/phenotypes.txt")$IND_ID
meta <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/demographics_design_file.txt")
meta$IID <- paste0(meta$sample_id,"_",meta$sample_id)

db.samples <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_all.txt")
np.samples <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all.txt")

db.1rep <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_one_rep.txt")
np.1rep <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_one_rep.txt")

db.samples$IID <- paste0(db.samples$ID,"_",db.samples$ID)
db.1rep$IID <- paste0(db.1rep$ID,"_",db.1rep$ID)
np.samples$IID <- paste0(np.samples$ID,"_",np.samples$ID)
np.1rep$IID <- paste0(np.1rep$ID,"_",np.1rep$ID)


diab.pca <- chip.pca[chip.pca$IID %in% db.samples$IID,]
npod.pca <- chip.pca[chip.pca$IID %in% np.samples$IID,]
diab1.pca <- chip.pca[chip.pca$IID %in% db.1rep$IID,]
npod1.pca <- chip.pca[chip.pca$IID %in% np.1rep$IID,]

names(chip.anc) <- c("V0","Assigned_Superpopulation.code","V1","V2","V3","V4","V5")
chip.anc$IID <- paste0(chip.anc$V0,"_",chip.anc$V0)
diab.anc <- chip.anc[chip.anc$IID %in% db.samples$IID,]
npod.anc <- chip.anc[chip.anc$IID %in% np.samples$IID,]
diab1.anc <- chip.anc[chip.anc$IID %in% db.1rep$IID,]
npod1.anc <- chip.anc[chip.anc$IID %in% np.1rep$IID,]


names(chip2.anc) <- c("batch","V0","Assigned_Superpopulation.code","V1","V2","V3","V4","V5")
chip2.anc$IID <- paste0(chip2.anc$V0,"_",chip2.anc$V0)
diab.anc2 <- chip2.anc[chip2.anc$IID %in% db.samples$IID,]
npod.anc2 <- chip2.anc[chip2.anc$IID %in% np.samples$IID,]
diab1.anc2 <- chip2.anc[chip2.anc$IID %in% db.1rep$IID,]
npod1.anc2 <- chip2.anc[chip2.anc$IID %in% np.1rep$IID,]


diab.anc2 <-  diab.anc2 %>% group_by(IID) %>% slice_head(n=1)
diab1.anc2 <-  diab1.anc2 %>% group_by(IID) %>% slice_head(n=1)
npod.anc2 <-  npod.anc2 %>% group_by(IID) %>% slice_head(n=1)
npod1.anc2 <-  npod1.anc2 %>% group_by(IID) %>% slice_head(n=1)

## Add in reported ethnicity


meta$IID <- ifelse(meta$IID == "903985_903985", "3761_3761", meta$IID)

diab.anc2a <- merge(diab.anc2, meta, by="IID")
diab1.anc2a <- merge(diab1.anc2, meta, by="IID")
npod.anc2a <- merge(npod.anc2, meta, by="IID", all.x=T)
npod1.anc2a <- merge(npod1.anc2, meta, by="IID", all.x=T)


# Create a heatmap of ethnicities

db.hm.data <- unique(diab.anc2a[,c("IID","Assigned_Superpopulation.code","reported_ancestry")])
db1.hm.data <- unique(diab1.anc2a[,c("IID","Assigned_Superpopulation.code","reported_ancestry")])
np.hm.data <- unique(npod.anc2a[,c("IID","Assigned_Superpopulation.code","reported_ancestry")])
np1.hm.data <- unique(npod1.anc2a[,c("IID","Assigned_Superpopulation.code","reported_ancestry")])

names(db.hm.data) <- names(db1.hm.data) <-
                     names(np.hm.data) <-
		     names(np1.hm.data) <-
		     c("IID","inferred_ancestry","reported_ancestry")

db.hm.data$inferred_ancestry <- factor(db.hm.data$inferred_ancestry, levels=c("AFR","AMR","EAS","EUR","SAS"))
db1.hm.data$inferred_ancestry <- factor(db1.hm.data$inferred_ancestry, levels=c("AFR","AMR","EAS","EUR","SAS"))
np.hm.data$inferred_ancestry <- factor(np.hm.data$inferred_ancestry, levels=c("AFR","AMR","EAS","EUR","SAS"))
np1.hm.data$inferred_ancestry <- factor(np1.hm.data$inferred_ancestry, levels=c("AFR","AMR","EAS","EUR","SAS"))

report.levels <- c("American Indian/Alaskan Native","Asian","Black/African American",
			     "Hispanic/Latinx","Native Hawaiian or Other Pacific Islander",
			     "White/Caucasian","Multiracial","Unknown/Not Reported")

db.hm.data$reported_ancestry <- factor(db.hm.data$reported_ancestry, levels=report.levels)
db1.hm.data$reported_ancestry <- factor(db1.hm.data$reported_ancestry, levels=report.levels)
np.hm.data$reported_ancestry <- factor(np.hm.data$reported_ancestry, levels=report.levels)
np1.hm.data$reported_ancestry <- factor(np1.hm.data$reported_ancestry, levels=report.levels)




db.hm.data2 <- db.hm.data %>% group_by(reported_ancestry, inferred_ancestry) %>%
	    tally() %>% ungroup() %>% complete(reported_ancestry, inferred_ancestry, fill = list(n=0)) %>%
	    group_by(reported_ancestry) %>%  mutate(proportion = n / sum(n)) %>%  ungroup()
db1.hm.data2 <- db1.hm.data %>% group_by(reported_ancestry, inferred_ancestry) %>%
	    tally() %>% ungroup() %>% complete(reported_ancestry, inferred_ancestry, fill = list(n=0)) %>%
	    group_by(reported_ancestry) %>%  mutate(proportion = n / sum(n)) %>%  ungroup()
np.hm.data2 <- np.hm.data %>% group_by(reported_ancestry, inferred_ancestry) %>%
	    tally() %>% ungroup() %>% complete(reported_ancestry, inferred_ancestry, fill = list(n=0)) %>%
	    group_by(reported_ancestry) %>%  mutate(proportion = n / sum(n)) %>%  ungroup()
np1.hm.data2 <- np1.hm.data %>% group_by(reported_ancestry, inferred_ancestry) %>%
	    tally() %>% ungroup() %>% complete(reported_ancestry, inferred_ancestry, fill = list(n=0)) %>%
	    group_by(reported_ancestry) %>%  mutate(proportion = n / sum(n)) %>%  ungroup()

	    

db.hm.plt <- ggplot(db.hm.data2, aes(x=reported_ancestry, y=inferred_ancestry, fill = proportion)) +
           geom_tile(color="white", lwd=0.4, linetype=1) +
	   scale_fill_gradient(low="white", high="darkred", labels = scales::percent_format(accuracy = 1), limits = c(0,1)) + 
	   geom_text(aes(label = n), color = ifelse(db.hm.data2$proportion > 0.5, "white", "black"), size=4) +
	   labs(x="Self-reported ancestry", y="Inferred ancestry", fill="% donors") + theme_minimal(base_size=16) +
	   theme(axis.text.x = element_text(angle=90, vjust=1, hjust=1), panel.grid = element_blank())
	   
db1.hm.plt <- ggplot(db1.hm.data2, aes(x=reported_ancestry, y=inferred_ancestry, fill = proportion)) +
           geom_tile(color="white", lwd=0.4, linetype=1) +
	   scale_fill_gradient(low="white", high="darkred", labels = scales::percent_format(accuracy = 1), limits = c(0,1)) + 
	   geom_text(aes(label = n), color = ifelse(db1.hm.data2$proportion > 0.5, "white", "black"), size=4) +
	   labs(x="Self-reported ancestry", y="Inferred ancestry", fill="% donors") + theme_minimal(base_size=16) +
	   theme(axis.text.x = element_text(angle=90, vjust=1, hjust=1), panel.grid = element_blank())

np.hm.plt <- ggplot(np.hm.data2, aes(x=reported_ancestry, y=inferred_ancestry, fill = proportion)) +
           geom_tile(color="white", lwd=0.4, linetype=1) +
	   scale_fill_gradient(low="white", high="darkred", labels = scales::percent_format(accuracy = 1), limits = c(0,1)) + 
	   geom_text(aes(label = n), color = ifelse(np.hm.data2$proportion > 0.5, "white", "black"), size=4) +
	   labs(x="Self-reported ancestry", y="Inferred ancestry", fill="% donors") + theme_minimal(base_size=16) +
	   theme(axis.text.x = element_text(angle=90, vjust=1, hjust=1), panel.grid = element_blank())
	   
np1.hm.plt <- ggplot(np1.hm.data2, aes(x=reported_ancestry, y=inferred_ancestry, fill = proportion)) +
           geom_tile(color="white", lwd=0.4, linetype=1) +
	   scale_fill_gradient(low="white", high="darkred", labels = scales::percent_format(accuracy = 1), limits = c(0,1)) + 
	   geom_text(aes(label = n), color = ifelse(np1.hm.data2$proportion > 0.5, "white", "black"), size=4) +
	   labs(x="Self-reported ancestry", y="Inferred ancestry", fill="% donors") + theme_minimal(base_size=16) +
	   theme(axis.text.x = element_text(angle=90, vjust=1, hjust=1), panel.grid = element_blank())



	   
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestry_heatmap_all_samples_by_repo_v3.pdf")
print(db.hm.plt)
dev.off()
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestry_heatmap_1rep_by_repo_v3.pdf")
print(db1.hm.plt)
dev.off()
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestry_heatmap_all_samples_by_repo_v3.pdf")
print(np.hm.plt)
dev.off()
pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestry_heatmap_1rep_by_repo_v3.pdf")
print(np1.hm.plt)
dev.off()


# PCA plots


diab.pca2 <- merge(diab.anc2, diab.pca)
npod.pca2 <- merge(npod.anc2, npod.pca)
diab1.pca2 <- merge(diab1.anc2, diab.pca)
npod1.pca2 <- merge(npod1.anc2, npod.pca)

names(diab.pca2) <- names(diab1.pca2) <-
                    names(npod.pca2) <-
		    names(npod1.pca2) <- c("IID","batch","V0","Inferred_ancestry","V1","V2","V3","V4","V5","FID",
		                           "ALLELE_CT","DOSAGE","PC1","PC2","PC3","PC4","PC5","PC6","PC7",
					   "PC8","PC9","PC10")



diab.pca2$color <- "#000000"
diab.pca2$color <- ifelse(diab.pca2$Inferred_ancestry == "AFR", "#AA0000", diab.pca2$color)
diab.pca2$color <- ifelse(diab.pca2$Inferred_ancestry == "AMR", "#999900", diab.pca2$color)
diab.pca2$color <- ifelse(diab.pca2$Inferred_ancestry == "EAS", "#00AA00", diab.pca2$color)
diab.pca2$color <- ifelse(diab.pca2$Inferred_ancestry == "EUR", "#0033AA", diab.pca2$color)
diab.pca2$color <- ifelse(diab.pca2$Inferred_ancestry == "SAS", "#AA00AA", diab.pca2$color)

npod.pca2$color <- "#000000"
npod.pca2$color <- ifelse(npod.pca2$Inferred_ancestry == "AFR", "#AA0000", npod.pca2$color)
npod.pca2$color <- ifelse(npod.pca2$Inferred_ancestry == "AMR", "#999900", npod.pca2$color)
npod.pca2$color <- ifelse(npod.pca2$Inferred_ancestry == "EAS", "#00AA00", npod.pca2$color)
npod.pca2$color <- ifelse(npod.pca2$Inferred_ancestry == "EUR", "#0033AA", npod.pca2$color)
npod.pca2$color <- ifelse(npod.pca2$Inferred_ancestry == "SAS", "#AA00AA", npod.pca2$color)

diab1.pca2$color <- "#000000"
diab1.pca2$color <- ifelse(diab1.pca2$Inferred_ancestry == "AFR", "#AA0000", diab1.pca2$color)
diab1.pca2$color <- ifelse(diab1.pca2$Inferred_ancestry == "AMR", "#999900", diab1.pca2$color)
diab1.pca2$color <- ifelse(diab1.pca2$Inferred_ancestry == "EAS", "#00AA00", diab1.pca2$color)
diab1.pca2$color <- ifelse(diab1.pca2$Inferred_ancestry == "EUR", "#0033AA", diab1.pca2$color)
diab1.pca2$color <- ifelse(diab1.pca2$Inferred_ancestry == "SAS", "#AA00AA", diab1.pca2$color)

npod1.pca2$color <- "#000000"
npod1.pca2$color <- ifelse(npod1.pca2$Inferred_ancestry == "AFR", "#AA0000", npod1.pca2$color)
npod1.pca2$color <- ifelse(npod1.pca2$Inferred_ancestry == "AMR", "#999900", npod1.pca2$color)
npod1.pca2$color <- ifelse(npod1.pca2$Inferred_ancestry == "EAS", "#00AA00", npod1.pca2$color)
npod1.pca2$color <- ifelse(npod1.pca2$Inferred_ancestry == "EUR", "#0033AA", npod1.pca2$color)
npod1.pca2$color <- ifelse(npod1.pca2$Inferred_ancestry == "SAS", "#AA00AA", npod1.pca2$color)



plt.diab.pc12 <- ggplot(diab.pca2, aes(x=PC1, y=PC2, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC2") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.diab.pc13 <- ggplot(diab.pca2, aes(x=PC1, y=PC3, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC3") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.diab.pc14 <- ggplot(diab.pca2, aes(x=PC1, y=PC4, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC4") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))

plt.npod.pc12 <- ggplot(npod.pca2, aes(x=PC1, y=PC2, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC2") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.npod.pc13 <- ggplot(npod.pca2, aes(x=PC1, y=PC3, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC3") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.npod.pc14 <- ggplot(npod.pca2, aes(x=PC1, y=PC4, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC4") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))

plt.diab1.pc12 <- ggplot(diab1.pca2, aes(x=PC1, y=PC2, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC2") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.diab1.pc13 <- ggplot(diab1.pca2, aes(x=PC1, y=PC3, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC3") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.diab1.pc14 <- ggplot(diab1.pca2, aes(x=PC1, y=PC4, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC4") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))

plt.npod1.pc12 <- ggplot(npod1.pca2, aes(x=PC1, y=PC2, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC2") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.npod1.pc13 <- ggplot(npod1.pca2, aes(x=PC1, y=PC3, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC3") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))
plt.npod1.pc14 <- ggplot(npod1.pca2, aes(x=PC1, y=PC4, fill=Inferred_ancestry)) + geom_point(aes(color=Inferred_ancestry, shape=Inferred_ancestry), size=3) + theme_minimal(base_size=18) +  xlab("PC1") + ylab("PC4") + scale_color_manual(values = c("AFR" = "#AA0000", "AMR" = "#999900", "EAS" = "#00AA06", "EUR" = "#0033AA", "SAS" = "#AA00AA"))



pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC2_all_by_repo_v3.pdf")
print(plt.diab.pc12)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC3_all_by_repo_v3.pdf")
print(plt.diab.pc13)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC4_all_by_repo_v3.pdf")
print(plt.diab.pc14)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC2_all_by_repo_v3.pdf")
print(plt.npod.pc12)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC3_all_by_repo_v3.pdf")
print(plt.npod.pc13)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC4_all_by_repo_v3.pdf")
print(plt.npod.pc14)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC2_1rep_by_repo_v3.pdf")
print(plt.diab1.pc12)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC3_1rep_by_repo_v3.pdf")
print(plt.diab1.pc13)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_PC1_PC4_1rep_by_repo_v3.pdf")
print(plt.diab1.pc14)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC2_1rep_by_repo_v3.pdf")
print(plt.npod1.pc12)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC3_1rep_by_repo_v3.pdf")
print(plt.npod1.pc13)
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_PC1_PC4_1rep_by_repo_v3.pdf")
print(plt.npod1.pc14)
dev.off()


#######################################################

## Ancestry proportion plots



diab.anc3 <- diab.anc2a
diab1.anc3 <- diab1.anc2a
npod.anc3 <- npod.anc2a
npod1.anc3 <- npod1.anc2a


prop.names <- c("IID","batch","ID","Inferred_ancestry","EUR","AFR","EAS","AMR","SAS","repository","sample_id","clinical_status2","age","age_dx","sex","reported_ancestry","clinical_status")
names(diab.anc3) <- names(diab1.anc3) <- names(npod.anc3) <- names(npod1.anc3) <- prop.names

diab.anc3.tall <- diab.anc3 %>% pivot_longer(cols=c("EUR","AFR","EAS","AMR","SAS"), names_to = "Superpopulation", values_to = "Proportion")
npod.anc3.tall <- npod.anc3 %>% pivot_longer(cols=c("EUR","AFR","EAS","AMR","SAS"), names_to = "Superpopulation", values_to = "Proportion")
diab1.anc3.tall <- diab1.anc3 %>% pivot_longer(cols=c("EUR","AFR","EAS","AMR","SAS"), names_to = "Superpopulation", values_to = "Proportion")
npod1.anc3.tall <- npod1.anc3 %>% pivot_longer(cols=c("EUR","AFR","EAS","AMR","SAS"), names_to = "Superpopulation", values_to = "Proportion")


diab.order <- diab.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry) %>% arrange(as.character(Inferred_ancestry), as.character(reported_ancestry)) %>% pull(ID)
npod.order <- npod.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry) %>% arrange(as.character(Inferred_ancestry), as.character(reported_ancestry)) %>% pull(ID)
diab1.order <- diab1.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry) %>% arrange(as.character(Inferred_ancestry), as.character(reported_ancestry)) %>% pull(ID)
npod1.order <- npod1.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry) %>% arrange(as.character(Inferred_ancestry), as.character(reported_ancestry)) %>% pull(ID)


diab.anc3.tall$ID <- factor(diab.anc3.tall$ID, levels = diab.order)
npod.anc3.tall$ID <- factor(npod.anc3.tall$ID, levels = npod.order)
diab1.anc3.tall$ID <- factor(diab1.anc3.tall$ID, levels = diab1.order)
npod1.anc3.tall$ID <- factor(npod1.anc3.tall$ID, levels = npod1.order)




# Three part plots


diab.meta <- diab.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry)
npod.meta <- npod.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry)
diab1.meta <- diab1.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry)
npod1.meta <- npod1.anc3.tall %>% distinct(ID, Inferred_ancestry, reported_ancestry)


plt.main.diab <- ggplot(diab.anc3.tall, aes(x=ID, y=Proportion, fill=Superpopulation)) +
                 geom_col(width=0.8) + scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) +
                 theme_minimal() + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank()) +
                 labs(y="Ancestral proportion")
plt.main.npod <- ggplot(npod.anc3.tall, aes(x=ID, y=Proportion, fill=Superpopulation)) +
                 geom_col(width=0.8) + scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) +
                 theme_minimal() + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank()) +
                 labs(y="Ancestral proportion")
plt.main.diab1 <- ggplot(diab1.anc3.tall, aes(x=ID, y=Proportion, fill=Superpopulation)) +
                 geom_col(width=0.8) + scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) +
                 theme_minimal() + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank()) +
                 labs(y="Ancestral proportion")
plt.main.npod1 <- ggplot(npod1.anc3.tall, aes(x=ID, y=Proportion, fill=Superpopulation)) +
                 geom_col(width=0.8) + scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) +
                 theme_minimal() + theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank()) +
                 labs(y="Ancestral proportion")


plt.row1.diab <- ggplot() + geom_tile(data=diab.meta, aes(x=ID, y="Inferred ancestry", fill=Inferred_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")


plt.row2.diab <- ggplot() + geom_tile(data=diab.meta, aes(x=ID, y="Self-reported ancestry", fill=reported_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("White/Caucasian"="#5533AA",                      
                                       "Hispanic/Latinx"= "#999955",              
 				       "Black/African American"="#AA5555",
				       "Multiracial"="#000000", 
				       "American Indian/Alaskan Native"="#EE8855",
				       "Unknown/Not Reported"="#AAAAAA",
				       "Asian"="550A55",
				       "Native Hawaiian or Other Pacific Islander"="#5506AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")

plt.row1.npod <- ggplot() + geom_tile(data=npod.meta, aes(x=ID, y="Inferred ancestry", fill=Inferred_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")


plt.row2.npod <- ggplot() + geom_tile(data=npod.meta, aes(x=ID, y="Self-reported ancestry", fill=reported_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("White/Caucasian"="#5533AA",                      
                                       "Hispanic/Latinx"= "#999955",              
 				       "Black/African American"="#AA5555",
				       "Multiracial"="#000000", 
				       "American Indian/Alaskan Native"="#EE8855",
				       "Unknown/Not Reported"="#AAAAAA",
				       "Asian"="550A55",
				       "Native Hawaiian or Other Pacific Islander"="#5506AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")


plt.row1.diab1 <- ggplot() + geom_tile(data=diab1.meta, aes(x=ID, y="Inferred ancestry", fill=Inferred_ancestry), color= "white", linewidth=0) +
                 scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")


plt.row2.diab1 <- ggplot() + geom_tile(data=diab1.meta, aes(x=ID, y="Self-reported ancestry", fill=reported_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("White/Caucasian"="#5533AA",                      
                                       "Hispanic/Latinx"= "#999955",              
 				       "Black/African American"="#AA5555",
				       "Multiracial"="#000000", 
				       "American Indian/Alaskan Native"="#EE8855",
				       "Unknown/Not Reported"="#AAAAAA",
				       "Asian"="550A55",
				       "Native Hawaiian or Other Pacific Islander"="#5506AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")

plt.row1.npod1 <- ggplot() + geom_tile(data=npod1.meta, aes(x=ID, y="Inferred ancestry", fill=Inferred_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("AFR" = "#AA0000","AMR" = "#999900","EAS" = "#00AA06","EUR" = "#0033AA","SAS" = "#AA00AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank(), legend.position = "none")


plt.row2.npod1 <- ggplot() + geom_tile(data=npod1.meta, aes(x=ID, y="Self-reported ancestry", fill=reported_ancestry), color = "white", linewidth=0) +
                 scale_fill_manual(values = c("White/Caucasian"="#5533AA",                      
                                       "Hispanic/Latinx"= "#999955",              
 				       "Black/African American"="#AA5555",
				       "Multiracial"="#000000", 
				       "American Indian/Alaskan Native"="#EE8855",
				       "Unknown/Not Reported"="#AAAAAA",
				       "Asian"="550A55",
				       "Native Hawaiian or Other Pacific Islander"="#5506AA")) + 
                 theme_minimal() + theme(axis.text.x = element_blank(),axis.title.x = element_blank(),axis.title.y = element_blank(),panel.grid = element_blank())






#png("/orange/brusko/jrbnewman/nPOD_WES/all_wes_data/DiaBank_ancestral_porportions.png", width=2400, height=600)
#print(p_main / p_row / p_row2 + plot_layout(heights = c(5,1,1)))
#dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestral_porportions_all_repo_v3.pdf")
print(plt.main.diab / plt.row1.diab / plt.row2.diab + plot_layout(heights = c(5,1,1)))
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestral_porportions_all_repo_v3.pdf")
print(plt.main.npod / plt.row1.npod / plt.row2.npod + plot_layout(heights = c(5,1,1)))
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestral_porportions_1rep_repo_v3.pdf")
print(plt.main.diab1 / plt.row1.diab1 / plt.row2.diab1 + plot_layout(heights = c(5,1,1)))
dev.off()

pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestral_porportions_1rep_repo_v3.pdf")
print(plt.main.npod1 / plt.row1.npod1 / plt.row2.npod1 + plot_layout(heights = c(5,1,1)))
dev.off()

ggsave("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestral_porportions_1rep_repo_row1_A.pdf", plot=plt.row2.diab1)
ggsave("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestral_porportions_1rep_repo_row1_A.pdf", plot=plt.row2.npod1)
ggsave("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_ancestral_porportions_1rep_repo_row2_A.pdf", plot=plt.row2.diab1)
ggsave("/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_ancestral_porportions_1rep_repo_row2_A.pdf", plot=plt.row2.npod1)

