
library(data.table)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(patchwork)
library(ggrastr)


chip.design <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/kinship_design_file.txt")
db.samples <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_all.txt")
np.samples <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all.txt")


# Prep
king.1k <- data.table::fread("/orange/brusko/jrbnewman/DiaBank_GWAS/text_output/1000G_kinship.kin")
king.1k <- king.1k[,c("ID1","ID2","Kinship")]
king.1k$repo <- "1000G"

# Prep DiaBank
king.diab <- data.table::fread("/orange/brusko/jrbnewman/DiaBank_GWAS/text_output/king.kin")
king.diab <- king.diab[,c("ID1","ID2","Kinship")]

names(king.diab) <- c("ID1A","ID2A","Kinship")

king.diab2 <- merge(chip.design, king.diab, by=c("ID1A","ID2A"), all.y=T)

db.samples$IDv2 <- paste0(db.samples$ID,"_",db.samples$ID)
np.samples$IDv2 <- paste0(np.samples$ID,"_",np.samples$ID)

king.diab2$ID1_repo <- "None"
king.diab2$ID2_repo <- "None"

king.diab2$ID1_repo <- ifelse(king.diab2$ID1A %in% db.samples$IDv2, "DiaBank", king.diab2$ID1_repo)
king.diab2$ID1_repo <- ifelse(king.diab2$ID1A %in% np.samples$IDv2, "nPOD", king.diab2$ID1_repo)
king.diab2$ID2_repo <- ifelse(king.diab2$ID2A %in% db.samples$IDv2, "DiaBank", king.diab2$ID2_repo)
king.diab2$ID2_repo <- ifelse(king.diab2$ID2A %in% np.samples$IDv2, "nPOD", king.diab2$ID2_repo)


table(king.diab2$repo)
king.diab2$repo <- ifelse(king.diab2$ID1_repo == "DiaBank" & king.diab2$ID2_repo == "DiaBank", "DiaBank", king.diab2$repo)
king.diab2$repo <- ifelse(king.diab2$ID1_repo == "nPOD" & king.diab2$ID2_repo == "nPOD", "nPOD", king.diab2$repo)
table(king.diab2$repo)


# remove DiaBank x nPOD comparisons

king.diab3 <- king.diab2[(king.diab2$ID1_repo =="DiaBank" & king.diab2$ID2_repo == "DiaBank") |
			 (king.diab2$ID1_repo =="nPOD" & king.diab2$ID2_repo == "nPOD"),]


king.diab4 <- rbind(king.diab3, king.1k, fill=TRUE)


king.diab4$InfRel <- "MZ/TechRep"
king.diab4$InfRel <- ifelse(king.diab4$Kinship < 0.354, "1DR", king.diab4$InfRel)
king.diab4$InfRel <- ifelse(king.diab4$Kinship < 0.177, "2DR", king.diab4$InfRel)
king.diab4$InfRel <- ifelse(king.diab4$Kinship < 0.089, "3DR", king.diab4$InfRel)
king.diab4$InfRel <- ifelse(king.diab4$Kinship < 0.044, "4DR", king.diab4$InfRel)
king.diab4$InfRel <- ifelse(king.diab4$Kinship < 0.022, "Unrelated", king.diab4$InfRel)


table(king.diab4$repo)

king.all <- king.diab4 %>%
            mutate(relationship = case_when(
	    # 1000 Genomes
		   repo == "1000G" & InfRel == "1DR" ~ "1000 Genomes - 1DR",
		   repo == "1000G" & InfRel == "2DR" ~ "1000 Genomes - 2DR",
		   repo == "1000G" & InfRel == "3DR" ~ "1000 Genomes - 3DR",
		   repo == "1000G" & InfRel == "4DR" ~ "1000 Genomes - 4DR",
		   repo == "1000G" & InfRel == "Unrelated" ~ "1000 Genomes - Unrelated",
		   repo == "DiaBank" & type == "MZ/Dup" ~ "DiaBank - MZ/TechReps",
		   repo == "DiaBank" & type == "1DR x T1D" ~ "DiaBank - T1D x 1DR",
		   repo == "DiaBank" & type == "2DR x T1D" ~ "DiaBank - T1D x 2DR",
		   repo == "DiaBank"  ~ "DiaBank - Unrelated",	     
		   repo == "nPOD" & type == "MZ/Dup" ~ "nPOD - Duplicates",
		   repo == "nPOD" & type == "1DR x T1D" ~ "nPOD - T1D x 1DR",
		   repo == "nPOD" & type == "2DR x T1D" ~ "nPOD - T1D x 2DR",
 		   repo == "nPOD"  ~ "nPOD - Unrelated",	
		   TRUE ~ "Other"))	

table(king.all$relationship)
table(king.all$type)

king.all <- king.all[!king.all$type %in% c("1DR x 1DR","1DR x 2DR","ND x ND","2DR x 2DR","T1D x T1D",
					   "ND x 1DR","ND x 2DR","ND x T1D","1DR x T2D","T1D x T2D",
					   "T1D x Other","1DR x Other","ND x T2D","Other x Other",
					   "T2D x T2D","2DR x Other","ND x Other"),]



table(king.all$relationship)


rel.levels <- c("1000 Genomes - 1DR","1000 Genomes - 2DR","1000 Genomes - 3DR","1000 Genomes - 4DR","1000 Genomes - Unrelated",
		"DiaBank - MZ/TechReps","DiaBank - T1D x 1DR","DiaBank - T1D x 2DR","DiaBank - Unrelated",
		"nPOD - Duplicates","nPOD - Unrelated")

king.all$relationship <- factor(king.all$relationship, levels = rel.levels)
     
stat <- king.all %>%  kruskal.test(Kinship ~ relationship)
effect <- king.all %>% kruskal_effsize(Kinship ~ relationship)
posthoc <- king.all %>%  dunn_test(Kinship ~ relationship,
             p.adjust.method="fdr", effect.size=T) %>%  p_format(p.col = "p.adj", digits=4, accuracy = 0.0001,
	     leading.zero = TRUE, new.col=T) %>%  add_significance() %>% add_xy_position(x = "relationship", step.increase=1) 




# 2. Generate your plot
plt <- ggplot(king.all, aes(x = relationship, y = Kinship)) +
  geom_boxplot(outliers=FALSE) +
  theme_minimal(base_size=16) +
  ylim(-1,NA) +
  xlab("Relationship") +
  ylab("Kinship coeff") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    text = element_text(size=16)
  ) +
  # 3. Add the exact calculated statistics layer manually
  stat_pvalue_manual(posthoc, label = "p.adj.format", hide.ns = FALSE, size = 4.5,
  inherit.aes = FALSE) + 
coord_cartesian(clip = "off")


plt2 <- ggplot(king.all, aes(x = relationship, y = Kinship)) +
  geom_boxplot(outliers=FALSE) +
  theme_minimal(base_size=16) +
  ylim(-1,NA) +
  xlab("Relationship") +
  ylab("Kinship coeff") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    text = element_text(size=16)
  ) +
  # 3. Add the exact calculated statistics layer manually
  stat_pvalue_manual(posthoc, label = "p.adj.format", hide.ns = TRUE, size = 4.5,
  inherit.aes = FALSE) + 
coord_cartesian(clip = "off")


plt3 <- ggplot(king.all, aes(x = relationship, y = Kinship)) +
  geom_boxplot(outliers=FALSE) +
  theme_minimal(base_size=16) +
  ylim(-1,NA) +
  xlab("Relationship") +
  ylab("Kinship coeff") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    text = element_text(size=16)
  ) +
  # 3. Add the exact calculated statistics layer manually
  #stat_pvalue_manual(posthoc, label = "p.adj.format", hide.ns = TRUE, size = 4.5,
  #inherit.aes = FALSE) + 
coord_cartesian(clip = "off")

plt3




pdf("/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_nPOD_1000G_kinship_by_repo.pdf")
print(plt3)
dev.off()

posthoc_flat <- data.frame(lapply(posthoc, as.character), stringsAsFactors=FALSE)


write.table(posthoc_flat, "/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_nPOD_1000G_kinship_by_repo_tests.txt", quote=F, sep="\t", row.names=F)

