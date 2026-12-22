library(dplyr)
library(tidyr)
library(data.table)

demos <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/demographics_design_file.txt")
db.all <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_all.txt")
db.1rep <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_diabank_one_rep.txt")
np.all <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_all.txt")
np.1rep <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_one_rep.txt")
np.wes2 <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_npod_wes2.txt")
np.wes2$ID <- as.character(np.wes2$ID)
chip <- data.table::fread("/blue/brusko/jrbnewman/DiaBank_GWAS/metadata/samples_with_ufdichip.txt")

demos2 <- demos[demos$sample_id %in% chip$ID,]

diabank.all <- demos2[demos2$sample_id %in% db.all$ID,]
diabank.1rep <- demos2[demos2$sample_id %in% db.1rep$ID,]
npod.all <- demos2[demos2$sample_id %in% np.all$ID,]
npod.1rep <- demos2[demos2$sample_id %in% np.1rep$ID,]
npod.wes2 <- demos[demos$sample_id %in% np.wes2$ID,]


demographics_table <- function(meta) {

    # N per group
    cases <- meta %>%
             group_by(clinical_status_for_plots) %>%
       	     summarize(N = n(), .groups="drop")
    cases.t <- meta %>% summarize(N = n(), .groups="drop")
	
    cases.t$clinical_status_for_plots <- "Total"
    cases <- rbind(cases,cases.t)	 	 

    # count M / F / Unk per status
    sex <- meta %>%
        group_by(clinical_status_for_plots, sex) %>%
	summarize(Frequency = n(), .groups = "drop") %>%
	pivot_wider(names_from = sex, values_from = Frequency, values_fill = 0)

    sex.t <- meta %>%
        group_by(sex) %>%
	summarize(Frequency = n(), .groups = "drop") %>%
	pivot_wider(names_from = sex, values_from = Frequency, values_fill = 0)
    sex.t$clinical_status_for_plots <- "Total"
    sex <- rbind(sex,sex.t)

    # Count racial demo by status
    race <-  meta %>%
        group_by(clinical_status_for_plots, reported_ancestry) %>%
	summarize(Frequency = n(), .groups = "drop") %>%
	pivot_wider(names_from = reported_ancestry, values_from = Frequency, values_fill = 0)

    race.t <-  meta %>%
        group_by(reported_ancestry) %>%
	summarize(Frequency = n(), .groups = "drop") %>%
	pivot_wider(names_from = reported_ancestry, values_from = Frequency, values_fill = 0)
    race.t$clinical_status_for_plots <- "Total"
    race <- rbind(race,race.t)


    # Calc median and IQR of age by status
    age <- meta %>%
       group_by(clinical_status_for_plots) %>%
       summarize(
                 age_median = quantile(age, 0.5, na.rm=T),
		 age_Q1 = quantile(age, 0.25, na.rm=T),
		 age_Q3 = quantile(age, 0.75, na.rm=T),
		 age_nonmiss = sum(!is.na(age))
		 )
    age.t <- meta %>%
       summarize(
                 age_median = quantile(age, 0.5, na.rm=T),
		 age_Q1 = quantile(age, 0.25, na.rm=T),
		 age_Q3 = quantile(age, 0.75, na.rm=T),
		 age_nonmiss = sum(!is.na(age))
		 )
    age.t$clinical_status_for_plots <- "Total"
    age <- rbind(age,age.t)
		 		 
    # Calc median and IQR of Dx age
    hx <- meta %>%
       group_by(clinical_status_for_plots) %>%
       summarize(
                 dx_median = quantile(age_dx, 0.5, na.rm=T),
		 dx_Q1 = quantile(age_dx, 0.25, na.rm=T),
		 dx_Q3 = quantile(age_dx, 0.75, na.rm=T),
		 dx_nonmiss = sum(!is.na(age_dx))
		 )

    demo1 <- merge(x=cases, y=sex, by="clinical_status_for_plots", all.x=T, all.y=T)
    demo2 <- merge(x=demo1, y=race, by="clinical_status_for_plots", all.x=T, all.y=T)
    demo3 <- merge(x=demo2, y=age, by="clinical_status_for_plots", all.x=T, all.y=T)
    demo4 <- merge(x=demo3, y=hx, by="clinical_status_for_plots", all.x=T, all.y=T)

    # Reorder rows to be similar to original nPOD/genotyping paper
    row_order <- c("AAb- ND","AAb- High HbA1c","AAb- 1DR","AAb- 2DR","sAAb+","mAAb+","T1D","T2D",
            "Monogenic Diabetes","Gestational Diabetes","Cystic Fibrosis",
	    "Gastric Bypass","Transplant","Other - Diabetes","Other - No Diabetes",
	    "Total")
    row_order2 <- intersect(row_order, unique(demo4$clinical_status_for_plots))
    demo.orders <- demo4[order(factor(demo4$clinical_status_for_plots, levels = row_order2)),]

    demo.orders$age_w_iqr <- ifelse(!is.na(demo.orders$age_median),
                         paste0(sprintf("%.2f", demo.orders$age_median),
                                " [",
			        sprintf("%.2f", demo.orders$age_Q1),
			        " - ",
			        sprintf("%.2f", demo.orders$age_Q3),
			        "], N = ",
				demo.orders$age_nonmiss), "")

    demo.orders$age_dx_w_iqr <- ifelse(!is.na(demo.orders$dx_median),
                         paste0(sprintf("%.2f", demo.orders$dx_median),
                                " [",
			        sprintf("%.2f", demo.orders$dx_Q1),
			        " - ",
			        sprintf("%.2f", demo.orders$dx_Q3),
			        "], N = ",
				demo.orders$dx_nonmiss), "")

    col.order <- c("clinical_status_for_plots","N","Female","Male",
               "American Indian/Alaskan Native","Asian","Black/African American","Hispanic/Latinx",
	       "Native Hawaiian or Other Pacific Islander","White/Caucasian","Multiracial","Unknown/Not Reported","age_w_iqr","age_dx_w_iqr")

    col.order2 <- intersect(col.order, colnames(demo.orders))

    demo.reorder <- demo.orders[,col.order2]
}


db.all.table <- demographics_table(diabank.all)
db.1rep.table <- demographics_table(diabank.1rep)
np.all.table <- demographics_table(npod.all)
np.1rep.table <- demographics_table(npod.1rep)
np.wes2.table <- demographics_table(npod.wes2)

write.table(db.all.table, "/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_UFDIchip_all_demographics_table_by_repo_v2.csv", sep="\t", row.names=F)
write.table(np.all.table, "/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_UFDIchip_all_demographics_table_by_repo_v2.csv", sep="\t", row.names=F)
write.table(db.1rep.table, "/blue/brusko/jrbnewman/DiaBank_GWAS/DiaBank_UFDIchip_1rep_demographics_table_by_repo_v2.csv", sep="\t", row.names=F)
write.table(np.1rep.table, "/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_UFDIchip_1rep_demographics_table_by_repo_v2.csv", sep="\t", row.names=F)
write.table(np.wes2.table, "/blue/brusko/jrbnewman/DiaBank_GWAS/nPOD_WES2_demographics_table_by_repo_v2.csv", sep="\t", row.names=F)

