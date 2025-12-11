usePackage <- function(p) 
{
  if (!is.element(p, installed.packages()[,1]))
    install.packages(p, dep = TRUE)
  library(p, character.only = TRUE)
}

usePackage("eeptools")
usePackage("DataCombine")
usePackage("dplyr")
usePackage("stringr")
usePackage("lubridate")
usePackage("aod")
usePackage("sp")
usePackage("raster")
usePackage("spdep")
usePackage("ggplot2")
usePackage("tidyr")
usePackage("reshape2")
usePackage("grid")
usePackage("gridExtra")
usePackage("devtools")
usePackage("gplots")
usePackage("htmlwidgets")
usePackage("shiny")
usePackage("knitr")
usePackage("latticeExtra")
usePackage("lme4")
usePackage("R2HTML")
usePackage("lmtest")
usePackage("MASS")
usePackage("AER")
usePackage("data.table")
usePackage("mgcv") 
usePackage("compiler")
usePackage("parallel")
usePackage("boot")
usePackage("lattice")
usePackage("effects")
usePackage("sjPlot")
usePackage("plyr")
usePackage("visreg")
usePackage("cowplot")
usePackage("classInt")
usePackage("splitstackshape")
usePackage("RColorBrewer")
usePackage("BurStMisc")
usePackage("radarchart")
usePackage("plotrix")
usePackage("rgl")
usePackage("plotly")
usePackage("CRTSize")
usePackage("plm")
usePackage("emmeans")
usePackage("epitools")
usePackage("vroom")
usePackage("tictoc")
usePackage("bayesbio")
usePackage("fst")
usePackage("tibble")

#Functions
 #Standard error					
se<- function(x) sd(x)/sqrt(length(x))

#Non-clustered proportions + CIs
summ_se_tab <- function(x) {
					means <- mean(x)
					ses <- se(x)
						ci_lower <- means - (ses*1.96)
						ci_upper <- means + (ses*1.96)
							summ_ses_tabs <- round(data.frame(mean=means, lower_ci=ci_lower, upper_ci=ci_upper),digits=4)*100
							return(summ_ses_tabs)
							}
							
#Non-clustered proportions + CIs + others
summ_se_tab_full <- function(x) {
					means <- mean(x)
					mins <- min(x)
					maxs <- max(x)
					meds <- median(x)
					ses <- se(x)
						ci_lower <- means - (ses*1.96)
						ci_upper <- means + (ses*1.96)
							summ_ses_tabs <- round(data.frame(mean=means, lower_ci=ci_lower, upper_ci=ci_upper,median=meds,min=mins,max=maxs),digits=4)
							return(summ_ses_tabs)
							}		

trim <- function (x) gsub("^\\s+|\\s+$", "", x)


#ETHNICITY
tic()
	ethnicitycodes <- vroom("P:\\APPLICATION\\APPENDIX_9_ETHNICITY_CODES.txt")
		toc()
			str(ethnicitycodes)
				head(ethnicitycodes)
				nrow(ethnicitycodes) 
					
	#Minor cleaning
		names(ethnicitycodes) <- tolower(names(ethnicitycodes))
			names(ethnicitycodes)[3] <- "summarised_ethnicity"	
			
#COMORBIDITY
#ELIXHAUSER
	tic()
		elixhausercodes <- vroom("P:\\APPLICATION\\APPENDIX_11_ELIXHAUSER_MORBIDITY_METHOD_CODES.txt")
			toc() 
				elixhausercodes <- data.frame(elixhausercodes)
					str(elixhausercodes)
						head(elixhausercodes)
						nrow(elixhausercodes) 
						
	#Minor cleaning
		names(elixhausercodes) <- tolower(names(elixhausercodes))
			names(elixhausercodes)[3] <- "comorbidity_category"	
	
	#Also need to extract Charlson and combine - partial overlap between both
		#charlson
			tic()
				charlstoncodes <- vroom("P:\\APPLICATION\\APPENDIX_10_CHARLSTON_MORBIDITY_INDEX_CODES.txt")
					toc() 
						charlstoncodes <- data.frame(charlstoncodes)
							str(charlstoncodes)
								head(charlstoncodes)
								nrow(charlstoncodes) 
								
	#Minor cleaning
		names(charlstoncodes) <- tolower(names(charlstoncodes))
			names(charlstoncodes)[3] <- "comorbidity_category"	
			names(charlstoncodes)[4] <- "comorbidity_score"	
				
	#Need to combine both
		elixhausercodes <- subset(elixhausercodes, select=c("readcode", "readterm", "comorbidity_category"))
		charlstoncodes <- subset(charlstoncodes, select=c("readcode", "readterm", "comorbidity_category"))
			combo_comorbid_codes <- rbind(elixhausercodes, charlstoncodes)
				nrow(combo_comorbid_codes) 2990
				head(combo_comorbid_codes)
					combo_comorbid_codes <- unique(combo_comorbid_codes)					
						nrow(combo_comorbid_codes) 0816
			
	#Extract categories
		combo_comorbid_codes_cats <- data.frame(table(combo_comorbid_codes$comorbidity_category))
			names(combo_comorbid_codes_cats)[1] <- "comorbidity_category"
				combo_comorbid_codes_cats$Freq <- NULL
					#Reference = https://www.sciencedirect.com/science/article/pii/S0895435610003446
					combo_comorbid_codes_cats$combined_comorbidity_score <- c(1,1,0,1,0,1,1,2,1,2,0,0,1,0,1,1,-1,-1,0,0,1,0,5,5,0,0,0,0,0,0,0,1,1,1,2,0,0,0,0,2)
						#fwrite(combo_comorbid_codes_cats, "P:\\APPLICATION\\COMBINED_COMORBIDITY_SCORES.csv")
				
	#merge on overall codes
	combo_comorbid_codes2 <- combo_comorbid_codes %>%
								left_join(combo_comorbid_codes_cats, by="comorbidity_category")
									
#FLU AT RISK
	#focus on COPD, chronic cardiac, asthma, CKD and pregnancy
tic()
	fluatriskcodes <- vroom("P:\\APPLICATION\\APPENDIX_1_FLU_AT_RISK_CODES.txt")
		toc()
			fluatriskcodes <- data.frame(fluatriskcodes)
				str(fluatriskcodes)
					head(fluatriskcodes)
					nrow(fluatriskcodes) 
					
	#Minor cleaning
		names(fluatriskcodes) <- tolower(names(fluatriskcodes))
			names(fluatriskcodes)[3] <- "flu_at_risk_category"	

#consmedcodeid
	medcode <- vroom("P:\\Aurum_Lookups_2021_12\\202112_EMISMedicalDictionary.txt")
						#Empty release table - DELETE
							medcode$Release <- NULL
							
					#Adjust column names
						names(medcode)[1] <- "consmedcodeid"
						
					#Lower case column names
						names(medcode) <- tolower(names(medcode))
						
#These are ready to merge
#OBSERVATION
#Load all files in each extract, then merge at the end
obvs_exta_file_list <- data.frame(list.files(path="P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\Observation"))
	setwd("P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\Observation\\")
	
#Need to batch the list - memory limit exceeded in one batch
	n <- nrow(obvs_exta_file_list)
		n #work out division needed and add 1
			chunk <- (n/4)+1
			r  <- rep(1:ceiling(n/chunk),each=chunk)[1:n]
					obvs_exta_file_list2 <- split(obvs_exta_file_list,r)

		#batch1
		obvs_exta_file_list_batch1 <- obvs_exta_file_list2$'1'
			obvs_exta_file_list_batch1 <- obvs_exta_file_list_batch1[,1]
		#batch2
		obvs_exta_file_list_batch2 <- obvs_exta_file_list2$'2'
			obvs_exta_file_list_batch2 <- obvs_exta_file_list_batch2[,1]
		#batch3
		obvs_exta_file_list_batch3 <- obvs_exta_file_list2$'3'
			obvs_exta_file_list_batch3 <- obvs_exta_file_list_batch3[,1]
		#batch4
		obvs_exta_file_list_batch4 <- obvs_exta_file_list2$'4'
			obvs_exta_file_list_batch4 <- obvs_exta_file_list_batch4[,1]

		#batch1
		tic()
    file_list <- lapply(obvs_exta_file_list_batch1, read_fst)
	obvs_exta_file1_batch1 <- 
  bind_rows(file_list) %>% 
  as_tibble()
		toc() 
					str(obvs_exta_file1_batch1)
					head(obvs_exta_file1_batch1)
					nrow(obvs_exta_file1_batch1) 
				
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch1$NA_obsdate <- ifelse(is.na(obvs_exta_file1_batch1$obsdate), 1, 0) 
				obvs_exta_file1_batch1$obsdate <- ifelse(is.na(obvs_exta_file1_batch1$obsdate), "01/01/1900", as.character(obvs_exta_file1_batch1$obsdate))
					obvs_exta_file1_batch1$NA_obsdate <- NULL		
						obvs_exta_file1_batch1$obsdate <- dmy(obvs_exta_file1_batch1$obsdate)
							min(obvs_exta_file1_batch1$obsdate) #outliers
							max(obvs_exta_file1_batch1$obsdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch1$NA_enterdate <- ifelse(is.na(obvs_exta_file1_batch1$enterdate), 1, 0) 
				obvs_exta_file1_batch1$enterdate <- ifelse(is.na(obvs_exta_file1_batch1$enterdate), "01/01/1900", as.character(obvs_exta_file1_batch1$enterdate))
					obvs_exta_file1_batch1$NA_enterdate <- NULL		
						obvs_exta_file1_batch1$enterdate <- dmy(obvs_exta_file1_batch1$enterdate)
							min(obvs_exta_file1_batch1$enterdate) #outliers
							max(obvs_exta_file1_batch1$enterdate) #outliers
	
	#MERGES	
	#Merge with medcode
	obvs_exta_file1_batch1 <- obvs_exta_file1_batch1 %>%
								inner_join(medcode, by=c("medcodeid"="consmedcodeid"))
		nrow(obvs_exta_file1_batch1) #
			
	#ethnicity
	#Merge with abcodes
		obvs_batch1_ethnicity_merge <- obvs_exta_file1_batch1 %>%
											inner_join(ethnicitycodes[,c("medcodeid", "summarised_ethnicity")], by="medcodeid")
			nrow(obvs_batch1_ethnicity_merge) 
			length(unique(obvs_batch1_ethnicity_merge$patid)) 			

		#remove columns
		obvs_batch1_ethnicity_merge$enterdate <- NULL
		obvs_batch1_ethnicity_merge$staffid <- NULL
		obvs_batch1_ethnicity_merge$parentobsid <- NULL
		obvs_batch1_ethnicity_merge$medcodeid <- NULL
		obvs_batch1_ethnicity_merge$value <- NULL
		obvs_batch1_ethnicity_merge$numunitid <- NULL
		obvs_batch1_ethnicity_merge$obstypeid <- NULL
		obvs_batch1_ethnicity_merge$numrangelow <- NULL
		obvs_batch1_ethnicity_merge$numrangehigh <- NULL
		obvs_batch1_ethnicity_merge$probobsid <- NULL
		obvs_batch1_ethnicity_merge$obsid <- NULL
		obvs_batch1_ethnicity_merge$pracid <- NULL
		
		#Summarise this down further for merging
		obvs_batch1_ethnicity_merge_slim <- subset(obvs_batch1_ethnicity_merge, select=c("patid", "summarised_ethnicity"))
			obvs_batch1_ethnicity_merge_slim <- unique(obvs_batch1_ethnicity_merge_slim)
				nrow(obvs_batch1_ethnicity_merge_slim)
					length(unique(obvs_batch1_ethnicity_merge_slim$patid))
						#Concatenate rows after rbind of all observation batches
			
	#combined comorbidity
	obvs_batch1_combined_comorbidity_merge <- obvs_exta_file1_batch1 %>%
											inner_join(combo_comorbid_codes2[,c("readcode", "comorbidity_category","combined_comorbidity_score")], by=c("cleansedreadcode"="readcode"))
			nrow(obvs_batch1_combined_comorbidity_merge) 
			length(unique(obvs_batch1_combined_comorbidity_merge$patid)) 						

		#remove columns
		obvs_batch1_combined_comorbidity_merge$enterdate <- NULL
		obvs_batch1_combined_comorbidity_merge$staffid <- NULL
		obvs_batch1_combined_comorbidity_merge$parentobsid <- NULL
		obvs_batch1_combined_comorbidity_merge$medcodeid <- NULL
		obvs_batch1_combined_comorbidity_merge$value <- NULL
		obvs_batch1_combined_comorbidity_merge$numunitid <- NULL
		obvs_batch1_combined_comorbidity_merge$obstypeid <- NULL
		obvs_batch1_combined_comorbidity_merge$numrangelow <- NULL
		obvs_batch1_combined_comorbidity_merge$numrangehigh <- NULL
		obvs_batch1_combined_comorbidity_merge$probobsid <- NULL
		obvs_batch1_combined_comorbidity_merge$obsid <- NULL
		obvs_batch1_combined_comorbidity_merge$pracid <- NULL
				

	#fluatrisk
	obvs_batch1_fluatrisk_merge <- obvs_exta_file1_batch1 %>%
											inner_join(fluatriskcodes[,c("medcodeid", "flu_at_risk_category")], by="medcodeid")
			nrow(obvs_batch1_fluatrisk_merge) 488058
			length(unique(obvs_batch1_fluatrisk_merge$patid)) 5978						

		#remove columns
		obvs_batch1_fluatrisk_merge$enterdate <- NULL
		obvs_batch1_fluatrisk_merge$staffid <- NULL
		obvs_batch1_fluatrisk_merge$parentobsid <- NULL
		obvs_batch1_fluatrisk_merge$medcodeid <- NULL
		obvs_batch1_fluatrisk_merge$value <- NULL
		obvs_batch1_fluatrisk_merge$numunitid <- NULL
		obvs_batch1_fluatrisk_merge$obstypeid <- NULL
		obvs_batch1_fluatrisk_merge$numrangelow <- NULL
		obvs_batch1_fluatrisk_merge$numrangehigh <- NULL
		obvs_batch1_fluatrisk_merge$probobsid <- NULL
		obvs_batch1_fluatrisk_merge$obsid <- NULL
		obvs_batch1_fluatrisk_merge$pracid <- NULL
				
	#clean up
		rm(obvs_batch1_ethnicity_merge)
		rm(obvs_exta_file1_batch1)
			gc()

#batch2
tic()
file_list <- lapply(obvs_exta_file_list_batch2, read_fst)
obvs_exta_file1_batch2<- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
					str(obvs_exta_file1_batch2)
					head(obvs_exta_file1_batch2)
					nrow(obvs_exta_file1_batch2) 
				
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch2$NA_obsdate <- ifelse(is.na(obvs_exta_file1_batch2$obsdate), 1, 0) 
				obvs_exta_file1_batch2$obsdate <- ifelse(is.na(obvs_exta_file1_batch2$obsdate), "01/01/1900", as.character(obvs_exta_file1_batch2$obsdate))
					obvs_exta_file1_batch2$NA_obsdate <- NULL		
						obvs_exta_file1_batch2$obsdate <- dmy(obvs_exta_file1_batch2$obsdate)
							min(obvs_exta_file1_batch2$obsdate) #outliers
							max(obvs_exta_file1_batch2$obsdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch2$NA_enterdate <- ifelse(is.na(obvs_exta_file1_batch2$enterdate), 1, 0) 
				obvs_exta_file1_batch2$enterdate <- ifelse(is.na(obvs_exta_file1_batch2$enterdate), "01/01/1900", as.character(obvs_exta_file1_batch2$enterdate))
					obvs_exta_file1_batch2$NA_enterdate <- NULL		
						obvs_exta_file1_batch2$enterdate <- dmy(obvs_exta_file1_batch2$enterdate)
							min(obvs_exta_file1_batch2$enterdate) #outliers
							max(obvs_exta_file1_batch2$enterdate) #outliers
	
	#MERGES	
	#Merge with medcode
	obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
								inner_join(medcode, by=c("medcodeid"="consmedcodeid"))
		nrow(obvs_exta_file1_batch2) 
			
	#ethnicity
	#Merge with abcodes
		obvs_batch2_ethnicity_merge <- obvs_exta_file1_batch2 %>%
											inner_join(ethnicitycodes[,c("medcodeid", "summarised_ethnicity")], by="medcodeid")
			nrow(obvs_batch2_ethnicity_merge) 
			length(unique(obvs_batch2_ethnicity_merge$patid)) 					

		#remove columns
		obvs_batch2_ethnicity_merge$enterdate <- NULL
		obvs_batch2_ethnicity_merge$staffid <- NULL
		obvs_batch2_ethnicity_merge$parentobsid <- NULL
		obvs_batch2_ethnicity_merge$medcodeid <- NULL
		obvs_batch2_ethnicity_merge$value <- NULL
		obvs_batch2_ethnicity_merge$numunitid <- NULL
		obvs_batch2_ethnicity_merge$obstypeid <- NULL
		obvs_batch2_ethnicity_merge$numrangelow <- NULL
		obvs_batch2_ethnicity_merge$numrangehigh <- NULL
		obvs_batch2_ethnicity_merge$probobsid <- NULL
		obvs_batch2_ethnicity_merge$obsid <- NULL
		obvs_batch2_ethnicity_merge$pracid <- NULL
		
		#Summarise this down further for merging
		obvs_batch2_ethnicity_merge_slim <- subset(obvs_batch2_ethnicity_merge, select=c("patid", "summarised_ethnicity"))
			obvs_batch2_ethnicity_merge_slim <- unique(obvs_batch2_ethnicity_merge_slim)
				nrow(obvs_batch2_ethnicity_merge_slim) 
					length(unique(obvs_batch2_ethnicity_merge_slim$patid)) 
						#Concatenate rows after rbind of all observation batches
			
	#combined comorbidity
	obvs_batch2_combined_comorbidity_merge <- obvs_exta_file1_batch2 %>%
											inner_join(combo_comorbid_codes2[,c("readcode", "comorbidity_category","combined_comorbidity_score")], by=c("cleansedreadcode"="readcode"))
			nrow(obvs_batch2_combined_comorbidity_merge) 
			length(unique(obvs_batch2_combined_comorbidity_merge$patid)) 						

		#remove columns
		obvs_batch2_combined_comorbidity_merge$enterdate <- NULL
		obvs_batch2_combined_comorbidity_merge$staffid <- NULL
		obvs_batch2_combined_comorbidity_merge$parentobsid <- NULL
		obvs_batch2_combined_comorbidity_merge$medcodeid <- NULL
		obvs_batch2_combined_comorbidity_merge$value <- NULL
		obvs_batch2_combined_comorbidity_merge$numunitid <- NULL
		obvs_batch2_combined_comorbidity_merge$obstypeid <- NULL
		obvs_batch2_combined_comorbidity_merge$numrangelow <- NULL
		obvs_batch2_combined_comorbidity_merge$numrangehigh <- NULL
		obvs_batch2_combined_comorbidity_merge$probobsid <- NULL
		obvs_batch2_combined_comorbidity_merge$obsid <- NULL
		obvs_batch2_combined_comorbidity_merge$pracid <- NULL
				

	#fluatrisk
	obvs_batch2_fluatrisk_merge <- obvs_exta_file1_batch2 %>%
											inner_join(fluatriskcodes[,c("medcodeid", "flu_at_risk_category")], by="medcodeid")
			nrow(obvs_batch2_fluatrisk_merge) 466261
			length(unique(obvs_batch2_fluatrisk_merge$patid)) 5119						

		#remove columns
		obvs_batch2_fluatrisk_merge$enterdate <- NULL
		obvs_batch2_fluatrisk_merge$staffid <- NULL
		obvs_batch2_fluatrisk_merge$parentobsid <- NULL
		obvs_batch2_fluatrisk_merge$medcodeid <- NULL
		obvs_batch2_fluatrisk_merge$value <- NULL
		obvs_batch2_fluatrisk_merge$numunitid <- NULL
		obvs_batch2_fluatrisk_merge$obstypeid <- NULL
		obvs_batch2_fluatrisk_merge$numrangelow <- NULL
		obvs_batch2_fluatrisk_merge$numrangehigh <- NULL
		obvs_batch2_fluatrisk_merge$probobsid <- NULL
		obvs_batch2_fluatrisk_merge$obsid <- NULL
		obvs_batch2_fluatrisk_merge$pracid <- NULL
				
	#clean up
		rm(obvs_batch2_ethnicity_merge)
		rm(obvs_exta_file1_batch2)
			gc()

#batch3
tic()
file_list <- lapply(obvs_exta_file_list_batch3, read_fst)
obvs_exta_file1_batch3<- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
					str(obvs_exta_file1_batch3)
					head(obvs_exta_file1_batch3)
					nrow(obvs_exta_file1_batch3) 
				
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch3$NA_obsdate <- ifelse(is.na(obvs_exta_file1_batch3$obsdate), 1, 0) 
				obvs_exta_file1_batch3$obsdate <- ifelse(is.na(obvs_exta_file1_batch3$obsdate), "01/01/1900", as.character(obvs_exta_file1_batch3$obsdate))
					obvs_exta_file1_batch3$NA_obsdate <- NULL		
						obvs_exta_file1_batch3$obsdate <- dmy(obvs_exta_file1_batch3$obsdate)
							min(obvs_exta_file1_batch3$obsdate) #outliers
							max(obvs_exta_file1_batch3$obsdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch3$NA_enterdate <- ifelse(is.na(obvs_exta_file1_batch3$enterdate), 1, 0) 
				obvs_exta_file1_batch3$enterdate <- ifelse(is.na(obvs_exta_file1_batch3$enterdate), "01/01/1900", as.character(obvs_exta_file1_batch3$enterdate))
					obvs_exta_file1_batch3$NA_enterdate <- NULL		
						obvs_exta_file1_batch3$enterdate <- dmy(obvs_exta_file1_batch3$enterdate)
							min(obvs_exta_file1_batch3$enterdate) #outliers
							max(obvs_exta_file1_batch3$enterdate) #outliers
	
	#MERGES	
	#Merge with medcode
	obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
								inner_join(medcode, by=c("medcodeid"="consmedcodeid"))
		nrow(obvs_exta_file1_batch3) 
		
	#ethnicity
	#Merge with abcodes
		obvs_batch3_ethnicity_merge <- obvs_exta_file1_batch3 %>%
											inner_join(ethnicitycodes[,c("medcodeid", "summarised_ethnicity")], by="medcodeid")
			nrow(obvs_batch3_ethnicity_merge) 
			length(unique(obvs_batch3_ethnicity_merge$patid)) 						

		#remove columns
		obvs_batch3_ethnicity_merge$enterdate <- NULL
		obvs_batch3_ethnicity_merge$staffid <- NULL
		obvs_batch3_ethnicity_merge$parentobsid <- NULL
		obvs_batch3_ethnicity_merge$medcodeid <- NULL
		obvs_batch3_ethnicity_merge$value <- NULL
		obvs_batch3_ethnicity_merge$numunitid <- NULL
		obvs_batch3_ethnicity_merge$obstypeid <- NULL
		obvs_batch3_ethnicity_merge$numrangelow <- NULL
		obvs_batch3_ethnicity_merge$numrangehigh <- NULL
		obvs_batch3_ethnicity_merge$probobsid <- NULL
		obvs_batch3_ethnicity_merge$obsid <- NULL
		obvs_batch3_ethnicity_merge$pracid <- NULL
		
		#Summarise this down further for merging
		obvs_batch3_ethnicity_merge_slim <- subset(obvs_batch3_ethnicity_merge, select=c("patid", "summarised_ethnicity"))
			obvs_batch3_ethnicity_merge_slim <- unique(obvs_batch3_ethnicity_merge_slim)
				nrow(obvs_batch3_ethnicity_merge_slim) 
					length(unique(obvs_batch3_ethnicity_merge_slim$patid)) 
						#Concatenate rows after rbind of all observation batches
			
	#combined comorbidity
	obvs_batch3_combined_comorbidity_merge <- obvs_exta_file1_batch3 %>%
											inner_join(combo_comorbid_codes2[,c("readcode", "comorbidity_category","combined_comorbidity_score")], by=c("cleansedreadcode"="readcode"))
			nrow(obvs_batch3_combined_comorbidity_merge) 
			length(unique(obvs_batch3_combined_comorbidity_merge$patid)) 						

		#remove columns
		obvs_batch3_combined_comorbidity_merge$enterdate <- NULL
		obvs_batch3_combined_comorbidity_merge$staffid <- NULL
		obvs_batch3_combined_comorbidity_merge$parentobsid <- NULL
		obvs_batch3_combined_comorbidity_merge$medcodeid <- NULL
		obvs_batch3_combined_comorbidity_merge$value <- NULL
		obvs_batch3_combined_comorbidity_merge$numunitid <- NULL
		obvs_batch3_combined_comorbidity_merge$obstypeid <- NULL
		obvs_batch3_combined_comorbidity_merge$numrangelow <- NULL
		obvs_batch3_combined_comorbidity_merge$numrangehigh <- NULL
		obvs_batch3_combined_comorbidity_merge$probobsid <- NULL
		obvs_batch3_combined_comorbidity_merge$obsid <- NULL
		obvs_batch3_combined_comorbidity_merge$pracid <- NULL
				
	#fluatrisk
	obvs_batch3_fluatrisk_merge <- obvs_exta_file1_batch3 %>%
											inner_join(fluatriskcodes[,c("medcodeid", "flu_at_risk_category")], by="medcodeid")
			nrow(obvs_batch3_fluatrisk_merge) 442857
			length(unique(obvs_batch3_fluatrisk_merge$patid)) 4814						

		#remove columns
		obvs_batch3_fluatrisk_merge$enterdate <- NULL
		obvs_batch3_fluatrisk_merge$staffid <- NULL
		obvs_batch3_fluatrisk_merge$parentobsid <- NULL
		obvs_batch3_fluatrisk_merge$medcodeid <- NULL
		obvs_batch3_fluatrisk_merge$value <- NULL
		obvs_batch3_fluatrisk_merge$numunitid <- NULL
		obvs_batch3_fluatrisk_merge$obstypeid <- NULL
		obvs_batch3_fluatrisk_merge$numrangelow <- NULL
		obvs_batch3_fluatrisk_merge$numrangehigh <- NULL
		obvs_batch3_fluatrisk_merge$probobsid <- NULL
		obvs_batch3_fluatrisk_merge$obsid <- NULL
		obvs_batch3_fluatrisk_merge$pracid <- NULL
				
	#clean up
		rm(obvs_batch3_ethnicity_merge)
		rm(obvs_exta_file1_batch3)
			gc()

#batch4
tic()
file_list <- lapply(obvs_exta_file_list_batch4, read_fst)
obvs_exta_file1_batch4 <- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
					str(obvs_exta_file1_batch4)
					head(obvs_exta_file1_batch4)
					nrow(obvs_exta_file1_batch4) 
				
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch4$NA_obsdate <- ifelse(is.na(obvs_exta_file1_batch4$obsdate), 1, 0) 
				obvs_exta_file1_batch4$obsdate <- ifelse(is.na(obvs_exta_file1_batch4$obsdate), "01/01/1900", as.character(obvs_exta_file1_batch4$obsdate))
					obvs_exta_file1_batch4$NA_obsdate <- NULL		
						obvs_exta_file1_batch4$obsdate <- dmy(obvs_exta_file1_batch4$obsdate)
							min(obvs_exta_file1_batch4$obsdate) #outliers
							max(obvs_exta_file1_batch4$obsdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch4$NA_enterdate <- ifelse(is.na(obvs_exta_file1_batch4$enterdate), 1, 0) 
				obvs_exta_file1_batch4$enterdate <- ifelse(is.na(obvs_exta_file1_batch4$enterdate), "01/01/1900", as.character(obvs_exta_file1_batch4$enterdate))
					obvs_exta_file1_batch4$NA_enterdate <- NULL		
						obvs_exta_file1_batch4$enterdate <- dmy(obvs_exta_file1_batch4$enterdate)
							min(obvs_exta_file1_batch4$enterdate) #outliers
							max(obvs_exta_file1_batch4$enterdate) #outliers
	
	#MERGES	
	#Merge with medcode
	obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
								inner_join(medcode, by=c("medcodeid"="consmedcodeid"))
		nrow(obvs_exta_file1_batch4) 
			
	#ethnicity
	#Merge with abcodes
		obvs_batch4_ethnicity_merge <- obvs_exta_file1_batch4 %>%
											inner_join(ethnicitycodes[,c("medcodeid", "summarised_ethnicity")], by="medcodeid")
			nrow(obvs_batch4_ethnicity_merge) 
			length(unique(obvs_batch4_ethnicity_merge$patid)) 			

		#remove columns
		obvs_batch4_ethnicity_merge$enterdate <- NULL
		obvs_batch4_ethnicity_merge$staffid <- NULL
		obvs_batch4_ethnicity_merge$parentobsid <- NULL
		obvs_batch4_ethnicity_merge$medcodeid <- NULL
		obvs_batch4_ethnicity_merge$value <- NULL
		obvs_batch4_ethnicity_merge$numunitid <- NULL
		obvs_batch4_ethnicity_merge$obstypeid <- NULL
		obvs_batch4_ethnicity_merge$numrangelow <- NULL
		obvs_batch4_ethnicity_merge$numrangehigh <- NULL
		obvs_batch4_ethnicity_merge$probobsid <- NULL
		obvs_batch4_ethnicity_merge$obsid <- NULL
		obvs_batch4_ethnicity_merge$pracid <- NULL
		
		#Summarise this down further for merging
		obvs_batch4_ethnicity_merge_slim <- subset(obvs_batch4_ethnicity_merge, select=c("patid", "summarised_ethnicity"))
			obvs_batch4_ethnicity_merge_slim <- unique(obvs_batch4_ethnicity_merge_slim)
				nrow(obvs_batch4_ethnicity_merge_slim) 
					length(unique(obvs_batch4_ethnicity_merge_slim$patid)) 
						#Concatenate rows after rbind of all observation batches
			
	#combined comorbidity
	obvs_batch4_combined_comorbidity_merge <- obvs_exta_file1_batch4 %>%
											inner_join(combo_comorbid_codes2[,c("readcode", "comorbidity_category","combined_comorbidity_score")], by=c("cleansedreadcode"="readcode"))
			nrow(obvs_batch4_combined_comorbidity_merge) 
			length(unique(obvs_batch4_combined_comorbidity_merge$patid)) 					

		#remove columns
		obvs_batch4_combined_comorbidity_merge$enterdate <- NULL
		obvs_batch4_combined_comorbidity_merge$staffid <- NULL
		obvs_batch4_combined_comorbidity_merge$parentobsid <- NULL
		obvs_batch4_combined_comorbidity_merge$medcodeid <- NULL
		obvs_batch4_combined_comorbidity_merge$value <- NULL
		obvs_batch4_combined_comorbidity_merge$numunitid <- NULL
		obvs_batch4_combined_comorbidity_merge$obstypeid <- NULL
		obvs_batch4_combined_comorbidity_merge$numrangelow <- NULL
		obvs_batch4_combined_comorbidity_merge$numrangehigh <- NULL
		obvs_batch4_combined_comorbidity_merge$probobsid <- NULL
		obvs_batch4_combined_comorbidity_merge$obsid <- NULL
		obvs_batch4_combined_comorbidity_merge$pracid <- NULL
				
	#fluatrisk
	obvs_batch4_fluatrisk_merge <- obvs_exta_file1_batch4 %>%
											inner_join(fluatriskcodes[,c("medcodeid", "flu_at_risk_category")], by="medcodeid")
			nrow(obvs_batch4_fluatrisk_merge) 251435
			length(unique(obvs_batch4_fluatrisk_merge$patid)) 						

		#remove columns
		obvs_batch4_fluatrisk_merge$enterdate <- NULL
		obvs_batch4_fluatrisk_merge$staffid <- NULL
		obvs_batch4_fluatrisk_merge$parentobsid <- NULL
		obvs_batch4_fluatrisk_merge$medcodeid <- NULL
		obvs_batch4_fluatrisk_merge$value <- NULL
		obvs_batch4_fluatrisk_merge$numunitid <- NULL
		obvs_batch4_fluatrisk_merge$obstypeid <- NULL
		obvs_batch4_fluatrisk_merge$numrangelow <- NULL
		obvs_batch4_fluatrisk_merge$numrangehigh <- NULL
		obvs_batch4_fluatrisk_merge$probobsid <- NULL
		obvs_batch4_fluatrisk_merge$obsid <- NULL
		obvs_batch4_fluatrisk_merge$pracid <- NULL
				
	#clean up
		rm(obvs_batch4_ethnicity_merge)
		rm(obvs_exta_file1_batch4)
			gc()


	#bind all together
		#ethnicity
		exta_obvs_ethnicity_merge <- rbind(obvs_batch1_ethnicity_merge_slim, obvs_batch2_ethnicity_merge_slim,
											obvs_batch3_ethnicity_merge_slim, obvs_batch4_ethnicity_merge_slim)
			nrow(exta_obvs_ethnicity_merge) 
		
		#comorbidity
		exta_obvs_comorbidity_merge <- rbind(obvs_batch1_combined_comorbidity_merge, obvs_batch2_combined_comorbidity_merge,
											obvs_batch3_combined_comorbidity_merge, obvs_batch4_combined_comorbidity_merge)		
			nrow(exta_obvs_comorbidity_merge) 
			
		#fluatrisk
		exta_obvs_fluatrisk_merge <- rbind(obvs_batch1_fluatrisk_merge, obvs_batch2_fluatrisk_merge,
											obvs_batch3_fluatrisk_merge, obvs_batch4_fluatrisk_merge)		
			nrow(exta_obvs_fluatrisk_merge) 
		
	#clean up
		rm(obvs_batch1_ethnicity_merge_slim)
		rm(obvs_batch2_ethnicity_merge_slim)
		rm(obvs_batch3_ethnicity_merge_slim)
		rm(obvs_batch4_ethnicity_merge_slim)
		rm(obvs_batch1_combined_comorbidity_merge)
		rm(obvs_batch2_combined_comorbidity_merge)
		rm(obvs_batch3_combined_comorbidity_merge)
		rm(obvs_batch4_combined_comorbidity_merge)
		rm(obvs_batch1_fluatrisk_merge)
		rm(obvs_batch2_fluatrisk_merge)
		rm(obvs_batch3_fluatrisk_merge)
		rm(obvs_batch4_fluatrisk_merge)
		rm(charlstoncodes)
		rm(combo_comorbid_codes)
		rm(combo_comorbid_codes_cats)
		rm(combo_comorbid_codes2)
		rm(elixhausercodes)
		rm(ethnicitycodes)
		rm(fluatriskcodes)
		rm(medcode)
			gc()

#Load in master file
	tic()
	flu_vaccine_seasons2 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE2.txt")
		toc() 
		nrow(flu_vaccine_seasons2) 
		length(unique(flu_vaccine_seasons2$patientid)) 
		
#ETHNICITY
	#Nearly all patients covered in dataset, but not all
	#more rows than patients, suggesting double but not duplicated values			
		exta_obvs_ethnicity_merge2 <- unique(exta_obvs_ethnicity_merge)	
		exta_obvs_ethnicity_merge2 <- data.table(exta_obvs_ethnicity_merge2)
			exta_obvs_ethnicity_merge2 <- exta_obvs_ethnicity_merge2[, lapply(.SD, paste0, collapse=", "), by=c("patid")]	
				exta_obvs_ethnicity_merge2$summarised_ethnicity = sapply(exta_obvs_ethnicity_merge2$summarised_ethnicity, function(x)
						paste(sort(unique(as.character(unlist(strsplit(x, "[\\,] "))))), collapse = ", "))						
							nrow(exta_obvs_ethnicity_merge2) 83893
							names(exta_obvs_ethnicity_merge2)[1] <- "patientid"
								#Quite a few mixed still
			
		#Remove , unknown and unknown,
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("Unknown[\\,]", "", exta_obvs_ethnicity_merge2$summarised_ethnicity)
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("[\\,] Unknown", "", exta_obvs_ethnicity_merge2$summarised_ethnicity)
		#Remove other
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("Other[\\,]", "", exta_obvs_ethnicity_merge2$summarised_ethnicity)
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("[\\,] Other", "", exta_obvs_ethnicity_merge2$summarised_ethnicity)
		#Trim
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- trim(exta_obvs_ethnicity_merge2$summarised_ethnicity)
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("  ", " ", exta_obvs_ethnicity_merge2$summarised_ethnicity)
			exta_obvs_ethnicity_merge2$summarised_ethnicity <- gsub("  ", " ", exta_obvs_ethnicity_merge2$summarised_ethnicity)
		
		#If mixed in field, whole field = mixed
			exta_obvs_ethnicity_merge2$mixed <- ifelse(grepl("[\\,]", exta_obvs_ethnicity_merge2$summarised_ethnicity), 1, 0)	
				exta_obvs_ethnicity_merge2$summarised_ethnicity <- ifelse(exta_obvs_ethnicity_merge2$mixed==1, "Mixed", exta_obvs_ethnicity_merge2$summarised_ethnicity)
					exta_obvs_ethnicity_merge2$mixed <- NULL
			
		#Time independent variable, so doesn't need fitting into seasons						
		#Merge with master file
		flu_vaccine_seasons3 <- flu_vaccine_seasons2 %>%
									left_join(exta_obvs_ethnicity_merge2, by="patientid")
			nrow(flu_vaccine_seasons3) 

		#Fill in blanks
		flu_vaccine_seasons3$summarised_ethnicity[is.na(flu_vaccine_seasons3$summarised_ethnicity)] <- "Unknown"
			
#COMORBIDITY		
	#observation flu vaccine season - 12 month window
	exta_obvs_comorbidity_merge_season_year <- exta_obvs_comorbidity_merge
	exta_obvs_comorbidity_merge_season_year$obs_year <- format(exta_obvs_comorbidity_merge_season_year$obsdate, "%Y")
		exta_obvs_comorbidity_merge_season_year$season_split <- strftime(exta_obvs_comorbidity_merge_season_year$obsdate, format="2012-%m-%d")
			exta_obvs_comorbidity_merge_season_year$new_season <- ifelse(exta_obvs_comorbidity_merge_season_year$season_split<="2012-08-31", as.numeric(exta_obvs_comorbidity_merge_season_year$obs_year)-1, as.numeric(exta_obvs_comorbidity_merge_season_year$obs_year))
				exta_obvs_comorbidity_merge_season_year$flu_season <- paste(exta_obvs_comorbidity_merge_season_year$new_season, "season", sep="_")
			
	#Clean up
		exta_obvs_comorbidity_merge_season_year$season_split <- NULL
		exta_obvs_comorbidity_merge_season_year$obs_year <- NULL
					
	#Same routine as below
		exta_obvs_comorbidity_merge_season_year$consid <- NULL
			exta_obvs_comorbidity_merge_season_year$obsdate <- NULL
			exta_obvs_comorbidity_merge_season_year$observations <- NULL
			exta_obvs_comorbidity_merge_season_year$originalreadcode <- NULL
			exta_obvs_comorbidity_merge_season_year$cleansedreadcode <- NULL
			exta_obvs_comorbidity_merge_season_year$term <- NULL
			exta_obvs_comorbidity_merge_season_year$snomedctconceptid <- NULL
			exta_obvs_comorbidity_merge_season_year$snomedctdescriptionid <- NULL
				exta_obvs_comorbidity_merge_season_year <- unique(exta_obvs_comorbidity_merge_season_year)
					nrow(exta_obvs_comorbidity_merge_season_year) 
					#spread dataset to wide
					tic()
					exta_obvs_comorbidity_merge_season_year2 <- exta_obvs_comorbidity_merge_season_year %>% 
																	spread(comorbidity_category, combined_comorbidity_score)
						toc() 
						names(exta_obvs_comorbidity_merge_season_year2)[1] <- "patientid"
						exta_obvs_comorbidity_merge_season_year2 <- exta_obvs_comorbidity_merge_season_year2[order(exta_obvs_comorbidity_merge_season_year2$patientid, exta_obvs_comorbidity_merge_season_year2$flu_season, decreasing=FALSE),]				
							exta_obvs_comorbidity_merge_season_year2[is.na(exta_obvs_comorbidity_merge_season_year2)] <- 0
								names(exta_obvs_comorbidity_merge_season_year2) <- gsub(" ", "_", names(exta_obvs_comorbidity_merge_season_year2))
								names(exta_obvs_comorbidity_merge_season_year2) <- gsub("/", "_", names(exta_obvs_comorbidity_merge_season_year2))
								names(exta_obvs_comorbidity_merge_season_year2) <- gsub("-", "_", names(exta_obvs_comorbidity_merge_season_year2))
								names(exta_obvs_comorbidity_merge_season_year2) <- gsub("[\\(]", "", names(exta_obvs_comorbidity_merge_season_year2))
								names(exta_obvs_comorbidity_merge_season_year2) <- gsub("[\\)]", "", names(exta_obvs_comorbidity_merge_season_year2))
							#Now need to construct calculation logic
								#Most are simple addition, which need specific calculation?
									#Most are simple addition, which need specific calculation?
											#liver disease
									table(exta_obvs_comorbidity_merge_season_year2$Mild_liver_disease, exta_obvs_comorbidity_merge_season_year2$Moderate_or_severe_liver_disease) #nothing
									#diabetes
									table(exta_obvs_comorbidity_merge_season_year2$Diabetes_uncomplicated, exta_obvs_comorbidity_merge_season_year2$Diabetes_with_end_organ_damage) #nothing								
									#metastatic cancer and metastatic solid tumour
									table(exta_obvs_comorbidity_merge_season_year2$Metastatic_cancer, exta_obvs_comorbidity_merge_season_year2$Metastatic_solid_tumour)
										#Significant crossover, correct this
										exta_obvs_comorbidity_merge_season_year2$Metastatic_solid_tumour <- ifelse(exta_obvs_comorbidity_merge_season_year2$Metastatic_cancer==5, 0, exta_obvs_comorbidity_merge_season_year2$Metastatic_solid_tumour)	
									#Rheumatic_disease and 	Rheumatoid_arthritis_and_collagen_diseases
									table(exta_obvs_comorbidity_merge_season_year2$Rheumatic_disease, exta_obvs_comorbidity_merge_season_year2$Rheumatoid_arthritis_and_collagen_diseases) #nothing			
																										
		#26 theoretical maximum without age considered
			exta_obvs_comorbidity_merge_season_year2$combined_sum_comorbidity_score <- rowSums(exta_obvs_comorbidity_merge_season_year2[,c(4:43)])
				table(exta_obvs_comorbidity_merge_season_year2$combined_sum_comorbidity_score)
						#Checks out - general reduction and no odd clusters
				
	#Clean up
		exta_obvs_comorbidity_merge_season_year2$new_season <- NULL
	
	#save full file, but only merge in score into main dataset	
	#Write
		fwrite(exta_obvs_comorbidity_merge_season_year2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_combined_score_processed_flu_season_12months_COMPLETE.txt")
				
	#Merge with master file
		flu_vaccine_seasons4 <- flu_vaccine_seasons3 %>%
									left_join(exta_obvs_comorbidity_merge_season_year2[,c("patientid","flu_season","combined_sum_comorbidity_score")], by=c("patientid", "flu_season"))
			nrow(flu_vaccine_seasons4) 

		#Fill in missing values - carrying over from last known season first
			flu_vaccine_seasons5 <- flu_vaccine_seasons4 %>% 
										dplyr::group_by(patientid) %>% 
										fill(c(69), .direction="down")

		#Add a zero to remaining NAs (never comorbid patients)
			flu_vaccine_seasons5$nas <- ifelse(is.na(flu_vaccine_seasons5$combined_sum_comorbidity_score), 1, 0)
				table(flu_vaccine_seasons5$nas) 			
					flu_vaccine_seasons5$combined_sum_comorbidity_score[is.na(flu_vaccine_seasons5$combined_sum_comorbidity_score)] <- 0
						flu_vaccine_seasons5$nas <- NULL

		#clean up
			rm(exta_obvs_comorbidity_merge)
			rm(exta_obvs_comorbidity_merge_season_year)
			rm(exta_obvs_comorbidity_merge_season_year2)
			rm(exta_obvs_ethnicity_merge)
			rm(exta_obvs_ethnicity_merge2)
			rm(extract1_ethnicity_combos)
			rm(flu_vaccine_seasons2)
			rm(flu_vaccine_seasons3)
				gc()				

#fluatrisk
	#observation flu vaccine season - 12 month window
	exta_obvs_fluatrisk_merge_season_year <- exta_obvs_fluatrisk_merge
	exta_obvs_fluatrisk_merge_season_year$obs_year <- format(exta_obvs_fluatrisk_merge_season_year$obsdate, "%Y")
		exta_obvs_fluatrisk_merge_season_year$season_split <- strftime(exta_obvs_fluatrisk_merge_season_year$obsdate, format="2012-%m-%d")
			exta_obvs_fluatrisk_merge_season_year$new_season <- ifelse(exta_obvs_fluatrisk_merge_season_year$season_split<="2012-08-31", as.numeric(exta_obvs_fluatrisk_merge_season_year$obs_year)-1, as.numeric(exta_obvs_fluatrisk_merge_season_year$obs_year))
				exta_obvs_fluatrisk_merge_season_year$flu_season <- paste(exta_obvs_fluatrisk_merge_season_year$new_season, "season", sep="_")
			
	#Clean up
		exta_obvs_fluatrisk_merge_season_year$season_split <- NULL
		exta_obvs_fluatrisk_merge_season_year$obs_year <- NULL
					
	#Same routine as below
		exta_obvs_fluatrisk_merge_season_year$consid <- NULL
		exta_obvs_fluatrisk_merge_season_year$observations <- NULL
		exta_obvs_fluatrisk_merge_season_year$originalreadcode <- NULL
		exta_obvs_fluatrisk_merge_season_year$cleansedreadcode <- NULL
		exta_obvs_fluatrisk_merge_season_year$term <- NULL
		exta_obvs_fluatrisk_merge_season_year$snomedctconceptid <- NULL
		exta_obvs_fluatrisk_merge_season_year$snomedctdescriptionid <- NULL
			exta_obvs_fluatrisk_merge_season_year$obsdate <- NULL
			exta_obvs_fluatrisk_merge_season_year$new_season <- NULL
				exta_obvs_fluatrisk_merge_season_year <- unique(exta_obvs_fluatrisk_merge_season_year)
					nrow(exta_obvs_fluatrisk_merge_season_year) 
					exta_obvs_fluatrisk_merge_season_year$flu_at_risk_score <- 1
					tic()
					exta_obvs_fluatrisk_merge_season_year2 <- exta_obvs_fluatrisk_merge_season_year %>% 
																	spread(flu_at_risk_category, flu_at_risk_score)
						toc() 
						names(exta_obvs_fluatrisk_merge_season_year2)[1] <- "patientid"
						exta_obvs_fluatrisk_merge_season_year2 <- exta_obvs_fluatrisk_merge_season_year2[order(exta_obvs_fluatrisk_merge_season_year2$patientid, exta_obvs_fluatrisk_merge_season_year2$flu_season, decreasing=FALSE),]				
							exta_obvs_fluatrisk_merge_season_year2[is.na(exta_obvs_fluatrisk_merge_season_year2)] <- 0
																																	
		#Maximum is 9
			exta_obvs_fluatrisk_merge_season_year2$flu_at_risk_count <- rowSums(exta_obvs_fluatrisk_merge_season_year2[,c(3:11)])
				table(exta_obvs_fluatrisk_merge_season_year2$flu_at_risk_count)
						#Seems reasonable
		
	#Merge with master file
		flu_vaccine_seasons6 <- flu_vaccine_seasons5 %>%
									left_join(exta_obvs_fluatrisk_merge_season_year2, by=c("patientid", "flu_season"))
			nrow(flu_vaccine_seasons6) 
		
	#Do a copy down for NAs... and new calculation	
		#Exclude pregnancy
			flu_vaccine_seasons7 <- flu_vaccine_seasons6 %>% 
										dplyr::group_by(patientid) %>% 
										fill(c(70:77), .direction="down")
				#Add a zero to NAs (pregnancy - logic)
					flu_vaccine_seasons7$Pregnancy[is.na(flu_vaccine_seasons7$Pregnancy)] <- 0
					
				#Add a zero to NAs	- no flu at risk cases
					flu_vaccine_seasons7$Chronic_heart_disease[is.na(flu_vaccine_seasons7$Chronic_heart_disease)] <- 0
					flu_vaccine_seasons7$Chronic_liver_disease[is.na(flu_vaccine_seasons7$Chronic_liver_disease)] <- 0
					flu_vaccine_seasons7$Chronic_neurological_disease[is.na(flu_vaccine_seasons7$Chronic_neurological_disease)] <- 0
					flu_vaccine_seasons7$Chronic_renal_disease[is.na(flu_vaccine_seasons7$Chronic_renal_disease)] <- 0
					flu_vaccine_seasons7$Chronic_respiratory_disease[is.na(flu_vaccine_seasons7$Chronic_respiratory_disease)] <- 0
					flu_vaccine_seasons7$Diabetes[is.na(flu_vaccine_seasons7$Diabetes)] <- 0
					flu_vaccine_seasons7$Immunosuppression[is.na(flu_vaccine_seasons7$Immunosuppression)] <- 0
					flu_vaccine_seasons7$Morbid_obesity[is.na(flu_vaccine_seasons7$Morbid_obesity)] <- 0
						
				#Repeat counts
					flu_vaccine_seasons7$flu_at_risk_count <- rowSums(flu_vaccine_seasons7[,c(70:78)])
					flu_vaccine_seasons7$flu_at_risk_presence <- ifelse(flu_vaccine_seasons7$flu_at_risk_count>0, 1, 0)
						flu_vaccine_seasons7$nas <- ifelse(is.na(flu_vaccine_seasons7$flu_at_risk_count), 1, 0)
		
	#clean up
		rm(exta_obvs_fluatrisk_merge)
		rm(exta_obvs_fluatrisk_merge_season_year)
		rm(exta_obvs_fluatrisk_merge_season_year2)
		rm(flu_vaccine_seasons4)
		rm(flu_vaccine_seasons5)
		rm(flu_vaccine_seasons6)
			gc()
	
	#re-order columns
		flu_vaccine_seasons8 <- subset(flu_vaccine_seasons7, select=c(1:5,68,6:18,69:80,19:67))
			names(flu_vaccine_seasons8) <- tolower(names(flu_vaccine_seasons8))
			
	#Write
		fwrite(flu_vaccine_seasons8, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE3.txt")
		
###########################################################################################################
###########################################################################################################
###########################################################################################################
#END