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
				#obvs_exta_file1_batch1 <- data.frame(obvs_exta_file1_batch1)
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

			#Some messy dates - clean once all combined
			#Also some dates after study period - remove (CHECK LAST STUDY DATE ON PROTOCOL)
	
	#Need to put in obstype to be able to ID influenza immunisations that can only be ID'd via obstype_description
		#obstype
	obstype <- vroom("P:\\Aurum_Lookups_2021_12\\ObsType.txt")
	
					#Adjust column names
						names(obstype)[2] <- "obstype_description"
									
					#Merge with consults
						obvs_exta_file1_batch1 <- obvs_exta_file1_batch1 %>%
														left_join(obstype, by="obstypeid") 
							head(obvs_exta_file1_batch1)
							nrow(obvs_exta_file1_batch1) 
	
		#need medcode merging in
		medcode <- vroom("P:\\Aurum_Lookups_2021_12\\202112_EMISMedicalDictionary.txt")
						#Empty release table - DELETE
							medcode$Release <- NULL
								nrow(medcode) 
gc()
					#Lower case column names
						names(medcode) <- tolower(names(medcode))
	
		#Merge with consults
						obvs_exta_file1_batch1 <- obvs_exta_file1_batch1 %>%
														left_join(medcode, by="medcodeid") 
							head(obvs_exta_file1_batch1)
							nrow(obvs_exta_file1_batch1) 
		
#Merge with codes
#respiratory codes
tic()
	respiratory_infectioncodes <- vroom("P:\\APPLICATION\\APPENDIX_2_RESPIRATORY_INFECTION_CODES.txt")
		toc()
			str(respiratory_infectioncodes)
				head(respiratory_infectioncodes)
				nrow(respiratory_infectioncodes) 
					
	#Minor cleaning
		names(respiratory_infectioncodes) <- tolower(names(respiratory_infectioncodes))
			names(respiratory_infectioncodes)[3] <- "respiratory_infection_category"	
				respiratory_infectioncodes$respiratory_infection <- 1
				
	#Merge with abcodes
		script_batch1_respiratory_infection_merge <- obvs_exta_file1_batch1 %>%
														inner_join(respiratory_infectioncodes[,c("medcodeid", "respiratory_infection", "respiratory_infection_category")], by="medcodeid")	
			str(script_batch1_respiratory_infection_merge)
					head(script_batch1_respiratory_infection_merge)
					nrow(script_batch1_respiratory_infection_merge) 							
					length(unique(script_batch1_respiratory_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch1_respiratory_infection_slim <- subset(script_batch1_respiratory_infection_merge, select=c("patid", "obsdate","respiratory_infection", "respiratory_infection_category"))
			script_batch1_respiratory_infection_slim <- unique(script_batch1_respiratory_infection_slim)
				nrow(script_batch1_respiratory_infection_slim) 
					length(unique(script_batch1_respiratory_infection_slim$patid)) 
						script_batch1_respiratory_infection_slim <- script_batch1_respiratory_infection_slim[order(script_batch1_respiratory_infection_slim$patid, script_batch1_respiratory_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals
gc()
#UTI codes
tic()
	urinary_tract_infectioncodes <- vroom("P:\\APPLICATION\\APPENDIX_3_URINARY_TRACT_INFECTION_CODES.txt")
		toc()
			str(urinary_tract_infectioncodes)
				head(urinary_tract_infectioncodes)
				nrow(urinary_tract_infectioncodes) 
					
	#Minor cleaning
		names(urinary_tract_infectioncodes) <- tolower(names(urinary_tract_infectioncodes))
			urinary_tract_infectioncodes$urinary_tract_infection <- 1	
			
	#Merge with abcodes
		script_batch1_urinary_tract_infection_merge <- obvs_exta_file1_batch1 %>%
														inner_join(urinary_tract_infectioncodes[,c("medcodeid", "urinary_tract_infection")], by="medcodeid")			
			str(script_batch1_urinary_tract_infection_merge)
				head(script_batch1_urinary_tract_infection_merge)
				nrow(script_batch1_urinary_tract_infection_merge) 							
				length(unique(script_batch1_urinary_tract_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch1_urinary_tract_infection_slim <- subset(script_batch1_urinary_tract_infection_merge, select=c("patid", "obsdate","urinary_tract_infection"))
			script_batch1_urinary_tract_infection_slim <- unique(script_batch1_urinary_tract_infection_slim)
				nrow(script_batch1_urinary_tract_infection_slim) 
					length(unique(script_batch1_urinary_tract_infection_slim$patid)) 
						script_batch1_urinary_tract_infection_slim <- script_batch1_urinary_tract_infection_slim[order(script_batch1_urinary_tract_infection_slim$patid, script_batch1_urinary_tract_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#GI codes
tic()
	acute_gastroenteritiscodes <- vroom("P:\\APPLICATION\\APPENDIX_4_ACUTE_GASTROENTERITIS_CODES.txt")
		toc()
			acute_gastroenteritiscodes <- data.frame(acute_gastroenteritiscodes)
				str(acute_gastroenteritiscodes)
					head(acute_gastroenteritiscodes)
					nrow(acute_gastroenteritiscodes) 
					
	#Minor cleaning
		names(acute_gastroenteritiscodes) <- tolower(names(acute_gastroenteritiscodes))
		names(acute_gastroenteritiscodes)[1] <- "medcodeid"
			acute_gastroenteritiscodes$acute_gastroenteritis <- 1	
			
	#Merge with abcodes
		script_batch1_acute_gastroenteritis_merge <- obvs_exta_file1_batch1 %>%
														inner_join(acute_gastroenteritiscodes[,c("medcodeid", "acute_gastroenteritis")], by="medcodeid")		
			str(script_batch1_acute_gastroenteritis_merge)
				head(script_batch1_acute_gastroenteritis_merge)
				nrow(script_batch1_acute_gastroenteritis_merge) 							
				length(unique(script_batch1_acute_gastroenteritis_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch1_acute_gastroenteritis_slim <- subset(script_batch1_acute_gastroenteritis_merge, select=c("patid", "obsdate","acute_gastroenteritis"))
			script_batch1_acute_gastroenteritis_slim <- unique(script_batch1_acute_gastroenteritis_slim)
				nrow(script_batch1_acute_gastroenteritis_slim) 
					length(unique(script_batch1_acute_gastroenteritis_slim$patid)) 
						script_batch1_acute_gastroenteritis_slim <- script_batch1_acute_gastroenteritis_slim[order(script_batch1_acute_gastroenteritis_slim$patid, script_batch1_acute_gastroenteritis_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

	#clean up
		rm(obvs_exta_file1_batch1)
			gc()

#batch2
tic()
file_list <- lapply(obvs_exta_file_list_batch2, read_fst)
obvs_exta_file1_batch2 <- 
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

			#Some messy dates - clean once all combined
			#Also some dates after study period - remove (CHECK LAST STUDY DATE ON PROTOCOL)
	
	#Need to put in obstype to be able to ID influenza immunisations that can only be ID'd via obstype_description
		#obstype
			obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
										left_join(obstype, by="obstypeid") 
				head(obvs_exta_file1_batch2)
				nrow(obvs_exta_file1_batch2) 
	
		#need medcode merging in
			obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
										left_join(medcode, by="medcodeid") 
				head(obvs_exta_file1_batch2)
				nrow(obvs_exta_file1_batch2) 
		
#Merge with codes
#respiratory codes
	script_batch2_respiratory_infection_merge <- obvs_exta_file1_batch2 %>%
													inner_join(respiratory_infectioncodes[,c("medcodeid", "respiratory_infection", "respiratory_infection_category")], by="medcodeid")	
		str(script_batch2_respiratory_infection_merge)
			head(script_batch2_respiratory_infection_merge)
			nrow(script_batch2_respiratory_infection_merge) 							
			length(unique(script_batch2_respiratory_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch2_respiratory_infection_slim <- subset(script_batch2_respiratory_infection_merge, select=c("patid", "obsdate","respiratory_infection", "respiratory_infection_category"))
			script_batch2_respiratory_infection_slim <- unique(script_batch2_respiratory_infection_slim)
				nrow(script_batch2_respiratory_infection_slim) 
					length(unique(script_batch2_respiratory_infection_slim$patid)) 
						script_batch2_respiratory_infection_slim <- script_batch2_respiratory_infection_slim[order(script_batch2_respiratory_infection_slim$patid, script_batch2_respiratory_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#UTI codes
	script_batch2_urinary_tract_infection_merge <- obvs_exta_file1_batch2 %>%
														inner_join(urinary_tract_infectioncodes[,c("medcodeid", "urinary_tract_infection")], by="medcodeid")			
		str(script_batch2_urinary_tract_infection_merge)
			head(script_batch2_urinary_tract_infection_merge)
			nrow(script_batch2_urinary_tract_infection_merge) 							
			length(unique(script_batch2_urinary_tract_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch2_urinary_tract_infection_slim <- subset(script_batch2_urinary_tract_infection_merge, select=c("patid", "obsdate","urinary_tract_infection"))
			script_batch2_urinary_tract_infection_slim <- unique(script_batch2_urinary_tract_infection_slim)
				nrow(script_batch2_urinary_tract_infection_slim) 
					length(unique(script_batch2_urinary_tract_infection_slim$patid)) 
						script_batch2_urinary_tract_infection_slim <- script_batch2_urinary_tract_infection_slim[order(script_batch2_urinary_tract_infection_slim$patid, script_batch2_urinary_tract_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#GI codes
	script_batch2_acute_gastroenteritis_merge <- obvs_exta_file1_batch2 %>%
													inner_join(acute_gastroenteritiscodes[,c("medcodeid", "acute_gastroenteritis")], by="medcodeid")		
		str(script_batch2_acute_gastroenteritis_merge)
			head(script_batch2_acute_gastroenteritis_merge)
			nrow(script_batch2_acute_gastroenteritis_merge) 							
			length(unique(script_batch2_acute_gastroenteritis_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch2_acute_gastroenteritis_slim <- subset(script_batch2_acute_gastroenteritis_merge, select=c("patid", "obsdate","acute_gastroenteritis"))
			script_batch2_acute_gastroenteritis_slim <- unique(script_batch2_acute_gastroenteritis_slim)
				nrow(script_batch2_acute_gastroenteritis_slim) 
					length(unique(script_batch2_acute_gastroenteritis_slim$patid)) 
						script_batch2_acute_gastroenteritis_slim <- script_batch2_acute_gastroenteritis_slim[order(script_batch2_acute_gastroenteritis_slim$patid, script_batch2_acute_gastroenteritis_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

	#clean up
		rm(obvs_exta_file1_batch2)
			gc()

#batch3
tic()
file_list <- lapply(obvs_exta_file_list_batch3, read_fst)
obvs_exta_file1_batch3 <- 
bind_rows(file_list) %>% 
as_tibble()

toc() 
					str(obvs_exta_file1_batch3)
					head(obvs_exta_file1_batch3)
					nrow(obvs_exta_file1_batch3) 
gc()		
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

			#Some messy dates - clean once all combined
			#Also some dates after study period - remove (CHECK LAST STUDY DATE ON PROTOCOL)
	
	#Need to put in obstype to be able to ID influenza immunisations that can only be ID'd via obstype_description
		#obstype
			obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
										left_join(obstype, by="obstypeid") 
			#	head(obvs_exta_file1_batch3)
			#	nrow(obvs_exta_file1_batch3) 
	gc()
		#need medcode merging in
			obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
										left_join(medcode, by="medcodeid") 
			#	head(obvs_exta_file1_batch3)
			#	nrow(obvs_exta_file1_batch3)
		
#Merge with codes
#respiratory codes
	script_batch3_respiratory_infection_merge <- obvs_exta_file1_batch3 %>%
													inner_join(respiratory_infectioncodes[,c("medcodeid", "respiratory_infection", "respiratory_infection_category")], by="medcodeid")	
						
	#Summarise this down further for merging
		script_batch3_respiratory_infection_slim <- subset(script_batch3_respiratory_infection_merge, select=c("patid", "obsdate","respiratory_infection", "respiratory_infection_category"))
			script_batch3_respiratory_infection_slim <- unique(script_batch3_respiratory_infection_slim)
				nrow(script_batch3_respiratory_infection_slim) 
					length(unique(script_batch3_respiratory_infection_slim$patid)) 
						script_batch3_respiratory_infection_slim <- script_batch3_respiratory_infection_slim[order(script_batch3_respiratory_infection_slim$patid, script_batch3_respiratory_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#UTI codes
	script_batch3_urinary_tract_infection_merge <- obvs_exta_file1_batch3 %>%
														inner_join(urinary_tract_infectioncodes[,c("medcodeid", "urinary_tract_infection")], by="medcodeid")			
		str(script_batch3_urinary_tract_infection_merge)
			head(script_batch3_urinary_tract_infection_merge)
			nrow(script_batch3_urinary_tract_infection_merge) 							
			length(unique(script_batch3_urinary_tract_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch3_urinary_tract_infection_slim <- subset(script_batch3_urinary_tract_infection_merge, select=c("patid", "obsdate","urinary_tract_infection"))
			script_batch3_urinary_tract_infection_slim <- unique(script_batch3_urinary_tract_infection_slim)
				nrow(script_batch3_urinary_tract_infection_slim) 
					length(unique(script_batch3_urinary_tract_infection_slim$patid)) 
						script_batch3_urinary_tract_infection_slim <- script_batch3_urinary_tract_infection_slim[order(script_batch3_urinary_tract_infection_slim$patid, script_batch3_urinary_tract_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals
gc()
#GI codes
	script_batch3_acute_gastroenteritis_merge <- obvs_exta_file1_batch3 %>%
													inner_join(acute_gastroenteritiscodes[,c("medcodeid", "acute_gastroenteritis")], by="medcodeid")		
		str(script_batch3_acute_gastroenteritis_merge)
			head(script_batch3_acute_gastroenteritis_merge)
			nrow(script_batch3_acute_gastroenteritis_merge) 							
			length(unique(script_batch3_acute_gastroenteritis_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch3_acute_gastroenteritis_slim <- subset(script_batch3_acute_gastroenteritis_merge, select=c("patid", "obsdate","acute_gastroenteritis"))
			script_batch3_acute_gastroenteritis_slim <- unique(script_batch3_acute_gastroenteritis_slim)
				nrow(script_batch3_acute_gastroenteritis_slim) 
					length(unique(script_batch3_acute_gastroenteritis_slim$patid)) 
						script_batch3_acute_gastroenteritis_slim <- script_batch3_acute_gastroenteritis_slim[order(script_batch3_acute_gastroenteritis_slim$patid, script_batch3_acute_gastroenteritis_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

	#clean up
		rm(obvs_exta_file1_batch3)
			gc()

#batch4
tic()
file_list <- lapply(obvs_exta_file_list_batch4, read_fst)
obvs_exta_file1_batch4 <- 
bind_rows(file_list) %>% 
as_tibble()

toc() 
				#obvs_exta_file1_batch4 <- data.frame(obvs_exta_file1_batch4)
					str(obvs_exta_file1_batch4)
					head(obvs_exta_file1_batch4)
					nrow(obvs_exta_file1_batch4) 
gc()		
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch4$NA_obsdate <- ifelse(is.na(obvs_exta_file1_batch4$obsdate), 1, 0) 
				obvs_exta_file1_batch4$obsdate <- ifelse(is.na(obvs_exta_file1_batch4$obsdate), "01/01/1900", as.character(obvs_exta_file1_batch4$obsdate))
					obvs_exta_file1_batch4$NA_obsdate <- NULL		
						obvs_exta_file1_batch4$obsdate <- dmy(obvs_exta_file1_batch4$obsdate)
							min(obvs_exta_file1_batch4$obsdate) #outliers
							max(obvs_exta_file1_batch4$obsdate) #outliers
gc()
	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			obvs_exta_file1_batch4$NA_enterdate <- ifelse(is.na(obvs_exta_file1_batch4$enterdate), 1, 0) 
				obvs_exta_file1_batch4$enterdate <- ifelse(is.na(obvs_exta_file1_batch4$enterdate), "01/01/1900", as.character(obvs_exta_file1_batch4$enterdate))
					obvs_exta_file1_batch4$NA_enterdate <- NULL		
						obvs_exta_file1_batch4$enterdate <- dmy(obvs_exta_file1_batch4$enterdate)
							min(obvs_exta_file1_batch4$enterdate) #outliers
							max(obvs_exta_file1_batch4$enterdate) #outliers
gc()
			#Some messy dates - clean once all combined
			#Also some dates after study period - remove (CHECK LAST STUDY DATE ON PROTOCOL)
	
	#Need to put in obstype to be able to ID influenza immunisations that can only be ID'd via obstype_description
		#obstype
			obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
										left_join(obstype, by="obstypeid") 
				head(obvs_exta_file1_batch4)
				nrow(obvs_exta_file1_batch4) 
	
		#need medcode merging in
			obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
										left_join(medcode, by="medcodeid") 
				head(obvs_exta_file1_batch4)
				nrow(obvs_exta_file1_batch4) 
		
#Merge with codes
#respiratory codes
	script_batch4_respiratory_infection_merge <- obvs_exta_file1_batch4 %>%
													inner_join(respiratory_infectioncodes[,c("medcodeid", "respiratory_infection", "respiratory_infection_category")], by="medcodeid")	
		str(script_batch4_respiratory_infection_merge)
			head(script_batch4_respiratory_infection_merge)
			nrow(script_batch4_respiratory_infection_merge) 							
			length(unique(script_batch4_respiratory_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch4_respiratory_infection_slim <- subset(script_batch4_respiratory_infection_merge, select=c("patid", "obsdate","respiratory_infection", "respiratory_infection_category"))
			script_batch4_respiratory_infection_slim <- unique(script_batch4_respiratory_infection_slim)
				nrow(script_batch4_respiratory_infection_slim) 
					length(unique(script_batch4_respiratory_infection_slim$patid)) 
						script_batch4_respiratory_infection_slim <- script_batch4_respiratory_infection_slim[order(script_batch4_respiratory_infection_slim$patid, script_batch4_respiratory_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#UTI codes
	script_batch4_urinary_tract_infection_merge <- obvs_exta_file1_batch4 %>%
														inner_join(urinary_tract_infectioncodes[,c("medcodeid", "urinary_tract_infection")], by="medcodeid")			
		str(script_batch4_urinary_tract_infection_merge)
			head(script_batch4_urinary_tract_infection_merge)
			nrow(script_batch4_urinary_tract_infection_merge) 							
			length(unique(script_batch4_urinary_tract_infection_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch4_urinary_tract_infection_slim <- subset(script_batch4_urinary_tract_infection_merge, select=c("patid", "obsdate","urinary_tract_infection"))
			script_batch4_urinary_tract_infection_slim <- unique(script_batch4_urinary_tract_infection_slim)
				nrow(script_batch4_urinary_tract_infection_slim) 
					length(unique(script_batch4_urinary_tract_infection_slim$patid)) 
						script_batch4_urinary_tract_infection_slim <- script_batch4_urinary_tract_infection_slim[order(script_batch4_urinary_tract_infection_slim$patid, script_batch4_urinary_tract_infection_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

#GI codes
	script_batch4_acute_gastroenteritis_merge <- obvs_exta_file1_batch4 %>%
													inner_join(acute_gastroenteritiscodes[,c("medcodeid", "acute_gastroenteritis")], by="medcodeid")		
		str(script_batch4_acute_gastroenteritis_merge)
			head(script_batch4_acute_gastroenteritis_merge)
			nrow(script_batch4_acute_gastroenteritis_merge) 							
			length(unique(script_batch4_acute_gastroenteritis_merge$patid)) 					
						
	#Summarise this down further for merging
		script_batch4_acute_gastroenteritis_slim <- subset(script_batch4_acute_gastroenteritis_merge, select=c("patid", "obsdate","acute_gastroenteritis"))
			script_batch4_acute_gastroenteritis_slim <- unique(script_batch4_acute_gastroenteritis_slim)
				nrow(script_batch4_acute_gastroenteritis_slim) 
					length(unique(script_batch4_acute_gastroenteritis_slim$patid)) 
						script_batch4_acute_gastroenteritis_slim <- script_batch4_acute_gastroenteritis_slim[order(script_batch4_acute_gastroenteritis_slim$patid, script_batch4_acute_gastroenteritis_slim$obsdate, decreasing=FALSE),]
						#Clearly have some doubly described individuals

	#clean up
		rm(obvs_exta_file1_batch4)
			gc()


#combine datasets - focus on slim for now
	#respiratory
	exta_respiratory_infection_combined_slim <- rbind(script_batch1_respiratory_infection_slim,
														script_batch2_respiratory_infection_slim,
														script_batch3_respiratory_infection_slim,
														script_batch4_respiratory_infection_slim)
		nrow(exta_respiratory_infection_combined_slim) 
		length(unique(exta_respiratory_infection_combined_slim$patid)) 
		
	#UTI
	exta_urinary_tract_infection_combined_slim <- rbind(script_batch1_urinary_tract_infection_slim,
														script_batch2_urinary_tract_infection_slim,
														script_batch3_urinary_tract_infection_slim,
														script_batch4_urinary_tract_infection_slim)
		nrow(exta_urinary_tract_infection_combined_slim) 
		length(unique(exta_urinary_tract_infection_combined_slim$patid)) 

	#acute gastroenteritis
	exta_acute_gastroenteritis_combined_slim <- rbind(script_batch1_acute_gastroenteritis_slim,
														script_batch2_acute_gastroenteritis_slim,
														script_batch3_acute_gastroenteritis_slim,
														script_batch4_acute_gastroenteritis_slim)
		nrow(exta_acute_gastroenteritis_combined_slim) 
		length(unique(exta_acute_gastroenteritis_combined_slim$patid)) 

#clean up
	rm(script_batch1_acute_gastroenteritis_slim)
	rm(script_batch2_acute_gastroenteritis_slim)
	rm(script_batch3_acute_gastroenteritis_slim)
	rm(script_batch4_acute_gastroenteritis_slim)
	rm(script_batch1_respiratory_infection_slim)
	rm(script_batch2_respiratory_infection_slim)
	rm(script_batch3_respiratory_infection_slim)
	rm(script_batch4_respiratory_infection_slim)
	rm(script_batch1_urinary_tract_infection_slim)
	rm(script_batch2_urinary_tract_infection_slim)
	rm(script_batch3_urinary_tract_infection_slim)
	rm(script_batch4_urinary_tract_infection_slim)
		gc()
		
#RESPIRATORY		
#Now to decide how to present this
	#Multiple observations on same day, RTIs are multi-category, so needs more careful aggregation
		exta_respiratory_infection_combined_slim2 <- subset(exta_respiratory_infection_combined_slim, select=c("patid", "obsdate"))
			exta_respiratory_infection_combined_slim2 <- unique(exta_respiratory_infection_combined_slim2)
				nrow(exta_respiratory_infection_combined_slim2) 
						
			#influenza
				exta_respiratory_infection_combined_slim_influenza <- subset(exta_respiratory_infection_combined_slim, respiratory_infection_category=="Influenza")	
					exta_respiratory_infection_combined_slim3 <- exta_respiratory_infection_combined_slim2 %>%
																	left_join(exta_respiratory_infection_combined_slim_influenza, by=c("patid", "obsdate"))
						names(exta_respiratory_infection_combined_slim3)[3] <- "influenza"
						exta_respiratory_infection_combined_slim3$influenza[is.na(exta_respiratory_infection_combined_slim3$influenza)] <- 0
							exta_respiratory_infection_combined_slim3$respiratory_infection_category <- NULL
																	
			#lower_respiratory_tract_infection
			exta_respiratory_infection_combined_slim_lrti <- subset(exta_respiratory_infection_combined_slim, respiratory_infection_category=="Lower_respiratory_tract_infection")	
					exta_respiratory_infection_combined_slim4 <- exta_respiratory_infection_combined_slim3 %>%
																	left_join(exta_respiratory_infection_combined_slim_lrti, by=c("patid", "obsdate"))
						names(exta_respiratory_infection_combined_slim4)[4] <- "lower_respiratory_tract_infection"
						exta_respiratory_infection_combined_slim4$lower_respiratory_tract_infection[is.na(exta_respiratory_infection_combined_slim4$lower_respiratory_tract_infection)] <- 0
							exta_respiratory_infection_combined_slim4$respiratory_infection_category <- NULL
	
			#upper_respiratory_tract_infection
			exta_respiratory_infection_combined_slim_urti <- subset(exta_respiratory_infection_combined_slim, respiratory_infection_category=="Upper_respiratory_tract_infection")	
					exta_respiratory_infection_combined_slim5 <- exta_respiratory_infection_combined_slim4 %>%
																	left_join(exta_respiratory_infection_combined_slim_urti, by=c("patid", "obsdate"))
						names(exta_respiratory_infection_combined_slim5)[5] <- "upper_respiratory_tract_infection"
						exta_respiratory_infection_combined_slim5$upper_respiratory_tract_infection[is.na(exta_respiratory_infection_combined_slim5$upper_respiratory_tract_infection)] <- 0
							exta_respiratory_infection_combined_slim5$respiratory_infection_category <- NULL
			
					
			#unknown
		exta_respiratory_infection_combined_slim_unknown_site <- subset(exta_respiratory_infection_combined_slim, respiratory_infection_category=="Not_known")	
					exta_respiratory_infection_combined_slim6 <- exta_respiratory_infection_combined_slim5 %>%
																	left_join(exta_respiratory_infection_combined_slim_unknown_site, by=c("patid", "obsdate"))
						names(exta_respiratory_infection_combined_slim6)[6] <- "unknown_site"
						exta_respiratory_infection_combined_slim6$unknown_site[is.na(exta_respiratory_infection_combined_slim6$unknown_site)] <- 0
							exta_respiratory_infection_combined_slim6$respiratory_infection_category <- NULL
						
			##calculate
				exta_respiratory_infection_combined_slim6$total_respiratory_infection_site_count <- rowSums(exta_respiratory_infection_combined_slim6[,c(3:6)])
					exta_respiratory_infection_combined_slim6$total_respiratory_infection <- ifelse(exta_respiratory_infection_combined_slim6$total_respiratory_infection_site_count>0, 1, 0)						
		
	#re-order
		exta_respiratory_infection_combined_slim6 <- exta_respiratory_infection_combined_slim6[order(exta_respiratory_infection_combined_slim6$patid, exta_respiratory_infection_combined_slim6$obsdate),]
			nrow(exta_respiratory_infection_combined_slim6) 
			#unique
				exta_respiratory_infection_combined_slim6 <- unique(exta_respiratory_infection_combined_slim6)
					nrow(exta_respiratory_infection_combined_slim6) 
							
#UTIs - this will be much more simple
	exta_urinary_tract_infection_combined_slim2 <- subset(exta_urinary_tract_infection_combined_slim, select=c("patid", "obsdate"))
			exta_urinary_tract_infection_combined_slim2 <- unique(exta_urinary_tract_infection_combined_slim2)
				nrow(exta_urinary_tract_infection_combined_slim2) 
						
	#re-order
		exta_urinary_tract_infection_combined_slim3 <- exta_urinary_tract_infection_combined_slim2[order(exta_urinary_tract_infection_combined_slim2$patid, exta_urinary_tract_infection_combined_slim2$obsdate),]
			nrow(exta_urinary_tract_infection_combined_slim3) 

#acute gastroenteritis
	exta_acute_gastroenteritis_combined_slim2 <- subset(exta_acute_gastroenteritis_combined_slim, select=c("patid", "obsdate"))
			exta_acute_gastroenteritis_combined_slim2 <- unique(exta_acute_gastroenteritis_combined_slim2)
				nrow(exta_acute_gastroenteritis_combined_slim2) 
						
	#re-order
		exta_acute_gastroenteritis_combined_slim3 <- exta_acute_gastroenteritis_combined_slim2[order(exta_acute_gastroenteritis_combined_slim2$patid, exta_acute_gastroenteritis_combined_slim2$obsdate),]
			nrow(exta_acute_gastroenteritis_combined_slim3) 

gc()
#SAVE FILES, CLOSE R THEN RE-OPEN AND COMPLETE BELOW
	fwrite(exta_respiratory_infection_combined_slim6, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_respiratory_infection_observations.csv")
	fwrite(exta_urinary_tract_infection_combined_slim3, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_urinary_tract_infection_observations.csv")
	fwrite(exta_acute_gastroenteritis_combined_slim3, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_acute_gastroenteritis_observations.csv")

############## CLOSE R ######## 
#- EASIEST WAY OF COMBATING MEMORY LIMITS

#OPEN R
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

#########################################################################
	#Reload relevant observations
	exta_respiratory_infection_combined_slim6 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_respiratory_infection_observations.csv")
	exta_urinary_tract_infection_combined_slim3 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_urinary_tract_infection_observations.csv")
	exta_acute_gastroenteritis_combined_slim3 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_acute_gastroenteritis_observations.csv")

#DRUGISSUE
#Load all files in each extract, then merge at the end
drug_exta_file_list <- data.frame(list.files(path="P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\DrugIssue"))
	setwd("P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\DrugIssue\\")
	
#Need to batch the list - memory limit exceeded in one batch
	n <- nrow(drug_exta_file_list)
		n #work out division needed and add 1
			chunk <- (n/4)+1
			r  <- rep(1:ceiling(n/chunk),each=chunk)[1:n]
					drug_exta_file_list2 <- split(drug_exta_file_list,r)

		#batch1
		drug_exta_file_list_batch1 <- drug_exta_file_list2$'1'
			drug_exta_file_list_batch1 <- drug_exta_file_list_batch1[,1]
		#batch2
		drug_exta_file_list_batch2 <- drug_exta_file_list2$'2'
			drug_exta_file_list_batch2 <- drug_exta_file_list_batch2[,1]
		#batch3
		drug_exta_file_list_batch3 <- drug_exta_file_list2$'3'
			drug_exta_file_list_batch3 <- drug_exta_file_list_batch3[,1]
		#batch4
		drug_exta_file_list_batch4 <- drug_exta_file_list2$'4'
			drug_exta_file_list_batch4 <- drug_exta_file_list_batch4[,1]

		#batch1
		tic()
file_list <- lapply(drug_exta_file_list_batch1, read_fst)
drug_exta_file1_batch1 <- 
bind_rows(file_list) %>% 
as_tibble()

toc()
					str(drug_exta_file1_batch1)
					head(drug_exta_file1_batch1)
					nrow(drug_exta_file1_batch1) 	

	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch1$NA_enterdate <- ifelse(is.na(drug_exta_file1_batch1$enterdate), 1, 0) 
				drug_exta_file1_batch1$enterdate <- ifelse(is.na(drug_exta_file1_batch1$enterdate), "01/01/1900", as.character(drug_exta_file1_batch1$enterdate))
					drug_exta_file1_batch1$NA_enterdate <- NULL		
						drug_exta_file1_batch1$enterdate <- dmy(drug_exta_file1_batch1$enterdate)
							min(drug_exta_file1_batch1$enterdate) #outliers
							max(drug_exta_file1_batch1$enterdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch1$NA_issuedate <- ifelse(is.na(drug_exta_file1_batch1$issuedate), 1, 0) 
				drug_exta_file1_batch1$issuedate <- ifelse(is.na(drug_exta_file1_batch1$issuedate), "01/01/1900", as.character(drug_exta_file1_batch1$issuedate))
					drug_exta_file1_batch1$NA_issuedate <- NULL		
						drug_exta_file1_batch1$issuedate <- dmy(drug_exta_file1_batch1$issuedate)
							min(drug_exta_file1_batch1$issuedate) #outliers
							max(drug_exta_file1_batch1$issuedate) #outliers

#MERGES	
#prodcodes
	prodcode <- vroom("P:\\Aurum_Lookups_2021_12\\202112_EMISProductDictionary.txt")
		
			#Adjust column names
				names(prodcode)[1] <- "prodcodeid"
						
			#Lower case column names
				names(prodcode) <- tolower(names(prodcode))
				names(prodcode) <- gsub("[\\.]", "_", names(prodcode))
						
	#Merge with drugissue
	tic()
		drug_exta_file1_batch1 <- drug_exta_file1_batch1 %>%
										inner_join(prodcode, by=c("prodcodeid"))
			toc() 
				head(drug_exta_file1_batch1)
				nrow(drug_exta_file1_batch1) 
										
#Antibiotic codes
tic()
	abcodes <- vroom("P:\\APPLICATION\\APPENDIX_8_ANTIBIOTIC_CODES_FINAL.txt")
		toc()
			str(abcodes)
				head(abcodes)
				nrow(abcodes) 
	
	#lower case column names	
	names(abcodes) <- tolower(names(abcodes))
	names(abcodes) <- gsub("[\\.]", "_", names(abcodes))
								
	#Merge with abcodes
		tic()
		drug_exta_file1_batch1_ab_merge <- drug_exta_file1_batch1 %>%
										inner_join(abcodes, by=c("prodcodeid"))
			toc() 							
			str(drug_exta_file1_batch1_ab_merge)
				head(drug_exta_file1_batch1_ab_merge)
				nrow(drug_exta_file1_batch1_ab_merge) 						
					
	#One missing from original - add amoxicillin trihydrate
		missing_antibiotic_batch1 <- subset(drug_exta_file1_batch1, dmdid==769817000)
			nrow(missing_antibiotic_batch1) 
	
	#clean up
		drug_exta_file1_batch1_ab_merge$productname.y <- NULL
		drug_exta_file1_batch1_ab_merge$formulation.y <- NULL
		drug_exta_file1_batch1_ab_merge$drugsubstancename.y <- NULL
		drug_exta_file1_batch1_ab_merge$substancestrength.y <- NULL
		drug_exta_file1_batch1_ab_merge$bnfchapter.y <- NULL
		drug_exta_file1_batch1_ab_merge$dmdid.y <- NULL
		drug_exta_file1_batch1_ab_merge$term_from_emis <- NULL
		drug_exta_file1_batch1_ab_merge$include <- NULL
		drug_exta_file1_batch1_ab_merge$query <- NULL
			names(drug_exta_file1_batch1_ab_merge) <- gsub("[\\.]x", "", names(drug_exta_file1_batch1_ab_merge))
			names(drug_exta_file1_batch1_ab_merge) <- gsub(" ", "", names(drug_exta_file1_batch1_ab_merge))
			names(drug_exta_file1_batch1_ab_merge) <- gsub("_", "", names(drug_exta_file1_batch1_ab_merge))
		
	#clean up
		missing_antibiotic_batch1$bnfdrugclass <- "Penicillins"
		missing_antibiotic_batch1$itemclass <- "beta_lactam"
		missing_antibiotic_batch1$itemreport <- "amoxicillin"
		missing_antibiotic_batch1$whohpcia <- 0
			names(missing_antibiotic_batch1) <- gsub(" ", "", names(missing_antibiotic_batch1))
	
	#bind row onto full dataset
		drug_exta_file1_batch1_ab_merge2 <- rbind(drug_exta_file1_batch1_ab_merge, missing_antibiotic_batch1)
			nrow(drug_exta_file1_batch1_ab_merge2) 
	
	#Some classes to remove (not relevant to study)
		#routeofadministration
		#Inhalation
			drug_exta_file1_batch1_ab_merge3 <- subset(drug_exta_file1_batch1_ab_merge2, routeofadministration!="Inhalation")
				nrow(drug_exta_file1_batch1_ab_merge3) 
					
		#Rectal
			drug_exta_file1_batch1_ab_merge4 <- subset(drug_exta_file1_batch1_ab_merge3, routeofadministration!="Rectal")
				nrow(drug_exta_file1_batch1_ab_merge4) 
			
		#drug classes - antileprotic, TB, UTI but not antibiotic
			drug_exta_file1_batch1_ab_merge5 <- subset(drug_exta_file1_batch1_ab_merge4, itemreport!="antileprotic")
			drug_exta_file1_batch1_ab_merge6 <- subset(drug_exta_file1_batch1_ab_merge5, itemreport!="antituberculosis")
			drug_exta_file1_batch1_ab_merge7 <- subset(drug_exta_file1_batch1_ab_merge6, itemreport!="methenamine")
			drug_exta_file1_batch1_ab_merge8 <- subset(drug_exta_file1_batch1_ab_merge7, itemreport!="rifampicin")
				nrow(drug_exta_file1_batch1_ab_merge8) 
		
	#check on dosageid and QuantUnit
	
	#dosageid
		dosage <- vroom("P:\\Aurum_Lookups_2021_12\\common_dosages.txt")
					dosage <- data.frame(dosage)

					#Factor variables
						dosage$dosageid <- as.factor(dosage$dosageid)
		
					#Merge
						tic()
						drug_exta_file1_batch1_ab_merge9 <- drug_exta_file1_batch1_ab_merge8 %>%
										left_join(dosage, by=c("dosageid"))
							toc() 
								head(drug_exta_file1_batch1_ab_merge9)
								nrow(drug_exta_file1_batch1_ab_merge9) 
										
	#QuantUnit
	QuantUnit <- vroom("P:\\Aurum_Lookups_2021_12\\QuantUnit.txt")
					QuantUnit <- data.frame(QuantUnit)
							
					#Factor variables
						QuantUnit$quantunitid <- as.factor(QuantUnit$quantunitid)

					#Adjust column names
						names(QuantUnit)[2] <- "quantity_unit_description"
									
					#Merge
						drug_exta_file1_batch1_ab_merge9$quantunitid <- as.factor(drug_exta_file1_batch1_ab_merge9$quantunitid)
						QuantUnit$quantunitid <- as.factor(QuantUnit$quantunitid)
							tic()
							drug_exta_file1_batch1_ab_merge10 <- drug_exta_file1_batch1_ab_merge9 %>%
											left_join(QuantUnit, by=c("quantunitid"))
								toc()	
									head(drug_exta_file1_batch1_ab_merge10)
									nrow(drug_exta_file1_batch1_ab_merge10) 
				
	#Minor clean up - one patch and one suppository
		drug_exta_file1_batch1_ab_merge11 <- drug_exta_file1_batch1_ab_merge10[!drug_exta_file1_batch1_ab_merge10$quantity_unit_description=="patch",]
		drug_exta_file1_batch1_ab_merge11 <- drug_exta_file1_batch1_ab_merge11[!drug_exta_file1_batch1_ab_merge11$quantity_unit_description=="suppository",]
		drug_exta_file1_batch1_ab_merge11 <- drug_exta_file1_batch1_ab_merge11[!drug_exta_file1_batch1_ab_merge11$quantity_unit_description=="sheath",]
			nrow(drug_exta_file1_batch1_ab_merge11) 
						
	#Remove unnecessary columns
		drug_exta_file1_batch1_ab_merge11$quantunitid <- NULL
		drug_exta_file1_batch1_ab_merge11$dosageid <- NULL
					
	#clean up
	rm(drug_exta_file1_batch1)
	rm(drug_exta_file1_batch1_ab_merge)
	rm(drug_exta_file1_batch1_ab_merge2)
	rm(drug_exta_file1_batch1_ab_merge3)
	rm(drug_exta_file1_batch1_ab_merge4)
	rm(drug_exta_file1_batch1_ab_merge5)
	rm(drug_exta_file1_batch1_ab_merge6)
	rm(drug_exta_file1_batch1_ab_merge7)
	rm(drug_exta_file1_batch1_ab_merge8)
	rm(drug_exta_file1_batch1_ab_merge9)
	rm(drug_exta_file1_batch1_ab_merge10)
	rm(missing_antibiotic_batch1)
		gc()
	
	#batch2
	tic()
file_list <- lapply(drug_exta_file_list_batch2, read_fst)
drug_exta_file1_batch2 <- 
bind_rows(file_list) %>% 
as_tibble()

toc() 
					str(drug_exta_file1_batch2)
					head(drug_exta_file1_batch2)
					nrow(drug_exta_file1_batch2) 	

	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch2$NA_enterdate <- ifelse(is.na(drug_exta_file1_batch2$enterdate), 1, 0) 
				drug_exta_file1_batch2$enterdate <- ifelse(is.na(drug_exta_file1_batch2$enterdate), "01/01/1900", as.character(drug_exta_file1_batch2$enterdate))
					drug_exta_file1_batch2$NA_enterdate <- NULL		
						drug_exta_file1_batch2$enterdate <- dmy(drug_exta_file1_batch2$enterdate)
							min(drug_exta_file1_batch2$enterdate) #outliers
							max(drug_exta_file1_batch2$enterdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch2$NA_issuedate <- ifelse(is.na(drug_exta_file1_batch2$issuedate), 1, 0) 
				drug_exta_file1_batch2$issuedate <- ifelse(is.na(drug_exta_file1_batch2$issuedate), "01/01/1900", as.character(drug_exta_file1_batch2$issuedate))
					drug_exta_file1_batch2$NA_issuedate <- NULL		
						drug_exta_file1_batch2$issuedate <- dmy(drug_exta_file1_batch2$issuedate)
							min(drug_exta_file1_batch2$issuedate) #outliers
							max(drug_exta_file1_batch2$issuedate) #outliers

#MERGES	
#prodcodes		
	#Merge with drugissue
	tic()
		drug_exta_file1_batch2 <- drug_exta_file1_batch2 %>%
										inner_join(prodcode, by=c("prodcodeid"))
			toc() 						
				head(drug_exta_file1_batch2)
				nrow(drug_exta_file1_batch2) 
										
#Antibiotic codes				
	#Merge with abcodes
		tic()
		drug_exta_file1_batch2_ab_merge <- drug_exta_file1_batch2 %>%
										inner_join(abcodes, by=c("prodcodeid"))
			toc() 							
			str(drug_exta_file1_batch2_ab_merge)
				head(drug_exta_file1_batch2_ab_merge)
				nrow(drug_exta_file1_batch2_ab_merge) 							
					
	#One missing from original - add amoxicillin trihydrate
		missing_antibiotic_batch2 <- subset(drug_exta_file1_batch2, dmdid==769817000)
			nrow(missing_antibiotic_batch2) 
	
	#clean up
		drug_exta_file1_batch2_ab_merge$productname.y <- NULL
		drug_exta_file1_batch2_ab_merge$formulation.y <- NULL
		drug_exta_file1_batch2_ab_merge$drugsubstancename.y <- NULL
		drug_exta_file1_batch2_ab_merge$substancestrength.y <- NULL
		drug_exta_file1_batch2_ab_merge$bnfchapter.y <- NULL
		drug_exta_file1_batch2_ab_merge$dmdid.y <- NULL
		drug_exta_file1_batch2_ab_merge$term_from_emis <- NULL
		drug_exta_file1_batch2_ab_merge$include <- NULL
		drug_exta_file1_batch2_ab_merge$query <- NULL
			names(drug_exta_file1_batch2_ab_merge) <- gsub("[\\.]x", "", names(drug_exta_file1_batch2_ab_merge))
			names(drug_exta_file1_batch2_ab_merge) <- gsub(" ", "", names(drug_exta_file1_batch2_ab_merge))
			names(drug_exta_file1_batch2_ab_merge) <- gsub("_", "", names(drug_exta_file1_batch2_ab_merge))
		
	#clean up
		missing_antibiotic_batch2$bnfdrugclass <- "Penicillins"
		missing_antibiotic_batch2$itemclass <- "beta_lactam"
		missing_antibiotic_batch2$itemreport <- "amoxicillin"
		missing_antibiotic_batch2$whohpcia <- 0
			names(missing_antibiotic_batch2) <- gsub(" ", "", names(missing_antibiotic_batch2))
	
	#bind row onto full dataset
		drug_exta_file1_batch2_ab_merge2 <- rbind(drug_exta_file1_batch2_ab_merge, missing_antibiotic_batch2)
			nrow(drug_exta_file1_batch2_ab_merge2) 
	
	#Some classes to remove (not relevant to study)
		#routeofadministration
		#Inhalation
			drug_exta_file1_batch2_ab_merge3 <- subset(drug_exta_file1_batch2_ab_merge2, routeofadministration!="Inhalation")
				nrow(drug_exta_file1_batch2_ab_merge3) 
					
		#Rectal
			drug_exta_file1_batch2_ab_merge4 <- subset(drug_exta_file1_batch2_ab_merge3, routeofadministration!="Rectal")
				nrow(drug_exta_file1_batch2_ab_merge4) 
			
		#drug classes - antileprotic, TB, UTI but not antibiotic
			drug_exta_file1_batch2_ab_merge5 <- subset(drug_exta_file1_batch2_ab_merge4, itemreport!="antileprotic")
			drug_exta_file1_batch2_ab_merge6 <- subset(drug_exta_file1_batch2_ab_merge5, itemreport!="antituberculosis")
			drug_exta_file1_batch2_ab_merge7 <- subset(drug_exta_file1_batch2_ab_merge6, itemreport!="methenamine")
			drug_exta_file1_batch2_ab_merge8 <- subset(drug_exta_file1_batch2_ab_merge7, itemreport!="rifampicin")
				nrow(drug_exta_file1_batch2_ab_merge8) 
			
	#dosageid
		#Merge
			tic()
				drug_exta_file1_batch2_ab_merge9 <- drug_exta_file1_batch2_ab_merge8 %>%
													left_join(dosage, by=c("dosageid"))
					toc() 			
						head(drug_exta_file1_batch2_ab_merge9)
						nrow(drug_exta_file1_batch2_ab_merge9) 
										
	#QuantUnit
		#Merge
			drug_exta_file1_batch2_ab_merge9$quantunitid <- as.factor(drug_exta_file1_batch2_ab_merge9$quantunitid)
			QuantUnit$quantunitid <- as.factor(QuantUnit$quantunitid)
				tic()
					drug_exta_file1_batch2_ab_merge10 <- drug_exta_file1_batch2_ab_merge9 %>%
															left_join(QuantUnit, by=c("quantunitid"))
						toc()							
							head(drug_exta_file1_batch2_ab_merge10)
							nrow(drug_exta_file1_batch2_ab_merge10) 
				
	#Minor clean up - one patch and one suppository
		drug_exta_file1_batch2_ab_merge11 <- drug_exta_file1_batch2_ab_merge10[!drug_exta_file1_batch2_ab_merge10$quantity_unit_description=="patch",]
		drug_exta_file1_batch2_ab_merge11 <- drug_exta_file1_batch2_ab_merge11[!drug_exta_file1_batch2_ab_merge11$quantity_unit_description=="suppository",]
		drug_exta_file1_batch2_ab_merge11 <- drug_exta_file1_batch2_ab_merge11[!drug_exta_file1_batch2_ab_merge11$quantity_unit_description=="sheath",]
			nrow(drug_exta_file1_batch2_ab_merge11) 
						
	#Remove unnecessary columns
		drug_exta_file1_batch2_ab_merge11$quantunitid <- NULL
		drug_exta_file1_batch2_ab_merge11$dosageid <- NULL
					
	#clean up
	rm(drug_exta_file1_batch2)
	rm(drug_exta_file1_batch2_ab_merge)
	rm(drug_exta_file1_batch2_ab_merge2)
	rm(drug_exta_file1_batch2_ab_merge3)
	rm(drug_exta_file1_batch2_ab_merge4)
	rm(drug_exta_file1_batch2_ab_merge5)
	rm(drug_exta_file1_batch2_ab_merge6)
	rm(drug_exta_file1_batch2_ab_merge7)
	rm(drug_exta_file1_batch2_ab_merge8)
	rm(drug_exta_file1_batch2_ab_merge9)
	rm(drug_exta_file1_batch2_ab_merge10)
	rm(missing_antibiotic_batch2)
		gc()
	
	#batch3
	tic()
file_list <- lapply(drug_exta_file_list_batch3, read_fst)
drug_exta_file1_batch3 <- 
bind_rows(file_list) %>% 
as_tibble()

toc()
					str(drug_exta_file1_batch3)
					head(drug_exta_file1_batch3)
					nrow(drug_exta_file1_batch3) 	

	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch3$NA_enterdate <- ifelse(is.na(drug_exta_file1_batch3$enterdate), 1, 0) 
				drug_exta_file1_batch3$enterdate <- ifelse(is.na(drug_exta_file1_batch3$enterdate), "01/01/1900", as.character(drug_exta_file1_batch3$enterdate))
					drug_exta_file1_batch3$NA_enterdate <- NULL		
						drug_exta_file1_batch3$enterdate <- dmy(drug_exta_file1_batch3$enterdate)
							min(drug_exta_file1_batch3$enterdate) #outliers
							max(drug_exta_file1_batch3$enterdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch3$NA_issuedate <- ifelse(is.na(drug_exta_file1_batch3$issuedate), 1, 0) 
				drug_exta_file1_batch3$issuedate <- ifelse(is.na(drug_exta_file1_batch3$issuedate), "01/01/1900", as.character(drug_exta_file1_batch3$issuedate))
					drug_exta_file1_batch3$NA_issuedate <- NULL		
						drug_exta_file1_batch3$issuedate <- dmy(drug_exta_file1_batch3$issuedate)
							min(drug_exta_file1_batch3$issuedate) #outliers
							max(drug_exta_file1_batch3$issuedate) #outliers

#MERGES	
#prodcodes		
	#Merge with drugissue
	tic()
		drug_exta_file1_batch3 <- drug_exta_file1_batch3 %>%
										inner_join(prodcode, by=c("prodcodeid"))
			toc() 							
				head(drug_exta_file1_batch3)
				nrow(drug_exta_file1_batch3) 
										
#Antibiotic codes				
	#Merge with abcodes
		tic()
		drug_exta_file1_batch3_ab_merge <- drug_exta_file1_batch3 %>%
										inner_join(abcodes, by=c("prodcodeid"))
			toc() 							
			str(drug_exta_file1_batch3_ab_merge)
				head(drug_exta_file1_batch3_ab_merge)
				nrow(drug_exta_file1_batch3_ab_merge) 							
					
	#One missing from original - add amoxicillin trihydrate
		missing_antibiotic_batch3 <- subset(drug_exta_file1_batch3, dmdid==769817000)
			nrow(missing_antibiotic_batch3) 
	
	#clean up
		drug_exta_file1_batch3_ab_merge$productname.y <- NULL
		drug_exta_file1_batch3_ab_merge$formulation.y <- NULL
		drug_exta_file1_batch3_ab_merge$drugsubstancename.y <- NULL
		drug_exta_file1_batch3_ab_merge$substancestrength.y <- NULL
		drug_exta_file1_batch3_ab_merge$bnfchapter.y <- NULL
		drug_exta_file1_batch3_ab_merge$dmdid.y <- NULL
		drug_exta_file1_batch3_ab_merge$term_from_emis <- NULL
		drug_exta_file1_batch3_ab_merge$include <- NULL
		drug_exta_file1_batch3_ab_merge$query <- NULL
			names(drug_exta_file1_batch3_ab_merge) <- gsub("[\\.]x", "", names(drug_exta_file1_batch3_ab_merge))
			names(drug_exta_file1_batch3_ab_merge) <- gsub(" ", "", names(drug_exta_file1_batch3_ab_merge))
			names(drug_exta_file1_batch3_ab_merge) <- gsub("_", "", names(drug_exta_file1_batch3_ab_merge))
		
	#clean up
		missing_antibiotic_batch3$bnfdrugclass <- "Penicillins"
		missing_antibiotic_batch3$itemclass <- "beta_lactam"
		missing_antibiotic_batch3$itemreport <- "amoxicillin"
		missing_antibiotic_batch3$whohpcia <- 0
			names(missing_antibiotic_batch3) <- gsub(" ", "", names(missing_antibiotic_batch3))
	
	#bind row onto full dataset
		drug_exta_file1_batch3_ab_merge2 <- rbind(drug_exta_file1_batch3_ab_merge, missing_antibiotic_batch3)
			nrow(drug_exta_file1_batch3_ab_merge2) 
	
	#Some classes to remove (not relevant to study)
		#routeofadministration
		#Inhalation
			drug_exta_file1_batch3_ab_merge3 <- subset(drug_exta_file1_batch3_ab_merge2, routeofadministration!="Inhalation")
				nrow(drug_exta_file1_batch3_ab_merge3) 
					
		#Rectal
			drug_exta_file1_batch3_ab_merge4 <- subset(drug_exta_file1_batch3_ab_merge3, routeofadministration!="Rectal")
				nrow(drug_exta_file1_batch3_ab_merge4) 
			
		#drug classes - antileprotic, TB, UTI but not antibiotic
			drug_exta_file1_batch3_ab_merge5 <- subset(drug_exta_file1_batch3_ab_merge4, itemreport!="antileprotic")
			drug_exta_file1_batch3_ab_merge6 <- subset(drug_exta_file1_batch3_ab_merge5, itemreport!="antituberculosis")
			drug_exta_file1_batch3_ab_merge7 <- subset(drug_exta_file1_batch3_ab_merge6, itemreport!="methenamine")
			drug_exta_file1_batch3_ab_merge8 <- subset(drug_exta_file1_batch3_ab_merge7, itemreport!="rifampicin")
				nrow(drug_exta_file1_batch3_ab_merge8) 
			
	#dosageid
		#Merge
			tic()
				drug_exta_file1_batch3_ab_merge9 <- drug_exta_file1_batch3_ab_merge8 %>%
													left_join(dosage, by=c("dosageid"))
					toc() 			
						head(drug_exta_file1_batch3_ab_merge9)
						nrow(drug_exta_file1_batch3_ab_merge9) 
										
	#QuantUnit
		#Merge
			drug_exta_file1_batch3_ab_merge9$quantunitid <- as.factor(drug_exta_file1_batch3_ab_merge9$quantunitid)
			QuantUnit$quantunitid <- as.factor(QuantUnit$quantunitid)
				tic()
					drug_exta_file1_batch3_ab_merge10 <- drug_exta_file1_batch3_ab_merge9 %>%
															left_join(QuantUnit, by=c("quantunitid"))
						toc() 							
							head(drug_exta_file1_batch3_ab_merge10)
							nrow(drug_exta_file1_batch3_ab_merge10) 
				
	#Minor clean up - one patch and one suppository
		drug_exta_file1_batch3_ab_merge11 <- drug_exta_file1_batch3_ab_merge10[!drug_exta_file1_batch3_ab_merge10$quantity_unit_description=="patch",]
		drug_exta_file1_batch3_ab_merge11 <- drug_exta_file1_batch3_ab_merge11[!drug_exta_file1_batch3_ab_merge11$quantity_unit_description=="suppository",]
		drug_exta_file1_batch3_ab_merge11 <- drug_exta_file1_batch3_ab_merge11[!drug_exta_file1_batch3_ab_merge11$quantity_unit_description=="sheath",]
			nrow(drug_exta_file1_batch3_ab_merge11) 
						
	#Remove unnecessary columns
		drug_exta_file1_batch3_ab_merge11$quantunitid <- NULL
		drug_exta_file1_batch3_ab_merge11$dosageid <- NULL
					
	#clean up
	rm(drug_exta_file1_batch3)
	rm(drug_exta_file1_batch3_ab_merge)
	rm(drug_exta_file1_batch3_ab_merge2)
	rm(drug_exta_file1_batch3_ab_merge3)
	rm(drug_exta_file1_batch3_ab_merge4)
	rm(drug_exta_file1_batch3_ab_merge5)
	rm(drug_exta_file1_batch3_ab_merge6)
	rm(drug_exta_file1_batch3_ab_merge7)
	rm(drug_exta_file1_batch3_ab_merge8)
	rm(drug_exta_file1_batch3_ab_merge9)
	rm(drug_exta_file1_batch3_ab_merge10)
	rm(missing_antibiotic_batch3)
		gc()
			
	#batch4
	tic()
file_list <- lapply(drug_exta_file_list_batch4, read_fst)
drug_exta_file1_batch4 <- 
bind_rows(file_list) %>% 
as_tibble()

toc() 
					str(drug_exta_file1_batch4)
					head(drug_exta_file1_batch4)
					nrow(drug_exta_file1_batch4) 

	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch4$NA_enterdate <- ifelse(is.na(drug_exta_file1_batch4$enterdate), 1, 0) 
				drug_exta_file1_batch4$enterdate <- ifelse(is.na(drug_exta_file1_batch4$enterdate), "01/01/1900", as.character(drug_exta_file1_batch4$enterdate))
					drug_exta_file1_batch4$NA_enterdate <- NULL		
						drug_exta_file1_batch4$enterdate <- dmy(drug_exta_file1_batch4$enterdate)
							min(drug_exta_file1_batch4$enterdate) #outliers
							max(drug_exta_file1_batch4$enterdate) #outliers

	#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			drug_exta_file1_batch4$NA_issuedate <- ifelse(is.na(drug_exta_file1_batch4$issuedate), 1, 0) 
				drug_exta_file1_batch4$issuedate <- ifelse(is.na(drug_exta_file1_batch4$issuedate), "01/01/1900", as.character(drug_exta_file1_batch4$issuedate))
					drug_exta_file1_batch4$NA_issuedate <- NULL		
						drug_exta_file1_batch4$issuedate <- dmy(drug_exta_file1_batch4$issuedate)
							min(drug_exta_file1_batch4$issuedate) #outliers
							max(drug_exta_file1_batch4$issuedate) #outliers

#MERGES	
#prodcodes		
	#Merge with drugissue
	tic()
		drug_exta_file1_batch4 <- drug_exta_file1_batch4 %>%
										inner_join(prodcode, by=c("prodcodeid"))
			toc() 						
				head(drug_exta_file1_batch4)
				nrow(drug_exta_file1_batch4) 
										
#Antibiotic codes				
	#Merge with abcodes
		tic()
		drug_exta_file1_batch4_ab_merge <- drug_exta_file1_batch4 %>%
										inner_join(abcodes, by=c("prodcodeid"))
			toc() 							
			str(drug_exta_file1_batch4_ab_merge)
				head(drug_exta_file1_batch4_ab_merge)
				nrow(drug_exta_file1_batch4_ab_merge) 							
					
	#One missing from original - add amoxicillin trihydrate
		missing_antibiotic_batch4 <- subset(drug_exta_file1_batch4, dmdid==769817000)
			nrow(missing_antibiotic_batch4)
	
	#clean up
		drug_exta_file1_batch4_ab_merge$productname.y <- NULL
		drug_exta_file1_batch4_ab_merge$formulation.y <- NULL
		drug_exta_file1_batch4_ab_merge$drugsubstancename.y <- NULL
		drug_exta_file1_batch4_ab_merge$substancestrength.y <- NULL
		drug_exta_file1_batch4_ab_merge$bnfchapter.y <- NULL
		drug_exta_file1_batch4_ab_merge$dmdid.y <- NULL
		drug_exta_file1_batch4_ab_merge$term_from_emis <- NULL
		drug_exta_file1_batch4_ab_merge$include <- NULL
		drug_exta_file1_batch4_ab_merge$query <- NULL
			names(drug_exta_file1_batch4_ab_merge) <- gsub("[\\.]x", "", names(drug_exta_file1_batch4_ab_merge))
			names(drug_exta_file1_batch4_ab_merge) <- gsub(" ", "", names(drug_exta_file1_batch4_ab_merge))
			names(drug_exta_file1_batch4_ab_merge) <- gsub("_", "", names(drug_exta_file1_batch4_ab_merge))
		
	#clean up
		missing_antibiotic_batch4$bnfdrugclass <- "Penicillins"
		missing_antibiotic_batch4$itemclass <- "beta_lactam"
		missing_antibiotic_batch4$itemreport <- "amoxicillin"
		missing_antibiotic_batch4$whohpcia <- 0
			names(missing_antibiotic_batch4) <- gsub(" ", "", names(missing_antibiotic_batch4))
	
	#bind row onto full dataset
		drug_exta_file1_batch4_ab_merge2 <- rbind(drug_exta_file1_batch4_ab_merge, missing_antibiotic_batch4)
			nrow(drug_exta_file1_batch4_ab_merge2) 
	
	#Some classes to remove (not relevant to study)
		#routeofadministration
		#Inhalation
			drug_exta_file1_batch4_ab_merge3 <- subset(drug_exta_file1_batch4_ab_merge2, routeofadministration!="Inhalation")
				nrow(drug_exta_file1_batch4_ab_merge3) 
					
		#Rectal
			drug_exta_file1_batch4_ab_merge4 <- subset(drug_exta_file1_batch4_ab_merge3, routeofadministration!="Rectal")
				nrow(drug_exta_file1_batch4_ab_merge4) 
			
		#drug classes - antileprotic, TB, UTI but not antibiotic
			drug_exta_file1_batch4_ab_merge5 <- subset(drug_exta_file1_batch4_ab_merge4, itemreport!="antileprotic")
			drug_exta_file1_batch4_ab_merge6 <- subset(drug_exta_file1_batch4_ab_merge5, itemreport!="antituberculosis")
			drug_exta_file1_batch4_ab_merge7 <- subset(drug_exta_file1_batch4_ab_merge6, itemreport!="methenamine")
			drug_exta_file1_batch4_ab_merge8 <- subset(drug_exta_file1_batch4_ab_merge7, itemreport!="rifampicin")
				nrow(drug_exta_file1_batch4_ab_merge8) 
			
	#dosageid
		#Merge
			tic()
				drug_exta_file1_batch4_ab_merge9 <- drug_exta_file1_batch4_ab_merge8 %>%
													left_join(dosage, by=c("dosageid"))
					toc() 							
						head(drug_exta_file1_batch4_ab_merge9)
						nrow(drug_exta_file1_batch4_ab_merge9) 
										
	#QuantUnit
		#Merge
			drug_exta_file1_batch4_ab_merge9$quantunitid <- as.factor(drug_exta_file1_batch4_ab_merge9$quantunitid)
			QuantUnit$quantunitid <- as.factor(QuantUnit$quantunitid)
				tic()
					drug_exta_file1_batch4_ab_merge10 <- drug_exta_file1_batch4_ab_merge9 %>%
															left_join(QuantUnit, by=c("quantunitid"))
						toc() 					
							head(drug_exta_file1_batch4_ab_merge10)
							nrow(drug_exta_file1_batch4_ab_merge10) 
				
	#Minor clean up - one patch and one suppository
		drug_exta_file1_batch4_ab_merge11 <- drug_exta_file1_batch4_ab_merge10[!drug_exta_file1_batch4_ab_merge10$quantity_unit_description=="patch",]
		drug_exta_file1_batch4_ab_merge11 <- drug_exta_file1_batch4_ab_merge11[!drug_exta_file1_batch4_ab_merge11$quantity_unit_description=="suppository",]
		drug_exta_file1_batch4_ab_merge11 <- drug_exta_file1_batch4_ab_merge11[!drug_exta_file1_batch4_ab_merge11$quantity_unit_description=="sheath",]
			nrow(drug_exta_file1_batch4_ab_merge11) 
						
	#Remove unnecessary columns
		drug_exta_file1_batch4_ab_merge11$quantunitid <- NULL
		drug_exta_file1_batch4_ab_merge11$dosageid <- NULL
					
	#clean up
	rm(drug_exta_file1_batch4)
	rm(drug_exta_file1_batch4_ab_merge)
	rm(drug_exta_file1_batch4_ab_merge2)
	rm(drug_exta_file1_batch4_ab_merge3)
	rm(drug_exta_file1_batch4_ab_merge4)
	rm(drug_exta_file1_batch4_ab_merge5)
	rm(drug_exta_file1_batch4_ab_merge6)
	rm(drug_exta_file1_batch4_ab_merge7)
	rm(drug_exta_file1_batch4_ab_merge8)
	rm(drug_exta_file1_batch4_ab_merge9)
	rm(drug_exta_file1_batch4_ab_merge10)
	rm(missing_antibiotic_batch4)
		gc()
	
###################################################		
	#antibiotic merge
		script_extracta_ab_merge_complete <- rbind(drug_exta_file1_batch1_ab_merge11, drug_exta_file1_batch2_ab_merge11,
													drug_exta_file1_batch3_ab_merge11, drug_exta_file1_batch4_ab_merge11)
			nrow(script_extracta_ab_merge_complete) 
				script_extracta_ab_merge_complete <- unique(script_extracta_ab_merge_complete)
					nrow(script_extracta_ab_merge_complete) 		
						length(unique(script_extracta_ab_merge_complete$patid)) 
	
	#patientid clean
		names(script_extracta_ab_merge_complete)[1] <- "patientid"
		
	#order
		script_extracta_ab_merge_complete <- script_extracta_ab_merge_complete[order(script_extracta_ab_merge_complete$patientid, script_extracta_ab_merge_complete$issuedate, decreasing=FALSE),]
			nrow(script_extracta_ab_merge_complete) 
			
###################################################			
#elect for 'Oral' routeofadministration alone
	script_extracta_ab_merge_complete <- subset(script_extracta_ab_merge_complete, routeofadministration=="Oral")
		nrow(script_extracta_ab_merge_complete) 
			#Loss of 5343 antibiotic prescriptions
				table(script_extracta_ab_merge_complete$formulation)
	
#save it
	fwrite(script_extracta_ab_merge_complete, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_antibiotic_prescriptions.csv")

################### close R ##########
	
###################################################
#OPEN R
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

#Varbin CLUSTERED
varbin <- function(n, y, data, alpha = 0.05, R = 5000){
  CALL <- match.call()
  resp <- c(deparse(substitute(n)), deparse(substitute(y)))
  datan <- data[ , resp]
  names(datan) <- c("n", "y")
  datan <- datan[datan$n > 0, ]
  n <- datan$n; y <- datan$y; N <- length(n); ntot <- sum(n); ytot <- sum(y)
  # bootstrap
  if(!require(boot, quietly = TRUE))
    stop("This function requires the recommended package dQuote(boot).")
  foo <- function(d, f) p <- sum(d$y * f) / sum(d$n * f)
  res <- boot(data = datan, statistic = foo, stype = "w", R = R)
  pboot <- mean(res$t)
  varpboot <- var(res$t)
  # results
  tab <- data.frame(p = c(pboot),
                    varp = c(varpboot))
  tab$lower <- pmax(0, tab$p - qnorm(1 - alpha/2) * sqrt(tab$varp))
  tab$upper <- pmin(1, tab$p + qnorm(1 - alpha/2) * sqrt(tab$varp))
  rownames(tab) <- c("Bootstrap")
  features <- c(N = N, n = ntot, y = ytot)
  # outputs
return(tab)  
}

#Multiple column varbin set-up CLUSTERED
	colselectvarbin <- function(Numerator, Denominator, data) {
		denom <- data[,Denominator]
		numer <- data[,Numerator]
			binded <- cbind(numer, denom)
			binded <- data.frame(binded)
				varbs <- round(varbin(denom, numer, binded, R=5000, alpha=0.05), digits=10)*100	
					varbs2 <- data.frame(Variable=as.character(Numerator), varbs)
						return(varbs2)
							}

#Multi-varbin CLUSTERED
	multi_varbin <- function(data, aggby, columns) {
		#Total consults by premise/aggregation factor
		premise_total <- table(data[,aggby])
			premise_total <- data.frame(premise_total)			
		#Relevant column totals
		premise_action_totals <- aggregate(data[,columns], by=data[aggby], FUN=sum)
		#Merged total with relevant columns		
		merge_premise_actions <- merge(premise_action_totals, premise_total, by.x=aggby, by.y="Var1")
		#Fire out multi-varbin and place into nice columns
			result <- data.frame(matrix(nrow=ncol(merge_premise_actions)-1, ncol=6))
				names(result) <- c("No", "Dunno", "p", "varp", "lower", "upper")
					for(i in 2:ncol(merge_premise_actions)) {
							v3 <- colselectvarbin(Numerator=i, Denominator='Freq', data=merge_premise_actions)
								result[i,1] <- i
								result[i,2:6] <- v3
									}
							varnames <- data.frame(names(merge_premise_actions))
								varnames$No <- row.names(varnames)
									result <- merge(result, varnames, by="No", all.x=TRUE)	
										result$Dunno <- NULL
										result$No <- NULL
										names(result)[5] <- "Variable"						
				return(result)		
					}

#days of antibiotic exposure function (clunky!!)
	ab_exposure <- function(x) {
		pt_multiply <- data.frame(x[rep(seq_len(nrow(x)),times=nrow(date_list)),])
			names(pt_multiply)[1] <- "patientid"
				pt_multiply <- as.data.frame(pt_multiply[order(pt_multiply$patientid, decreasing=FALSE),])			
					names(pt_multiply)[1] <- "patientid"
	#Multiply observation month-years by number of patient ids
			date_multiply <- data.frame(date_list[rep(seq_len(nrow(date_list)),times=nrow(x)),])
				names(date_multiply)[1] <- "dates"						
		#combine
			multiple_combo <- cbind(pt_multiply, date_multiply)
		#clean up
			rm(pt_multiply)
			rm(date_multiply)
				gc()
		#return
		#return(multiple_combo)

	#horrible merge	
		multiple_combo_2 <- multiple_combo %>%
						inner_join(extracta_simplified, by="patientid")
			nrow(multiple_combo_2) 
										
	#Apply if within
		multiple_combo_2$script <- ifelse(multiple_combo_2$dates>multiple_combo_2$issuedate & multiple_combo_2$dates<=multiple_combo_2$script_enddate, 1, 0)
			#select 1 only
				multiple_combo_2$issuedate <- NULL
				multiple_combo_2$script_enddate <- NULL
					gc()
						multiple_combo_2 <- subset(multiple_combo_2, script==1)
							nrow(multiple_combo_2) 
								multiple_combo_2 <- unique(multiple_combo_2)
									nrow(multiple_combo_2) 
										multiple_combo_2$dates <- as.Date(multiple_combo_2$dates)

	#Add season
	multiple_combo_2$dates <- as.Date(multiple_combo_2$dates)
	multiple_combo_2$dates_year <- format(multiple_combo_2$dates, "%Y")
		multiple_combo_2$dates_season_split <- strftime(multiple_combo_2$dates, format="2012-%m-%d")
			multiple_combo_2$dates_new_season <- ifelse(multiple_combo_2$dates_season_split<="2012-08-31", as.numeric(multiple_combo_2$dates_year)-1, as.numeric(multiple_combo_2$dates_year))
				multiple_combo_2$flu_season <- paste(multiple_combo_2$dates_new_season, "season", sep="_")
					#remove columns
						multiple_combo_2$dates_year <- NULL
						multiple_combo_2$dates_season_split <- NULL
						multiple_combo_2$dates_new_season <- NULL
		
	#then aggregate
		exposure <- aggregate(multiple_combo_2$script, by=list(multiple_combo_2$patientid, multiple_combo_2$flu_season), FUN=sum)
			names(exposure) <- c("patientid", "flu_season", "days_antibiotic_exposure")
				nrow(exposure) 
					exposure <- exposure[order(exposure$patientid, exposure$flu_season, decreasing=FALSE),]
						table(exposure$days_antibiotic_exposure)
	
	#then clean up
		rm(multiple_combo_2)
		rm(multiple_combo)
			gc()	
			
	#return
	return(exposure)	
		}

#########################################################################
	#Reload relevant observations
	exta_respiratory_infection_combined_slim6 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_respiratory_infection_observations.csv")
	exta_urinary_tract_infection_combined_slim3 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_urinary_tract_infection_observations.csv")
	exta_acute_gastroenteritis_combined_slim3 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_acute_gastroenteritis_observations.csv")

	#reload antibiotic prescriptions
	script_extracta_ab_merge_complete <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_antibiotic_prescriptions.csv")

#Now to do merges on condition & antibiotic prescriptions
#Need to do on RTI in general
names(exta_respiratory_infection_combined_slim6)[1] <- "patientid"
tic()
extracta_rti_antibiotic_merge <- exta_respiratory_infection_combined_slim6[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() #
		nrow(extracta_rti_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_rti_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_rti_antibiotic_merge$issuedate) - as.Date(extracta_rti_antibiotic_merge$obsdate)
		
		#clean up
			extracta_rti_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_rti_antibiotic_merge$observation_issuedate_difference)
				extracta_rti_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_rti_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_rti_antibiotic_merge2 <- subset(extracta_rti_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_rti_antibiotic_merge2) 		
				extracta_rti_antibiotic_merge2 <- unique(extracta_rti_antibiotic_merge2)
					nrow(extracta_rti_antibiotic_merge2) 		
	
	#For reference
	table(extracta_rti_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_rti_antibiotic_merge2$obsdate <- NULL
	extracta_rti_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_rti_antibiotic_merge3 <- unique(extracta_rti_antibiotic_merge2)
			nrow(extracta_rti_antibiotic_merge3) 
		
	#clean up
		rm(extracta_rti_antibiotic_merge)
		rm(extracta_rti_antibiotic_merge2)
			gc()

	#complete for all, then run through cleaning etc. one by one
	#very line heavy, but least new code development

#then urti
exta_urti <- subset(exta_respiratory_infection_combined_slim6, upper_respiratory_tract_infection==1)
	nrow(exta_urti) 
tic()
extracta_urti_antibiotic_merge <- exta_urti[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() 
		nrow(extracta_urti_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_urti_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_urti_antibiotic_merge$issuedate) - as.Date(extracta_urti_antibiotic_merge$obsdate)
		
		#clean up
			extracta_urti_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_urti_antibiotic_merge$observation_issuedate_difference)
				extracta_urti_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_urti_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_urti_antibiotic_merge2 <- subset(extracta_urti_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_urti_antibiotic_merge2) 		
				extracta_urti_antibiotic_merge2 <- unique(extracta_urti_antibiotic_merge2)
					nrow(extracta_urti_antibiotic_merge2) 		
	
	#For reference
	table(extracta_urti_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_urti_antibiotic_merge2$obsdate <- NULL
	extracta_urti_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_urti_antibiotic_merge3 <- unique(extracta_urti_antibiotic_merge2)
			nrow(extracta_urti_antibiotic_merge3) 
		
	#clean up
		rm(extracta_urti_antibiotic_merge)
		rm(extracta_urti_antibiotic_merge2)
			gc()

#then lrti
exta_lrti <- subset(exta_respiratory_infection_combined_slim6, lower_respiratory_tract_infection==1)
	nrow(exta_lrti) 
tic()
extracta_lrti_antibiotic_merge <- exta_lrti[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() 
		nrow(extracta_lrti_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_lrti_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_lrti_antibiotic_merge$issuedate) - as.Date(extracta_lrti_antibiotic_merge$obsdate)
		
		#clean up
			extracta_lrti_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_lrti_antibiotic_merge$observation_issuedate_difference)
				extracta_lrti_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_lrti_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_lrti_antibiotic_merge2 <- subset(extracta_lrti_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_lrti_antibiotic_merge2) 		
				extracta_lrti_antibiotic_merge2 <- unique(extracta_lrti_antibiotic_merge2)
					nrow(extracta_lrti_antibiotic_merge2) 		
	
	#For reference
	table(extracta_lrti_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_lrti_antibiotic_merge2$obsdate <- NULL
	extracta_lrti_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_lrti_antibiotic_merge3 <- unique(extracta_lrti_antibiotic_merge2)
			nrow(extracta_lrti_antibiotic_merge3) 		
		
	#clean up
		rm(extracta_lrti_antibiotic_merge)
		rm(extracta_lrti_antibiotic_merge2)
			gc()

#then influenza
exta_influenza <- subset(exta_respiratory_infection_combined_slim6, influenza==1)
	nrow(exta_influenza) 
tic()
extracta_influenza_antibiotic_merge <- exta_influenza[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() 
		nrow(extracta_influenza_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_influenza_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_influenza_antibiotic_merge$issuedate) - as.Date(extracta_influenza_antibiotic_merge$obsdate)
		
		#clean up
			extracta_influenza_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_influenza_antibiotic_merge$observation_issuedate_difference)
				extracta_influenza_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_influenza_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_influenza_antibiotic_merge2 <- subset(extracta_influenza_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_influenza_antibiotic_merge2) 		
				extracta_influenza_antibiotic_merge2 <- unique(extracta_influenza_antibiotic_merge2)
					nrow(extracta_influenza_antibiotic_merge2) 		
	
	#For reference
	table(extracta_influenza_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_influenza_antibiotic_merge2$obsdate <- NULL
	extracta_influenza_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_influenza_antibiotic_merge3 <- unique(extracta_influenza_antibiotic_merge2)
			nrow(extracta_influenza_antibiotic_merge3) 	
		
	#clean up
		rm(extracta_influenza_antibiotic_merge)
		rm(extracta_influenza_antibiotic_merge2)
			gc()

#then UTI
names(exta_urinary_tract_infection_combined_slim3)[1] <- "patientid"
tic()
extracta_uti_antibiotic_merge <- exta_urinary_tract_infection_combined_slim3[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() #
		nrow(extracta_uti_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_uti_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_uti_antibiotic_merge$issuedate) - as.Date(extracta_uti_antibiotic_merge$obsdate)
		
		#clean up
			extracta_uti_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_uti_antibiotic_merge$observation_issuedate_difference)
				extracta_uti_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_uti_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_uti_antibiotic_merge2 <- subset(extracta_uti_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_uti_antibiotic_merge2) 		
				extracta_uti_antibiotic_merge2 <- unique(extracta_uti_antibiotic_merge2)
					nrow(extracta_uti_antibiotic_merge2) 		
	
	#For reference
	table(extracta_uti_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_uti_antibiotic_merge2$obsdate <- NULL
	extracta_uti_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_uti_antibiotic_merge3 <- unique(extracta_uti_antibiotic_merge2)
			nrow(extracta_uti_antibiotic_merge3) 
		
	#clean up
		rm(extracta_uti_antibiotic_merge)
		rm(extracta_uti_antibiotic_merge2)
			gc()

#then acute gastroenteritis
names(exta_acute_gastroenteritis_combined_slim3)[1] <- "patientid"
tic()
extracta_acute_gastro_antibiotic_merge <- exta_acute_gastroenteritis_combined_slim3[,c("patientid", "obsdate")] %>%
									left_join(script_extracta_ab_merge_complete, by=c("patientid"))
	toc() #
		nrow(extracta_acute_gastro_antibiotic_merge) 

	#Time difference between observation and issuedate
		extracta_acute_gastro_antibiotic_merge$observation_issuedate_difference <- as.Date(extracta_acute_gastro_antibiotic_merge$issuedate) - as.Date(extracta_acute_gastro_antibiotic_merge$obsdate)
		
		#clean up
			extracta_acute_gastro_antibiotic_merge$observation_issuedate_difference <- gsub(" days", "", extracta_acute_gastro_antibiotic_merge$observation_issuedate_difference)
				extracta_acute_gastro_antibiotic_merge$observation_issuedate_difference <- as.numeric(extracta_acute_gastro_antibiotic_merge$observation_issuedate_difference)
		
	#Cut down to those >=0 and <=7 following obsdate
		extracta_acute_gastro_antibiotic_merge2 <- subset(extracta_acute_gastro_antibiotic_merge, observation_issuedate_difference<=7 & observation_issuedate_difference>=0)
			nrow(extracta_acute_gastro_antibiotic_merge2) 		
				extracta_acute_gastro_antibiotic_merge2 <- unique(extracta_acute_gastro_antibiotic_merge2)
					nrow(extracta_acute_gastro_antibiotic_merge2) 		
	
	#For reference
	table(extracta_acute_gastro_antibiotic_merge2$observation_issuedate_difference)
	
	#So this does produce multiple observations for a single script
	#don't need to know observation past existence <days of script
	#so now remove observation data
	extracta_acute_gastro_antibiotic_merge2$obsdate <- NULL
	extracta_acute_gastro_antibiotic_merge2$observation_issuedate_difference <- NULL
		extracta_acute_gastro_antibiotic_merge3 <- unique(extracta_acute_gastro_antibiotic_merge2)
			nrow(extracta_acute_gastro_antibiotic_merge3) 
		
	#clean up
		rm(extracta_acute_gastro_antibiotic_merge)
		rm(extracta_acute_gastro_antibiotic_merge2)
			gc()

#now time to run summaries & antibiotic prescription data cleaning
#could combine all with appropriate note retained, clean and then separate for summaries?
#bit risky, stick with long code for now

#RTI first
###################################################			
#let's do seasonal presence + count first	
extracta_rti_antibiotic_merge_to_use <- extracta_rti_antibiotic_merge3
	
	#Flu season
	extracta_rti_antibiotic_merge_to_use$issuedate <- as.Date(extracta_rti_antibiotic_merge_to_use$issuedate)
	extracta_rti_antibiotic_merge_to_use$issuedate_year <- format(extracta_rti_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_rti_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_rti_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_rti_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_rti_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_rti_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_rti_antibiotic_merge_to_use$issuedate_year))
				extracta_rti_antibiotic_merge_to_use$flu_season <- paste(extracta_rti_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_rti_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_rti_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_rti_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_rti_antibiotic_season_count <- data.frame(table(extracta_rti_antibiotic_merge_to_use$patientid, extracta_rti_antibiotic_merge_to_use$flu_season))
			nrow(extracta_rti_antibiotic_season_count) 
				extracta_rti_antibiotic_season_count <- extracta_rti_antibiotic_season_count[order(extracta_rti_antibiotic_season_count$Var1, extracta_rti_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_rti_antibiotic_season_count2 <- extracta_rti_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_antibiotic_season_count2) 
				summ_se_tab_full(extracta_rti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_rti_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_rti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_rti_ab_merge_complete_amoxicillin <- subset(extracta_rti_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_rti_ab_merge_complete_amoxicillin) 6440

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_rti_amoxicillin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_amoxicillin$patientid, extracta_rti_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_rti_amoxicillin_season_count) 
				extracta_rti_amoxicillin_season_count <- extracta_rti_amoxicillin_season_count[order(extracta_rti_amoxicillin_season_count$Var1, extracta_rti_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_rti_amoxicillin_season_count2 <- extracta_rti_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_rti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_rti_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_rti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_rti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_rti_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_rti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_rti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_rti_ab_merge_complete_ciprofloxacin <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_rti_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_rti_ciprofloxacin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_ciprofloxacin$patientid, extracta_rti_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_rti_ciprofloxacin_season_count) 
				extracta_rti_ciprofloxacin_season_count <- extracta_rti_ciprofloxacin_season_count[order(extracta_rti_ciprofloxacin_season_count$Var1, extracta_rti_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_rti_ciprofloxacin_season_count2 <- extracta_rti_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_rti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_rti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_rti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_rti_ab_merge_complete_clarithromycin <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_rti_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_rti_clarithromycin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_clarithromycin$patientid, extracta_rti_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_rti_clarithromycin_season_count) 
				extracta_rti_clarithromycin_season_count <- extracta_rti_clarithromycin_season_count[order(extracta_rti_clarithromycin_season_count$Var1, extracta_rti_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_rti_clarithromycin_season_count2 <- extracta_rti_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_clarithromycin_season_count2)
				summ_se_tab_full(extracta_rti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_rti_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_rti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_rti_ab_merge_complete_doxycycline <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_rti_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_rti_doxycycline_season_count <- data.frame(table(extracta_rti_ab_merge_complete_doxycycline$patientid, extracta_rti_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_rti_doxycycline_season_count) 
				extracta_rti_doxycycline_season_count <- extracta_rti_doxycycline_season_count[order(extracta_rti_doxycycline_season_count$Var1, extracta_rti_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_rti_doxycycline_season_count2 <- extracta_rti_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_doxycycline_season_count2) 
				summ_se_tab_full(extracta_rti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_rti_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_rti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_rti_ab_merge_complete_erythromycin <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_rti_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_rti_erythromycin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_erythromycin$patientid, extracta_rti_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_rti_erythromycin_season_count) 
				extracta_rti_erythromycin_season_count <- extracta_rti_erythromycin_season_count[order(extracta_rti_erythromycin_season_count$Var1, extracta_rti_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_rti_erythromycin_season_count2 <- extracta_rti_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_erythromycin_season_count2) 
				summ_se_tab_full(extracta_rti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_rti_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_rti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_rti_ab_merge_complete_flucloxacillin <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_rti_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_rti_flucloxacillin_season_count <- data.frame(table(extracta_rti_ab_merge_complete_flucloxacillin$patientid, extracta_rti_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_rti_flucloxacillin_season_count) 
				extracta_rti_flucloxacillin_season_count <- extracta_rti_flucloxacillin_season_count[order(extracta_rti_flucloxacillin_season_count$Var1, extracta_rti_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_rti_flucloxacillin_season_count2 <- extracta_rti_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_rti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_rti_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_rti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_rti_ab_merge_complete_penicillin_V <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_rti_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_rti_penicillin_V_season_count <- data.frame(table(extracta_rti_ab_merge_complete_penicillin_V$patientid, extracta_rti_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_rti_penicillin_V_season_count) 
				extracta_rti_penicillin_V_season_count <- extracta_rti_penicillin_V_season_count[order(extracta_rti_penicillin_V_season_count$Var1, extracta_rti_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_rti_penicillin_V_season_count2 <- extracta_rti_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_rti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_rti_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_rti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_rti_ab_merge_complete_trimethoprim <- subset(extracta_rti_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_rti_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_rti_trimethoprim_season_count <- data.frame(table(extracta_rti_ab_merge_complete_trimethoprim$patientid, extracta_rti_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_rti_trimethoprim_season_count) 
				extracta_rti_trimethoprim_season_count <- extracta_rti_trimethoprim_season_count[order(extracta_rti_trimethoprim_season_count$Var1, extracta_rti_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_rti_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_rti_trimethoprim_season_count2 <- extracta_rti_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_rti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_rti_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_rti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_rti_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_rti_antibiotic_season_count3 <- extracta_rti_antibiotic_season_count2 %>%
													left_join(extracta_rti_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_rti_antibiotic_season_count4 <- extracta_rti_antibiotic_season_count3 %>%
													left_join(extracta_rti_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_rti_antibiotic_season_count5 <- extracta_rti_antibiotic_season_count4 %>%
													left_join(extracta_rti_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_rti_antibiotic_season_count6 <- extracta_rti_antibiotic_season_count5 %>%
													left_join(extracta_rti_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_rti_antibiotic_season_count7 <- extracta_rti_antibiotic_season_count6 %>%
													left_join(extracta_rti_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_rti_antibiotic_season_count8 <- extracta_rti_antibiotic_season_count7 %>%
													left_join(extracta_rti_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_rti_antibiotic_season_count9 <- extracta_rti_antibiotic_season_count8 %>%
													left_join(extracta_rti_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_rti_antibiotic_season_count10 <- extracta_rti_antibiotic_season_count9 %>%
													left_join(extracta_rti_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_rti_antibiotic_season_count11 <- extracta_rti_antibiotic_season_count10 %>%
													left_join(extracta_rti_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_rti_antibiotic_season_count12 <- extracta_rti_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_rti_antibiotic_season_count)
		rm(extracta_rti_antibiotic_season_count2)
		rm(extracta_rti_antibiotic_season_count3)
		rm(extracta_rti_antibiotic_season_count4)
		rm(extracta_rti_antibiotic_season_count5)
		rm(extracta_rti_antibiotic_season_count6)
		rm(extracta_rti_antibiotic_season_count7)
		rm(extracta_rti_antibiotic_season_count8)
		rm(extracta_rti_antibiotic_season_count9)
		rm(extracta_rti_antibiotic_season_count10)
		rm(extracta_rti_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_rti_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_rti_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_rti_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_rti_antibiotic_merge_to_use$duration2 <- ifelse(extracta_rti_antibiotic_merge_to_use$duration<0, 0, extracta_rti_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_rti_ab_merge_complete2 <- extracta_rti_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_rti_ab_merge_complete2) 
			length(unique(extracta_rti_ab_merge_complete2$patientid)) 
				table(extracta_rti_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_rti_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_rti_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0)
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_rti_ab_merge_complete2$duration3 <- round(extracta_rti_ab_merge_complete2$quantity / extracta_rti_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_rti_ab_merge_complete2$duration3 <- ifelse(extracta_rti_ab_merge_complete2$duration3=="Inf", 0, extracta_rti_ab_merge_complete2$duration3)
					extracta_rti_ab_merge_complete2$duration3 <- ifelse(extracta_rti_ab_merge_complete2$duration3=="-Inf", 0, extracta_rti_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_rti_ab_merge_complete2$duration3 <- ifelse(extracta_rti_ab_merge_complete2$duration3<0, 0, extracta_rti_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_rti_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_rti_ab_merge_complete2$duration3), extracta_rti_ab_merge_complete2$duration2, extracta_rti_ab_merge_complete2$duration3)
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_rti_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_rti_ab_merge_complete2$duration4 <- ifelse(((extracta_rti_ab_merge_complete2$duration3==0 | is.na(extracta_rti_ab_merge_complete2$duration3)) 
																			& extracta_rti_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_rti_ab_merge_complete2$duration2)), 
																			extracta_rti_ab_merge_complete2$duration2, extracta_rti_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_rti_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_rti_ab_merge_complete3 <- extracta_rti_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_rti_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_rti_ab_merge_complete3$duration5), extracta_rti_ab_merge_complete3$duration4, extracta_rti_ab_merge_complete3$duration5)
					extracta_rti_ab_merge_complete3$duration5 <- ifelse(extracta_rti_ab_merge_complete3$duration5==0, extracta_rti_ab_merge_complete3$duration4, extracta_rti_ab_merge_complete3$duration5)
						table(extracta_rti_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_rti_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_rti_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_rti_ab_merge_complete3$paste_productname_quantity <- paste(extracta_rti_ab_merge_complete3$productname, extracta_rti_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_rti_duration_for_quantity_duration3 <- aggregate(extracta_rti_ab_merge_complete3$duration5, by=list(extracta_rti_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_rti_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_rti_duration_quantity")
							median_rti_duration_for_quantity_duration3$median_rti_duration_quantity <- round(median_rti_duration_for_quantity_duration3$median_rti_duration_quantity, digits=0)
								median_rti_duration_for_quantity_duration3 <- median_rti_duration_for_quantity_duration3[order(median_rti_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_rti_duration_for_quantity_duration3) 

				#median prescriptions too
					median_rti_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_rti_prescription_values <- merge(median_rti_duration_for_quantity_duration3, median_rti_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_rti_prescription_values) <- c("paste_productname_quantity", "median_rti_duration_quantity", "n_prescription")
					#Round median to whole value
						median_rti_prescription_values$median_rti_duration_quantity <- round(median_rti_prescription_values$median_rti_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_rti_prescription_values_84_over <- subset(median_rti_prescription_values, median_rti_duration_quantity>=84)
							nrow(median_rti_prescription_values_84_over) 
						
						#112< section
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)

						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_rti_prescription_values$median_rti_duration_quantity)
															
						#<84 section	
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_rti_prescription_values$median_rti_duration_quantity)
						median_rti_prescription_values$median_rti_duration_quantity <- ifelse(median_rti_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_rti_prescription_values$median_rti_duration_quantity)				
							table(median_rti_prescription_values$median_rti_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_rti_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_rti_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_rti_duration_for_quantity_duration3, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_rti_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_rti_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#Merge into main dataset
					extracta_rti_ab_merge_complete4 <- merge(extracta_rti_ab_merge_complete3, median_rti_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_rti_ab_merge_complete4) 
						
				#Combine columns
						extracta_rti_ab_merge_complete4$duration6 <- ifelse(extracta_rti_ab_merge_complete4$duration5==0, extracta_rti_ab_merge_complete4$median_rti_duration_quantity, extracta_rti_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_rti_ab_merge_complete4$duration6[is.na(extracta_rti_ab_merge_complete4$duration6)] <- 0
									table(extracta_rti_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_rti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2) 
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) 
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_rti_ab_merge_complete4 <- subset(extracta_rti_ab_merge_complete4, duration6!=0)
					extracta_rti_ab_merge_complete4 <- rbind(extracta_rti_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_rti_ab_merge_complete4) 
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_rti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2) 
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_rti_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_rti_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_rti_prescription_values2 <- merge(median_rti_duration, median_rti_prescriptions, by="Group.1") 
							names(median_rti_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_rti_prescription_values2$median_course_duration <- round(median_rti_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_rti_prescription_values2$median_course_duration <- ifelse(median_rti_prescription_values2$productname=="Amoram 250mg capsules", 7, median_rti_prescription_values2$median_course_duration)
						median_rti_prescription_values2$median_course_duration <- ifelse(median_rti_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_rti_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_rti_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_rti_ab_merge_complete4 <- merge(extracta_rti_ab_merge_complete4, median_rti_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_rti_ab_merge_complete4) 
								
						#Combine columns
						extracta_rti_ab_merge_complete4$duration7 <- ifelse(extracta_rti_ab_merge_complete4$duration6==0, extracta_rti_ab_merge_complete4$median_course_duration, extracta_rti_ab_merge_complete4$duration6)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
									table(extracta_rti_ab_merge_complete4$duration7)
										
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_rti_ab_merge_complete4$duration7 <- ifelse(extracta_rti_ab_merge_complete4$duration7>84, extracta_rti_ab_merge_complete4$median_rti_duration_quantity, extracta_rti_ab_merge_complete4$duration7)
				extracta_rti_ab_merge_complete4$duration7[is.na(extracta_rti_ab_merge_complete4$duration7)] <- 0	
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_rti_ab_merge_complete4$duration7 <- ifelse(extracta_rti_ab_merge_complete4$duration7==0, extracta_rti_ab_merge_complete4$median_course_duration, extracta_rti_ab_merge_complete4$duration7)
		#	extracta_rti_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_rti_ab_merge_complete4$duration7), extracta_rti_ab_merge_complete4$median_course_duration, extracta_rti_ab_merge_complete4$duration7)
				names(extracta_rti_ab_merge_complete4)[47] <- "duration_final"
					extracta_rti_ab_merge_complete_final <- subset(extracta_rti_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_rti_ab_merge_complete_final) 
							extracta_rti_ab_merge_complete_final <- unique(extracta_rti_ab_merge_complete_final)
								nrow(extracta_rti_ab_merge_complete_final) 
	gc()					
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_rti_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_rti.csv")
		#fwrite(median_rti_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_rti.csv")
	
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_rti_ab_merge_complete_final$script_enddate <- extracta_rti_ab_merge_complete_final$issuedate + extracta_rti_ab_merge_complete_final$duration_final
				#script end season				
				extracta_rti_ab_merge_complete_final$script_enddate <- as.Date(extracta_rti_ab_merge_complete_final$script_enddate)
				extracta_rti_ab_merge_complete_final$script_enddate_year <- format(extracta_rti_ab_merge_complete_final$script_enddate, "%Y")
					extracta_rti_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_rti_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_rti_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_rti_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_rti_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_rti_ab_merge_complete_final$script_enddate_year))
							extracta_rti_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_rti_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_rti_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_rti_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_rti_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_rti_ab_merge_complete_final$not_match_season <- ifelse(extracta_rti_ab_merge_complete_final$flu_season == extracta_rti_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_rti_ab_merge_complete_final$not_match_season)
						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_rti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_rti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_rti_ab_merge_complete_final_minus_not_match <- subset(extracta_rti_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_rti_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_rti_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_rti_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_rti_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_rti_ab_merge_to_use <- rbind(extracta_rti_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_rti_ab_merge_to_use) 	
				extracta_rti_ab_merge_to_use <- unique(extracta_rti_ab_merge_to_use)
					nrow(extracta_rti_ab_merge_to_use) 	
							
		#order
			extracta_rti_ab_merge_to_use <- extracta_rti_ab_merge_to_use[order(extracta_rti_ab_merge_to_use$patientid, extracta_rti_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_rti_ab_merge_to_use$duration_final <- as.numeric(extracta_rti_ab_merge_to_use$duration_final)

				gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_rti_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_rti_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) 
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_rti_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc() 
			extracta_rti_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_ab_exposure_summary))
				nrow(extracta_rti_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_rti_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_rti_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_rti_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)
gc()											
#####################################################		
	#by key antibiotics
		#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_rti_amoxicillin <- subset(extracta_rti_ab_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_rti_amoxicillin) 

		#patient list
			pt_list_amoxicillin <- subset(extracta_rti_amoxicillin, select=c("patientid"))
				pt_list_amoxicillin <- unique(pt_list_amoxicillin)
					nrow(pt_list_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_amoxicillin <- split(pt_list_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_amoxicillin)) {
					assign(new_names[i], pt_list2_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_amoxicillin_exposure_summary))
					nrow(extracta_rti_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
								
	#clavulanic_acid_potentiated_amoxicillin
		extracta_rti_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_rti_ab_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_rti_clavulanic_acid_potentiated_amoxicillin) 

		#patient list
			pt_list_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_rti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid"))
				pt_list_clavulanic_acid_potentiated_amoxicillin <- unique(pt_list_clavulanic_acid_potentiated_amoxicillin)
					nrow(pt_list_clavulanic_acid_potentiated_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clavulanic_acid_potentiated_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clavulanic_acid_potentiated_amoxicillin <- split(pt_list_clavulanic_acid_potentiated_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clavulanic_acid_potentiated_amoxicillin)) {
					assign(new_names[i], pt_list2_clavulanic_acid_potentiated_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary))
					nrow(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
					
	#ciprofloxacin
	extracta_rti_ciprofloxacin <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_rti_ciprofloxacin) 

	#patient list
			pt_list_ciprofloxacin <- subset(extracta_rti_ciprofloxacin, select=c("patientid"))
				pt_list_ciprofloxacin <- unique(pt_list_ciprofloxacin)
					nrow(pt_list_ciprofloxacin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_ciprofloxacin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_ciprofloxacin <- split(pt_list_ciprofloxacin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_ciprofloxacin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_ciprofloxacin)) {
					assign(new_names[i], pt_list2_ciprofloxacin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_ciprofloxacin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_ciprofloxacin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_ciprofloxacin_exposure_summary))
					nrow(extracta_rti_ciprofloxacin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_ciprofloxacin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_ciprofloxacin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
				
#clarithromycin
		extracta_rti_clarithromycin <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_rti_clarithromycin) 

	#patient list
			pt_list_clarithromycin <- subset(extracta_rti_clarithromycin, select=c("patientid"))
				pt_list_clarithromycin <- unique(pt_list_clarithromycin)
					nrow(pt_list_clarithromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clarithromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clarithromycin <- split(pt_list_clarithromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_clarithromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clarithromycin)) {
					assign(new_names[i], pt_list2_clarithromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_clarithromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_clarithromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_clarithromycin_exposure_summary))
					nrow(extracta_rti_clarithromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_clarithromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_clarithromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_clarithromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_clarithromycin_exposure_summary$flu_season), FUN=median)
				#very consistent(7 days)
				
#doxycycline
		extracta_rti_doxycycline <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_rti_doxycycline) 

	#patient list
			pt_list_doxycycline <- subset(extracta_rti_doxycycline, select=c("patientid"))
				pt_list_doxycycline <- unique(pt_list_doxycycline)
					nrow(pt_list_doxycycline) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_doxycycline)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_doxycycline <- split(pt_list_doxycycline,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_doxycycline, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_doxycycline)) {
					assign(new_names[i], pt_list2_doxycycline[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_doxycycline_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_doxycycline_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_doxycycline_exposure_summary))
					nrow(extracta_rti_doxycycline_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_doxycycline_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_doxycycline_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_doxycycline_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_doxycycline_exposure_summary$flu_season), FUN=median)
				#very consistent (28 days)

#erythromycin
		extracta_rti_erythromycin <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_rti_erythromycin) 

	#patient list
			pt_list_erythromycin <- subset(extracta_rti_erythromycin, select=c("patientid"))
				pt_list_erythromycin <- unique(pt_list_erythromycin)
					nrow(pt_list_erythromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_erythromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_erythromycin <- split(pt_list_erythromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_erythromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_erythromycin)) {
					assign(new_names[i], pt_list2_erythromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_erythromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_erythromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_erythromycin_exposure_summary))
					nrow(extracta_rti_erythromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_erythromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_erythromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_erythromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_erythromycin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#flucloxacillin
		extracta_rti_flucloxacillin <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_rti_flucloxacillin) 

	#patient list
			pt_list_flucloxacillin <- subset(extracta_rti_flucloxacillin, select=c("patientid"))
				pt_list_flucloxacillin <- unique(pt_list_flucloxacillin)
					nrow(pt_list_flucloxacillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_flucloxacillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_flucloxacillin <- split(pt_list_flucloxacillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_flucloxacillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_flucloxacillin)) {
					assign(new_names[i], pt_list2_flucloxacillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_flucloxacillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_flucloxacillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_flucloxacillin_exposure_summary))
					nrow(extracta_rti_flucloxacillin_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_flucloxacillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_flucloxacillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_flucloxacillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_flucloxacillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#penicillin V
		extracta_rti_penicillin_V <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_rti_penicillin_V) 

	#patient list
			pt_list_penicillin_V <- subset(extracta_rti_penicillin_V, select=c("patientid"))
				pt_list_penicillin_V <- unique(pt_list_penicillin_V)
					nrow(pt_list_penicillin_V) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_penicillin_V)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_penicillin_V <- split(pt_list_penicillin_V,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_penicillin_V, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_penicillin_V)) {
					assign(new_names[i], pt_list2_penicillin_V[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_penicillin_V_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_penicillin_V_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_penicillin_V_exposure_summary))
					nrow(extracta_rti_penicillin_V_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_penicillin_V_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_penicillin_V_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_penicillin_V_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_penicillin_V_exposure_summary$flu_season), FUN=median)
				
#Trimethoprim
		extracta_rti_trimethoprim <- subset(extracta_rti_ab_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_rti_trimethoprim) 

	#patient list
			pt_list_trimethoprim <- subset(extracta_rti_trimethoprim, select=c("patientid"))
				pt_list_trimethoprim <- unique(pt_list_trimethoprim)
					nrow(pt_list_trimethoprim) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_trimethoprim)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_trimethoprim <- split(pt_list_trimethoprim,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_rti_trimethoprim, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_trimethoprim)) {
					assign(new_names[i], pt_list2_trimethoprim[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_rti_trimethoprim_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_rti_trimethoprim_exposure_summary <- as.data.frame(do.call(rbind, extracta_rti_trimethoprim_exposure_summary))
					nrow(extracta_rti_trimethoprim_exposure_summary) 
											
		#Quick checks
			table(extracta_rti_trimethoprim_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_rti_trimethoprim_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_rti_trimethoprim_exposure_summary$days_antibiotic_exposure, by=list(extracta_rti_trimethoprim_exposure_summary$flu_season), FUN=median)
	
	#then merge with the above, re-order and merge into main dataset
		#Merge all days of exposure together first
			#all and amoxicillin
			rti_antibiotic_exposure_days_final <- extracta_rti_ab_exposure_summary %>%
												left_join(extracta_rti_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final)[4] <- "rti_days_amoxicillin_exposure"
			#clavulanic_acid_potentiated_amoxicillin
			rti_antibiotic_exposure_days_final2 <- rti_antibiotic_exposure_days_final %>%
												left_join(extracta_rti_clavulanic_acid_potentiated_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final2)[5] <- "rti_days_clavulanic_acid_potentiated_amoxicillin_exposure"			
			#ciprofloxacin
			rti_antibiotic_exposure_days_final3 <- rti_antibiotic_exposure_days_final2 %>%
												left_join(extracta_rti_ciprofloxacin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final3)[6] <- "rti_days_ciprofloxacin_exposure"						
			#clarithromycin
			rti_antibiotic_exposure_days_final4 <- rti_antibiotic_exposure_days_final3 %>%
												left_join(extracta_rti_clarithromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final4)[7] <- "rti_days_clarithromycin_exposure"
			#doxycycline
			rti_antibiotic_exposure_days_final5 <- rti_antibiotic_exposure_days_final4 %>%
												left_join(extracta_rti_doxycycline_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final5)[8] <- "rti_days_doxycycline_exposure"
			#erythromycin
			rti_antibiotic_exposure_days_final6 <- rti_antibiotic_exposure_days_final5 %>%
												left_join(extracta_rti_erythromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final6)[9] <- "rti_days_erythromycin_exposure"
			#flucloxacillin
			rti_antibiotic_exposure_days_final7 <- rti_antibiotic_exposure_days_final6 %>%
												left_join(extracta_rti_flucloxacillin_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final7)[10] <- "rti_days_flucloxacillin_exposure"
			#penicillin_V
			rti_antibiotic_exposure_days_final8 <- rti_antibiotic_exposure_days_final7 %>%
												left_join(extracta_rti_penicillin_V_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final8)[11] <- "rti_days_penicillin_V_exposure"
			#trimethoprim
			rti_antibiotic_exposure_days_final9 <- rti_antibiotic_exposure_days_final8 %>%
												left_join(extracta_rti_trimethoprim_exposure_summary, by=c("patientid", "flu_season"))
				names(rti_antibiotic_exposure_days_final9)[12] <- "rti_days_trimethoprim_exposure"												
				names(rti_antibiotic_exposure_days_final9)[3] <- "rti_days_antibiotic_exposure"												
			
			#don't forget NA -> 0
			rti_antibiotic_exposure_days_final10 <- rti_antibiotic_exposure_days_final9 %>%
								mutate_at(c(3:12), ~replace_na(.,0))
						
		#merge into main dataset now
		tic()
		flu_vaccine_seasons26 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE8.txt")
			toc() 
			nrow(flu_vaccine_seasons26) 

		#merge presence
		names(extracta_rti_antibiotic_season_count12)[3:22] <- paste("rti", colnames(extracta_rti_antibiotic_season_count12[3:22]), sep="_")
		flu_vaccine_seasons26$patientid <- as.factor(flu_vaccine_seasons26$patientid)
			tic()
			flu_vaccine_seasons27 <- flu_vaccine_seasons26 %>%
										left_join(extracta_rti_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons27) 
			
		#merge days exposed
		rti_antibiotic_exposure_days_final10$patientid <- as.factor(rti_antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons28 <- flu_vaccine_seasons27 %>%
										left_join(rti_antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons28) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons29 <- flu_vaccine_seasons28 %>%
								mutate_at(c(199:228), ~replace_na(.,0))
			nrow(flu_vaccine_seasons29) 
						
		#re-order
			flu_vaccine_seasons30 <- subset(flu_vaccine_seasons29, select=c(1:198,199,200,219,201,202,220,203,204,221,
																			205,206,222,207,208,223,209,210,224,211,212,	
																			225,213,214,226,215,216,227,217,218,228))

	#clean up
			rm(flu_vaccine_seasons26)
			rm(flu_vaccine_seasons27)
			rm(flu_vaccine_seasons28)
			rm(flu_vaccine_seasons29)
			rm(rti_antibiotic_exposure_days_final)
			rm(rti_antibiotic_exposure_days_final2)
			rm(rti_antibiotic_exposure_days_final3)
			rm(rti_antibiotic_exposure_days_final4)
			rm(rti_antibiotic_exposure_days_final5)
			rm(rti_antibiotic_exposure_days_final6)
			rm(rti_antibiotic_exposure_days_final7)
			rm(rti_antibiotic_exposure_days_final8)
			rm(rti_antibiotic_exposure_days_final9)
				gc()

        fwrite(flu_vaccine_seasons30, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_flu_vaccine_seasons30.txt")
	
        
#################################################################################
#urti
#let's do seasonal presence + count first	
extracta_urti_antibiotic_merge_to_use <- extracta_urti_antibiotic_merge3
	
	#Flu season
	extracta_urti_antibiotic_merge_to_use$issuedate <- as.Date(extracta_urti_antibiotic_merge_to_use$issuedate)
	extracta_urti_antibiotic_merge_to_use$issuedate_year <- format(extracta_urti_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_urti_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_urti_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_urti_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_urti_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_urti_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_urti_antibiotic_merge_to_use$issuedate_year))
				extracta_urti_antibiotic_merge_to_use$flu_season <- paste(extracta_urti_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_urti_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_urti_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_urti_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_urti_antibiotic_season_count <- data.frame(table(extracta_urti_antibiotic_merge_to_use$patientid, extracta_urti_antibiotic_merge_to_use$flu_season))
			nrow(extracta_urti_antibiotic_season_count) 
				extracta_urti_antibiotic_season_count <- extracta_urti_antibiotic_season_count[order(extracta_urti_antibiotic_season_count$Var1, extracta_urti_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_urti_antibiotic_season_count2 <- extracta_urti_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_antibiotic_season_count2) 
				summ_se_tab_full(extracta_urti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_urti_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_urti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_urti_ab_merge_complete_amoxicillin <- subset(extracta_urti_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_urti_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_urti_amoxicillin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_amoxicillin$patientid, extracta_urti_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_urti_amoxicillin_season_count) 
				extracta_urti_amoxicillin_season_count <- extracta_urti_amoxicillin_season_count[order(extracta_urti_amoxicillin_season_count$Var1, extracta_urti_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_urti_amoxicillin_season_count2 <- extracta_urti_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_urti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_urti_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_urti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_urti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_urti_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_urti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_urti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_urti_ab_merge_complete_ciprofloxacin <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_urti_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_urti_ciprofloxacin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_ciprofloxacin$patientid, extracta_urti_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_urti_ciprofloxacin_season_count) 
				extracta_urti_ciprofloxacin_season_count <- extracta_urti_ciprofloxacin_season_count[order(extracta_urti_ciprofloxacin_season_count$Var1, extracta_urti_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_urti_ciprofloxacin_season_count2 <- extracta_urti_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_urti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_urti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_urti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_urti_ab_merge_complete_clarithromycin <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_urti_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_urti_clarithromycin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_clarithromycin$patientid, extracta_urti_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_urti_clarithromycin_season_count) 
				extracta_urti_clarithromycin_season_count <- extracta_urti_clarithromycin_season_count[order(extracta_urti_clarithromycin_season_count$Var1, extracta_urti_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_urti_clarithromycin_season_count2 <- extracta_urti_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_urti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_urti_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_urti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_urti_ab_merge_complete_doxycycline <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_urti_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_urti_doxycycline_season_count <- data.frame(table(extracta_urti_ab_merge_complete_doxycycline$patientid, extracta_urti_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_urti_doxycycline_season_count) 
				extracta_urti_doxycycline_season_count <- extracta_urti_doxycycline_season_count[order(extracta_urti_doxycycline_season_count$Var1, extracta_urti_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_urti_doxycycline_season_count2 <- extracta_urti_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_doxycycline_season_count2) 
				summ_se_tab_full(extracta_urti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_urti_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_urti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_urti_ab_merge_complete_erythromycin <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_urti_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_urti_erythromycin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_erythromycin$patientid, extracta_urti_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_urti_erythromycin_season_count) 
				extracta_urti_erythromycin_season_count <- extracta_urti_erythromycin_season_count[order(extracta_urti_erythromycin_season_count$Var1, extracta_urti_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_urti_erythromycin_season_count2 <- extracta_urti_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_erythromycin_season_count2) 
				summ_se_tab_full(extracta_urti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_urti_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_urti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_urti_ab_merge_complete_flucloxacillin <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_urti_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_urti_flucloxacillin_season_count <- data.frame(table(extracta_urti_ab_merge_complete_flucloxacillin$patientid, extracta_urti_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_urti_flucloxacillin_season_count) 
				extracta_urti_flucloxacillin_season_count <- extracta_urti_flucloxacillin_season_count[order(extracta_urti_flucloxacillin_season_count$Var1, extracta_urti_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_urti_flucloxacillin_season_count2 <- extracta_urti_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_urti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_urti_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_urti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_urti_ab_merge_complete_penicillin_V <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_urti_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_urti_penicillin_V_season_count <- data.frame(table(extracta_urti_ab_merge_complete_penicillin_V$patientid, extracta_urti_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_urti_penicillin_V_season_count) 
				extracta_urti_penicillin_V_season_count <- extracta_urti_penicillin_V_season_count[order(extracta_urti_penicillin_V_season_count$Var1, extracta_urti_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_urti_penicillin_V_season_count2 <- extracta_urti_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_urti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_urti_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_urti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_urti_ab_merge_complete_trimethoprim <- subset(extracta_urti_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_urti_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_urti_trimethoprim_season_count <- data.frame(table(extracta_urti_ab_merge_complete_trimethoprim$patientid, extracta_urti_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_urti_trimethoprim_season_count) 
				extracta_urti_trimethoprim_season_count <- extracta_urti_trimethoprim_season_count[order(extracta_urti_trimethoprim_season_count$Var1, extracta_urti_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_urti_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_urti_trimethoprim_season_count2 <- extracta_urti_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_urti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_urti_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_urti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_urti_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_urti_antibiotic_season_count3 <- extracta_urti_antibiotic_season_count2 %>%
													left_join(extracta_urti_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_urti_antibiotic_season_count4 <- extracta_urti_antibiotic_season_count3 %>%
													left_join(extracta_urti_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_urti_antibiotic_season_count5 <- extracta_urti_antibiotic_season_count4 %>%
													left_join(extracta_urti_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_urti_antibiotic_season_count6 <- extracta_urti_antibiotic_season_count5 %>%
													left_join(extracta_urti_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_urti_antibiotic_season_count7 <- extracta_urti_antibiotic_season_count6 %>%
													left_join(extracta_urti_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_urti_antibiotic_season_count8 <- extracta_urti_antibiotic_season_count7 %>%
													left_join(extracta_urti_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_urti_antibiotic_season_count9 <- extracta_urti_antibiotic_season_count8 %>%
													left_join(extracta_urti_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_urti_antibiotic_season_count10 <- extracta_urti_antibiotic_season_count9 %>%
													left_join(extracta_urti_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_urti_antibiotic_season_count11 <- extracta_urti_antibiotic_season_count10 %>%
													left_join(extracta_urti_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_urti_antibiotic_season_count12 <- extracta_urti_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_urti_antibiotic_season_count)
		rm(extracta_urti_antibiotic_season_count2)
		rm(extracta_urti_antibiotic_season_count3)
		rm(extracta_urti_antibiotic_season_count4)
		rm(extracta_urti_antibiotic_season_count5)
		rm(extracta_urti_antibiotic_season_count6)
		rm(extracta_urti_antibiotic_season_count7)
		rm(extracta_urti_antibiotic_season_count8)
		rm(extracta_urti_antibiotic_season_count9)
		rm(extracta_urti_antibiotic_season_count10)
		rm(extracta_urti_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_urti_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_urti_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_urti_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_urti_antibiotic_merge_to_use$duration2 <- ifelse(extracta_urti_antibiotic_merge_to_use$duration<0, 0, extracta_urti_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_urti_ab_merge_complete2 <- extracta_urti_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_urti_ab_merge_complete2) 
			length(unique(extracta_urti_ab_merge_complete2$patientid))  
				table(extracta_urti_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_urti_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_urti_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_urti_ab_merge_complete2$duration3 <- round(extracta_urti_ab_merge_complete2$quantity / extracta_urti_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_urti_ab_merge_complete2$duration3 <- ifelse(extracta_urti_ab_merge_complete2$duration3=="Inf", 0, extracta_urti_ab_merge_complete2$duration3)
					extracta_urti_ab_merge_complete2$duration3 <- ifelse(extracta_urti_ab_merge_complete2$duration3=="-Inf", 0, extracta_urti_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_urti_ab_merge_complete2$duration3 <- ifelse(extracta_urti_ab_merge_complete2$duration3<0, 0, extracta_urti_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_urti_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_urti_ab_merge_complete2$duration3), extracta_urti_ab_merge_complete2$duration2, extracta_urti_ab_merge_complete2$duration3)
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_urti_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_urti_ab_merge_complete2$duration4 <- ifelse(((extracta_urti_ab_merge_complete2$duration3==0 | is.na(extracta_urti_ab_merge_complete2$duration3)) 
																			& extracta_urti_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_urti_ab_merge_complete2$duration2)), 
																			extracta_urti_ab_merge_complete2$duration2, extracta_urti_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_urti_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_urti_ab_merge_complete3 <- extracta_urti_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_urti_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_urti_ab_merge_complete3$duration5), extracta_urti_ab_merge_complete3$duration4, extracta_urti_ab_merge_complete3$duration5)
					extracta_urti_ab_merge_complete3$duration5 <- ifelse(extracta_urti_ab_merge_complete3$duration5==0, extracta_urti_ab_merge_complete3$duration4, extracta_urti_ab_merge_complete3$duration5)
						table(extracta_urti_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_urti_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_urti_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_urti_ab_merge_complete3$paste_productname_quantity <- paste(extracta_urti_ab_merge_complete3$productname, extracta_urti_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_urti_duration_for_quantity_duration3 <- aggregate(extracta_urti_ab_merge_complete3$duration5, by=list(extracta_urti_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_urti_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_urti_duration_quantity")
							median_urti_duration_for_quantity_duration3$median_urti_duration_quantity <- round(median_urti_duration_for_quantity_duration3$median_urti_duration_quantity, digits=0)
								median_urti_duration_for_quantity_duration3 <- median_urti_duration_for_quantity_duration3[order(median_urti_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_urti_duration_for_quantity_duration3) 

				#median prescriptions too
					median_urti_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_urti_prescription_values <- merge(median_urti_duration_for_quantity_duration3, median_urti_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_urti_prescription_values) <- c("paste_productname_quantity", "median_urti_duration_quantity", "n_prescription")
					#Round median to whole value
						median_urti_prescription_values$median_urti_duration_quantity <- round(median_urti_prescription_values$median_urti_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_urti_prescription_values_84_over <- subset(median_urti_prescription_values, median_urti_duration_quantity>=84)
							nrow(median_urti_prescription_values_84_over) 
						
						#112< section
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)

						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_urti_prescription_values$median_urti_duration_quantity)
															
						#<84 section	
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_urti_prescription_values$median_urti_duration_quantity)
						median_urti_prescription_values$median_urti_duration_quantity <- ifelse(median_urti_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_urti_prescription_values$median_urti_duration_quantity)				
							table(median_urti_prescription_values$median_urti_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_urti_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_urti_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_urti_duration_for_quantity_duration3, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_urti_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_urti_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#Merge into main dataset
					extracta_urti_ab_merge_complete4 <- merge(extracta_urti_ab_merge_complete3, median_urti_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_urti_ab_merge_complete4) 
						
				#Combine columns
						extracta_urti_ab_merge_complete4$duration6 <- ifelse(extracta_urti_ab_merge_complete4$duration5==0, extracta_urti_ab_merge_complete4$median_urti_duration_quantity, extracta_urti_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_urti_ab_merge_complete4$duration6[is.na(extracta_urti_ab_merge_complete4$duration6)] <- 0
									table(extracta_urti_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_urti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2)
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) 
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_urti_ab_merge_complete4 <- subset(extracta_urti_ab_merge_complete4, duration6!=0)
					extracta_urti_ab_merge_complete4 <- rbind(extracta_urti_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_urti_ab_merge_complete4) 
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_urti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2)
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_urti_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_urti_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_urti_prescription_values2 <- merge(median_urti_duration, median_urti_prescriptions, by="Group.1") 
							names(median_urti_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_urti_prescription_values2$median_course_duration <- round(median_urti_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_urti_prescription_values2$median_course_duration <- ifelse(median_urti_prescription_values2$productname=="Amoram 250mg capsules", 7, median_urti_prescription_values2$median_course_duration)
						median_urti_prescription_values2$median_course_duration <- ifelse(median_urti_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_urti_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_urti_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_urti_ab_merge_complete4 <- merge(extracta_urti_ab_merge_complete4, median_urti_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_urti_ab_merge_complete4) 
								
						#Combine columns
						extracta_urti_ab_merge_complete4$duration7 <- ifelse(extracta_urti_ab_merge_complete4$duration6==0, extracta_urti_ab_merge_complete4$median_course_duration, extracta_urti_ab_merge_complete4$duration6)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
									table(extracta_urti_ab_merge_complete4$duration7)
										
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_urti_ab_merge_complete4$duration7 <- ifelse(extracta_urti_ab_merge_complete4$duration7>84, extracta_urti_ab_merge_complete4$median_urti_duration_quantity, extracta_urti_ab_merge_complete4$duration7)
				extracta_urti_ab_merge_complete4$duration7[is.na(extracta_urti_ab_merge_complete4$duration7)] <- 0	
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_urti_ab_merge_complete4$duration7 <- ifelse(extracta_urti_ab_merge_complete4$duration7==0, extracta_urti_ab_merge_complete4$median_course_duration, extracta_urti_ab_merge_complete4$duration7)
		#	extracta_urti_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_urti_ab_merge_complete4$duration7), extracta_urti_ab_merge_complete4$median_course_duration, extracta_urti_ab_merge_complete4$duration7)
				names(extracta_urti_ab_merge_complete4)[47] <- "duration_final"
					extracta_urti_ab_merge_complete_final <- subset(extracta_urti_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_urti_ab_merge_complete_final) 
							extracta_urti_ab_merge_complete_final <- unique(extracta_urti_ab_merge_complete_final)
								nrow(extracta_urti_ab_merge_complete_final) 
						
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_urti_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_urti.csv")
		#fwrite(median_urti_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_urti.csv")
gc()	
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_urti_ab_merge_complete_final$script_enddate <- extracta_urti_ab_merge_complete_final$issuedate + extracta_urti_ab_merge_complete_final$duration_final
				#script end season				
				extracta_urti_ab_merge_complete_final$script_enddate <- as.Date(extracta_urti_ab_merge_complete_final$script_enddate)
				extracta_urti_ab_merge_complete_final$script_enddate_year <- format(extracta_urti_ab_merge_complete_final$script_enddate, "%Y")
					extracta_urti_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_urti_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_urti_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_urti_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_urti_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_urti_ab_merge_complete_final$script_enddate_year))
							extracta_urti_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_urti_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_urti_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_urti_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_urti_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_urti_ab_merge_complete_final$not_match_season <- ifelse(extracta_urti_ab_merge_complete_final$flu_season == extracta_urti_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_urti_ab_merge_complete_final$not_match_season)
						
						#how to deal with this?
						#need a duration count for season before and for season after
						#then season after needs adding as rows to work in calculations, I think?
						#also need to recalculate duration for up to end of season before (over-write?)
						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_urti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_urti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_urti_ab_merge_complete_final_minus_not_match <- subset(extracta_urti_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_urti_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_urti_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_urti_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_urti_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_urti_ab_merge_to_use <- rbind(extracta_urti_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_urti_ab_merge_to_use) 	
				extracta_urti_ab_merge_to_use <- unique(extracta_urti_ab_merge_to_use)
					nrow(extracta_urti_ab_merge_to_use) 	
							
		#order
			extracta_urti_ab_merge_to_use <- extracta_urti_ab_merge_to_use[order(extracta_urti_ab_merge_to_use$patientid, extracta_urti_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_urti_ab_merge_to_use$duration_final <- as.numeric(extracta_urti_ab_merge_to_use$duration_final)

				gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_urti_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_urti_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) #
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_urti_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc() 
			extracta_urti_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_ab_exposure_summary))
				nrow(extracta_urti_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_urti_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_urti_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_urti_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)
											
#####################################################		
	#by key antibiotics
		#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_urti_amoxicillin <- subset(extracta_urti_ab_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_urti_amoxicillin) 

		#patient list
			pt_list_amoxicillin <- subset(extracta_urti_amoxicillin, select=c("patientid"))
				pt_list_amoxicillin <- unique(pt_list_amoxicillin)
					nrow(pt_list_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_amoxicillin <- split(pt_list_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_amoxicillin)) {
					assign(new_names[i], pt_list2_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_amoxicillin_exposure_summary))
					nrow(extracta_urti_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
								
	#clavulanic_acid_potentiated_amoxicillin
		extracta_urti_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_urti_ab_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_urti_clavulanic_acid_potentiated_amoxicillin) 

		#patient list
			pt_list_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_urti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid"))
				pt_list_clavulanic_acid_potentiated_amoxicillin <- unique(pt_list_clavulanic_acid_potentiated_amoxicillin)
					nrow(pt_list_clavulanic_acid_potentiated_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clavulanic_acid_potentiated_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clavulanic_acid_potentiated_amoxicillin <- split(pt_list_clavulanic_acid_potentiated_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clavulanic_acid_potentiated_amoxicillin)) {
					assign(new_names[i], pt_list2_clavulanic_acid_potentiated_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary))
					nrow(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$flu_season), FUN=median)
					
	#ciprofloxacin
	extracta_urti_ciprofloxacin <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_urti_ciprofloxacin) 

	#patient list
			pt_list_ciprofloxacin <- subset(extracta_urti_ciprofloxacin, select=c("patientid"))
				pt_list_ciprofloxacin <- unique(pt_list_ciprofloxacin)
					nrow(pt_list_ciprofloxacin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_ciprofloxacin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_ciprofloxacin <- split(pt_list_ciprofloxacin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_ciprofloxacin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_ciprofloxacin)) {
					assign(new_names[i], pt_list2_ciprofloxacin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_ciprofloxacin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_ciprofloxacin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_ciprofloxacin_exposure_summary))
					nrow(extracta_urti_ciprofloxacin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_ciprofloxacin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_ciprofloxacin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
				
#clarithromycin
		extracta_urti_clarithromycin <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_urti_clarithromycin) 

	#patient list
			pt_list_clarithromycin <- subset(extracta_urti_clarithromycin, select=c("patientid"))
				pt_list_clarithromycin <- unique(pt_list_clarithromycin)
					nrow(pt_list_clarithromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clarithromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clarithromycin <- split(pt_list_clarithromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_clarithromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clarithromycin)) {
					assign(new_names[i], pt_list2_clarithromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_clarithromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_clarithromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_clarithromycin_exposure_summary))
					nrow(extracta_urti_clarithromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_clarithromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_clarithromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_clarithromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_clarithromycin_exposure_summary$flu_season), FUN=median)
				#very consistent(7 days)
				
#doxycycline
		extracta_urti_doxycycline <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_urti_doxycycline) 

	#patient list
			pt_list_doxycycline <- subset(extracta_urti_doxycycline, select=c("patientid"))
				pt_list_doxycycline <- unique(pt_list_doxycycline)
					nrow(pt_list_doxycycline) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_doxycycline)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_doxycycline <- split(pt_list_doxycycline,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_doxycycline, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_doxycycline)) {
					assign(new_names[i], pt_list2_doxycycline[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_doxycycline_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_doxycycline_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_doxycycline_exposure_summary))
					nrow(extracta_urti_doxycycline_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_doxycycline_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_doxycycline_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_doxycycline_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_doxycycline_exposure_summary$flu_season), FUN=median)
				#very consistent (28 days)

#erythromycin
		extracta_urti_erythromycin <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_urti_erythromycin) 

	#patient list
			pt_list_erythromycin <- subset(extracta_urti_erythromycin, select=c("patientid"))
				pt_list_erythromycin <- unique(pt_list_erythromycin)
					nrow(pt_list_erythromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_erythromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_erythromycin <- split(pt_list_erythromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_erythromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_erythromycin)) {
					assign(new_names[i], pt_list2_erythromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_erythromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 

				extracta_urti_erythromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_erythromycin_exposure_summary))
					nrow(extracta_urti_erythromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_erythromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_erythromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_erythromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_erythromycin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#flucloxacillin
		extracta_urti_flucloxacillin <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_urti_flucloxacillin) 

	#patient list
			pt_list_flucloxacillin <- subset(extracta_urti_flucloxacillin, select=c("patientid"))
				pt_list_flucloxacillin <- unique(pt_list_flucloxacillin)
					nrow(pt_list_flucloxacillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_flucloxacillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_flucloxacillin <- split(pt_list_flucloxacillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_flucloxacillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_flucloxacillin)) {
					assign(new_names[i], pt_list2_flucloxacillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_flucloxacillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_flucloxacillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_flucloxacillin_exposure_summary))
					nrow(extracta_urti_flucloxacillin_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_flucloxacillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_flucloxacillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_flucloxacillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_flucloxacillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#penicillin V
		extracta_urti_penicillin_V <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_urti_penicillin_V) 

	#patient list
			pt_list_penicillin_V <- subset(extracta_urti_penicillin_V, select=c("patientid"))
				pt_list_penicillin_V <- unique(pt_list_penicillin_V)
					nrow(pt_list_penicillin_V) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_penicillin_V)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_penicillin_V <- split(pt_list_penicillin_V,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_penicillin_V, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_penicillin_V)) {
					assign(new_names[i], pt_list2_penicillin_V[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_penicillin_V_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_penicillin_V_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_penicillin_V_exposure_summary))
					nrow(extracta_urti_penicillin_V_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_penicillin_V_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_penicillin_V_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_penicillin_V_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_penicillin_V_exposure_summary$flu_season), FUN=median)
				
				
#Trimethoprim
		extracta_urti_trimethoprim <- subset(extracta_urti_ab_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_urti_trimethoprim) 

	#patient list
			pt_list_trimethoprim <- subset(extracta_urti_trimethoprim, select=c("patientid"))
				pt_list_trimethoprim <- unique(pt_list_trimethoprim)
					nrow(pt_list_trimethoprim) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_trimethoprim)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_trimethoprim <- split(pt_list_trimethoprim,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_urti_trimethoprim, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_trimethoprim)) {
					assign(new_names[i], pt_list2_trimethoprim[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_urti_trimethoprim_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_urti_trimethoprim_exposure_summary <- as.data.frame(do.call(rbind, extracta_urti_trimethoprim_exposure_summary))
					nrow(extracta_urti_trimethoprim_exposure_summary) 
											
		#Quick checks
			table(extracta_urti_trimethoprim_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_urti_trimethoprim_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_urti_trimethoprim_exposure_summary$days_antibiotic_exposure, by=list(extracta_urti_trimethoprim_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
	
	#then merge with the above, re-order and merge into main dataset
		#Merge all days of exposure together first
			#all and amoxicillin
			urti_antibiotic_exposure_days_final <- extracta_urti_ab_exposure_summary %>%
												left_join(extracta_urti_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final)[4] <- "urti_days_amoxicillin_exposure"
			#clavulanic_acid_potentiated_amoxicillin
			urti_antibiotic_exposure_days_final2 <- urti_antibiotic_exposure_days_final %>%
												left_join(extracta_urti_clavulanic_acid_potentiated_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final2)[5] <- "urti_days_clavulanic_acid_potentiated_amoxicillin_exposure"			
			#ciprofloxacin
			urti_antibiotic_exposure_days_final3 <- urti_antibiotic_exposure_days_final2 %>%
												left_join(extracta_urti_ciprofloxacin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final3)[6] <- "urti_days_ciprofloxacin_exposure"						
			#clarithromycin
			urti_antibiotic_exposure_days_final4 <- urti_antibiotic_exposure_days_final3 %>%
												left_join(extracta_urti_clarithromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final4)[7] <- "urti_days_clarithromycin_exposure"
			#doxycycline
			urti_antibiotic_exposure_days_final5 <- urti_antibiotic_exposure_days_final4 %>%
												left_join(extracta_urti_doxycycline_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final5)[8] <- "urti_days_doxycycline_exposure"
			#erythromycin
			urti_antibiotic_exposure_days_final6 <- urti_antibiotic_exposure_days_final5 %>%
												left_join(extracta_urti_erythromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final6)[9] <- "urti_days_erythromycin_exposure"
			#flucloxacillin
			urti_antibiotic_exposure_days_final7 <- urti_antibiotic_exposure_days_final6 %>%
												left_join(extracta_urti_flucloxacillin_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final7)[10] <- "urti_days_flucloxacillin_exposure"
			#penicillin_V
			urti_antibiotic_exposure_days_final8 <- urti_antibiotic_exposure_days_final7 %>%
												left_join(extracta_urti_penicillin_V_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final8)[11] <- "urti_days_penicillin_V_exposure"
			#trimethoprim
			urti_antibiotic_exposure_days_final9 <- urti_antibiotic_exposure_days_final8 %>%
												left_join(extracta_urti_trimethoprim_exposure_summary, by=c("patientid", "flu_season"))
				names(urti_antibiotic_exposure_days_final9)[12] <- "urti_days_trimethoprim_exposure"												
				names(urti_antibiotic_exposure_days_final9)[3] <- "urti_days_antibiotic_exposure"												
			
			#don't forget NA -> 0
			urti_antibiotic_exposure_days_final10 <- urti_antibiotic_exposure_days_final9 %>%
								mutate_at(c(3:12), ~replace_na(.,0))
						
		#merge into main dataset now
		#merge presence
		names(extracta_urti_antibiotic_season_count12)[3:22] <- paste("urti", colnames(extracta_urti_antibiotic_season_count12[3:22]), sep="_")
			tic()
			flu_vaccine_seasons31 <- flu_vaccine_seasons30 %>%
										left_join(extracta_urti_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons31) 
			
		#merge days exposed
		urti_antibiotic_exposure_days_final10$patientid <- as.factor(urti_antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons32 <- flu_vaccine_seasons31 %>%
										left_join(urti_antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons32) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons33 <- flu_vaccine_seasons32 %>%
								mutate_at(c(229:258), ~replace_na(.,0))
			nrow(flu_vaccine_seasons33) 
						
		#re-order
			flu_vaccine_seasons34 <- subset(flu_vaccine_seasons33, select=c(1:228,229,230,249,231,232,250,233,234,
																			251,235,236,252,237,238,253,239,240,
																			254,241,242,255,243,244,256,245,246,257,
																			247,248,258))
	#clean up
			rm(flu_vaccine_seasons30)
			rm(flu_vaccine_seasons31)
			rm(flu_vaccine_seasons32)
			rm(flu_vaccine_seasons33)
			rm(urti_antibiotic_exposure_days_final)
			rm(urti_antibiotic_exposure_days_final2)
			rm(urti_antibiotic_exposure_days_final3)
			rm(urti_antibiotic_exposure_days_final4)
			rm(urti_antibiotic_exposure_days_final5)
			rm(urti_antibiotic_exposure_days_final6)
			rm(urti_antibiotic_exposure_days_final7)
			rm(urti_antibiotic_exposure_days_final8)
			rm(urti_antibiotic_exposure_days_final9)
				gc()

#################################################################################
#lrti
#let's do seasonal presence + count first	
extracta_lrti_antibiotic_merge_to_use <- extracta_lrti_antibiotic_merge3
	
	#Flu season
	extracta_lrti_antibiotic_merge_to_use$issuedate <- as.Date(extracta_lrti_antibiotic_merge_to_use$issuedate)
	extracta_lrti_antibiotic_merge_to_use$issuedate_year <- format(extracta_lrti_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_lrti_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_lrti_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_lrti_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_lrti_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_lrti_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_lrti_antibiotic_merge_to_use$issuedate_year))
				extracta_lrti_antibiotic_merge_to_use$flu_season <- paste(extracta_lrti_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_lrti_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_lrti_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_lrti_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_lrti_antibiotic_season_count <- data.frame(table(extracta_lrti_antibiotic_merge_to_use$patientid, extracta_lrti_antibiotic_merge_to_use$flu_season))
			nrow(extracta_lrti_antibiotic_season_count) 
				extracta_lrti_antibiotic_season_count <- extracta_lrti_antibiotic_season_count[order(extracta_lrti_antibiotic_season_count$Var1, extracta_lrti_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_lrti_antibiotic_season_count2 <- extracta_lrti_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_antibiotic_season_count2) 
				summ_se_tab_full(extracta_lrti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_lrti_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_lrti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_lrti_ab_merge_complete_amoxicillin <- subset(extracta_lrti_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_lrti_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_lrti_amoxicillin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_amoxicillin$patientid, extracta_lrti_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_lrti_amoxicillin_season_count) 
				extracta_lrti_amoxicillin_season_count <- extracta_lrti_amoxicillin_season_count[order(extracta_lrti_amoxicillin_season_count$Var1, extracta_lrti_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_lrti_amoxicillin_season_count2 <- extracta_lrti_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_lrti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_lrti_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_lrti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_lrti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_lrti_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_lrti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_lrti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_lrti_ab_merge_complete_ciprofloxacin <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_lrti_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_lrti_ciprofloxacin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_ciprofloxacin$patientid, extracta_lrti_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_lrti_ciprofloxacin_season_count) 
				extracta_lrti_ciprofloxacin_season_count <- extracta_lrti_ciprofloxacin_season_count[order(extracta_lrti_ciprofloxacin_season_count$Var1, extracta_lrti_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_lrti_ciprofloxacin_season_count2 <- extracta_lrti_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_lrti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_lrti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_lrti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_lrti_ab_merge_complete_clarithromycin <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_lrti_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_lrti_clarithromycin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_clarithromycin$patientid, extracta_lrti_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_lrti_clarithromycin_season_count) 
				extracta_lrti_clarithromycin_season_count <- extracta_lrti_clarithromycin_season_count[order(extracta_lrti_clarithromycin_season_count$Var1, extracta_lrti_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_lrti_clarithromycin_season_count2 <- extracta_lrti_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_lrti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_lrti_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_lrti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_lrti_ab_merge_complete_doxycycline <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_lrti_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_lrti_doxycycline_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_doxycycline$patientid, extracta_lrti_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_lrti_doxycycline_season_count) 
				extracta_lrti_doxycycline_season_count <- extracta_lrti_doxycycline_season_count[order(extracta_lrti_doxycycline_season_count$Var1, extracta_lrti_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_lrti_doxycycline_season_count2 <- extracta_lrti_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_doxycycline_season_count2) 
				summ_se_tab_full(extracta_lrti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_lrti_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_lrti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_lrti_ab_merge_complete_erythromycin <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_lrti_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_lrti_erythromycin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_erythromycin$patientid, extracta_lrti_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_lrti_erythromycin_season_count) 
				extracta_lrti_erythromycin_season_count <- extracta_lrti_erythromycin_season_count[order(extracta_lrti_erythromycin_season_count$Var1, extracta_lrti_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_lrti_erythromycin_season_count2 <- extracta_lrti_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_erythromycin_season_count2) 
				summ_se_tab_full(extracta_lrti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_lrti_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_lrti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_lrti_ab_merge_complete_flucloxacillin <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_lrti_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_lrti_flucloxacillin_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_flucloxacillin$patientid, extracta_lrti_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_lrti_flucloxacillin_season_count) 
				extracta_lrti_flucloxacillin_season_count <- extracta_lrti_flucloxacillin_season_count[order(extracta_lrti_flucloxacillin_season_count$Var1, extracta_lrti_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_lrti_flucloxacillin_season_count2 <- extracta_lrti_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_lrti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_lrti_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_lrti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_lrti_ab_merge_complete_penicillin_V <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_lrti_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_lrti_penicillin_V_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_penicillin_V$patientid, extracta_lrti_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_lrti_penicillin_V_season_count) 
				extracta_lrti_penicillin_V_season_count <- extracta_lrti_penicillin_V_season_count[order(extracta_lrti_penicillin_V_season_count$Var1, extracta_lrti_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_lrti_penicillin_V_season_count2 <- extracta_lrti_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_lrti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_lrti_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_lrti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_lrti_ab_merge_complete_trimethoprim <- subset(extracta_lrti_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_lrti_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_lrti_trimethoprim_season_count <- data.frame(table(extracta_lrti_ab_merge_complete_trimethoprim$patientid, extracta_lrti_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_lrti_trimethoprim_season_count) 
				extracta_lrti_trimethoprim_season_count <- extracta_lrti_trimethoprim_season_count[order(extracta_lrti_trimethoprim_season_count$Var1, extracta_lrti_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_lrti_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_lrti_trimethoprim_season_count2 <- extracta_lrti_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_lrti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_lrti_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_lrti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_lrti_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_lrti_antibiotic_season_count3 <- extracta_lrti_antibiotic_season_count2 %>%
													left_join(extracta_lrti_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_lrti_antibiotic_season_count4 <- extracta_lrti_antibiotic_season_count3 %>%
													left_join(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_lrti_antibiotic_season_count5 <- extracta_lrti_antibiotic_season_count4 %>%
													left_join(extracta_lrti_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_lrti_antibiotic_season_count6 <- extracta_lrti_antibiotic_season_count5 %>%
													left_join(extracta_lrti_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_lrti_antibiotic_season_count7 <- extracta_lrti_antibiotic_season_count6 %>%
													left_join(extracta_lrti_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_lrti_antibiotic_season_count8 <- extracta_lrti_antibiotic_season_count7 %>%
													left_join(extracta_lrti_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_lrti_antibiotic_season_count9 <- extracta_lrti_antibiotic_season_count8 %>%
													left_join(extracta_lrti_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_lrti_antibiotic_season_count10 <- extracta_lrti_antibiotic_season_count9 %>%
													left_join(extracta_lrti_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_lrti_antibiotic_season_count11 <- extracta_lrti_antibiotic_season_count10 %>%
													left_join(extracta_lrti_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_lrti_antibiotic_season_count12 <- extracta_lrti_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_lrti_antibiotic_season_count)
		rm(extracta_lrti_antibiotic_season_count2)
		rm(extracta_lrti_antibiotic_season_count3)
		rm(extracta_lrti_antibiotic_season_count4)
		rm(extracta_lrti_antibiotic_season_count5)
		rm(extracta_lrti_antibiotic_season_count6)
		rm(extracta_lrti_antibiotic_season_count7)
		rm(extracta_lrti_antibiotic_season_count8)
		rm(extracta_lrti_antibiotic_season_count9)
		rm(extracta_lrti_antibiotic_season_count10)
		rm(extracta_lrti_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_lrti_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_lrti_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_lrti_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_lrti_antibiotic_merge_to_use$duration2 <- ifelse(extracta_lrti_antibiotic_merge_to_use$duration<0, 0, extracta_lrti_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_lrti_ab_merge_complete2 <- extracta_lrti_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_lrti_ab_merge_complete2) 
			length(unique(extracta_lrti_ab_merge_complete2$patientid)) 
				table(extracta_lrti_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_lrti_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_lrti_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_lrti_ab_merge_complete2$duration3 <- round(extracta_lrti_ab_merge_complete2$quantity / extracta_lrti_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_lrti_ab_merge_complete2$duration3 <- ifelse(extracta_lrti_ab_merge_complete2$duration3=="Inf", 0, extracta_lrti_ab_merge_complete2$duration3)
					extracta_lrti_ab_merge_complete2$duration3 <- ifelse(extracta_lrti_ab_merge_complete2$duration3=="-Inf", 0, extracta_lrti_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_lrti_ab_merge_complete2$duration3 <- ifelse(extracta_lrti_ab_merge_complete2$duration3<0, 0, extracta_lrti_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_lrti_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_lrti_ab_merge_complete2$duration3), extracta_lrti_ab_merge_complete2$duration2, extracta_lrti_ab_merge_complete2$duration3)
					
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_lrti_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_lrti_ab_merge_complete2$duration4 <- ifelse(((extracta_lrti_ab_merge_complete2$duration3==0 | is.na(extracta_lrti_ab_merge_complete2$duration3)) 
																			& extracta_lrti_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_lrti_ab_merge_complete2$duration2)), 
																			extracta_lrti_ab_merge_complete2$duration2, extracta_lrti_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_lrti_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_lrti_ab_merge_complete3 <- extracta_lrti_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_lrti_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_lrti_ab_merge_complete3$duration5), extracta_lrti_ab_merge_complete3$duration4, extracta_lrti_ab_merge_complete3$duration5)
					extracta_lrti_ab_merge_complete3$duration5 <- ifelse(extracta_lrti_ab_merge_complete3$duration5==0, extracta_lrti_ab_merge_complete3$duration4, extracta_lrti_ab_merge_complete3$duration5)
						table(extracta_lrti_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_lrti_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_lrti_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_lrti_ab_merge_complete3$paste_productname_quantity <- paste(extracta_lrti_ab_merge_complete3$productname, extracta_lrti_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_lrti_duration_for_quantity_duration3 <- aggregate(extracta_lrti_ab_merge_complete3$duration5, by=list(extracta_lrti_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_lrti_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_lrti_duration_quantity")
							median_lrti_duration_for_quantity_duration3$median_lrti_duration_quantity <- round(median_lrti_duration_for_quantity_duration3$median_lrti_duration_quantity, digits=0)
								median_lrti_duration_for_quantity_duration3 <- median_lrti_duration_for_quantity_duration3[order(median_lrti_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_lrti_duration_for_quantity_duration3) 

				#median prescriptions too
					median_lrti_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_lrti_prescription_values <- merge(median_lrti_duration_for_quantity_duration3, median_lrti_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_lrti_prescription_values) <- c("paste_productname_quantity", "median_lrti_duration_quantity", "n_prescription")
					#Round median to whole value
						median_lrti_prescription_values$median_lrti_duration_quantity <- round(median_lrti_prescription_values$median_lrti_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_lrti_prescription_values_84_over <- subset(median_lrti_prescription_values, median_lrti_duration_quantity>=84)
							nrow(median_lrti_prescription_values_84_over) 
						
						#112< section
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)

						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 7, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_lrti_prescription_values$median_lrti_duration_quantity)
															
						#<84 section	
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_lrti_prescription_values$median_lrti_duration_quantity)
						median_lrti_prescription_values$median_lrti_duration_quantity <- ifelse(median_lrti_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_lrti_prescription_values$median_lrti_duration_quantity)				
							table(median_lrti_prescription_values$median_lrti_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_lrti_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_lrti_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_lrti_duration_for_quantity_duration3, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_lrti_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_lrti_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#correct
				
				#Merge into main dataset
					extracta_lrti_ab_merge_complete4 <- merge(extracta_lrti_ab_merge_complete3, median_lrti_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_lrti_ab_merge_complete4) 
						
				#Combine columns
						extracta_lrti_ab_merge_complete4$duration6 <- ifelse(extracta_lrti_ab_merge_complete4$duration5==0, extracta_lrti_ab_merge_complete4$median_lrti_duration_quantity, extracta_lrti_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_lrti_ab_merge_complete4$duration6[is.na(extracta_lrti_ab_merge_complete4$duration6)] <- 0
									table(extracta_lrti_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_lrti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2)
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) 
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_lrti_ab_merge_complete4 <- subset(extracta_lrti_ab_merge_complete4, duration6!=0)
					extracta_lrti_ab_merge_complete4 <- rbind(extracta_lrti_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_lrti_ab_merge_complete4) 
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_lrti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2)
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_lrti_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_lrti_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_lrti_prescription_values2 <- merge(median_lrti_duration, median_lrti_prescriptions, by="Group.1") 
							names(median_lrti_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_lrti_prescription_values2$median_course_duration <- round(median_lrti_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_lrti_prescription_values2$median_course_duration <- ifelse(median_lrti_prescription_values2$productname=="Amoram 250mg capsules", 7, median_lrti_prescription_values2$median_course_duration)
						median_lrti_prescription_values2$median_course_duration <- ifelse(median_lrti_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_lrti_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_lrti_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_lrti_ab_merge_complete4 <- merge(extracta_lrti_ab_merge_complete4, median_lrti_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_lrti_ab_merge_complete4) 
								
						#Combine columns
						extracta_lrti_ab_merge_complete4$duration7 <- ifelse(extracta_lrti_ab_merge_complete4$duration6==0, extracta_lrti_ab_merge_complete4$median_course_duration, extracta_lrti_ab_merge_complete4$duration6)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
									table(extracta_lrti_ab_merge_complete4$duration7)
										
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_lrti_ab_merge_complete4$duration7 <- ifelse(extracta_lrti_ab_merge_complete4$duration7>84, extracta_lrti_ab_merge_complete4$median_lrti_duration_quantity, extracta_lrti_ab_merge_complete4$duration7)
				extracta_lrti_ab_merge_complete4$duration7[is.na(extracta_lrti_ab_merge_complete4$duration7)] <- 0	
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_lrti_ab_merge_complete4$duration7 <- ifelse(extracta_lrti_ab_merge_complete4$duration7==0, extracta_lrti_ab_merge_complete4$median_course_duration, extracta_lrti_ab_merge_complete4$duration7)
		#	extracta_lrti_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_lrti_ab_merge_complete4$duration7), extracta_lrti_ab_merge_complete4$median_course_duration, extracta_lrti_ab_merge_complete4$duration7)
				names(extracta_lrti_ab_merge_complete4)[47] <- "duration_final"
					extracta_lrti_ab_merge_complete_final <- subset(extracta_lrti_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_lrti_ab_merge_complete_final) 
							extracta_lrti_ab_merge_complete_final <- unique(extracta_lrti_ab_merge_complete_final)
								nrow(extracta_lrti_ab_merge_complete_final) 
						
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_lrti_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_lrti.csv")
		#fwrite(median_lrti_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_lrti.csv")
	gc()
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_lrti_ab_merge_complete_final$script_enddate <- extracta_lrti_ab_merge_complete_final$issuedate + extracta_lrti_ab_merge_complete_final$duration_final
				#script end season				
				extracta_lrti_ab_merge_complete_final$script_enddate <- as.Date(extracta_lrti_ab_merge_complete_final$script_enddate)
				extracta_lrti_ab_merge_complete_final$script_enddate_year <- format(extracta_lrti_ab_merge_complete_final$script_enddate, "%Y")
					extracta_lrti_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_lrti_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_lrti_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_lrti_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_lrti_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_lrti_ab_merge_complete_final$script_enddate_year))
							extracta_lrti_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_lrti_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_lrti_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_lrti_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_lrti_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_lrti_ab_merge_complete_final$not_match_season <- ifelse(extracta_lrti_ab_merge_complete_final$flu_season == extracta_lrti_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_lrti_ab_merge_complete_final$not_match_season)
						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_lrti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_lrti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_lrti_ab_merge_complete_final_minus_not_match <- subset(extracta_lrti_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_lrti_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_lrti_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_lrti_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_lrti_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_lrti_ab_merge_to_use <- rbind(extracta_lrti_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_lrti_ab_merge_to_use) 	
				extracta_lrti_ab_merge_to_use <- unique(extracta_lrti_ab_merge_to_use)
					nrow(extracta_lrti_ab_merge_to_use) 	
							
		#order
			extracta_lrti_ab_merge_to_use <- extracta_lrti_ab_merge_to_use[order(extracta_lrti_ab_merge_to_use$patientid, extracta_lrti_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_lrti_ab_merge_to_use$duration_final <- as.numeric(extracta_lrti_ab_merge_to_use$duration_final)

				gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_lrti_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_lrti_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) 
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_lrti_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc() 
			extracta_lrti_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_ab_exposure_summary))
				nrow(extracta_lrti_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_lrti_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_lrti_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_lrti_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)

		gc()											
#####################################################		
	#by key antibiotics
		#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_lrti_amoxicillin <- subset(extracta_lrti_ab_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_lrti_amoxicillin) 

		#patient list
			pt_list_amoxicillin <- subset(extracta_lrti_amoxicillin, select=c("patientid"))
				pt_list_amoxicillin <- unique(pt_list_amoxicillin)
					nrow(pt_list_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_amoxicillin <- split(pt_list_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_amoxicillin)) {
					assign(new_names[i], pt_list2_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_amoxicillin_exposure_summary))
					nrow(extracta_lrti_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
								
	#clavulanic_acid_potentiated_amoxicillin
		extracta_lrti_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_lrti_ab_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_lrti_clavulanic_acid_potentiated_amoxicillin) 

		#patient list
			pt_list_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_lrti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid"))
				pt_list_clavulanic_acid_potentiated_amoxicillin <- unique(pt_list_clavulanic_acid_potentiated_amoxicillin)
					nrow(pt_list_clavulanic_acid_potentiated_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clavulanic_acid_potentiated_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clavulanic_acid_potentiated_amoxicillin <- split(pt_list_clavulanic_acid_potentiated_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clavulanic_acid_potentiated_amoxicillin)) {
					assign(new_names[i], pt_list2_clavulanic_acid_potentiated_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc()
				extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary))
					nrow(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
					
	#ciprofloxacin
	extracta_lrti_ciprofloxacin <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_lrti_ciprofloxacin) 

	#patient list
			pt_list_ciprofloxacin <- subset(extracta_lrti_ciprofloxacin, select=c("patientid"))
				pt_list_ciprofloxacin <- unique(pt_list_ciprofloxacin)
					nrow(pt_list_ciprofloxacin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_ciprofloxacin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_ciprofloxacin <- split(pt_list_ciprofloxacin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_ciprofloxacin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_ciprofloxacin)) {
					assign(new_names[i], pt_list2_ciprofloxacin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_ciprofloxacin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_ciprofloxacin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_ciprofloxacin_exposure_summary))
					nrow(extracta_lrti_ciprofloxacin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_ciprofloxacin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_ciprofloxacin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
				
#clarithromycin
		extracta_lrti_clarithromycin <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_lrti_clarithromycin) 

	#patient list
			pt_list_clarithromycin <- subset(extracta_lrti_clarithromycin, select=c("patientid"))
				pt_list_clarithromycin <- unique(pt_list_clarithromycin)
					nrow(pt_list_clarithromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clarithromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clarithromycin <- split(pt_list_clarithromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_clarithromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clarithromycin)) {
					assign(new_names[i], pt_list2_clarithromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_clarithromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_clarithromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_clarithromycin_exposure_summary))
					nrow(extracta_lrti_clarithromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_clarithromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_clarithromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_clarithromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_clarithromycin_exposure_summary$flu_season), FUN=median)
				#very consistent(7 days)
				
#doxycycline
		extracta_lrti_doxycycline <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_lrti_doxycycline) 

	#patient list
			pt_list_doxycycline <- subset(extracta_lrti_doxycycline, select=c("patientid"))
				pt_list_doxycycline <- unique(pt_list_doxycycline)
					nrow(pt_list_doxycycline) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_doxycycline)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_doxycycline <- split(pt_list_doxycycline,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_doxycycline, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 

		#batches
			for (i in 1:length(pt_list2_doxycycline)) {
					assign(new_names[i], pt_list2_doxycycline[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_doxycycline_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_doxycycline_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_doxycycline_exposure_summary))
					nrow(extracta_lrti_doxycycline_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_doxycycline_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_doxycycline_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_doxycycline_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_doxycycline_exposure_summary$flu_season), FUN=median)
				#very consistent (28 days)

#erythromycin
		extracta_lrti_erythromycin <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_lrti_erythromycin) 

	#patient list
			pt_list_erythromycin <- subset(extracta_lrti_erythromycin, select=c("patientid"))
				pt_list_erythromycin <- unique(pt_list_erythromycin)
					nrow(pt_list_erythromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_erythromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_erythromycin <- split(pt_list_erythromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_erythromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_erythromycin)) {
					assign(new_names[i], pt_list2_erythromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_erythromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_erythromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_erythromycin_exposure_summary))
					nrow(extracta_lrti_erythromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_erythromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_erythromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_erythromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_erythromycin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#flucloxacillin
		extracta_lrti_flucloxacillin <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_lrti_flucloxacillin) 

	#patient list
			pt_list_flucloxacillin <- subset(extracta_lrti_flucloxacillin, select=c("patientid"))
				pt_list_flucloxacillin <- unique(pt_list_flucloxacillin)
					nrow(pt_list_flucloxacillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_flucloxacillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_flucloxacillin <- split(pt_list_flucloxacillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_flucloxacillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_flucloxacillin)) {
					assign(new_names[i], pt_list2_flucloxacillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_flucloxacillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_flucloxacillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_flucloxacillin_exposure_summary))
					nrow(extracta_lrti_flucloxacillin_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_flucloxacillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_flucloxacillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_flucloxacillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_flucloxacillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#penicillin V
		extracta_lrti_penicillin_V <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_lrti_penicillin_V) 

	#patient list
			pt_list_penicillin_V <- subset(extracta_lrti_penicillin_V, select=c("patientid"))
				pt_list_penicillin_V <- unique(pt_list_penicillin_V)
					nrow(pt_list_penicillin_V) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_penicillin_V)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_penicillin_V <- split(pt_list_penicillin_V,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_penicillin_V, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_penicillin_V)) {
					assign(new_names[i], pt_list2_penicillin_V[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_penicillin_V_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_penicillin_V_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_penicillin_V_exposure_summary))
					nrow(extracta_lrti_penicillin_V_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_penicillin_V_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_penicillin_V_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_penicillin_V_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_penicillin_V_exposure_summary$flu_season), FUN=median)
				
				
#Trimethoprim
		extracta_lrti_trimethoprim <- subset(extracta_lrti_ab_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_lrti_trimethoprim) 

	#patient list
			pt_list_trimethoprim <- subset(extracta_lrti_trimethoprim, select=c("patientid"))
				pt_list_trimethoprim <- unique(pt_list_trimethoprim)
					nrow(pt_list_trimethoprim) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_trimethoprim)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_trimethoprim <- split(pt_list_trimethoprim,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_lrti_trimethoprim, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_trimethoprim)) {
					assign(new_names[i], pt_list2_trimethoprim[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_lrti_trimethoprim_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_lrti_trimethoprim_exposure_summary <- as.data.frame(do.call(rbind, extracta_lrti_trimethoprim_exposure_summary))
					nrow(extracta_lrti_trimethoprim_exposure_summary) 
											
		#Quick checks
			table(extracta_lrti_trimethoprim_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_lrti_trimethoprim_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_lrti_trimethoprim_exposure_summary$days_antibiotic_exposure, by=list(extracta_lrti_trimethoprim_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
	
	#then merge with the above, re-order and merge into main dataset
		#Merge all days of exposure together first
			#all and amoxicillin
			lrti_antibiotic_exposure_days_final <- extracta_lrti_ab_exposure_summary %>%
												left_join(extracta_lrti_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final)[4] <- "lrti_days_amoxicillin_exposure"
			#clavulanic_acid_potentiated_amoxicillin
			lrti_antibiotic_exposure_days_final2 <- lrti_antibiotic_exposure_days_final %>%
												left_join(extracta_lrti_clavulanic_acid_potentiated_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final2)[5] <- "lrti_days_clavulanic_acid_potentiated_amoxicillin_exposure"			
			#ciprofloxacin
			lrti_antibiotic_exposure_days_final3 <- lrti_antibiotic_exposure_days_final2 %>%
												left_join(extracta_lrti_ciprofloxacin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final3)[6] <- "lrti_days_ciprofloxacin_exposure"						
			#clarithromycin
			lrti_antibiotic_exposure_days_final4 <- lrti_antibiotic_exposure_days_final3 %>%
												left_join(extracta_lrti_clarithromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final4)[7] <- "lrti_days_clarithromycin_exposure"
			#doxycycline
			lrti_antibiotic_exposure_days_final5 <- lrti_antibiotic_exposure_days_final4 %>%
												left_join(extracta_lrti_doxycycline_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final5)[8] <- "lrti_days_doxycycline_exposure"
			#erythromycin
			lrti_antibiotic_exposure_days_final6 <- lrti_antibiotic_exposure_days_final5 %>%
												left_join(extracta_lrti_erythromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final6)[9] <- "lrti_days_erythromycin_exposure"
			#flucloxacillin
			lrti_antibiotic_exposure_days_final7 <- lrti_antibiotic_exposure_days_final6 %>%
												left_join(extracta_lrti_flucloxacillin_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final7)[10] <- "lrti_days_flucloxacillin_exposure"
			#penicillin_V
			lrti_antibiotic_exposure_days_final8 <- lrti_antibiotic_exposure_days_final7 %>%
												left_join(extracta_lrti_penicillin_V_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final8)[11] <- "lrti_days_penicillin_V_exposure"
			#trimethoprim
			lrti_antibiotic_exposure_days_final9 <- lrti_antibiotic_exposure_days_final8 %>%
												left_join(extracta_lrti_trimethoprim_exposure_summary, by=c("patientid", "flu_season"))
				names(lrti_antibiotic_exposure_days_final9)[12] <- "lrti_days_trimethoprim_exposure"												
				names(lrti_antibiotic_exposure_days_final9)[3] <- "lrti_days_antibiotic_exposure"												
			
			#don't forget NA -> 0
			lrti_antibiotic_exposure_days_final10 <- lrti_antibiotic_exposure_days_final9 %>%
								mutate_at(c(3:12), ~replace_na(.,0))
						
		#merge into main dataset now
		#merge presence
		names(extracta_lrti_antibiotic_season_count12)[3:22] <- paste("lrti", colnames(extracta_lrti_antibiotic_season_count12[3:22]), sep="_")
			tic()
			flu_vaccine_seasons35 <- flu_vaccine_seasons34 %>%
										left_join(extracta_lrti_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons35) 
			
		#merge days exposed
		lrti_antibiotic_exposure_days_final10$patientid <- as.factor(lrti_antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons36 <- flu_vaccine_seasons35 %>%
										left_join(lrti_antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons36) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons37 <- flu_vaccine_seasons36 %>%
								mutate_at(c(259:288), ~replace_na(.,0))
			nrow(flu_vaccine_seasons37) 
						
		#re-order
			flu_vaccine_seasons38 <- subset(flu_vaccine_seasons37, select=c(1:258,259,260,279,261,262,280,263,264,281,
																			265,266,282,267,268,283,269,270,284,271,272,
																			285,273,274,286,275,276,287,277,278,288))

	#clean up
			rm(flu_vaccine_seasons34)
			rm(flu_vaccine_seasons35)
			rm(flu_vaccine_seasons36)
			rm(flu_vaccine_seasons37)
			rm(lrti_antibiotic_exposure_days_final)
			rm(lrti_antibiotic_exposure_days_final2)
			rm(lrti_antibiotic_exposure_days_final3)
			rm(lrti_antibiotic_exposure_days_final4)
			rm(lrti_antibiotic_exposure_days_final5)
			rm(lrti_antibiotic_exposure_days_final6)
			rm(lrti_antibiotic_exposure_days_final7)
			rm(lrti_antibiotic_exposure_days_final8)
			rm(lrti_antibiotic_exposure_days_final9)
				gc()

########################################################################
#influenza
#let's do seasonal presence + count first	
extracta_influenza_antibiotic_merge_to_use <- extracta_influenza_antibiotic_merge3
	
	#Flu season
	extracta_influenza_antibiotic_merge_to_use$issuedate <- as.Date(extracta_influenza_antibiotic_merge_to_use$issuedate)
	extracta_influenza_antibiotic_merge_to_use$issuedate_year <- format(extracta_influenza_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_influenza_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_influenza_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_influenza_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_influenza_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_influenza_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_influenza_antibiotic_merge_to_use$issuedate_year))
				extracta_influenza_antibiotic_merge_to_use$flu_season <- paste(extracta_influenza_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_influenza_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_influenza_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_influenza_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_influenza_antibiotic_season_count <- data.frame(table(extracta_influenza_antibiotic_merge_to_use$patientid, extracta_influenza_antibiotic_merge_to_use$flu_season))
			nrow(extracta_influenza_antibiotic_season_count) 
				extracta_influenza_antibiotic_season_count <- extracta_influenza_antibiotic_season_count[order(extracta_influenza_antibiotic_season_count$Var1, extracta_influenza_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_influenza_antibiotic_season_count2 <- extracta_influenza_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_antibiotic_season_count2) 
				summ_se_tab_full(extracta_influenza_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_influenza_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_influenza_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_influenza_ab_merge_complete_amoxicillin <- subset(extracta_influenza_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_influenza_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_influenza_amoxicillin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_amoxicillin$patientid, extracta_influenza_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_influenza_amoxicillin_season_count) 
				extracta_influenza_amoxicillin_season_count <- extracta_influenza_amoxicillin_season_count[order(extracta_influenza_amoxicillin_season_count$Var1, extracta_influenza_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_influenza_amoxicillin_season_count2 <- extracta_influenza_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_influenza_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_influenza_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_influenza_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_influenza_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_influenza_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_influenza_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_influenza_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_influenza_ab_merge_complete_ciprofloxacin <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_influenza_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_influenza_ciprofloxacin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_ciprofloxacin$patientid, extracta_influenza_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_influenza_ciprofloxacin_season_count) 
				extracta_influenza_ciprofloxacin_season_count <- extracta_influenza_ciprofloxacin_season_count[order(extracta_influenza_ciprofloxacin_season_count$Var1, extracta_influenza_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_influenza_ciprofloxacin_season_count2 <- extracta_influenza_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_influenza_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_influenza_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_influenza_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_influenza_ab_merge_complete_clarithromycin <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_influenza_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_influenza_clarithromycin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_clarithromycin$patientid, extracta_influenza_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_influenza_clarithromycin_season_count) 
				extracta_influenza_clarithromycin_season_count <- extracta_influenza_clarithromycin_season_count[order(extracta_influenza_clarithromycin_season_count$Var1, extracta_influenza_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_influenza_clarithromycin_season_count2 <- extracta_influenza_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_influenza_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_influenza_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_influenza_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_influenza_ab_merge_complete_doxycycline <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_influenza_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_influenza_doxycycline_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_doxycycline$patientid, extracta_influenza_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_influenza_doxycycline_season_count) 
				extracta_influenza_doxycycline_season_count <- extracta_influenza_doxycycline_season_count[order(extracta_influenza_doxycycline_season_count$Var1, extracta_influenza_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_influenza_doxycycline_season_count2 <- extracta_influenza_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_doxycycline_season_count2) 
				summ_se_tab_full(extracta_influenza_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_influenza_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_influenza_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_influenza_ab_merge_complete_erythromycin <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_influenza_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_influenza_erythromycin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_erythromycin$patientid, extracta_influenza_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_influenza_erythromycin_season_count) 
				extracta_influenza_erythromycin_season_count <- extracta_influenza_erythromycin_season_count[order(extracta_influenza_erythromycin_season_count$Var1, extracta_influenza_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_influenza_erythromycin_season_count2 <- extracta_influenza_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_erythromycin_season_count2) 
				summ_se_tab_full(extracta_influenza_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_influenza_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_influenza_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_influenza_ab_merge_complete_flucloxacillin <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_influenza_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_influenza_flucloxacillin_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_flucloxacillin$patientid, extracta_influenza_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_influenza_flucloxacillin_season_count) 
				extracta_influenza_flucloxacillin_season_count <- extracta_influenza_flucloxacillin_season_count[order(extracta_influenza_flucloxacillin_season_count$Var1, extracta_influenza_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_influenza_flucloxacillin_season_count2 <- extracta_influenza_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_influenza_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_influenza_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_influenza_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_influenza_ab_merge_complete_penicillin_V <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_influenza_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_influenza_penicillin_V_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_penicillin_V$patientid, extracta_influenza_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_influenza_penicillin_V_season_count) 
				extracta_influenza_penicillin_V_season_count <- extracta_influenza_penicillin_V_season_count[order(extracta_influenza_penicillin_V_season_count$Var1, extracta_influenza_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_influenza_penicillin_V_season_count2 <- extracta_influenza_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_influenza_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_influenza_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_influenza_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_influenza_ab_merge_complete_trimethoprim <- subset(extracta_influenza_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_influenza_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_influenza_trimethoprim_season_count <- data.frame(table(extracta_influenza_ab_merge_complete_trimethoprim$patientid, extracta_influenza_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_influenza_trimethoprim_season_count) 
				extracta_influenza_trimethoprim_season_count <- extracta_influenza_trimethoprim_season_count[order(extracta_influenza_trimethoprim_season_count$Var1, extracta_influenza_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_influenza_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_influenza_trimethoprim_season_count2 <- extracta_influenza_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_influenza_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_influenza_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_influenza_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_influenza_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_influenza_antibiotic_season_count3 <- extracta_influenza_antibiotic_season_count2 %>%
													left_join(extracta_influenza_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_influenza_antibiotic_season_count4 <- extracta_influenza_antibiotic_season_count3 %>%
													left_join(extracta_influenza_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_influenza_antibiotic_season_count5 <- extracta_influenza_antibiotic_season_count4 %>%
													left_join(extracta_influenza_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_influenza_antibiotic_season_count6 <- extracta_influenza_antibiotic_season_count5 %>%
													left_join(extracta_influenza_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_influenza_antibiotic_season_count7 <- extracta_influenza_antibiotic_season_count6 %>%
													left_join(extracta_influenza_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_influenza_antibiotic_season_count8 <- extracta_influenza_antibiotic_season_count7 %>%
													left_join(extracta_influenza_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_influenza_antibiotic_season_count9 <- extracta_influenza_antibiotic_season_count8 %>%
													left_join(extracta_influenza_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_influenza_antibiotic_season_count10 <- extracta_influenza_antibiotic_season_count9 %>%
													left_join(extracta_influenza_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_influenza_antibiotic_season_count11 <- extracta_influenza_antibiotic_season_count10 %>%
													left_join(extracta_influenza_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_influenza_antibiotic_season_count12 <- extracta_influenza_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_influenza_antibiotic_season_count)
		rm(extracta_influenza_antibiotic_season_count2)
		rm(extracta_influenza_antibiotic_season_count3)
		rm(extracta_influenza_antibiotic_season_count4)
		rm(extracta_influenza_antibiotic_season_count5)
		rm(extracta_influenza_antibiotic_season_count6)
		rm(extracta_influenza_antibiotic_season_count7)
		rm(extracta_influenza_antibiotic_season_count8)
		rm(extracta_influenza_antibiotic_season_count9)
		rm(extracta_influenza_antibiotic_season_count10)
		rm(extracta_influenza_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_influenza_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_influenza_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration)
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_influenza_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_influenza_antibiotic_merge_to_use$duration2 <- ifelse(extracta_influenza_antibiotic_merge_to_use$duration<0, 0, extracta_influenza_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_influenza_ab_merge_complete2 <- extracta_influenza_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_influenza_ab_merge_complete2) 
			length(unique(extracta_influenza_ab_merge_complete2$patientid)) 
				table(extracta_influenza_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_influenza_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_influenza_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_influenza_ab_merge_complete2$duration3 <- round(extracta_influenza_ab_merge_complete2$quantity / extracta_influenza_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_influenza_ab_merge_complete2$duration3 <- ifelse(extracta_influenza_ab_merge_complete2$duration3=="Inf", 0, extracta_influenza_ab_merge_complete2$duration3)
					extracta_influenza_ab_merge_complete2$duration3 <- ifelse(extracta_influenza_ab_merge_complete2$duration3=="-Inf", 0, extracta_influenza_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_influenza_ab_merge_complete2$duration3 <- ifelse(extracta_influenza_ab_merge_complete2$duration3<0, 0, extracta_influenza_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_influenza_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_influenza_ab_merge_complete2$duration3), extracta_influenza_ab_merge_complete2$duration2, extracta_influenza_ab_merge_complete2$duration3)
					
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_influenza_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_influenza_ab_merge_complete2$duration4 <- ifelse(((extracta_influenza_ab_merge_complete2$duration3==0 | is.na(extracta_influenza_ab_merge_complete2$duration3)) 
																			& extracta_influenza_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_influenza_ab_merge_complete2$duration2)), 
																			extracta_influenza_ab_merge_complete2$duration2, extracta_influenza_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_influenza_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_influenza_ab_merge_complete3 <- extracta_influenza_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_influenza_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_influenza_ab_merge_complete3$duration5), extracta_influenza_ab_merge_complete3$duration4, extracta_influenza_ab_merge_complete3$duration5)
					extracta_influenza_ab_merge_complete3$duration5 <- ifelse(extracta_influenza_ab_merge_complete3$duration5==0, extracta_influenza_ab_merge_complete3$duration4, extracta_influenza_ab_merge_complete3$duration5)
						table(extracta_influenza_ab_merge_complete3$duration5)
							#so 791 zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_influenza_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_influenza_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_influenza_ab_merge_complete3$paste_productname_quantity <- paste(extracta_influenza_ab_merge_complete3$productname, extracta_influenza_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_influenza_duration_for_quantity_duration3 <- aggregate(extracta_influenza_ab_merge_complete3$duration5, by=list(extracta_influenza_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_influenza_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_influenza_duration_quantity")
							median_influenza_duration_for_quantity_duration3$median_influenza_duration_quantity <- round(median_influenza_duration_for_quantity_duration3$median_influenza_duration_quantity, digits=0)
								median_influenza_duration_for_quantity_duration3 <- median_influenza_duration_for_quantity_duration3[order(median_influenza_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_influenza_duration_for_quantity_duration3) 

				#median prescriptions too
					median_influenza_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_influenza_prescription_values <- merge(median_influenza_duration_for_quantity_duration3, median_influenza_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_influenza_prescription_values) <- c("paste_productname_quantity", "median_influenza_duration_quantity", "n_prescription")
					#Round median to whole value
						median_influenza_prescription_values$median_influenza_duration_quantity <- round(median_influenza_prescription_values$median_influenza_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_influenza_prescription_values_84_over <- subset(median_influenza_prescription_values, median_influenza_duration_quantity>=84)
							nrow(median_influenza_prescription_values_84_over) 
						
						#112< section
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)

						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 7, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_influenza_prescription_values$median_influenza_duration_quantity)
											
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Erymax 250mg gastro-resistant capsules_112", 28, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_influenza_prescription_values$median_influenza_duration_quantity)
															
						#<84 section	
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_influenza_prescription_values$median_influenza_duration_quantity)
						median_influenza_prescription_values$median_influenza_duration_quantity <- ifelse(median_influenza_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_influenza_prescription_values$median_influenza_duration_quantity)				
							table(median_influenza_prescription_values$median_influenza_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_influenza_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_influenza_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_influenza_duration_for_quantity_duration3, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_influenza_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_influenza_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#correct
				
				#Merge into main dataset
					extracta_influenza_ab_merge_complete4 <- merge(extracta_influenza_ab_merge_complete3, median_influenza_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_influenza_ab_merge_complete4) 
						
				#Combine columns
						extracta_influenza_ab_merge_complete4$duration6 <- ifelse(extracta_influenza_ab_merge_complete4$duration5==0, extracta_influenza_ab_merge_complete4$median_influenza_duration_quantity, extracta_influenza_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_influenza_ab_merge_complete4$duration6[is.na(extracta_influenza_ab_merge_complete4$duration6)] <- 0
									table(extracta_influenza_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_influenza_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2)
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) #
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_influenza_ab_merge_complete4 <- subset(extracta_influenza_ab_merge_complete4, duration6!=0)
					extracta_influenza_ab_merge_complete4 <- rbind(extracta_influenza_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_influenza_ab_merge_complete4) 

				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_influenza_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2) 
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_influenza_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_influenza_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_influenza_prescription_values2 <- merge(median_influenza_duration, median_influenza_prescriptions, by="Group.1") 
							names(median_influenza_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_influenza_prescription_values2$median_course_duration <- round(median_influenza_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_influenza_prescription_values2$median_course_duration <- ifelse(median_influenza_prescription_values2$productname=="Amoram 250mg capsules", 7, median_influenza_prescription_values2$median_course_duration)
						median_influenza_prescription_values2$median_course_duration <- ifelse(median_influenza_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_influenza_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_influenza_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_influenza_ab_merge_complete4 <- merge(extracta_influenza_ab_merge_complete4, median_influenza_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_influenza_ab_merge_complete4) 
								
						#Combine columns
						extracta_influenza_ab_merge_complete4$duration7 <- ifelse(extracta_influenza_ab_merge_complete4$duration6==0, extracta_influenza_ab_merge_complete4$median_course_duration, extracta_influenza_ab_merge_complete4$duration6)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
									table(extracta_influenza_ab_merge_complete4$duration7)
										
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_influenza_ab_merge_complete4$duration7 <- ifelse(extracta_influenza_ab_merge_complete4$duration7>84, extracta_influenza_ab_merge_complete4$median_influenza_duration_quantity, extracta_influenza_ab_merge_complete4$duration7)
				extracta_influenza_ab_merge_complete4$duration7[is.na(extracta_influenza_ab_merge_complete4$duration7)] <- 0	
				
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_influenza_ab_merge_complete4$duration7 <- ifelse(extracta_influenza_ab_merge_complete4$duration7==0, extracta_influenza_ab_merge_complete4$median_course_duration, extracta_influenza_ab_merge_complete4$duration7)
		#	extracta_influenza_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_influenza_ab_merge_complete4$duration7), extracta_influenza_ab_merge_complete4$median_course_duration, extracta_influenza_ab_merge_complete4$duration7)
				names(extracta_influenza_ab_merge_complete4)[47] <- "duration_final"
					extracta_influenza_ab_merge_complete_final <- subset(extracta_influenza_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_influenza_ab_merge_complete_final) 
							extracta_influenza_ab_merge_complete_final <- unique(extracta_influenza_ab_merge_complete_final)
								nrow(extracta_influenza_ab_merge_complete_final) 
						
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_influenza_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_influenza.csv")
		#fwrite(median_influenza_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_influenza.csv")
	
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_influenza_ab_merge_complete_final$script_enddate <- extracta_influenza_ab_merge_complete_final$issuedate + extracta_influenza_ab_merge_complete_final$duration_final
				#script end season				
				extracta_influenza_ab_merge_complete_final$script_enddate <- as.Date(extracta_influenza_ab_merge_complete_final$script_enddate)
				extracta_influenza_ab_merge_complete_final$script_enddate_year <- format(extracta_influenza_ab_merge_complete_final$script_enddate, "%Y")
					extracta_influenza_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_influenza_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_influenza_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_influenza_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_influenza_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_influenza_ab_merge_complete_final$script_enddate_year))
							extracta_influenza_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_influenza_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_influenza_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_influenza_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_influenza_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_influenza_ab_merge_complete_final$not_match_season <- ifelse(extracta_influenza_ab_merge_complete_final$flu_season == extracta_influenza_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_influenza_ab_merge_complete_final$not_match_season)

						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_influenza_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_influenza_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_influenza_ab_merge_complete_final_minus_not_match <- subset(extracta_influenza_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_influenza_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_influenza_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_influenza_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_influenza_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_influenza_ab_merge_to_use <- rbind(extracta_influenza_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_influenza_ab_merge_to_use) 	
				extracta_influenza_ab_merge_to_use <- unique(extracta_influenza_ab_merge_to_use)
					nrow(extracta_influenza_ab_merge_to_use) 
							
		#order
			extracta_influenza_ab_merge_to_use <- extracta_influenza_ab_merge_to_use[order(extracta_influenza_ab_merge_to_use$patientid, extracta_influenza_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_influenza_ab_merge_to_use$duration_final <- as.numeric(extracta_influenza_ab_merge_to_use$duration_final)

				gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_influenza_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_influenza_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) 
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_influenza_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc()
			extracta_influenza_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_influenza_ab_exposure_summary))
				nrow(extracta_influenza_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_influenza_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_influenza_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_influenza_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_influenza_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)
		
	#individual antibiotics not really enough, so drop

		#merge into main dataset now
		#merge presence
		names(extracta_influenza_antibiotic_season_count12)[3:22] <- paste("influenza", colnames(extracta_influenza_antibiotic_season_count12[3:22]), sep="_")
			tic()
			flu_vaccine_seasons39 <- flu_vaccine_seasons38 %>%
										left_join(extracta_influenza_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons39) 
			
		#merge days exposed
		extracta_influenza_ab_exposure_summary$patientid <- as.factor(extracta_influenza_ab_exposure_summary$patientid)
		names(extracta_influenza_ab_exposure_summary)[3] <- "influenza_days_antibiotic_exposure"
		tic()
			flu_vaccine_seasons40 <- flu_vaccine_seasons39 %>%
										left_join(extracta_influenza_ab_exposure_summary, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons40) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons41 <- flu_vaccine_seasons40 %>%
								mutate_at(c(289:309), ~replace_na(.,0))
			nrow(flu_vaccine_seasons41) 
						
		#re-order
			flu_vaccine_seasons42 <- subset(flu_vaccine_seasons41, select=c(1:288,289,290,309,291:308))
			
	#clean up
			rm(flu_vaccine_seasons38)
			rm(flu_vaccine_seasons39)
			rm(flu_vaccine_seasons40)
			rm(flu_vaccine_seasons41)
				gc()

##############################################################################
#UTIs
#let's do seasonal presence + count first	
extracta_uti_antibiotic_merge_to_use <- extracta_uti_antibiotic_merge3
	
	#Flu season
	extracta_uti_antibiotic_merge_to_use$issuedate <- as.Date(extracta_uti_antibiotic_merge_to_use$issuedate)
	extracta_uti_antibiotic_merge_to_use$issuedate_year <- format(extracta_uti_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_uti_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_uti_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_uti_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_uti_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_uti_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_uti_antibiotic_merge_to_use$issuedate_year))
				extracta_uti_antibiotic_merge_to_use$flu_season <- paste(extracta_uti_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_uti_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_uti_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_uti_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_uti_antibiotic_season_count <- data.frame(table(extracta_uti_antibiotic_merge_to_use$patientid, extracta_uti_antibiotic_merge_to_use$flu_season))
			nrow(extracta_uti_antibiotic_season_count) 
				extracta_uti_antibiotic_season_count <- extracta_uti_antibiotic_season_count[order(extracta_uti_antibiotic_season_count$Var1, extracta_uti_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_uti_antibiotic_season_count2 <- extracta_uti_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_antibiotic_season_count2) 
				summ_se_tab_full(extracta_uti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_uti_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_uti_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_uti_ab_merge_complete_amoxicillin <- subset(extracta_uti_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_uti_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_uti_amoxicillin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_amoxicillin$patientid, extracta_uti_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_uti_amoxicillin_season_count) 
				extracta_uti_amoxicillin_season_count <- extracta_uti_amoxicillin_season_count[order(extracta_uti_amoxicillin_season_count$Var1, extracta_uti_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_uti_amoxicillin_season_count2 <- extracta_uti_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_uti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_uti_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_uti_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_uti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_uti_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_uti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_uti_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count)
				extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)


		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_uti_ab_merge_complete_ciprofloxacin <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_uti_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_uti_ciprofloxacin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_ciprofloxacin$patientid, extracta_uti_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_uti_ciprofloxacin_season_count) 
				extracta_uti_ciprofloxacin_season_count <- extracta_uti_ciprofloxacin_season_count[order(extracta_uti_ciprofloxacin_season_count$Var1, extracta_uti_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_uti_ciprofloxacin_season_count2 <- extracta_uti_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_uti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_uti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_uti_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_uti_ab_merge_complete_clarithromycin <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_uti_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_uti_clarithromycin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_clarithromycin$patientid, extracta_uti_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_uti_clarithromycin_season_count) 
				extracta_uti_clarithromycin_season_count <- extracta_uti_clarithromycin_season_count[order(extracta_uti_clarithromycin_season_count$Var1, extracta_uti_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_uti_clarithromycin_season_count2 <- extracta_uti_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_uti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_uti_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_uti_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_uti_ab_merge_complete_doxycycline <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_uti_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_uti_doxycycline_season_count <- data.frame(table(extracta_uti_ab_merge_complete_doxycycline$patientid, extracta_uti_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_uti_doxycycline_season_count) 
				extracta_uti_doxycycline_season_count <- extracta_uti_doxycycline_season_count[order(extracta_uti_doxycycline_season_count$Var1, extracta_uti_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_uti_doxycycline_season_count2 <- extracta_uti_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_doxycycline_season_count2) 
				summ_se_tab_full(extracta_uti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_uti_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_uti_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_uti_ab_merge_complete_erythromycin <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_uti_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_uti_erythromycin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_erythromycin$patientid, extracta_uti_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_uti_erythromycin_season_count) 
				extracta_uti_erythromycin_season_count <- extracta_uti_erythromycin_season_count[order(extracta_uti_erythromycin_season_count$Var1, extracta_uti_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_uti_erythromycin_season_count2 <- extracta_uti_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_erythromycin_season_count2) 
				summ_se_tab_full(extracta_uti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_uti_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_uti_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_uti_ab_merge_complete_flucloxacillin <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_uti_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_uti_flucloxacillin_season_count <- data.frame(table(extracta_uti_ab_merge_complete_flucloxacillin$patientid, extracta_uti_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_uti_flucloxacillin_season_count) 
				extracta_uti_flucloxacillin_season_count <- extracta_uti_flucloxacillin_season_count[order(extracta_uti_flucloxacillin_season_count$Var1, extracta_uti_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_uti_flucloxacillin_season_count2 <- extracta_uti_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_uti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_uti_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_uti_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_uti_ab_merge_complete_penicillin_V <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_uti_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_uti_penicillin_V_season_count <- data.frame(table(extracta_uti_ab_merge_complete_penicillin_V$patientid, extracta_uti_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_uti_penicillin_V_season_count) 
				extracta_uti_penicillin_V_season_count <- extracta_uti_penicillin_V_season_count[order(extracta_uti_penicillin_V_season_count$Var1, extracta_uti_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_uti_penicillin_V_season_count2 <- extracta_uti_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_uti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_uti_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_uti_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_uti_ab_merge_complete_trimethoprim <- subset(extracta_uti_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_uti_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_uti_trimethoprim_season_count <- data.frame(table(extracta_uti_ab_merge_complete_trimethoprim$patientid, extracta_uti_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_uti_trimethoprim_season_count) 
				extracta_uti_trimethoprim_season_count <- extracta_uti_trimethoprim_season_count[order(extracta_uti_trimethoprim_season_count$Var1, extracta_uti_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_uti_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_uti_trimethoprim_season_count2 <- extracta_uti_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_uti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_uti_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_uti_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_uti_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_uti_antibiotic_season_count3 <- extracta_uti_antibiotic_season_count2 %>%
													left_join(extracta_uti_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_uti_antibiotic_season_count4 <- extracta_uti_antibiotic_season_count3 %>%
													left_join(extracta_uti_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_uti_antibiotic_season_count5 <- extracta_uti_antibiotic_season_count4 %>%
													left_join(extracta_uti_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_uti_antibiotic_season_count6 <- extracta_uti_antibiotic_season_count5 %>%
													left_join(extracta_uti_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_uti_antibiotic_season_count7 <- extracta_uti_antibiotic_season_count6 %>%
													left_join(extracta_uti_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_uti_antibiotic_season_count8 <- extracta_uti_antibiotic_season_count7 %>%
													left_join(extracta_uti_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_uti_antibiotic_season_count9 <- extracta_uti_antibiotic_season_count8 %>%
													left_join(extracta_uti_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_uti_antibiotic_season_count10 <- extracta_uti_antibiotic_season_count9 %>%
													left_join(extracta_uti_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_uti_antibiotic_season_count11 <- extracta_uti_antibiotic_season_count10 %>%
													left_join(extracta_uti_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_uti_antibiotic_season_count12 <- extracta_uti_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_uti_antibiotic_season_count)
		rm(extracta_uti_antibiotic_season_count2)
		rm(extracta_uti_antibiotic_season_count3)
		rm(extracta_uti_antibiotic_season_count4)
		rm(extracta_uti_antibiotic_season_count5)
		rm(extracta_uti_antibiotic_season_count6)
		rm(extracta_uti_antibiotic_season_count7)
		rm(extracta_uti_antibiotic_season_count8)
		rm(extracta_uti_antibiotic_season_count9)
		rm(extracta_uti_antibiotic_season_count10)
		rm(extracta_uti_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_uti_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_uti_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_uti_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_uti_antibiotic_merge_to_use$duration2 <- ifelse(extracta_uti_antibiotic_merge_to_use$duration<0, 0, extracta_uti_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_uti_ab_merge_complete2 <- extracta_uti_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_uti_ab_merge_complete2) 
			length(unique(extracta_uti_ab_merge_complete2$patientid)) 
				table(extracta_uti_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_uti_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_uti_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_uti_ab_merge_complete2$duration3 <- round(extracta_uti_ab_merge_complete2$quantity / extracta_uti_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_uti_ab_merge_complete2$duration3 <- ifelse(extracta_uti_ab_merge_complete2$duration3=="Inf", 0, extracta_uti_ab_merge_complete2$duration3)
					extracta_uti_ab_merge_complete2$duration3 <- ifelse(extracta_uti_ab_merge_complete2$duration3=="-Inf", 0, extracta_uti_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_uti_ab_merge_complete2$duration3 <- ifelse(extracta_uti_ab_merge_complete2$duration3<0, 0, extracta_uti_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_uti_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_uti_ab_merge_complete2$duration3), extracta_uti_ab_merge_complete2$duration2, extracta_uti_ab_merge_complete2$duration3)
					
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_uti_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_uti_ab_merge_complete2$duration4 <- ifelse(((extracta_uti_ab_merge_complete2$duration3==0 | is.na(extracta_uti_ab_merge_complete2$duration3)) 
																			& extracta_uti_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_uti_ab_merge_complete2$duration2)), 
																			extracta_uti_ab_merge_complete2$duration2, extracta_uti_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_uti_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_uti_ab_merge_complete3 <- extracta_uti_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_uti_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_uti_ab_merge_complete3$duration5), extracta_uti_ab_merge_complete3$duration4, extracta_uti_ab_merge_complete3$duration5)
					extracta_uti_ab_merge_complete3$duration5 <- ifelse(extracta_uti_ab_merge_complete3$duration5==0, extracta_uti_ab_merge_complete3$duration4, extracta_uti_ab_merge_complete3$duration5)
						table(extracta_uti_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_uti_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_uti_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_uti_ab_merge_complete3$paste_productname_quantity <- paste(extracta_uti_ab_merge_complete3$productname, extracta_uti_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_uti_duration_for_quantity_duration3 <- aggregate(extracta_uti_ab_merge_complete3$duration5, by=list(extracta_uti_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_uti_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_uti_duration_quantity")
							median_uti_duration_for_quantity_duration3$median_uti_duration_quantity <- round(median_uti_duration_for_quantity_duration3$median_uti_duration_quantity, digits=0)
								median_uti_duration_for_quantity_duration3 <- median_uti_duration_for_quantity_duration3[order(median_uti_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_uti_duration_for_quantity_duration3) 

				#median prescriptions too
					median_uti_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_uti_prescription_values <- merge(median_uti_duration_for_quantity_duration3, median_uti_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_uti_prescription_values) <- c("paste_productname_quantity", "median_uti_duration_quantity", "n_prescription")
					#Round median to whole value
						median_uti_prescription_values$median_uti_duration_quantity <- round(median_uti_prescription_values$median_uti_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_uti_prescription_values_84_over <- subset(median_uti_prescription_values, median_uti_duration_quantity>=84)
							nrow(median_uti_prescription_values_84_over) 
						
						#112< section
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)

						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 7, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
				
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_45", 15, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Erymax 250mg gastro-resistant capsules_112", 56, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Levofloxacin 500mg tablets_30", 30, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg modified-release capsules_36", 18, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg tablets_-1", 0, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_66", 33, median_uti_prescription_values$median_uti_duration_quantity)
				
						#<84 section	
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_uti_prescription_values$median_uti_duration_quantity)
						median_uti_prescription_values$median_uti_duration_quantity <- ifelse(median_uti_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_uti_prescription_values$median_uti_duration_quantity)				
							table(median_uti_prescription_values$median_uti_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_uti_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_uti_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_uti_duration_for_quantity_duration3, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_uti_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_uti_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#correct
				
				#Merge into main dataset
					extracta_uti_ab_merge_complete4 <- merge(extracta_uti_ab_merge_complete3, median_uti_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_uti_ab_merge_complete4) 
						
				#Combine columns
						extracta_uti_ab_merge_complete4$duration6 <- ifelse(extracta_uti_ab_merge_complete4$duration5==0, extracta_uti_ab_merge_complete4$median_uti_duration_quantity, extracta_uti_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_uti_ab_merge_complete4$duration6[is.na(extracta_uti_ab_merge_complete4$duration6)] <- 0
									table(extracta_uti_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_uti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2) 
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) 
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_uti_ab_merge_complete4 <- subset(extracta_uti_ab_merge_complete4, duration6!=0)
					extracta_uti_ab_merge_complete4 <- rbind(extracta_uti_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_uti_ab_merge_complete4) 
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_uti_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2) 
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_uti_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_uti_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_uti_prescription_values2 <- merge(median_uti_duration, median_uti_prescriptions, by="Group.1") 
							names(median_uti_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_uti_prescription_values2$median_course_duration <- round(median_uti_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_uti_prescription_values2$median_course_duration <- ifelse(median_uti_prescription_values2$productname=="Amoram 250mg capsules", 7, median_uti_prescription_values2$median_course_duration)
						median_uti_prescription_values2$median_course_duration <- ifelse(median_uti_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_uti_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_uti_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_uti_ab_merge_complete4 <- merge(extracta_uti_ab_merge_complete4, median_uti_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_uti_ab_merge_complete4) 
								
						#Combine columns
							extracta_uti_ab_merge_complete4$duration7 <- ifelse(extracta_uti_ab_merge_complete4$duration6==0, extracta_uti_ab_merge_complete4$median_course_duration, extracta_uti_ab_merge_complete4$duration6)
								#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
										table(extracta_uti_ab_merge_complete4$duration7)
											
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_uti_ab_merge_complete4$duration7 <- ifelse(extracta_uti_ab_merge_complete4$duration7>84, extracta_uti_ab_merge_complete4$median_uti_duration_quantity, extracta_uti_ab_merge_complete4$duration7)
				extracta_uti_ab_merge_complete4$duration7[is.na(extracta_uti_ab_merge_complete4$duration7)] <- 0	
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_uti_ab_merge_complete4$duration7 <- ifelse(extracta_uti_ab_merge_complete4$duration7==0, extracta_uti_ab_merge_complete4$median_course_duration, extracta_uti_ab_merge_complete4$duration7)
		#	extracta_uti_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_uti_ab_merge_complete4$duration7), extracta_uti_ab_merge_complete4$median_course_duration, extracta_uti_ab_merge_complete4$duration7)
				names(extracta_uti_ab_merge_complete4)[47] <- "duration_final"
					extracta_uti_ab_merge_complete_final <- subset(extracta_uti_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_uti_ab_merge_complete_final) 
							extracta_uti_ab_merge_complete_final <- unique(extracta_uti_ab_merge_complete_final)
								nrow(extracta_uti_ab_merge_complete_final) 
		
		#one missed		
		extracta_uti_ab_merge_complete_final$duration_final <- ifelse(extracta_uti_ab_merge_complete_final$duration_final==654, 9, extracta_uti_ab_merge_complete_final$duration_final)
					
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_uti_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_uti.csv")
		#fwrite(median_uti_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_uti.csv")
	gc()
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_uti_ab_merge_complete_final$script_enddate <- extracta_uti_ab_merge_complete_final$issuedate + extracta_uti_ab_merge_complete_final$duration_final
				#script end season				
				extracta_uti_ab_merge_complete_final$script_enddate <- as.Date(extracta_uti_ab_merge_complete_final$script_enddate)
				extracta_uti_ab_merge_complete_final$script_enddate_year <- format(extracta_uti_ab_merge_complete_final$script_enddate, "%Y")
					extracta_uti_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_uti_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_uti_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_uti_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_uti_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_uti_ab_merge_complete_final$script_enddate_year))
							extracta_uti_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_uti_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_uti_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_uti_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_uti_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_uti_ab_merge_complete_final$not_match_season <- ifelse(extracta_uti_ab_merge_complete_final$flu_season == extracta_uti_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_uti_ab_merge_complete_final$not_match_season)
						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_uti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_uti_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_uti_ab_merge_complete_final_minus_not_match <- subset(extracta_uti_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_uti_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_uti_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_uti_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_uti_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_uti_ab_merge_to_use <- rbind(extracta_uti_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_uti_ab_merge_to_use) 	
				extracta_uti_ab_merge_to_use <- unique(extracta_uti_ab_merge_to_use)
					nrow(extracta_uti_ab_merge_to_use) 	
							
		#order
			extracta_uti_ab_merge_to_use <- extracta_uti_ab_merge_to_use[order(extracta_uti_ab_merge_to_use$patientid, extracta_uti_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_uti_ab_merge_to_use$duration_final <- as.numeric(extracta_uti_ab_merge_to_use$duration_final)

				gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_uti_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_uti_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) 
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_uti_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc() 
			extracta_uti_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_ab_exposure_summary))
				nrow(extracta_uti_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_uti_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_uti_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_uti_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)
											
#####################################################		
	#by key antibiotics
		#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_uti_amoxicillin <- subset(extracta_uti_ab_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_uti_amoxicillin) 

		#patient list
			pt_list_amoxicillin <- subset(extracta_uti_amoxicillin, select=c("patientid"))
				pt_list_amoxicillin <- unique(pt_list_amoxicillin)
					nrow(pt_list_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_amoxicillin <- split(pt_list_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_amoxicillin)) {
					assign(new_names[i], pt_list2_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_amoxicillin_exposure_summary))
					nrow(extracta_uti_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_amoxicillin_exposure_summary$flu_season), FUN=median)
								
	#clavulanic_acid_potentiated_amoxicillin
		extracta_uti_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_uti_ab_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_uti_clavulanic_acid_potentiated_amoxicillin) 

		#patient list
			pt_list_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_uti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid"))
				pt_list_clavulanic_acid_potentiated_amoxicillin <- unique(pt_list_clavulanic_acid_potentiated_amoxicillin)
					nrow(pt_list_clavulanic_acid_potentiated_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clavulanic_acid_potentiated_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clavulanic_acid_potentiated_amoxicillin <- split(pt_list_clavulanic_acid_potentiated_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_clavulanic_acid_potentiated_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clavulanic_acid_potentiated_amoxicillin)) {
					assign(new_names[i], pt_list2_clavulanic_acid_potentiated_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary))
					nrow(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
					
	#ciprofloxacin
	extracta_uti_ciprofloxacin <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_uti_ciprofloxacin) 

	#patient list
			pt_list_ciprofloxacin <- subset(extracta_uti_ciprofloxacin, select=c("patientid"))
				pt_list_ciprofloxacin <- unique(pt_list_ciprofloxacin)
					nrow(pt_list_ciprofloxacin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_ciprofloxacin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_ciprofloxacin <- split(pt_list_ciprofloxacin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_ciprofloxacin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_ciprofloxacin)) {
					assign(new_names[i], pt_list2_ciprofloxacin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_ciprofloxacin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_ciprofloxacin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_ciprofloxacin_exposure_summary))
					nrow(extracta_uti_ciprofloxacin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_ciprofloxacin_exposure_summary$days_antibiotic_exposure)


			#by season
			aggregate(extracta_uti_ciprofloxacin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_ciprofloxacin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
				
#clarithromycin
		extracta_uti_clarithromycin <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_uti_clarithromycin) 

	#patient list
			pt_list_clarithromycin <- subset(extracta_uti_clarithromycin, select=c("patientid"))
				pt_list_clarithromycin <- unique(pt_list_clarithromycin)
					nrow(pt_list_clarithromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clarithromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clarithromycin <- split(pt_list_clarithromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_clarithromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clarithromycin)) {
					assign(new_names[i], pt_list2_clarithromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_clarithromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_clarithromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_clarithromycin_exposure_summary))
					nrow(extracta_uti_clarithromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_clarithromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_clarithromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_clarithromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_clarithromycin_exposure_summary$flu_season), FUN=median)
				#very consistent(7 days)
				
#doxycycline
		extracta_uti_doxycycline <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_uti_doxycycline) 

	#patient list
			pt_list_doxycycline <- subset(extracta_uti_doxycycline, select=c("patientid"))
				pt_list_doxycycline <- unique(pt_list_doxycycline)
					nrow(pt_list_doxycycline) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_doxycycline)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_doxycycline <- split(pt_list_doxycycline,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_doxycycline, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_doxycycline)) {
					assign(new_names[i], pt_list2_doxycycline[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_doxycycline_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_doxycycline_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_doxycycline_exposure_summary))
					nrow(extracta_uti_doxycycline_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_doxycycline_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_doxycycline_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_doxycycline_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_doxycycline_exposure_summary$flu_season), FUN=median)
				#very consistent (28 days)

#erythromycin
		extracta_uti_erythromycin <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_uti_erythromycin) 

	#patient list
			pt_list_erythromycin <- subset(extracta_uti_erythromycin, select=c("patientid"))
				pt_list_erythromycin <- unique(pt_list_erythromycin)
					nrow(pt_list_erythromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_erythromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_erythromycin <- split(pt_list_erythromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_erythromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_erythromycin)) {
					assign(new_names[i], pt_list2_erythromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_erythromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_erythromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_erythromycin_exposure_summary))
					nrow(extracta_uti_erythromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_erythromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_erythromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_erythromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_erythromycin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#flucloxacillin
		extracta_uti_flucloxacillin <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_uti_flucloxacillin) 

	#patient list
			pt_list_flucloxacillin <- subset(extracta_uti_flucloxacillin, select=c("patientid"))
				pt_list_flucloxacillin <- unique(pt_list_flucloxacillin)
					nrow(pt_list_flucloxacillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_flucloxacillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_flucloxacillin <- split(pt_list_flucloxacillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_flucloxacillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_flucloxacillin)) {
					assign(new_names[i], pt_list2_flucloxacillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_flucloxacillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_flucloxacillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_flucloxacillin_exposure_summary))
					nrow(extracta_uti_flucloxacillin_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_flucloxacillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_flucloxacillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_flucloxacillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_flucloxacillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#penicillin V
		extracta_uti_penicillin_V <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_uti_penicillin_V) 

	#patient list
			pt_list_penicillin_V <- subset(extracta_uti_penicillin_V, select=c("patientid"))
				pt_list_penicillin_V <- unique(pt_list_penicillin_V)
					nrow(pt_list_penicillin_V) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_penicillin_V)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_penicillin_V <- split(pt_list_penicillin_V,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_penicillin_V, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_penicillin_V)) {
					assign(new_names[i], pt_list2_penicillin_V[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_penicillin_V_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_uti_penicillin_V_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_penicillin_V_exposure_summary))
					nrow(extracta_uti_penicillin_V_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_penicillin_V_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_penicillin_V_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_penicillin_V_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_penicillin_V_exposure_summary$flu_season), FUN=median)
				
#Trimethoprim
		extracta_uti_trimethoprim <- subset(extracta_uti_ab_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_uti_trimethoprim) 

	#patient list
			pt_list_trimethoprim <- subset(extracta_uti_trimethoprim, select=c("patientid"))
				pt_list_trimethoprim <- unique(pt_list_trimethoprim)
					nrow(pt_list_trimethoprim) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_trimethoprim)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_trimethoprim <- split(pt_list_trimethoprim,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_uti_trimethoprim, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_trimethoprim)) {
					assign(new_names[i], pt_list2_trimethoprim[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_uti_trimethoprim_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc()
				extracta_uti_trimethoprim_exposure_summary <- as.data.frame(do.call(rbind, extracta_uti_trimethoprim_exposure_summary))
					nrow(extracta_uti_trimethoprim_exposure_summary) 
											
		#Quick checks
			table(extracta_uti_trimethoprim_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_uti_trimethoprim_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_uti_trimethoprim_exposure_summary$days_antibiotic_exposure, by=list(extracta_uti_trimethoprim_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
	
	#then merge with the above, re-order and merge into main dataset
		#Merge all days of exposure together first
			#all and amoxicillin
			uti_antibiotic_exposure_days_final <- extracta_uti_ab_exposure_summary %>%
												left_join(extracta_uti_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final)[4] <- "uti_days_amoxicillin_exposure"
			#clavulanic_acid_potentiated_amoxicillin
			uti_antibiotic_exposure_days_final2 <- uti_antibiotic_exposure_days_final %>%
												left_join(extracta_uti_clavulanic_acid_potentiated_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final2)[5] <- "uti_days_clavulanic_acid_potentiated_amoxicillin_exposure"			
			#ciprofloxacin
			uti_antibiotic_exposure_days_final3 <- uti_antibiotic_exposure_days_final2 %>%
												left_join(extracta_uti_ciprofloxacin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final3)[6] <- "uti_days_ciprofloxacin_exposure"						
			#clarithromycin
			uti_antibiotic_exposure_days_final4 <- uti_antibiotic_exposure_days_final3 %>%
												left_join(extracta_uti_clarithromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final4)[7] <- "uti_days_clarithromycin_exposure"
			#doxycycline
			uti_antibiotic_exposure_days_final5 <- uti_antibiotic_exposure_days_final4 %>%
												left_join(extracta_uti_doxycycline_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final5)[8] <- "uti_days_doxycycline_exposure"
			#erythromycin
			uti_antibiotic_exposure_days_final6 <- uti_antibiotic_exposure_days_final5 %>%
												left_join(extracta_uti_erythromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final6)[9] <- "uti_days_erythromycin_exposure"
			#flucloxacillin
			uti_antibiotic_exposure_days_final7 <- uti_antibiotic_exposure_days_final6 %>%
												left_join(extracta_uti_flucloxacillin_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final7)[10] <- "uti_days_flucloxacillin_exposure"
			#penicillin_V
			uti_antibiotic_exposure_days_final8 <- uti_antibiotic_exposure_days_final7 %>%
												left_join(extracta_uti_penicillin_V_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final8)[11] <- "uti_days_penicillin_V_exposure"
			#trimethoprim
			uti_antibiotic_exposure_days_final9 <- uti_antibiotic_exposure_days_final8 %>%
												left_join(extracta_uti_trimethoprim_exposure_summary, by=c("patientid", "flu_season"))
				names(uti_antibiotic_exposure_days_final9)[12] <- "uti_days_trimethoprim_exposure"												
				names(uti_antibiotic_exposure_days_final9)[3] <- "uti_days_antibiotic_exposure"												
			
			#don't forget NA -> 0
			uti_antibiotic_exposure_days_final10 <- uti_antibiotic_exposure_days_final9 %>%
								mutate_at(c(3:12), ~replace_na(.,0))
						
		#merge into main dataset now
		#merge presence
		names(extracta_uti_antibiotic_season_count12)[3:22] <- paste("uti", colnames(extracta_uti_antibiotic_season_count12[3:22]), sep="_")
			tic()
			flu_vaccine_seasons43 <- flu_vaccine_seasons42 %>%
										left_join(extracta_uti_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons43) 
			
		#merge days exposed
		uti_antibiotic_exposure_days_final10$patientid <- as.factor(uti_antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons44 <- flu_vaccine_seasons43 %>%
										left_join(uti_antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons44) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons45 <- flu_vaccine_seasons44 %>%
								mutate_at(c(310:339), ~replace_na(.,0))
			nrow(flu_vaccine_seasons45) 
						
		#re-order
			flu_vaccine_seasons46 <- subset(flu_vaccine_seasons45, select=c(1:309,310,311,330,312,313,331,314,315,332,
																			316,317,333,318,319,334,320,321,335,322,323,
																			336,324,325,337,326,327,338,328,329,339))
					
	#clean up
			rm(flu_vaccine_seasons42)
			rm(flu_vaccine_seasons43)
			rm(flu_vaccine_seasons44)
			rm(flu_vaccine_seasons45)
			rm(uti_antibiotic_exposure_days_final)
			rm(uti_antibiotic_exposure_days_final2)
			rm(uti_antibiotic_exposure_days_final3)
			rm(uti_antibiotic_exposure_days_final4)
			rm(uti_antibiotic_exposure_days_final5)
			rm(uti_antibiotic_exposure_days_final6)
			rm(uti_antibiotic_exposure_days_final7)
			rm(uti_antibiotic_exposure_days_final8)
			rm(uti_antibiotic_exposure_days_final9)
				gc()

###############################################################################
#UTIs
#let's do seasonal presence + count first	
extracta_acute_gastro_antibiotic_merge_to_use <- extracta_acute_gastro_antibiotic_merge3
	
	#Flu season
	extracta_acute_gastro_antibiotic_merge_to_use$issuedate <- as.Date(extracta_acute_gastro_antibiotic_merge_to_use$issuedate)
	extracta_acute_gastro_antibiotic_merge_to_use$issuedate_year <- format(extracta_acute_gastro_antibiotic_merge_to_use$issuedate, "%Y")
		extracta_acute_gastro_antibiotic_merge_to_use$issuedate_season_split <- strftime(extracta_acute_gastro_antibiotic_merge_to_use$issuedate, format="2012-%m-%d")
			extracta_acute_gastro_antibiotic_merge_to_use$issuedate_new_season <- ifelse(extracta_acute_gastro_antibiotic_merge_to_use$issuedate_season_split<="2012-08-31", as.numeric(extracta_acute_gastro_antibiotic_merge_to_use$issuedate_year)-1, as.numeric(extracta_acute_gastro_antibiotic_merge_to_use$issuedate_year))
				extracta_acute_gastro_antibiotic_merge_to_use$flu_season <- paste(extracta_acute_gastro_antibiotic_merge_to_use$issuedate_new_season, "season", sep="_")
					#remove columns
						extracta_acute_gastro_antibiotic_merge_to_use$issuedate_year <- NULL
						extracta_acute_gastro_antibiotic_merge_to_use$issuedate_season_split <- NULL
						extracta_acute_gastro_antibiotic_merge_to_use$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_acute_gastro_antibiotic_season_count <- data.frame(table(extracta_acute_gastro_antibiotic_merge_to_use$patientid, extracta_acute_gastro_antibiotic_merge_to_use$flu_season))
			nrow(extracta_acute_gastro_antibiotic_season_count) 
				extracta_acute_gastro_antibiotic_season_count <- extracta_acute_gastro_antibiotic_season_count[order(extracta_acute_gastro_antibiotic_season_count$Var1, extracta_acute_gastro_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_acute_gastro_antibiotic_season_count2 <- extracta_acute_gastro_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_antibiotic_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_acute_gastro_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_acute_gastro_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
	#by class next - big hitters in respiratory disease
			#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
				#levoflox
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
				#azithromycin
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_acute_gastro_ab_merge_complete_amoxicillin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_acute_gastro_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_acute_gastro_amoxicillin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_amoxicillin$patientid, extracta_acute_gastro_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_acute_gastro_amoxicillin_season_count) 
				extracta_acute_gastro_amoxicillin_season_count <- extracta_acute_gastro_amoxicillin_season_count[order(extracta_acute_gastro_amoxicillin_season_count$Var1, extracta_acute_gastro_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_amoxicillin_season_count2 <- extracta_acute_gastro_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_acute_gastro_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_acute_gastro_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		extracta_acute_gastro_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_acute_gastro_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, extracta_acute_gastro_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		extracta_acute_gastro_ab_merge_complete_ciprofloxacin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_acute_gastro_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_acute_gastro_ciprofloxacin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_ciprofloxacin$patientid, extracta_acute_gastro_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_acute_gastro_ciprofloxacin_season_count) 
				extracta_acute_gastro_ciprofloxacin_season_count <- extracta_acute_gastro_ciprofloxacin_season_count[order(extracta_acute_gastro_ciprofloxacin_season_count$Var1, extracta_acute_gastro_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_ciprofloxacin_season_count2 <- extracta_acute_gastro_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_acute_gastro_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_acute_gastro_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		extracta_acute_gastro_ab_merge_complete_clarithromycin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_acute_gastro_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_acute_gastro_clarithromycin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_clarithromycin$patientid, extracta_acute_gastro_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_acute_gastro_clarithromycin_season_count) 
				extracta_acute_gastro_clarithromycin_season_count <- extracta_acute_gastro_clarithromycin_season_count[order(extracta_acute_gastro_clarithromycin_season_count$Var1, extracta_acute_gastro_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_clarithromycin_season_count2 <- extracta_acute_gastro_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_acute_gastro_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_acute_gastro_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		extracta_acute_gastro_ab_merge_complete_doxycycline <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_acute_gastro_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_acute_gastro_doxycycline_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_doxycycline$patientid, extracta_acute_gastro_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_acute_gastro_doxycycline_season_count) 
				extracta_acute_gastro_doxycycline_season_count <- extracta_acute_gastro_doxycycline_season_count[order(extracta_acute_gastro_doxycycline_season_count$Var1, extracta_acute_gastro_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_doxycycline_season_count2 <- extracta_acute_gastro_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_doxycycline_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_acute_gastro_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_acute_gastro_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		extracta_acute_gastro_ab_merge_complete_erythromycin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_acute_gastro_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_acute_gastro_erythromycin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_erythromycin$patientid, extracta_acute_gastro_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_acute_gastro_erythromycin_season_count) 
				extracta_acute_gastro_erythromycin_season_count <- extracta_acute_gastro_erythromycin_season_count[order(extracta_acute_gastro_erythromycin_season_count$Var1, extracta_acute_gastro_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_erythromycin_season_count2 <- extracta_acute_gastro_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_erythromycin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_acute_gastro_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_acute_gastro_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		extracta_acute_gastro_ab_merge_complete_flucloxacillin <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_acute_gastro_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_acute_gastro_flucloxacillin_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_flucloxacillin$patientid, extracta_acute_gastro_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_acute_gastro_flucloxacillin_season_count) 
				extracta_acute_gastro_flucloxacillin_season_count <- extracta_acute_gastro_flucloxacillin_season_count[order(extracta_acute_gastro_flucloxacillin_season_count$Var1, extracta_acute_gastro_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_flucloxacillin_season_count2 <- extracta_acute_gastro_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_acute_gastro_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_acute_gastro_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		extracta_acute_gastro_ab_merge_complete_penicillin_V <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_acute_gastro_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_acute_gastro_penicillin_V_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_penicillin_V$patientid, extracta_acute_gastro_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_acute_gastro_penicillin_V_season_count) 
				extracta_acute_gastro_penicillin_V_season_count <- extracta_acute_gastro_penicillin_V_season_count[order(extracta_acute_gastro_penicillin_V_season_count$Var1, extracta_acute_gastro_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_penicillin_V_season_count2 <- extracta_acute_gastro_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_acute_gastro_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_acute_gastro_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_acute_gastro_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		extracta_acute_gastro_ab_merge_complete_trimethoprim <- subset(extracta_acute_gastro_antibiotic_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_acute_gastro_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_acute_gastro_trimethoprim_season_count <- data.frame(table(extracta_acute_gastro_ab_merge_complete_trimethoprim$patientid, extracta_acute_gastro_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_acute_gastro_trimethoprim_season_count) 
				extracta_acute_gastro_trimethoprim_season_count <- extracta_acute_gastro_trimethoprim_season_count[order(extracta_acute_gastro_trimethoprim_season_count$Var1, extracta_acute_gastro_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_acute_gastro_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_acute_gastro_trimethoprim_season_count2 <- extracta_acute_gastro_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_trimethoprim_season_count2)
				summ_se_tab_full(extracta_acute_gastro_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_acute_gastro_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_acute_gastro_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_acute_gastro_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_acute_gastro_antibiotic_season_count3 <- extracta_acute_gastro_antibiotic_season_count2 %>%
													left_join(extracta_acute_gastro_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_acute_gastro_antibiotic_season_count4 <- extracta_acute_gastro_antibiotic_season_count3 %>%
													left_join(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_acute_gastro_antibiotic_season_count5 <- extracta_acute_gastro_antibiotic_season_count4 %>%
													left_join(extracta_acute_gastro_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_acute_gastro_antibiotic_season_count6 <- extracta_acute_gastro_antibiotic_season_count5 %>%
													left_join(extracta_acute_gastro_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_acute_gastro_antibiotic_season_count7 <- extracta_acute_gastro_antibiotic_season_count6 %>%
													left_join(extracta_acute_gastro_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_acute_gastro_antibiotic_season_count8 <- extracta_acute_gastro_antibiotic_season_count7 %>%
													left_join(extracta_acute_gastro_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_acute_gastro_antibiotic_season_count9 <- extracta_acute_gastro_antibiotic_season_count8 %>%
													left_join(extracta_acute_gastro_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_acute_gastro_antibiotic_season_count10 <- extracta_acute_gastro_antibiotic_season_count9 %>%
													left_join(extracta_acute_gastro_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_acute_gastro_antibiotic_season_count11 <- extracta_acute_gastro_antibiotic_season_count10 %>%
													left_join(extracta_acute_gastro_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_acute_gastro_antibiotic_season_count12 <- extracta_acute_gastro_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_acute_gastro_antibiotic_season_count)
		rm(extracta_acute_gastro_antibiotic_season_count2)
		rm(extracta_acute_gastro_antibiotic_season_count3)
		rm(extracta_acute_gastro_antibiotic_season_count4)
		rm(extracta_acute_gastro_antibiotic_season_count5)
		rm(extracta_acute_gastro_antibiotic_season_count6)
		rm(extracta_acute_gastro_antibiotic_season_count7)
		rm(extracta_acute_gastro_antibiotic_season_count8)
		rm(extracta_acute_gastro_antibiotic_season_count9)
		rm(extracta_acute_gastro_antibiotic_season_count10)
		rm(extracta_acute_gastro_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solacute_gastroon
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
				
#days exposed	
	#check duration
		table(extracta_acute_gastro_antibiotic_merge_to_use$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(extracta_acute_gastro_antibiotic_merge_to_use, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(extracta_acute_gastro_antibiotic_merge_to_use, duration>84)
					nrow(extracta_more_365_duration) #
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		extracta_acute_gastro_antibiotic_merge_to_use$duration2 <- ifelse(extracta_acute_gastro_antibiotic_merge_to_use$duration<0, 0, extracta_acute_gastro_antibiotic_merge_to_use$duration)

		# add in a date range step to see if reduces impact of above
		extracta_acute_gastro_ab_merge_complete2 <- extracta_acute_gastro_antibiotic_merge_to_use %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_acute_gastro_ab_merge_complete2) 
			length(unique(extracta_acute_gastro_ab_merge_complete2$patientid)) 
				table(extracta_acute_gastro_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(extracta_acute_gastro_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(extracta_acute_gastro_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			extracta_acute_gastro_ab_merge_complete2$duration3 <- round(extracta_acute_gastro_ab_merge_complete2$quantity / extracta_acute_gastro_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					extracta_acute_gastro_ab_merge_complete2$duration3 <- ifelse(extracta_acute_gastro_ab_merge_complete2$duration3=="Inf", 0, extracta_acute_gastro_ab_merge_complete2$duration3)
					extracta_acute_gastro_ab_merge_complete2$duration3 <- ifelse(extracta_acute_gastro_ab_merge_complete2$duration3=="-Inf", 0, extracta_acute_gastro_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					extracta_acute_gastro_ab_merge_complete2$duration3 <- ifelse(extracta_acute_gastro_ab_merge_complete2$duration3<0, 0, extracta_acute_gastro_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				extracta_acute_gastro_ab_merge_complete2$duration4 <- ifelse(is.na(extracta_acute_gastro_ab_merge_complete2$duration3), extracta_acute_gastro_ab_merge_complete2$duration2, extracta_acute_gastro_ab_merge_complete2$duration3)
					
					#let's look at zeroes
						extracta_zeroes <- subset(extracta_acute_gastro_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				extracta_acute_gastro_ab_merge_complete2$duration4 <- ifelse(((extracta_acute_gastro_ab_merge_complete2$duration3==0 | is.na(extracta_acute_gastro_ab_merge_complete2$duration3)) 
																			& extracta_acute_gastro_ab_merge_complete2$duration2>0 
																			& !is.na(extracta_acute_gastro_ab_merge_complete2$duration2)), 
																			extracta_acute_gastro_ab_merge_complete2$duration2, extracta_acute_gastro_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(extracta_acute_gastro_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				extracta_acute_gastro_ab_merge_complete3 <- extracta_acute_gastro_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					extracta_acute_gastro_ab_merge_complete3$duration5 <- ifelse(is.na(extracta_acute_gastro_ab_merge_complete3$duration5), extracta_acute_gastro_ab_merge_complete3$duration4, extracta_acute_gastro_ab_merge_complete3$duration5)
					extracta_acute_gastro_ab_merge_complete3$duration5 <- ifelse(extracta_acute_gastro_ab_merge_complete3$duration5==0, extracta_acute_gastro_ab_merge_complete3$duration4, extracta_acute_gastro_ab_merge_complete3$duration5)
						table(extracta_acute_gastro_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(extracta_acute_gastro_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(extracta_acute_gastro_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					extracta_acute_gastro_ab_merge_complete3$paste_productname_quantity <- paste(extracta_acute_gastro_ab_merge_complete3$productname, extracta_acute_gastro_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_acute_gastro_duration_for_quantity_duration3 <- aggregate(extracta_acute_gastro_ab_merge_complete3$duration5, by=list(extracta_acute_gastro_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_acute_gastro_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_acute_gastro_duration_quantity")
							median_acute_gastro_duration_for_quantity_duration3$median_acute_gastro_duration_quantity <- round(median_acute_gastro_duration_for_quantity_duration3$median_acute_gastro_duration_quantity, digits=0)
								median_acute_gastro_duration_for_quantity_duration3 <- median_acute_gastro_duration_for_quantity_duration3[order(median_acute_gastro_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_acute_gastro_duration_for_quantity_duration3) 

				#median prescriptions too
					median_acute_gastro_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_acute_gastro_prescription_values <- merge(median_acute_gastro_duration_for_quantity_duration3, median_acute_gastro_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_acute_gastro_prescription_values) <- c("paste_productname_quantity", "median_acute_gastro_duration_quantity", "n_prescription")
					#Round median to whole value
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- round(median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						median_acute_gastro_prescription_values_84_over <- subset(median_acute_gastro_prescription_values, median_acute_gastro_duration_quantity>=84)
							nrow(median_acute_gastro_prescription_values_84_over)
						
						#112< section
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)

						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefadroxil 500mg capsules_12", 6, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_120", 60, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefradine 500mg capsules_84", 42, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciproxin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Doxycycline 50mg capsules_84", 42, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythromycin ethyl succinate 500mg tablets_84", 21, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ofloxacin 200mg tablets_60", 30, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_300", 75, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_16", 8, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Oxytetracycline 250mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 7, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxil 250mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefalexin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Clarithromycin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Co-amoxiclav 500mg/125mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erythroped A 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Tetracycline 250mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
				
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_45", 15, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Erymax 250mg gastro-resistant capsules_112", 56, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Levofloxacin 500mg tablets_30", 30, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg modified-release capsules_36", 18, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Trimethoprim 200mg tablets_66", 33, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
	
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Azithromycin 500mg tablets_14", 14, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Ciprofloxacin 500mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_-1", 0, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
	
						#<84 section	
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
						median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity <- ifelse(median_acute_gastro_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)				
							table(median_acute_gastro_prescription_values$median_acute_gastro_duration_quantity)
							#some high values still (max 776) but these are closer to believable on current evidence
								
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_acute_gastro_prescription_values, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_acute_gastro_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_acute_gastro_prescription_values, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_acute_gastro_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_acute_gastro_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#correct
				
				#Merge into main dataset
					extracta_acute_gastro_ab_merge_complete4 <- merge(extracta_acute_gastro_ab_merge_complete3, median_acute_gastro_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(extracta_acute_gastro_ab_merge_complete4)
						
				#Combine columns
						extracta_acute_gastro_ab_merge_complete4$duration6 <- ifelse(extracta_acute_gastro_ab_merge_complete4$duration5==0, extracta_acute_gastro_ab_merge_complete4$median_acute_gastro_duration_quantity, extracta_acute_gastro_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								extracta_acute_gastro_ab_merge_complete4$duration6[is.na(extracta_acute_gastro_ab_merge_complete4$duration6)] <- 0
									table(extracta_acute_gastro_ab_merge_complete4$duration6)
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(extracta_acute_gastro_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes) 
							productname2 <- data.frame(table(extracta_remaining_zeroes$productname))
								nrow(productname2) 
				
				#take this offline - manual completion in excel
					#fwrite(productname2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_5\\extracta_zero_day_products_to_update.csv")
				
				#then reload and merge
				productname3 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\extract1_zero_day_products_updated.csv")
				
				#merge
				#remaining zeroes first
				extracta_remaining_zeroes_merge <- merge(extracta_remaining_zeroes, productname3, by="productname")
					nrow(extracta_remaining_zeroes_merge) 
					
				#duration
					extracta_remaining_zeroes_merge$duration6 <- round(extracta_remaining_zeroes_merge$quantity / extracta_remaining_zeroes_merge$median_doses_day, digits=0)
						extracta_remaining_zeroes_merge$duration6 <- ifelse(extracta_remaining_zeroes_merge$duration6<0, 0, extracta_remaining_zeroes_merge$duration6)
						extracta_remaining_zeroes_merge$median_doses_day <- NULL
						
				#Add to main dataset
				extracta_acute_gastro_ab_merge_complete4 <- subset(extracta_acute_gastro_ab_merge_complete4, duration6!=0)
					extracta_acute_gastro_ab_merge_complete4 <- rbind(extracta_acute_gastro_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(extracta_acute_gastro_ab_merge_complete4) 
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(extracta_acute_gastro_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2) 
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_acute_gastro_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_acute_gastro_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_acute_gastro_prescription_values2 <- merge(median_acute_gastro_duration, median_acute_gastro_prescriptions, by="Group.1") 
							names(median_acute_gastro_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_acute_gastro_prescription_values2$median_course_duration <- round(median_acute_gastro_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_acute_gastro_prescription_values2$median_course_duration <- ifelse(median_acute_gastro_prescription_values2$productname=="Amoram 250mg capsules", 7, median_acute_gastro_prescription_values2$median_course_duration)
						median_acute_gastro_prescription_values2$median_course_duration <- ifelse(median_acute_gastro_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_acute_gastro_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_acute_gastro_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							extracta_acute_gastro_ab_merge_complete4 <- merge(extracta_acute_gastro_ab_merge_complete4, median_acute_gastro_prescription_values2, by="productname", all.x=TRUE) 
								nrow(extracta_acute_gastro_ab_merge_complete4) 
								
						#Combine columns
							extracta_acute_gastro_ab_merge_complete4$duration7 <- ifelse(extracta_acute_gastro_ab_merge_complete4$duration6==0, extracta_acute_gastro_ab_merge_complete4$median_course_duration, extracta_acute_gastro_ab_merge_complete4$duration6)
								#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
										table(extracta_acute_gastro_ab_merge_complete4$duration7)
											
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			extracta_acute_gastro_ab_merge_complete4$duration7 <- ifelse(extracta_acute_gastro_ab_merge_complete4$duration7>84, extracta_acute_gastro_ab_merge_complete4$median_acute_gastro_duration_quantity, extracta_acute_gastro_ab_merge_complete4$duration7)
				extracta_acute_gastro_ab_merge_complete4$duration7[is.na(extracta_acute_gastro_ab_merge_complete4$duration7)] <- 0	
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			extracta_acute_gastro_ab_merge_complete4$duration7 <- ifelse(extracta_acute_gastro_ab_merge_complete4$duration7==0, extracta_acute_gastro_ab_merge_complete4$median_course_duration, extracta_acute_gastro_ab_merge_complete4$duration7)
		#	extracta_acute_gastro_ab_merge_complete4$duration7 <- ifelse(is.na(extracta_acute_gastro_ab_merge_complete4$duration7), extracta_acute_gastro_ab_merge_complete4$median_course_duration, extracta_acute_gastro_ab_merge_complete4$duration7)
				names(extracta_acute_gastro_ab_merge_complete4)[47] <- "duration_final"
					extracta_acute_gastro_ab_merge_complete_final <- subset(extracta_acute_gastro_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(extracta_acute_gastro_ab_merge_complete_final) 
							extracta_acute_gastro_ab_merge_complete_final <- unique(extracta_acute_gastro_ab_merge_complete_final)
								nrow(extracta_acute_gastro_ab_merge_complete_final) 
		
		#one missed		
		extracta_acute_gastro_ab_merge_complete_final$duration_final <- ifelse(extracta_acute_gastro_ab_merge_complete_final$duration_final==654, 9, extracta_acute_gastro_ab_merge_complete_final$duration_final)
					
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_acute_gastro_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_acute_gastro.csv")
		#fwrite(median_acute_gastro_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_acute_gastro.csv")
	gc()
#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			extracta_acute_gastro_ab_merge_complete_final$script_enddate <- extracta_acute_gastro_ab_merge_complete_final$issuedate + extracta_acute_gastro_ab_merge_complete_final$duration_final
				#script end season				
				extracta_acute_gastro_ab_merge_complete_final$script_enddate <- as.Date(extracta_acute_gastro_ab_merge_complete_final$script_enddate)
				extracta_acute_gastro_ab_merge_complete_final$script_enddate_year <- format(extracta_acute_gastro_ab_merge_complete_final$script_enddate, "%Y")
					extracta_acute_gastro_ab_merge_complete_final$script_enddate_season_split <- strftime(extracta_acute_gastro_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						extracta_acute_gastro_ab_merge_complete_final$script_enddate_new_season <- ifelse(extracta_acute_gastro_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(extracta_acute_gastro_ab_merge_complete_final$script_enddate_year)-1, as.numeric(extracta_acute_gastro_ab_merge_complete_final$script_enddate_year))
							extracta_acute_gastro_ab_merge_complete_final$scriptend_flu_season <- paste(extracta_acute_gastro_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									extracta_acute_gastro_ab_merge_complete_final$script_enddate_year <- NULL
									extracta_acute_gastro_ab_merge_complete_final$script_enddate_season_split <- NULL
									extracta_acute_gastro_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					extracta_acute_gastro_ab_merge_complete_final$not_match_season <- ifelse(extracta_acute_gastro_ab_merge_complete_final$flu_season == extracta_acute_gastro_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(extracta_acute_gastro_ab_merge_complete_final$not_match_season)
						
		#do a season start and season end column (think this is in code elsewhere)
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season", "2021_season"),
									season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01", "2021-09-01")),
									season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31", "2022-08-31")))
		
		#DURATION TO END OF SEASON
		#Select out non matching season
		extracta_not_matching_season_end <- subset(extracta_acute_gastro_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_end) 
		
		#merge
		extracta_not_matching_season_end2 <- extracta_not_matching_season_end %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(extracta_not_matching_season_end2) 
						
		#calculate time from prescription to season end, when not_match_season==1
			extracta_not_matching_season_end2$duration_to_end_season <- as.Date(extracta_not_matching_season_end2$season_end) - as.Date(extracta_not_matching_season_end2$issuedate)
		
		#clean up
			extracta_not_matching_season_end2$duration_to_end_season <- gsub(" days", "", extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_to_end_season <- as.numeric(extracta_not_matching_season_end2$duration_to_end_season)
				extracta_not_matching_season_end2$duration_final <- NULL
				#extracta_not_matching_season_end2$script_enddate <- NULL
				extracta_not_matching_season_end2$scriptend_flu_season <- NULL
				extracta_not_matching_season_end2$not_match_season <- NULL
				extracta_not_matching_season_end2$season_start <- NULL
					names(extracta_not_matching_season_end2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_end2$duration_final <- ifelse(extracta_not_matching_season_end2$issuedate == extracta_not_matching_season_end2$season_end, 1, extracta_not_matching_season_end2$duration_final)
							extracta_not_matching_season_end2$season_end <- NULL
			
		#DURATION FROM START OF SEASON
		#Select out non matching season
		extracta_not_matching_season_start <- subset(extracta_acute_gastro_ab_merge_complete_final, not_match_season==1) 
			nrow(extracta_not_matching_season_start) 
		
		#merge
		extracta_not_matching_season_start2 <- extracta_not_matching_season_start %>%
								left_join(flu_season_tab, by=c("scriptend_flu_season"="flu_season"))
			nrow(extracta_not_matching_season_start2) 
						
		#calculate time from season start to prescription, when not_match_season==1
			extracta_not_matching_season_start2$duration_to_start_season <- as.Date(extracta_not_matching_season_start2$script_enddate) - as.Date(extracta_not_matching_season_start2$season_start) 
				
		#clean up
			extracta_not_matching_season_start2$duration_to_start_season <- gsub(" days", "", extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_to_start_season <- as.numeric(extracta_not_matching_season_start2$duration_to_start_season)
				extracta_not_matching_season_start2$duration_final <- NULL
				#extracta_not_matching_season_start2$script_enddate <- NULL
				extracta_not_matching_season_start2$not_match_season <- NULL
				extracta_not_matching_season_start2$season_end <- NULL
				extracta_not_matching_season_start2$flu_season <- NULL
					names(extracta_not_matching_season_start2)[8] <- "flu_season"
					names(extracta_not_matching_season_start2)[10] <- "duration_final"
			
			#0 days are appearing when issuedate = last day of season
				#in these instances, correct 0 to 1
				#this does 'add' a day of exposure... how to correct? should be info below
				#add same rule but -1 duration_final for from start of season
				#assumption = most pts start script on day of receipt
					extracta_not_matching_season_start2$duration_final <- ifelse(extracta_not_matching_season_start2$script_enddate == extracta_not_matching_season_start2$season_start, 1, extracta_not_matching_season_start2$duration_final)
			
		#Change issuedate to start of season
			extracta_not_matching_season_start2$issuedate <- extracta_not_matching_season_start2$season_start
				extracta_not_matching_season_start2$season_start <- NULL
	
		#combine both together - designate when has occurred? Probably not necessary
			extracta_not_matching_season_corrected <- rbind(extracta_not_matching_season_end2, extracta_not_matching_season_start2)
				nrow(extracta_not_matching_season_corrected) 
				
		#Remove not_match_season from main dataset
			extracta_acute_gastro_ab_merge_complete_final_minus_not_match <- subset(extracta_acute_gastro_ab_merge_complete_final, not_match_season==0) 
				nrow(extracta_acute_gastro_ab_merge_complete_final_minus_not_match) 
				
		#clean up
			#extracta_acute_gastro_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			extracta_acute_gastro_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			extracta_acute_gastro_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		extracta_acute_gastro_ab_merge_to_use <- rbind(extracta_acute_gastro_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(extracta_acute_gastro_ab_merge_to_use) 	
				extracta_acute_gastro_ab_merge_to_use <- unique(extracta_acute_gastro_ab_merge_to_use)
					nrow(extracta_acute_gastro_ab_merge_to_use) 
							
		#order
			extracta_acute_gastro_ab_merge_to_use <- extracta_acute_gastro_ab_merge_to_use[order(extracta_acute_gastro_ab_merge_to_use$patientid, extracta_acute_gastro_ab_merge_to_use$issuedate, decreasing=FALSE),]
				extracta_acute_gastro_ab_merge_to_use$duration_final <- as.numeric(extracta_acute_gastro_ab_merge_to_use$duration_final)
gc()
############################################################	
		#overlapping prescriptions
			#shouldn't overlap within single drug
			#but may if 2+ antibiotics prescribed at same time
				#see if any can be identified
					#yes there are some
					#not considering could mean duration>365 per season
					#easily removed if prescribed on same day
					#otherwise, tricky
					
					#Multiply rows by stated duration
					#then unique
					#then construct count of days exposed per season?
					
		#So how to multiply rows - need to state all days exposed		
	#patient list
		pt_list <- subset(extracta_acute_gastro_ab_merge_to_use, select=c("patientid"))
			pt_list <- unique(pt_list)
				nrow(pt_list) 
	
	#date list
		date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
			nrow(date_list) 
	
	#Divide patient list into... 32
		n2 <- nrow(pt_list)
		n2 #work out division needed and add 1
			chunk <- round(n2/32, digits=0)
			r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
					pt_list2 <- split(pt_list,r2)
		
	#simplified dataset
	extracta_simplified <- subset(extracta_acute_gastro_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
		extracta_simplified <- unique(extracta_simplified)
			nrow(extracta_simplified) 
		
	#batches
		new_names <-c ("pt_list2_batch1", "pt_list2_batch2", "pt_list2_batch3", "pt_list2_batch4", "pt_list2_batch5", "pt_list2_batch6",
						"pt_list2_batch7", "pt_list2_batch8", "pt_list2_batch9","pt_list2_batch10", "pt_list2_batch11", "pt_list2_batch12",
						"pt_list2_batch13", "pt_list2_batch14", "pt_list2_batch15","pt_list2_batch16", "pt_list2_batch17", "pt_list2_batch18",
						"pt_list2_batch19", "pt_list2_batch20", "pt_list2_batch21","pt_list2_batch22","pt_list2_batch23","pt_list2_batch24",
						"pt_list2_batch25","pt_list2_batch26","pt_list2_batch27","pt_list2_batch28","pt_list2_batch29","pt_list2_batch30",
						"pt_list2_batch31","pt_list2_batch32")
			for (i in 1:length(pt_list2)) {
				assign(new_names[i], pt_list2[[i]])
					}

	#do a loop of ab_exposure
	new_names_list <-list(pt_list2_batch1, pt_list2_batch2, pt_list2_batch3,pt_list2_batch4, pt_list2_batch5, pt_list2_batch6,
						pt_list2_batch7, pt_list2_batch8, pt_list2_batch9,pt_list2_batch10, pt_list2_batch11, pt_list2_batch12,
						pt_list2_batch13, pt_list2_batch14, pt_list2_batch15,pt_list2_batch16, pt_list2_batch17, pt_list2_batch18,
						pt_list2_batch19, pt_list2_batch20, pt_list2_batch21,pt_list2_batch22,pt_list2_batch23,pt_list2_batch24,
						pt_list2_batch25,pt_list2_batch26,pt_list2_batch27,pt_list2_batch28,pt_list2_batch29,pt_list2_batch30,
						pt_list2_batch31,pt_list2_batch32)
														
	#days of antibiotic exposure
		tic()
		extracta_acute_gastro_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc()
			extracta_acute_gastro_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_ab_exposure_summary))
				nrow(extracta_acute_gastro_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_acute_gastro_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_acute_gastro_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_acute_gastro_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_ab_exposure_summary$flu_season), FUN=median)
			#very consistent (7 days)
		gc()									
#####################################################		
	#by key antibiotics
		#amoxicillin (800k) *********
			#amoxiclav (189k) **********
			#ciprofloxacin (108k) **********
			#Clarithromycin (161k) ***********
			#Doxycycline (210k) ********
			#erythromycin (100k) ***********
			#Flucloxacillin (325k) *********
			#Penicillin V (100k) **********
			#Trimethoprim (424k) **********
		
		#Subset data into the above classes, then simply repeat the above
		#amoxicillin
		extracta_acute_gastro_amoxicillin <- subset(extracta_acute_gastro_ab_merge_to_use, itemreport=="amoxicillin")
			nrow(extracta_acute_gastro_amoxicillin) 

		#patient list
			pt_list_amoxicillin <- subset(extracta_acute_gastro_amoxicillin, select=c("patientid"))
				pt_list_amoxicillin <- unique(pt_list_amoxicillin)
					nrow(pt_list_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_amoxicillin <- split(pt_list_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_amoxicillin)) {
					assign(new_names[i], pt_list2_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_amoxicillin_exposure_summary))
					nrow(extracta_acute_gastro_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
								
	#clavulanic_acid_potentiated_amoxicillin
		extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_acute_gastro_ab_merge_to_use, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin) 

		#patient list
			pt_list_clavulanic_acid_potentiated_amoxicillin <- subset(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin, select=c("patientid"))
				pt_list_clavulanic_acid_potentiated_amoxicillin <- unique(pt_list_clavulanic_acid_potentiated_amoxicillin)
					nrow(pt_list_clavulanic_acid_potentiated_amoxicillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clavulanic_acid_potentiated_amoxicillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clavulanic_acid_potentiated_amoxicillin <- split(pt_list_clavulanic_acid_potentiated_amoxicillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clavulanic_acid_potentiated_amoxicillin)) {
					assign(new_names[i], pt_list2_clavulanic_acid_potentiated_amoxicillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary))
					nrow(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
					
	#ciprofloxacin
	extracta_acute_gastro_ciprofloxacin <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(extracta_acute_gastro_ciprofloxacin) 

	#patient list
			pt_list_ciprofloxacin <- subset(extracta_acute_gastro_ciprofloxacin, select=c("patientid"))
				pt_list_ciprofloxacin <- unique(pt_list_ciprofloxacin)
					nrow(pt_list_ciprofloxacin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_ciprofloxacin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_ciprofloxacin <- split(pt_list_ciprofloxacin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_ciprofloxacin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_ciprofloxacin)) {
					assign(new_names[i], pt_list2_ciprofloxacin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_ciprofloxacin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_ciprofloxacin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_ciprofloxacin_exposure_summary))
					nrow(extracta_acute_gastro_ciprofloxacin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_ciprofloxacin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_ciprofloxacin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_ciprofloxacin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_ciprofloxacin_exposure_summary$flu_season), FUN=median)
				
#clarithromycin
		extracta_acute_gastro_clarithromycin <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Clarithromycin")
			nrow(extracta_acute_gastro_clarithromycin) 

	#patient list
			pt_list_clarithromycin <- subset(extracta_acute_gastro_clarithromycin, select=c("patientid"))
				pt_list_clarithromycin <- unique(pt_list_clarithromycin)
					nrow(pt_list_clarithromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_clarithromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_clarithromycin <- split(pt_list_clarithromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_clarithromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_clarithromycin)) {
					assign(new_names[i], pt_list2_clarithromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_clarithromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_clarithromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_clarithromycin_exposure_summary))
					nrow(extracta_acute_gastro_clarithromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_clarithromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_clarithromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_clarithromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_clarithromycin_exposure_summary$flu_season), FUN=median)
				
#doxycycline
		extracta_acute_gastro_doxycycline <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(extracta_acute_gastro_doxycycline) 

	#patient list
			pt_list_doxycycline <- subset(extracta_acute_gastro_doxycycline, select=c("patientid"))
				pt_list_doxycycline <- unique(pt_list_doxycycline)
					nrow(pt_list_doxycycline) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_doxycycline)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_doxycycline <- split(pt_list_doxycycline,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_doxycycline, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_doxycycline)) {
					assign(new_names[i], pt_list2_doxycycline[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_doxycycline_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_doxycycline_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_doxycycline_exposure_summary))
					nrow(extracta_acute_gastro_doxycycline_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_doxycycline_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_doxycycline_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_doxycycline_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_doxycycline_exposure_summary$flu_season), FUN=median)
				#very consistent (28 days)

#erythromycin
		extracta_acute_gastro_erythromycin <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(extracta_acute_gastro_erythromycin) 

	#patient list
			pt_list_erythromycin <- subset(extracta_acute_gastro_erythromycin, select=c("patientid"))
				pt_list_erythromycin <- unique(pt_list_erythromycin)
					nrow(pt_list_erythromycin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_erythromycin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_erythromycin <- split(pt_list_erythromycin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_erythromycin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_erythromycin)) {
					assign(new_names[i], pt_list2_erythromycin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_erythromycin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_erythromycin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_erythromycin_exposure_summary))
					nrow(extracta_acute_gastro_erythromycin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_erythromycin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_erythromycin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_erythromycin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_erythromycin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#flucloxacillin
		extracta_acute_gastro_flucloxacillin <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(extracta_acute_gastro_flucloxacillin) 

	#patient list
			pt_list_flucloxacillin <- subset(extracta_acute_gastro_flucloxacillin, select=c("patientid"))
				pt_list_flucloxacillin <- unique(pt_list_flucloxacillin)
					nrow(pt_list_flucloxacillin) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_flucloxacillin)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_flucloxacillin <- split(pt_list_flucloxacillin,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_flucloxacillin, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_flucloxacillin)) {
					assign(new_names[i], pt_list2_flucloxacillin[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_flucloxacillin_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_flucloxacillin_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_flucloxacillin_exposure_summary))
					nrow(extracta_acute_gastro_flucloxacillin_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_flucloxacillin_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_flucloxacillin_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_flucloxacillin_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_flucloxacillin_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)

#penicillin V
		extracta_acute_gastro_penicillin_V <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(extracta_acute_gastro_penicillin_V) 

	#patient list
			pt_list_penicillin_V <- subset(extracta_acute_gastro_penicillin_V, select=c("patientid"))
				pt_list_penicillin_V <- unique(pt_list_penicillin_V)
					nrow(pt_list_penicillin_V) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_penicillin_V)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_penicillin_V <- split(pt_list_penicillin_V,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_penicillin_V, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_penicillin_V)) {
					assign(new_names[i], pt_list2_penicillin_V[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_penicillin_V_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_penicillin_V_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_penicillin_V_exposure_summary))
					nrow(extracta_acute_gastro_penicillin_V_exposure_summary) 
											
		#Quick checks
			table(extracta_acute_gastro_penicillin_V_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_penicillin_V_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_penicillin_V_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_penicillin_V_exposure_summary$flu_season), FUN=median)
				
				
#Trimethoprim
		extracta_acute_gastro_trimethoprim <- subset(extracta_acute_gastro_ab_merge_to_use, drugsubstancename=="Trimethoprim")
			nrow(extracta_acute_gastro_trimethoprim) 

	#patient list
			pt_list_trimethoprim <- subset(extracta_acute_gastro_trimethoprim, select=c("patientid"))
				pt_list_trimethoprim <- unique(pt_list_trimethoprim)
					nrow(pt_list_trimethoprim) 
		
		#date list
			date_list <- data.frame(dates=seq(as.Date("2001-01-01"), as.Date("2021-12-31"), by="days"))
				nrow(date_list) 
		
		#Divide patient list into... 32
			n2 <- nrow(pt_list_trimethoprim)
			n2 #work out division needed and add 1
				chunk <- round(n2/32, digits=0)
				r2  <- rep(1:ceiling(n2/chunk),each=chunk)[1:n2]
						pt_list2_trimethoprim <- split(pt_list_trimethoprim,r2)
			
		#simplified dataset
		extracta_simplified <- subset(extracta_acute_gastro_trimethoprim, select=c("patientid", "issuedate", "script_enddate"))
			extracta_simplified <- unique(extracta_simplified)
				nrow(extracta_simplified) 
			
		#batches
			for (i in 1:length(pt_list2_trimethoprim)) {
					assign(new_names[i], pt_list2_trimethoprim[[i]])
					}
	
		#days of antibiotic exposure
			tic()
			extracta_acute_gastro_trimethoprim_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
				toc() 
				extracta_acute_gastro_trimethoprim_exposure_summary <- as.data.frame(do.call(rbind, extracta_acute_gastro_trimethoprim_exposure_summary))
					nrow(extracta_acute_gastro_trimethoprim_exposure_summary) 
gc()											
		#Quick checks
			table(extracta_acute_gastro_trimethoprim_exposure_summary$days_antibiotic_exposure)
				summ_se_tab_full(extracta_acute_gastro_trimethoprim_exposure_summary$days_antibiotic_exposure)

			#by season
			aggregate(extracta_acute_gastro_trimethoprim_exposure_summary$days_antibiotic_exposure, by=list(extracta_acute_gastro_trimethoprim_exposure_summary$flu_season), FUN=median)
				#very consistent (7 days)
	
	#then merge with the above, re-order and merge into main dataset
		#Merge all days of exposure together first
			#all and amoxicillin
			acute_gastro_antibiotic_exposure_days_final <- extracta_acute_gastro_ab_exposure_summary %>%
												left_join(extracta_acute_gastro_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final)[4] <- "acute_gastro_days_amoxicillin_exposure"
			#clavulanic_acid_potentiated_amoxicillin
			acute_gastro_antibiotic_exposure_days_final2 <- acute_gastro_antibiotic_exposure_days_final %>%
												left_join(extracta_acute_gastro_clavulanic_acid_potentiated_amoxicillin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final2)[5] <- "acute_gastro_days_clavulanic_acid_potentiated_amoxicillin_exposure"			
			#ciprofloxacin
			acute_gastro_antibiotic_exposure_days_final3 <- acute_gastro_antibiotic_exposure_days_final2 %>%
												left_join(extracta_acute_gastro_ciprofloxacin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final3)[6] <- "acute_gastro_days_ciprofloxacin_exposure"						
			#clarithromycin
			acute_gastro_antibiotic_exposure_days_final4 <- acute_gastro_antibiotic_exposure_days_final3 %>%
												left_join(extracta_acute_gastro_clarithromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final4)[7] <- "acute_gastro_days_clarithromycin_exposure"
			#doxycycline
			acute_gastro_antibiotic_exposure_days_final5 <- acute_gastro_antibiotic_exposure_days_final4 %>%
												left_join(extracta_acute_gastro_doxycycline_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final5)[8] <- "acute_gastro_days_doxycycline_exposure"
			#erythromycin
			acute_gastro_antibiotic_exposure_days_final6 <- acute_gastro_antibiotic_exposure_days_final5 %>%
												left_join(extracta_acute_gastro_erythromycin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final6)[9] <- "acute_gastro_days_erythromycin_exposure"
			#flucloxacillin
			acute_gastro_antibiotic_exposure_days_final7 <- acute_gastro_antibiotic_exposure_days_final6 %>%
												left_join(extracta_acute_gastro_flucloxacillin_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final7)[10] <- "acute_gastro_days_flucloxacillin_exposure"
			#penicillin_V
			#acute_gastro_antibiotic_exposure_days_final8 <- acute_gastro_antibiotic_exposure_days_final7 %>%
			#									left_join(extracta_acute_gastro_penicillin_V_exposure_summary, by=c("patientid", "flu_season"))
			#	names(acute_gastro_antibiotic_exposure_days_final8)[11] <- "acute_gastro_days_penicillin_V_exposure"
			#trimethoprim
			acute_gastro_antibiotic_exposure_days_final9 <- acute_gastro_antibiotic_exposure_days_final7 %>%
												left_join(extracta_acute_gastro_trimethoprim_exposure_summary, by=c("patientid", "flu_season"))
				names(acute_gastro_antibiotic_exposure_days_final9)[11] <- "acute_gastro_days_trimethoprim_exposure"												
				names(acute_gastro_antibiotic_exposure_days_final9)[3] <- "acute_gastro_days_antibiotic_exposure"												
			
			#don't forget NA -> 0
			acute_gastro_antibiotic_exposure_days_final10 <- acute_gastro_antibiotic_exposure_days_final9 %>%
								mutate_at(c(3:11), ~replace_na(.,0))
						
		#merge into main dataset now
		#merge presence
		names(extracta_acute_gastro_antibiotic_season_count12)[3:22] <- paste("acute_gastro", colnames(extracta_acute_gastro_antibiotic_season_count12[3:22]), sep="_")
			tic()
			flu_vaccine_seasons47 <- flu_vaccine_seasons46 %>%
										left_join(extracta_acute_gastro_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
			#	nrow(flu_vaccine_seasons47) 
			rm(flu_vaccine_seasons46)
			gc()
			
		#merge days exposed
		acute_gastro_antibiotic_exposure_days_final10$patientid <- as.factor(acute_gastro_antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons48 <- flu_vaccine_seasons47 %>%
										left_join(acute_gastro_antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				#nrow(flu_vaccine_seasons48) 
	rm(flu_vaccine_seasons47)
	gc()
	
		#don't forget NA -> 0
		flu_vaccine_seasons49 <- flu_vaccine_seasons48 %>%
								mutate_at(c(340:368), ~replace_na(.,0))
			#nrow(flu_vaccine_seasons49) 

			rm(flu_vaccine_seasons48)
gc()		
rm(list=setdiff(ls(), "flu_vaccine_seasons49"))
gc()
tic()
fwrite(flu_vaccine_seasons49, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_UNCOMPLETE9.txt")
toc() 

#### Close R #####
###################################################
#OPEN R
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


tic()
flu_vaccine_seasons49 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_UNCOMPLETE9.txt")
	toc() #

		#re-order
			flu_vaccine_seasons50 <- subset(flu_vaccine_seasons49, select=c(1:339,340,341,360,342,343,361,344,345,
																			362,346,347,363,348,349,364,350,351,365,
																			352,353,366,354,355,367,356,357,358,359,368))
				flu_vaccine_seasons50$acute_gastro_n_penicillin_V_prescriptions_per_season <- NULL
				flu_vaccine_seasons50$acute_gastro_penicillin_V_prescription_presence  <- NULL
				
	#clean up					
			rm(flu_vaccine_seasons49)
				gc()

#save it
	tic()
	fwrite(flu_vaccine_seasons50, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE9.txt")
		toc() 

###############################################################################

#finally, conditions + prescription IN SEASON					


				