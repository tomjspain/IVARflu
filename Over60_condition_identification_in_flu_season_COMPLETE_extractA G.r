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
								nrow(medcode2) 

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
				head(obvs_exta_file1_batch3)
				nrow(obvs_exta_file1_batch3) 
	
		#need medcode merging in
			obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
										left_join(medcode, by="medcodeid") 
				head(obvs_exta_file1_batch3)
				nrow(obvs_exta_file1_batch3) 
		
#Merge with codes
#respiratory codes
	script_batch3_respiratory_infection_merge <- obvs_exta_file1_batch3 %>%
													inner_join(respiratory_infectioncodes[,c("medcodeid", "respiratory_infection", "respiratory_infection_category")], by="medcodeid")	
		str(script_batch3_respiratory_infection_merge)
			head(script_batch3_respiratory_infection_merge)
			nrow(script_batch3_respiratory_infection_merge) 							
			length(unique(script_batch3_respiratory_infection_merge$patid)) 					
						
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
	
#IN FLU SEASON LIMITER
	#respiratory
	#Limit to 1 September - 30 April for each season
		#Column to 1 year
		exta_respiratory_infection_combined_slim$obsdate_season_split <- strftime(exta_respiratory_infection_combined_slim$obsdate, format="2012-%m-%d")
			exta_respiratory_infection_combined_slim$flu_on_season <- ifelse(exta_respiratory_infection_combined_slim$obsdate_season_split<="2012-04-30" |
																				exta_respiratory_infection_combined_slim$obsdate_season_split>="2012-09-01", 1, 0)
				exta_respiratory_infection_combined_slim <- subset(exta_respiratory_infection_combined_slim, flu_on_season==1)
					nrow(exta_respiratory_infection_combined_slim) 
						exta_respiratory_infection_combined_slim$obsdate_season_split <- NULL
						exta_respiratory_infection_combined_slim$flu_on_season <- NULL
		
	#UTI
	exta_urinary_tract_infection_combined_slim$obsdate_season_split <- strftime(exta_urinary_tract_infection_combined_slim$obsdate, format="2012-%m-%d")
			exta_urinary_tract_infection_combined_slim$flu_on_season <- ifelse(exta_urinary_tract_infection_combined_slim$obsdate_season_split<="2012-04-30" |
																				exta_urinary_tract_infection_combined_slim$obsdate_season_split>="2012-09-01", 1, 0)
				exta_urinary_tract_infection_combined_slim <- subset(exta_urinary_tract_infection_combined_slim, flu_on_season==1)
					nrow(exta_urinary_tract_infection_combined_slim) 
						exta_urinary_tract_infection_combined_slim$obsdate_season_split <- NULL
						exta_urinary_tract_infection_combined_slim$flu_on_season <- NULL
	
	#acute gastroenteritis
	exta_acute_gastroenteritis_combined_slim$obsdate_season_split <- strftime(exta_acute_gastroenteritis_combined_slim$obsdate, format="2012-%m-%d")
			exta_acute_gastroenteritis_combined_slim$flu_on_season <- ifelse(exta_acute_gastroenteritis_combined_slim$obsdate_season_split<="2012-04-30" |
																				exta_acute_gastroenteritis_combined_slim$obsdate_season_split>="2012-09-01", 1, 0)
				exta_acute_gastroenteritis_combined_slim <- subset(exta_acute_gastroenteritis_combined_slim, flu_on_season==1)
					nrow(exta_acute_gastroenteritis_combined_slim) 
						exta_acute_gastroenteritis_combined_slim$obsdate_season_split <- NULL
						exta_acute_gastroenteritis_combined_slim$flu_on_season <- NULL
				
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
							
	#day difference between observations
	exta_respiratory_infection_combined_slim7 <- exta_respiratory_infection_combined_slim6	
	exta_respiratory_infection_combined_slim7$obsdate2 <- as.numeric(exta_respiratory_infection_combined_slim7$obsdate)
	exta_respiratory_infection_combined_slim7$diff <- unlist(tapply(exta_respiratory_infection_combined_slim7$obsdate2,exta_respiratory_infection_combined_slim7$patid, function(x) c(NA,diff(x))))
		exta_respiratory_infection_combined_slim7$obsdate2 <- NULL										
				exta_respiratory_infection_combined_slim7$diff <- ifelse(is.na(exta_respiratory_infection_combined_slim7$diff), 0, exta_respiratory_infection_combined_slim7$diff)					
				exta_respiratory_infection_combined_slim7$diff <- as.numeric(exta_respiratory_infection_combined_slim7$diff)
				summ_se_tab_full(exta_respiratory_infection_combined_slim7$diff)
		
		#Select out first observations per patient and remove (defaults to 0 days)
			exta_respiratory_infection_combined_slim7 <- data.table(exta_respiratory_infection_combined_slim7)	
			exta_respiratory_infection_combined_slim8 <- exta_respiratory_infection_combined_slim7[,myorder :=1:.N, by= .(patid)]
				exta_respiratory_infection_combined_slim8$first_observation <- ifelse(exta_respiratory_infection_combined_slim8$myorder==1, 1, 0)
			
		#Check above without first observations
			exta_respiratory_infection_combined_slim_no_first <- subset(exta_respiratory_infection_combined_slim8, first_observation==0)
				nrow(exta_respiratory_infection_combined_slim_no_first) 
					summ_se_tab_full(exta_respiratory_infection_combined_slim_no_first$diff) 
			
		#Flu season
		exta_respiratory_infection_combined_slim8$obsdate <- as.Date(exta_respiratory_infection_combined_slim8$obsdate)
		exta_respiratory_infection_combined_slim8$obsdate_year <- format(exta_respiratory_infection_combined_slim8$obsdate, "%Y")
			exta_respiratory_infection_combined_slim8$obsdate_season_split <- strftime(exta_respiratory_infection_combined_slim8$obsdate, format="2012-%m-%d")
				exta_respiratory_infection_combined_slim8$obsdate_new_season <- ifelse(exta_respiratory_infection_combined_slim8$obsdate_season_split<="2012-08-31", as.numeric(exta_respiratory_infection_combined_slim8$obsdate_year)-1, as.numeric(exta_respiratory_infection_combined_slim8$obsdate_year))
					exta_respiratory_infection_combined_slim8$flu_season <- paste(exta_respiratory_infection_combined_slim8$obsdate_new_season, "season", sep="_")
							#remove columns
							exta_respiratory_infection_combined_slim8$obsdate_year <- NULL
							exta_respiratory_infection_combined_slim8$obsdate_season_split <- NULL
							exta_respiratory_infection_combined_slim8$obsdate_new_season <- NULL
	
		#Then calculate n attendances per season in total
			exta_respiratory_infection_flu_season_attendances <- data.frame(table(exta_respiratory_infection_combined_slim8$patid, exta_respiratory_infection_combined_slim8$flu_season))
				exta_respiratory_infection_flu_season_attendances <- exta_respiratory_infection_flu_season_attendances[order(exta_respiratory_infection_flu_season_attendances$Var1, exta_respiratory_infection_flu_season_attendances$Var2, decreasing=FALSE),]
					nrow(exta_respiratory_infection_flu_season_attendances) 
						names(exta_respiratory_infection_flu_season_attendances) <- c("patientid", "flu_season", "n_respiratory_infection_observations_per_season_sept_to_apr")
		#Select relevant flu seasons
			flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season"))
		
		#merge
		exta_respiratory_infection_flu_season_attendances2 <- exta_respiratory_infection_flu_season_attendances %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(exta_respiratory_infection_flu_season_attendances2) 

		#Repeat for influenza, urti, lrti, unknown
			#influenza
				exta_respiratory_infection_combined_slim8_influenza <- subset(exta_respiratory_infection_combined_slim8, influenza==1)
					nrow(exta_respiratory_infection_combined_slim8_influenza) 
						exta_influenza_flu_season_attendances <- data.frame(table(exta_respiratory_infection_combined_slim8_influenza$patid, exta_respiratory_infection_combined_slim8_influenza$flu_season))
						exta_influenza_flu_season_attendances <- exta_influenza_flu_season_attendances[order(exta_influenza_flu_season_attendances$Var1, exta_influenza_flu_season_attendances$Var2, decreasing=FALSE),]
							nrow(exta_influenza_flu_season_attendances) 
								names(exta_influenza_flu_season_attendances) <- c("patientid", "flu_season", "n_influenza_observations_per_season_sept_to_apr")
									#merge
										exta_influenza_flu_season_attendances2 <- exta_influenza_flu_season_attendances %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_influenza_flu_season_attendances2) 
												#merge
													exta_respiratory_infection_flu_season_attendances3 <- exta_respiratory_infection_flu_season_attendances2 %>%
																										left_join(exta_influenza_flu_season_attendances2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances3) 
														exta_respiratory_infection_flu_season_attendances3$n_influenza_observations_per_season_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances3$n_influenza_observations_per_season_sept_to_apr)] <- 0
		
			#upper_respiratory_tract_infection
			exta_respiratory_infection_combined_slim8_upper_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim8, upper_respiratory_tract_infection==1)
					nrow(exta_respiratory_infection_combined_slim8_upper_respiratory_tract_infection) 
						exta_upper_respiratory_tract_infection_flu_season_attendances <- data.frame(table(exta_respiratory_infection_combined_slim8_upper_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim8_upper_respiratory_tract_infection$flu_season))
						exta_upper_respiratory_tract_infection_flu_season_attendances <- exta_upper_respiratory_tract_infection_flu_season_attendances[order(exta_upper_respiratory_tract_infection_flu_season_attendances$Var1, exta_upper_respiratory_tract_infection_flu_season_attendances$Var2, decreasing=FALSE),]
							nrow(exta_upper_respiratory_tract_infection_flu_season_attendances) 
								names(exta_upper_respiratory_tract_infection_flu_season_attendances) <- c("patientid", "flu_season", "n_upper_respiratory_tract_infection_observations_per_season_sept_to_apr")
									#merge
										exta_upper_respiratory_tract_infection_flu_season_attendances2 <- exta_upper_respiratory_tract_infection_flu_season_attendances %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_upper_respiratory_tract_infection_flu_season_attendances2) 
												#merge
													exta_respiratory_infection_flu_season_attendances4 <- exta_respiratory_infection_flu_season_attendances3 %>%
																										left_join(exta_upper_respiratory_tract_infection_flu_season_attendances2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances4) 
														exta_respiratory_infection_flu_season_attendances4$n_upper_respiratory_tract_infection_observations_per_season_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances4$n_upper_respiratory_tract_infection_observations_per_season_sept_to_apr)] <- 0
		
		#lower_respiratory_tract_infection
			exta_respiratory_infection_combined_slim8_lower_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim8, lower_respiratory_tract_infection==1)
					nrow(exta_respiratory_infection_combined_slim8_lower_respiratory_tract_infection) 
						exta_lower_respiratory_tract_infection_flu_season_attendances <- data.frame(table(exta_respiratory_infection_combined_slim8_lower_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim8_lower_respiratory_tract_infection$flu_season))
						exta_lower_respiratory_tract_infection_flu_season_attendances <- exta_lower_respiratory_tract_infection_flu_season_attendances[order(exta_lower_respiratory_tract_infection_flu_season_attendances$Var1, exta_lower_respiratory_tract_infection_flu_season_attendances$Var2, decreasing=FALSE),]
							nrow(exta_lower_respiratory_tract_infection_flu_season_attendances) 
								names(exta_lower_respiratory_tract_infection_flu_season_attendances) <- c("patientid", "flu_season", "n_lower_respiratory_tract_infection_observations_per_season_sept_to_apr")
									#merge
										exta_lower_respiratory_tract_infection_flu_season_attendances2 <- exta_lower_respiratory_tract_infection_flu_season_attendances %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_lower_respiratory_tract_infection_flu_season_attendances2) 
												#merge
													exta_respiratory_infection_flu_season_attendances5 <- exta_respiratory_infection_flu_season_attendances4 %>%
																										left_join(exta_lower_respiratory_tract_infection_flu_season_attendances2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances5) 
														exta_respiratory_infection_flu_season_attendances5$n_lower_respiratory_tract_infection_observations_per_season_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances5$n_lower_respiratory_tract_infection_observations_per_season_sept_to_apr)] <- 0
				
		#Leave unknowns - covered in total respiratory infection and unlikely to be a covariate
			
		#then do some episodes work
			#DON'T WANT TO REMOVE FIRST ATTENDANCES!
			#Merge up observation types if truncating? Probably should, but how?
	
	#7 DAYS OR LESS DATASET	
		#Mark out <= 7 days in dataset
			exta_respiratory_infection_combined_slim8$diff_seven_or_less <- ifelse(exta_respiratory_infection_combined_slim8$first_observation==0 & exta_respiratory_infection_combined_slim8$diff<=7, 1, 0)
				table(exta_respiratory_infection_combined_slim8$diff_seven_or_less)

						#If diff_seven_or_less==1, fill row above with contents of row where diff_seven_or_less==1 
				
	#Big faff coming...
	#lower_respiratory_tract_infection
	#Copy dates down when diff_seven_or_less==1
		exta_respiratory_infection_combined_slim9 <-  exta_respiratory_infection_combined_slim8 %>%
														mutate(obsdate2 = ifelse(diff_seven_or_less == 1, NA, obsdate)) %>%
														fill(obsdate2, .direction=c("down"))
			#can  now do an aggregate on patid and obsdate - max value
				#subset out 
					exta_respiratory_infection_combined_slim9_lrti <- subset(exta_respiratory_infection_combined_slim9, select=c("patid", "obsdate2", "lower_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim9_lrti) 
							exta_respiratory_infection_combined_slim9_lrti <- unique(exta_respiratory_infection_combined_slim9_lrti) 
								nrow(exta_respiratory_infection_combined_slim9_lrti) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim9_lrti2 <- aggregate(exta_respiratory_infection_combined_slim9_lrti$lower_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim9_lrti$patid, exta_respiratory_infection_combined_slim9_lrti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim9_lrti2) 													#	exta_respiratory_infection_combined_slim9_lrti2 <- exta_respiratory_infection_combined_slim9_lrti2[order(exta_respiratory_infection_combined_slim9_lrti2$Group.1, exta_respiratory_infection_combined_slim9_lrti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim9_lrti2) <- c("patid", "obsdate2", "lower_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim10 <- exta_respiratory_infection_combined_slim9 %>%
																										left_join(exta_respiratory_infection_combined_slim9_lrti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim10) 
															#as now merged back in, can simply remove diff_seven_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#upper_respiratory_tract_infection
				#subset out 
					exta_respiratory_infection_combined_slim10_urti <- subset(exta_respiratory_infection_combined_slim10, select=c("patid", "obsdate2", "upper_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim10_urti) 
							exta_respiratory_infection_combined_slim10_urti <- unique(exta_respiratory_infection_combined_slim10_urti) 
								nrow(exta_respiratory_infection_combined_slim10_urti) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim10_urti2 <- aggregate(exta_respiratory_infection_combined_slim10_urti$upper_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim10_urti$patid, exta_respiratory_infection_combined_slim10_urti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim10_urti2)													#	exta_respiratory_infection_combined_slim10_urti2 <- exta_respiratory_infection_combined_slim10_urti2[order(exta_respiratory_infection_combined_slim10_urti2$Group.1, exta_respiratory_infection_combined_slim10_urti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim10_urti2) <- c("patid", "obsdate2", "upper_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim11 <- exta_respiratory_infection_combined_slim10 %>%
																										left_join(exta_respiratory_infection_combined_slim10_urti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim11) 
															#as now merged back in, can simply remove diff_seven_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
			
	#influenza
				#subset out 
					exta_respiratory_infection_combined_slim12_influenza <- subset(exta_respiratory_infection_combined_slim11, select=c("patid", "obsdate2", "influenza"))
						nrow(exta_respiratory_infection_combined_slim12_influenza) 
							exta_respiratory_infection_combined_slim12_influenza <- unique(exta_respiratory_infection_combined_slim12_influenza) 
								nrow(exta_respiratory_infection_combined_slim12_influenza) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_influenza2 <- aggregate(exta_respiratory_infection_combined_slim12_influenza$influenza, by=list(exta_respiratory_infection_combined_slim12_influenza$patid, exta_respiratory_infection_combined_slim12_influenza$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_influenza2) 														
											exta_respiratory_infection_combined_slim12_influenza2 <- exta_respiratory_infection_combined_slim12_influenza2[order(exta_respiratory_infection_combined_slim12_influenza2$Group.1, exta_respiratory_infection_combined_slim12_influenza2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_influenza2) <- c("patid", "obsdate2", "influenza2")
													#merge back in 
														exta_respiratory_infection_combined_slim12 <- exta_respiratory_infection_combined_slim11 %>%
																										left_join(exta_respiratory_infection_combined_slim12_influenza2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim12) 
															#as now merged back in, can simply remove diff_seven_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#unknown_site
				#subset out 
					exta_respiratory_infection_combined_slim13_unknown_site <- subset(exta_respiratory_infection_combined_slim12, select=c("patid", "obsdate2", "unknown_site"))
						nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
							exta_respiratory_infection_combined_slim13_unknown_site <- unique(exta_respiratory_infection_combined_slim13_unknown_site) 
								nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_unknown_site2 <- aggregate(exta_respiratory_infection_combined_slim13_unknown_site$unknown_site, by=list(exta_respiratory_infection_combined_slim13_unknown_site$patid, exta_respiratory_infection_combined_slim13_unknown_site$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_unknown_site2) 													
											exta_respiratory_infection_combined_slim12_unknown_site2 <- exta_respiratory_infection_combined_slim12_unknown_site2[order(exta_respiratory_infection_combined_slim12_unknown_site2$Group.1, exta_respiratory_infection_combined_slim12_unknown_site2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_unknown_site2) <- c("patid", "obsdate2", "unknown_site2")
													#merge back in 
														exta_respiratory_infection_combined_slim13 <- exta_respiratory_infection_combined_slim12 %>%
																										left_join(exta_respiratory_infection_combined_slim12_unknown_site2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim13) 
															#as now merged back in, can simply remove diff_seven_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
		
	#rowSums
		exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2 <- rowSums(exta_respiratory_infection_combined_slim13[,c(15:18)])
			exta_respiratory_infection_combined_slim13$total_respiratory_infection2 <- ifelse(exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2>0, 1, 0)						
			
	#Now remove diff_seven_or_less rows
		exta_respiratory_infection_combined_slim_final <- subset(exta_respiratory_infection_combined_slim13, diff_seven_or_less==0)
			nrow(exta_respiratory_infection_combined_slim_final) 
			
	#Then merge into the above... phew		
		#influenza
				exta_respiratory_infection_combined_slim_final_7dless_influenza <- subset(exta_respiratory_infection_combined_slim_final, influenza2==1)
					nrow(exta_respiratory_infection_combined_slim_final_7dless_influenza) 
						exta_influenza_flu_season_attendances_7dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_7dless_influenza$patid, exta_respiratory_infection_combined_slim_final_7dless_influenza$flu_season))
						exta_influenza_flu_season_attendances_7dless <- exta_influenza_flu_season_attendances_7dless[order(exta_influenza_flu_season_attendances_7dless$Var1, exta_influenza_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
							nrow(exta_influenza_flu_season_attendances_7dless) 
								names(exta_influenza_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_influenza_observations_per_season_7days_less_concatenated_sept_to_apr")
									#merge
										exta_influenza_flu_season_attendances_7dless2 <- exta_influenza_flu_season_attendances_7dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_influenza_flu_season_attendances_7dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances6 <- exta_respiratory_infection_flu_season_attendances5 %>%
																										left_join(exta_influenza_flu_season_attendances_7dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances6) 
														exta_respiratory_infection_flu_season_attendances6$n_influenza_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances6$n_influenza_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
		
			#upper_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_7dless_upper_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, upper_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_7dless_upper_respiratory_tract_infection) #754141
						exta_upper_respiratory_tract_infection_flu_season_attendances_7dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_7dless_upper_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_7dless_upper_respiratory_tract_infection$flu_season))
						exta_upper_respiratory_tract_infection_flu_season_attendances_7dless <- exta_upper_respiratory_tract_infection_flu_season_attendances_7dless[order(exta_upper_respiratory_tract_infection_flu_season_attendances_7dless$Var1, exta_upper_respiratory_tract_infection_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
							nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_7dless) 
								names(exta_upper_respiratory_tract_infection_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_upper_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr")
									#merge
										exta_upper_respiratory_tract_infection_flu_season_attendances_7dless2 <- exta_upper_respiratory_tract_infection_flu_season_attendances_7dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_7dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances7 <- exta_respiratory_infection_flu_season_attendances6 %>%
																										left_join(exta_upper_respiratory_tract_infection_flu_season_attendances_7dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances7) 
														exta_respiratory_infection_flu_season_attendances7$n_upper_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances7$n_upper_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
					
			#lower_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_7dless_lower_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, lower_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_7dless_lower_respiratory_tract_infection) 
						exta_lower_respiratory_tract_infection_flu_season_attendances_7dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_7dless_lower_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_7dless_lower_respiratory_tract_infection$flu_season))
						exta_lower_respiratory_tract_infection_flu_season_attendances_7dless <- exta_lower_respiratory_tract_infection_flu_season_attendances_7dless[order(exta_lower_respiratory_tract_infection_flu_season_attendances_7dless$Var1, exta_lower_respiratory_tract_infection_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
							nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_7dless) 
								names(exta_lower_respiratory_tract_infection_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_lower_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr")
									#merge
										exta_lower_respiratory_tract_infection_flu_season_attendances_7dless2 <- exta_lower_respiratory_tract_infection_flu_season_attendances_7dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_7dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances8 <- exta_respiratory_infection_flu_season_attendances7 %>%
																										left_join(exta_lower_respiratory_tract_infection_flu_season_attendances_7dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances8) 
														exta_respiratory_infection_flu_season_attendances8$n_lower_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances8$n_lower_respiratory_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
					
			#Total					
			exta_respiratory_infection_flu_season_attendances_7dless <- data.frame(table(exta_respiratory_infection_combined_slim_final$patid, exta_respiratory_infection_combined_slim_final$flu_season))
				exta_respiratory_infection_flu_season_attendances_7dless <- exta_respiratory_infection_flu_season_attendances_7dless[order(exta_respiratory_infection_flu_season_attendances_7dless$Var1, exta_respiratory_infection_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
					nrow(exta_respiratory_infection_flu_season_attendances_7dless) 
						names(exta_respiratory_infection_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_respiratory_infection_observations_per_season_7days_less_concatenated_sept_to_apr")
							#merge
								exta_respiratory_infection_flu_season_attendances9 <- exta_respiratory_infection_flu_season_attendances8 %>%
																										left_join(exta_respiratory_infection_flu_season_attendances_7dless, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances9) 
														exta_respiratory_infection_flu_season_attendances9$n_respiratory_infection_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances8$n_respiratory_infection_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
									
	#14 DAYS OR LESS DATASET	
		#Mark out <= 14 days in dataset
			exta_respiratory_infection_combined_slim8$diff_fourteen_or_less <- ifelse(exta_respiratory_infection_combined_slim8$first_observation==0 & exta_respiratory_infection_combined_slim8$diff<=14, 1, 0)
				table(exta_respiratory_infection_combined_slim8$diff_fourteen_or_less)

						#If diff_fourteen_or_less==1, fill row above with contents of row where diff_fourteen_or_less==1 
				
	#Big faff coming...
	#lower_respiratory_tract_infection
	#Copy dates down when diff_fourteen_or_less==1
		exta_respiratory_infection_combined_slim9 <-  exta_respiratory_infection_combined_slim8 %>%
														mutate(obsdate2 = ifelse(diff_fourteen_or_less == 1, NA, obsdate)) %>%
														fill(obsdate2, .direction=c("down"))
			#can  now do an aggregate on patid and obsdate - max value
				#subset out 
					exta_respiratory_infection_combined_slim9_lrti <- subset(exta_respiratory_infection_combined_slim9, select=c("patid", "obsdate2", "lower_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim9_lrti) 
							exta_respiratory_infection_combined_slim9_lrti <- unique(exta_respiratory_infection_combined_slim9_lrti) 
								nrow(exta_respiratory_infection_combined_slim9_lrti)
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim9_lrti2 <- aggregate(exta_respiratory_infection_combined_slim9_lrti$lower_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim9_lrti$patid, exta_respiratory_infection_combined_slim9_lrti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim9_lrti2)													#	exta_respiratory_infection_combined_slim9_lrti2 <- exta_respiratory_infection_combined_slim9_lrti2[order(exta_respiratory_infection_combined_slim9_lrti2$Group.1, exta_respiratory_infection_combined_slim9_lrti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim9_lrti2) <- c("patid", "obsdate2", "lower_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim10 <- exta_respiratory_infection_combined_slim9 %>%
																										left_join(exta_respiratory_infection_combined_slim9_lrti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim10) 
															#as now merged back in, can simply remove diff_fourteen_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#upper_respiratory_tract_infection
				#subset out 
					exta_respiratory_infection_combined_slim10_urti <- subset(exta_respiratory_infection_combined_slim10, select=c("patid", "obsdate2", "upper_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim10_urti) 
							exta_respiratory_infection_combined_slim10_urti <- unique(exta_respiratory_infection_combined_slim10_urti) 
								nrow(exta_respiratory_infection_combined_slim10_urti) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim10_urti2 <- aggregate(exta_respiratory_infection_combined_slim10_urti$upper_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim10_urti$patid, exta_respiratory_infection_combined_slim10_urti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim10_urti2) 														# exta_respiratory_infection_combined_slim10_urti2 <- exta_respiratory_infection_combined_slim10_urti2[order(exta_respiratory_infection_combined_slim10_urti2$Group.1, exta_respiratory_infection_combined_slim10_urti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim10_urti2) <- c("patid", "obsdate2", "upper_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim11 <- exta_respiratory_infection_combined_slim10 %>%
																										left_join(exta_respiratory_infection_combined_slim10_urti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim11) 
															#as now merged back in, can simply remove diff_fourteen_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
			
	#influenza
				#subset out 
					exta_respiratory_infection_combined_slim12_influenza <- subset(exta_respiratory_infection_combined_slim11, select=c("patid", "obsdate2", "influenza"))
						nrow(exta_respiratory_infection_combined_slim12_influenza) 
							exta_respiratory_infection_combined_slim12_influenza <- unique(exta_respiratory_infection_combined_slim12_influenza) 
								nrow(exta_respiratory_infection_combined_slim12_influenza) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_influenza2 <- aggregate(exta_respiratory_infection_combined_slim12_influenza$influenza, by=list(exta_respiratory_infection_combined_slim12_influenza$patid, exta_respiratory_infection_combined_slim12_influenza$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_influenza2) 														
											exta_respiratory_infection_combined_slim12_influenza2 <- exta_respiratory_infection_combined_slim12_influenza2[order(exta_respiratory_infection_combined_slim12_influenza2$Group.1, exta_respiratory_infection_combined_slim12_influenza2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_influenza2) <- c("patid", "obsdate2", "influenza2")
													#merge back in 
														exta_respiratory_infection_combined_slim12 <- exta_respiratory_infection_combined_slim11 %>%
																										left_join(exta_respiratory_infection_combined_slim12_influenza2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim12) 
															#as now merged back in, can simply remove diff_fourteen_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#unknown_site
				#subset out 
					exta_respiratory_infection_combined_slim13_unknown_site <- subset(exta_respiratory_infection_combined_slim12, select=c("patid", "obsdate2", "unknown_site"))
						nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
							exta_respiratory_infection_combined_slim13_unknown_site <- unique(exta_respiratory_infection_combined_slim13_unknown_site) 
								nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_unknown_site2 <- aggregate(exta_respiratory_infection_combined_slim13_unknown_site$unknown_site, by=list(exta_respiratory_infection_combined_slim13_unknown_site$patid, exta_respiratory_infection_combined_slim13_unknown_site$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_unknown_site2) 														
											exta_respiratory_infection_combined_slim12_unknown_site2 <- exta_respiratory_infection_combined_slim12_unknown_site2[order(exta_respiratory_infection_combined_slim12_unknown_site2$Group.1, exta_respiratory_infection_combined_slim12_unknown_site2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_unknown_site2) <- c("patid", "obsdate2", "unknown_site2")
													#merge back in 
														exta_respiratory_infection_combined_slim13 <- exta_respiratory_infection_combined_slim12 %>%
																										left_join(exta_respiratory_infection_combined_slim12_unknown_site2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim13) 
															#as now merged back in, can simply remove diff_fourteen_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
		
	#rowSums
		exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2 <- rowSums(exta_respiratory_infection_combined_slim13[,c(16:19)])
			exta_respiratory_infection_combined_slim13$total_respiratory_infection2 <- ifelse(exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2>0, 1, 0)						
			
	#Now remove diff_fourteen_or_less rows
		exta_respiratory_infection_combined_slim_final <- subset(exta_respiratory_infection_combined_slim13, diff_fourteen_or_less==0)
			nrow(exta_respiratory_infection_combined_slim_final)
			
	#Then merge into the above... phew		
		#influenza
				exta_respiratory_infection_combined_slim_final_14dless_influenza <- subset(exta_respiratory_infection_combined_slim_final, influenza2==1)
					nrow(exta_respiratory_infection_combined_slim_final_14dless_influenza) 
						exta_influenza_flu_season_attendances_14dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_14dless_influenza$patid, exta_respiratory_infection_combined_slim_final_14dless_influenza$flu_season))
						exta_influenza_flu_season_attendances_14dless <- exta_influenza_flu_season_attendances_14dless[order(exta_influenza_flu_season_attendances_14dless$Var1, exta_influenza_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
							nrow(exta_influenza_flu_season_attendances_14dless) 
								names(exta_influenza_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_influenza_observations_per_season_14days_less_concatenated_sept_to_apr")
									#merge
										exta_influenza_flu_season_attendances_14dless2 <- exta_influenza_flu_season_attendances_14dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_influenza_flu_season_attendances_14dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances10 <- exta_respiratory_infection_flu_season_attendances9 %>%
																										left_join(exta_influenza_flu_season_attendances_14dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances10) 
														exta_respiratory_infection_flu_season_attendances10$n_influenza_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances10$n_influenza_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
		
			#upper_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_14dless_upper_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, upper_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_14dless_upper_respiratory_tract_infection) 
						exta_upper_respiratory_tract_infection_flu_season_attendances_14dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_14dless_upper_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_14dless_upper_respiratory_tract_infection$flu_season))
						exta_upper_respiratory_tract_infection_flu_season_attendances_14dless <- exta_upper_respiratory_tract_infection_flu_season_attendances_14dless[order(exta_upper_respiratory_tract_infection_flu_season_attendances_14dless$Var1, exta_upper_respiratory_tract_infection_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
							nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_14dless) 
								names(exta_upper_respiratory_tract_infection_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_upper_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr")
									#merge
										exta_upper_respiratory_tract_infection_flu_season_attendances_14dless2 <- exta_upper_respiratory_tract_infection_flu_season_attendances_14dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_14dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances11 <- exta_respiratory_infection_flu_season_attendances10 %>%
																										left_join(exta_upper_respiratory_tract_infection_flu_season_attendances_14dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances11) 
														exta_respiratory_infection_flu_season_attendances11$n_upper_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances11$n_upper_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
					
			#lower_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_14dless_lower_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, lower_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_14dless_lower_respiratory_tract_infection) 
						exta_lower_respiratory_tract_infection_flu_season_attendances_14dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_14dless_lower_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_14dless_lower_respiratory_tract_infection$flu_season))
						exta_lower_respiratory_tract_infection_flu_season_attendances_14dless <- exta_lower_respiratory_tract_infection_flu_season_attendances_14dless[order(exta_lower_respiratory_tract_infection_flu_season_attendances_14dless$Var1, exta_lower_respiratory_tract_infection_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
							nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_14dless) 
								names(exta_lower_respiratory_tract_infection_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_lower_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr")
									#merge
										exta_lower_respiratory_tract_infection_flu_season_attendances_14dless2 <- exta_lower_respiratory_tract_infection_flu_season_attendances_14dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_14dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances12 <- exta_respiratory_infection_flu_season_attendances11 %>%
																										left_join(exta_lower_respiratory_tract_infection_flu_season_attendances_14dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances12) 
														exta_respiratory_infection_flu_season_attendances12$n_lower_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances12$n_lower_respiratory_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
					
			#Total					
			exta_respiratory_infection_flu_season_attendances_14dless <- data.frame(table(exta_respiratory_infection_combined_slim_final$patid, exta_respiratory_infection_combined_slim_final$flu_season))
				exta_respiratory_infection_flu_season_attendances_14dless <- exta_respiratory_infection_flu_season_attendances_14dless[order(exta_respiratory_infection_flu_season_attendances_14dless$Var1, exta_respiratory_infection_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
					nrow(exta_respiratory_infection_flu_season_attendances_14dless) 
						names(exta_respiratory_infection_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_respiratory_infection_observations_per_season_14days_less_concatenated_sept_to_apr")
							#merge
								exta_respiratory_infection_flu_season_attendances13 <- exta_respiratory_infection_flu_season_attendances12 %>%
																										left_join(exta_respiratory_infection_flu_season_attendances_14dless, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances13) 
														exta_respiratory_infection_flu_season_attendances13$n_respiratory_infection_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances13$n_respiratory_infection_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
							
	#28 DAYS OR LESS DATASET	
		#Mark out <= 28 days in dataset
			exta_respiratory_infection_combined_slim8$diff_28_or_less <- ifelse(exta_respiratory_infection_combined_slim8$first_observation==0 & exta_respiratory_infection_combined_slim8$diff<=28, 1, 0)
				table(exta_respiratory_infection_combined_slim8$diff_28_or_less)

						#If diff_28_or_less==1, fill row above with contents of row where diff_28_or_less==1 
				
	#Big faff coming...
	#lower_respiratory_tract_infection
	#Copy dates down when diff_28_or_less==1
		exta_respiratory_infection_combined_slim9 <-  exta_respiratory_infection_combined_slim8 %>%
														mutate(obsdate2 = ifelse(diff_28_or_less == 1, NA, obsdate)) %>%
														fill(obsdate2, .direction=c("down"))
			#can  now do an aggregate on patid and obsdate - max value
				#subset out 
					exta_respiratory_infection_combined_slim9_lrti <- subset(exta_respiratory_infection_combined_slim9, select=c("patid", "obsdate2", "lower_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim9_lrti) 
							exta_respiratory_infection_combined_slim9_lrti <- unique(exta_respiratory_infection_combined_slim9_lrti) 
								nrow(exta_respiratory_infection_combined_slim9_lrti) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim9_lrti2 <- aggregate(exta_respiratory_infection_combined_slim9_lrti$lower_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim9_lrti$patid, exta_respiratory_infection_combined_slim9_lrti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim9_lrti2)														# exta_respiratory_infection_combined_slim9_lrti2 <- exta_respiratory_infection_combined_slim9_lrti2[order(exta_respiratory_infection_combined_slim9_lrti2$Group.1, exta_respiratory_infection_combined_slim9_lrti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim9_lrti2) <- c("patid", "obsdate2", "lower_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim10 <- exta_respiratory_infection_combined_slim9 %>%
																										left_join(exta_respiratory_infection_combined_slim9_lrti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim10) 
															#as now merged back in, can simply remove diff_28_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#upper_respiratory_tract_infection
				#subset out 
					exta_respiratory_infection_combined_slim10_urti <- subset(exta_respiratory_infection_combined_slim10, select=c("patid", "obsdate2", "upper_respiratory_tract_infection"))
						nrow(exta_respiratory_infection_combined_slim10_urti) 
							exta_respiratory_infection_combined_slim10_urti <- unique(exta_respiratory_infection_combined_slim10_urti) 
								nrow(exta_respiratory_infection_combined_slim10_urti) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim10_urti2 <- aggregate(exta_respiratory_infection_combined_slim10_urti$upper_respiratory_tract_infection, by=list(exta_respiratory_infection_combined_slim10_urti$patid, exta_respiratory_infection_combined_slim10_urti$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim10_urti2)											#	exta_respiratory_infection_combined_slim10_urti2 <- exta_respiratory_infection_combined_slim10_urti2[order(exta_respiratory_infection_combined_slim10_urti2$Group.1, exta_respiratory_infection_combined_slim10_urti2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim10_urti2) <- c("patid", "obsdate2", "upper_respiratory_tract_infection2")
													#merge back in 
														exta_respiratory_infection_combined_slim11 <- exta_respiratory_infection_combined_slim10 %>%
																										left_join(exta_respiratory_infection_combined_slim10_urti2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim11) 
															#as now merged back in, can simply remove diff_28_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
			
	#influenza
				#subset out 
					exta_respiratory_infection_combined_slim12_influenza <- subset(exta_respiratory_infection_combined_slim11, select=c("patid", "obsdate2", "influenza"))
						nrow(exta_respiratory_infection_combined_slim12_influenza) 
							exta_respiratory_infection_combined_slim12_influenza <- unique(exta_respiratory_infection_combined_slim12_influenza) 
								nrow(exta_respiratory_infection_combined_slim12_influenza) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_influenza2 <- aggregate(exta_respiratory_infection_combined_slim12_influenza$influenza, by=list(exta_respiratory_infection_combined_slim12_influenza$patid, exta_respiratory_infection_combined_slim12_influenza$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_influenza2)														
											exta_respiratory_infection_combined_slim12_influenza2 <- exta_respiratory_infection_combined_slim12_influenza2[order(exta_respiratory_infection_combined_slim12_influenza2$Group.1, exta_respiratory_infection_combined_slim12_influenza2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_influenza2) <- c("patid", "obsdate2", "influenza2")
													#merge back in 
														exta_respiratory_infection_combined_slim12 <- exta_respiratory_infection_combined_slim11 %>%
																										left_join(exta_respiratory_infection_combined_slim12_influenza2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim12) 
															#as now merged back in, can simply remove diff_28_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
																			
	#unknown_site
				#subset out 
					exta_respiratory_infection_combined_slim13_unknown_site <- subset(exta_respiratory_infection_combined_slim12, select=c("patid", "obsdate2", "unknown_site"))
						nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
							exta_respiratory_infection_combined_slim13_unknown_site <- unique(exta_respiratory_infection_combined_slim13_unknown_site) 
								nrow(exta_respiratory_infection_combined_slim13_unknown_site) 
									#remaining values should now only be the ones with mismatches
										exta_respiratory_infection_combined_slim12_unknown_site2 <- aggregate(exta_respiratory_infection_combined_slim13_unknown_site$unknown_site, by=list(exta_respiratory_infection_combined_slim13_unknown_site$patid, exta_respiratory_infection_combined_slim13_unknown_site$obsdate2), FUN=max)
											nrow(exta_respiratory_infection_combined_slim12_unknown_site2) 														
											exta_respiratory_infection_combined_slim12_unknown_site2 <- exta_respiratory_infection_combined_slim12_unknown_site2[order(exta_respiratory_infection_combined_slim12_unknown_site2$Group.1, exta_respiratory_infection_combined_slim12_unknown_site2$Group.2, decreasing=FALSE),]
												names(exta_respiratory_infection_combined_slim12_unknown_site2) <- c("patid", "obsdate2", "unknown_site2")
													#merge back in 
														exta_respiratory_infection_combined_slim13 <- exta_respiratory_infection_combined_slim12 %>%
																										left_join(exta_respiratory_infection_combined_slim12_unknown_site2, by=c("patid", "obsdate2"))
															nrow(exta_respiratory_infection_combined_slim13) 
															#as now merged back in, can simply remove diff_28_or_less rows
															#BUT do the above for all first, recalculate total respiratory infection and THEN remove
		
	#rowSums
		exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2 <- rowSums(exta_respiratory_infection_combined_slim13[,c(17:20)])
			exta_respiratory_infection_combined_slim13$total_respiratory_infection2 <- ifelse(exta_respiratory_infection_combined_slim13$total_respiratory_infection_site_count2>0, 1, 0)						
			
	#Now remove diff_28_or_less rows
		exta_respiratory_infection_combined_slim_final <- subset(exta_respiratory_infection_combined_slim13, diff_28_or_less==0)
			nrow(exta_respiratory_infection_combined_slim_final) 
			
	#Then merge into the above... phew		
		#influenza
				exta_respiratory_infection_combined_slim_final_28dless_influenza <- subset(exta_respiratory_infection_combined_slim_final, influenza2==1)
					nrow(exta_respiratory_infection_combined_slim_final_28dless_influenza) 
						exta_influenza_flu_season_attendances_28dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_28dless_influenza$patid, exta_respiratory_infection_combined_slim_final_28dless_influenza$flu_season))
						exta_influenza_flu_season_attendances_28dless <- exta_influenza_flu_season_attendances_28dless[order(exta_influenza_flu_season_attendances_28dless$Var1, exta_influenza_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
							nrow(exta_influenza_flu_season_attendances_28dless) 
								names(exta_influenza_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_influenza_observations_per_season_28days_less_concatenated_sept_to_apr")
									#merge
										exta_influenza_flu_season_attendances_28dless2 <- exta_influenza_flu_season_attendances_28dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_influenza_flu_season_attendances_28dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances14 <- exta_respiratory_infection_flu_season_attendances13 %>%
																										left_join(exta_influenza_flu_season_attendances_28dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances14) 
														exta_respiratory_infection_flu_season_attendances14$n_influenza_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances14$n_influenza_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
		
			#upper_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_28dless_upper_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, upper_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_28dless_upper_respiratory_tract_infection) 
						exta_upper_respiratory_tract_infection_flu_season_attendances_28dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_28dless_upper_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_28dless_upper_respiratory_tract_infection$flu_season))
						exta_upper_respiratory_tract_infection_flu_season_attendances_28dless <- exta_upper_respiratory_tract_infection_flu_season_attendances_28dless[order(exta_upper_respiratory_tract_infection_flu_season_attendances_28dless$Var1, exta_upper_respiratory_tract_infection_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
							nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_28dless) 
								names(exta_upper_respiratory_tract_infection_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_upper_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr")
									#merge
										exta_upper_respiratory_tract_infection_flu_season_attendances_28dless2 <- exta_upper_respiratory_tract_infection_flu_season_attendances_28dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_upper_respiratory_tract_infection_flu_season_attendances_28dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances15 <- exta_respiratory_infection_flu_season_attendances14 %>%
																										left_join(exta_upper_respiratory_tract_infection_flu_season_attendances_28dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances15) 
														exta_respiratory_infection_flu_season_attendances15$n_upper_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances15$n_upper_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
					
			#lower_respiratory_tract_infection
				exta_respiratory_infection_combined_slim_final_28dless_lower_respiratory_tract_infection <- subset(exta_respiratory_infection_combined_slim_final, lower_respiratory_tract_infection2==1)
					nrow(exta_respiratory_infection_combined_slim_final_28dless_lower_respiratory_tract_infection) 
						exta_lower_respiratory_tract_infection_flu_season_attendances_28dless <- data.frame(table(exta_respiratory_infection_combined_slim_final_28dless_lower_respiratory_tract_infection$patid, exta_respiratory_infection_combined_slim_final_28dless_lower_respiratory_tract_infection$flu_season))
						exta_lower_respiratory_tract_infection_flu_season_attendances_28dless <- exta_lower_respiratory_tract_infection_flu_season_attendances_28dless[order(exta_lower_respiratory_tract_infection_flu_season_attendances_28dless$Var1, exta_lower_respiratory_tract_infection_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
							nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_28dless) 
								names(exta_lower_respiratory_tract_infection_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_lower_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr")
									#merge
										exta_lower_respiratory_tract_infection_flu_season_attendances_28dless2 <- exta_lower_respiratory_tract_infection_flu_season_attendances_28dless %>%
																								inner_join(flu_season_tab, by="flu_season")
											nrow(exta_lower_respiratory_tract_infection_flu_season_attendances_28dless2) 
												#merge
													exta_respiratory_infection_flu_season_attendances16 <- exta_respiratory_infection_flu_season_attendances15 %>%
																										left_join(exta_lower_respiratory_tract_infection_flu_season_attendances_28dless2, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances16) 
														exta_respiratory_infection_flu_season_attendances16$n_lower_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances16$n_lower_respiratory_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
					
			#Total					
			exta_respiratory_infection_flu_season_attendances_28dless <- data.frame(table(exta_respiratory_infection_combined_slim_final$patid, exta_respiratory_infection_combined_slim_final$flu_season))
				exta_respiratory_infection_flu_season_attendances_28dless <- exta_respiratory_infection_flu_season_attendances_28dless[order(exta_respiratory_infection_flu_season_attendances_28dless$Var1, exta_respiratory_infection_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
					nrow(exta_respiratory_infection_flu_season_attendances_28dless) 
						names(exta_respiratory_infection_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_respiratory_infection_observations_per_season_28days_less_concatenated_sept_to_apr")
							#merge
								exta_respiratory_infection_flu_season_attendances17 <- exta_respiratory_infection_flu_season_attendances16 %>%
																										left_join(exta_respiratory_infection_flu_season_attendances_28dless, by=c("patientid", "flu_season"))
													nrow(exta_respiratory_infection_flu_season_attendances17) 
														exta_respiratory_infection_flu_season_attendances17$n_respiratory_infection_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_respiratory_infection_flu_season_attendances17$n_respiratory_infection_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
					
	#Leave unknowns - covered in total respiratory infection and unlikely to be a covariate
	
	#clean up
		rm(exta_respiratory_infection_flu_season_attendances2)
		rm(exta_respiratory_infection_flu_season_attendances3)
		rm(exta_respiratory_infection_flu_season_attendances4)
		rm(exta_respiratory_infection_flu_season_attendances5)
		rm(exta_respiratory_infection_flu_season_attendances6)
		rm(exta_respiratory_infection_flu_season_attendances7)
		rm(exta_respiratory_infection_flu_season_attendances8)
		rm(exta_respiratory_infection_flu_season_attendances9)
		rm(exta_respiratory_infection_flu_season_attendances10)
		rm(exta_respiratory_infection_flu_season_attendances11)
		rm(exta_respiratory_infection_flu_season_attendances12)
		rm(exta_respiratory_infection_flu_season_attendances13)
		rm(exta_respiratory_infection_flu_season_attendances14)
		rm(exta_respiratory_infection_flu_season_attendances15)
		rm(exta_respiratory_infection_flu_season_attendances16)
		rm(exta_respiratory_infection_combined_slim2)
		rm(exta_respiratory_infection_combined_slim3)
		rm(exta_respiratory_infection_combined_slim4)
		rm(exta_respiratory_infection_combined_slim5)
		rm(exta_respiratory_infection_combined_slim6)
		rm(exta_respiratory_infection_combined_slim7)
		rm(exta_respiratory_infection_combined_slim8)
		rm(exta_respiratory_infection_combined_slim9)
		rm(exta_respiratory_infection_combined_slim10)
		rm(exta_respiratory_infection_combined_slim11)
		rm(exta_respiratory_infection_combined_slim12)
		rm(exta_respiratory_infection_combined_slim13)
		rm(exta_influenza_flu_season_attendances)
		rm(exta_influenza_flu_season_attendances2)
		rm(exta_influenza_flu_season_attendances_14dless)
		rm(exta_influenza_flu_season_attendances_14dless2)
		rm(exta_influenza_flu_season_attendances_7dless)
		rm(exta_influenza_flu_season_attendances_7dless2)
		rm(exta_influenza_flu_season_attendances_28dless)
		rm(exta_influenza_flu_season_attendances_28dless2)
		rm(exta_respiratory_infection_combined_slim)
		rm(exta_respiratory_infection_combined_slim_final)
			gc()
			#more, but clean enough		
			#Done		
		
#UTIs - this will be much more simple
	exta_urinary_tract_infection_combined_slim2 <- subset(exta_urinary_tract_infection_combined_slim, select=c("patid", "obsdate"))
			exta_urinary_tract_infection_combined_slim2 <- unique(exta_urinary_tract_infection_combined_slim2)
				nrow(exta_urinary_tract_infection_combined_slim2) 
						
	#re-order
		exta_urinary_tract_infection_combined_slim3 <- exta_urinary_tract_infection_combined_slim2[order(exta_urinary_tract_infection_combined_slim2$patid, exta_urinary_tract_infection_combined_slim2$obsdate),]
			nrow(exta_urinary_tract_infection_combined_slim3) 

	#day difference between observations
	exta_urinary_tract_infection_combined_slim4 <- exta_urinary_tract_infection_combined_slim3	
	exta_urinary_tract_infection_combined_slim4$obsdate2 <- as.numeric(exta_urinary_tract_infection_combined_slim4$obsdate)
	exta_urinary_tract_infection_combined_slim4$diff <- unlist(tapply(exta_urinary_tract_infection_combined_slim4$obsdate2,exta_urinary_tract_infection_combined_slim4$patid, function(x) c(NA,diff(x))))
		exta_urinary_tract_infection_combined_slim4$obsdate2 <- NULL										
				exta_urinary_tract_infection_combined_slim4$diff <- ifelse(is.na(exta_urinary_tract_infection_combined_slim4$diff), 0, exta_urinary_tract_infection_combined_slim4$diff)					
				exta_urinary_tract_infection_combined_slim4$diff <- as.numeric(exta_urinary_tract_infection_combined_slim4$diff)
				summ_se_tab_full(exta_urinary_tract_infection_combined_slim4$diff)
		
		#Select out first observations per patient and remove (defaults to 0 days)
			exta_urinary_tract_infection_combined_slim4 <- data.table(exta_urinary_tract_infection_combined_slim4)			
			exta_urinary_tract_infection_combined_slim5 <- exta_urinary_tract_infection_combined_slim4[,myorder :=1:.N, by= .(patid)]
				exta_urinary_tract_infection_combined_slim5$first_observation <- ifelse(exta_urinary_tract_infection_combined_slim5$myorder==1, 1, 0)
			
		#Check above without first observations
			exta_urinary_tract_infection_combined_slim_no_first <- subset(exta_urinary_tract_infection_combined_slim5, first_observation==0)
				nrow(exta_urinary_tract_infection_combined_slim_no_first) 
					summ_se_tab_full(exta_urinary_tract_infection_combined_slim_no_first$diff) 
			
		#Flu season
		exta_urinary_tract_infection_combined_slim5$obsdate <- as.Date(exta_urinary_tract_infection_combined_slim5$obsdate)
		exta_urinary_tract_infection_combined_slim5$obsdate_year <- format(exta_urinary_tract_infection_combined_slim5$obsdate, "%Y")
			exta_urinary_tract_infection_combined_slim5$obsdate_season_split <- strftime(exta_urinary_tract_infection_combined_slim5$obsdate, format="2012-%m-%d")
				exta_urinary_tract_infection_combined_slim5$obsdate_new_season <- ifelse(exta_urinary_tract_infection_combined_slim5$obsdate_season_split<="2012-05-31", as.numeric(exta_urinary_tract_infection_combined_slim5$obsdate_year)-1, as.numeric(exta_urinary_tract_infection_combined_slim5$obsdate_year))
					exta_urinary_tract_infection_combined_slim5$flu_season <- paste(exta_urinary_tract_infection_combined_slim5$obsdate_new_season, "season", sep="_")
							#remove columns
							exta_urinary_tract_infection_combined_slim5$obsdate_year <- NULL
							exta_urinary_tract_infection_combined_slim5$obsdate_season_split <- NULL
							exta_urinary_tract_infection_combined_slim5$obsdate_new_season <- NULL
	
		#Then calculate n attendances per season in total
			exta_urinary_tract_infection_flu_season_attendances <- data.frame(table(exta_urinary_tract_infection_combined_slim5$patid, exta_urinary_tract_infection_combined_slim5$flu_season))
				exta_urinary_tract_infection_flu_season_attendances <- exta_urinary_tract_infection_flu_season_attendances[order(exta_urinary_tract_infection_flu_season_attendances$Var1, exta_urinary_tract_infection_flu_season_attendances$Var2, decreasing=FALSE),]
					nrow(exta_urinary_tract_infection_flu_season_attendances) 
						names(exta_urinary_tract_infection_flu_season_attendances) <- c("patientid", "flu_season", "n_urinary_tract_infection_observations_per_season")
		#Select relevant flu seasons
			flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season"))
		
		#merge
		exta_urinary_tract_infection_flu_season_attendances2 <- exta_urinary_tract_infection_flu_season_attendances %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(exta_urinary_tract_infection_flu_season_attendances2) 

#episodes
	#7 DAYS OR LESS DATASET	
		#Mark out <= 7 days in dataset
			exta_urinary_tract_infection_combined_slim5$diff_seven_or_less <- ifelse(exta_urinary_tract_infection_combined_slim5$first_observation==0 & exta_urinary_tract_infection_combined_slim5$diff<=7, 1, 0)
				table(exta_urinary_tract_infection_combined_slim5$diff_seven_or_less)

						#If diff_seven_or_less==1, fill row above with contents of row where diff_seven_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_urinary_tract_infection_combined_slim_final <- subset(exta_urinary_tract_infection_combined_slim5, diff_seven_or_less==0)
			nrow(exta_urinary_tract_infection_combined_slim_final) 
			
	#Then merge into the above		
	exta_urinary_tract_infection_flu_season_attendances_7dless <- data.frame(table(exta_urinary_tract_infection_combined_slim_final$patid, exta_urinary_tract_infection_combined_slim_final$flu_season))			
		exta_urinary_tract_infection_flu_season_attendances_7dless <- exta_urinary_tract_infection_flu_season_attendances_7dless[order(exta_urinary_tract_infection_flu_season_attendances_7dless$Var1, exta_urinary_tract_infection_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
			nrow(exta_urinary_tract_infection_flu_season_attendances_7dless) 
				names(exta_urinary_tract_infection_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_urinary_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr")
					#merge
					exta_urinary_tract_infection_flu_season_attendances_7dless2 <- exta_urinary_tract_infection_flu_season_attendances_7dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_urinary_tract_infection_flu_season_attendances_7dless2) 
							#merge
							exta_urinary_tract_infection_flu_season_attendances3 <- exta_urinary_tract_infection_flu_season_attendances2 %>%
																						left_join(exta_urinary_tract_infection_flu_season_attendances_7dless2, by=c("patientid", "flu_season"))
								nrow(exta_urinary_tract_infection_flu_season_attendances3) 
									exta_urinary_tract_infection_flu_season_attendances3$n_urinary_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_urinary_tract_infection_flu_season_attendances3$n_urinary_tract_infection_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
		
	#14 DAYS OR LESS DATASET	
		#Mark out <= 14 days in dataset
			exta_urinary_tract_infection_combined_slim5$diff_fourteen_or_less <- ifelse(exta_urinary_tract_infection_combined_slim5$first_observation==0 & exta_urinary_tract_infection_combined_slim5$diff<=14, 1, 0)
				table(exta_urinary_tract_infection_combined_slim5$diff_fourteen_or_less)

						#If diff_fourteen_or_less==1, fill row above with contents of row where diff_fourteen_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_urinary_tract_infection_combined_slim_final <- subset(exta_urinary_tract_infection_combined_slim5, diff_fourteen_or_less==0)
			nrow(exta_urinary_tract_infection_combined_slim_final) 
			
	#Then merge into the above		
	exta_urinary_tract_infection_flu_season_attendances_14dless <- data.frame(table(exta_urinary_tract_infection_combined_slim_final$patid, exta_urinary_tract_infection_combined_slim_final$flu_season))			
		exta_urinary_tract_infection_flu_season_attendances_14dless <- exta_urinary_tract_infection_flu_season_attendances_14dless[order(exta_urinary_tract_infection_flu_season_attendances_14dless$Var1, exta_urinary_tract_infection_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
			nrow(exta_urinary_tract_infection_flu_season_attendances_14dless) 
				names(exta_urinary_tract_infection_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_urinary_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr")
					#merge
					exta_urinary_tract_infection_flu_season_attendances_14dless2 <- exta_urinary_tract_infection_flu_season_attendances_14dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_urinary_tract_infection_flu_season_attendances_14dless2) 
							#merge
							exta_urinary_tract_infection_flu_season_attendances4 <- exta_urinary_tract_infection_flu_season_attendances3 %>%
																						left_join(exta_urinary_tract_infection_flu_season_attendances_14dless2, by=c("patientid", "flu_season"))
								nrow(exta_urinary_tract_infection_flu_season_attendances4) 
									exta_urinary_tract_infection_flu_season_attendances4$n_urinary_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_urinary_tract_infection_flu_season_attendances4$n_urinary_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
							
	#28 DAYS OR LESS DATASET	
		#Mark out <= 28 days in dataset
			exta_urinary_tract_infection_combined_slim5$diff_28_or_less <- ifelse(exta_urinary_tract_infection_combined_slim5$first_observation==0 & exta_urinary_tract_infection_combined_slim5$diff<=28, 1, 0)
				table(exta_urinary_tract_infection_combined_slim5$diff_28_or_less)

						#If diff_28_or_less==1, fill row above with contents of row where diff_28_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_urinary_tract_infection_combined_slim_final <- subset(exta_urinary_tract_infection_combined_slim5, diff_28_or_less==0)
			nrow(exta_urinary_tract_infection_combined_slim_final) 
			
	#Then merge into the above		
	exta_urinary_tract_infection_flu_season_attendances_28dless <- data.frame(table(exta_urinary_tract_infection_combined_slim_final$patid, exta_urinary_tract_infection_combined_slim_final$flu_season))			
		exta_urinary_tract_infection_flu_season_attendances_28dless <- exta_urinary_tract_infection_flu_season_attendances_28dless[order(exta_urinary_tract_infection_flu_season_attendances_28dless$Var1, exta_urinary_tract_infection_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
			nrow(exta_urinary_tract_infection_flu_season_attendances_28dless) 
				names(exta_urinary_tract_infection_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_urinary_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr")
					#merge
					exta_urinary_tract_infection_flu_season_attendances_28dless2 <- exta_urinary_tract_infection_flu_season_attendances_28dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_urinary_tract_infection_flu_season_attendances_28dless2) 
							#merge
							exta_urinary_tract_infection_flu_season_attendances5 <- exta_urinary_tract_infection_flu_season_attendances4 %>%
																						left_join(exta_urinary_tract_infection_flu_season_attendances_28dless2, by=c("patientid", "flu_season"))
								nrow(exta_urinary_tract_infection_flu_season_attendances5) 
									exta_urinary_tract_infection_flu_season_attendances5$n_urinary_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_urinary_tract_infection_flu_season_attendances5$n_urinary_tract_infection_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
				
#acute gastroenteritis
	exta_acute_gastroenteritis_combined_slim2 <- subset(exta_acute_gastroenteritis_combined_slim, select=c("patid", "obsdate"))
			exta_acute_gastroenteritis_combined_slim2 <- unique(exta_acute_gastroenteritis_combined_slim2)
				nrow(exta_acute_gastroenteritis_combined_slim2) 

						
	#re-order
		exta_acute_gastroenteritis_combined_slim3 <- exta_acute_gastroenteritis_combined_slim2[order(exta_acute_gastroenteritis_combined_slim2$patid, exta_acute_gastroenteritis_combined_slim2$obsdate),]
			nrow(exta_acute_gastroenteritis_combined_slim3) 

	#day difference between observations
	exta_acute_gastroenteritis_combined_slim4 <- exta_acute_gastroenteritis_combined_slim3	
	exta_acute_gastroenteritis_combined_slim4$obsdate2 <- as.numeric(exta_acute_gastroenteritis_combined_slim4$obsdate)
	exta_acute_gastroenteritis_combined_slim4$diff <- unlist(tapply(exta_acute_gastroenteritis_combined_slim4$obsdate2,exta_acute_gastroenteritis_combined_slim4$patid, function(x) c(NA,diff(x))))
		exta_urinary_tract_infection_combined_slim4$obsdate2 <- NULL										
				exta_acute_gastroenteritis_combined_slim4$diff <- ifelse(is.na(exta_acute_gastroenteritis_combined_slim4$diff), 0, exta_acute_gastroenteritis_combined_slim4$diff)					
				exta_acute_gastroenteritis_combined_slim4$diff <- as.numeric(exta_acute_gastroenteritis_combined_slim4$diff)
				summ_se_tab_full(exta_acute_gastroenteritis_combined_slim4$diff)
		
		#Select out first observations per patient and remove (defaults to 0 days)
			exta_acute_gastroenteritis_combined_slim4 <- data.table(exta_acute_gastroenteritis_combined_slim4)			
			exta_acute_gastroenteritis_combined_slim5 <- exta_acute_gastroenteritis_combined_slim4[,myorder :=1:.N, by= .(patid)]
				exta_acute_gastroenteritis_combined_slim5$first_observation <- ifelse(exta_acute_gastroenteritis_combined_slim5$myorder==1, 1, 0)
			
		#Check above without first observations
			exta_acute_gastroenteritis_combined_slim_no_first <- subset(exta_acute_gastroenteritis_combined_slim5, first_observation==0)
				nrow(exta_acute_gastroenteritis_combined_slim_no_first) 
					summ_se_tab_full(exta_acute_gastroenteritis_combined_slim_no_first$diff) 
			
		#Flu season
		exta_acute_gastroenteritis_combined_slim5$obsdate <- as.Date(exta_acute_gastroenteritis_combined_slim5$obsdate)
		exta_acute_gastroenteritis_combined_slim5$obsdate_year <- format(exta_acute_gastroenteritis_combined_slim5$obsdate, "%Y")
			exta_acute_gastroenteritis_combined_slim5$obsdate_season_split <- strftime(exta_acute_gastroenteritis_combined_slim5$obsdate, format="2012-%m-%d")
				exta_acute_gastroenteritis_combined_slim5$obsdate_new_season <- ifelse(exta_acute_gastroenteritis_combined_slim5$obsdate_season_split<="2012-05-31", as.numeric(exta_acute_gastroenteritis_combined_slim5$obsdate_year)-1, as.numeric(exta_acute_gastroenteritis_combined_slim5$obsdate_year))
					exta_acute_gastroenteritis_combined_slim5$flu_season <- paste(exta_acute_gastroenteritis_combined_slim5$obsdate_new_season, "season", sep="_")
							#remove columns
							exta_acute_gastroenteritis_combined_slim5$obsdate_year <- NULL
							exta_acute_gastroenteritis_combined_slim5$obsdate_season_split <- NULL
							exta_acute_gastroenteritis_combined_slim5$obsdate_new_season <- NULL
	
		#Then calculate n attendances per season in total
			exta_acute_gastroenteritis_flu_season_attendances <- data.frame(table(exta_acute_gastroenteritis_combined_slim5$patid, exta_acute_gastroenteritis_combined_slim5$flu_season))
				exta_acute_gastroenteritis_flu_season_attendances <- exta_acute_gastroenteritis_flu_season_attendances[order(exta_acute_gastroenteritis_flu_season_attendances$Var1, exta_acute_gastroenteritis_flu_season_attendances$Var2, decreasing=FALSE),]
					nrow(exta_acute_gastroenteritis_flu_season_attendances) 
						names(exta_acute_gastroenteritis_flu_season_attendances) <- c("patientid", "flu_season", "n_acute_gastroenteritis_observations_per_season_sept_to_apr")
		#Select relevant flu seasons
			flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season"))
		
		#merge
		exta_acute_gastroenteritis_flu_season_attendances2 <- exta_acute_gastroenteritis_flu_season_attendances %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(exta_acute_gastroenteritis_flu_season_attendances2) 

#episodes
	#7 DAYS OR LESS DATASET	
		#Mark out <= 7 days in dataset
			exta_acute_gastroenteritis_combined_slim5$diff_seven_or_less <- ifelse(exta_acute_gastroenteritis_combined_slim5$first_observation==0 & exta_acute_gastroenteritis_combined_slim5$diff<=7, 1, 0)
				table(exta_acute_gastroenteritis_combined_slim5$diff_seven_or_less)

						#If diff_seven_or_less==1, fill row above with contents of row where diff_seven_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_acute_gastroenteritis_combined_slim_final <- subset(exta_acute_gastroenteritis_combined_slim5, diff_seven_or_less==0)
			nrow(exta_acute_gastroenteritis_combined_slim_final) 
			
	#Then merge into the above		
	exta_acute_gastroenteritis_flu_season_attendances_7dless <- data.frame(table(exta_acute_gastroenteritis_combined_slim_final$patid, exta_acute_gastroenteritis_combined_slim_final$flu_season))			
		exta_acute_gastroenteritis_flu_season_attendances_7dless <- exta_acute_gastroenteritis_flu_season_attendances_7dless[order(exta_acute_gastroenteritis_flu_season_attendances_7dless$Var1, exta_acute_gastroenteritis_flu_season_attendances_7dless$Var2, decreasing=FALSE),]
			nrow(exta_acute_gastroenteritis_flu_season_attendances_7dless) 
				names(exta_acute_gastroenteritis_flu_season_attendances_7dless) <- c("patientid", "flu_season", "n_acute_gastroenteritis_observations_per_season_7days_less_concatenated_sept_to_apr")
					#merge
					exta_acute_gastroenteritis_flu_season_attendances_7dless2 <- exta_acute_gastroenteritis_flu_season_attendances_7dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_acute_gastroenteritis_flu_season_attendances_7dless2) 
							#merge
							exta_acute_gastroenteritis_flu_season_attendances3 <- exta_acute_gastroenteritis_flu_season_attendances2 %>%
																						left_join(exta_acute_gastroenteritis_flu_season_attendances_7dless2, by=c("patientid", "flu_season"))
								nrow(exta_acute_gastroenteritis_flu_season_attendances3) 
									exta_acute_gastroenteritis_flu_season_attendances3$n_acute_gastroenteritis_observations_per_season_7days_less_concatenated_sept_to_apr[is.na(exta_acute_gastroenteritis_flu_season_attendances3$n_acute_gastroenteritis_observations_per_season_7days_less_concatenated_sept_to_apr)] <- 0
		
	#14 DAYS OR LESS DATASET	
		#Mark out <= 14 days in dataset
			exta_acute_gastroenteritis_combined_slim5$diff_fourteen_or_less <- ifelse(exta_acute_gastroenteritis_combined_slim5$first_observation==0 & exta_acute_gastroenteritis_combined_slim5$diff<=14, 1, 0)
				table(exta_acute_gastroenteritis_combined_slim5$diff_fourteen_or_less)

						#If diff_fourteen_or_less==1, fill row above with contents of row where diff_fourteen_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_acute_gastroenteritis_combined_slim_final <- subset(exta_acute_gastroenteritis_combined_slim5, diff_fourteen_or_less==0)
			nrow(exta_acute_gastroenteritis_combined_slim_final) 
			
	#Then merge into the above		
	exta_acute_gastroenteritis_flu_season_attendances_14dless <- data.frame(table(exta_acute_gastroenteritis_combined_slim_final$patid, exta_acute_gastroenteritis_combined_slim_final$flu_season))			
		exta_acute_gastroenteritis_flu_season_attendances_14dless <- exta_acute_gastroenteritis_flu_season_attendances_14dless[order(exta_acute_gastroenteritis_flu_season_attendances_14dless$Var1, exta_acute_gastroenteritis_flu_season_attendances_14dless$Var2, decreasing=FALSE),]
			nrow(exta_acute_gastroenteritis_flu_season_attendances_14dless) 
				names(exta_acute_gastroenteritis_flu_season_attendances_14dless) <- c("patientid", "flu_season", "n_acute_gastroenteritis_observations_per_season_14days_less_concatenated_sept_to_apr")
					#merge
					exta_acute_gastroenteritis_flu_season_attendances_14dless2 <- exta_acute_gastroenteritis_flu_season_attendances_14dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_acute_gastroenteritis_flu_season_attendances_14dless2) 
							#merge
							exta_acute_gastroenteritis_flu_season_attendances4 <- exta_acute_gastroenteritis_flu_season_attendances3 %>%
																						left_join(exta_acute_gastroenteritis_flu_season_attendances_14dless2, by=c("patientid", "flu_season"))
								nrow(exta_acute_gastroenteritis_flu_season_attendances4) 
									exta_acute_gastroenteritis_flu_season_attendances4$n_acute_gastroenteritis_observations_per_season_14days_less_concatenated_sept_to_apr[is.na(exta_acute_gastroenteritis_flu_season_attendances4$n_acute_gastroenteritis_observations_per_season_14days_less_concatenated_sept_to_apr)] <- 0
							
	#28 DAYS OR LESS DATASET	
		#Mark out <= 28 days in dataset
			exta_acute_gastroenteritis_combined_slim5$diff_28_or_less <- ifelse(exta_acute_gastroenteritis_combined_slim5$first_observation==0 & exta_acute_gastroenteritis_combined_slim5$diff<=28, 1, 0)
				table(exta_acute_gastroenteritis_combined_slim5$diff_28_or_less)

						#If diff_28_or_less==1, fill row above with contents of row where diff_28_or_less==1 
				
	#No need for filling as only one category, so skip straight to cutdown
		exta_acute_gastroenteritis_combined_slim_final <- subset(exta_acute_gastroenteritis_combined_slim5, diff_28_or_less==0)
			nrow(exta_acute_gastroenteritis_combined_slim_final) 
			
	#Then merge into the above		
	exta_acute_gastroenteritis_flu_season_attendances_28dless <- data.frame(table(exta_acute_gastroenteritis_combined_slim_final$patid, exta_acute_gastroenteritis_combined_slim_final$flu_season))			
		exta_acute_gastroenteritis_flu_season_attendances_28dless <- exta_acute_gastroenteritis_flu_season_attendances_28dless[order(exta_acute_gastroenteritis_flu_season_attendances_28dless$Var1, exta_acute_gastroenteritis_flu_season_attendances_28dless$Var2, decreasing=FALSE),]
			nrow(exta_acute_gastroenteritis_flu_season_attendances_28dless) 
				names(exta_acute_gastroenteritis_flu_season_attendances_28dless) <- c("patientid", "flu_season", "n_acute_gastroenteritis_observations_per_season_28days_less_concatenated_sept_to_apr")
					#merge
					exta_acute_gastroenteritis_flu_season_attendances_28dless2 <- exta_acute_gastroenteritis_flu_season_attendances_28dless %>%
																					inner_join(flu_season_tab, by="flu_season")
						nrow(exta_acute_gastroenteritis_flu_season_attendances_28dless2) 
							#merge
							exta_acute_gastroenteritis_flu_season_attendances5 <- exta_acute_gastroenteritis_flu_season_attendances4 %>%
																						left_join(exta_acute_gastroenteritis_flu_season_attendances_28dless2, by=c("patientid", "flu_season"))
								nrow(exta_acute_gastroenteritis_flu_season_attendances5) 
									exta_acute_gastroenteritis_flu_season_attendances5$n_acute_gastroenteritis_observations_per_season_28days_less_concatenated_sept_to_apr[is.na(exta_acute_gastroenteritis_flu_season_attendances5$n_acute_gastroenteritis_observations_per_season_28days_less_concatenated_sept_to_apr)] <- 0
	
	#clean up
		rm(exta_urinary_tract_infection_flu_season_attendances)
		rm(exta_urinary_tract_infection_flu_season_attendances2)
		rm(exta_urinary_tract_infection_flu_season_attendances3)
		rm(exta_urinary_tract_infection_flu_season_attendances4)
		rm(exta_acute_gastroenteritis_flu_season_attendances)
		rm(exta_acute_gastroenteritis_flu_season_attendances2)
		rm(exta_acute_gastroenteritis_flu_season_attendances3)
		rm(exta_acute_gastroenteritis_flu_season_attendances4)
			gc()

#Then load in main dataset, merge all in
	tic()
		flu_vaccine_seasons15 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE5.txt")
			toc() 
			nrow(flu_vaccine_seasons15) 
			
#respiratory_infection merge
flu_vaccine_seasons15$patientid <- as.character(flu_vaccine_seasons15$patientid)
exta_respiratory_infection_flu_season_attendances17$patientid <- as.character(exta_respiratory_infection_flu_season_attendances17$patientid)
	flu_vaccine_seasons16 <- flu_vaccine_seasons15 %>%
								left_join(exta_respiratory_infection_flu_season_attendances17, by=c("patientid", "flu_season"))
		nrow(flu_vaccine_seasons16)	

#urinary_tract_infection merge
exta_urinary_tract_infection_flu_season_attendances5$patientid <- as.character(exta_urinary_tract_infection_flu_season_attendances5$patientid)
	flu_vaccine_seasons17 <- flu_vaccine_seasons16 %>%
								left_join(exta_urinary_tract_infection_flu_season_attendances5, by=c("patientid", "flu_season"))
		nrow(flu_vaccine_seasons17)	

#acute_gastroenteritis
exta_acute_gastroenteritis_flu_season_attendances5$patientid <- as.character(exta_acute_gastroenteritis_flu_season_attendances5$patientid)
	flu_vaccine_seasons18 <- flu_vaccine_seasons17 %>%
								left_join(exta_acute_gastroenteritis_flu_season_attendances5, by=c("patientid", "flu_season"))
		nrow(flu_vaccine_seasons18)	

#couple of name corrections
	names(flu_vaccine_seasons18)[130] <- "n_urinary_tract_infection_observations_per_season_sept_to_apr"

#Need to fill in NAs for patients who have never had a an observation of a particular condition
	flu_vaccine_seasons19 <- flu_vaccine_seasons18 %>%
								mutate_at(c(90:137), ~replace_na(.,0))
								
#SAVE
	tic()
		fwrite(flu_vaccine_seasons18, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE6.txt")
			toc() 

############################################################################################
############################################################################################
############################################################################################
#END