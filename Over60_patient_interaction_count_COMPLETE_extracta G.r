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
usePackage("rgdal")
usePackage("rgeos")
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

	#EXTRACT 1 (bsab_exta)
	tic()
prac_exta <- read_fst("P:/CPRD_over_sixty_raw_datasets/bsab_exta/Practice/practice_exta.fst") %>%
  as_tibble()
toc()
					str(prac_exta)
					head(prac_exta)
					nrow(prac_exta) 
						length(unique(prac_exta$pracid)) 
						table(prac_exta$region)


		#uts redundant, so delete
			prac_exta$uts <- NULL
			
		#Change lcd date format
			prac_exta$lcd <- dmy(prac_exta$lcd)
				min(prac_exta$lcd) 
				max(prac_exta$lcd) 

		#Merge in real region names
			region <- vroom("P:\\Aurum_Lookups_2021_12\\Region.txt")
				region <- data.frame(region)
					prac_exta <- merge(prac_exta, region, by.x="region", by.y="regionid", all.x=TRUE)
						head(prac_exta)
						nrow(prac_exta) 
							#Delete redundant region column
								prac_exta$region <- NULL
								
		#Rename columns
			names(prac_exta) <- c("pracid", "prac_last_collection_date", "prac_region")
					#CLEANED
					
#staff
tic()
staff_exta <- read_fst("P:/CPRD_over_sixty_raw_datasets/bsab_exta/Staff/staff_exta.fst") %>%
  as_tibble()
toc()
					str(staff_exta)
					head(staff_exta)
					nrow(staff_exta) 
						length(unique(staff_exta$staffid)) 
						length(unique(staff_exta$pracid)) 
 
		#Merge in real job category names
			jobcat <- vroom("P:\\Aurum_Lookups_2021_12\\JobCat.txt")
				jobcat <- data.frame(jobcat)
					staff_exta <- merge(staff_exta, jobcat, by="jobcatid", all.x=TRUE)
						head(staff_exta)
						nrow(staff_exta) 
							#Delete redundant jobcatid column
								staff_exta$jobcatid <- NULL
			
	#Rename columns
			names(staff_exta) <- c("staffid", "pracid", "job_category")
					#CLEANED	
					
#Load all files in each extract, then merge at the end
consult_exta_file_list <- list.files(path="P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\Consultation")
	setwd("P:\\CPRD_over_sixty_raw_datasets\\bsab_exta\\Consultation\\")
	tic()
    file_list <- lapply(consult_exta_file_list, read_fst)
	consult_exta_file1 <- 
  bind_rows(file_list) %>% 
  as_tibble()
		toc() 
# tic()
# consult_exta_ext1 <- read_fst("P:/CPRD_over_sixty_raw_datasets/bsab_exta/Consultation/cons_exta_ext1.fst") %>%
#   as_tibble()
# toc()
					str(consult_exta_file1)
					head(consult_exta_file1)
					nrow(consult_exta_file1) 
										
	#cprdconstype - EMPTY SO REMOVE
		consult_exta_file1$cprdconstype <- NULL
			
	#Correct dates - some NA consdates, need to be corected
		#For simplicity, parse NA consdates to a default date (1900-01-01), these will be removed later	
			consult_exta_file1$NA_consdate <- ifelse(is.na(consult_exta_file1$consdate), 1, 0) 
				consult_exta_file1$consdate <- ifelse(is.na(consult_exta_file1$consdate), "01/01/1900", as.character(consult_exta_file1$consdate))
					consult_exta_file1$NA_consdate <- NULL		
						consult_exta_file1$consdate <- dmy(consult_exta_file1$consdate)
							min(consult_exta_file1$consdate) #outliers
							max(consult_exta_file1$consdate) #outliers
							
		#No NA dates noted in enterdate, however, repeat as for consdate just in case present in other files			
			consult_exta_file1$NA_enterdate <- ifelse(is.na(consult_exta_file1$enterdate), 1, 0) 
				consult_exta_file1$enterdate <- ifelse(is.na(consult_exta_file1$enterdate), "01/01/1900", as.character(consult_exta_file1$enterdate))
					consult_exta_file1$NA_enterdate <- NULL		
						consult_exta_file1$enterdate <- dmy(consult_exta_file1$enterdate)
							min(consult_exta_file1$enterdate) #outliers
							max(consult_exta_file1$enterdate) #outliers
					
		#Merge in lookup tables	
			#conssourceid
				conssource <- vroom("P:\\Aurum_Lookups_2021_12\\ConsSource.txt")
					names(conssource) <- c("conssourceid", "cons_source")
						consult_exta_file1 <- consult_exta_file1 %>%
												left_join(conssource, by="conssourceid")					
							head(consult_exta_file1)
							nrow(consult_exta_file1) 
									
			#consmedcodeid
			medcode <- vroom("P:\\Aurum_Lookups_2021_12\\202112_EMISMedicalDictionary.txt")
						#Empty release table - DELETE
							medcode$Release <- NULL
							
					#Adjust column names
						names(medcode)[1] <- "consmedcodeid"
						
					#Lower case column names
						names(medcode) <- tolower(names(medcode))
					
					#Merge with consults
						consult_exta_file1 <- consult_exta_file1 %>%
												left_join(medcode, by="consmedcodeid")						
							head(consult_exta_file1)
							nrow(consult_exta_file1) 
							
#merge practice and staff with consult
	#practice
	consult_exta_file_prac <- consult_exta_file1 %>%
							left_join(prac_exta, by="pracid")
	#staff
	consult_exta_file_prac_staff <- consult_exta_file_prac %>%
							left_join(staff_exta, by="staffid")							

#clean up
	rm(conssource)
	rm(consult_exta_file_list)
	rm(consult_exta_file_prac)
	rm(consult_exta_file1)
	rm(jobcat)
	rm(prac_exta)
	rm(staff_exta)
	rm(region)
		gc()

#cut out unnecessary columns
	consult_exta_file_prac_staff$pracid.y <- NULL
	consult_exta_file_prac_staff$enterdate <- NULL
	consult_exta_file_prac_staff$staffid <- NULL
	consult_exta_file_prac_staff$conssourceid <- NULL
	consult_exta_file_prac_staff$consmedcodeid <- NULL
	consult_exta_file_prac_staff$snomedctconceptid <- NULL
	consult_exta_file_prac_staff$snomedctdescriptionid <- NULL
	consult_exta_file_prac_staff$prac_last_collection_date <- NULL
	consult_exta_file_prac_staff$prac_region <- NULL
	consult_exta_file_prac_staff$observations <- NULL
	consult_exta_file_prac_staff$originalreadcode <- NULL
	consult_exta_file_prac_staff$cleansedreadcode <- NULL
		names(consult_exta_file_prac_staff)[1] <- "patientid"
		names(consult_exta_file_prac_staff) <- gsub("[\\.]x" , "", names(consult_exta_file_prac_staff))
			gc()

#Reduce row numbers based on fields already merged in (staff, consource etc.)
	#cons_source
		cons_source_remove <- data.frame(cons_source=c("added by dispenser", "Admin Note", "Admin. Purposes", "Administration note",
														"Administrative Entry", "Comment Only","D.N.A.", "Did Not Arrive",
														"Discharged from inpatient care", "Discharge details","Discussion with colleague",
														"Elsewhere", "Elsewhere Non Payment","Elsewhere none payment", 
														"Elsewhere other", "External Encounter","Externally Entered",
														"Externally entered note", "Failed encounter","Hospital",
														"Hospital inpatient report", "Inbound Document","Laboratory result",
														"Investigation result", "Letter","Letter From Hospital",
														"Letter from Outpatients", "Letter Received","No Attendance Update",
														"No Patient Contact", "Non-consultation data","Non-consultation medication data",
														"Not Actually Seen", "Original Pathology Report","Outpatient Letter",
														"Path. Lab.", "Path. Lab\\Radiology","Patient Not Seen",
														"Referral", "Referral letter","Report generated", "Scanned document",
														"Scanned In Letter", "Hospital Outpatient","Hospital Outpatient Consultation",
														"Hospital outpatient report", "Hospital Visit","Inpatient NHS",
														"Inpatient Trust", "Outpatient NHS","Outpatient Private", "Outpatient Trust",
														"Seen in hospital out-pat.", "Accident & Emergency"), 
														select=1)
			#Merge
				consult_exta_file_prac_staff2 <- consult_exta_file_prac_staff %>%
													left_join(cons_source_remove, by="cons_source")
							nrow(consult_exta_file_prac_staff2) 
					consult_exta_file_prac_staff2$select[is.na(consult_exta_file_prac_staff2$select)] <- 0					
			
			#remove 	
				consult_exta_file_prac_staff3 <- subset(consult_exta_file_prac_staff2, select==0)
					nrow(consult_exta_file_prac_staff3) 

			#clean up
				rm(cons_source_remove)
				rm(consult_exta_file_prac_staff)
				rm(consult_exta_file_prac_staff2)
					gc()
					
			#remove unnecessary columns
				consult_exta_file_prac_staff3$cons_source <- NULL
				consult_exta_file_prac_staff3$select <- NULL

	#job category
		consult_exta_file_prac_staff4 <- subset(consult_exta_file_prac_staff3, !job_category=="System Administrator")
			nrow(consult_exta_file_prac_staff4) 
	
	#clean up
		rm(consult_exta_file_prac_staff3)
					
	#remove unnecessary columns
		consult_exta_file_prac_staff4$job_category <- NULL
			gc()
				
	#term
		term_remove <- data.frame(term=c("Administration note","Did not attend","Discussion with colleague",
												"Discussion with other professional"," Email received from third party","Externally entered note",
												"Hospital inpatient note","Hospital inpatient report","Hospital outpatient report",
												"Inbound document","Inbound referral","Laboratory result",
												"Non-consultation data","Non-consultation medication data","Other note",
												"Outbound referral","Process notes","Progress report",
												"Radiology result","Scanned document","Seen in hospital ward",
												"Third party consultation"), 
														select=1)

			#Merge
				consult_exta_file_prac_staff5 <- consult_exta_file_prac_staff4 %>%
													left_join(term_remove, by="term")
							nrow(consult_exta_file_prac_staff5) 
					consult_exta_file_prac_staff5$select[is.na(consult_exta_file_prac_staff5$select)] <- 0					
			
			#remove 	
				consult_exta_file_prac_staff6 <- subset(consult_exta_file_prac_staff5, select==0)
					nrow(consult_exta_file_prac_staff6) 

			#clean up
				rm(term_remove)
				rm(consult_exta_file_prac_staff4)
				rm(consult_exta_file_prac_staff5)
					
			#remove unnecessary columns
				consult_exta_file_prac_staff6$term <- NULL
				consult_exta_file_prac_staff6$select <- NULL
					gc()

	#do a cut down based on medcodes
		#create a big term list
		full_term_remove <- data.frame(term=c("added by dispenser", "Admin Note", "Admin. Purposes", "Administration note",
														"Administrative Entry", "Comment Only","D.N.A.", "Did Not Arrive",
														"Discharged from inpatient care", "Discharge details","Discussion with colleague",
														"Elsewhere", "Elsewhere Non Payment","Elsewhere none payment", 
														"Elsewhere other", "External Encounter","Externally Entered",
														"Externally entered note", "Failed encounter","Hospital",
														"Hospital inpatient report", "Inbound Document","Laboratory result",
														"Investigation result", "Letter","Letter From Hospital",
														"Letter from Outpatients", "Letter Received","No Attendance Update",
														"No Patient Contact", "Non-consultation data","Non-consultation medication data",
														"Not Actually Seen", "Original Pathology Report","Outpatient Letter",
														"Path. Lab.", "Path. Lab\\Radiology","Patient Not Seen",
														"Referral", "Referral letter","Report generated", "Scanned document",
														"Scanned In Letter", "Hospital Outpatient","Hospital Outpatient Consultation",
														"Hospital outpatient report", "Hospital Visit","Inpatient NHS",
														"Inpatient Trust", "Outpatient NHS","Outpatient Private", "Outpatient Trust",
														"Seen in hospital out-pat.", "Accident & Emergency",													
														"Did not attend",
														"Discussion with other professional"," Email received from third party","Externally entered note",
														"Hospital inpatient note","Hospital inpatient report","Hospital outpatient report",
														"Inbound document","Inbound referral","Laboratory result",
														"Non-consultation data","Non-consultation medication data","Other note",
														"Outbound referral","Process notes","Progress report",
														"Radiology result","Scanned document","Seen in hospital ward",
														"Third party consultation",													
														"Multidisciplinary team meeting without patient","Administrative procedure","Administration",
														"Letter from specialist","Failed encounter - message left on answer machine","Discharge summary",
														"Failed encounter","Result","Letter received",
														"Letter encounter","Additional note","Third party encounter",
														"Letter from consultant","Patient mobile telephone number","Communication from:",
														"Discharged from hospital","Failed encounter - no answer when rang back","Image (document)",
														"Patient admin. data NOS","Letter sent to outside agency","Pathology report",
														"Email sent to outside agency","Prescription not collected","A&E report",
														"Computer record of patient","Hospital outpatient report","Letter from outside agency",
														"Incoming mail"), 
																select=1)
		full_term_remove <- unique(full_term_remove) #some repeated terms 102 -> 93
		
		
	#load in observations
		#merge necessary lookups for observations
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
	#medcodes
		#simplify
		medcode$observations <- NULL
		medcode$originalreadcode <- NULL
		medcode$cleansedreadcode <- NULL
		medcode$snomedctconceptid <- NULL
		medcode$snomedctdescriptionid <- NULL
			names(medcode)[1] <- "medcodeid"
				nrow(medcode) 
				
		#Merge with observations		
			obvs_exta_file1_batch1_medcode <- obvs_exta_file1_batch1 %>%
												left_join(medcode, by="medcodeid")
				nrow(obvs_exta_file1_batch1_medcode) 
										
	#obstype
	obstype <- vroom("P:\\Aurum_Lookups_2021_12\\ObsType.txt")

		#Adjust column names
			names(obstype)[2] <- "obstype_description"
									
			#Merge with observations
				obvs_exta_file1_batch1_medcode_obstype <- obvs_exta_file1_batch1_medcode %>%
												left_join(obstype, by="obstypeid")				
					nrow(obvs_exta_file1_batch1_medcode_obstype) 
		
		#remove columns
		obvs_exta_file1_batch1_medcode_obstype$enterdate <- NULL
		obvs_exta_file1_batch1_medcode_obstype$staffid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$parentobsid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$medcodeid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$value <- NULL
		obvs_exta_file1_batch1_medcode_obstype$numunitid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$obstypeid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$numrangelow <- NULL
		obvs_exta_file1_batch1_medcode_obstype$numrangehigh <- NULL
		obvs_exta_file1_batch1_medcode_obstype$probobsid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$obsid <- NULL
		obvs_exta_file1_batch1_medcode_obstype$pracid <- NULL
		
		#clean up		
			rm(obvs_exta_file_list_batch1)
			rm(obvs_exta_file1_batch1)
			rm(obvs_exta_file1_batch1_medcode)
				gc()
				
		#decrease on obstype_description
			obstype_description_remove <- data.frame(obstype_description=c("Document","Family history","Annotated Image",
																			"Referral","Value","Investigation",
																			"Allergy"), select=1)
																	
			#Merge
				obvs_exta_file1_batch1_medcode_obstype2 <- obvs_exta_file1_batch1_medcode_obstype %>%
													left_join(obstype_description_remove, by="obstype_description")
							nrow(obvs_exta_file1_batch1_medcode_obstype2) 
					obvs_exta_file1_batch1_medcode_obstype2$select[is.na(obvs_exta_file1_batch1_medcode_obstype2$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch1_medcode_obstype3 <- subset(obvs_exta_file1_batch1_medcode_obstype2, select==0)
					nrow(obvs_exta_file1_batch1_medcode_obstype3) 

			#clean up
				rm(obvs_exta_file1_batch1_medcode_obstype)
				rm(obvs_exta_file1_batch1_medcode_obstype2)
					
			#remove unnecessary columns
				obvs_exta_file1_batch1_medcode_obstype3$obstype_description <- NULL
				obvs_exta_file1_batch1_medcode_obstype3$select <- NULL
					gc()
				
		#decrease on full_term_remove
		#Merge
				obvs_exta_file1_batch1_medcode_obstype4 <- obvs_exta_file1_batch1_medcode_obstype3 %>%
													left_join(full_term_remove, by="term")
							nrow(obvs_exta_file1_batch1_medcode_obstype4) 
					obvs_exta_file1_batch1_medcode_obstype4$select[is.na(obvs_exta_file1_batch1_medcode_obstype4$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch1_medcode_obstype5 <- subset(obvs_exta_file1_batch1_medcode_obstype4, select==0)
					nrow(obvs_exta_file1_batch1_medcode_obstype5) 

			#clean up
				rm(obvs_exta_file1_batch1_medcode_obstype3)
				rm(obvs_exta_file1_batch1_medcode_obstype4)
					
			#remove unnecessary columns
				#obvs_exta_file1_batch1_medcode_obstype3$term <- NULL
				obvs_exta_file1_batch1_medcode_obstype5$select <- NULL
					gc()
				
		#look at negaters below
		#Remove terms containing 'Did not attend', 'Non-attend' and 'Missed app'
					exta_term_table <- data.frame(table(obvs_exta_file1_batch1_medcode_obstype5$term))
						nrow(exta_term_table) 

					#Did not attend regrex
					exta_term_table2 <- exta_term_table
						exta_term_table2$Var2 <- exta_term_table2$Var1
						exta_term_table2$Var2 <- tolower(exta_term_table2$Var2)
						exta_term_table2$Var2 <- gsub("[[:punct:]]", "", exta_term_table2$Var2)
							exta_term_table2<-unique(exta_term_table2)							
								nrow(exta_term_table2) 
							
					#need to do rotavirus simple
					i_PrimaryKeyIdentifier<-c("did not attend", "postpon", "cancel", "nonattend", "missed app",
												"dna(?!usea)(?!cpr)(?!r)(?!.*acid)(?!sal)(?! antibod)")
					 
					for (i in 1: length(i_PrimaryKeyIdentifier)) {
					  exta_term_table2[grep(i_PrimaryKeyIdentifier[i], exta_term_table2$Var2, perl=TRUE), "PrimaryKeyIdentifier"] <- i_PrimaryKeyIdentifier[i]
					}

					exta_term_table2_matches <- exta_term_table2[!is.na(exta_term_table2$PrimaryKeyIdentifier),]
						nrow(exta_term_table2_matches) 
						fix(exta_term_table2_matches) #Checks out
							exta_term_table2_matches$Freq <- NULL
							exta_term_table2_matches$Var2 <- NULL
							exta_term_table2_matches$PrimaryKeyIdentifier <- NULL
								exta_term_table2_matches$present <- 1			
								
					#Merge with big dataset
						obvs_exta_file1_batch1_medcode_obstype6 <- obvs_exta_file1_batch1_medcode_obstype5 %>%
																	left_join(exta_term_table2_matches, by=c("term"="Var1"))						
					obvs_exta_file1_batch1_medcode_obstype6$present[is.na(obvs_exta_file1_batch1_medcode_obstype6$present)] <- 0											
							#cutdown
							obvs_exta_file1_batch1_medcode_obstype7 <- subset(obvs_exta_file1_batch1_medcode_obstype6, present==0)
								nrow(obvs_exta_file1_batch1_medcode_obstype7) 
								
				#clean up
				rm(obvs_exta_file1_batch1_medcode_obstype5)
				rm(obvs_exta_file1_batch1_medcode_obstype6)
					
				#remove unnecessary columns
				obvs_exta_file1_batch1_medcode_obstype7$present <- NULL
					gc()
								
		#as substantially smaller dataset, merge all observation batches and then merge with consults
		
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
	
	#MERGES	
	#medcodes			
		#Merge with observations		
			obvs_exta_file1_batch2_medcode <- obvs_exta_file1_batch2 %>%
												left_join(medcode, by="medcodeid")
				nrow(obvs_exta_file1_batch2_medcode) 
										
	#obstype
		#Merge with observations
			obvs_exta_file1_batch2_medcode_obstype <- obvs_exta_file1_batch2_medcode %>%
												left_join(obstype, by="obstypeid")				
				nrow(obvs_exta_file1_batch2_medcode_obstype) 
		
		#remove columns
		obvs_exta_file1_batch2_medcode_obstype$enterdate <- NULL
		obvs_exta_file1_batch2_medcode_obstype$staffid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$parentobsid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$medcodeid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$value <- NULL
		obvs_exta_file1_batch2_medcode_obstype$numunitid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$obstypeid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$numrangelow <- NULL
		obvs_exta_file1_batch2_medcode_obstype$numrangehigh <- NULL
		obvs_exta_file1_batch2_medcode_obstype$probobsid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$obsid <- NULL
		obvs_exta_file1_batch2_medcode_obstype$pracid <- NULL
		
		#clean up		
			rm(obvs_exta_file_list_batch2)
			rm(obvs_exta_file1_batch2)
			rm(obvs_exta_file1_batch2_medcode)
				gc()
				
		#decrease on obstype_description															
			#Merge
				obvs_exta_file1_batch2_medcode_obstype2 <- obvs_exta_file1_batch2_medcode_obstype %>%
													left_join(obstype_description_remove, by="obstype_description")
							nrow(obvs_exta_file1_batch2_medcode_obstype2) 
					obvs_exta_file1_batch2_medcode_obstype2$select[is.na(obvs_exta_file1_batch2_medcode_obstype2$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch2_medcode_obstype3 <- subset(obvs_exta_file1_batch2_medcode_obstype2, select==0)
					nrow(obvs_exta_file1_batch2_medcode_obstype3) 

			#clean up
				rm(obvs_exta_file1_batch2_medcode_obstype)
				rm(obvs_exta_file1_batch2_medcode_obstype2)
					
			#remove unnecessary columns
				obvs_exta_file1_batch2_medcode_obstype3$obstype_description <- NULL
				obvs_exta_file1_batch2_medcode_obstype3$select <- NULL
					gc()
				
		#decrease on full_term_remove
		#Merge
				obvs_exta_file1_batch2_medcode_obstype4 <- obvs_exta_file1_batch2_medcode_obstype3 %>%
													left_join(full_term_remove, by="term")
							nrow(obvs_exta_file1_batch2_medcode_obstype4) 
					obvs_exta_file1_batch2_medcode_obstype4$select[is.na(obvs_exta_file1_batch2_medcode_obstype4$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch2_medcode_obstype5 <- subset(obvs_exta_file1_batch2_medcode_obstype4, select==0)
					nrow(obvs_exta_file1_batch2_medcode_obstype5) 

			#clean up
				rm(obvs_exta_file1_batch2_medcode_obstype3)
				rm(obvs_exta_file1_batch2_medcode_obstype4)
					
			#remove unnecessary columns
				#obvs_exta_file1_batch2_medcode_obstype3$term <- NULL
				obvs_exta_file1_batch2_medcode_obstype5$select <- NULL
					gc()
				
		#look at negaters below
		#Remove terms containing 'Did not attend', 'Non-attend' and 'Missed app'
					exta_term_table <- data.frame(table(obvs_exta_file1_batch2_medcode_obstype5$term))
						nrow(exta_term_table) 

					#Did not attend regrex
					exta_term_table2 <- exta_term_table
						exta_term_table2$Var2 <- exta_term_table2$Var1
						exta_term_table2$Var2 <- tolower(exta_term_table2$Var2)
						exta_term_table2$Var2 <- gsub("[[:punct:]]", "", exta_term_table2$Var2)
							exta_term_table2<-unique(exta_term_table2)							
								nrow(exta_term_table2) 
							
					#need to do rotavirus simple
					i_PrimaryKeyIdentifier<-c("did not attend", "postpon", "cancel", "nonattend", "missed app",
												"dna(?!usea)(?!cpr)(?!r)(?!.*acid)(?!sal)(?! antibod)")
					 
					for (i in 1: length(i_PrimaryKeyIdentifier)) {
					  exta_term_table2[grep(i_PrimaryKeyIdentifier[i], exta_term_table2$Var2, perl=TRUE), "PrimaryKeyIdentifier"] <- i_PrimaryKeyIdentifier[i]
					}

					exta_term_table2_matches <- exta_term_table2[!is.na(exta_term_table2$PrimaryKeyIdentifier),]
						nrow(exta_term_table2_matches) 
						fix(exta_term_table2_matches) #Checks out
							exta_term_table2_matches$Freq <- NULL
							exta_term_table2_matches$Var2 <- NULL
							exta_term_table2_matches$PrimaryKeyIdentifier <- NULL
								exta_term_table2_matches$present <- 1			
								
					#Merge with big dataset
						obvs_exta_file1_batch2_medcode_obstype6 <- obvs_exta_file1_batch2_medcode_obstype5 %>%
																	left_join(exta_term_table2_matches, by=c("term"="Var1"))						
					obvs_exta_file1_batch2_medcode_obstype6$present[is.na(obvs_exta_file1_batch2_medcode_obstype6$present)] <- 0											
							#cutdown
							obvs_exta_file1_batch2_medcode_obstype7 <- subset(obvs_exta_file1_batch2_medcode_obstype6, present==0)
								nrow(obvs_exta_file1_batch2_medcode_obstype7) 
								
				#clean up
				rm(obvs_exta_file1_batch2_medcode_obstype5)
				rm(obvs_exta_file1_batch2_medcode_obstype6)
					
				#remove unnecessary columns
				obvs_exta_file1_batch2_medcode_obstype7$present <- NULL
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
	
	#MERGES	
	#medcodes			
		#Merge with observations		
			obvs_exta_file1_batch3_medcode <- obvs_exta_file1_batch3 %>%
												left_join(medcode, by="medcodeid")
				nrow(obvs_exta_file1_batch3_medcode) 
										
	#obstype
		#Merge with observations
			obvs_exta_file1_batch3_medcode_obstype <- obvs_exta_file1_batch3_medcode %>%
												left_join(obstype, by="obstypeid")				
				nrow(obvs_exta_file1_batch3_medcode_obstype) 
		
		#remove columns
		obvs_exta_file1_batch3_medcode_obstype$enterdate <- NULL
		obvs_exta_file1_batch3_medcode_obstype$staffid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$parentobsid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$medcodeid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$value <- NULL
		obvs_exta_file1_batch3_medcode_obstype$numunitid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$obstypeid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$numrangelow <- NULL
		obvs_exta_file1_batch3_medcode_obstype$numrangehigh <- NULL
		obvs_exta_file1_batch3_medcode_obstype$probobsid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$obsid <- NULL
		obvs_exta_file1_batch3_medcode_obstype$pracid <- NULL
		
		#clean up		
			rm(obvs_exta_file_list_batch3)
			rm(obvs_exta_file1_batch3)
			rm(obvs_exta_file1_batch3_medcode)
				gc()
				
		#decrease on obstype_description															
			#Merge
				obvs_exta_file1_batch3_medcode_obstype2 <- obvs_exta_file1_batch3_medcode_obstype %>%
													left_join(obstype_description_remove, by="obstype_description")
							nrow(obvs_exta_file1_batch3_medcode_obstype2) 
					obvs_exta_file1_batch3_medcode_obstype2$select[is.na(obvs_exta_file1_batch3_medcode_obstype2$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch3_medcode_obstype3 <- subset(obvs_exta_file1_batch3_medcode_obstype2, select==0)
					nrow(obvs_exta_file1_batch3_medcode_obstype3) 

			#clean up
				rm(obvs_exta_file1_batch3_medcode_obstype)
				rm(obvs_exta_file1_batch3_medcode_obstype2)
					
			#remove unnecessary columns
				obvs_exta_file1_batch3_medcode_obstype3$obstype_description <- NULL
				obvs_exta_file1_batch3_medcode_obstype3$select <- NULL
					gc()
				
		#decrease on full_term_remove
		#Merge
				obvs_exta_file1_batch3_medcode_obstype4 <- obvs_exta_file1_batch3_medcode_obstype3 %>%
													left_join(full_term_remove, by="term")
							nrow(obvs_exta_file1_batch3_medcode_obstype4) 
					obvs_exta_file1_batch3_medcode_obstype4$select[is.na(obvs_exta_file1_batch3_medcode_obstype4$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch3_medcode_obstype5 <- subset(obvs_exta_file1_batch3_medcode_obstype4, select==0)
					nrow(obvs_exta_file1_batch3_medcode_obstype5) 

			#clean up
				rm(obvs_exta_file1_batch3_medcode_obstype3)
				rm(obvs_exta_file1_batch3_medcode_obstype4)
					
			#remove unnecessary columns
				#obvs_exta_file1_batch3_medcode_obstype3$term <- NULL
				obvs_exta_file1_batch3_medcode_obstype5$select <- NULL
					gc()
				
		#look at negaters below
		#Remove terms containing 'Did not attend', 'Non-attend' and 'Missed app'
					exta_term_table <- data.frame(table(obvs_exta_file1_batch3_medcode_obstype5$term))
						nrow(exta_term_table) 

					#Did not attend regrex
					exta_term_table2 <- exta_term_table
						exta_term_table2$Var2 <- exta_term_table2$Var1
						exta_term_table2$Var2 <- tolower(exta_term_table2$Var2)
						exta_term_table2$Var2 <- gsub("[[:punct:]]", "", exta_term_table2$Var2)
							exta_term_table2<-unique(exta_term_table2)							
								nrow(exta_term_table2) 
							
					#need to do rotavirus simple
					i_PrimaryKeyIdentifier<-c("did not attend", "postpon", "cancel", "nonattend", "missed app",
												"dna(?!usea)(?!cpr)(?!r)(?!.*acid)(?!sal)(?! antibod)")
					 
					for (i in 1: length(i_PrimaryKeyIdentifier)) {
					  exta_term_table2[grep(i_PrimaryKeyIdentifier[i], exta_term_table2$Var2, perl=TRUE), "PrimaryKeyIdentifier"] <- i_PrimaryKeyIdentifier[i]
					}

					exta_term_table2_matches <- exta_term_table2[!is.na(exta_term_table2$PrimaryKeyIdentifier),]
						nrow(exta_term_table2_matches) 
						fix(exta_term_table2_matches) #Checks out
							exta_term_table2_matches$Freq <- NULL
							exta_term_table2_matches$Var2 <- NULL
							exta_term_table2_matches$PrimaryKeyIdentifier <- NULL
								exta_term_table2_matches$present <- 1			
								
					#Merge with big dataset
						obvs_exta_file1_batch3_medcode_obstype6 <- obvs_exta_file1_batch3_medcode_obstype5 %>%
																	left_join(exta_term_table2_matches, by=c("term"="Var1"))						
					obvs_exta_file1_batch3_medcode_obstype6$present[is.na(obvs_exta_file1_batch3_medcode_obstype6$present)] <- 0											
							#cutdown
							obvs_exta_file1_batch3_medcode_obstype7 <- subset(obvs_exta_file1_batch3_medcode_obstype6, present==0)
								nrow(obvs_exta_file1_batch3_medcode_obstype7) 
								
				#clean up
				rm(obvs_exta_file1_batch3_medcode_obstype5)
				rm(obvs_exta_file1_batch3_medcode_obstype6)
					
				#remove unnecessary columns
				obvs_exta_file1_batch3_medcode_obstype7$present <- NULL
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
	#medcodes			
		#Merge with observations		
			obvs_exta_file1_batch4_medcode <- obvs_exta_file1_batch4 %>%
												left_join(medcode, by="medcodeid")
				nrow(obvs_exta_file1_batch4_medcode) 
										
	#obstype
		#Merge with observations
			obvs_exta_file1_batch4_medcode_obstype <- obvs_exta_file1_batch4_medcode %>%
												left_join(obstype, by="obstypeid")				
				nrow(obvs_exta_file1_batch4_medcode_obstype) 
		
		#remove columns
		obvs_exta_file1_batch4_medcode_obstype$enterdate <- NULL
		obvs_exta_file1_batch4_medcode_obstype$staffid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$parentobsid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$medcodeid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$value <- NULL
		obvs_exta_file1_batch4_medcode_obstype$numunitid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$obstypeid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$numrangelow <- NULL
		obvs_exta_file1_batch4_medcode_obstype$numrangehigh <- NULL
		obvs_exta_file1_batch4_medcode_obstype$probobsid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$obsid <- NULL
		obvs_exta_file1_batch4_medcode_obstype$pracid <- NULL
		
		#clean up		
			rm(obvs_exta_file_list_batch4)
			rm(obvs_exta_file1_batch4)
			rm(obvs_exta_file1_batch4_medcode)
				gc()
				
		#decrease on obstype_description															
			#Merge
				obvs_exta_file1_batch4_medcode_obstype2 <- obvs_exta_file1_batch4_medcode_obstype %>%
													left_join(obstype_description_remove, by="obstype_description")
							nrow(obvs_exta_file1_batch4_medcode_obstype2) 
					obvs_exta_file1_batch4_medcode_obstype2$select[is.na(obvs_exta_file1_batch4_medcode_obstype2$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch4_medcode_obstype3 <- subset(obvs_exta_file1_batch4_medcode_obstype2, select==0)
					nrow(obvs_exta_file1_batch4_medcode_obstype3) 

			#clean up
				rm(obvs_exta_file1_batch4_medcode_obstype)
				rm(obvs_exta_file1_batch4_medcode_obstype2)
					
			#remove unnecessary columns
				obvs_exta_file1_batch4_medcode_obstype3$obstype_description <- NULL
				obvs_exta_file1_batch4_medcode_obstype3$select <- NULL
					gc()
				
		#decrease on full_term_remove
		#Merge
				obvs_exta_file1_batch4_medcode_obstype4 <- obvs_exta_file1_batch4_medcode_obstype3 %>%
													left_join(full_term_remove, by="term")
							nrow(obvs_exta_file1_batch4_medcode_obstype4) 
					obvs_exta_file1_batch4_medcode_obstype4$select[is.na(obvs_exta_file1_batch4_medcode_obstype4$select)] <- 0					
			
			#remove 	
				obvs_exta_file1_batch4_medcode_obstype5 <- subset(obvs_exta_file1_batch4_medcode_obstype4, select==0)
					nrow(obvs_exta_file1_batch4_medcode_obstype5) 

			#clean up
				rm(obvs_exta_file1_batch4_medcode_obstype3)
				rm(obvs_exta_file1_batch4_medcode_obstype4)
					
			#remove unnecessary columns
				#obvs_exta_file1_batch4_medcode_obstype3$term <- NULL
				obvs_exta_file1_batch4_medcode_obstype5$select <- NULL
					gc()
				
		#look at negaters below
		#Remove terms containing 'Did not attend', 'Non-attend' and 'Missed app'
					exta_term_table <- data.frame(table(obvs_exta_file1_batch4_medcode_obstype5$term))
						nrow(exta_term_table) 

					#Did not attend regrex
					exta_term_table2 <- exta_term_table
						exta_term_table2$Var2 <- exta_term_table2$Var1
						exta_term_table2$Var2 <- tolower(exta_term_table2$Var2)
						exta_term_table2$Var2 <- gsub("[[:punct:]]", "", exta_term_table2$Var2)
							exta_term_table2<-unique(exta_term_table2)							
								nrow(exta_term_table2) 
							
					#need to do rotavirus simple
					i_PrimaryKeyIdentifier<-c("did not attend", "postpon", "cancel", "nonattend", "missed app",
												"dna(?!usea)(?!cpr)(?!r)(?!.*acid)(?!sal)(?! antibod)")
					 
					for (i in 1: length(i_PrimaryKeyIdentifier)) {
					  exta_term_table2[grep(i_PrimaryKeyIdentifier[i], exta_term_table2$Var2, perl=TRUE), "PrimaryKeyIdentifier"] <- i_PrimaryKeyIdentifier[i]
					}

					exta_term_table2_matches <- exta_term_table2[!is.na(exta_term_table2$PrimaryKeyIdentifier),]
						nrow(exta_term_table2_matches) 
						fix(exta_term_table2_matches) #Checks out
							exta_term_table2_matches$Freq <- NULL
							exta_term_table2_matches$Var2 <- NULL
							exta_term_table2_matches$PrimaryKeyIdentifier <- NULL
								exta_term_table2_matches$present <- 1			
								
					#Merge with big dataset
						obvs_exta_file1_batch4_medcode_obstype6 <- obvs_exta_file1_batch4_medcode_obstype5 %>%
																	left_join(exta_term_table2_matches, by=c("term"="Var1"))						
					obvs_exta_file1_batch4_medcode_obstype6$present[is.na(obvs_exta_file1_batch4_medcode_obstype6$present)] <- 0											
							#cutdown
							obvs_exta_file1_batch4_medcode_obstype7 <- subset(obvs_exta_file1_batch4_medcode_obstype6, present==0)
								nrow(obvs_exta_file1_batch4_medcode_obstype7) 
								
				#clean up
				rm(obvs_exta_file1_batch4_medcode_obstype5)
				rm(obvs_exta_file1_batch4_medcode_obstype6)
					
				#remove unnecessary columns
				obvs_exta_file1_batch4_medcode_obstype7$present <- NULL
					gc()
				
		#bind all 4 together
			#clean up
		obvs_exta_medcode_obstype_final <- rbind(obvs_exta_file1_batch1_medcode_obstype7,
													obvs_exta_file1_batch2_medcode_obstype7,
													obvs_exta_file1_batch3_medcode_obstype7,
													obvs_exta_file1_batch4_medcode_obstype7)
			nrow(obvs_exta_medcode_obstype_final) 
			
			#clean up
				rm(obvs_exta_file1_batch1_medcode_obstype7)
				rm(obvs_exta_file1_batch2_medcode_obstype7)
				rm(obvs_exta_file1_batch3_medcode_obstype7)
				rm(obvs_exta_file1_batch4_medcode_obstype7)
				rm(medcode)
				rm(obstype)
					gc()
					
	#Merge with consult - on obsdate and consdate?
		#If so, can simplify observations to dates alone
		names(obvs_exta_medcode_obstype_final)[1] <- "patientid"
			obvs_exta_medcode_obstype_final_simple <- subset(obvs_exta_medcode_obstype_final, select=c("patientid","obsdate")) 
				obvs_exta_medcode_obstype_final_simple <- unique(obvs_exta_medcode_obstype_final_simple)
					obvs_exta_medcode_obstype_final_simple$present <- 1
						nrow(obvs_exta_medcode_obstype_final_simple) 
						rm(obvs_exta_medcode_obstype_final)
							gc()
				
	
		#assumption is any consults with NO observations also not relevant, so can delete?
		exta_merged_obs_cons <- consult_exta_file_prac_staff6 %>%
								left_join(obvs_exta_medcode_obstype_final_simple, by=c("patientid", "consdate"="obsdate"))
			exta_merged_obs_cons$present[is.na(exta_merged_obs_cons$present)] <- 0
				nrow(exta_merged_obs_cons) 
					exta_merged_obs_cons_final <- subset(exta_merged_obs_cons, present==1)
						nrow(exta_merged_obs_cons_final) 
							rm(exta_merged_obs_cons)
								gc()

	#then construct season dataset and generate count
		exta_merged_obs_cons_final$present <- NULL
		
	#Flu season
		exta_merged_obs_cons_final$consdate_year <- format(exta_merged_obs_cons_final$consdate, "%Y")
			exta_merged_obs_cons_final$consdate_season_split <- strftime(exta_merged_obs_cons_final$consdate, format="2012-%m-%d")
				exta_merged_obs_cons_final$consdate_new_season <- ifelse(exta_merged_obs_cons_final$consdate_season_split<="2012-08-31", as.numeric(exta_merged_obs_cons_final$consdate_year)-1, as.numeric(exta_merged_obs_cons_final$consdate_year))
					exta_merged_obs_cons_final$consdate_flu_season <- paste(exta_merged_obs_cons_final$consdate_new_season, "season", sep="_")
						#remove columns
								exta_merged_obs_cons_final$consdate_season_split <- NULL
								exta_merged_obs_cons_final$consdate_new_season <- NULL
								exta_merged_obs_cons_final$consdate_year <- NULL
								exta_merged_obs_cons_final$consdate <- NULL
				
	#Order for comparison
		exta_merged_obs_cons_final <- exta_merged_obs_cons_final[order(exta_merged_obs_cons_final$patientid, exta_merged_obs_cons_final$consdate_flu_season, decreasing=FALSE),]
						
	#count of patient id by flu season
	exta_consult_n <- aggregate(exta_merged_obs_cons_final$consid, by=list(exta_merged_obs_cons_final$patientid, exta_merged_obs_cons_final$consdate_flu_season), FUN=length)
		nrow(exta_consult_n) 
			exta_consult_n <- exta_consult_n[order(exta_consult_n$Group.1, decreasing=FALSE),]
				names(exta_consult_n) <- c("patientid", "flu_season", "interaction_count")
						length(unique(exta_consult_n$patientid)) 
							summ_se_tab_full(exta_consult_n$interaction_count)

	#Save dataset
		fwrite(exta_consult_n, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_patient_interaction_count_by_season_FINAL.txt")
		
	#Fold this in to main dataset - Dependent on Over60_influenza_vaccination_identification_COMPLETE.r having been completed
		tic()
			flu_vaccine_seasons <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE.txt")
				toc() 
				nrow(flu_vaccine_seasons) 
		
		#merge
			flu_vaccine_seasons2 <- flu_vaccine_seasons %>%
										left_join(exta_consult_n, by=c("patientid", "flu_season"))
				nrow(flu_vaccine_seasons2) 
	
	#Some NA interactions (= no interactions in that season)
		flu_vaccine_seasons2$interaction_count[is.na(flu_vaccine_seasons2$interaction_count)] <- 0
			summ_se_tab_full(flu_vaccine_seasons2$interaction_count)	

	#re-order
	flu_vaccine_seasons2 <- subset(flu_vaccine_seasons2, select=c(1:10, 67, 11:66))
	
	#Then save
		fwrite(flu_vaccine_seasons2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE2.txt")
		
##################################################################################################			
##################################################################################################			
##################################################################################################			
#END								