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
		
#rotavirus
	tic()
		rotavirus_vaccinecodes <- vroom("P:\\APPLICATION\\APPENDIX_6B_ROTAVIRUS_VACCINATION_MEDICAL_CODES.txt")
			toc()
					str(rotavirus_vaccinecodes)
						head(rotavirus_vaccinecodes)
						nrow(rotavirus_vaccinecodes) 
					
	#Minor cleaning
		names(rotavirus_vaccinecodes) <- tolower(names(rotavirus_vaccinecodes))
			rotavirus_vaccinecodes$rotavirus_vaccine <- 1	
			
#Merge with abcodes
		script_batch1_rotavirus_vaccine_merge <- obvs_exta_file1_batch1 %>%
													inner_join(rotavirus_vaccinecodes[,c("medcodeid", "term", "rotavirus_vaccine")], by="term")		
			str(script_batch1_rotavirus_vaccine_merge)
					head(script_batch1_rotavirus_vaccine_merge)
					nrow(script_batch1_rotavirus_vaccine_merge) 					
					length(unique(script_batch1_rotavirus_vaccine_merge$patid)) 
	
#zoster
#herpes zoster
	tic()
		herpes_zoster_vaccinecodes <- vroom("P:\\APPLICATION\\APPENDIX_7B_ZOSTER_VACCINATION_MEDICAL_CODES.txt")
			toc()
					str(herpes_zoster_vaccinecodes)
						head(herpes_zoster_vaccinecodes)
						nrow(herpes_zoster_vaccinecodes)
						
	#Minor cleaning
		names(herpes_zoster_vaccinecodes) <- tolower(names(herpes_zoster_vaccinecodes))
			herpes_zoster_vaccinecodes$herpes_zoster_vaccine <- 1	
			
	#Merge with abcodes
		script_batch1_herpes_zoster_vaccine_merge <- obvs_exta_file1_batch1 %>%
													inner_join(herpes_zoster_vaccinecodes[,c("medcodeid", "term","herpes_zoster_vaccine")], by="term")	
			str(script_batch1_herpes_zoster_vaccine_merge)
					head(script_batch1_herpes_zoster_vaccine_merge)
					nrow(script_batch1_herpes_zoster_vaccine_merge) 					
					length(unique(script_batch1_herpes_zoster_vaccine_merge$patid)) 	
		
		
#pneumococcal
	tic()
		pneumococcal_vaccinecodes <- vroom("P:\\APPLICATION\\APPENDIX_12B_PNEUMOCOCCAL_VACCINATION_MEDICAL_CODES.txt")
			toc()
					str(pneumococcal_vaccinecodes)
						head(pneumococcal_vaccinecodes)
						nrow(pneumococcal_vaccinecodes) 
						
	#Minor cleaning
		names(pneumococcal_vaccinecodes) <- tolower(names(pneumococcal_vaccinecodes))
			pneumococcal_vaccinecodes$pneumococcal_vaccine <- 1	
			
	#Some cleaning needed
		vaccterms_pneumo <- data.frame(table(pneumococcal_vaccinecodes$term))
			#fwrite(vaccterms_pneumo, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\medcode_pneumococcal_vaccine_terms_to_update.csv")
		
	vaccterms_pneumo2 <- fread("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\medcode_pneumococcal_vaccine_terms_updated.csv")
		vaccterms_pneumo2 <- data.frame(vaccterms_pneumo2)
	
	#Merge with influenza_vaccinecodes
		vaccterms_pneumo3 <- merge(pneumococcal_vaccinecodes, vaccterms_pneumo2, by.x="term", by.y="Var1", all.x=TRUE)
							
	#Merge with abcodes
		script_batch1_pneumococcal_vaccine_merge <- obvs_exta_file1_batch1 %>%
													inner_join(vaccterms_pneumo3[,c("medcodeid","term","pneumococcal_vaccine","vaccinetype","valency")], by="term")		
			str(script_batch1_pneumococcal_vaccine_merge)
					head(script_batch1_pneumococcal_vaccine_merge)
					nrow(script_batch1_pneumococcal_vaccine_merge) 					
					length(unique(script_batch1_pneumococcal_vaccine_merge$patid)) 		
		
		#Vast majority unknown vaccine type - due to low specificity term use
		#as above this does suggest product codes better, but follow through to logical conclusion!
											
	#Summarise this down further for merging
		script_batch1_pneumococcal_vaccine_slim <- subset(script_batch1_pneumococcal_vaccine_merge, select=c("patid", "consid", "obsdate","pneumococcal_vaccine","vaccinetype","valency"))
			script_batch1_pneumococcal_vaccine_slim <- unique(script_batch1_pneumococcal_vaccine_slim)
				nrow(script_batch1_pneumococcal_vaccine_slim)
					length(unique(script_batch1_pneumococcal_vaccine_slim$patid))
						script_batch1_pneumococcal_vaccine_slim <- script_batch1_pneumococcal_vaccine_slim[order(script_batch1_pneumococcal_vaccine_slim$patid, decreasing=FALSE),]
						#Clearly have some doubly described individuals
												
	#clean up
	rm(obvs_exta_file1_batch1)
		gc()
	
#batch 2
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
		#Merge with consults
			obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
										left_join(obstype, by="obstypeid") 
				head(obvs_exta_file1_batch2)
				nrow(obvs_exta_file1_batch2) 
					
	#Merge with consults
						obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
														left_join(medcode, by="medcodeid") 
							head(obvs_exta_file1_batch2)
							nrow(obvs_exta_file1_batch2) 
							
#rotavirus
#Merge
	script_batch2_rotavirus_vaccine_merge <- obvs_exta_file1_batch2 %>%
												inner_join(rotavirus_vaccinecodes[,c("medcodeid","term", "rotavirus_vaccine")], by="term")		
		str(script_batch2_rotavirus_vaccine_merge)
			head(script_batch2_rotavirus_vaccine_merge)
			nrow(script_batch2_rotavirus_vaccine_merge) 
			length(unique(script_batch2_rotavirus_vaccine_merge$patid)) 			
		
#herpes zoster
	script_batch2_herpes_zoster_vaccine_merge <- obvs_exta_file1_batch2 %>%
													inner_join(herpes_zoster_vaccinecodes[,c("medcodeid", "term", "herpes_zoster_vaccine")], by="term")	
		str(script_batch2_herpes_zoster_vaccine_merge)
			head(script_batch2_herpes_zoster_vaccine_merge)
			nrow(script_batch2_herpes_zoster_vaccine_merge) 					
			length(unique(script_batch2_herpes_zoster_vaccine_merge$patid)) 				
				
#pneumococcal
	script_batch2_pneumococcal_vaccine_merge <- obvs_exta_file1_batch2 %>%
													inner_join(vaccterms_pneumo3[,c("medcodeid","term", "pneumococcal_vaccine","vaccinetype","valency")], by="term")		
		str(script_batch2_pneumococcal_vaccine_merge)
			head(script_batch2_pneumococcal_vaccine_merge)
			nrow(script_batch2_pneumococcal_vaccine_merge) 				
			length(unique(script_batch2_pneumococcal_vaccine_merge$patid)) 			
		
		#Vast majority unknown vaccine type - due to low specificity term use
		#as above this does suggest product codes better, but follow through to logical conclusion!
		
	#Summarise this down further for merging
		script_batch2_pneumococcal_vaccine_slim <- subset(script_batch2_pneumococcal_vaccine_merge, select=c("patid", "consid", "obsdate","pneumococcal_vaccine","vaccinetype","valency"))
			script_batch2_pneumococcal_vaccine_slim <- unique(script_batch2_pneumococcal_vaccine_slim)
				nrow(script_batch2_pneumococcal_vaccine_slim) 
					length(unique(script_batch2_pneumococcal_vaccine_slim$patid)) 
						script_batch2_pneumococcal_vaccine_slim <- script_batch2_pneumococcal_vaccine_slim[order(script_batch2_pneumococcal_vaccine_slim$patid, decreasing=FALSE),]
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
		#Merge with consults
			obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
										left_join(obstype, by="obstypeid") 
				head(obvs_exta_file1_batch3)
				nrow(obvs_exta_file1_batch3) 

		#Merge with consults
						obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
														left_join(medcode, by="medcodeid") 
							head(obvs_exta_file1_batch3)
							nrow(obvs_exta_file1_batch3) 
									
#rotavirus
#Merge
	script_batch3_rotavirus_vaccine_merge <- obvs_exta_file1_batch3 %>%
												inner_join(rotavirus_vaccinecodes[,c("medcodeid","term", "rotavirus_vaccine")], by="term")		
		str(script_batch3_rotavirus_vaccine_merge)
			head(script_batch3_rotavirus_vaccine_merge)
			nrow(script_batch3_rotavirus_vaccine_merge) 					
			length(unique(script_batch3_rotavirus_vaccine_merge$patid)) 			

	
#herpes zoster
	script_batch3_herpes_zoster_vaccine_merge <- obvs_exta_file1_batch3 %>%
													inner_join(herpes_zoster_vaccinecodes[,c("medcodeid","term", "herpes_zoster_vaccine")], by="term")	
		str(script_batch3_herpes_zoster_vaccine_merge)
			head(script_batch3_herpes_zoster_vaccine_merge)
			nrow(script_batch3_herpes_zoster_vaccine_merge) 					
			length(unique(script_batch3_herpes_zoster_vaccine_merge$patid)) 				
				
#pneumococcal
	script_batch3_pneumococcal_vaccine_merge <- obvs_exta_file1_batch3 %>%
													inner_join(vaccterms_pneumo3[,c("medcodeid","term","pneumococcal_vaccine","vaccinetype","valency")], by="term")		
		str(script_batch3_pneumococcal_vaccine_merge)
			head(script_batch3_pneumococcal_vaccine_merge)
			nrow(script_batch3_pneumococcal_vaccine_merge) 					
			length(unique(script_batch3_pneumococcal_vaccine_merge$patid)) 			
		
		#Vast majority unknown vaccine type - due to low specificity term use
		#as above this does suggest product codes better, but follow through to logical conclusion!
		
	#Summarise this down further for merging
		script_batch3_pneumococcal_vaccine_slim <- subset(script_batch3_pneumococcal_vaccine_merge, select=c("patid", "consid", "obsdate","pneumococcal_vaccine","vaccinetype","valency"))
			script_batch3_pneumococcal_vaccine_slim <- unique(script_batch3_pneumococcal_vaccine_slim)
				nrow(script_batch3_pneumococcal_vaccine_slim) 
					length(unique(script_batch3_pneumococcal_vaccine_slim$patid)) 
						script_batch3_pneumococcal_vaccine_slim <- script_batch3_pneumococcal_vaccine_slim[order(script_batch3_pneumococcal_vaccine_slim$patid, decreasing=FALSE),]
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
		#Merge with consults
			obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
										left_join(obstype, by="obstypeid") 
				head(obvs_exta_file1_batch4)
				nrow(obvs_exta_file1_batch4) 
	
	#Merge with consults
						obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
														left_join(medcode, by="medcodeid") 
							head(obvs_exta_file1_batch4)
							nrow(obvs_exta_file1_batch4) 
								
#rotavirus
#Merge
	script_batch4_rotavirus_vaccine_merge <- obvs_exta_file1_batch4 %>%
												inner_join(rotavirus_vaccinecodes[,c("medcodeid", "term", "rotavirus_vaccine")], by="term")		
		str(script_batch4_rotavirus_vaccine_merge)
			head(script_batch4_rotavirus_vaccine_merge)
			nrow(script_batch4_rotavirus_vaccine_merge) 
			length(unique(script_batch4_rotavirus_vaccine_merge$patid)) 			

	
#herpes zoster
	script_batch4_herpes_zoster_vaccine_merge <- obvs_exta_file1_batch4 %>%
													inner_join(herpes_zoster_vaccinecodes[,c("medcodeid","term", "herpes_zoster_vaccine")], by="term")	
		str(script_batch4_herpes_zoster_vaccine_merge)
			head(script_batch4_herpes_zoster_vaccine_merge)
			nrow(script_batch4_herpes_zoster_vaccine_merge) 					
			length(unique(script_batch4_herpes_zoster_vaccine_merge$patid)) 				

		
#pneumococcal
	script_batch4_pneumococcal_vaccine_merge <- obvs_exta_file1_batch4 %>%
													inner_join(vaccterms_pneumo3[,c("medcodeid","term","pneumococcal_vaccine","vaccinetype","valency")], by="term")		
		str(script_batch4_pneumococcal_vaccine_merge)
			head(script_batch4_pneumococcal_vaccine_merge)
			nrow(script_batch4_pneumococcal_vaccine_merge) 					
			length(unique(script_batch4_pneumococcal_vaccine_merge$patid)) 			
		
		#Vast majority unknown vaccine type - due to low specificity term use
		#as above this does suggest product codes better, but follow through to logical conclusion!
		
	#Summarise this down further for merging
		script_batch4_pneumococcal_vaccine_slim <- subset(script_batch4_pneumococcal_vaccine_merge, select=c("patid", "consid", "obsdate","pneumococcal_vaccine","vaccinetype","valency"))
			script_batch4_pneumococcal_vaccine_slim <- unique(script_batch4_pneumococcal_vaccine_slim)
				nrow(script_batch4_pneumococcal_vaccine_slim) 
					length(unique(script_batch4_pneumococcal_vaccine_slim$patid)) 
						script_batch4_pneumococcal_vaccine_slim <- script_batch4_pneumococcal_vaccine_slim[order(script_batch4_pneumococcal_vaccine_slim$patid, decreasing=FALSE),]
						#Clearly have some doubly described individuals
												
	#clean up
	rm(obvs_exta_file1_batch4)
		gc()
			
	
	#bind together
		#rotavirus
			#NO
		
		#herpes zoster
		exta_herpes_zoster_medcode_merge <- rbind(script_batch1_herpes_zoster_vaccine_merge,
												script_batch2_herpes_zoster_vaccine_merge,
												script_batch3_herpes_zoster_vaccine_merge,
												script_batch4_herpes_zoster_vaccine_merge)
			nrow(exta_herpes_zoster_medcode_merge) 
			length(unique(exta_herpes_zoster_medcode_merge$patid)) 
			
		#pneumococcal
		exta_pneumococcal_medcode_merge <- rbind(script_batch1_pneumococcal_vaccine_merge,
												script_batch2_pneumococcal_vaccine_merge,
												script_batch3_pneumococcal_vaccine_merge,
												script_batch4_pneumococcal_vaccine_merge)
			nrow(exta_pneumococcal_medcode_merge) 
			length(unique(exta_pneumococcal_medcode_merge$patid)) 
				
	#clean up
		rm(script_batch1_herpes_zoster_vaccine_merge)
		rm(script_batch2_herpes_zoster_vaccine_merge)
		rm(script_batch3_herpes_zoster_vaccine_merge)
		rm(script_batch4_herpes_zoster_vaccine_merge)
		rm(script_batch1_pneumococcal_vaccine_merge)
		rm(script_batch2_pneumococcal_vaccine_merge)
		rm(script_batch3_pneumococcal_vaccine_merge)
		rm(script_batch4_pneumococcal_vaccine_merge)
			gc()
		
###############################################################
#Now do the same for drugs	
		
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
				# drug_exta_file1_batch1 <- data.frame(drug_exta_file1_batch1)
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

#Rotavirus vaccines
tic()
	rotavacccodes <- vroom("P:\\APPLICATION\\APPENDIX_6A_ROTAVIRUS_VACCINATION_PRODUCT_CODES.txt")
		toc()
			rotavacccodes <- data.frame(rotavacccodes)
				str(rotavacccodes)
					head(rotavacccodes)
					nrow(rotavacccodes) 
				
	#Merge with abcodes
		script_extract1_batch1_rotavacc_merge <- drug_exta_file1_batch1 %>%
										inner_join(rotavacccodes, by=c("prodcodeid"="ProdCodeId"))
			str(script_extract1_batch1_rotavacc_merge)
					head(script_extract1_batch1_rotavacc_merge)
					nrow(script_extract1_batch1_rotavacc_merge) 							
						
	#Expected outcome = 0 rotavirus vaccine exposure in over 60s dataset					

#zoster vaccines
tic()
	zostervacccodes <- vroom("P:\\APPLICATION\\APPENDIX_7A_ZOSTER_VACCINATION_PRODUCT_CODES.txt")
		toc()
			zostervacccodes <- data.frame(zostervacccodes)
				str(zostervacccodes)
					head(zostervacccodes)
					nrow(zostervacccodes) 
				
	#Merge with abcodes
		script_extract1_batch1_zostervacc_merge <- drug_exta_file1_batch1 %>%
													inner_join(zostervacccodes, by=c("prodcodeid"="ProdCodeId"))
			str(script_extract1_batch1_zostervacc_merge)
					head(script_extract1_batch1_zostervacc_merge)
					nrow(script_extract1_batch1_zostervacc_merge) 			
							
#pneumococcal vaccines		
tic()
	pneumococcalvacccodes <- vroom("P:\\APPLICATION\\APPENDIX_12A_PNEUMOCOCCAL_VACCINATION_PRODUCT_CODES.txt")
		toc()
			pneumococcalvacccodes <- data.frame(pneumococcalvacccodes)
				str(pneumococcalvacccodes)
					head(pneumococcalvacccodes)
					nrow(pneumococcalvacccodes) 
				
	#Merge with abcodes
		script_extract1_batch1_pneumococcalvacc_merge <- drug_exta_file1_batch1 %>%
													inner_join(pneumococcalvacccodes, by=c("prodcodeid"="ProdCodeId"))
			str(script_extract1_batch1_pneumococcalvacc_merge)
					head(script_extract1_batch1_pneumococcalvacc_merge)
					nrow(script_extract1_batch1_pneumococcalvacc_merge) 							
			
		#Specify PPV Vs. PCV
			script_extract1_batch1_pneumococcalvacc_merge$vaccinetype <- ifelse(grepl("conjugate", 
																			script_extract1_batch1_pneumococcalvacc_merge$DrugSubstanceName), "PCV", "PPV")
			
	#clean up
		rm(drug_exta_file1_batch1) 
			gc()
					
#batch2
tic()
file_list <- lapply(drug_exta_file_list_batch2, read_fst)
drug_exta_file1_batch2 <- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
				# drug_exta_file1_batch2 <- data.frame(drug_exta_file1_batch2)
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

#Rotavirus vaccines
	script_extract1_batch2_rotavacc_merge <- drug_exta_file1_batch2 %>%
												inner_join(rotavacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch2_rotavacc_merge)
			head(script_extract1_batch2_rotavacc_merge)
			nrow(script_extract1_batch2_rotavacc_merge) 						
						
	#Expected outcome = 0 rotavirus vaccine exposure in over 60s dataset					

#zoster vaccines
	script_extract1_batch2_zostervacc_merge <- drug_exta_file1_batch2 %>%
												inner_join(zostervacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch2_zostervacc_merge)
			head(script_extract1_batch2_zostervacc_merge)
			nrow(script_extract1_batch2_zostervacc_merge) 							
							
#pneumococcal vaccines		
	script_extract1_batch2_pneumococcalvacc_merge <- drug_exta_file1_batch2 %>%
														inner_join(pneumococcalvacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch2_pneumococcalvacc_merge)
			head(script_extract1_batch2_pneumococcalvacc_merge)
			nrow(script_extract1_batch2_pneumococcalvacc_merge) 							
			
		#Specify PPV Vs. PCV
			script_extract1_batch2_pneumococcalvacc_merge$vaccinetype <- ifelse(grepl("conjugate", 
																			script_extract1_batch2_pneumococcalvacc_merge$DrugSubstanceName), "PCV", "PPV")
			
	#clean up
		rm(drug_exta_file1_batch2) 
			gc()
			
#batch3
tic()
file_list <- lapply(drug_exta_file_list_batch3, read_fst)
drug_exta_file1_batch3 <- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
				# drug_exta_file1_batch3 <- data.frame(drug_exta_file1_batch3)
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

#Rotavirus vaccines
	script_extract1_batch3_rotavacc_merge <- drug_exta_file1_batch3 %>%
												inner_join(rotavacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch3_rotavacc_merge)
			head(script_extract1_batch3_rotavacc_merge)
			nrow(script_extract1_batch3_rotavacc_merge)							
						
	#Expected outcome = 0 rotavirus vaccine exposure in over 60s dataset					

#zoster vaccines
	script_extract1_batch3_zostervacc_merge <- drug_exta_file1_batch3 %>%
												inner_join(zostervacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch3_zostervacc_merge)
			head(script_extract1_batch3_zostervacc_merge)
			nrow(script_extract1_batch3_zostervacc_merge) 							
							
#pneumococcal vaccines		
	script_extract1_batch3_pneumococcalvacc_merge <- drug_exta_file1_batch3 %>%
														inner_join(pneumococcalvacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch3_pneumococcalvacc_merge)
			head(script_extract1_batch3_pneumococcalvacc_merge)
			nrow(script_extract1_batch3_pneumococcalvacc_merge) 							
			
		#Specify PPV Vs. PCV
			script_extract1_batch3_pneumococcalvacc_merge$vaccinetype <- ifelse(grepl("conjugate", 
																			script_extract1_batch3_pneumococcalvacc_merge$DrugSubstanceName), "PCV", "PPV")
			
	#clean up
		rm(drug_exta_file1_batch3) 
			gc()
			
#batch4
tic()
file_list <- lapply(drug_exta_file_list_batch4, read_fst)
drug_exta_file1_batch4 <- 
bind_rows(file_list) %>% 
as_tibble()
toc() 
				# drug_exta_file1_batch4 <- data.frame(drug_exta_file1_batch4)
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

#Rotavirus vaccines
	script_extract1_batch4_rotavacc_merge <- drug_exta_file1_batch4 %>%
												inner_join(rotavacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch4_rotavacc_merge)
			head(script_extract1_batch4_rotavacc_merge)
			nrow(script_extract1_batch4_rotavacc_merge)					
						
	#Expected outcome = 0 rotavirus vaccine exposure in over 60s dataset					

#zoster vaccines
	script_extract1_batch4_zostervacc_merge <- drug_exta_file1_batch4 %>%
												inner_join(zostervacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch4_zostervacc_merge)
			head(script_extract1_batch4_zostervacc_merge)
			nrow(script_extract1_batch4_zostervacc_merge) 							
							
#pneumococcal vaccines		
	script_extract1_batch4_pneumococcalvacc_merge <- drug_exta_file1_batch4 %>%
														inner_join(pneumococcalvacccodes, by=c("prodcodeid"="ProdCodeId"))
		str(script_extract1_batch4_pneumococcalvacc_merge)
			head(script_extract1_batch4_pneumococcalvacc_merge)
			nrow(script_extract1_batch4_pneumococcalvacc_merge) 							
			
		#Specify PPV Vs. PCV
			script_extract1_batch4_pneumococcalvacc_merge$vaccinetype <- ifelse(grepl("conjugate", 
																			script_extract1_batch4_pneumococcalvacc_merge$DrugSubstanceName), "PCV", "PPV")
			
	#clean up
		rm(drug_exta_file1_batch4) 
			gc()
						
#bind them
	#rota
	#NO
	
	#herpes zoster
	exta_herpes_zoster_prodcode_merge <- rbind(script_extract1_batch1_zostervacc_merge,
												script_extract1_batch2_zostervacc_merge,
												script_extract1_batch3_zostervacc_merge,
												script_extract1_batch4_zostervacc_merge)
		nrow(exta_herpes_zoster_prodcode_merge) 
		length(unique(exta_herpes_zoster_prodcode_merge$patid)) 
		
	#pneumococcal
	exta_pneumococcal_prodcode_merge <- rbind(script_extract1_batch1_pneumococcalvacc_merge,
												script_extract1_batch2_pneumococcalvacc_merge,
												script_extract1_batch3_pneumococcalvacc_merge,
												script_extract1_batch4_pneumococcalvacc_merge)
		nrow(exta_pneumococcal_prodcode_merge) 
		length(unique(exta_pneumococcal_prodcode_merge$patid)) 

#clean up
	rm(script_extract1_batch1_zostervacc_merge)
	rm(script_extract1_batch2_zostervacc_merge)
	rm(script_extract1_batch3_zostervacc_merge)
	rm(script_extract1_batch4_zostervacc_merge)
	rm(script_extract1_batch1_pneumococcalvacc_merge)
	rm(script_extract1_batch2_pneumococcalvacc_merge)
	rm(script_extract1_batch3_pneumococcalvacc_merge)
	rm(script_extract1_batch4_pneumococcalvacc_merge)
		gc()
		
#Merge medcode and prodcode

#herpes zoster
	#product
	exta_herpes_zoster_prodcode_merge$herpes_zoster_vaccine <- 1
		exta_herpes_zoster_prodcode_merge_slim <- subset(exta_herpes_zoster_prodcode_merge, select=c("patid","issuedate","herpes_zoster_vaccine"))
			exta_herpes_zoster_prodcode_merge_slim <- unique(exta_herpes_zoster_prodcode_merge_slim)
				nrow(exta_herpes_zoster_prodcode_merge_slim) 
				length(unique(exta_herpes_zoster_prodcode_merge_slim$patid)) 
					exta_herpes_zoster_prodcode_merge_slim <- exta_herpes_zoster_prodcode_merge_slim[order(exta_herpes_zoster_prodcode_merge_slim$patid, exta_herpes_zoster_prodcode_merge_slim$issuedate, decreasing=FALSE),]

		#as one-time vacc, select earlier date per patient here
			exta_herpes_zoster_prodcode_merge_slim2 <- aggregate(exta_herpes_zoster_prodcode_merge_slim$issuedate, by=list(exta_herpes_zoster_prodcode_merge_slim$patid), FUN=min)
				names(exta_herpes_zoster_prodcode_merge_slim2) <- c("patientid", "issuedate")
					exta_herpes_zoster_prodcode_merge_slim2$herpes_zoster_vaccine <- 1
					
	#medcode
		exta_herpes_zoster_medcode_merge_slim <- subset(exta_herpes_zoster_medcode_merge, select=c("patid","obsdate","herpes_zoster_vaccine"))
			exta_herpes_zoster_medcode_merge_slim <- unique(exta_herpes_zoster_medcode_merge_slim)
				nrow(exta_herpes_zoster_medcode_merge_slim) 
				length(unique(exta_herpes_zoster_medcode_merge_slim$patid)) 
					exta_herpes_zoster_medcode_merge_slim <- exta_herpes_zoster_medcode_merge_slim[order(exta_herpes_zoster_medcode_merge_slim$patid, exta_herpes_zoster_medcode_merge_slim$obsdate, decreasing=FALSE),]

	#as one-time vacc, select earlier date per patient here
			exta_herpes_zoster_medcode_merge_slim2 <- aggregate(exta_herpes_zoster_medcode_merge_slim$obsdate, by=list(exta_herpes_zoster_medcode_merge_slim$patid), FUN=min)
				names(exta_herpes_zoster_medcode_merge_slim2) <- c("patientid", "issuedate")
					exta_herpes_zoster_medcode_merge_slim2$herpes_zoster_vaccine <- 1
	
	#Bind both together
		exta_herpes_zoster_combined <- rbind(exta_herpes_zoster_prodcode_merge_slim2, exta_herpes_zoster_medcode_merge_slim2) 			
			nrow(exta_herpes_zoster_combined) 
			length(unique(exta_herpes_zoster_combined$patientid))
				exta_herpes_zoster_combined2 <- unique(exta_herpes_zoster_combined)
					nrow(exta_herpes_zoster_combined2) 
					length(unique(exta_herpes_zoster_combined2$patientid)) 
					
		#So there are some repeats - repeat above		
		exta_herpes_zoster_combined3 <- aggregate(exta_herpes_zoster_combined2$issuedate, by=list(exta_herpes_zoster_combined2$patientid), FUN=min)
				names(exta_herpes_zoster_combined3) <- c("patientid", "vaccdate")
					exta_herpes_zoster_combined3$herpes_zoster_vaccine <- 1
						nrow(exta_herpes_zoster_combined3) 
						length(unique(exta_herpes_zoster_combined3$patientid)) 
				
	#Flu season
		exta_herpes_zoster_combined3$vaccdate <- as.Date(exta_herpes_zoster_combined3$vaccdate)
		exta_herpes_zoster_combined3$vaccdate_year <- format(exta_herpes_zoster_combined3$vaccdate, "%Y")
			exta_herpes_zoster_combined3$vaccdate_season_split <- strftime(exta_herpes_zoster_combined3$vaccdate, format="2012-%m-%d")
				exta_herpes_zoster_combined3$vaccdate_new_season <- ifelse(exta_herpes_zoster_combined3$vaccdate_season_split<="2012-08-31", as.numeric(exta_herpes_zoster_combined3$vaccdate_year)-1, as.numeric(exta_herpes_zoster_combined3$vaccdate_year))
					exta_herpes_zoster_combined3$flu_season <- paste(exta_herpes_zoster_combined3$vaccdate_new_season, "season", sep="_")
						exta_herpes_zoster_combined3$herpes_zoster_vaccinated_month <- format(exta_herpes_zoster_combined3$vaccdate, "%m")
	#remove columns
	exta_herpes_zoster_combined3$vaccdate_year <- NULL
	exta_herpes_zoster_combined3$vaccdate_season_split <- NULL
	exta_herpes_zoster_combined3$vaccdate_new_season <- NULL
		names(exta_herpes_zoster_combined3)[2] <- "herpes_zoster_vaccdate"

#pneumococcal
	#product
	exta_pneumococcal_prodcode_merge$pneumococcal_vaccine <- 1
		exta_pneumococcal_prodcode_merge_slim <- subset(exta_pneumococcal_prodcode_merge, select=c("patid","issuedate","pneumococcal_vaccine"))
			exta_pneumococcal_prodcode_merge_slim <- unique(exta_pneumococcal_prodcode_merge_slim)
				nrow(exta_pneumococcal_prodcode_merge_slim) 
				length(unique(exta_pneumococcal_prodcode_merge_slim$patid)) 
					exta_pneumococcal_prodcode_merge_slim <- exta_pneumococcal_prodcode_merge_slim[order(exta_pneumococcal_prodcode_merge_slim$patid, exta_pneumococcal_prodcode_merge_slim$issuedate, decreasing=FALSE),]

		#as one-time vacc, select earlier date per patient here
			exta_pneumococcal_prodcode_merge_slim2 <- aggregate(exta_pneumococcal_prodcode_merge_slim$issuedate, by=list(exta_pneumococcal_prodcode_merge_slim$patid), FUN=min)
				names(exta_pneumococcal_prodcode_merge_slim2) <- c("patientid", "issuedate")
					exta_pneumococcal_prodcode_merge_slim2$pneumococcal_vaccine <- 1
					
	#medcode
		exta_pneumococcal_medcode_merge_slim <- subset(exta_pneumococcal_medcode_merge, select=c("patid","obsdate","pneumococcal_vaccine"))
			exta_pneumococcal_medcode_merge_slim <- unique(exta_pneumococcal_medcode_merge_slim)
				nrow(exta_pneumococcal_medcode_merge_slim)
				length(unique(exta_pneumococcal_medcode_merge_slim$patid)) 
					exta_pneumococcal_medcode_merge_slim <- exta_pneumococcal_medcode_merge_slim[order(exta_pneumococcal_medcode_merge_slim$patid, exta_pneumococcal_medcode_merge_slim$obsdate, decreasing=FALSE),]

	#as one-time vacc, select earlier date per patient here
			exta_pneumococcal_medcode_merge_slim2 <- aggregate(exta_pneumococcal_medcode_merge_slim$obsdate, by=list(exta_pneumococcal_medcode_merge_slim$patid), FUN=min)
				names(exta_pneumococcal_medcode_merge_slim2) <- c("patientid", "issuedate")
					exta_pneumococcal_medcode_merge_slim2$pneumococcal_vaccine <- 1
	
	#Bind both together
		exta_pneumococcal_combined <- rbind(exta_pneumococcal_prodcode_merge_slim2, exta_pneumococcal_medcode_merge_slim2) 			
			nrow(exta_pneumococcal_combined) 
			length(unique(exta_pneumococcal_combined$patientid)) 
				exta_pneumococcal_combined2 <- unique(exta_pneumococcal_combined)
					nrow(exta_pneumococcal_combined2) 
					length(unique(exta_pneumococcal_combined2$patientid)) 
					
		#So there are some repeats - repeat above		
		exta_pneumococcal_combined3 <- aggregate(exta_pneumococcal_combined2$issuedate, by=list(exta_pneumococcal_combined2$patientid), FUN=min)
				names(exta_pneumococcal_combined3) <- c("patientid", "vaccdate")
					exta_pneumococcal_combined3$pneumococcal_vaccine <- 1
						nrow(exta_pneumococcal_combined3) 
						length(unique(exta_pneumococcal_combined3$patientid)) 
				
	#Flu season
		exta_pneumococcal_combined3$vaccdate <- as.Date(exta_pneumococcal_combined3$vaccdate)
		exta_pneumococcal_combined3$vaccdate_year <- format(exta_pneumococcal_combined3$vaccdate, "%Y")
			exta_pneumococcal_combined3$vaccdate_season_split <- strftime(exta_pneumococcal_combined3$vaccdate, format="2012-%m-%d")
				exta_pneumococcal_combined3$vaccdate_new_season <- ifelse(exta_pneumococcal_combined3$vaccdate_season_split<="2012-08-31", as.numeric(exta_pneumococcal_combined3$vaccdate_year)-1, as.numeric(exta_pneumococcal_combined3$vaccdate_year))
					exta_pneumococcal_combined3$flu_season <- paste(exta_pneumococcal_combined3$vaccdate_new_season, "season", sep="_")
						exta_pneumococcal_combined3$pneumococcal_vaccinated_month <- format(exta_pneumococcal_combined3$vaccdate, "%m")
	#remove columns
	exta_pneumococcal_combined3$vaccdate_year <- NULL
	exta_pneumococcal_combined3$vaccdate_season_split <- NULL
	exta_pneumococcal_combined3$vaccdate_new_season <- NULL
		names(exta_pneumococcal_combined3)[2] <- "pneumococcal_vaccdate"
	

#Now to consider merging into main dataset
	#load
	tic()
	flu_vaccine_seasons8 <-	vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE3.txt")
			toc() 
				nrow(flu_vaccine_seasons8) 
				length(unique(flu_vaccine_seasons8$patientid)) 
				
#Merging
	#herpes zoster
	#Need an ever vaccinated column first
	#Subset out from both and merge on regstartdate and herpes_zoster_vaccdate
	#if herpes_zoster_vaccdate before regstartdate, add 1 to every row per patient in main dataset
		exta_herpes_zoster_combined3_slim <- subset(exta_herpes_zoster_combined3, select=c("patientid", "herpes_zoster_vaccdate"))
		flu_vaccine_seasons8_slim <- subset(flu_vaccine_seasons8, select=c("patientid", "regstartdate"))
			flu_vaccine_seasons8_slim <- unique(flu_vaccine_seasons8_slim)
				#merge
					exta_herpes_zoster_combined3_slim2 <- exta_herpes_zoster_combined3_slim %>%
															inner_join(flu_vaccine_seasons8_slim, by="patientid")
						nrow(exta_herpes_zoster_combined3_slim2) 
							exta_herpes_zoster_combined3_slim2$comparison <- exta_herpes_zoster_combined3_slim2$herpes_zoster_vaccdate - exta_herpes_zoster_combined3_slim2$regstartdate
								min(exta_herpes_zoster_combined3_slim2$comparison) 
		
				#Subset out negative values
				exta_herpes_zoster_combined3_negdays <- subset(exta_herpes_zoster_combined3_slim2, comparison<0)
					nrow(exta_herpes_zoster_combined3_negdays) 
	
	#Pre-vacc column - do large merge first, then add	
	flu_vaccine_seasons9 <- flu_vaccine_seasons8 %>%
								left_join(exta_herpes_zoster_combined3, by=c("patientid", "flu_season"))
		nrow(flu_vaccine_seasons9) 					
	
	#Do a fill down for each patient as single vaccine
		flu_vaccine_seasons10 <- flu_vaccine_seasons9 %>% 
										dplyr::group_by(patientid) %>% 
										fill(c(82), .direction="down")
			#vaccinated in season column
			flu_vaccine_seasons10$herpes_zoster_vaccinated_in_season <- ifelse(is.na(flu_vaccine_seasons10$herpes_zoster_vaccinated_month), 0, 1)
			
			#Fill NAs with 0
			flu_vaccine_seasons10$herpes_zoster_vaccine[is.na(flu_vaccine_seasons10$herpes_zoster_vaccine)] <- 0


		#vacc prior to entry into dataset
			flu_vaccine_seasons10$prior_herpes_zoster_vacc <- ifelse(flu_vaccine_seasons10$patientid %in% exta_herpes_zoster_combined3_negdays$patientid, 1, 0)
				flu_vaccine_seasons10$herpes_zoster_vaccine <- ifelse(flu_vaccine_seasons10$prior_herpes_zoster_vacc==1, 1, flu_vaccine_seasons10$herpes_zoster_vaccine)


	#Check up on whether close to uptake (~21% per season)
		#Let's go for 73 year olds in 2018 season
			cutdown <- subset(flu_vaccine_seasons10, flu_season=="2018_season")
			cutdown <- subset(cutdown, age_in_season==73)
				nrow(cutdown) 
					table(cutdown$herpes_zoster_vaccine)

						#uptake of 70.9%... probably pretty good
						#Quite difficult to determine exactly due to roll out
						#For reference: https://www.gov.uk/government/publications/herpes-zoster-shingles-immunisation-programme-2021-to-2022-evaluation-reports/shingles-vaccine-coverage-report-adults-eligible-from-april-to-december-2021-and-vaccinated-to-the-end-of-march-2022-england

#pneumococcal
	#Need an ever vaccinated column first
	#Subset out from both and merge on regstartdate and pneumococcal_vaccdate
	#if pneumococcal_vaccdate before regstartdate, add 1 to every row per patient in main dataset
		exta_pneumococcal_combined3_slim <- subset(exta_pneumococcal_combined3, select=c("patientid", "pneumococcal_vaccdate"))
		flu_vaccine_seasons10_slim <- subset(flu_vaccine_seasons10, select=c("patientid", "regstartdate"))
			flu_vaccine_seasons10_slim <- unique(flu_vaccine_seasons10_slim)
				#merge
					exta_pneumococcal_combined3_slim2 <- exta_pneumococcal_combined3_slim %>%
															inner_join(flu_vaccine_seasons10_slim, by="patientid")
						nrow(exta_pneumococcal_combined3_slim2) 
							exta_pneumococcal_combined3_slim2$comparison <- exta_pneumococcal_combined3_slim2$pneumococcal_vaccdate - as.Date(exta_pneumococcal_combined3_slim2$regstartdate)
								min(exta_pneumococcal_combined3_slim2$comparison) 
		
				#Subset out negative values
				exta_pneumococcal_combined3_negdays <- subset(exta_pneumococcal_combined3_slim2, comparison<0)
					nrow(exta_pneumococcal_combined3_negdays) 
	
	#Pre-vacc column - do large merge first, then add	
	flu_vaccine_seasons11 <- flu_vaccine_seasons10 %>%
								left_join(exta_pneumococcal_combined3, by=c("patientid", "flu_season"))
		nrow(flu_vaccine_seasons11) 					
	
	#Do a fill down for each patient as single vaccine
		flu_vaccine_seasons12 <- flu_vaccine_seasons11 %>% 
										dplyr::group_by(patientid) %>% 
										fill(c(87), .direction="down")
			#vaccinated in season column
			flu_vaccine_seasons12$pneumococcal_vaccinated_in_season <- ifelse(is.na(flu_vaccine_seasons12$pneumococcal_vaccinated_month), 0, 1)
			
			#Fill NAs with 0
			flu_vaccine_seasons12$pneumococcal_vaccine[is.na(flu_vaccine_seasons12$pneumococcal_vaccine)] <- 0


		#vacc prior to entry into dataset
			flu_vaccine_seasons12$prior_pneumococcal_vacc <- ifelse(flu_vaccine_seasons12$patientid %in% exta_pneumococcal_combined3_negdays$patientid, 1, 0)
				flu_vaccine_seasons12$pneumococcal_vaccine <- ifelse(flu_vaccine_seasons12$prior_pneumococcal_vacc==1, 1, flu_vaccine_seasons12$pneumococcal_vaccine)


	#Check up on whether close to uptake 
			cutdown2 <- subset(flu_vaccine_seasons12, select=c("patientid", "pneumococcal_vaccine"))
				cutdown2 <- unique(cutdown2)
					nrow(cutdown2) 
						cutdown2 <- aggregate(cutdown2$pneumococcal_vaccine, by=list(cutdown2$patientid), FUN=max)
							table(cutdown2$x)
								
	#For reference: https://www.gov.uk/government/publications/pneumococcal-polysaccharide-vaccine-ppv-vaccine-coverage-estimates

#re-order - fine where they are

#clean up
	rm(exta_herpes_zoster_combined)
	rm(exta_herpes_zoster_combined2)
	rm(exta_herpes_zoster_combined3)
	rm(exta_herpes_zoster_combined3_negdays)
	rm(exta_herpes_zoster_combined3_slim)
	rm(exta_herpes_zoster_combined3_slim2)
	rm(exta_herpes_zoster_medcode_merge)
	rm(exta_herpes_zoster_medcode_merge_slim)
	rm(exta_herpes_zoster_medcode_merge_slim2)
	rm(exta_herpes_zoster_prodcode_merge)
	rm(exta_herpes_zoster_prodcode_merge_slim)
	rm(exta_herpes_zoster_prodcode_merge_slim2)
	rm(exta_pneumococcal_combined)
	rm(exta_pneumococcal_combined2)
	rm(exta_pneumococcal_combined3)
	rm(exta_pneumococcal_combined3_negdays)
	rm(exta_pneumococcal_combined3_slim)
	rm(exta_pneumococcal_combined3_slim2)
	rm(exta_pneumococcal_medcode_merge)
	rm(exta_pneumococcal_medcode_merge_slim)
	rm(exta_pneumococcal_medcode_merge_slim2)
	rm(exta_pneumococcal_prodcode_merge)
	rm(exta_pneumococcal_prodcode_merge_slim)
	rm(flu_vaccine_seasons8)
	rm(flu_vaccine_seasons9)
	rm(flu_vaccine_seasons10)
	rm(flu_vaccine_seasons11)
	rm(flu_vaccine_seasons8_slim)
	rm(flu_vaccine_seasons10_slim)
	rm(script_batch1_pneumococcal_vaccine_slim)
	rm(script_batch1_rotavirus_vaccine_merge)
	rm(script_batch2_rotavirus_vaccine_merge)
	rm(script_batch2_pneumococcal_vaccine_slim)
	rm(script_batch3_rotavirus_vaccine_merge)
	rm(script_batch3_pneumococcal_vaccine_slim)
	rm(script_batch4_rotavirus_vaccine_merge)
	rm(script_batch4_pneumococcal_vaccine_slim)
	rm(script_extract1_batch1_rotavacc_merge)
	rm(script_extract1_batch2_rotavacc_merge)
	rm(script_extract1_batch3_rotavacc_merge)
	rm(script_extract1_batch4_rotavacc_merge)
		gc()

#save	
flu_vaccine_seasons12$prior_pneumococcal_vacc <- NULL
	tic()
		fwrite(flu_vaccine_seasons12, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE4.txt")
			toc() 

################################################################################################			
################################################################################################			
################################################################################################
#END			