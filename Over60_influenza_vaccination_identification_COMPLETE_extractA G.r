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
			chunk <- (n/4) + 1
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
		# obvs_exta_file1_batch1 <- as_tibble(read_fst(obvs_exta_file_list_batch1))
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
					obstype <- data.frame(obstype)
							
					#Factor variables
						#obstype$obstypeid <- as.factor(obstype$obstypeid)

					#Adjust column names
						names(obstype)[2] <- "obstype_description"
									
					#Merge with consults
						obvs_exta_file1_batch1 <- obvs_exta_file1_batch1 %>%
														left_join(obstype, by="obstypeid") 
							head(obvs_exta_file1_batch1)
							nrow(obvs_exta_file1_batch1)
		
	#INFLUENZA VACCINE MEDCODE MERGE HERE	
#influenza vaccine
tic()
	influenza_vaccinecodes <- vroom("P:\\APPLICATION\\APPENDIX_5B_INFLUENZA_VACCINATION_MEDICAL_CODES.txt")
		toc()
			influenza_vaccinecodes <- data.frame(influenza_vaccinecodes)
				str(influenza_vaccinecodes)
					head(influenza_vaccinecodes)
					nrow(influenza_vaccinecodes)
					
	#Minor cleaning
		names(influenza_vaccinecodes) <- tolower(names(influenza_vaccinecodes))
			influenza_vaccinecodes$influenza_vaccine <- 1	
			
	#Need to do some manual classifying of pandemic Vs. seasonal
		vaccterms <- data.frame(table(influenza_vaccinecodes$term))
		#	fwrite(vaccterms, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\medcode_vaccine_terms_to_update.csv")
		
	vaccterms2 <- fread("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_1\\medcode_vaccine_terms_updated.csv")
		vaccterms2 <- data.frame(vaccterms2)
	
	#Merge with influenza_vaccinecodes
		influenza_vaccinecodes2 <- merge(influenza_vaccinecodes, vaccterms2, by.x="term", by.y="Var1", all.x=TRUE)
	
	#Pandemic and seasonal merges
		influenza_vaccinecodes_seasonal <- subset(influenza_vaccinecodes2, seasonal_influenza_vaccine==1)
		influenza_vaccinecodes_pandemic <- subset(influenza_vaccinecodes2, seasonal_influenza_vaccine==0)
			influenza_vaccinecodes_pandemic$pandemic_influenza_vaccine <- 1
			#one deliberate drop - odd code which should have been ignored
	
	#SEASONAL
	#Merge with abcodes
		tic()
		script_batch1_influenza_vaccine_merge_seasonal <- obvs_exta_file1_batch1 %>%
														inner_join(influenza_vaccinecodes_seasonal[,c("medcodeid", "seasonal_influenza_vaccine","mah","vaccinetype","valency","production","adjuvant","live","acronym")], 
															by="medcodeid") 
			toc()
				nrow(script_batch1_influenza_vaccine_merge_seasonal)
				
	#Add immunisation
		batch1_influenza <-subset(obvs_exta_file1_batch1, medcodeid==11203012)
			batch1_influenza <- subset(batch1_influenza, obstype_description=="Immunisation")
				nrow(batch1_influenza) 
				
	#Add columns
			batch1_influenza$seasonal_influenza_vaccine <- 1
			batch1_influenza$mah <- "unknown"
			batch1_influenza$vaccinetype <- "unknown"
			batch1_influenza$valency <- "unknown"
			batch1_influenza$production <- "unknown"
			batch1_influenza$adjuvant <- "unknown"
			batch1_influenza$live <- "unknown"
			batch1_influenza$acronym <- "unknown"
	
	#bind with above
	script_batch1_influenza_vaccine_merge_seasonal <- rbind(script_batch1_influenza_vaccine_merge_seasonal, batch1_influenza)
	nrow(script_batch1_influenza_vaccine_merge_seasonal)
	
	#remove not needed objects
		rm(batch1_influenza)
		rm(obvs_exta_file1_batch1)
			gc()
	
	#batch2
	tic()
	file_list <- lapply(obvs_exta_file_list_batch2, read_fst)
obvs_exta_file1_batch2 <- 
bind_rows(file_list) %>% 
as_tibble()
	toc()
				#obvs_exta_file1_batch2 <- data.frame(obvs_exta_file1_batch2)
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

	
	#Merge with consults
	obvs_exta_file1_batch2$obstypeid <- as.character(obvs_exta_file1_batch2$obstypeid)
	obstype$obstypeid <- as.character(obstype$obstypeid)
		obvs_exta_file1_batch2 <- obvs_exta_file1_batch2 %>%
									left_join(obstype, by="obstypeid") 
							head(obvs_exta_file1_batch2)
							nrow(obvs_exta_file1_batch2) 
			
	#Merge with abcodes
		tic()
		script_batch2_influenza_vaccine_merge_seasonal <- obvs_exta_file1_batch2 %>%
														inner_join(influenza_vaccinecodes_seasonal[,c("medcodeid", "seasonal_influenza_vaccine","mah","vaccinetype","valency","production","adjuvant","live","acronym")], 
															by="medcodeid") 
			toc()
				nrow(script_batch2_influenza_vaccine_merge_seasonal)
				
	#Add immunisation
		batch2_influenza <-subset(obvs_exta_file1_batch2, medcodeid==11203012)
			batch2_influenza <- subset(batch2_influenza, obstype_description=="Immunisation")
				nrow(batch2_influenza) 
				
	# Add columns
			batch2_influenza$seasonal_influenza_vaccine <- 1
			batch2_influenza$mah <- "unknown"
			batch2_influenza$vaccinetype <- "unknown"
			batch2_influenza$valency <- "unknown"
			batch2_influenza$production <- "unknown"
			batch2_influenza$adjuvant <- "unknown"
			batch2_influenza$live <- "unknown"
			batch2_influenza$acronym <- "unknown"
	
	#bind with above
	script_batch2_influenza_vaccine_merge_seasonal <- rbind(script_batch2_influenza_vaccine_merge_seasonal, batch2_influenza)
	nrow(script_batch2_influenza_vaccine_merge_seasonal)
	
	#remove not needed objects
	#	rm(batch2_influenza)
		rm(obvs_exta_file1_batch2)
			gc()
		
	#batch3
	tic()
	file_list <- lapply(obvs_exta_file_list_batch3, read_fst)
obvs_exta_file1_batch3 <- 
bind_rows(file_list) %>% 
as_tibble()
	toc()
				#obvs_exta_file1_batch3 <- data.frame(obvs_exta_file1_batch3)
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

	
	#Merge with consults
	obvs_exta_file1_batch3$obstypeid <- as.character(obvs_exta_file1_batch3$obstypeid)
	obstype$obstypeid <- as.character(obstype$obstypeid)
		obvs_exta_file1_batch3 <- obvs_exta_file1_batch3 %>%
									left_join(obstype, by="obstypeid") 
							head(obvs_exta_file1_batch3)
							nrow(obvs_exta_file1_batch3) 
			
	#Merge with abcodes
		tic()
		script_batch3_influenza_vaccine_merge_seasonal <- obvs_exta_file1_batch3 %>%
														inner_join(influenza_vaccinecodes_seasonal[,c("medcodeid", "seasonal_influenza_vaccine","mah","vaccinetype","valency","production","adjuvant","live","acronym")], 
															by="medcodeid") 
			toc()
				nrow(script_batch3_influenza_vaccine_merge_seasonal)
				
	#Add immunisation
		batch3_influenza <-subset(obvs_exta_file1_batch3, medcodeid==11203012)
			batch3_influenza <- subset(batch3_influenza, obstype_description=="Immunisation")
				nrow(batch3_influenza)
				
	#Add columns
			batch3_influenza$seasonal_influenza_vaccine <- 1
			batch3_influenza$mah <- "unknown"
			batch3_influenza$vaccinetype <- "unknown"
			batch3_influenza$valency <- "unknown"
			batch3_influenza$production <- "unknown"
			batch3_influenza$adjuvant <- "unknown"
			batch3_influenza$live <- "unknown"
			batch3_influenza$acronym <- "unknown"
	
	#bind with above
	script_batch3_influenza_vaccine_merge_seasonal <- rbind(script_batch3_influenza_vaccine_merge_seasonal, batch3_influenza)
	nrow(script_batch3_influenza_vaccine_merge_seasonal)
	
	#remove not needed objects
		rm(batch3_influenza)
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

	
	#Merge with consults
	obvs_exta_file1_batch4$obstypeid <- as.character(obvs_exta_file1_batch4$obstypeid)
	obstype$obstypeid <- as.character(obstype$obstypeid)
		obvs_exta_file1_batch4 <- obvs_exta_file1_batch4 %>%
									left_join(obstype, by="obstypeid") 
							head(obvs_exta_file1_batch4)
							nrow(obvs_exta_file1_batch4) 
			
	#Merge with abcodes
		tic()
		script_batch4_influenza_vaccine_merge_seasonal <- obvs_exta_file1_batch4 %>%
														inner_join(influenza_vaccinecodes_seasonal[,c("medcodeid", "seasonal_influenza_vaccine","mah","vaccinetype","valency","production","adjuvant","live","acronym")], 
															by="medcodeid") 
			toc()
				nrow(script_batch4_influenza_vaccine_merge_seasonal)
				
	#Add immunisation
		batch4_influenza <-subset(obvs_exta_file1_batch4, medcodeid==11203012)
			batch4_influenza <- subset(batch4_influenza, obstype_description=="Immunisation")
				nrow(batch4_influenza) #0
				
	#Add columns
			batch4_influenza$seasonal_influenza_vaccine <- 1
			batch4_influenza$mah <- "unknown"
			batch4_influenza$vaccinetype <- "unknown"
			batch4_influenza$valency <- "unknown"
			batch4_influenza$production <- "unknown"
			batch4_influenza$adjuvant <- "unknown"
			batch4_influenza$live <- "unknown"
			batch4_influenza$acronym <- "unknown"
	
	#bind with above
	script_batch4_influenza_vaccine_merge_seasonal <- rbind(script_batch4_influenza_vaccine_merge_seasonal, batch4_influenza)
	nrow(script_batch4_influenza_vaccine_merge_seasonal)
	
	#remove not needed objects
		rm(batch4_influenza)
		rm(obvs_exta_file1_batch4)
			gc()
	
	#Merge flu vaccine datasets
		exta_combined_influenza_vaccine_seasonal <- rbind(script_batch1_influenza_vaccine_merge_seasonal,
															script_batch2_influenza_vaccine_merge_seasonal,
															script_batch3_influenza_vaccine_merge_seasonal,
															script_batch4_influenza_vaccine_merge_seasonal)
			nrow(exta_combined_influenza_vaccine_seasonal) 					
				exta_combined_influenza_vaccine_seasonal <- unique(exta_combined_influenza_vaccine_seasonal)
					nrow(exta_combined_influenza_vaccine_seasonal) 							
						exta_combined_influenza_vaccine_seasonal <- exta_combined_influenza_vaccine_seasonal[order(exta_combined_influenza_vaccine_seasonal$patid, exta_combined_influenza_vaccine_seasonal$obsdate, decreasing=FALSE),]
						#A lot more rows than previously? Interesting
						
	#Save it
		fwrite(exta_combined_influenza_vaccine_seasonal, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_medcode_seasonal_influenza_vaccine_TAKE2.txt")
		
#Clean up
	rm(script_batch1_influenza_vaccine_merge_seasonal)
	rm(script_batch2_influenza_vaccine_merge_seasonal)
	rm(script_batch3_influenza_vaccine_merge_seasonal)
	rm(script_batch4_influenza_vaccine_merge_seasonal)
	rm(medcode)
	rm(medcode_influenza)
	rm(obstype)
	rm(obstype_tab)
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

#MERGE INFLUENZA VACCINES HERE
#Influenza vaccines
tic()
	fluvacccodes <- vroom("P:\\APPLICATION\\APPENDIX_5A_INFLUENZA_VACCINATION_PRODUCT_CODES.txt")
		toc()
			#fluvacccodes <- data.frame(fluvacccodes)
				str(fluvacccodes)
					head(fluvacccodes)
					nrow(fluvacccodes) 
		
#Add missing vaccine
#prodcodes
		prodcode <- vroom("P:\\Aurum_Lookups_2021_12\\202112_EMISProductDictionary.txt")
					prodcode <- data.frame(prodcode)
							
						#Factor variables
							prodcode$ProdCodeId <- as.factor(prodcode$ProdCodeId)
							prodcode$dmid <- as.factor(prodcode$dmid)
							prodcode$BNFChapter <- as.factor(prodcode$BNFChapter)
						
					#Adjust column names
						names(prodcode)[1] <- "prodcodeid"
						
					#Lower case column names
						names(prodcode) <- tolower(names(prodcode))
						names(prodcode) <- gsub("[\\.]", "_", names(prodcode))
					
	missing_vaccine <- subset(prodcode, drugsubstancename=="Influenza virus surface antigens")
	
	#Bind with above
		names(fluvacccodes) <- tolower(names(fluvacccodes))
		names(fluvacccodes)[1] <- "term_from_emis"
		fluvacccodes$substancestrength <- NA		
			fluvacccodes2 <- rbind(fluvacccodes, missing_vaccine)
				nrow(fluvacccodes2) 
					fluvacccodes2 <- unique(fluvacccodes2)
						nrow(fluvacccodes2) 
		
	#Merge with abcodes
	drug_exta_file1_batch1$prodcodeid <- as.character(drug_exta_file1_batch1$prodcodeid)
		script_extracta_batch1_fluvacc_merge <- drug_exta_file1_batch1 %>%
										inner_join(fluvacccodes2, by="prodcodeid")
			str(script_extracta_batch1_fluvacc_merge)
					head(script_extracta_batch1_fluvacc_merge)
					nrow(script_extracta_batch1_fluvacc_merge) 			
						
			#OK so separate pandemic from seasonal flu vaccines
				#pandemic
					script_extracta_batch1_fluvacc_pandemic <- subset(script_extracta_batch1_fluvacc_merge, 
											productname=="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" | 
											productname=="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch1_fluvacc_pandemic) 
						
				#seasonal		
					script_extracta_batch1_fluvacc_seasonal <- subset(script_extracta_batch1_fluvacc_merge, 
											productname!="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" & 
											productname!="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch1_fluvacc_seasonal) 
								
				#Append vaccine type? Maybe easier to do offline		
						#reload
							seasonal_flu_products_updated <- fread("P:\\APPLICATION\\Seasonal_influenza_products_updated.csv")
					
						#merge
							script_extracta_batch1_fluvacc_seasonal2 <- merge(script_extracta_batch1_fluvacc_seasonal, seasonal_flu_products_updated, by="productname", all.x=TRUE)
								script_extracta_batch1_fluvacc_seasonal2 <- unique(script_extracta_batch1_fluvacc_seasonal2)
								nrow(script_extracta_batch1_fluvacc_seasonal2) 
		
	#clean up
		rm(drug_exta_file1_batch1)
		rm(script_extracta_batch1_fluvacc_seasonal)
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

#MERGE INFLUENZA VACCINES HERE
#Influenza vaccines
	#Merge
	drug_exta_file1_batch2$prodcodeid <- as.character(drug_exta_file1_batch2$prodcodeid)
		script_extracta_batch2_fluvacc_merge <- drug_exta_file1_batch2 %>%
										inner_join(fluvacccodes2, by="prodcodeid")
			str(script_extracta_batch2_fluvacc_merge)
					head(script_extracta_batch2_fluvacc_merge)
					nrow(script_extracta_batch2_fluvacc_merge) 						
						
			#OK so separate pandemic from seasonal flu vaccines
				#pandemic
					script_extracta_batch2_fluvacc_pandemic <- subset(script_extracta_batch2_fluvacc_merge, 
											productname=="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" | 
											productname=="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch2_fluvacc_pandemic) 
						
				#seasonal		
					script_extracta_batch2_fluvacc_seasonal <- subset(script_extracta_batch2_fluvacc_merge, 
											productname!="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" & 
											productname!="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch2_fluvacc_seasonal) 
								
						#merge
							script_extracta_batch2_fluvacc_seasonal2 <- merge(script_extracta_batch2_fluvacc_seasonal, seasonal_flu_products_updated, by="productname", all.x=TRUE)
								script_extracta_batch2_fluvacc_seasonal2 <- unique(script_extracta_batch2_fluvacc_seasonal2)
								nrow(script_extracta_batch2_fluvacc_seasonal2) 
								
#clean up
		rm(drug_exta_file1_batch2)
		rm(script_extracta_batch2_fluvacc_seasonal)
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

#MERGE INFLUENZA VACCINES HERE
#Influenza vaccines
	#Merge
	drug_exta_file1_batch3$prodcodeid <- as.character(drug_exta_file1_batch3$prodcodeid)
		script_extracta_batch3_fluvacc_merge <- drug_exta_file1_batch3 %>%
										inner_join(fluvacccodes2, by="prodcodeid")
			str(script_extracta_batch3_fluvacc_merge)
					head(script_extracta_batch3_fluvacc_merge)
					nrow(script_extracta_batch3_fluvacc_merge) 		
						
			#OK so separate pandemic from seasonal flu vaccines
				#pandemic
					script_extracta_batch3_fluvacc_pandemic <- subset(script_extracta_batch3_fluvacc_merge, 
											productname=="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" | 
											productname=="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch3_fluvacc_pandemic) 
						
				#seasonal		
					script_extracta_batch3_fluvacc_seasonal <- subset(script_extracta_batch3_fluvacc_merge, 
											productname!="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" & 
											productname!="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch3_fluvacc_seasonal)
								
						#merge
							script_extracta_batch3_fluvacc_seasonal2 <- merge(script_extracta_batch3_fluvacc_seasonal, seasonal_flu_products_updated, by="productname", all.x=TRUE)
								script_extracta_batch3_fluvacc_seasonal2 <- unique(script_extracta_batch3_fluvacc_seasonal2)
								nrow(script_extracta_batch3_fluvacc_seasonal2)
								
#clean up
		rm(drug_exta_file1_batch3)
		rm(script_extracta_batch3_fluvacc_seasonal)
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

#MERGE INFLUENZA VACCINES HERE
#Influenza vaccines
	#Merge
	drug_exta_file1_batch4$prodcodeid <- as.character(drug_exta_file1_batch4$prodcodeid)
		script_extracta_batch4_fluvacc_merge <- drug_exta_file1_batch4 %>%
										inner_join(fluvacccodes2, by="prodcodeid")
			str(script_extracta_batch4_fluvacc_merge)
					head(script_extracta_batch4_fluvacc_merge)
					nrow(script_extracta_batch4_fluvacc_merge) 					
						
			#OK so separate pandemic from seasonal flu vaccines
				#pandemic
					script_extracta_batch4_fluvacc_pandemic <- subset(script_extracta_batch4_fluvacc_merge, 
											productname=="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" | 
											productname=="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch4_fluvacc_pandemic) 
						
				#seasonal		
					script_extracta_batch4_fluvacc_seasonal <- subset(script_extracta_batch4_fluvacc_merge, 
											productname!="Celvapan (H1N1) vaccine (whole virion, Vero cell derived, inactivated) suspension for injection" & 
											productname!="Pandemrix vaccine emulsion and suspension for emulsion for injection")
						nrow(script_extracta_batch4_fluvacc_seasonal) 
								
						#merge
							script_extracta_batch4_fluvacc_seasonal2 <- merge(script_extracta_batch4_fluvacc_seasonal, seasonal_flu_products_updated, by="productname", all.x=TRUE)
								script_extracta_batch4_fluvacc_seasonal2 <- unique(script_extracta_batch4_fluvacc_seasonal2)
								nrow(script_extracta_batch4_fluvacc_seasonal2) 
								
#clean up
		rm(drug_exta_file1_batch4)
		rm(script_extracta_batch4_fluvacc_seasonal)
			gc()
		

	#pandemic flu vacc merge
			script_extracta_fluvacc_pandemic <- rbind(script_extracta_batch1_fluvacc_pandemic, script_extracta_batch2_fluvacc_pandemic,
													script_extracta_batch3_fluvacc_pandemic, script_extracta_batch4_fluvacc_pandemic)
			nrow(script_extracta_fluvacc_pandemic) 
			length(unique(script_extracta_fluvacc_pandemic$patid)) 
	
		fwrite(script_extracta_fluvacc_pandemic, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_pandemic_influenza_vaccines_TAKE2.txt")
	
	#seasonal flu vacc merge
		script_extracta_fluvacc_seasonal <- rbind(script_extracta_batch1_fluvacc_seasonal2, script_extracta_batch2_fluvacc_seasonal2,
													script_extracta_batch3_fluvacc_seasonal2, script_extracta_batch4_fluvacc_seasonal2)
			nrow(script_extracta_fluvacc_seasonal) 
			length(unique(script_extracta_fluvacc_seasonal$patid)) 
	
		fwrite(script_extracta_fluvacc_seasonal, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccines_TAKE2.txt")

	#clean up
	rm(script_extracta_batch1_fluvacc_merge)
	rm(script_extracta_batch1_fluvacc_seasonal2)
	rm(script_extracta_batch2_fluvacc_merge)
	rm(script_extracta_batch2_fluvacc_seasonal2)
	rm(script_extracta_batch3_fluvacc_merge)
	rm(script_extracta_batch3_fluvacc_seasonal2)
	rm(script_extracta_batch4_fluvacc_merge)
	rm(script_extracta_batch4_fluvacc_seasonal2)
	rm(script_extracta_fluvacc_seasonal)
		gc()

#Final thing before implementation - how do drugissue and observation immunisations compare?
	#Example patient?
	#drug issue
	tic()
	flu_vacc_drugissue <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccines_TAKE2.txt")
		toc()
		nrow(flu_vacc_drugissue) 
	
	#medcodes - observations
	tic()
	flu_vacc_obs <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_medcode_seasonal_influenza_vaccine_TAKE2.txt")
		toc()
		nrow(flu_vacc_obs) 
		
#Let's really simplify - patientid, flu_season, vaccine presence
	#drug issues
	flu_vacc_drugissue_cut <- subset(flu_vacc_drugissue, select=c("patid","issuedate"))
		flu_vacc_drugissue_cut <- unique(flu_vacc_drugissue_cut)
			nrow(flu_vacc_drugissue_cut)
				names(flu_vacc_drugissue_cut) <- c("patientid", "vaccdate")

	#observations
	flu_vacc_obs_cut <- subset(flu_vacc_obs, select=c("patid","obsdate"))
		flu_vacc_obs_cut <- unique(flu_vacc_obs_cut)
			nrow(flu_vacc_obs_cut) 
					names(flu_vacc_obs_cut) <- c("patientid", "vaccdate")
	
	#rbind
		flu_combined <- rbind(flu_vacc_drugissue_cut, flu_vacc_obs_cut)
			nrow(flu_combined) 
				flu_combined <- unique(flu_combined)
					nrow(flu_combined) 
		 
		#order
		flu_combined <- flu_combined[order(flu_combined$patientid, flu_combined$vaccdate, decreasing=FALSE),]
			
		#Flu season
		flu_combined$vaccdate <- as.Date(flu_combined$vaccdate)
		flu_combined$vaccdate_year <- format(flu_combined$vaccdate, "%Y")
			flu_combined$vaccdate_season_split <- strftime(flu_combined$vaccdate, format="2012-%m-%d")
				flu_combined$vaccdate_new_season <- ifelse(flu_combined$vaccdate_season_split<="2012-08-31", as.numeric(flu_combined$vaccdate_year)-1, as.numeric(flu_combined$vaccdate_year))
					flu_combined$flu_season <- paste(flu_combined$vaccdate_new_season, "season", sep="_")
						flu_combined$flu_vaccinated_month <- format(flu_combined$vaccdate, "%m")
	#remove columns
	flu_combined$vaccdate_year <- NULL
	flu_combined$vaccdate_season_split <- NULL
	flu_combined$vaccdate_new_season <- NULL
			
	#flu_combined_simplified
		flu_combined_simplified <- subset(flu_combined, select=c("patientid", "flu_season"))
			flu_combined_simplified$flu_vaccinated <- 1
				flu_combined_simplified <- unique(flu_combined_simplified)
					nrow(flu_combined_simplified) 
	
	#order
		flu_combined_simplified <- flu_combined_simplified[order(flu_combined_simplified$patientid, flu_combined_simplified$flu_season, decreasing=FALSE),]
			length(unique(flu_combined_simplified$patientid)) 
				#because on FACE of it, 84% of patients have at least 1 flu vaccine by this measure
	
	#Save this files
		fwrite(flu_combined, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_exposures_combined.txt")
		fwrite(flu_combined_simplified, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_exposures_combined_simplified.txt")

	#Clean up
		rm(flu_vacc_drugissue)
		rm(flu_vacc_obs)
		rm(flu_vacc_drugissue_cut)
		rm(flu_vacc_obs_cut)
			gc()
				#R restart after patient file + save
								
	#Start patient from the beginning too
	#PATIENT
	tic()
patient_exta <- read_fst("P:/CPRD_over_sixty_raw_datasets/bsab_exta/Patient/patient_exta.fst") %>%
  as_tibble()
toc()
				nrow(patient_exta) 
					names(patient_exta)
						length(unique(patient_exta$patid)) 
						length(unique(patient_exta$pracid)) 
						length(unique(patient_exta$usualgpstaffid)) 
 
		#Merge in gender
			gender <- vroom("P:\\Aurum_Lookups_2021_12\\Gender.txt")
				gender <- data.frame(gender)
					patient_exta <- merge(patient_exta, gender, by.x="gender", by.y="genderid", all.x=TRUE)
						head(patient_exta)
						nrow(patient_exta) 
							#Delete redundant jobcatid column
								patient_exta$gender <- NULL
									names(patient_exta)[12] <- "gender"
									
	#Rename columns
			names(patient_exta)[1] <- "patientid"
									
	#Merge in patient type
			pttype <- vroom("P:\\Aurum_Lookups_2021_12\\PatientType.txt")
				pttype <- data.frame(pttype)
					patient_exta <- merge(patient_exta, pttype, by="patienttypeid", all.x=TRUE)
						head(patient_exta)
						nrow(patient_exta) 
							#Delete redundant jobcatid column
								patient_exta$patienttypeid <- NULL
									names(patient_exta)[12] <- "patienttype"
		
	#Select only 'Regular' patients? 274776 of 274804
	#Good argument to remove 'Temporary' and 'walk-in' as implies partial record
		#Select regular
		patient_exta <- subset(patient_exta, patienttype=="Regular")
			nrow(patient_exta) 

	#Cleaning
	patient_exta$mob <- NULL
	patient_exta$emis_ddate <- NULL
		
	#Fix dates		
		patient_exta$regstartdate <- dmy(patient_exta$regstartdate)
		patient_exta$regenddate <- dmy(patient_exta$regenddate)
		patient_exta$cprd_ddate <- dmy(patient_exta$cprd_ddate)
	
	#Select acceptable patients only, then delete acceptable column
		#only 53 not acceptable - remove
			patient_exta <- subset(patient_exta, acceptable==1)
				nrow(patient_exta) 
	
					
	#flu season
		flu_season <- data.frame(flu_season=c("2000_season", "2001_season",
												"2002_season", "2003_season",
												"2004_season", "2005_season",
												"2006_season", "2007_season",
												"2008_season", "2009_season",
												"2010_season", "2011_season",
												"2012_season", "2013_season",
												"2014_season", "2015_season",
												"2016_season", "2017_season",
												"2018_season", "2019_season",
												"2020_season"))
						
						#Multiply patientids by number of flu seasons	
							pt_multiply <- 	data.frame(patient_exta[rep(seq_len(nrow(patient_exta)),times=nrow(flu_season)),])
								names(pt_multiply)[1] <- "patientid"
									pt_multiply <- as.data.frame(pt_multiply[order(pt_multiply$patientid, decreasing=FALSE),])			
										names(pt_multiply)[1] <- "patientid"
						
						#Multiply observation month-years by number of patient ids
							flu_multiply <- data.frame(flu_season[rep(seq_len(nrow(flu_season)),times=nrow(patient_exta)),])
								names(flu_multiply)[1] <- "flu_season"
						
						#Merge with comorbidity and flu at risk dataset					
						#Then find NAs for both comorbidity and flu at risk and remove those rows					
						#Every other partial NA gets converted to a 0
					
						#Bind both together
							pt_flu_season_list <- cbind(pt_multiply, flu_multiply)
								pt_flu_season_list$flu_season <- as.character(pt_flu_season_list$flu_season)
							
	#So have NAs in various places, aim now is to define registration and death per patient
		#So need regstartdate, regenddate and cprd_ddate
			patient_exta_cut <- subset(patient_exta, select=c("patientid",
														"regstartdate", "regenddate", "cprd_ddate"))
				patient_exta_cut <- unique(patient_exta_cut)
					nrow(patient_exta_cut) 
								
						#Add in flu_season to each column	
						#regstartdate
						patient_exta_cut$regstart_year <- format(patient_exta_cut$regstartdate, "%Y")
							patient_exta_cut$regstart_season_split <- strftime(patient_exta_cut$regstartdate, format="2012-%m-%d")
								patient_exta_cut$regstart_new_season <- ifelse(patient_exta_cut$regstart_season_split<="2012-08-31", as.numeric(patient_exta_cut$regstart_year)-1, as.numeric(patient_exta_cut$regstart_year))
									patient_exta_cut$regstart_flu_season <- paste(patient_exta_cut$regstart_new_season, "season", sep="_")
							#remove columns
								patient_exta_cut$regstart_season_split <- NULL
								patient_exta_cut$regstart_new_season <- NULL
						
						#regenddate
						patient_exta_cut$regend_year <- format(patient_exta_cut$regenddate, "%Y")
							patient_exta_cut$regend_season_split <- strftime(patient_exta_cut$regenddate, format="2012-%m-%d")
								patient_exta_cut$regend_new_season <- ifelse(patient_exta_cut$regend_season_split<="2012-08-31", as.numeric(patient_exta_cut$regend_year)-1, as.numeric(patient_exta_cut$regend_year))
									patient_exta_cut$regend_flu_season <- paste(patient_exta_cut$regend_new_season, "season", sep="_")
						#remove columns
								patient_exta_cut$regend_season_split <- NULL
								patient_exta_cut$regend_new_season <- NULL
						
						#cprd_deathdate
						patient_exta_cut$cprd_death_year <- format(patient_exta_cut$cprd_ddate, "%Y")
							patient_exta_cut$cprd_death_season_split <- strftime(patient_exta_cut$cprd_ddate, format="2012-%m-%d")
								patient_exta_cut$cprd_death_new_season <- ifelse(patient_exta_cut$cprd_death_season_split<="2012-08-31", as.numeric(patient_exta_cut$cprd_death_year)-1, as.numeric(patient_exta_cut$cprd_death_year))
									patient_exta_cut$cprd_death_flu_season <- paste(patient_exta_cut$cprd_death_new_season, "season", sep="_")
						#remove columns
								patient_exta_cut$cprd_death_season_split <- NULL
								patient_exta_cut$cprd_death_new_season <- NULL
						
						#Merge dataset with flu_at_risk_comorbid_merges_cutdown2
							pt_flu_season_list2 <- pt_flu_season_list %>%
														left_join(patient_exta_cut, by="patientid") 
					
							#Extract flu_season_year
							pt_flu_season_list2$flu_season_year <- gsub("_season", "", pt_flu_season_list2$flu_season)
							
							#IF regstart_year is equal to or less than flu season year, Include							
								pt_flu_season_list2$regstart_include <- ifelse(pt_flu_season_list2$regstart_year<=pt_flu_season_list2$flu_season_year,1,0)
														
							#IF regend_year is greater than flu season year, exclude
								pt_flu_season_list2$regend_include <- ifelse(pt_flu_season_list2$regend_year>=pt_flu_season_list2$flu_season_year,1,0)
								
							#IF cprd_death_year is greater than flu season year, exclude
								pt_flu_season_list2$cprd_death_include <- ifelse(pt_flu_season_list2$cprd_death_year>=pt_flu_season_list2$flu_season_year,1,0)
									length(unique(pt_flu_season_list2$patientid)) 
	
							#If regend_year or cprd_death_year are NA, then be default should be 1
							pt_flu_season_list2$regend_include <- ifelse(is.na(pt_flu_season_list2$regend_include), 1, pt_flu_season_list2$regend_include)
							pt_flu_season_list2$cprd_death_include <- ifelse(is.na(pt_flu_season_list2$cprd_death_include), 1, pt_flu_season_list2$cprd_death_include)
		
		#remove 0s from columns above	
							pt_flu_season_list2 <- subset(pt_flu_season_list2, regstart_include==1)
								nrow(pt_flu_season_list2) 
								length(unique(pt_flu_season_list2$patientid)) 
							pt_flu_season_list2 <- subset(pt_flu_season_list2, regend_include==1)
								nrow(pt_flu_season_list2) 
								length(unique(pt_flu_season_list2$patientid)) 						
							pt_flu_season_list2 <- subset(pt_flu_season_list2, cprd_death_include==1)
								nrow(pt_flu_season_list2) 
								length(unique(pt_flu_season_list2$patientid)) 
						
						#remove now unnecessary columns
							#Keep precise dates for reference
								pt_flu_season_list2$yob.y <- NULL
								pt_flu_season_list2$regstart_year <- NULL
								pt_flu_season_list2$regstart_flu_season <- NULL
								pt_flu_season_list2$regend_year <- NULL
								pt_flu_season_list2$regend_flu_season <- NULL
								pt_flu_season_list2$cprd_death_year <- NULL
								pt_flu_season_list2$cprd_death_flu_season <- NULL
								pt_flu_season_list2$regstart_include <- NULL
								pt_flu_season_list2$regend_include <- NULL
								pt_flu_season_list2$cprd_death_include <- NULL
						
						#Whatever remains after this process gets zeroed
							#pt_flu_season_list2[is.na(pt_flu_season_list2)] <- 0 #This creates a 1970 default date... why?
						
						#Don't forget age in season too						
							pt_flu_season_list2$age_in_season <- as.numeric(pt_flu_season_list2$flu_season_year) - pt_flu_season_list2$yob
										pt_flu_season_list2$flu_season_year <- NULL
	
	#Tidy up dataset
		pt_flu_season_list2$regstartdate.y <- NULL
		pt_flu_season_list2$regenddate.y <- NULL
		pt_flu_season_list2$cprd_ddate.y <- NULL
		pt_flu_season_list2$acceptable <- NULL
		pt_flu_season_list2$usualgpstaffid <- NULL
		pt_flu_season_list2$patienttype <- NULL
			names(pt_flu_season_list2) <- gsub("[\\.]x", "", names(pt_flu_season_list2))
	
	#Save file
		fwrite(pt_flu_season_list2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_patient_seasons.txt")
	
	#Clean up
		rm(flu_multiply)
		rm(gender)
		rm(patient_exta)
		rm(patient_exta_cut)
		rm(pt_flu_season_list)
			gc()
					
	#####################################################
	#CLOSE R, open, reload datasets
	flu_combined_simplified <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_exposures_combined_simplified.txt")
	pt_flu_season_list2 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_patient_seasons.txt")
	flu_combined <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_exposures_combined.txt")
	
	#NOW let's merge in the above with flu vaccine status
		#keep simple
			exta_flu_vacc_combined3 <- subset(flu_combined_simplified, select=c("patientid","flu_season","flu_vaccinated"))
				exta_flu_vacc_combined3 <- unique(exta_flu_vacc_combined3) 
					exta_flu_vacc_combined3$flu_vaccinated <- 1
						nrow(exta_flu_vacc_combined3) 
						
	pt_flu_season_list_merged <- merge(pt_flu_season_list2, exta_flu_vacc_combined3, by=c("patientid","flu_season"), all.x=TRUE)
		nrow(pt_flu_season_list2) 
		nrow(pt_flu_season_list_merged) 
		length(unique(pt_flu_season_list_merged$patientid)) 
		
	#0 NAs
	pt_flu_season_list_merged$flu_vaccinated[is.na(pt_flu_season_list_merged$flu_vaccinated)] <- 0	
		
	#Clean up
		rm(exta_flu_vacc_combined3)
		rm(flu_combined_simplified)
		rm(pt_flu_season_list2)
		rm(pttype)
			gc()		
		
	##############################################################		
	#SAVE POINT
	#Save existing dataset - potential memory issues below, saves going back over self
		fwrite(pt_flu_season_list_merged, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_STAGE1.txt")

	##############################################################		
	
	#Sense checking below - further data prep after	
	
	#NOW let's looks at what happens!
		#Over 65s
		pt_flu_season_list_merged_over65 <- subset(pt_flu_season_list_merged, age_in_season>=65)
			nrow(pt_flu_season_list_merged_over65) 
			length(unique(pt_flu_season_list_merged_over65$patientid)) 
				
		#wide
			pt_flu_season_list_merged_over65_wide <- subset(pt_flu_season_list_merged_over65, select=c("patientid", "flu_season", "flu_vaccinated"))
				pt_flu_season_list_merged_over65_wide <- unique(pt_flu_season_list_merged_over65_wide)
					nrow(pt_flu_season_list_merged_over65_wide) 					
			pt_flu_season_list_merged_over65_wide <- pt_flu_season_list_merged_over65_wide[order(pt_flu_season_list_merged_over65_wide$flu_season, decreasing=FALSE),]		
				pt_flu_season_list_merged_over65_wide <- reshape(pt_flu_season_list_merged_over65_wide, direction="wide", idvar="patientid", timevar="flu_season")
					names(pt_flu_season_list_merged_over65_wide) <- gsub("flu_vaccinated[\\.]", "f", names(pt_flu_season_list_merged_over65_wide))
						pt_flu_season_list_merged_over65_wide <- pt_flu_season_list_merged_over65_wide[order(pt_flu_season_list_merged_over65_wide$patientid, decreasing=FALSE),]		
	
		nrow(pt_flu_season_list_merged_over65_wide) 
		length(unique(pt_flu_season_list_merged_over65_wide$patientid)) 
		table(pt_flu_season_list_merged_over65_wide$f2016_season)
			#Get 72.1 - reported uptake in 65+s was 70.5, so pretty close (hooray!)
		table(pt_flu_season_list_merged_over65_wide$f2019_season)


#Let's try a little varbin
	pt_flu_season_list_merged_over65_varbin <- subset(pt_flu_season_list_merged_over65, select=c("patientid", "pracid", "flu_season", "flu_vaccinated"))	
		pt_flu_season_list_merged_over65_split <- split(pt_flu_season_list_merged_over65_varbin, pt_flu_season_list_merged_over65_varbin$flu_season)
		new_names <-c ("over_65_2000_season", "over_65_2001_season", "over_65_2002_season","over_65_2003_season", "over_65_2004_season", "over_65_2005_season",
						"over_65_2006_season", "over_65_2007_season", "over_65_2008_season","over_65_2009_season", "over_65_2010_season", "over_65_2011_season",
						"over_65_2012_season", "over_65_2013_season", "over_65_2014_season","over_65_2015_season", "over_65_2016_season", "over_65_2017_season",
						"over_65_2018_season", "over_65_2019_season", "over_65_2020_season")
			for (i in 1:length(pt_flu_season_list_merged_over65_split)) {
				assign(new_names[i], pt_flu_season_list_merged_over65_split[[i]])
					}
			#These should now have no NAs

	#Would be useful to have dataset size and varbin here
		#do a loop of nrow
		new_names_list <-list(over_65_2000_season, over_65_2001_season, over_65_2002_season,over_65_2003_season, over_65_2004_season, over_65_2005_season,
						over_65_2006_season, over_65_2007_season, over_65_2008_season,over_65_2009_season, over_65_2010_season, over_65_2011_season,
						over_65_2012_season, over_65_2013_season, over_65_2014_season,over_65_2015_season, over_65_2016_season, over_65_2017_season,
						over_65_2018_season, over_65_2019_season, over_65_2020_season)
							#nrow
								season_nrow <- lapply(new_names_list, function(i) nrow(i))	#works	
									season_nrow <- as.data.frame(do.call(rbind, season_nrow))
										season_nrow <- cbind(new_names, season_nrow)
											names(season_nrow) <- c("season", "unique_patients")
											
							#unique patients
								unique_prac <- lapply(new_names_list, function(i) length(unique(i[,"pracid"])))
									unique_prac <- as.data.frame(do.call(rbind, unique_prac))
										unique_prac <- cbind(new_names, unique_prac)
											names(unique_prac) <- c("season", "unique_practices")
												#should be same as nrow - it is :)

							#varbin on vaccinated by season											
							vacc_propn <- lapply(new_names_list, function(i) multi_varbin(data=i, aggby='pracid', columns=c(4))) #something is happening... maybe test on one object first?
								vacc_propn <- as.data.frame(do.call(rbind, vacc_propn))
									vacc_propn <- na.omit(vacc_propn)
										vacc_propn <- subset(vacc_propn, Variable!="Freq")					
											vacc_propn <- cbind(new_names, vacc_propn)
												names(vacc_propn) <- c("season", "vaccinated_propn", "varp", "lower", "upper", "Variable")
													vacc_propn
														
							#bind
								exta_bound_res <- cbind(vacc_propn, season_nrow, by="season")
								exta_bound_res <- cbind(exta_bound_res, unique_prac, by="season")		
									fwrite(exta_bound_res, "P:\\CPRD_over_sixty_results\\test_results\\exta_influenza_vaccine_uptake.csv")

	#Selection of vaccine if multiple in a season - earliest date first?	
			flu_combined <- flu_combined[order(flu_combined$patientid, flu_combined$vaccdate, decreasing=FALSE),]
				flu_combined2 <- data.table(flu_combined)
					flu_combined3 <- flu_combined2[,myorder :=1:.N, by= .(patientid, flu_season)]
						flu_combined4 <- subset(flu_combined3, myorder==1)
							nrow(flu_combined4) 
								flu_combined4$myorder <- NULL
									names(flu_combined4)[2] <- "earliest_flu_vacc_date"
									
	#Select relevant flu seasons alone
	flu_season$include <- 1
		flu_combined4 <- flu_combined4 %>%
								left_join(flu_season, by="flu_season")
			flu_combined4 <- subset(flu_combined4, include==1)
				nrow(flu_combined4) 
					flu_combined4$include <- NULL
													
	#Also consider an indicator of time of vaccine since start of season
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season"),
										season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01")))
		#merge
		flu_combined5 <- flu_combined4 %>%
								left_join(flu_season_tab, by="flu_season")
			nrow(flu_combined5) 

				#day since season start
					flu_combined5$flu_vacc_days_since_season_start <- as.Date(flu_combined5$earliest_flu_vacc_date) - flu_combined5$season_start
						flu_combined5$flu_vacc_days_since_season_start <- sub(" days", "", flu_combined5$flu_vacc_days_since_season_start)
							flu_combined5$flu_vacc_days_since_season_start <- as.numeric(flu_combined5$flu_vacc_days_since_season_start)
								summ_se_tab_full(flu_combined5$flu_vacc_days_since_season_start)

										flu_combined5$season_start <- NULL
						
		#vaccine adoption timing classification
			#Look at adoption variation between seasons	
				season_adopt <- do.call(data.frame, aggregate(flu_combined5$flu_vacc_days_since_season_start, by=list(flu_combined5$flu_season), FUN=summ_se_tab_full))
					names(season_adopt) <- gsub("x[\\.]", "", names(season_adopt))
					names(season_adopt)[1] <- "flu_season"	
					season_adopt <- data.frame(season_adopt)			
						fwrite(season_adopt, "P:\\CPRD_over_sixty_results\\test_results\\exta_flu_vacc_season_adoption.csv")
			
		#reload to get rid of nested list thing	
			season_adopt <- fread("P:\\CPRD_over_sixty_results\\test_results\\exta_flu_vacc_season_adoption.csv")
		
		#Merge into dataset
			flu_combined5 <- flu_combined5 %>%
								left_join(season_adopt[,c("flu_season", "median")], by="flu_season")
				names(flu_combined5)[6] <- "median_season_flu_vacc_adopt_time"
					
		#individual flu vacc adoption lag			
			flu_combined5$individual_flu_vacc_adopt_lag <- flu_combined5$flu_vacc_days_since_season_start - flu_combined5$median_season_flu_vacc_adopt_time
				summ_se_tab_full(flu_combined5$individual_flu_vacc_adopt_lag)

		
		#Merge into dataset
			pt_flu_season_list_merged2 <- pt_flu_season_list_merged %>%
											left_join(flu_combined5, by=c("patientid", "flu_season"))
				nrow(pt_flu_season_list_merged2) 	

		#Clean up
			rm(flu_combined)
			rm(flu_combined2)
			rm(flu_combined3)
			rm(flu_combined4)
			rm(pt_flu_season_list_merged)
			rm(pt_flu_season_list_merged_over65)
				gc()

			#Save existing dataset - potential memory issues below, saves going back over self
				fwrite(pt_flu_season_list_merged2, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_STAGE2.txt")

		#CLOSE AND RE-OPEN R
			#pt_flu_season_list_merged2 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_STAGE2.txt")

		#What about by season and pracid?
				pt_flu_season_list_merged_no_na <- subset(pt_flu_season_list_merged2, flu_vaccinated==1)				
					prac_season_adopt <- do.call(data.frame, aggregate(pt_flu_season_list_merged_no_na$flu_vacc_days_since_season_start, by=list(pt_flu_season_list_merged_no_na$flu_season, pt_flu_season_list_merged_no_na$pracid), FUN=summ_se_tab_full))
						names(prac_season_adopt) <- gsub("x[\\.]", "", names(prac_season_adopt))
						names(prac_season_adopt)[1] <- "flu_season"	
						names(prac_season_adopt)[2] <- "pracid"	
							prac_season_adopt <- data.frame(prac_season_adopt)			
								fwrite(prac_season_adopt, "P:\\CPRD_over_sixty_results\\test_results\\exta_flu_vacc_practice_season_adoption.csv")
								
			#reload to get rid of nested list thing	
			prac_season_adopt <- fread("P:\\CPRD_over_sixty_results\\test_results\\exta_flu_vacc_practice_season_adoption.csv")
	
		#Merge into dataset
			pt_flu_season_list_merged3 <- pt_flu_season_list_merged2 %>%
								left_join(prac_season_adopt[,c("pracid", "flu_season", "median")], by=c("pracid", "flu_season"))
				names(pt_flu_season_list_merged3)[16] <- "median_practice_season_flu_vacc_adopt_time"
					
		#individual flu vacc adoption lag			
			pt_flu_season_list_merged3$individual_practice_flu_vacc_adopt_lag <- pt_flu_season_list_merged3$flu_vacc_days_since_season_start - pt_flu_season_list_merged3$median_practice_season_flu_vacc_adopt_time
				pt_flu_season_list_merged_no_na2 <- subset(pt_flu_season_list_merged3, flu_vaccinated==1)									
					summ_se_tab_full(pt_flu_season_list_merged_no_na2$individual_practice_flu_vacc_adopt_lag)

			
	#FLU VACC PRIOR TO AGE ELIGIBILITY
		#Split into <65 and 65<= datasets
			pt_flu_season_list_merged_under65 <- subset(pt_flu_season_list_merged3, age_in_season<65)
				nrow(pt_flu_season_list_merged_under65) 
			pt_flu_season_list_merged_65over <- subset(pt_flu_season_list_merged3, age_in_season>=65) 
				nrow(pt_flu_season_list_merged_65over) 
				
			#Subset under65 datset to vaccine = 1 only	

			#What columns do we want?
				#Presence of at least 1 flu vacc prior to age eligibility
					under65_pt_list <- subset(pt_flu_season_list_merged_under65,flu_vaccinated==1)
						nrow(under65_pt_list) 
							under65_pt_list <- subset(under65_pt_list, select=c("patientid"))
								under65_pt_list <- unique(under65_pt_list)
									nrow(under65_pt_list) 
										under65_pt_list$flu_vaccinated_under_65 <- 1
											#merge in 
												pt_flu_season_list_merged_65over2 <- merge(pt_flu_season_list_merged_65over, under65_pt_list, by="patientid", all.x=TRUE)
													nrow(pt_flu_season_list_merged_65over2) 
														pt_flu_season_list_merged_65over2 <- pt_flu_season_list_merged_65over2[order(pt_flu_season_list_merged_65over2$patientid, pt_flu_season_list_merged_65over2$flu_season, decreasing=FALSE),]
															pt_flu_season_list_merged_65over2$flu_vaccinated_under_65[is.na(pt_flu_season_list_merged_65over2$flu_vaccinated_under_65)] <- 0
																table(pt_flu_season_list_merged_65over2$flu_vaccinated_under_65)
																		#multiple rows, but suggests pts in minority

				#Presence of flu vacc in season prior to age eligibility
					#repeat above, but more restrictive
					pt64_list <- subset(pt_flu_season_list_merged_under65,flu_vaccinated==1)
						pt64_list <- subset(pt64_list, age_in_season==64)
							nrow(pt64_list) 
							pt64_list <- subset(pt64_list, select=c("patientid"))
								pt64_list <- unique(pt64_list)
									nrow(pt64_list) 
										pt64_list$flu_vaccinated_at_64 <- 1
											#merge in 
												pt_flu_season_list_merged_65over3 <- merge(pt_flu_season_list_merged_65over2, pt64_list, by="patientid", all.x=TRUE)
													nrow(pt_flu_season_list_merged_65over3) 
														pt_flu_season_list_merged_65over3 <- pt_flu_season_list_merged_65over3[order(pt_flu_season_list_merged_65over3$patientid, pt_flu_season_list_merged_65over3$flu_season, decreasing=FALSE),]
															pt_flu_season_list_merged_65over3$flu_vaccinated_at_64[is.na(pt_flu_season_list_merged_65over3$flu_vaccinated_at_64)] <- 0
																table(pt_flu_season_list_merged_65over3$flu_vaccinated_at_64)

																		#multiple rows, but suggests pts in minority

				#Think number of vaccines prior to eligibility is irrelevant (too much detail)
					#leave this out
				
#Indicator of available days within a season (for registrations and deaths)
	#There are some deaths in wrong season (too permissive above), use these calculations to screen out those occasions
	
	#So what is the logic here?
		#have start of season date for every included season
		#IF regstartdate BEFORE start of season = 365
		#AND
		#IF regenddate AND cprd_ddate is NA = 365
			#IF regstartdate AFTER start of season, regstartdate - start of season = x
			#IF regenddate OR cprd_ddate in season, earliest date - start of season = year
				flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season"),
										season_start=as.Date(c("2000-09-01","2001-09-01","2002-09-01","2003-09-01","2004-09-01",
														"2005-09-01","2006-09-01","2007-09-01","2008-09-01","2009-09-01",
														"2010-09-01","2011-09-01","2012-09-01","2013-09-01","2014-09-01",
														"2015-09-01","2016-09-01","2017-09-01","2018-09-01","2019-09-01",
														"2020-09-01")),
										season_end=as.Date(c("2001-08-31","2002-08-31","2003-08-31","2004-08-31","2005-08-31",
														"2006-08-31","2007-08-31","2008-08-31","2009-08-31","2010-08-31",
														"2011-08-31","2012-08-31","2013-08-31","2014-08-31","2015-08-31",
														"2016-08-31","2017-08-31","2018-08-31","2019-08-31","2020-08-31",
														"2021-08-31")))
	
			#Maybe need some logic splitting here
				#Let's start with regstartdate
				pt_flu_season_list_merged_65over3 <- merge(pt_flu_season_list_merged_65over3, flu_season_tab, by="flu_season", all.x=TRUE)
					pt_flu_season_list_merged_65over3$registered_in_season <- ifelse(as.Date(pt_flu_season_list_merged_65over3$regstartdate) >= pt_flu_season_list_merged_65over3$season_start, 1, 0)

							pt_flu_season_list_merged_65over3$time_in_season <- ifelse(pt_flu_season_list_merged_65over3$registered_in_season==1, 365 - (as.Date(pt_flu_season_list_merged_65over3$regstartdate) - as.Date(pt_flu_season_list_merged_65over3$season_start)), NA)

				#end of registration
					#Find minimum date of both columns, calculate from this
						pt_flu_season_list_merged_65over3 <- transform(pt_flu_season_list_merged_65over3, minimum_regenddate = do.call(pmin, c(pt_flu_season_list_merged_65over3[c("regenddate", "cprd_ddate")], na.rm=TRUE)))
				
					#Need a season end date too, then focus is on if minimum_regenddate is BETWEEN these two values				
					pt_flu_season_list_merged_65over3$regend_in_season <- ifelse(as.Date(pt_flu_season_list_merged_65over3$minimum_regenddate) >= pt_flu_season_list_merged_65over3$season_start & as.Date(pt_flu_season_list_merged_65over3$minimum_regenddate)<= pt_flu_season_list_merged_65over3$season_end, 1, 0)
						pt_flu_season_list_merged_65over3 <- pt_flu_season_list_merged_65over3[order(pt_flu_season_list_merged_65over3$patientid, pt_flu_season_list_merged_65over3$flu_season, decreasing=FALSE),]
							pt_flu_season_list_merged_65over3$regend_in_season[is.na(pt_flu_season_list_merged_65over3$regend_in_season)] <- 0
							table(pt_flu_season_list_merged_65over3$regend_in_season)  

							pt_flu_season_list_merged_65over3$time_in_season2 <- ifelse(pt_flu_season_list_merged_65over3$regend_in_season==1, as.Date(pt_flu_season_list_merged_65over3$minimum_regenddate) - as.Date(pt_flu_season_list_merged_65over3$season_start), NA)

					#IF season_start < regenddate, then also indicate with a 1 and remove
						pt_flu_season_list_merged_65over3$extra_season <- ifelse(pt_flu_season_list_merged_65over3$minimum_regenddate < pt_flu_season_list_merged_65over3$season_start, 1, 0)
							pt_flu_season_list_merged_65over3$extra_season[is.na(pt_flu_season_list_merged_65over3$extra_season)] <- 0
							table(pt_flu_season_list_merged_65over3$extra_season)

							#remove these instances
								pt_flu_season_list_merged_65over4 <- subset(pt_flu_season_list_merged_65over3, !extra_season==1)
									nrow(pt_flu_season_list_merged_65over4) 
									length(unique(pt_flu_season_list_merged_65over4$patientid))
										pt_flu_season_list_merged_65over4$extra_season <- NULL
																		
				#Paste together, remove multiple NAs, then convert NAs into 365
					#Quite a few single season patients, meaning has values in both calculations
						#Select out MINIMUM value from each, if relevant
						pt_flu_season_list_merged_65over4 <- transform(pt_flu_season_list_merged_65over4, available_time_in_season = pmin(time_in_season, time_in_season2, na.rm=TRUE))
							#Slight exception, IF reg start and end in same season, need to do separate calculation
								pt_flu_season_list_merged_65over4$available_time_in_season <- ifelse(pt_flu_season_list_merged_65over4$registered_in_season==1 & pt_flu_season_list_merged_65over4$regend_in_season, as.Date(pt_flu_season_list_merged_65over4$minimum_regenddate) - as.Date(pt_flu_season_list_merged_65over4$regstartdate), pt_flu_season_list_merged_65over4$available_time_in_season)

					#Any remaining NAs in available_time_in_season should now be 365 by default
						pt_flu_season_list_merged_65over4$available_time_in_season[is.na(pt_flu_season_list_merged_65over4$available_time_in_season)] <- 365

				#clean up
					pt_flu_season_list_merged_65over4$season_start <- NULL
					pt_flu_season_list_merged_65over4$season_end <- NULL
					pt_flu_season_list_merged_65over4$time_in_season <- NULL
					pt_flu_season_list_merged_65over4$time_in_season2 <- NULL

				#remove some odd ones
				pt_flu_season_list_merged_65over4 <- subset(pt_flu_season_list_merged_65over4, available_time_in_season>0)
					nrow(pt_flu_season_list_merged_65over4) 
					length(unique(pt_flu_season_list_merged_65over4$patientid)) 
	
	#CLEAN UP
		rm(flu_combined5)
		rm(prac_season_adopt)
		rm(pt_flu_season_list_merged_65over)
		rm(pt_flu_season_list_merged_65over2)
		rm(pt_flu_season_list_merged_65over3)
		rm(pt_flu_season_list_merged_no_na)
		rm(pt_flu_season_list_merged_no_na2)
		rm(pt_flu_season_list_merged_under65)
		rm(pt_flu_season_list_merged2)
		rm(pt_flu_season_list_merged3)
		rm(pt64_list)
		rm(season_adopt)
		rm(under65_pt_list)
		rm(pt_flu_season_list_merged_over65_wide)
			gc()
			
	#add indicator of year-by-year uptake variability
	#ALL AVAILABLE SEASONS
		#Sum of number of seasons available per patient
			pt_seasons <- data.frame(table(pt_flu_season_list_merged_65over4$patientid))
				names(pt_seasons) <- c("patientid", "seasons_available")
				
		#Sum of number of seasons with vacc per patient
			pt_flu_season_list_merged_65over4_vacc <- subset(pt_flu_season_list_merged_65over4, flu_vaccinated==1)
				pt_vacc_seasons <- data.frame(table(pt_flu_season_list_merged_65over4_vacc$patientid))
					names(pt_vacc_seasons) <- c("patientid", "seasons_vaccinated")
		
		#merge 
			pt_flu_vacc_season_merge <- merge(pt_seasons, pt_vacc_seasons, by="patientid", all.x=TRUE)
				pt_flu_vacc_season_merge$seasons_vaccinated[is.na(pt_flu_vacc_season_merge$seasons_vaccinated)] <- 0
				
		#Calculate proportion, then <1 = partial and 1 = full
			pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated <- round((pt_flu_vacc_season_merge$seasons_vaccinated / pt_flu_vacc_season_merge$seasons_available), digits=4)
	
		#Full vacc column
			pt_flu_vacc_season_merge$fully_flu_vaccinated <- ifelse(pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated==1, 1, 0)
		#partial vacc column
			pt_flu_vacc_season_merge$partial_flu_vaccinated <- ifelse(pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated<1, 1, 0)
			pt_flu_vacc_season_merge$partial_flu_vaccinated <- ifelse(pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated==0, 0, pt_flu_vacc_season_merge$partial_flu_vaccinated)
		
		#Never vacc column
			pt_flu_vacc_season_merge$never_flu_vaccinated <- ifelse(pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated==0, 1, 0)
				table(pt_flu_vacc_season_merge$fully_flu_vaccinated)

				table(pt_flu_vacc_season_merge$partial_flu_vaccinated)

				table(pt_flu_vacc_season_merge$never_flu_vaccinated)

								
	#FULLY AVAILABLE SEASONS ONLY
		#Select full seasons
			pt_flu_season_list_merged_65over4_full_season <- subset(pt_flu_season_list_merged_65over4, available_time_in_season==365)
				nrow(pt_flu_season_list_merged_65over4_full_season)
	
	#Sum of number of seasons available per patient
			pt_seasons_full <- data.frame(table(pt_flu_season_list_merged_65over4_full_season$patientid))
				names(pt_seasons_full) <- c("patientid", "full_seasons_available")
				
		#Sum of number of seasons with vacc per patient
			pt_flu_season_list_merged_65over4_vacc_full_season <- subset(pt_flu_season_list_merged_65over4_full_season, flu_vaccinated==1)
				pt_vacc_seasons_full_season <- data.frame(table(pt_flu_season_list_merged_65over4_vacc_full_season$patientid))
					names(pt_vacc_seasons_full_season) <- c("patientid", "full_seasons_vaccinated")
		
		#merge 
			pt_flu_vacc_season_merge_full_season <- merge(pt_seasons_full, pt_vacc_seasons_full_season, by="patientid", all.x=TRUE)
				pt_flu_vacc_season_merge_full_season$full_seasons_vaccinated[is.na(pt_flu_vacc_season_merge_full_season$full_seasons_vaccinated)] <- 0
				
		#Calculate proportion, then <1 = partial and 1 = full
			pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated <- round((pt_flu_vacc_season_merge_full_season$full_seasons_vaccinated / pt_flu_vacc_season_merge_full_season$full_seasons_available), digits=4)
	
		#Full vacc column
			pt_flu_vacc_season_merge_full_season$fully_flu_vaccinated_full_season <- ifelse(pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated==1, 1, 0)
		#partial vacc column
			pt_flu_vacc_season_merge_full_season$partial_flu_vaccinated_full_season <- ifelse(pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated<1, 1, 0)
			pt_flu_vacc_season_merge_full_season$partial_flu_vaccinated_full_season <- ifelse(pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated==0, 0, pt_flu_vacc_season_merge_full_season$partial_flu_vaccinated_full_season)
		
		#Never vacc column
			pt_flu_vacc_season_merge_full_season$never_flu_vaccinated_full_season <- ifelse(pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated==0, 1, 0)
				table(pt_flu_vacc_season_merge_full_season$fully_flu_vaccinated_full_season)

				table(pt_flu_vacc_season_merge_full_season$partial_flu_vaccinated_full_season)

				table(pt_flu_vacc_season_merge_full_season$never_flu_vaccinated_full_season)

									
	#Merge both together
		pt_flu_vacc_season_merge_final <- merge(pt_flu_vacc_season_merge, pt_flu_vacc_season_merge_full_season, by="patientid", all.x=TRUE)
			nrow(pt_flu_vacc_season_merge_final) 
			
	#Then merge with whole dataset
	pt_flu_season_list_merged_65over5 <- merge(pt_flu_season_list_merged_65over4, pt_flu_vacc_season_merge_final, by="patientid")
		nrow(pt_flu_season_list_merged_65over5) 
	
	#SAVE POINT
		fwrite(pt_flu_season_list_merged_65over5, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_STAGE3.txt")
		
	#clean up
		rm(pt_flu_season_list_merged_65over4)
		rm(pt_flu_season_list_merged_65over4_full_season)
		rm(pt_flu_season_list_merged_65over4_vacc)
		rm(pt_flu_season_list_merged_65over4_vacc_full_season)
		rm(pt_flu_vacc_season_merge)
		rm(pt_flu_vacc_season_merge_final)
		rm(pt_flu_vacc_season_merge_full_season)
		rm(pt_seasons)
		rm(pt_seasons_full)
		rm(pt_vacc_seasons)
		rm(pt_vacc_seasons_full_season)
			gc()
				
#Fold in more detail on vaccine composition
	#Remove unknowns
	#select earliest full record per patient per season
	#merge in
	#any unmerged and vaccine=1 = unknown
		#drug issue
		tic()
		flu_vacc_drugissue <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccines_TAKE2.txt")
			toc()
			nrow(flu_vacc_drugissue) 
		
		#medcodes - observations
		tic()
		flu_vacc_obs <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_medcode_seasonal_influenza_vaccine_TAKE2.txt")
			toc()
			nrow(flu_vacc_obs) 

	#For drug issue can delete several columns
			flu_vacc_drugissue$probobsid <- NULL
			flu_vacc_drugissue$drugrecid <- NULL
			flu_vacc_drugissue$enterdate <- NULL
			flu_vacc_drugissue$staffid <- NULL
			flu_vacc_drugissue$quantity <- NULL
			flu_vacc_drugissue$duration <- NULL
			flu_vacc_drugissue$estnhscost <- NULL
			flu_vacc_drugissue$dmdid.x <- NULL
			flu_vacc_drugissue$dmdid.y <- NULL
			flu_vacc_drugissue$term_from_emis <- NULL
			flu_vacc_drugissue$formulation <- NULL
			flu_vacc_drugissue$routeofadministration...17 <- NULL
			flu_vacc_drugissue$substancestrength <- NULL
			flu_vacc_drugissue$bnfchapter <- NULL
			flu_vacc_drugissue$dosage_text <- NULL
			flu_vacc_drugissue$daily_dose <- NULL
			flu_vacc_drugissue$dose_number <- NULL
			flu_vacc_drugissue$dose_unit <- NULL
			flu_vacc_drugissue$dose_frequency <- NULL
			flu_vacc_drugissue$dose_interval <- NULL
			flu_vacc_drugissue$choice_of_dose <- NULL
			flu_vacc_drugissue$dose_max_average <- NULL
			flu_vacc_drugissue$change_dose <- NULL
			flu_vacc_drugissue$dose_duration <- NULL
			flu_vacc_drugissue$quantity_unit_description <- NULL
			flu_vacc_drugissue$productname <- NULL
			flu_vacc_drugissue$issueid <- NULL
			flu_vacc_drugissue$pracid <- NULL
			flu_vacc_drugissue$prodcodeid <- NULL
			flu_vacc_drugissue$dosageid <- NULL
			flu_vacc_drugissue$quantunitid <- NULL
			flu_vacc_drugissue$dmdid <- NULL
			flu_vacc_drugissue$routeofadministration <- NULL
			flu_vacc_drugissue$drugsubstancename <- NULL
				names(flu_vacc_drugissue)[1] <- "patientid"
					flu_vacc_drugissue <- unique(flu_vacc_drugissue)
						nrow(flu_vacc_drugissue) 
						
		#observations
			flu_vacc_obs$seasonal_influenza_vaccine <- NULL
			flu_vacc_obs$obstypeid <- NULL
			flu_vacc_obs$pracid <- NULL
			flu_vacc_obs$consid <- NULL
			flu_vacc_obs$obsid <- NULL
			flu_vacc_obs$enterdate <- NULL
			flu_vacc_obs$staffid <- NULL
			flu_vacc_obs$parentobsid <- NULL
			flu_vacc_obs$value <- NULL
			flu_vacc_obs$medcodeid <- NULL
			flu_vacc_obs$value <- NULL
			flu_vacc_obs$numunitid <- NULL
			flu_vacc_obs$numrangelow <- NULL
			flu_vacc_obs$numrangehigh <- NULL
			flu_vacc_obs$probobsid <- NULL
			flu_vacc_obs$obstype_description <- NULL
				names(flu_vacc_obs)[1] <- "patientid"
				names(flu_vacc_obs)[2] <- "issuedate"
					flu_vacc_obs <- unique(flu_vacc_obs)
						nrow(flu_vacc_obs) 
					
		#bind them
			flu_vacc_detail_merge <- rbind(flu_vacc_drugissue, flu_vacc_obs)
				nrow(flu_vacc_detail_merge) 
					flu_vacc_detail_merge <- unique(flu_vacc_detail_merge)
						nrow(flu_vacc_detail_merge) 
			
		#order
			flu_vacc_detail_merge <- flu_vacc_detail_merge[order(flu_vacc_detail_merge$patientid, flu_vacc_detail_merge$issuedate, decreasing=FALSE),]
						
		#Add season
		flu_vacc_detail_merge$issuedate <- as.Date(flu_vacc_detail_merge$issuedate)
			flu_vacc_detail_merge$issuedate_year <- format(flu_vacc_detail_merge$issuedate, "%Y")
				flu_vacc_detail_merge$issuedate_season_split <- strftime(flu_vacc_detail_merge$issuedate, format="2012-%m-%d")
					flu_vacc_detail_merge$issuedate_new_season <- ifelse(flu_vacc_detail_merge$issuedate_season_split<="2012-08-31", as.numeric(flu_vacc_detail_merge$issuedate_year)-1, as.numeric(flu_vacc_detail_merge$issuedate_year))
						flu_vacc_detail_merge$flu_season <- paste(flu_vacc_detail_merge$issuedate_new_season, "season", sep="_")
							flu_vacc_detail_merge$flu_vaccinated_month <- format(flu_vacc_detail_merge$issuedate, "%m")
		#remove columns
		flu_vacc_detail_merge$issuedate_year <- NULL
		flu_vacc_detail_merge$issuedate_season_split <- NULL
		flu_vacc_detail_merge$issuedate_new_season <- NULL
	
		#Remove unknowns - where unknowns are across the board
		#full unknowns
		flu_vacc_detail_merge$full_unknown <- ifelse(flu_vacc_detail_merge$mah=="unknown" &
														flu_vacc_detail_merge$vaccinetype=="unknown" &
														flu_vacc_detail_merge$valency=="unknown" &
														flu_vacc_detail_merge$production=="unknown" &
														flu_vacc_detail_merge$adjuvant=="unknown" &
														flu_vacc_detail_merge$live=="unknown" &
														flu_vacc_detail_merge$acronym=="unknown", 1, 0)
			flu_vacc_detail_merge2 <- subset(flu_vacc_detail_merge, full_unknown==0)
				nrow(flu_vacc_detail_merge2) 
		
		#Some partial unknown entries remain in season where there are more useful entries
		#prioritise entries with most information
			#Count of 'unknowns' in fields
			flu_vacc_detail_merge2$unknown_count <- apply(flu_vacc_detail_merge2[,c("mah","vaccinetype","valency","production",
										"adjuvant","live","acronym")],MARGIN=1,function(x){sum(x=="unknown",na.rm=T)})	
			#Order by highest count last per patient per season (poss. by date too - then in ties earliest date wins)
			flu_vacc_detail_merge2 <- flu_vacc_detail_merge2[order(flu_vacc_detail_merge2$patientid, flu_vacc_detail_merge2$issuedate, flu_vacc_detail_merge2$unknown_count, decreasing=FALSE),]
			#Remove highest counts (select order = 1?) 
			flu_vacc_detail_merge3 <- data.table(flu_vacc_detail_merge2)
			flu_vacc_detail_merge3 <- flu_vacc_detail_merge3[,myorder :=1:.N, by= .(patientid, flu_season)]
	
			#Select earliest date and lowest unknown score for each
				flu_vacc_detail_merge4 <- subset(flu_vacc_detail_merge3, myorder==1)
					nrow(flu_vacc_detail_merge4) 
					flu_vacc_detail_merge4$full_unknown <- NULL
					flu_vacc_detail_merge4$flu_vaccinated_month <- NULL
					flu_vacc_detail_merge4$issuedate <- NULL
					flu_vacc_detail_merge4$unknown_count <- NULL
					flu_vacc_detail_merge4$myorder <- NULL
						flu_vacc_detail_merge4 <- unique(flu_vacc_detail_merge4)
							nrow(flu_vacc_detail_merge4) 
		
		#merge with main dataset
		pt_flu_season_list_merged_65over6 <- merge(pt_flu_season_list_merged_65over5, flu_vacc_detail_merge4,
													by=c("patientid", "flu_season"), all.x=TRUE)
			nrow(pt_flu_season_list_merged_65over6) 
																		
		#fill in NAs and vacc=1 with 'unknown'
			pt_flu_season_list_merged_65over6$mah <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$mah), "unknown", pt_flu_season_list_merged_65over6$mah)
			pt_flu_season_list_merged_65over6$vaccinetype <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$vaccinetype), "unknown", pt_flu_season_list_merged_65over6$vaccinetype)
			pt_flu_season_list_merged_65over6$valency <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$valency), "unknown", pt_flu_season_list_merged_65over6$valency)
			pt_flu_season_list_merged_65over6$production <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$production), "unknown", pt_flu_season_list_merged_65over6$production)
			pt_flu_season_list_merged_65over6$adjuvant <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$adjuvant), "unknown", pt_flu_season_list_merged_65over6$adjuvant)
			pt_flu_season_list_merged_65over6$live <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$live), "unknown", pt_flu_season_list_merged_65over6$live)
			pt_flu_season_list_merged_65over6$acronym <- ifelse(pt_flu_season_list_merged_65over6$flu_vaccinated==1 &
																is.na(pt_flu_season_list_merged_65over6$acronym), "unknown", pt_flu_season_list_merged_65over6$acronym)
				pt_flu_season_list_merged_65over6 <- unique(pt_flu_season_list_merged_65over6)
					nrow(pt_flu_season_list_merged_65over6) 
	
#FLU VACCINE EXPOSURES COMPLETE
####################################################################################			
	#add in IMD and rural-urban
#IMD and rurality
#IMD
tic()
	imd <- vroom("P:\\CPRD_linked_data\\Results\\Aurum_linked\\Final\\patient_imd2019_21_000457.txt")
		toc()
			nrow(imd)
			head(imd)
			length(unique(imd$patid))
				names(imd)[1] <- "patientid"
		
	#Make IMD quintile clearer before merge ********1=LEAST deprived***********
		imd$e2019_imd_5 <- ifelse(imd$e2019_imd_5==1, "least_deprived",
									ifelse(imd$e2019_imd_5==2, "second_least_deprived",
									ifelse(imd$e2019_imd_5==3, "third_least_deprived",
									ifelse(imd$e2019_imd_5==4, "second_most_deprived", "most_deprived"))))
			imd$pracid <- NULL
			
	#imd merge
		pt_flu_season_list_merged_65over7 <- pt_flu_season_list_merged_65over6 %>%
												left_join(imd, by="patientid")
			nrow(pt_flu_season_list_merged_65over7) 
		#some missing
			pt_flu_season_list_merged_65over7$e2019_imd_5 <- ifelse(is.na(pt_flu_season_list_merged_65over7$e2019_imd_5), "missing", pt_flu_season_list_merged_65over7$e2019_imd_5)
				table(pt_flu_season_list_merged_65over7$e2019_imd_5)

						missings <- subset(pt_flu_season_list_merged_65over7, e2019_imd_5=="missing")
							length(unique(missings$patientid))
								#leave for now... see how modelling responds
								
#rurality
tic()
	rural <- vroom("P:\\CPRD_linked_data\\Results\\Aurum_linked\\Final\\patient_urban_rural_21_000457.txt")
		toc()
			nrow(rural)
			head(rural)
				length(unique(rural$patid))
					names(rural)[1] <- "patientid"

	#Make rural clearer before merge ********1=Urban 2=Rural***********
		rural$e2011_urban_rural <- ifelse(rural$e2011_urban_rural==1, "urban", "rural")
			rural$pracid <- NULL
			
	#merge
	pt_flu_season_list_merged_65over8 <- pt_flu_season_list_merged_65over7 %>%
												left_join(rural, by="patientid")
			nrow(pt_flu_season_list_merged_65over8) 
		#some missing
			pt_flu_season_list_merged_65over8$e2011_urban_rural <- ifelse(is.na(pt_flu_season_list_merged_65over8$e2011_urban_rural), "missing", pt_flu_season_list_merged_65over8$e2011_urban_rural)
				table(pt_flu_season_list_merged_65over8$e2011_urban_rural)

						missings2 <- subset(pt_flu_season_list_merged_65over8, e2011_urban_rural=="missing")
							length(unique(missings2$patientid)) 
								#leave for now... see how modelling responds
	
	#Wide form IMD and rural-urban? leave for now
	
		#Clean up objects
			rm(rural)
			rm(imd)
			rm(missings)
			rm(missings2)
			rm(flu_vacc_drugissue)
			rm(flu_vacc_detail_merge)
			rm(flu_vacc_detail_merge2)
			rm(flu_vacc_detail_merge3)
			rm(flu_vacc_detail_merge4)
			rm(pt_flu_season_list_merged_65over5)
			rm(pt_flu_season_list_merged_65over6)
			rm(pt_flu_season_list_merged_65over7)
			rm(flu_vacc_obs)
			rm(flu_season_tab)
				gc()

#add in practice data (easy)
	#EXTRACT A (bsab_exta)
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
					
		#Merge into big dataset
			pt_flu_season_list_merged_65over9 <- pt_flu_season_list_merged_65over8 %>%
													left_join(prac_exta, by="pracid")
				nrow(pt_flu_season_list_merged_65over9) 							
		
	#re-order
		pt_flu_season_list_merged_65over10 <- subset(pt_flu_season_list_merged_65over9, 
												select=c(1,4,8,43,44,3,45,46,2,9,5,6,7,20,22,23,21,10,12,11,13:19,24:42))
		
	#clean up
		rm(prac_exta)
		rm(region)
		rm(pt_flu_season_list_merged_65over8)
		rm(pt_flu_season_list_merged_65over9)
			gc()
				
	#FINALLY merge in figures on 
		#uptake by season
		flu_uptake <- vroom("P:\\Comparison_data\\Influenza_vaccine_uptake_data.csv")
			#merge with main dataset
				pt_flu_season_list_merged_65over11 <- pt_flu_season_list_merged_65over10 %>%
														left_join(flu_uptake, by="flu_season")
					nrow(pt_flu_season_list_merged_65over11) 									
		
		#vaccine effectiveness by season
		flu_effect <- vroom("P:\\Comparison_data\\Influenza_vaccine_effectiveness_data.csv")
			#merge with main dataset
				pt_flu_season_list_merged_65over12 <- pt_flu_season_list_merged_65over11 %>%
														left_join(flu_effect, by="flu_season")
					nrow(pt_flu_season_list_merged_65over12) 									
						pt_flu_season_list_merged_65over12$source <- NULL
		
		#relative burden of flu by season (ILI)
		flu_burden <- vroom("P:\\Comparison_data\\Influenza_season_data.csv")
			#merge with main dataset
				pt_flu_season_list_merged_65over13 <- pt_flu_season_list_merged_65over12 %>%
														left_join(flu_burden, by="flu_season")
					nrow(pt_flu_season_list_merged_65over13) 									
						pt_flu_season_list_merged_65over13$source <- NULL
							names(pt_flu_season_list_merged_65over13)[52] <- "uptake_pregnancy"
		
	#clean up
		rm(flu_burden)
		rm(flu_effect)
		rm(flu_uptake)
		rm(pt_flu_season_list_merged_65over10)
		rm(pt_flu_season_list_merged_65over11)
		rm(pt_flu_season_list_merged_65over12)
			gc()
	
	#then save
		fwrite(pt_flu_season_list_merged_65over13, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE.txt")
		
################################################################################################						
################################################################################################						
################################################################################################						
#END

	#Do consult count as separate script *****DONE*****
	#Do comorbidity + flu at risk as separate script *****DONE*****
	#do other vaccine exposures as separate script *****DONE*****
	#do infections as separate script - how to define an episode?
	#do antibiotic prescriptions as separate script (fold in infections - think how best to do this)
	
	