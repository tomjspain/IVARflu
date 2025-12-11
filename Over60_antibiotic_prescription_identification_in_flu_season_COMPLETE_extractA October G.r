usePackage <- function(p) 
{
  if (!is.element(p, installed.packages()[,1]))
    install.packages(p, dep = TRUE)
  library(p, character.only = TRUE)
}

usePackage("eeptools")
# usePackage("DataCombine")
usePackage("dplyr")
usePackage("stringr")
usePackage("lubridate")
usePackage("aod")
usePackage("sp")
usePackage("raster")
# usePackage("rgdal")
# usePackage("rgeos")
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
usePackage("mice")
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
		
# Load from here
script_extracta_ab_merge_complete <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_antibiotic_prescriptions.csv")

###################################################
#select in season scripts only
#Limit to 1 October - 30 April for each season
		#Column to 1 year
		script_extracta_ab_merge_complete$issuedate_season_split <- strftime(script_extracta_ab_merge_complete$issuedate, format="2012-%m-%d")
			script_extracta_ab_merge_complete$flu_on_season <- ifelse(script_extracta_ab_merge_complete$issuedate_season_split<="2012-04-30" |
																				script_extracta_ab_merge_complete$issuedate_season_split>="2012-10-01", 1, 0)
				script_extracta_ab_merge_complete <- subset(script_extracta_ab_merge_complete, flu_on_season==1)
					nrow(script_extracta_ab_merge_complete) 
						script_extracta_ab_merge_complete$issuedate_season_split <- NULL
						script_extracta_ab_merge_complete$flu_on_season <- NULL
	
###################################################			
#let's do seasonal presence + count first		
	#Flu season
	script_extracta_ab_merge_complete$issuedate <- as.Date(script_extracta_ab_merge_complete$issuedate)
	script_extracta_ab_merge_complete$issuedate_year <- format(script_extracta_ab_merge_complete$issuedate, "%Y")
		script_extracta_ab_merge_complete$issuedate_season_split <- strftime(script_extracta_ab_merge_complete$issuedate, format="2012-%m-%d")
			script_extracta_ab_merge_complete$issuedate_new_season <- ifelse(script_extracta_ab_merge_complete$issuedate_season_split<="2012-08-31", as.numeric(script_extracta_ab_merge_complete$issuedate_year)-1, as.numeric(script_extracta_ab_merge_complete$issuedate_year))
				script_extracta_ab_merge_complete$flu_season <- paste(script_extracta_ab_merge_complete$issuedate_new_season, "season", sep="_")
					#remove columns
						script_extracta_ab_merge_complete$issuedate_year <- NULL
						script_extracta_ab_merge_complete$issuedate_season_split <- NULL
						script_extracta_ab_merge_complete$issuedate_new_season <- NULL
			
	#Count of antibiotic prescriptions in total by patient and season
		extracta_patient_antibiotic_season_count <- data.frame(table(script_extracta_ab_merge_complete$patientid, script_extracta_ab_merge_complete$flu_season))
			nrow(extracta_patient_antibiotic_season_count) 
				extracta_patient_antibiotic_season_count <- extracta_patient_antibiotic_season_count[order(extracta_patient_antibiotic_season_count$Var1, extracta_patient_antibiotic_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_antibiotic_season_count) <- c("patientid", "flu_season", "n_antibiotic_prescriptions_per_season")
		
	#Select relevant flu seasons
		flu_season_tab <- data.frame(flu_season=c("2000_season", "2001_season", "2002_season","2003_season", "2004_season", "2005_season",
						"2006_season", "2007_season", "2008_season","2009_season", "2010_season", "2011_season",
						"2012_season", "2013_season", "2014_season","2015_season", "2016_season", "2017_season",
						"2018_season", "2019_season", "2020_season","2021_season"))
				
	#merge
		extracta_patient_antibiotic_season_count2 <- extracta_patient_antibiotic_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_antibiotic_season_count2) 
				summ_se_tab_full(extracta_patient_antibiotic_season_count2$n_antibiotic_prescriptions_per_season)

	#antibiotic prescription presence
		extracta_patient_antibiotic_season_count2$antibiotic_prescription_presence <- ifelse(extracta_patient_antibiotic_season_count2$n_antibiotic_prescriptions_per_season>0, 1, 0)
				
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
		script_extracta_ab_merge_complete_amoxicillin <- subset(script_extracta_ab_merge_complete, itemreport=="amoxicillin")
			nrow(script_extracta_ab_merge_complete_amoxicillin) 

		#Count of amoxicillin prescriptions in total by patient and season
		extracta_patient_amoxicillin_season_count <- data.frame(table(script_extracta_ab_merge_complete_amoxicillin$patientid, script_extracta_ab_merge_complete_amoxicillin$flu_season))
			nrow(extracta_patient_amoxicillin_season_count) 
				extracta_patient_amoxicillin_season_count <- extracta_patient_amoxicillin_season_count[order(extracta_patient_amoxicillin_season_count$Var1, extracta_patient_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_amoxicillin_season_count) <- c("patientid", "flu_season", "n_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_patient_amoxicillin_season_count2 <- extracta_patient_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_patient_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season)

		#amoxicillin prescription presence
			extracta_patient_amoxicillin_season_count2$amoxicillin_prescription_presence <- ifelse(extracta_patient_amoxicillin_season_count2$n_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_amoxicillin_season_count2$amoxicillin_prescription_presence)
				
	#clavulanic_acid_potentiated_amoxicillin
		script_extracta_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin <- subset(script_extracta_ab_merge_complete, itemreport=="clavulanic_acid_potentiated_amoxicillin")
			nrow(script_extracta_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin) 

		#Count of clavulanic_acid_potentiated_amoxicillin prescriptions in total by patient and season
		extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count <- data.frame(table(script_extracta_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$patientid, script_extracta_ab_merge_complete_clavulanic_acid_potentiated_amoxicillin$flu_season))
			nrow(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count) 
				extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count <- extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count[order(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count$Var1, extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count) <- c("patientid", "flu_season", "n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season")
		
		#merge
		extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2 <- extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2) 
				summ_se_tab_full(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season)

		#clavulanic_acid_potentiated_amoxicillin prescription presence
			extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence <- ifelse(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2$n_clavulanic_acid_potentiated_amoxicillin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2$clavulanic_acid_potentiated_amoxicillin_prescription_presence)
		
#ciprofloxacin
		script_extracta_ab_merge_complete_ciprofloxacin <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Ciprofloxacin" | drugsubstancename=="Ciprofloxacin hydrochloride" | drugsubstancename=="Ciprofloxacin lactate" )
			nrow(script_extracta_ab_merge_complete_ciprofloxacin) 

		#Count of ciprofloxacin prescriptions in total by patient and season
		extracta_patient_ciprofloxacin_season_count <- data.frame(table(script_extracta_ab_merge_complete_ciprofloxacin$patientid, script_extracta_ab_merge_complete_ciprofloxacin$flu_season))
			nrow(extracta_patient_ciprofloxacin_season_count) 
				extracta_patient_ciprofloxacin_season_count <- extracta_patient_ciprofloxacin_season_count[order(extracta_patient_ciprofloxacin_season_count$Var1, extracta_patient_ciprofloxacin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_ciprofloxacin_season_count) <- c("patientid", "flu_season", "n_ciprofloxacin_prescriptions_per_season")
		
		#merge
		extracta_patient_ciprofloxacin_season_count2 <- extracta_patient_ciprofloxacin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_ciprofloxacin_season_count2) 
				summ_se_tab_full(extracta_patient_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season)

		#ciprofloxacin prescription presence
			extracta_patient_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence <- ifelse(extracta_patient_ciprofloxacin_season_count2$n_ciprofloxacin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_ciprofloxacin_season_count2$ciprofloxacin_prescription_presence)
		
#clarithromycin
		script_extracta_ab_merge_complete_clarithromycin <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Clarithromycin")
			nrow(script_extracta_ab_merge_complete_clarithromycin) 

		#Count of clarithromycin prescriptions in total by patient and season
		extracta_patient_clarithromycin_season_count <- data.frame(table(script_extracta_ab_merge_complete_clarithromycin$patientid, script_extracta_ab_merge_complete_clarithromycin$flu_season))
			nrow(extracta_patient_clarithromycin_season_count) 
				extracta_patient_clarithromycin_season_count <- extracta_patient_clarithromycin_season_count[order(extracta_patient_clarithromycin_season_count$Var1, extracta_patient_clarithromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_clarithromycin_season_count) <- c("patientid", "flu_season", "n_clarithromycin_prescriptions_per_season")
		
		#merge
		extracta_patient_clarithromycin_season_count2 <- extracta_patient_clarithromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_clarithromycin_season_count2) 
				summ_se_tab_full(extracta_patient_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season)

		#clarithromycin prescription presence
			extracta_patient_clarithromycin_season_count2$clarithromycin_prescription_presence <- ifelse(extracta_patient_clarithromycin_season_count2$n_clarithromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_clarithromycin_season_count2$clarithromycin_prescription_presence)

#doxycycline
		script_extracta_ab_merge_complete_doxycycline <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Doxycycline hyclate" | drugsubstancename=="Doxycycline monohydrate")
			nrow(script_extracta_ab_merge_complete_doxycycline) 

		#Count of doxycycline prescriptions in total by patient and season
		extracta_patient_doxycycline_season_count <- data.frame(table(script_extracta_ab_merge_complete_doxycycline$patientid, script_extracta_ab_merge_complete_doxycycline$flu_season))
			nrow(extracta_patient_doxycycline_season_count) 
				extracta_patient_doxycycline_season_count <- extracta_patient_doxycycline_season_count[order(extracta_patient_doxycycline_season_count$Var1, extracta_patient_doxycycline_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_doxycycline_season_count) <- c("patientid", "flu_season", "n_doxycycline_prescriptions_per_season")
		
		#merge
		extracta_patient_doxycycline_season_count2 <- extracta_patient_doxycycline_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_doxycycline_season_count2) 
				summ_se_tab_full(extracta_patient_doxycycline_season_count2$n_doxycycline_prescriptions_per_season)

		#doxycycline prescription presence
			extracta_patient_doxycycline_season_count2$doxycycline_prescription_presence <- ifelse(extracta_patient_doxycycline_season_count2$n_doxycycline_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_doxycycline_season_count2$doxycycline_prescription_presence)
		
#erythromycin
		script_extracta_ab_merge_complete_erythromycin <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Erythromycin" | drugsubstancename=="Erythromycin ethyl succinate" | drugsubstancename=="Erythromycin stearate")
			nrow(script_extracta_ab_merge_complete_erythromycin) 

		#Count of erythromycin prescriptions in total by patient and season
		extracta_patient_erythromycin_season_count <- data.frame(table(script_extracta_ab_merge_complete_erythromycin$patientid, script_extracta_ab_merge_complete_erythromycin$flu_season))
			nrow(extracta_patient_erythromycin_season_count) 
				extracta_patient_erythromycin_season_count <- extracta_patient_erythromycin_season_count[order(extracta_patient_erythromycin_season_count$Var1, extracta_patient_erythromycin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_erythromycin_season_count) <- c("patientid", "flu_season", "n_erythromycin_prescriptions_per_season")
		
		#merge
		extracta_patient_erythromycin_season_count2 <- extracta_patient_erythromycin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_erythromycin_season_count2) 
				summ_se_tab_full(extracta_patient_erythromycin_season_count2$n_erythromycin_prescriptions_per_season)

		#erythromycin prescription presence
			extracta_patient_erythromycin_season_count2$erythromycin_prescription_presence <- ifelse(extracta_patient_erythromycin_season_count2$n_erythromycin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_erythromycin_season_count2$erythromycin_prescription_presence)
	                           
#flucloxacillin
		script_extracta_ab_merge_complete_flucloxacillin <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Flucloxacillin magnesium" | drugsubstancename=="Flucloxacillin sodium")
			nrow(script_extracta_ab_merge_complete_flucloxacillin) 

		#Count of flucloxacillin prescriptions in total by patient and season
		extracta_patient_flucloxacillin_season_count <- data.frame(table(script_extracta_ab_merge_complete_flucloxacillin$patientid, script_extracta_ab_merge_complete_flucloxacillin$flu_season))
			nrow(extracta_patient_flucloxacillin_season_count) 
				extracta_patient_flucloxacillin_season_count <- extracta_patient_flucloxacillin_season_count[order(extracta_patient_flucloxacillin_season_count$Var1, extracta_patient_flucloxacillin_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_flucloxacillin_season_count) <- c("patientid", "flu_season", "n_flucloxacillin_prescriptions_per_season")
		
		#merge
		extracta_patient_flucloxacillin_season_count2 <- extracta_patient_flucloxacillin_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_flucloxacillin_season_count2) 
				summ_se_tab_full(extracta_patient_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season)

		#flucloxacillin prescription presence
			extracta_patient_flucloxacillin_season_count2$flucloxacillin_prescription_presence <- ifelse(extracta_patient_flucloxacillin_season_count2$n_flucloxacillin_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_flucloxacillin_season_count2$flucloxacillin_prescription_presence)
	
#penicillin V
		script_extracta_ab_merge_complete_penicillin_V <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Phenoxymethylpenicillin potassium")
			nrow(script_extracta_ab_merge_complete_penicillin_V) 

		#Count of penicillin_V prescriptions in total by patient and season
		extracta_patient_penicillin_V_season_count <- data.frame(table(script_extracta_ab_merge_complete_penicillin_V$patientid, script_extracta_ab_merge_complete_penicillin_V$flu_season))
			nrow(extracta_patient_penicillin_V_season_count) 
				extracta_patient_penicillin_V_season_count <- extracta_patient_penicillin_V_season_count[order(extracta_patient_penicillin_V_season_count$Var1, extracta_patient_penicillin_V_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_penicillin_V_season_count) <- c("patientid", "flu_season", "n_penicillin_V_prescriptions_per_season")
		
		#merge
		extracta_patient_penicillin_V_season_count2 <- extracta_patient_penicillin_V_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_penicillin_V_season_count2) 
				summ_se_tab_full(extracta_patient_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season)

		#penicillin_V prescription presence
			extracta_patient_penicillin_V_season_count2$penicillin_V_prescription_presence <- ifelse(extracta_patient_penicillin_V_season_count2$n_penicillin_V_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_penicillin_V_season_count2$penicillin_V_prescription_presence)

#Trimethoprim
		script_extracta_ab_merge_complete_trimethoprim <- subset(script_extracta_ab_merge_complete, drugsubstancename=="Trimethoprim")
			nrow(script_extracta_ab_merge_complete_trimethoprim) 

		#Count of trimethoprim prescriptions in total by patient and season
		extracta_patient_trimethoprim_season_count <- data.frame(table(script_extracta_ab_merge_complete_trimethoprim$patientid, script_extracta_ab_merge_complete_trimethoprim$flu_season))
			nrow(extracta_patient_trimethoprim_season_count) 
				extracta_patient_trimethoprim_season_count <- extracta_patient_trimethoprim_season_count[order(extracta_patient_trimethoprim_season_count$Var1, extracta_patient_trimethoprim_season_count$Var2, decreasing=FALSE),]
					names(extracta_patient_trimethoprim_season_count) <- c("patientid", "flu_season", "n_trimethoprim_prescriptions_per_season")
		
		#merge
		extracta_patient_trimethoprim_season_count2 <- extracta_patient_trimethoprim_season_count %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(extracta_patient_trimethoprim_season_count2) 
				summ_se_tab_full(extracta_patient_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season)

		#trimethoprim prescription presence
			extracta_patient_trimethoprim_season_count2$trimethoprim_prescription_presence <- ifelse(extracta_patient_trimethoprim_season_count2$n_trimethoprim_prescriptions_per_season>0, 1, 0)
				table(extracta_patient_trimethoprim_season_count2$trimethoprim_prescription_presence)
									  		
	#then merge altogether and NA -> 0
	#amoxicillin
	extracta_patient_antibiotic_season_count3 <- extracta_patient_antibiotic_season_count2 %>%
													left_join(extracta_patient_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#clavulanic_acid_potentiated_amoxicillin
	extracta_patient_antibiotic_season_count4 <- extracta_patient_antibiotic_season_count3 %>%
													left_join(extracta_patient_clavulanic_acid_potentiated_amoxicillin_season_count2, by=c("patientid", "flu_season"))
	#ciprofloxacin
	extracta_patient_antibiotic_season_count5 <- extracta_patient_antibiotic_season_count4 %>%
													left_join(extracta_patient_ciprofloxacin_season_count2, by=c("patientid", "flu_season"))
	#clarithromycin
	extracta_patient_antibiotic_season_count6 <- extracta_patient_antibiotic_season_count5 %>%
													left_join(extracta_patient_clarithromycin_season_count2, by=c("patientid", "flu_season"))
	#doxycycline
	extracta_patient_antibiotic_season_count7 <- extracta_patient_antibiotic_season_count6 %>%
													left_join(extracta_patient_doxycycline_season_count2, by=c("patientid", "flu_season"))
	#erythromycin
	extracta_patient_antibiotic_season_count8 <- extracta_patient_antibiotic_season_count7 %>%
													left_join(extracta_patient_erythromycin_season_count2, by=c("patientid", "flu_season"))
	#flucloxacillin
	extracta_patient_antibiotic_season_count9 <- extracta_patient_antibiotic_season_count8 %>%
													left_join(extracta_patient_flucloxacillin_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_patient_antibiotic_season_count10 <- extracta_patient_antibiotic_season_count9 %>%
													left_join(extracta_patient_penicillin_V_season_count2, by=c("patientid", "flu_season"))
	#penicillin_V
	extracta_patient_antibiotic_season_count11 <- extracta_patient_antibiotic_season_count10 %>%
													left_join(extracta_patient_trimethoprim_season_count2, by=c("patientid", "flu_season"))
							
	#NA -> 0
		extracta_patient_antibiotic_season_count12 <- extracta_patient_antibiotic_season_count11 %>%
								mutate_at(c(3:22), ~replace_na(.,0))
	
	#clean up
		rm(extracta_patient_antibiotic_season_count)
		rm(extracta_patient_antibiotic_season_count2)
		rm(extracta_patient_antibiotic_season_count3)
		rm(extracta_patient_antibiotic_season_count4)
		rm(extracta_patient_antibiotic_season_count5)
		rm(extracta_patient_antibiotic_season_count6)
		rm(extracta_patient_antibiotic_season_count7)
		rm(extracta_patient_antibiotic_season_count8)
		rm(extracta_patient_antibiotic_season_count9)
		rm(extracta_patient_antibiotic_season_count10)
		rm(extracta_patient_antibiotic_season_count11)
			gc()
	
#############################################
#days of exposure - needs looking through as looks to be incomplete?
	#looks to be a majority solution
	#may need some indicative/assumption daily dose levels to get everything
	#days of exposure in total, by class, by agent?
			
# Load in full master file again for median imputation
script_extracta_ab_merge_complete <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_antibiotic_prescriptions.csv")
# Create flu_season variable again
library(lubridate)

script_extracta_ab_merge_complete <- 
  script_extracta_ab_merge_complete %>%
  mutate(
    issuedate    = as.Date(issuedate),
    season_start = if_else(month(issuedate) >= 9,
                           year(issuedate),
                           year(issuedate) - 1),
    flu_season   = paste0(season_start, "_season")
  ) %>%
  select(-season_start)



#days exposed	
	#check duration
		table(script_extracta_ab_merge_complete$duration)
				#Quite a range, including those <0 and 365+
				#seems odd, let's look
				extracta_less_zero_duration <- subset(script_extracta_ab_merge_complete, duration<0)
					nrow(extracta_less_zero_duration) 
					#fix(extracta_less_zero_duration) #no clear reason but they do exist
				extracta_more_365_duration <- subset(script_extracta_ab_merge_complete, duration>84)
					nrow(extracta_more_365_duration) 
					#fix(extracta_more_365_duration) #also no clear reason, but both do trend to earlier in date range (<2005)
					
		#Correct any <0 to 0
		script_extracta_ab_merge_complete$duration2 <- ifelse(script_extracta_ab_merge_complete$duration<0, 0, script_extracta_ab_merge_complete$duration)

		# add in a date range step to see if reduces impact of above
		script_extracta_ab_merge_complete2 <- script_extracta_ab_merge_complete %>%
								inner_join(flu_season_tab, by="flu_season")
			nrow(script_extracta_ab_merge_complete2) 
			length(unique(script_extracta_ab_merge_complete2$patientid)) 
				table(script_extracta_ab_merge_complete2$duration2)
					#still present but reduced
					extracta_more_365_duration2 <- subset(script_extracta_ab_merge_complete2, duration2>84)
					nrow(extracta_more_365_duration2) 
					#fix(extracta_more_365_duration2) #also no clear reason, but both do trend to earlier in date range (<2005)
				
		#check n quantity = 0
			extracta_quantity_0 <- subset(script_extracta_ab_merge_complete2, quantity==0)
				nrow(extracta_quantity_0) 
				#present but not a big problem
				
		#Let's calculate duration based on quantity + dose schedule
			script_extracta_ab_merge_complete2$duration3 <- round(script_extracta_ab_merge_complete2$quantity / script_extracta_ab_merge_complete2$daily_dose, digits=0)
				#clean up infinities (0 daily dose)
					script_extracta_ab_merge_complete2$duration3 <- ifelse(script_extracta_ab_merge_complete2$duration3=="Inf", 0, script_extracta_ab_merge_complete2$duration3)
					script_extracta_ab_merge_complete2$duration3 <- ifelse(script_extracta_ab_merge_complete2$duration3=="-Inf", 0, script_extracta_ab_merge_complete2$duration3)
				#clean up negative (n=1)
					script_extracta_ab_merge_complete2$duration3 <- ifelse(script_extracta_ab_merge_complete2$duration3<0, 0, script_extracta_ab_merge_complete2$duration3)
					
				#Set up binding columns rules				
				#If NA in one column, fill with the other
				script_extracta_ab_merge_complete2$duration4 <- ifelse(is.na(script_extracta_ab_merge_complete2$duration3), script_extracta_ab_merge_complete2$duration2, script_extracta_ab_merge_complete2$duration3)
					#let's look at zeroes
						extracta_zeroes <- subset(script_extracta_ab_merge_complete2, duration4==0)
							nrow(extracta_zeroes) 
							#fix(extracta_zeroes)							
				#If 0 in one column, fill with the other
				script_extracta_ab_merge_complete2$duration4 <- ifelse(((script_extracta_ab_merge_complete2$duration3==0 | is.na(script_extracta_ab_merge_complete2$duration3)) 
																			& script_extracta_ab_merge_complete2$duration2>0 
																			& !is.na(script_extracta_ab_merge_complete2$duration2)), 
																			script_extracta_ab_merge_complete2$duration2, script_extracta_ab_merge_complete2$duration4)
								
				#Improbables trickier
					extracta_more_365_duration3 <- subset(script_extracta_ab_merge_complete2, duration4>84)
						nrow(extracta_more_365_duration3) 
						
				#Take the minimum of duration2 and duration3 IF duration2>365
				script_extracta_ab_merge_complete3 <- script_extracta_ab_merge_complete2 %>%
												rowwise() %>%
												mutate(duration5 = min(duration2, duration3))
					script_extracta_ab_merge_complete3$duration5 <- ifelse(is.na(script_extracta_ab_merge_complete3$duration5), script_extracta_ab_merge_complete3$duration4, script_extracta_ab_merge_complete3$duration5)
					script_extracta_ab_merge_complete3$duration5 <- ifelse(script_extracta_ab_merge_complete3$duration5==0, script_extracta_ab_merge_complete3$duration4, script_extracta_ab_merge_complete3$duration5)
						table(script_extracta_ab_merge_complete3$duration5)
							#so 338K zero days and small number of improbables
							
				#Take zero days first
					extracta_zeroes2 <- subset(script_extracta_ab_merge_complete3, duration5==0)
						nrow(extracta_zeroes2) 
				#Take non-zero days
					extracta_not_zeroes <- subset(script_extracta_ab_merge_complete3, duration5!=0)
						nrow(extracta_not_zeroes) 
											
					#quantity and median duration per productname
					script_extracta_ab_merge_complete3$paste_productname_quantity <- paste(script_extracta_ab_merge_complete3$productname, script_extracta_ab_merge_complete3$quantity, sep="_")					
					extracta_not_zeroes$paste_productname_quantity <- paste(extracta_not_zeroes$productname, extracta_not_zeroes$quantity, sep="_")					
					extracta_zeroes2$paste_productname_quantity <- paste(extracta_zeroes2$productname, extracta_zeroes2$quantity, sep="_")					
						median_duration_for_quantity_duration3 <- aggregate(script_extracta_ab_merge_complete3$duration5, by=list(script_extracta_ab_merge_complete3$paste_productname_quantity), FUN=median)
							names(median_duration_for_quantity_duration3) <- c("paste_productname_quantity", "median_duration_quantity")
							median_duration_for_quantity_duration3$median_duration_quantity <- round(median_duration_for_quantity_duration3$median_duration_quantity, digits=0)
								median_duration_for_quantity_duration3 <- median_duration_for_quantity_duration3[order(median_duration_for_quantity_duration3$paste_productname_quantity, decreasing=FALSE),]
									nrow(median_duration_for_quantity_duration3) 

				#median prescriptions too
					median_prescriptions <- aggregate(extracta_not_zeroes$paste_productname_quantity, by=list(extracta_not_zeroes$paste_productname_quantity), FUN=length)
					median_prescription_values <- merge(median_duration_for_quantity_duration3, median_prescriptions, by.x="paste_productname_quantity", by.y="Group.1") 
							names(median_prescription_values) <- c("paste_productname_quantity", "median_duration_quantity", "n_prescription")
					#Round median to whole value
						median_prescription_values$median_duration_quantity <- round(median_prescription_values$median_duration_quantity, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values - 
					#CORRECT OBVIOUSLY WRONG HERE, THEN RE-DO DEPENDING ON WHAT COMES THROUGH WHEN MERGED
					#obviously wrong = 84< days duration when quantity suggests lower based on standard dosing regime
					#Put in 0 duration when clearly wrong but no obvious answer (i.e., when probably 1 bottle)
						#112< section
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_42", 14, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoram 250mg capsules_15", 5, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_48", 16, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoxicillin 250mg/5ml oral suspension_1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoxil 3g oral powder sachets sucrose free_14", 14, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Ampicillin 500mg capsules_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_78", 78, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Cefaclor 375mg modified-release tablets_144", 72, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Cefalexin 250mg tablets_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Ciprofloxacin 250mg tablets_1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_15", 7, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Ciproxin 250mg tablets_80", 40, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Clarithromycin 250mg/5ml oral suspension_70140", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Clarithromycin 500mg modified-release tablets_2010", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Co-amoxiclav 250mg/125mg tablets_2142", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Co-trimoxazole 80mg/400mg tablets_80", 40, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Dalacin C 75mg capsules_24", 6, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Erythrocin 500 tablets_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant capsules_3042", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Erythromycin 250mg gastro-resistant tablets_5628", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Flucloxacillin 500mg capsules_62", 16, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Klaricid 250mg tablets_12", 6, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Metronidazole 200mg tablets_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_140", 70, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_2000", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Metronidazole 400mg tablets_252", 84, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Nitrofurantoin 100mg capsules_1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Nitrofurantoin 50mg capsules_5628", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Norfloxacin 400mg tablets_-1", 0, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Sulfamethoxypyridazine 500mg tablets_100", 25, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Suprax 200mg tablets_10", 5, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Velosef 250mg capsules_-1", 0, median_prescription_values$median_duration_quantity)
														
						#<84 section	
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoxicillin 250mg capsules_114", 38, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Amoxicillin 3g oral powder sachets sugar free_12", 6, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Azithromycin 250mg capsules_39", 39, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Azithromycin 250mg tablets_72", 72, median_prescription_values$median_duration_quantity)
						median_prescription_values$median_duration_quantity <- ifelse(median_prescription_values$paste_productname_quantity=="Clindamycin 150mg capsules_35", 9, median_prescription_values$median_duration_quantity)				
							table(median_prescription_values$median_duration_quantity)
							#some high values still (max 507) but these are closer to believable on current evidence
				
				#Merge
					extracta_not_zeroes_duration3 <- merge(extracta_not_zeroes, median_duration_for_quantity_duration3, by="paste_productname_quantity")
						nrow(extracta_not_zeroes_duration3) 
							table(extracta_not_zeroes_duration3$median_duration_quantity)
			
				#Test on zeroes first
							extracta_zeroes3 <- merge(extracta_zeroes2, median_prescription_values, by="paste_productname_quantity")
								nrow(extracta_zeroes3) 
									table(extracta_zeroes3$median_duration_quantity)
				
				#review of excess 84
				extracta_zeroes3_excess_84 <- subset(extracta_zeroes3, median_duration_quantity>84)
					nrow(extracta_zeroes3_excess_84) 
						#these are believable - probably wrong, but can't justify it!
				
				#Merge into main dataset
					script_extracta_ab_merge_complete4 <- merge(script_extracta_ab_merge_complete3, median_prescription_values, by="paste_productname_quantity", all.x=TRUE) 
						nrow(script_extracta_ab_merge_complete4) 
						
				#Combine columns
						script_extracta_ab_merge_complete4$duration6 <- ifelse(script_extracta_ab_merge_complete4$duration5==0, script_extracta_ab_merge_complete4$median_duration_quantity, script_extracta_ab_merge_complete4$duration5)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
								script_extracta_ab_merge_complete4$duration6[is.na(script_extracta_ab_merge_complete4$duration6)] <- 0
									table(script_extracta_ab_merge_complete4$duration6)
										
						
				#Remaining zeroes
					extracta_remaining_zeroes <- subset(script_extracta_ab_merge_complete4, duration6==0)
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
				script_extracta_ab_merge_complete4 <- subset(script_extracta_ab_merge_complete4, duration6!=0)
					script_extracta_ab_merge_complete4 <- rbind(script_extracta_ab_merge_complete4, extracta_remaining_zeroes_merge)
						nrow(script_extracta_ab_merge_complete4) 
							
						
				#next batch of zeroes
				extracta_remaining_zeroes2 <- subset(script_extracta_ab_merge_complete4, duration6==0)
						nrow(extracta_remaining_zeroes2) 
												
				#Remaining zeroes are dodgy quantity, so go for median duration overall	
				#Define a median duration value per ProductName -PER QUANTITY TOO - CONSISTENT METHOD, THEN
					median_duration <- aggregate(extracta_not_zeroes$duration5, by=list(extracta_not_zeroes$productname), FUN=median)
					median_prescriptions <- aggregate(extracta_not_zeroes$productname, by=list(extracta_not_zeroes$productname), FUN=length)
					#MERGE
						median_prescription_values2 <- merge(median_duration, median_prescriptions, by="Group.1") 
							names(median_prescription_values2) <- c("productname", "median_course_duration", "n_prescription")
					#Round median to whole value
						median_prescription_values2$median_course_duration <- round(median_prescription_values2$median_course_duration, digits=0)
					
					#manual correction based on nearest neighbour of rarely prescribed extreme values
						median_prescription_values2$median_course_duration <- ifelse(median_prescription_values2$productname=="Amoram 250mg capsules", 7, median_prescription_values2$median_course_duration)
						median_prescription_values2$median_course_duration <- ifelse(median_prescription_values2$productname=="Dalacin C 75mg capsules", 6, median_prescription_values2$median_course_duration)
		
				#Input these values where duration=0
						#Test on zeroes first
							extracta_zeroes4 <- merge(extracta_remaining_zeroes2, median_prescription_values2, by="productname")
								nrow(extracta_zeroes4) 
									table(extracta_zeroes4$median_course_duration)
										#Not crazy values, might make most sense
										#some definitely wrong by this value, but does remove all 0s
										
					#Merge into main dataset
							script_extracta_ab_merge_complete4 <- merge(script_extracta_ab_merge_complete4, median_prescription_values2, by="productname", all.x=TRUE) 
								nrow(script_extracta_ab_merge_complete4) 
								
						#Combine columns
						script_extracta_ab_merge_complete4$duration7 <- ifelse(script_extracta_ab_merge_complete4$duration6==0, script_extracta_ab_merge_complete4$median_course_duration, script_extracta_ab_merge_complete4$duration6)
							#some NAs in duration6 as productname only appears in 0 day durations (therefore median impossible to know)
									table(script_extracta_ab_merge_complete4$duration7)
										#0 0 days remaining
																				
	#long duration issue
		#issue is where to draw the duration line - when does it become implausible?
			#then if excess, correct?
			#but how much in excess?
		
		#Correct duration>84 to median_duration_quantity
			script_extracta_ab_merge_complete4$duration7 <- ifelse(script_extracta_ab_merge_complete4$duration7>84, script_extracta_ab_merge_complete4$median_duration_quantity, script_extracta_ab_merge_complete4$duration7)
				script_extracta_ab_merge_complete4$duration7[is.na(script_extracta_ab_merge_complete4$duration7)] <- 0		
				
		#need correction of 0 days & NA days
			#this should be median duration for drug
			script_extracta_ab_merge_complete4$duration7 <- ifelse(script_extracta_ab_merge_complete4$duration7==0, script_extracta_ab_merge_complete4$median_course_duration, script_extracta_ab_merge_complete4$duration7)
		#	script_extracta_ab_merge_complete4$duration7 <- ifelse(is.na(script_extracta_ab_merge_complete4$duration7), script_extracta_ab_merge_complete4$median_course_duration, script_extracta_ab_merge_complete4$duration7)
				names(script_extracta_ab_merge_complete4)[47] <- "duration_final"
					script_extracta_ab_merge_complete_final <- subset(script_extracta_ab_merge_complete4,
																					select=c("patientid","pracid","issuedate","flu_season","productname",
																								"drugsubstancename","itemreport","duration_final"))
						nrow(script_extracta_ab_merge_complete_final) 
							script_extracta_ab_merge_complete_final <- unique(script_extracta_ab_merge_complete_final)
								nrow(script_extracta_ab_merge_complete_final) 								

		#one extreme value snuck through - 2120
		script_extracta_ab_merge_complete_final$duration_final <- ifelse(script_extracta_ab_merge_complete_final$duration_final==2120, 32, script_extracta_ab_merge_complete_final$duration_final)
		table(script_extracta_ab_merge_complete_final$duration_final)			
		
	#Need to save prescription list - should be same across all extracts							
		#fwrite(median_prescription_values, "P:\\Comparison_data\\antibiotic_median_course_duration_for_quantity_in_flu_season.csv")
		#fwrite(median_prescription_values2, "P:\\Comparison_data\\antibiotic_median_course_duration_in_flu_season.csv")
	
#select in season scripts only
#Limit to 1 October - 30 April for each season
		#Column to 1 year
		script_extracta_ab_merge_complete_final$issuedate_season_split <- strftime(script_extracta_ab_merge_complete_final$issuedate, format="2012-%m-%d")
			script_extracta_ab_merge_complete_final$flu_on_season <- ifelse(script_extracta_ab_merge_complete_final$issuedate_season_split<="2012-04-30" |
																				script_extracta_ab_merge_complete_final$issuedate_season_split>="2012-10-01", 1, 0)
				script_extracta_ab_merge_complete_final <- subset(script_extracta_ab_merge_complete_final, flu_on_season==1)
					nrow(script_extracta_ab_merge_complete_final) 
						script_extracta_ab_merge_complete_final$issuedate_season_split <- NULL
						script_extracta_ab_merge_complete_final$flu_on_season <- NULL

#################################################################################						
	#Now to move onto summarising these data by season!
		#prescriptions crossing seasons - approach?
			#Quantify
			#script end date
			script_extracta_ab_merge_complete_final$script_enddate <- script_extracta_ab_merge_complete_final$issuedate + script_extracta_ab_merge_complete_final$duration_final
				#script end season				
				script_extracta_ab_merge_complete_final$script_enddate <- as.Date(script_extracta_ab_merge_complete_final$script_enddate)
				script_extracta_ab_merge_complete_final$script_enddate_year <- format(script_extracta_ab_merge_complete_final$script_enddate, "%Y")
					script_extracta_ab_merge_complete_final$script_enddate_season_split <- strftime(script_extracta_ab_merge_complete_final$script_enddate, format="2012-%m-%d")
						script_extracta_ab_merge_complete_final$script_enddate_new_season <- ifelse(script_extracta_ab_merge_complete_final$script_enddate_season_split<="2012-08-31", as.numeric(script_extracta_ab_merge_complete_final$script_enddate_year)-1, as.numeric(script_extracta_ab_merge_complete_final$script_enddate_year))
							script_extracta_ab_merge_complete_final$scriptend_flu_season <- paste(script_extracta_ab_merge_complete_final$script_enddate_new_season, "season", sep="_")
								#remove columns
									script_extracta_ab_merge_complete_final$script_enddate_year <- NULL
									script_extracta_ab_merge_complete_final$script_enddate_season_split <- NULL
									script_extracta_ab_merge_complete_final$script_enddate_new_season <- NULL
				#How many don't match
					script_extracta_ab_merge_complete_final$not_match_season <- ifelse(script_extracta_ab_merge_complete_final$flu_season == script_extracta_ab_merge_complete_final$scriptend_flu_season, 0, 1)
						table(script_extracta_ab_merge_complete_final$not_match_season)
						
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
		extracta_not_matching_season_end <- subset(script_extracta_ab_merge_complete_final, not_match_season==1) 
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
		extracta_not_matching_season_start <- subset(script_extracta_ab_merge_complete_final, not_match_season==1) 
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
			script_extracta_ab_merge_complete_final_minus_not_match <- subset(script_extracta_ab_merge_complete_final, not_match_season==0) 
				nrow(script_extracta_ab_merge_complete_final_minus_not_match)
				
		#clean up
			#script_extracta_ab_merge_complete_final_minus_not_match$script_enddate <- NULL
			script_extracta_ab_merge_complete_final_minus_not_match$scriptend_flu_season <- NULL
			script_extracta_ab_merge_complete_final_minus_not_match$not_match_season <- NULL
		  
		#bind
		script_extracta_ab_merge_to_use <- rbind(script_extracta_ab_merge_complete_final_minus_not_match,
													extracta_not_matching_season_corrected)
			nrow(script_extracta_ab_merge_to_use) 	
				script_extracta_ab_merge_to_use <- unique(script_extracta_ab_merge_to_use)
					nrow(script_extracta_ab_merge_to_use) 	
							
		#order
			script_extracta_ab_merge_to_use <- script_extracta_ab_merge_to_use[order(script_extracta_ab_merge_to_use$patientid, script_extracta_ab_merge_to_use$issuedate, decreasing=FALSE),]
				script_extracta_ab_merge_to_use$duration_final <- as.numeric(script_extracta_ab_merge_to_use$duration_final)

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
		pt_list <- subset(script_extracta_ab_merge_to_use, select=c("patientid"))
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
	extracta_simplified <- subset(script_extracta_ab_merge_to_use, select=c("patientid", "issuedate", "script_enddate"))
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
		extracta_ab_exposure_summary <- lapply(new_names_list, function(i) ab_exposure(i))	
			toc() 
			extracta_ab_exposure_summary <- as.data.frame(do.call(rbind, extracta_ab_exposure_summary))
				nrow(extracta_ab_exposure_summary) 
										
	#Quick checks
		table(extracta_ab_exposure_summary$days_antibiotic_exposure)
			summ_se_tab_full(extracta_ab_exposure_summary$days_antibiotic_exposure)

		#by season
		aggregate(extracta_ab_exposure_summary$days_antibiotic_exposure, by=list(extracta_ab_exposure_summary$flu_season), FUN=median)
			#very consistent over likely analysis window (14 days)
								
# Save here to be safe
fwrite(extracta_ab_exposure_summary, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_ab_exposure_summary_oct_to_apr_v2.txt")

# #####################################################		
											
antibiotic_exposure_days_final9 <- extracta_ab_exposure_summary			
names(antibiotic_exposure_days_final9)[3] <- "days_antibiotic_exposure"												
			
			# #don't forget NA -> 0
			# antibiotic_exposure_days_final10 <- antibiotic_exposure_days_final9 %>%
			# 					mutate_at(c(3:12), ~replace_na(.,0))

#don't forget NA -> 0
antibiotic_exposure_days_final10 <- antibiotic_exposure_days_final9 %>%
	mutate_at(c(3:3), ~replace_na(.,0))
						
		#then merge with antibiotic presence/n script dataset
			#actually merge these separately, then re-order
			#presence will be a bit different to days (crossover script wont be covered!)

      library(stringr)

      extracta_patient_antibiotic_season_count12 <- extracta_patient_antibiotic_season_count12 %>%
        rename_with(
          .fn = ~ str_replace(., "nov_to_apr$", "oct_to_apr"),
          .cols = ends_with("nov_to_apr")
        )
		
		#merge with main dataset - CHANGE THESE!
		tic()
		flu_vaccine_seasons22 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE8_v2.txt")
			toc() 
				nrow(flu_vaccine_seasons22) 

		#merge presence
		flu_vaccine_seasons22$patientid <- as.factor(flu_vaccine_seasons22$patientid)
			tic()
			flu_vaccine_seasons23 <- flu_vaccine_seasons22 %>%
										left_join(extracta_patient_antibiotic_season_count12, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons23) 
			
		#merge days exposed
		antibiotic_exposure_days_final10$patientid <- as.factor(antibiotic_exposure_days_final10$patientid)
		tic()
			flu_vaccine_seasons24 <- flu_vaccine_seasons23 %>%
										left_join(antibiotic_exposure_days_final10, by=c("patientid", "flu_season"))
				toc() 
				nrow(flu_vaccine_seasons24) 
	
		#don't forget NA -> 0
		flu_vaccine_seasons25 <- flu_vaccine_seasons24 %>%
								mutate_at(c(190:210), ~replace_na(.,0))
			nrow(flu_vaccine_seasons25) 
				
      flu_vaccine_seasons26 <- flu_vaccine_seasons25
		
		#then SAVE
			fwrite(flu_vaccine_seasons26, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE9_v2.txt")

