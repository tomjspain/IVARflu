#OPEN R
usePackage <- function(p) 
{
  if (!is.element(p, installed.packages()[,1]))
    install.packages(p, dep = TRUE)
  library(p, character.only = TRUE)
}

usePackage("eeptools")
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
				nrow(exposure) #33956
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
#Load dataset
tic()
	flu_vaccine_seasons74 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_COMPLETE24_v2.txt")
		toc() 
			nrow(flu_vaccine_seasons74) 
			length(unique(flu_vaccine_seasons74$patientid)) 

#Restrict to relevant years
	#2011/12 to 2018/19 season
		flu_vaccine_seasons_years <- subset(flu_vaccine_seasons74, flu_season=="2011_season" |
																		flu_season=="2012_season" |
																		flu_season=="2013_season" |
																		flu_season=="2014_season" |
																		flu_season=="2015_season" |
																		flu_season=="2016_season" |
																		flu_season=="2017_season" |
																		flu_season=="2018_season")
			
			nrow(flu_vaccine_seasons_years) 
			length(unique(flu_vaccine_seasons_years$patientid)) 

#clean up
		gc()

#Issue with registration end date - minimum produces NAs
#re-do this
#end of registration
					#Find minimum date of both columns, calculate from this
						flu_vaccine_seasons_years2 <- transform(flu_vaccine_seasons_years, minimum_regenddate = pmin(regenddate, cprd_ddate))
							flu_vaccine_seasons_years2$minimum_regenddate <- ifelse(is.na(flu_vaccine_seasons_years2$minimum_regenddate),flu_vaccine_seasons_years2$regenddate, flu_vaccine_seasons_years2$minimum_regenddate)
								flu_vaccine_seasons_years2$minimum_regenddate <- as.Date(flu_vaccine_seasons_years2$minimum_regenddate)
				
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
				flu_vaccine_seasons_years3 <- merge(flu_vaccine_seasons_years2, flu_season_tab, by="flu_season", all.x=TRUE)
					flu_vaccine_seasons_years3 <- flu_vaccine_seasons_years3[order(flu_vaccine_seasons_years3$patientid, flu_vaccine_seasons_years3$flu_season, decreasing=FALSE),]
								
					#Regend based on any definition of registration ending								
					flu_vaccine_seasons_years3$regend_exclude <- ifelse(as.Date(flu_vaccine_seasons_years3$minimum_regenddate) >= flu_vaccine_seasons_years3$season_start & as.Date(flu_vaccine_seasons_years3$minimum_regenddate)<= flu_vaccine_seasons_years3$season_end, 1, 
																	ifelse(flu_vaccine_seasons_years3$season_start>=as.Date(flu_vaccine_seasons_years3$minimum_regenddate), 1, 0))
							flu_vaccine_seasons_years3$regend_exclude[is.na(flu_vaccine_seasons_years3$regend_exclude)] <- 0
								table(flu_vaccine_seasons_years3$regend_exclude)
								
					#death in season
					flu_vaccine_seasons_years3$death_in_season <- ifelse(as.Date(flu_vaccine_seasons_years3$cprd_ddate) >= flu_vaccine_seasons_years3$season_start & as.Date(flu_vaccine_seasons_years3$cprd_ddate)<= flu_vaccine_seasons_years3$season_end, 1, 0)
						flu_vaccine_seasons_years3$death_in_season[is.na(flu_vaccine_seasons_years3$death_in_season)] <- 0
						
					#death exclude
					flu_vaccine_seasons_years3$death_exclude <- ifelse(flu_vaccine_seasons_years3$season_start>=as.Date(flu_vaccine_seasons_years3$cprd_ddate), 1, 0)
						flu_vaccine_seasons_years3$death_exclude[is.na(flu_vaccine_seasons_years3$death_exclude)] <- 0
							
					#transfer in season
					flu_vaccine_seasons_years3$transfer_in_season <- ifelse(is.na(flu_vaccine_seasons_years3$cprd_ddate) & as.Date(flu_vaccine_seasons_years3$regenddate) >= flu_vaccine_seasons_years3$season_start & as.Date(flu_vaccine_seasons_years3$regenddate)<= flu_vaccine_seasons_years3$season_end, 1, 0)
							flu_vaccine_seasons_years3$transfer_in_season[is.na(flu_vaccine_seasons_years3$transfer_in_season)] <- 0					
					
					#transfer_exclude
						flu_vaccine_seasons_years3$transfer_exclude <- ifelse(flu_vaccine_seasons_years3$regend_exclude==1 & flu_vaccine_seasons_years3$death_in_season==0 & flu_vaccine_seasons_years3$death_exclude==0, 1, 0)
							flu_vaccine_seasons_years3$transfer_exclude[is.na(flu_vaccine_seasons_years3$transfer_exclude)] <- 0
						
					#There are some seasons above which shouldn't be there at all - get rid
					#transfer exclude
					flu_vaccine_seasons_years3$transfer_before_season <- ifelse(flu_vaccine_seasons_years3$transfer_exclude==1 & flu_vaccine_seasons_years3$transfer_in_season==0, 1, 0)					
						flu_vaccine_seasons_years4 <- subset(flu_vaccine_seasons_years3, transfer_before_season==0)
							nrow(flu_vaccine_seasons_years4) 
							length(unique(flu_vaccine_seasons_years4$patientid)) 
				
					#death exclude
					flu_vaccine_seasons_years5 <- subset(flu_vaccine_seasons_years4, death_exclude==0)
						nrow(flu_vaccine_seasons_years5) 
						length(unique(flu_vaccine_seasons_years5$patientid)) 

#Recalculate variably vaccinated cohort
#add indicator of year-by-year uptake variability
	#ALL AVAILABLE SEASONS
		#Sum of number of seasons available per patient
			pt_seasons <- data.frame(table(flu_vaccine_seasons_years5$patientid))
				names(pt_seasons) <- c("patientid", "seasons_available")
				
		#Sum of number of seasons with vacc per patient
			pt_flu_season_list_merged_65over4_vacc <- subset(flu_vaccine_seasons_years5, flu_vaccinated==1)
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

					
		#Quick check of partially vaccinated individuals
			#whole population
			summ_se_tab_full(pt_flu_vacc_season_merge$seasons_available)
			
			summ_se_tab_full(pt_flu_vacc_season_merge$proportion_seasons_flu_vaccinated)
						
			#partially vaccinated population
				extracta_partial_vacc <- subset(pt_flu_vacc_season_merge, partial_flu_vaccinated==1)
					nrow(extracta_partial_vacc) 
					length(unique(extracta_partial_vacc$patientid)) 

					summ_se_tab_full(extracta_partial_vacc$seasons_available)
					
					summ_se_tab_full(extracta_partial_vacc$proportion_seasons_flu_vaccinated)

		
gc()

	#FULLY AVAILABLE SEASONS ONLY
		#Select full seasons
			pt_flu_season_list_merged_65over4_full_season <- subset(flu_vaccine_seasons_years5, available_time_in_season==365)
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

			

		#Quick check of partially vaccinated individuals
			#whole population
			summ_se_tab_full(pt_flu_vacc_season_merge_full_season$full_seasons_available)
			
			summ_se_tab_full(pt_flu_vacc_season_merge_full_season$proportion_full_seasons_flu_vaccinated)

						
			#partially vaccinated population
				extracta_partial_vacc_full_season <- subset(pt_flu_vacc_season_merge_full_season, partial_flu_vaccinated_full_season==1)
					nrow(extracta_partial_vacc_full_season) #34315
					length(unique(extracta_partial_vacc_full_season$patientid)) #34315

					summ_se_tab_full(extracta_partial_vacc_full_season$full_seasons_available)
					
					summ_se_tab_full(extracta_partial_vacc_full_season$proportion_full_seasons_flu_vaccinated)
			
	#Merge both together
		pt_flu_vacc_season_merge_final <- merge(pt_flu_vacc_season_merge, pt_flu_vacc_season_merge_full_season, by="patientid", all.x=TRUE)
			nrow(pt_flu_vacc_season_merge_final) 
	
	#remove existing columns from dataset
		flu_vaccine_seasons_years5$proportion_seasons_flu_vaccinated <- NULL
		flu_vaccine_seasons_years5$fully_flu_vaccinated <- NULL
		flu_vaccine_seasons_years5$partial_flu_vaccinated <- NULL
		flu_vaccine_seasons_years5$never_flu_vaccinated <- NULL
		flu_vaccine_seasons_years5$full_seasons_available <- NULL
		flu_vaccine_seasons_years5$full_seasons_vaccinated <- NULL
		flu_vaccine_seasons_years5$proportion_full_seasons_flu_vaccinated <- NULL
		flu_vaccine_seasons_years5$fully_flu_vaccinated_full_season <- NULL
		flu_vaccine_seasons_years5$partial_flu_vaccinated_full_season <- NULL
		flu_vaccine_seasons_years5$never_flu_vaccinated_full_season <- NULL
		flu_vaccine_seasons_years5$seasons_available <- NULL
		flu_vaccine_seasons_years5$seasons_vaccinated <- NULL
		flu_vaccine_seasons_years5$season_start <- NULL
		flu_vaccine_seasons_years5$season_end <- NULL
		flu_vaccine_seasons_years5$regend_exclude <- NULL
		flu_vaccine_seasons_years5$death_exclude <- NULL
		flu_vaccine_seasons_years5$transfer_exclude <- NULL
		flu_vaccine_seasons_years5$transfer_before_season <- NULL
	
		gc()

	#Then merge with whole dataset
	extracta_flu_vaccine_seasons_years_vacc_propns <- merge(flu_vaccine_seasons_years5, pt_flu_vacc_season_merge_final, by="patientid")
		nrow(extracta_flu_vaccine_seasons_years_vacc_propns) 
			length(unique(extracta_flu_vaccine_seasons_years_vacc_propns$patientid)) 
		
gc()

fwrite(extracta_flu_vaccine_seasons_years_vacc_propns, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\extracta_flu_vaccine_seasons_years_vacc_propns_v2.txt")



	#column name clean up
		names(extracta_flu_vaccine_seasons_years_vacc_propns) <- gsub("[\\.]x", "", names(extracta_flu_vaccine_seasons_years_vacc_propns))
		
	#################################################################
		#add in WHO flu season data
	flu_cases <- vroom("P:\\Comparison_data\\Influenza_confirmed_cases_england.csv")	
		nrow(flu_cases) #
		
		#merge
		tic()
		extracta_flu_vaccine_seasons_years_vacc_propns <- extracta_flu_vaccine_seasons_years_vacc_propns %>%
															left_join(flu_cases, by="flu_season")
			toc() 
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns) 
				
		# #re-order
		# extracta_flu_vaccine_seasons_years_vacc_propns <- subset(extracta_flu_vaccine_seasons_years_vacc_propns, select=c(1:82, 535:541, 83:534)) 
	
    ### 2010 season addition
# Subset for 2010 season only
flu_vaccine_seasons75 <- subset(flu_vaccine_seasons74, flu_season == "2010_season")

# Keep only the four specified columns
flu_vaccine_seasons76 <- flu_vaccine_seasons75[, 
  c("patientid", 
    "flu_season", 
    "days_antibiotic_exposure", 
    "days_antibiotic_exposure_sept_to_apr")]

		fwrite(flu_vaccine_seasons76, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_2010_prescribing_v2.txt")

	#Save as full dataset
	tic()
	fwrite(extracta_flu_vaccine_seasons_years_vacc_propns, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_V4_v2.txt")
		toc() 
	
	#Save variably vaccinated cohort - all individuals
	extracta_variably_vaccinated_all <- subset(extracta_flu_vaccine_seasons_years_vacc_propns, partial_flu_vaccinated==1)
		nrow(extracta_variably_vaccinated_all) 
		length(unique(extracta_variably_vaccinated_all$patientid)) 
			tic()
				fwrite(extracta_variably_vaccinated_all, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_variably_vaccinated_V4_v2.txt")
					toc() 
	
	#Save variably vaccinated cohort - just those with full seasons available
	extracta_variably_vaccinated_full <- subset(extracta_flu_vaccine_seasons_years_vacc_propns, partial_flu_vaccinated_full_season==1)
		nrow(extracta_variably_vaccinated_full) 
		length(unique(extracta_variably_vaccinated_full$patientid)) 
			tic()
				fwrite(extracta_variably_vaccinated_full, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_variably_vaccinated_full_season_V4_v2.txt")
					toc() 
			
	#variably vacc excluding first incomplete season, excluding transfer out seasons BUT including death in season
		#exclude registered_in_season
		extracta_exc_reginseason <- subset(extracta_flu_vaccine_seasons_years_vacc_propns, registered_in_season==0)
			nrow(extracta_exc_reginseason) 
			length(unique(extracta_exc_reginseason$patientid)) 
		
		#exclude transfer out seasons BUT including death in season
			extracta_exc_reginseason_transferout <- subset(extracta_exc_reginseason, transfer_in_season==0)
				nrow(extracta_exc_reginseason_transferout) 
				length(unique(extracta_exc_reginseason_transferout$patientid)) 
					#there are records with <365 days available in season	
					#these ALL relate to deaths in season
		
		#Save it
			tic()
				fwrite(extracta_exc_reginseason_transferout, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_V4_v2.txt")
					toc() 
			
	#Then need variably vaccinated
		#no full season availables as have already selected (minus deaths in season)
			#full vaccinated
			extracta_exc_reginseason_transferout_full_flu_vax <- subset(extracta_exc_reginseason_transferout, fully_flu_vaccinated==1)	
				nrow(extracta_exc_reginseason_transferout_full_flu_vax) 
					tic()
					fwrite(extracta_exc_reginseason_transferout_full_flu_vax, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_FULLY_VACCINATED_COHORT_V4_v2.txt")
						toc() 
		
			#partial vaccinated
			extracta_exc_reginseason_transferout_partial_flu_vax <- subset(extracta_exc_reginseason_transferout, partial_flu_vaccinated==1)				
				nrow(extracta_exc_reginseason_transferout_partial_flu_vax) 
					tic()
						fwrite(extracta_exc_reginseason_transferout_partial_flu_vax, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_PARTIAL_VACCINATED_COHORT_V4_v2.txt")
							toc() 
							
			#never vaccinated
			extracta_exc_reginseason_transferout_never_flu_vax <- subset(extracta_exc_reginseason_transferout, never_flu_vaccinated==1)				
				nrow(extracta_exc_reginseason_transferout_never_flu_vax) 
					tic()
						fwrite(extracta_exc_reginseason_transferout_never_flu_vax, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_NEVER_VACCINATED_COHORT_V4_v2.txt")
							toc() 
						
	#Flat full dataset - for demographics
		#one line per patient summary
			#need a version per version of dataset above
	extracta_flu_vaccine_seasons_years_vacc_propns_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns,
																	select=c("patientid","age_in_season","gender","e2019_imd_5",
																			"e2011_urban_rural","summarised_ethnicity","pracid","prac_region",
																			"interaction_count","seasons_available","seasons_vaccinated","proportion_seasons_flu_vaccinated",
																			"fully_flu_vaccinated","partial_flu_vaccinated","never_flu_vaccinated","full_seasons_available",
																			"full_seasons_vaccinated","proportion_full_seasons_flu_vaccinated","fully_flu_vaccinated_full_season","partial_flu_vaccinated_full_season",
																			"never_flu_vaccinated_full_season","combined_sum_comorbidity_score","flu_at_risk_count","flu_at_risk_presence",
																			"flu_vaccinated_under_65","flu_vaccinated_at_64"))
		nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat) 
		length(unique(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid)) 
			
			#summarise up some variables
			#interaction_count
			extracta_flu_vaccine_seasons_years_vacc_propns_flat_interaction_count <- aggregate(extracta_flu_vaccine_seasons_years_vacc_propns_flat$interaction_count, by=list(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid), FUN=median)
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat_interaction_count) 
					names(extracta_flu_vaccine_seasons_years_vacc_propns_flat_interaction_count) <- c("patientid", "median_interaction_count")
			#age_in_season
			extracta_flu_vaccine_seasons_years_vacc_propns_flat_age_in_season <- aggregate(extracta_flu_vaccine_seasons_years_vacc_propns_flat$age_in_season, by=list(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid), FUN=median)
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat_age_in_season) 
					names(extracta_flu_vaccine_seasons_years_vacc_propns_flat_age_in_season) <- c("patientid", "median_age_in_season")
			#flu_at_risk_presence		
			extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_presence <- aggregate(extracta_flu_vaccine_seasons_years_vacc_propns_flat$flu_at_risk_presence, by=list(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid), FUN=median)
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_presence) 
					names(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_presence) <- c("patientid", "median_flu_at_risk_presence")
			#flu_at_risk_count		
			extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_count <- aggregate(extracta_flu_vaccine_seasons_years_vacc_propns_flat$flu_at_risk_count, by=list(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid), FUN=median)
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_count) 
					names(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_count) <- c("patientid", "median_flu_at_risk_count")
			#combined_sum_comorbidity_score
			extracta_flu_vaccine_seasons_years_vacc_propns_flat_combined_sum_comorbidity_score <- aggregate(extracta_flu_vaccine_seasons_years_vacc_propns_flat$combined_sum_comorbidity_score, by=list(extracta_flu_vaccine_seasons_years_vacc_propns_flat$patientid), FUN=median)
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat_combined_sum_comorbidity_score) 
					names(extracta_flu_vaccine_seasons_years_vacc_propns_flat_combined_sum_comorbidity_score) <- c("patientid", "median_combined_sum_comorbidity_score")
						
		#Unique others
		extracta_flu_vaccine_seasons_years_vacc_propns_flat2 <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat,
																	select=c("patientid","gender","e2019_imd_5","e2011_urban_rural",
																			"summarised_ethnicity","pracid","prac_region","seasons_available",
																			"seasons_vaccinated","proportion_seasons_flu_vaccinated",
																			"fully_flu_vaccinated","partial_flu_vaccinated","never_flu_vaccinated","full_seasons_available",
																			"full_seasons_vaccinated","proportion_full_seasons_flu_vaccinated","fully_flu_vaccinated_full_season","partial_flu_vaccinated_full_season",
																			"never_flu_vaccinated_full_season",
																			"flu_vaccinated_under_65","flu_vaccinated_at_64"))
			extracta_flu_vaccine_seasons_years_vacc_propns_flat2 <- unique(extracta_flu_vaccine_seasons_years_vacc_propns_flat2)
			nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat2) 
			length(unique(extracta_flu_vaccine_seasons_years_vacc_propns_flat2$patientid)) 
				#this is fine
				
		#now merge in above
			#interaction_count
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3 <- extracta_flu_vaccine_seasons_years_vacc_propns_flat2 %>%
																		inner_join(extracta_flu_vaccine_seasons_years_vacc_propns_flat_interaction_count, by="patientid")
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat3) 
								
			#age_in_season
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3 <- extracta_flu_vaccine_seasons_years_vacc_propns_flat3 %>%
																		inner_join(extracta_flu_vaccine_seasons_years_vacc_propns_flat_age_in_season, by="patientid")
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat3) 
					
			#flu_at_risk_presence		
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3 <- extracta_flu_vaccine_seasons_years_vacc_propns_flat3 %>%
																		inner_join(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_presence, by="patientid")
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat3) 
					
			#flu_at_risk_count
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3 <- extracta_flu_vaccine_seasons_years_vacc_propns_flat3 %>%
																		inner_join(extracta_flu_vaccine_seasons_years_vacc_propns_flat_flu_at_risk_count, by="patientid")
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat3) 
		
			#combined_sum_comorbidity_score
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3 <- extracta_flu_vaccine_seasons_years_vacc_propns_flat3 %>%
																		inner_join(extracta_flu_vaccine_seasons_years_vacc_propns_flat_combined_sum_comorbidity_score, by="patientid")
				nrow(extracta_flu_vaccine_seasons_years_vacc_propns_flat3) 
		
		#save it
		tic()
			fwrite(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_FLAT_v2.txt")
				toc() #7

		#Now do cut downs
		length(unique(extracta_variably_vaccinated_all$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_variably_vaccinated_all$patientid, 1, 0)
				extracta_variably_vaccinated_all_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_variably_vaccinated_all_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_variably_vaccinated_all_flat) 
						#save it
							tic()
								fwrite(extracta_variably_vaccinated_all_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_variably_vaccinated_FLAT_v2.txt")
									toc() 
							
			
		#Save variably vaccinated cohort - just those with full seasons available
		length(unique(extracta_variably_vaccinated_full$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_variably_vaccinated_full$patientid, 1, 0)
				extracta_variably_vaccinated_full_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_variably_vaccinated_full_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_variably_vaccinated_full_flat) 
						#save it
							tic()
								fwrite(extracta_variably_vaccinated_full_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_variably_vaccinated_full_season_FLAT_v2.txt")
									toc() 
						
		#variably vacc excluding first incomplete season, excluding transfer out seasons BUT including death in season
		length(unique(extracta_exc_reginseason_transferout$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_exc_reginseason_transferout$patientid, 1, 0)
				extracta_exc_reginseason_transferout_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_exc_reginseason_transferout_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_exc_reginseason_transferout_flat) 
						#save it
							tic()
								fwrite(extracta_exc_reginseason_transferout_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_variably_vaccinated_full_season_FLAT_v2.txt")
									toc() 
								
						
		#full vaccinated
		length(unique(extracta_exc_reginseason_transferout_full_flu_vax$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_exc_reginseason_transferout_full_flu_vax$patientid, 1, 0)
				extracta_exc_reginseason_transferout_full_flu_vax_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_exc_reginseason_transferout_full_flu_vax_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_exc_reginseason_transferout_full_flu_vax_flat) 
						#save it
							tic()
								fwrite(extracta_exc_reginseason_transferout_full_flu_vax_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_FULLY_VACCINATED_COHORT_FLAT_v2.txt")
									toc() 
								
			#partial vaccinated
			length(unique(extracta_exc_reginseason_transferout_partial_flu_vax$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_exc_reginseason_transferout_partial_flu_vax$patientid, 1, 0)
				extracta_exc_reginseason_transferout_partial_flu_vax_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_exc_reginseason_transferout_partial_flu_vax_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_exc_reginseason_transferout_partial_flu_vax_flat) 
						#save it
							tic()
								fwrite(extracta_exc_reginseason_transferout_partial_flu_vax_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_PARTIAL_VACCINATED_COHORT_FLAT_v2.txt")
									toc()
						
			#never vaccinated
			length(unique(extracta_exc_reginseason_transferout_never_flu_vax$patientid)) 
			extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- ifelse(extracta_flu_vaccine_seasons_years_vacc_propns_flat3$patientid %in% extracta_exc_reginseason_transferout_never_flu_vax$patientid, 1, 0)
				extracta_exc_reginseason_transferout_never_flu_vax_flat <- subset(extracta_flu_vaccine_seasons_years_vacc_propns_flat3, keep==1)
					extracta_exc_reginseason_transferout_never_flu_vax_flat$keep <- NULL
					extracta_flu_vaccine_seasons_years_vacc_propns_flat3$keep <- NULL
						nrow(extracta_exc_reginseason_transferout_never_flu_vax_flat)
						#save it
							tic()
								fwrite(extracta_exc_reginseason_transferout_never_flu_vax_flat, "P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_NEVER_VACCINATED_COHORT_FLAT_v2.txt")
									toc()
							
#FINISHED
#####################################################################################							
#####################################################################################							
#####################################################################################							
#####################################################################################							
#####################################################################################							
#####################################################################################								
