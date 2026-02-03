# -------------------- starting -------------------------------------- ####
setwd("C:/Users/Usuario/Dropbox/PUCP/Investigaciones/Dora Herrera")
#loading required packages
library(foreign)
library(dplyr)
library(lavaan)
library(psych)
library(MVN)
library(semTools)
library(rstatix)
library(tidyverse)
library(cluster)
library(factoextra)
library(gridExtra)
library(heplots)
library(olsrr)
library(MANOVA.RM)
library(eduFunciones)

#loading the dataset
df <- read.spss(file = "Dataset MX, R.sav",
                use.value.labels = TRUE,
                to.data.frame = TRUE)

#reversing item
df$FTOS_5 <- (df$FTOS_5-8)*(-1)

#dataset without incomplete answers in the FTOS
df1 <- df[-which(is.na(df[23:30])),]

#dataset without incomplete answers in the LPS
df2 <- df[-which(is.na(df[31:38])),]

#dataset without incomplete answers in the SH
df3 <- df[-which(is.na(df[39])),]

# -------------------- FTOS ------------------------------------------ ####
# sociodemographics ####

#age
describe(df1$age)

#gender
porcentaje(df1$gender)
prop.table(table(df1$gender))
.48+.95
#race
apply(df1[4:13], 2, porcentaje)
df1[4:13] %>% map(~round(prop.table(table(.x)), 3))

#education (10 response categories)
porcentaje(droplevels(df1$education))
table(df1$education)
prop.table(table(df1$education))

#reducing the number of categories in education
df1$education <- as.numeric(df1$education)
df1$education_group <- cut(df1$education, c(0,1,3,5,10),
                          labels=c("incomplete elementary school",
                                   "elementary school",
                                   "high school",
                                   "high education"))

#education (4 categories)
porcentaje(droplevels(df1$education_group))
prop.table(table(df1$education_group))

#ocupation
apply(df1[15:20], 2, table)
df1[15:20] %>% map(~porcentaje(.x))

# detecting outliers ####
#FTOS
mah_FTOS <- mahalanobis_distance(df1[23:30]) #computing M
count(subset(mah_FTOS, mah_FTOS$is.outlier=="TRUE")) #number of outliers

#integrating M to df1
df1$is.outlier_FTOS <- mah_FTOS$is.outlier
df1_n.out <- subset(df1, df1$is.outlier_FTOS=='FALSE')
  
# normality ####
Norm_FTOS <- mvn(df1[23:30], mvnTest = c("mardia"),
                 R = 1,
                 univariateTest = c("SW"))

Norm_FTOS$multivariateNormality$Statistic #Mardia test (multivariate normality)
Norm_FTOS$multivariateNormality$`p value` #Mardia test - p values
Norm_FTOS$univariateNormality$`p value` #Shapiro-Wilk test (univariate normality)

# CFA (preparation) ####

#descriptive statistics - items
describe(df1[23:30])

#frequencies in each response category
apply(df1[23:30], 2, table)

#setting the 2-factor model
Model.FTOS <- "Dis =~ FTOS_1 + FTOS_4 + FTOS_5
               Imp =~ FTOS_2 + FTOS_3 + FTOS_6 + FTOS_7 + FTOS_8"

#setting the unidimensional model
Model.FTOS_uni <- "FTO =~ FTOS_1 + FTOS_4 + FTOS_5
                   + FTOS_2 + FTOS_3 + FTOS_6 + FTOS_7 + FTOS_8"

# 2-factor model ####
fit.FTOS <- cfa(model = Model.FTOS, data = df1, estimator= "mlr")
summary(fit.FTOS, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fit_measures <- c("chisq.scaled", "df.scaled", "pvalue.scaled",
                  "cfi.scaled", "tli.scaled", "rmsea.scaled",
                  "rmsea.ci.lower.scaled", "rmsea.ci.upper.scaled", "srmr")

fitMeasures(fit.FTOS, fit_measures)

#factor loadings
inspect(fit.FTOS, what = "std")$lambda

#correlations between factors
inspect(fit.FTOS, what = "std")$psi

#reliability
reliability(fit.FTOS, return.total = TRUE)

#modification indices
modindices(fit.FTOS, standardized = TRUE, sort. = TRUE)

# 2-factor model (without outliers) ####
fit.FTOS_n.out <- cfa(model = Model.FTOS, data = df1_n.out, estimator= "mlr",std.lv=T)
summary(fit.FTOS_n.out, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.FTOS_n.out, fit_measures)

#compare fit indices (with and without outliers)
compareFit(fit.FTOS, fit.FTOS_n.out)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.FTOS_n.out, what = "std")$lambda

#correlations between factors
inspect(fit.FTOS_n.out, what = "std")$psi

#reliability
reliability(fit.FTOS_n.out, return.total = TRUE)

#modification indices
modindices(fit.FTOS_n.out, standardized = TRUE, sort. = TRUE)

# unidimensional model ####
fit.FTOS_uni <- cfa(model = Model.FTOS_uni, data = df1, estimator= "mlr")
summary(fit.FTOS_uni, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.FTOS_uni, fit_measures)

#compare fit indices (2-factor and unidimensional)
compareFit(fit.FTOS, fit.FTOS_uni)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.FTOS_uni, what = "std")$lambda

#reliability
reliability(fit.FTOS_uni)

# unidimensional model (without outliers) ####
fit.FTOS_uni_n.out <- cfa(model = Model.FTOS_uni, data = df1_n.out, estimator= "mlr")
summary(fit.FTOS_uni_n.out, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.FTOS_uni_n.out, fit_measures)

#compare fit indices (unidimensional with and without outliers)
compareFit(fit.FTOS_uni, fit.FTOS_uni_n.out)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.FTOS_uni_n.out, what = "std")$lambda

#reliability
reliability(fit.FTOS_uni_n.out)

# descriptives ####

#summing direct scores
df1_n.out$direct_Dis <- rowSums(df1_n.out[c(23,26,27)]) / 3
df1_n.out$direct_Imp <- rowSums(df1_n.out[c(24,25,28,29,30)]) / 5

#describing direct scores (with outliers)
describe(df1_n.out$direct_Dis)
describe(df1_n.out$direct_Imp)
apply(df1_n.out[71:72], 2, shapiro.test) #Shapiro-Wilk test

#ceiling effect
count(df1_n.out[df1_n.out$direct_Dis==7,])/count(df1_n.out)
count(df1_n.out[df1_n.out$direct_Imp==7,])/count(df1_n.out)

#floor effect
count(df1_n.out[df1_n.out$direct_Imp==1,])/count(df1_n.out)
count(df1_n.out[df1_n.out$direct_Dis==1,])/count(df1_n.out)

# invariance (gender) ####

#creating dataset only with males and females
df1_n.out_gender <- df1_n.out
df1_n.out_gender$gender[df1_n.out_gender$gender=="I'd rather not answer"] <- NA
df1_n.out_gender$gender[df1_n.out_gender$gender=="TGNC"] <- NA
df1_n.out_gender$gender[df1_n.out_gender$gender=="invalid"] <- NA
df1_n.out_gender <- df1_n.out_gender[-which(is.na(df1_n.out_gender$gender)),]
df1_n.out_gender$gender <- factor(df1_n.out_gender$gender)
table(df1_n.out_gender$gender)

#configural model
fit.FTOS_inv_gender_1 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_gender,
  estimator = "MLR",
  group = "gender"
)

#metric model
fit.FTOS_inv_gender_2 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_gender,
  estimator = "MLR",
  group = "gender",
  group.equal = "loadings"
)

#scalar model
fit.FTOS_inv_gender_3 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_gender,
  estimator = "MLR",
  group = "gender",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.FTOS_inv_gender_1,
           fit.FTOS_inv_gender_2,
           fit.FTOS_inv_gender_3)@fit[fit_measures] %>% round(digits=3)

#qui-squares scaled test
anova(fit.FTOS_inv_gender_1,
      fit.FTOS_inv_gender_2,
      fit.FTOS_inv_gender_3)

#comparing fit indices
compareFit(fit.FTOS_inv_gender_1,
           fit.FTOS_inv_gender_2,
           fit.FTOS_inv_gender_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (age) ####

#creating three age groups: 18-24, 25-65
df1_n.out$age_group <- cut(df1_n.out$age, c(17,24,65),
                     labels=c("18-24", "25-65"))
table(df1_n.out$age_group)

#configural model
fit.FTOS_inv_age_1 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "age_group"
)

#metric model
fit.FTOS_inv_age_2 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = "loadings"
)

#scalar model
fit.FTOS_inv_age_3 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.FTOS_inv_age_1,
           fit.FTOS_inv_age_2,
           fit.FTOS_inv_age_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.FTOS_inv_age_1,
      fit.FTOS_inv_age_2,
      fit.FTOS_inv_age_3)

#comparing fit indices
compareFit(fit.FTOS_inv_age_1,
           fit.FTOS_inv_age_2,
           fit.FTOS_inv_age_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#creating fuction to detect the highest intercept differences
inv.partial <- function(fit){
  require(lavaan)
  lvt.uni <- lavTestScore(fit, cumulative = T, epc = TRUE)$uni ## lvt.uni = lavtest uni
  sff.pt <- parTable(fit)
  lvt.uni <- lvt.uni[order(lvt.uni[,4],decreasing = T),]
  lvt.uni <- lvt.uni[lvt.uni$p.value <= 0.05, ]
  i <- c(); values <- c()
  for(i in 1:nrow(lvt.uni)){
    values[i] <- paste(sff.pt[sff.pt$label == lvt.uni[i,1] & sff.pt$plabel == lvt.uni[i,3], 2:4], collapse = " ")
  }
  return(list(values, lvt.uni$X2))
}

#detecting the highest intercept differences
inv.partial(fit.FTOS_inv_age_3)

#partial scalar model (item FTOS_6)
fit.FTOS_inv_age_4 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = c("loadings", "intercepts"),
  group.partial = "FTOS_6 ~1"
)

#fit measures
fitMeasures(fit.FTOS_inv_age_4, fit_measures)

#qui-square scaled test
anova(fit.FTOS_inv_age_2,
      fit.FTOS_inv_age_4)

#comparing fit indices
compareFit(fit.FTOS_inv_age_2,
           fit.FTOS_inv_age_4)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (education) ####

#creating two groups: with or without a college degree
df1_n.out$high_education <- case_when(
  df1_n.out$education_group!="high education" ~ "no",
  df1_n.out$education_group=="high education" ~ "yes")

df1_n.out_education <- df1_n.out[-which(is.na(df1_n.out$high_education)),]
table(df1_n.out$high_education)

#configural model
fit.FTOS_inv_education_1 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "high_education"
)

#metric model
fit.FTOS_inv_education_2 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = "loadings"
)

#scalar model
fit.FTOS_inv_education_3 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.FTOS_inv_education_1,
           fit.FTOS_inv_education_2,
           fit.FTOS_inv_education_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.FTOS_inv_education_1,
      fit.FTOS_inv_education_2,
      fit.FTOS_inv_education_3)

#comparing fit indices
compareFit(fit.FTOS_inv_education_1,
           fit.FTOS_inv_education_2,
           fit.FTOS_inv_education_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#detecting the highest intercept differences
inv.partial(fit.FTOS_inv_education_3)

#partial scalar model (item FTOS_6)
fit.FTOS_inv_education_4 <- cfa(
  model = Model.FTOS,
  data = df1_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = c("loadings", "intercepts"),
  group.partial = "FTOS_6 ~1"
)

#fit measures
fitMeasures(fit.FTOS_inv_education_4, fit_measures)

#qui-square scaled test
anova(fit.FTOS_inv_education_2,
      fit.FTOS_inv_education_4)

#comparing fit indices
compareFit(fit.FTOS_inv_education_2,
           fit.FTOS_inv_education_4)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (occupation) ####

#creading two groups: students and workers
df1_n.out$occupation <- case_when(
  df1_n.out$occupation_student=="filled in" & df1_n.out$occupation_worker=="filled in" ~ "invalid",
  df1_n.out$occupation_student=="filled in" & df1_n.out$occupation_worker=="not filled in" ~ "student",
  df1_n.out$occupation_student=="not filled in" & df1_n.out$occupation_worker=="filled in" ~ "worker",
  df1_n.out$occupation_student=="not filled in" & df1_n.out$occupation_worker=="not filled in" ~ "invalid")

table(df1_n.out$occupation)

df1_n.out$occupation[df1_n.out$occupation=="invalid"] <- NA

df1_n.out_occupation <- df1_n.out[-which(is.na(df1_n.out$occupation)),]
table(df1_n.out_occupation$occupation)

#configural model
fit.FTOS_inv_occupation_1 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_occupation,
  estimator = "MLR",
  group = "occupation"
)

#metric model
fit.FTOS_inv_occupation_2 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_occupation,
  estimator = "MLR",
  group = "occupation",
  group.equal = "loadings"
)

#scalar model
fit.FTOS_inv_occupation_3 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_occupation,
  estimator = "MLR",
  group = "occupation",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.FTOS_inv_occupation_1,
           fit.FTOS_inv_occupation_2,
           fit.FTOS_inv_occupation_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.FTOS_inv_occupation_1,
      fit.FTOS_inv_occupation_2,
      fit.FTOS_inv_occupation_3)

#comparing fit indices
compareFit(fit.FTOS_inv_occupation_1,
           fit.FTOS_inv_occupation_2,
           fit.FTOS_inv_occupation_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (covid) ####
table(df1_n.out$COVID1)
table(df1_n.out$COVID2)

#computing the product of the two covid variables
df1_n.out$covid <- df1_n.out$COVID1*df1_n.out$COVID2
describe(df1_n.out$covid)

#creating two groups according to the median
df1_n.out$covid_group <- case_when(
  df1_n.out$covid <= 4 ~ "low",
  df1_n.out$covid > 4 ~ "high")

table(df1_n.out$covid_group)

df1_n.out_covid <- df1_n.out[-which(is.na(df1_n.out$covid_group)),]

#configural model
fit.FTOS_inv_covid_1 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_covid,
  estimator = "MLR",
  group = "covid_group"
)

#metric model
fit.FTOS_inv_covid_2 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_covid,
  estimator = "MLR",
  group = "covid_group",
  group.equal = "loadings"
)

#scalar model
fit.FTOS_inv_covid_3 <- cfa(
  model = Model.FTOS,
  data = df1_n.out_covid,
  estimator = "MLR",
  group = "covid_group",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.FTOS_inv_covid_1,
           fit.FTOS_inv_covid_2,
           fit.FTOS_inv_covid_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.FTOS_inv_covid_1,
      fit.FTOS_inv_covid_2,
      fit.FTOS_inv_covid_3)

#comparing fit indices
compareFit(fit.FTOS_inv_covid_1,
           fit.FTOS_inv_covid_2,
           fit.FTOS_inv_covid_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# -------------------- LPS ------------------------------------------ ####
# sociodemographics ####

#age
describe(df2$age)

#gender
porcentaje(df2$gender)
prop.table(table(df2$gender))

#race
apply(df2[4:13], 2, porcentaje)
df2[4:13] %>% map(~round(prop.table(table(.x)), 3))

#education (10 response categories)
table(df2$education)
prop.table(table(df2$education))

#reducing the number of categories in education
df2$education <- as.numeric(df2$education)
df2$education_group <- cut(df2$education, c(0,1,3,5,10),
                           labels=c("incomplete elementary school",
                                    "elementary school",
                                    "high school",
                                    "high education"))

#education (4 categories)
porcentaje(droplevels(df2$education_group))
prop.table(table(df2$education_group))

#occupation
apply(df2[15:20], 2, porcentaje)
df2[15:20] %>% map(~porcentaje(.x))

# detecting outliers ####

#LPS  
mah_LPS <- mahalanobis_distance(df2[31:38]) #computing M
count(subset(mah_LPS, mah_LPS$is.outlier=="TRUE")) #number of outliers

#integrating M to df2
df2$is.outlier_LPS <- mah_LPS$is.outlier
df2_n.out <- subset(df2, df2$is.outlier_LPS=='FALSE')

# normality ####
Norm_LPS <- mvn(df2[31:38], mvnTest = c("mardia"),
                R = 1,
                univariateTest = c("SW"))

Norm_LPS$multivariateNormality$Statistic #Mardia test (multivariate normality)
Norm_LPS$multivariateNormality$`p value` #Mardia test - p values
Norm_LPS$univariateNormality$`p value` #Shapiro-Wilk test (univariate normality)

# CFA (preparation) ####

#descriptive statistics - items
describe(df2[31:38])

#frequencies in each response category
apply(df2[31:38], 2, table)

#setting the 2-factor model
Model.LPS <- "Idn =~ LPS_1 + LPS_3 + LPS_5 + LPS_7
          Inv =~ LPS_2 + LPS_4 + LPS_6 + LPS_8"

#setting the unidimensional model
Model.LPS_uni <- "LP =~ LPS_1 + LPS_3 + LPS_5 + LPS_7 +
              LPS_2 + LPS_4 + LPS_6 + LPS_8"

# 2-factor model ####
fit.LPS <- cfa(model = Model.LPS, data = df2, estimator= "mlr")
summary(fit.LPS, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.LPS, fit_measures)

#factor loadings
inspect(fit.LPS, what = "std")$lambda

#correlations between factors
inspect(fit.LPS, what = "std")$psi

#reliability
reliability(fit.LPS, return.total = TRUE)

#modification indices
modindices(fit.LPS, standardized = TRUE, sort. = TRUE)

# 2-factor model (without outliers) ####
fit.LPS_n.out <- cfa(model = Model.LPS, data = df2_n.out, estimator= "mlr")
summary(fit.LPS_n.out, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.LPS_n.out, fit_measures)

#compare fit indices (with and without outliers)
compareFit(fit.LPS, fit.LPS_n.out)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.LPS_n.out, what = "std")$lambda

#correlations between factors
inspect(fit.LPS_n.out, what = "std")$psi

#reliability
reliability(fit.LPS_n.out, return.total = TRUE)

#modification indices
modindices(fit.LPS_n.out, standardized = TRUE, sort. = TRUE)

# unidimensional model ####
fit.LPS_uni <- cfa(model = Model.LPS_uni, data = df2, estimator= "mlr")
summary(fit.LPS_uni, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.LPS_uni, fit_measures)

#compare fit indices (2-factor and unidimensional)
compareFit(fit.LPS, fit.LPS_uni)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.LPS_uni, what = "std")$lambda

#reliability
reliability(fit.LPS_uni)

# unidimensional model (without outliers) ####
fit.LPS_uni_n.out <- cfa(model = Model.LPS_uni, data = df2_n.out, estimator= "mlr")
summary(fit.LPS_uni_n.out, rsquare= T, standardized= T, fit.measures= T)

#fit indices
fitMeasures(fit.LPS_uni_n.out, fit_measures)

#compare fit indices (unidimensional with and without outliers)
compareFit(fit.LPS_uni, fit.LPS_uni_n.out)@fit[fit_measures] %>% round(digits=3)

#factor loadings
inspect(fit.LPS_uni_n.out, what = "std")$lambda

#reliability
reliability(fit.LPS_uni_n.out)

# descriptives ####

#summing direct scores
df2_n.out$direct_Idn <- rowSums(df2_n.out[c(31,33,35,37)]) / 4
df2_n.out$direct_Inv <- rowSums(df2_n.out[c(32,34,36,38)]) / 4

#describing direct scores (with outliers)
describe(df2_n.out$direct_Idn)
describe(df2_n.out$direct_Inv)
apply(df2_n.out[71:72], 2, shapiro.test) #Shapiro-Wilk test

#ceiling effect
count(df2_n.out[df2_n.out$direct_Idn==7,])/count(df2_n.out)
count(df2_n.out[df2_n.out$direct_Inv==7,])/count(df2_n.out)

#floor effect
count(df2_n.out[df2_n.out$direct_Inv==1,])/count(df2_n.out)
count(df2_n.out[df2_n.out$direct_Idn==1,])/count(df2_n.out)

# invariance (gender) ####

#creating dataset only with males and females
df2_n.out_gender <- df2_n.out
df2_n.out_gender$gender[df2_n.out_gender$gender=="I'd rather not answer"] <- NA
df2_n.out_gender$gender[df2_n.out_gender$gender=="TGNC"] <- NA
df2_n.out_gender$gender[df2_n.out_gender$gender=="invalid"] <- NA
df2_n.out_gender <- df2_n.out_gender[-which(is.na(df2_n.out_gender$gender)),]
df2_n.out_gender$gender <- factor(df2_n.out_gender$gender)
table(df2_n.out_gender$gender)

#configural model
fit.LPS_inv_gender_1 <- cfa(
  model = Model.LPS,
  data = df2_n.out_gender,
  estimator = "MLR",
  group = "gender"
)

#metric model
fit.LPS_inv_gender_2 <- cfa(
  model = Model.LPS,
  data = df2_n.out_gender,
  estimator = "MLR",
  group = "gender",
  group.equal = "loadings"
)

#scalar model
fit.LPS_inv_gender_3 <- cfa(
  model = Model.LPS,
  data = df2_n.out_gender,
  estimator = "MLR",
  group = "gender",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.LPS_inv_gender_1,
           fit.LPS_inv_gender_2,
           fit.LPS_inv_gender_3)@fit[fit_measures] %>% round(digits=3)

#qui-squares scaled test
anova(fit.LPS_inv_gender_1,
      fit.LPS_inv_gender_2,
      fit.LPS_inv_gender_3)

#comparing fit indices
compareFit(fit.LPS_inv_gender_1,
           fit.LPS_inv_gender_2,
           fit.LPS_inv_gender_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (age) ####

#creating three age groups: 18-24, 25-65
df2_n.out$age_group <- cut(df2_n.out$age, c(17,24,65),
                     labels=c("18-24", "25-65"))
table(df2_n.out$age_group)

#configural model
fit.LPS_inv_age_1 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "age_group"
)

#metric model
fit.LPS_inv_age_2 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = "loadings"
)

#scalar model
fit.LPS_inv_age_3 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.LPS_inv_age_1,
           fit.LPS_inv_age_2,
           fit.LPS_inv_age_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.LPS_inv_age_1,
      fit.LPS_inv_age_2,
      fit.LPS_inv_age_3)

#comparing fit indices
compareFit(fit.LPS_inv_age_1,
           fit.LPS_inv_age_2,
           fit.LPS_inv_age_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#detecting the highest intercept differences
inv.partial(fit.LPS_inv_age_3)

#partial scalar model (item LPS_6)
fit.LPS_inv_age_4 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "age_group",
  group.equal = c("loadings", "intercepts"),
  group.partial = "LPS_6 ~1"
)

#fit measures
fitMeasures(fit.LPS_inv_age_4, fit_measures)

#qui-square scaled test
anova(fit.LPS_inv_age_2,
      fit.LPS_inv_age_4)

#comparing fit indices
compareFit(fit.LPS_inv_age_2,
           fit.LPS_inv_age_4)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (education) ####

#creating two groups: with or without a college degree
df2_n.out$high_education <- case_when(
  df2_n.out$education_group!="high education" ~ "yes",
  df2_n.out$education_group=="high education" ~ "no")

table(df2_n.out$high_education)

#configural model
fit.LPS_inv_education_1 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "high_education"
)

#metric model
fit.LPS_inv_education_2 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = "loadings"
)

#scalar model
fit.LPS_inv_education_3 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.LPS_inv_education_1,
           fit.LPS_inv_education_2,
           fit.LPS_inv_education_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.LPS_inv_education_1,
      fit.LPS_inv_education_2,
      fit.LPS_inv_education_3)

#comparing fit indices
compareFit(fit.LPS_inv_education_1,
           fit.LPS_inv_education_2,
           fit.LPS_inv_education_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#detecting the highest intercept differences
inv.partial(fit.LPS_inv_education_3)

#partial scalar model (item LPS_6)
fit.LPS_inv_education_4 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "high_education",
  group.equal = c("loadings", "intercepts"),
  group.partial = "LPS_6 ~1"
)

#fit measures
fitMeasures(fit.LPS_inv_education_4, fit_measures)

#qui-square scaled test
anova(fit.LPS_inv_education_2,
      fit.LPS_inv_education_4)

#comparing fit indices
compareFit(fit.LPS_inv_education_2,
           fit.LPS_inv_education_4)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (occupation) ####

#creading two groups: students and workers
df2_n.out$occupation <- case_when(
  df2_n.out$occupation_student=="filled in" & df2_n.out$occupation_worker=="filled in" ~ "invalid",
  df2_n.out$occupation_student=="filled in" & df2_n.out$occupation_worker=="not filled in" ~ "student",
  df2_n.out$occupation_student=="not filled in" & df2_n.out$occupation_worker=="filled in" ~ "worker",
  df2_n.out$occupation_student=="not filled in" & df2_n.out$occupation_worker=="not filled in" ~ "invalid")

table(df2_n.out$occupation)

df2_n.out$occupation[df2_n.out$occupation=="invalid"] <- NA

df2_n.out_occupation <- df2_n.out[-which(is.na(df2_n.out$occupation)),]
table(df2_n.out_occupation$occupation)

#configural model
fit.LPS_inv_occupation_1 <- cfa(
  model = Model.LPS,
  data = df2_n.out_occupation,
  estimator = "MLR",
  group = "occupation"
)

#metric model
fit.LPS_inv_occupation_2 <- cfa(
  model = Model.LPS,
  data = df2_n.out_occupation,
  estimator = "MLR",
  group = "occupation",
  group.equal = "loadings"
)

#scalar model
fit.LPS_inv_occupation_3 <- cfa(
  model = Model.LPS,
  data = df2_n.out_occupation,
  estimator = "MLR",
  group = "occupation",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.LPS_inv_occupation_1,
           fit.LPS_inv_occupation_2,
           fit.LPS_inv_occupation_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.LPS_inv_occupation_1,
      fit.LPS_inv_occupation_2,
      fit.LPS_inv_occupation_3)

#comparing fit indices
compareFit(fit.LPS_inv_occupation_1,
           fit.LPS_inv_occupation_2,
           fit.LPS_inv_occupation_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#detecting the highest intercept differences
inv.partial(fit.LPS_inv_occupation_3)

#partial scalar model (item LPS_6)
fit.LPS_inv_occupation_4 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "occupation",
  group.equal = c("loadings", "intercepts"),
  group.partial = "LPS_6 ~1"
)

#fit measures
fitMeasures(fit.LPS_inv_occupation_4, fit_measures)

#qui-square scaled test
anova(fit.LPS_inv_occupation_2,
      fit.LPS_inv_occupation_4)

#comparing fit indices
compareFit(fit.LPS_inv_occupation_2,
           fit.LPS_inv_occupation_4)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

#detecting the highest intercept differences
inv.partial(fit.LPS_inv_occupation_4)

#partial scalar model (items LPS_6 and LPS_3)
fit.LPS_inv_occupation_5 <- cfa(
  model = Model.LPS,
  data = df2_n.out,
  estimator = "MLR",
  group = "occupation",
  group.equal = c("loadings", "intercepts"),
  group.partial = c("LPS_6 ~1","LPS_3 ~1")
)

#fit measures
fitMeasures(fit.LPS_inv_occupation_5, fit_measures)

#qui-square scaled test
anova(fit.LPS_inv_occupation_2,
      fit.LPS_inv_occupation_5)

#comparing fit indices
compareFit(fit.LPS_inv_occupation_2,
           fit.LPS_inv_occupation_5)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# invariance (covid) ####

#computing the product of the two covid variables
df2_n.out$covid <- df2_n.out$COVID1*df2_n.out$COVID2
describe(df2_n.out$covid)

#creating two groups according to the median
df2_n.out$covid_group <- case_when(
  df2_n.out$covid <= 4 ~ "low",
  df2_n.out$covid > 4 ~ "high")

table(df2_n.out$covid_group)

df2_n.out_covid <- df2_n.out[-which(is.na(df2_n.out$covid)),]

#configural model
fit.LPS_inv_covid_1 <- cfa(
  model = Model.LPS,
  data = df2_n.out_covid,
  estimator = "MLR",
  group = "covid_group"
)

#metric model
fit.LPS_inv_covid_2 <- cfa(
  model = Model.LPS,
  data = df2_n.out_covid,
  estimator = "MLR",
  group = "covid_group",
  group.equal = "loadings"
)

#scalar model
fit.LPS_inv_covid_3 <- cfa(
  model = Model.LPS,
  data = df2_n.out_covid,
  estimator = "MLR",
  group = "covid_group",
  group.equal = c("loadings", "intercepts")
)

#fit indices
compareFit(fit.LPS_inv_covid_1,
           fit.LPS_inv_covid_2,
           fit.LPS_inv_covid_3)@fit[fit_measures] %>% round(digits=3)

#qui-square scaled test
anova(fit.LPS_inv_covid_1,
      fit.LPS_inv_covid_2,
      fit.LPS_inv_covid_3)

#comparing fit indices
compareFit(fit.LPS_inv_covid_1,
           fit.LPS_inv_covid_2,
           fit.LPS_inv_covid_3)@fit.diff[c("cfi.scaled","rmsea.scaled")] %>% round(digits=3)

# -------------------- Correlations --------------------------------- ####
# MAP scores ####

#FTOS
df1$fscore_Dis <- predict(fit.FTOS)[,"Dis"]
df1$fscore_Imp <- predict(fit.FTOS)[,"Imp"]
df1_n.out$fscore_Dis <- predict(fit.FTOS_n.out)[,"Dis"]
df1_n.out$fscore_Imp <- predict(fit.FTOS_n.out)[,"Imp"]

#LPS
df2$fscore_Idn <- predict(fit.LPS)[,"Idn"]
df2$fscore_Inv <- predict(fit.LPS)[,"Inv"]
df2_n.out$fscore_Idn <- predict(fit.LPS_n.out)[,"Idn"]
df2_n.out$fscore_Inv <- predict(fit.LPS_n.out)[,"Inv"]

scores <- list(df1[c(1,71:72)],
               df2[c(1,71:72)]) %>% reduce(full_join, by='id')

scores_n.out <- list(df1_n.out[c(1,78:79)],
               df2_n.out[c(1,78:79)]) %>% reduce(full_join, by='id')

#describing MAP scores
describe(scores[-c(1)])
apply(scores[-c(1)], 2, shapiro.test) #Shapiro-Wilk test

describe(scores_n.out[-c(1)])
apply(scores_n.out[-c(1)], 2, shapiro.test) #Shapiro-Wilk test

# computing correlations ####
corr.test(scores[-c(1)], method = "spearman", #r
          use = "pairwise.complete.obs")$r %>% round(digits=3)
corr.test(scores[-c(1)], method = "spearman", #p
          use = "pairwise.complete.obs")$p %>% round(digits=3)
corr.test(scores[-c(1)], method = "spearman", #n
          use = "pairwise.complete.obs")$n

corr.test(scores_n.out[-c(1)], method = "spearman", #r
          use = "pairwise.complete.obs")$r %>% round(digits=3)
corr.test(scores_n.out[-c(1)], method = "spearman", #p
          use = "pairwise.complete.obs")$p %>% round(digits=3)
corr.test(scores_n.out[-c(1)], method = "spearman", #n
          use = "pairwise.complete.obs")$n



# -------------------- SH ------------------------------------------ ####
# sociodemographics ####
#age
describe(df3$age)

#gender
porcentaje(df3$gender)

#race
apply(df3[4:13], 2, porcentaje)

#reducing the number of categories in education
df3$education <- as.numeric(df3$education)
df3$education_group <- cut(df3$education, c(0,1,3,5,10),
                           labels=c("incomplete elementary school",
                                    "elementary school",
                                    "high school",
                                    "high education"))

#education (4 categories)
porcentaje(droplevels(df3$education_group))

#ocupation
df3[15:20] %>% map(~porcentaje(.x))


# -------------------- Additional measures -------------------------- ####
# computing scores ####
df3$Ep1 <- case_when(
  df3$Ep_X1_Y1==1 ~ "abs",
  df3$Ep_X1_Y2==1 ~ "eva",
  df3$Ep_X1_Y2==2 ~ "mul"
)

df3$Ep2 <- case_when(
  df3$Ep_X2_Y1==1 ~ "abs",
  df3$Ep_X2_Y2==1 ~ "eva",
  df3$Ep_X2_Y2==2 ~ "mul"
)

df3$Ep3 <- case_when(
  df3$Ep_X3_Y1==1 ~ "abs",
  df3$Ep_X3_Y2==1 ~ "eva",
  df3$Ep_X3_Y2==2 ~ "mul"
)

df3$Ep4 <- case_when(
  df3$Ep_X4_Y1==1 ~ "abs",
  df3$Ep_X4_Y2==1 ~ "eva",
  df3$Ep_X4_Y2==2 ~ "mul"
)

df3$Ep5 <- case_when(
  df3$Ep_X5_Y1==1 ~ "abs",
  df3$Ep_X5_Y2==1 ~ "eva",
  df3$Ep_X5_Y2==2 ~ "mul"
)

df3$Ep6 <- case_when(
  df3$Ep_X6_Y1==1 ~ "abs",
  df3$Ep_X6_Y2==1 ~ "eva",
  df3$Ep_X6_Y2==2 ~ "mul"
)

df3$Ep7 <- case_when(
  df3$Ep_X7_Y1==1 ~ "abs",
  df3$Ep_X7_Y2==1 ~ "eva",
  df3$Ep_X7_Y2==2 ~ "mul"
)

df3$Ep8 <- case_when(
  df3$Ep_X8_Y1==1 ~ "abs",
  df3$Ep_X8_Y2==1 ~ "eva",
  df3$Ep_X8_Y2==2 ~ "mul"
)

df3$Ep9 <- case_when(
  df3$Ep_X9_Y1==1 ~ "abs",
  df3$Ep_X9_Y2==1 ~ "eva",
  df3$Ep_X9_Y2==2 ~ "mul"
)

df3$Ep10 <- case_when(
  df3$Ep_X10_Y1==1 ~ "abs",
  df3$Ep_X10_Y2==1 ~ "eva",
  df3$Ep_X10_Y2==2 ~ "mul"
)

df3$Ep11 <- case_when(
  df3$Ep_X11_Y1==1 ~ "abs",
  df3$Ep_X11_Y2==1 ~ "eva",
  df3$Ep_X11_Y2==2 ~ "mul"
)

df3$Ep12 <- case_when(
  df3$Ep_X12_Y1==1 ~ "abs",
  df3$Ep_X12_Y2==1 ~ "eva",
  df3$Ep_X12_Y2==2 ~ "mul"
)

df3$Ep13 <- case_when(
  df3$Ep_X13_Y1==1 ~ "abs",
  df3$Ep_X13_Y2==1 ~ "eva",
  df3$Ep_X13_Y2==2 ~ "mul"
)

df3$Ep14 <- case_when(
  df3$Ep_X14_Y1==1 ~ "abs",
  df3$Ep_X14_Y2==1 ~ "eva",
  df3$Ep_X14_Y2==2 ~ "mul"
)

df3$Ep15 <- case_when(
  df3$Ep_X15_Y1==1 ~ "abs",
  df3$Ep_X15_Y2==1 ~ "eva",
  df3$Ep_X15_Y2==2 ~ "mul"
)

Ep_resp <- df3[70:84] # correction from 83 to 84

Ep_resp_abs <- Ep_resp
Ep_resp_abs[Ep_resp_abs=="abs"] <- 1
Ep_resp_abs[Ep_resp_abs=="eva"] <- 0
Ep_resp_abs[Ep_resp_abs=="mul"] <- 0
Ep_resp_abs <- lapply(Ep_resp_abs, as.numeric)

df3$opi_abs <- Ep_resp_abs$Ep1 + Ep_resp_abs$Ep2 + Ep_resp_abs$Ep3
df3$est_abs <- Ep_resp_abs$Ep4 + Ep_resp_abs$Ep5 + Ep_resp_abs$Ep6
df3$mor_abs <- Ep_resp_abs$Ep7 + Ep_resp_abs$Ep8 + Ep_resp_abs$Ep9
df3$soc_abs <- Ep_resp_abs$Ep10 + Ep_resp_abs$Ep11 + Ep_resp_abs$Ep12
df3$phy_abs <- Ep_resp_abs$Ep13 + Ep_resp_abs$Ep14 + Ep_resp_abs$Ep15

Ep_resp_eva <- Ep_resp
Ep_resp_eva[Ep_resp_eva=="abs"] <- 0
Ep_resp_eva[Ep_resp_eva=="eva"] <- 1
Ep_resp_eva[Ep_resp_eva=="mul"] <- 0
Ep_resp_eva <- lapply(Ep_resp_eva, as.numeric)

df3$opi_eva <- Ep_resp_eva$Ep1 + Ep_resp_eva$Ep2 + Ep_resp_eva$Ep3
df3$est_eva <- Ep_resp_eva$Ep4 + Ep_resp_eva$Ep5 + Ep_resp_eva$Ep6
df3$mor_eva <- Ep_resp_eva$Ep7 + Ep_resp_eva$Ep8 + Ep_resp_eva$Ep9
df3$soc_eva <- Ep_resp_eva$Ep10 + Ep_resp_eva$Ep11 + Ep_resp_eva$Ep12
df3$phy_eva <- Ep_resp_eva$Ep13 + Ep_resp_eva$Ep14 + Ep_resp_eva$Ep15
  
Ep_resp_mul <- Ep_resp
Ep_resp_mul[Ep_resp_mul=="abs"] <- 0
Ep_resp_mul[Ep_resp_mul=="eva"] <- 0
Ep_resp_mul[Ep_resp_mul=="mul"] <- 1
Ep_resp_mul <- lapply(Ep_resp_mul, as.numeric)

df3$opi_mul <- Ep_resp_mul$Ep1 + Ep_resp_mul$Ep2 + Ep_resp_mul$Ep3
df3$est_mul <- Ep_resp_mul$Ep4 + Ep_resp_mul$Ep5 + Ep_resp_mul$Ep6
df3$mor_mul <- Ep_resp_mul$Ep7 + Ep_resp_mul$Ep8 + Ep_resp_mul$Ep9
df3$soc_mul <- Ep_resp_mul$Ep10 + Ep_resp_mul$Ep11 + Ep_resp_mul$Ep12
df3$phy_mul <- Ep_resp_mul$Ep13 + Ep_resp_mul$Ep14 + Ep_resp_mul$Ep15

apply(df3[85:99], 2, porcentaje)
describe(df3[85:99])

df3$abs <- Ep_resp_abs$Ep1 + Ep_resp_abs$Ep2 + Ep_resp_abs$Ep3 + 
  Ep_resp_abs$Ep4 + Ep_resp_abs$Ep5 + Ep_resp_abs$Ep6 + 
  Ep_resp_abs$Ep7 + Ep_resp_abs$Ep8 + Ep_resp_abs$Ep9 +
  Ep_resp_abs$Ep10 + Ep_resp_abs$Ep11 + Ep_resp_abs$Ep12 +
  Ep_resp_abs$Ep13 + Ep_resp_abs$Ep14 + Ep_resp_abs$Ep15

df3$eva <- Ep_resp_eva$Ep1 + Ep_resp_eva$Ep2 + Ep_resp_eva$Ep3 + 
  Ep_resp_eva$Ep4 + Ep_resp_eva$Ep5 + Ep_resp_eva$Ep6 + 
  Ep_resp_eva$Ep7 + Ep_resp_eva$Ep8 + Ep_resp_eva$Ep9 +
  Ep_resp_eva$Ep10 + Ep_resp_eva$Ep11 + Ep_resp_eva$Ep12 +
  Ep_resp_eva$Ep13 + Ep_resp_eva$Ep14 + Ep_resp_eva$Ep15

df3$mul <- Ep_resp_mul$Ep1 + Ep_resp_mul$Ep2 + Ep_resp_mul$Ep3 + 
  Ep_resp_mul$Ep4 + Ep_resp_mul$Ep5 + Ep_resp_mul$Ep6 + 
  Ep_resp_mul$Ep7 + Ep_resp_mul$Ep8 + Ep_resp_mul$Ep9 +
  Ep_resp_mul$Ep10 + Ep_resp_mul$Ep11 + Ep_resp_mul$Ep12 +
  Ep_resp_mul$Ep13 + Ep_resp_mul$Ep14 + Ep_resp_mul$Ep15

describe(df3[100:102])

# correlations to FTOS and LPS ####
scores_add <- list(scores, df3[c(1,85:102)]) %>%
  reduce(full_join, by='id') %>% na.omit()

scores_add_n.out <- list(scores_n.out, df3[c(1,85:102)]) %>%
  reduce(full_join, by='id') %>% na.omit()

corr.test(scores_add[-c(1)], method = "spearman")$r[1:4,5:22] %>% round(digits=3)
corr.test(scores_add[-c(1)], method = "spearman")$p[1:4,5:22] %>% round(digits=3)
corr.test(scores_add[-c(1)], method = "spearman")$n

corr.test(scores_add_n.out[-c(1)], method = "spearman")$r[1:4,5:22] %>% round(digits=3)
corr.test(scores_add_n.out[-c(1)], method = "spearman")$p[1:4,5:22] %>% round(digits=3)
corr.test(scores_add_n.out[-c(1)], method = "spearman")$n

# creating z scores ####
z_scores <- df3[85:99]
z_scores <- sapply(z_scores, function(z_scores) (z_scores-mean(z_scores))/sd(z_scores))

# k-means ####
fviz_nbclust(z_scores, kmeans, method = "wss")
fviz_nbclust(z_scores, kmeans, method = "silhouette")
gap_stat <- clusGap(z_scores, FUN = kmeans, nstart = 25,
                    K.max = 10, B = 500)
fviz_gap_stat(gap_stat)

k3 <- kmeans(z_scores, centers = 3, nstart = 25)
factoextra::fviz_cluster(k3, data = z_scores)
k3
k3$size
round(k3$centers,3)

k4 <- kmeans(z_scores, centers = 4, nstart = 25)
factoextra::fviz_cluster(k4, data = z_scores)
k4
k4$size

k5 <- kmeans(z_scores, centers = 5, nstart = 25)
factoextra::fviz_cluster(k5, data = z_scores)
k5
k5$size

# 3 cluster chosen
df3$Class <- k3$cluster

# -------------------- epistemological bf. x psyc. future ----------- ####

# creating datasets (5c) ####

# with outliers
df4 <- list(df1[c(1,71:72)],
            df2[c(1,71:72)],
            df3[c(1,103)]) %>% reduce(full_join, by = 'id') %>% na.omit()
table(df4$Class)
#df4$Class[df4$Class==3] <- NA #use if 4 cluster in selected
#d4 <- na.omit(df4)
df4$Class <- factor(df4$Class,levels = 1:3,labels = c("Eval","Multi","Abso"))

# without outliers
df4_n.out <- list(df1_n.out[c(1,78:79)],
                  df2_n.out[c(1,78:79)],
                  df3[c(1,103)]) %>% reduce(full_join, by = 'id') %>% na.omit()
table(df4_n.out$Class)
#df4_n.out$Class[df4_n.out$Class==3] <- NA #use if 4 cluster in selected
#d4_n.out <- na.omit(df4_n.out)
df4_n.out$Class <- factor(df4_n.out$Class,levels = 1:3,labels = c("Eval","Multi","Abso"))

# assumptions (MANOVA) ####

#univariate normality
describe(df4[2:5])
apply(df4[2:5], 2, shapiro.test) #Shapiro-Wilk test

describe(df4_n.out[2:5])
apply(df4_n.out[2:5], 2, shapiro.test) #Shapiro-Wilk test

#multivariate normality
Norm_scores <- mvn(df4[2:5], mvnTest = c("mardia"), R = 1)
Norm_scores$multivariateNormality$Statistic
Norm_scores$multivariateNormality$`p value`

Norm_scores_n.out <- mvn(df4_n.out[2:5], mvnTest = c("mardia"), R = 1)
Norm_scores_n.out$multivariateNormality$Statistic
Norm_scores_n.out$multivariateNormality$`p value`

#homogeneity of variance
levene_test(df4, fscore_Imp ~ Class)
levene_test(df4, fscore_Dis ~ Class)
levene_test(df4, fscore_Idn ~ Class)
levene_test(df4, fscore_Inv ~ Class)

levene_test(df4_n.out, fscore_Imp ~ Class)
levene_test(df4_n.out, fscore_Dis ~ Class)
levene_test(df4_n.out, fscore_Idn ~ Class)
levene_test(df4_n.out, fscore_Inv ~ Class)

#homogeneity of covariance
DVs <-  cbind(df4$fscore_Imp, df4$fscore_Dis, df4$fscore_Idn, df4$fscore_Inv)
boxM(DVs ~ Class, data = df4)

DVs_n.out <-  cbind(df4_n.out$fscore_Imp, df4_n.out$fscore_Dis, df4_n.out$fscore_Idn, df4_n.out$fscore_Inv)
boxM(DVs_n.out ~ Class, data = df4_n.out)

#multicollinearity
corr.test(df4[2:5])$p %>% round(digits = 3) #p
corr.test(df4[2:5])$r %>% round(digits = 3) #r
reg <- lm(data = df4, id ~ fscore_Imp + fscore_Dis + fscore_Idn + fscore_Inv)
ols_vif_tol(reg)

corr.test(df4_n.out[2:5])$p %>% round(digits = 3) #p
corr.test(df4_n.out[2:5])$r %>% round(digits = 3) #r
reg_n.out <- lm(data = df4_n.out, id ~ fscore_Imp + fscore_Dis + fscore_Idn + fscore_Inv)
ols_vif_tol(reg_n.out)

#descriptives
describeBy(DVs, group = df4$Class)
describeBy(DVs_n.out, group = df4_n.out$Class)

# MANOVA ####
MANOVA <- manova(DVs ~ Class, data = df4)
summary.manova(MANOVA, intercept = TRUE)
etasq(MANOVA)

MANOVA_boot <- MANOVA.wide(cbind(fscore_Imp, fscore_Dis, fscore_Idn, fscore_Inv) ~ Class,
                           data = df4, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
MANOVA_boot

MANOVA_n.out <- manova(DVs_n.out ~ Class, data = df4_n.out)
summary.manova(MANOVA_n.out, intercept = TRUE)
etasq(MANOVA_n.out)

MANOVA_boot_n.out <- MANOVA.wide(cbind(fscore_Imp, fscore_Dis, fscore_Idn, fscore_Inv) ~ Class,
                           data = df4_n.out, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
MANOVA_boot_n.out

# ANOVA ####
ANOVA <- aov(DVs ~  Class, data = df4)
summary(ANOVA, intercept = TRUE)

ANOVA_n.out <- aov(DVs_n.out ~  Class, data = df4_n.out)
summary(ANOVA_n.out, intercept = TRUE)

#effect size
aov(fscore_Imp ~Class, data = df4) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Dis ~Class, data = df4) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Idn ~Class, data = df4) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Inv ~Class, data = df4) %>%
  eta_squared() %>% round(digits=3)

aov(fscore_Imp ~Class, data = df4_n.out) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Dis ~Class, data = df4_n.out) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Idn ~Class, data = df4_n.out) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Inv ~Class, data = df4_n.out) %>%
  eta_squared() %>% round(digits=3)

#bootstrap
uni_Imp_boot <- MANOVA.wide(fscore_Imp ~ Class,
                            data = df4, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Imp_boot

uni_Dis_boot <- MANOVA.wide(fscore_Dis ~ Class,
                            data = df4, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Dis_boot

uni_Idn_boot <- MANOVA.wide(fscore_Idn ~ Class,
                            data = df4, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Idn_boot

uni_Inv_boot <- MANOVA.wide(fscore_Inv ~ Class,
                            data = df4, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Inv_boot

uni_Imp_boot_n.out <- MANOVA.wide(fscore_Imp ~ Class,
                            data = df4_n.out, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Imp_boot_n.out

uni_Dis_boot_n.out <- MANOVA.wide(fscore_Dis ~ Class,
                            data = df4_n.out, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Dis_boot_n.out

uni_Idn_boot_n.out <- MANOVA.wide(fscore_Idn ~ Class,
                            data = df4_n.out, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Idn_boot_n.out

uni_Inv_boot_n.out <- MANOVA.wide(fscore_Inv ~ Class,
                            data = df4_n.out, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Inv_boot_n.out

# post-hoc ####

# Idn ####
pairwise_t_test(data = df4, formula = fscore_Idn ~ Class, p.adjust.method = 'hochberg')

effect_Idn <- rstatix::cohens_d(data = df4, formula = fscore_Idn ~ Class,
                                          ci= TRUE, ci.type = "bca", nboot = 500)
effect_Idn

pairwise_t_test(data = df4_n.out, formula = fscore_Idn ~ Class, p.adjust.method = 'hochberg')

effect_Idn_n.out <- rstatix::cohens_d(data = df4_n.out, formula = fscore_Idn ~ Class,
                                ci= TRUE, ci.type = "bca", nboot = 500)
effect_Idn_n.out

# Inv ####
pairwise_t_test(data = df4, formula = fscore_Inv ~ Class, p.adjust.method = 'hochberg')

effect_Inv <- rstatix::cohens_d(data = df4, formula = fscore_Inv ~ Class,
                                ci= TRUE, ci.type = "bca", nboot = 500)
effect_Inv

pairwise_t_test(data = df4_n.out, formula = fscore_Inv ~ Class, p.adjust.method = 'hochberg')

effect_Inv_n.out <- rstatix::cohens_d(data = df4_n.out, formula = fscore_Inv ~ Class,
                                ci= TRUE, ci.type = "bca", nboot = 500)
effect_Inv_n.out

# --------------------- Age/Occupation x psyc. future --------------- ####

# preparing the dataset ####
df5 <- list(scores,df %>% select(id,age,occupation_student)) %>%
  reduce(full_join, by='id') %>% na.omit()

df5$age_group <- cut(df5$age, c(17,24,65),
                     labels=c("18-24", "25-65"))

table(df5$age_group,df5$occupation_student)

# assumptions MANOVA ####

#univariate normality
describe(df5[2:5])
apply(df5[2:5], 2, shapiro.test) #Shapiro-Wilk test

#multivariate normality
Norm_scores2 <- mvn(df5[2:5], mvnTest = c("mardia"), R = 1)
Norm_scores2$multivariateNormality$Statistic
Norm_scores2$multivariateNormality$`p value`

#homogeneity of variance
levene_test(df5, fscore_Imp ~ age_group)
levene_test(df5, fscore_Dis ~ age_group)
levene_test(df5, fscore_Idn ~ age_group)
levene_test(df5, fscore_Inv ~ age_group)

levene_test(df5, fscore_Imp ~ occupation_student)
levene_test(df5, fscore_Dis ~ occupation_student)
levene_test(df5, fscore_Idn ~ occupation_student)
levene_test(df5, fscore_Inv ~ occupation_student)

levene_test(df5, fscore_Imp ~ age_group*occupation_student)
levene_test(df5, fscore_Dis ~ age_group*occupation_student)
levene_test(df5, fscore_Idn ~ age_group*occupation_student)
levene_test(df5, fscore_Inv ~ age_group*occupation_student)

#homogeneity of covariance
DVs2 <-  cbind(df5$fscore_Imp, df5$fscore_Dis, df5$fscore_Idn, df5$fscore_Inv)
boxM(DVs2 ~ age_group*occupation_student, data = df5)

#multicollinearity
corr.test(df5[2:5])$p %>% round(digits = 3) #p
corr.test(df5[2:5])$r %>% round(digits = 3) #r
reg2 <- lm(data = df5, id ~ fscore_Imp + fscore_Dis + fscore_Idn + fscore_Inv)
ols_vif_tol(reg2)

#descriptives
df5$int <- interaction(df5$age_group,df5$occupation_student)
table(df5$int)

describeBy(DVs2, group = df5$age_group)
describeBy(DVs2, group = df5$occupation_student)
describeBy(DVs2, group = df5$int)

# MANOVA ####
MANOVA2 <- manova(DVs2 ~ age_group*occupation_student, data = df5)
summary.manova(MANOVA2, intercept = TRUE)
etasq(MANOVA2)

MANOVA2_boot <- MANOVA.wide(cbind(fscore_Imp, fscore_Dis, fscore_Idn, fscore_Inv) ~ age_group*occupation_student,
                           data = df5, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
MANOVA2_boot

# ANOVA ####
ANOVA2 <- aov(DVs2 ~  age_group*occupation_student, data = df5)
summary(ANOVA2, intercept = TRUE)

#effect size
aov(fscore_Imp ~age_group*occupation_student, data = df5) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Dis ~age_group*occupation_student, data = df5) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Idn ~age_group*occupation_student, data = df5) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Inv ~age_group*occupation_student, data = df5) %>%
  eta_squared() %>% round(digits=3)

#bootstrap
uni_Imp2_boot <- MANOVA.wide(fscore_Imp ~ age_group*occupation_student,
                            data = df5, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Imp2_boot

uni_Dis2_boot <- MANOVA.wide(fscore_Dis ~ age_group*occupation_student,
                            data = df5, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Dis2_boot

uni_Idn2_boot <- MANOVA.wide(fscore_Idn ~ age_group*occupation_student,
                            data = df5, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Idn2_boot

uni_Inv2_boot <- MANOVA.wide(fscore_Inv ~ age_group*occupation_student,
                            data = df5, subject = "id", iter = 500, alpha = 0.05, resampling = "paramBS")
uni_Inv2_boot

# post-hoc (Imp) ####
pairwise_t_test(data = df5, formula = fscore_Imp ~ int, p.adjust.method = 'hochberg',
                comparisons = list(c("18-24.filled in","18-24.not filled in"),
                                   c("25-65.filled in","25-65.not filled in"),
                                   c("18-24.filled in","25-65.filled in"),
                                   c("18-24.not filled in","25-65.not filled in")))

effect_posthoc <- rstatix::cohens_d(data = df5, formula = fscore_Imp ~ int,
                                ci= TRUE, ci.type = "bca", nboot = 500,
                                comparisons = list(c("18-24.filled in","18-24.not filled in"),
                                                   c("25-65.filled in","25-65.not filled in"),
                                                   c("18-24.filled in","25-65.filled in"),
                                                   c("18-24.not filled in","25-65.not filled in")))
effect_posthoc

# --------------------- Age/education x psyc. future ---------------- ####

# preparing the dataset ####
df6 <- list(scores,df %>% select(id,age,education,occupation_student)) %>%
  reduce(full_join, by='id') %>% na.omit()

df6$education <- as.numeric(df6$education)
df6$education_group <- cut(df6$education, c(0,4,5,10),
                           labels=c("no high education",
                                    "some high education",
                                    "high education"))
table(df6$education_group,df6$occupation_student)

# assumptions MANOVA ####

#univariate normality
describe(df6[2:5])
apply(df6[2:5], 2, shapiro.test) #Shapiro-Wilk test

#multivariate normality
Norm_scores3 <- mvn(df6[2:5], mvnTest = c("mardia"), R = 1)
Norm_scores3$multivariateNormality$Statistic
Norm_scores3$multivariateNormality$`p value`

#homogeneity of variance
levene_test(df6, fscore_Imp ~ education_group)
levene_test(df6, fscore_Dis ~ education_group)
levene_test(df6, fscore_Idn ~ education_group)
levene_test(df6, fscore_Inv ~ education_group)

#homogeneity of covariance
DVs3 <-  cbind(df6$fscore_Imp, df6$fscore_Dis, df6$fscore_Idn, df6$fscore_Inv)
boxM(DVs3 ~ education_group, data = df6)

#multicollinearity
corr.test(df6[2:5])$p %>% round(digits = 3) #p
corr.test(df6[2:5])$r %>% round(digits = 3) #r
reg3 <- lm(data = df6, id ~ fscore_Imp + fscore_Dis + fscore_Idn + fscore_Inv)
ols_vif_tol(reg3)

#descriptives
describeBy(DVs3, group = df6$education_group)

# MANOVA ####
MANOVA3 <- manova(DVs3 ~ education_group*age, data = df6)
summary.manova(MANOVA3, intercept = TRUE) 
etasq(MANOVA3) %>% round(digit=3)

#bootstrap ???

# ANOVA ####
ANOVA3 <- aov(DVs3 ~  education_group*age, data = df6)
summary(ANOVA3, intercept = TRUE)

lm(DVs3 ~  education_group*age, data = df6)

#effect size
aov(fscore_Imp ~ education_group*age, data = df6) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Dis ~ education_group*age, data = df6) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Idn ~ education_group*age, data = df6) %>%
  eta_squared() %>% round(digits=3)
aov(fscore_Inv ~ education_group*age, data = df6) %>%
  eta_squared() %>% round(digits=3)

# post-hoc ??? ####
pairwise_t_test(data = df6, formula = fscore_Imp ~ education_group,
                ref.group = "no high education",
                p.adjust.method = 'hochberg')

pairwise_t_test(data = df6, formula = fscore_Dis ~ education_group,
                ref.group = "no high education",
                p.adjust.method = 'hochberg')

pairwise_t_test(data = df6, formula = fscore_Idn ~ education_group,
                ref.group = "no high education",
                p.adjust.method = 'hochberg')

pairwise_t_test(data = df6, formula = fscore_Inv ~ education_group,
                ref.group = "no high education",
                p.adjust.method = 'hochberg')

# bootstrap???
# control for age????
lm(data = df6, formula = fscore_Imp ~ education_group*age,) 
