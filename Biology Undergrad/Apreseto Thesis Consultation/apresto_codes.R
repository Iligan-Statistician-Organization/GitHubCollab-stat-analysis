# Importing datasets

data_path <- "Biology Undergrad/Apreseto Thesis Consultation/data"

sac <- read.csv(file.path(data_path, "sac.csv"),
                check.names = FALSE)

composition <- read.csv(file.path(data_path, "composition.csv"),
                        check.names = FALSE)

diversity_data <- read.csv(file.path(data_path, "diversity_data.csv"),
                           check.names = FALSE)

habitat <- read.csv(file.path(data_path, "habitat.csv"),
                    check.names = FALSE)

farm <- read.csv(file.path(data_path, "farm.csv"),
                 check.names = FALSE)

# Folders for results

results <- "Biology Undergrad/Apreseto Thesis Consultation/results"

dir.create(file.path(results, "Objective_1"),
           recursive = TRUE, showWarnings = FALSE)

dir.create(file.path(results, "Objective_2"),
           recursive = TRUE, showWarnings = FALSE)

dir.create(file.path(results, "Objective_3"),
           recursive = TRUE, showWarnings = FALSE)

dir.create(file.path(results, "Objective_4"),
           recursive = TRUE, showWarnings = FALSE)

# objective 1
## determine species composition, diversity, and relative abundance of birds

### 1.1. species accumulation curve

#### farm-by-species abundance matrix

bird_matrix <- xtabs(Individuals ~ Farm_Code + Species,
                     data = sac)

farm_order <- unique(sac$Farm_Code[order(sac$Farm_Order)])

bird_matrix <- bird_matrix[farm_order,]

View(bird_matrix)

#calculation of cum species richness

cumulative_species <- numeric(nrow(bird_matrix))

for(i in 1:nrow(bird_matrix)){
  cumulative_species[i] <- 
    sum(colSums(bird_matrix[1:i, , drop = FALSE]) > 0)
}

# SAC results table

sac_result <- data.frame(
  Farm_Number = 1:nrow(bird_matrix),
  Farm_Code = rownames(bird_matrix),
  Cumulative_Species = cumulative_species
)

View(sac_result)

# plots for sac

plot(sac_result$Farm_Number,
     sac_result$Cumulative_Species,
     type = "o",
     pch = 16,
     col = "darkgreen",
     lwd = 2,
     xlab = "Number of Farm Surveyed",
     ylab = "Cumulative Number of Species",
     main = "Species Accumulation Curve")

#csv sac results

write.csv(sac_result,
          file.path(results, "Objective_1", "SAC_Results.csv"),
          row.names = FALSE)

#sace sac plots

png(file.path(results, "Objective_1",
              "Species_Accumulation_Curve.png"),
    width = 1800, height = 1200, res = 200)

plot(sac_result$Farm_Number,
     sac_result$Cumulative_Species,
     type = "o",
     pch = 16,
     col = "darkgreen",
     lwd = 2,
     xlab = "Number of Farm Surveyed",
     ylab = "Cumulative Number of Species",
     main = "Species Accumulation Curve")

dev.off()

### 1.2. species composition

#### species table
species_table <- composition[, 1:7]
View(species_table)

#total number of species

total_species <- nrow(species_table)
total_species

#total number of individuals

total_individuals <- sum(species_table$Total_Individuals)
total_individuals

#saving composition

write.csv(species_table,
          file.path(results, "Objective_1",
                    "Species_Composition.csv"),
          row.names = FALSE)

####1.3. relative abundance

#calculation of relative abundance (%)

species_table$Relative_Abundance <- species_table$Total_Individuals / total_individuals * 100

# arranging from lowest to highest relative abundance

species_table <-species_table[
  order(-species_table$Relative_Abundance),
  
]

View(species_table)

#verifying

sum(species_table$Relative_Abundance)

#saving relative abundance to csv

write.csv(species_table,
          file.path(results, "Objective_1",
                    "Relative_Abundance.csv"),
          row.names = FALSE)

#plotting relative abundance of the 10 most abundant species

top10 <- head(species_table, 10)

barplot(rev(top10$Relative_Abundance),
        names.arg = rev(top10$Species),
        horiz = TRUE,
        las = 1,
        col = "darkgreen",
        cex.names = 0.7,
        ylab = "Relative Abundance (%)",
        main = "Top 10 Most Abundant Bird Species")

# saving relative abundance plot

png(file.path(results, "Objective_1",
              "Relative_Abundance.png"),
    width = 2000, height = 1400, res = 200)

par(mar = c(5, 13, 4, 2))

barplot(rev(top10$Relative_Abundance),
        names.arg = rev(top10$Species),
        horiz = TRUE,
        las = 1,
        col = "darkgreen",
        cex.names = 0.8,
        xlab = "Relative Abundance (%)",
        main = "Top 10 Most Abundant Bird Species")

dev.off()

#### 1.4. presence-absence matrix

# Convert abundance into presence or absence
# 1 = Present
# 0 = Absent

presence_absence <- 1 * (bird_matrix > 0)

View(presence_absence)


# Save presence-absence matrix

write.csv(as.matrix(presence_absence),
          file.path(results, "Objective_1",
                    "Presence_Absence.csv"))

###1.5. species richness

# Extract species count columns

species_counts <- as.matrix(diversity_data[, 6:57])


# Total number of individuals per farm

N <- rowSums(species_counts)


# Species richness per farm

S <- rowSums(species_counts > 0)


# View species richness

S

###1.6. shannon diversity index

# Calculate proportion of individuals per species

p <- species_counts / N


# Calculate Shannon Diversity Index

H <- -rowSums(p * log(p), na.rm = TRUE)

# Shannon diversity is undefined for empty samples
H[N == 0] <- NA

H

###1.7. pielou's evenness index

# Calculate Pielou's Evenness Index

J <- H / log(S)

# Evenness is undefined when richness is 0 or 1
J[S <= 1] <- NA

J

###1.8. farm-level diversity result

# Calculate farm-level share of total bird abundance

RA <- N / sum(N) * 100


# Combine all farm-level results

diversity_result <- data.frame(
  Farm_Code = sprintf("ALCA%02d", diversity_data$Farm_Code),
  Total_Individuals = N,
  Species_Richness = S,
  Shannon_Diversity = H,
  Pielou_Evenness = J,
  Relative_Abundance = RA
)

View(diversity_result)


# Save diversity results

write.csv(diversity_result,
          file.path(results, "Objective_1",
                    "Diversity_Results.csv"),
          row.names = FALSE)


###1.9. overall diversity and evenness

# Combine species counts across all farms

overall_counts <- colSums(species_counts)


# Overall number of individuals

overall_N <- sum(overall_counts)


# Overall species richness

overall_S <- sum(overall_counts > 0)


# Overall species proportions

overall_p <- overall_counts / overall_N


# Overall Shannon Diversity Index

overall_H <- -sum(overall_p * log(overall_p),
                  na.rm = TRUE)


# Overall Pielou's Evenness Index

overall_J <- overall_H / log(overall_S)


# Combine overall results

overall_diversity <- data.frame(
  Total_Individuals = overall_N,
  Species_Richness = overall_S,
  Shannon_Diversity = overall_H,
  Pielou_Evenness = overall_J
)

View(overall_diversity)


# Save overall diversity results

write.csv(overall_diversity,
          file.path(results, "Objective_1",
                    "Overall_Diversity.csv"),
          row.names = FALSE)


#### 1.10 data validation

# Compare total number of individuals across worksheets

sum(sac$Individuals)

sum(composition$Total_Individuals)

sum(species_counts)


# Compare calculated and supplied species richness

all.equal(S, diversity_data$Species_Richness)


# Compare calculated and supplied Shannon Diversity Index

all.equal(round(H, 4),
          diversity_data$`Species Diversity (H')`)


# Compare calculated and supplied Pielou's Evenness Index

all.equal(round(J, 4),
          diversity_data$`Evenness Index`)


# Check total relative abundance

sum(species_table$Relative_Abundance)


# Check generated output files

list.files(file.path(results, "Objective_1"))

# objective 2

## habitat use of birds

### 2.1 OVERALL BEHAVIORAL FREQUENCY AND PERCENTAGE
# Frequency of observed behaviors

behavior_freq <- table(habitat$Behaviour)

behavior_freq


# Percentage of observed behaviors

behavior_percent <- prop.table(behavior_freq) * 100

behavior_percent


# Combine frequency and percentage

behavior_result <- data.frame(
  Behaviour = names(behavior_freq),
  Frequency = as.vector(behavior_freq),
  Percentage = as.vector(behavior_percent)
)

# Round percentages to two decimal places

behavior_result$Percentage <-
  round(behavior_result$Percentage, 2)

View(behavior_result)


# Save results

write.csv(behavior_result,
          file.path(results, "Objective_2",
                    "Behavior_Frequency.csv"),
          row.names = FALSE)



### 2.2 BEHAVIORAL FREQUENCY AND PERCENTAGE PER SPECIES

# Frequency of each behavior per species

species_behavior <- table(habitat$Species,
                          habitat$Behaviour)

View(species_behavior)


# Percentage of each behavior per species

species_behavior_percent <-
  prop.table(species_behavior, margin = 1) * 100

species_behavior_percent <-
  round(species_behavior_percent, 2)

View(species_behavior_percent)


# Save frequency results

write.csv(as.matrix(species_behavior),
          file.path(results, "Objective_2",
                    "Species_Behavior_Frequency.csv"))


# Save percentage results

write.csv(as.matrix(species_behavior_percent),
          file.path(results, "Objective_2",
                    "Species_Behavior_Percentage.csv"))



### 2.3 BEHAVIORAL FREQUENCY AND PERCENTAGE PER FARM
# Frequency of each behavior per farm

farm_behavior <- table(habitat$Farm_Code,
                       habitat$Behaviour)

View(farm_behavior)


# Percentage of each behavior per farm

farm_behavior_percent <-
  prop.table(farm_behavior, margin = 1) * 100

farm_behavior_percent <-
  round(farm_behavior_percent, 2)

View(farm_behavior_percent)


# Save frequency results

write.csv(as.matrix(farm_behavior),
          file.path(results, "Objective_2",
                    "Farm_Behavior_Frequency.csv"))


# Save percentage results

write.csv(as.matrix(farm_behavior_percent),
          file.path(results, "Objective_2",
                    "Farm_Behavior_Percentage.csv"))



### 2.4 FORAGING AND DIRECTIONAL FLIGHT

# Extract foraging and directional flight observations

habitat_comparison <- behavior_result[
  behavior_result$Behaviour %in% c("FOR", "DF"), ]

View(habitat_comparison)


# Save comparison results

write.csv(habitat_comparison,
          file.path(results, "Objective_2",
                    "Foraging_vs_Directional_Flight.csv"),
          row.names = FALSE)



### 2.5 BAR GRAPH OF OBSERVED BEHAVIORS

# Plot behavioral percentages

barplot(behavior_percent,
        col = "darkgreen",
        xlab = "Behavior",
        ylab = "Percentage (%)",
        main = "Distribution of Observed Bird Behaviors")


# Save graph

png(file.path(results, "Objective_2",
              "Behavior_Percentage.png"),
    width = 1800, height = 1200, res = 200)

barplot(behavior_percent,
        col = "darkgreen",
        xlab = "Behavior",
        ylab = "Percentage (%)",
        main = "Distribution of Observed Bird Behaviors")

dev.off()



###2.6 BAR GRAPH OF FORAGING AND DIRECTIONAL FLIGHT
# Plot comparison

barplot(habitat_comparison$Percentage,
        names.arg = habitat_comparison$Behaviour,
        col = c("steelblue", "darkgreen"),
        xlab = "Behavior",
        ylab = "Percentage (%)",
        main = "Foraging and Directional Flight")


# Save graph

png(file.path(results, "Objective_2",
              "Foraging_vs_Directional_Flight.png"),
    width = 1800, height = 1200, res = 200)

barplot(habitat_comparison$Percentage,
        names.arg = habitat_comparison$Behaviour,
        col = c("steelblue", "darkgreen"),
        xlab = "Behavior",
        ylab = "Percentage (%)",
        main = "Foraging and Directional Flight")

dev.off()



###2.7 BEHAVIOR BASED ON NUMBER OF INDIVIDUALS

# Total number of individuals per behavior

behavior_individuals <- xtabs(
  `No. of Individuals` ~ Behaviour,
  data = habitat
)

behavior_individuals


# Percentage based on number of individuals

individual_percent <-
  prop.table(behavior_individuals) * 100


# Combine results

individual_result <- data.frame(
  Behaviour = names(behavior_individuals),
  Individuals = as.vector(behavior_individuals),
  Percentage = round(as.vector(individual_percent), 2)
)

View(individual_result)


# Save results

write.csv(individual_result,
          file.path(results, "Objective_2",
                    "Behavior_Individual_Counts.csv"),
          row.names = FALSE)



###2.8 DATA VALIDATION

# Total number of behavioral observations

nrow(habitat)

sum(behavior_freq)


# Total number of individuals

sum(habitat$`No. of Individuals`)

sum(behavior_individuals)


# Number of species

length(unique(habitat$Species))


# Number of farms

length(unique(habitat$Farm_Code))


# Check total percentage

sum(behavior_percent)


# Check missing values

colSums(is.na(habitat))


# Check generated output files

list.files(file.path(results, "Objective_2"))

# objective 3
### data prep

# Create results folder

dir.create(file.path(results, "Objective_3"),
           recursive = TRUE,
           showWarnings = FALSE)


# Prepare dataset

farm_data <- data.frame(
  Farm_Code = farm$Farm_Code,
  Shannon = farm$`Species_Diversity (H')`,
  Abundance = farm$Total_Bird_Individuals,
  Farm_Size = farm$`Farm Size (ha)`,
  Crop_Type = farm$`Dominant crop`,
  Activity_Status = farm$`Activity Status`,
  Forest_Distance = farm[[61]]
)


# Correct numerical format

farm_data$Farm_Size <- as.numeric(
  gsub(" ", "", farm_data$Farm_Size)
)

farm_data$Forest_Distance <- as.numeric(
  farm_data$Forest_Distance
)

farm_data$Shannon <- as.numeric(farm_data$Shannon)

farm_data$Abundance <- as.numeric(farm_data$Abundance)


# Calculate relative abundance

farm_data$Relative_Abundance <-
  farm_data$Abundance / sum(farm_data$Abundance) * 100


# Convert categorical variables into factors

farm_data$Crop_Type <- as.factor(
  farm_data$Crop_Type
)

farm_data$Activity_Status <- as.factor(
  farm_data$Activity_Status
)


# Inspect dataset

View(farm_data)

str(farm_data)

summary(farm_data)

colSums(is.na(farm_data))


# Save prepared dataset

write.csv(
  farm_data,
  file.path(results, "Objective_3",
            "Farm_Characteristics_Data.csv"),
  row.names = FALSE
)



# 3.2 descriptive stat 

# Select numerical variables

numerical_data <- farm_data[, c(
  "Shannon",
  "Relative_Abundance",
  "Farm_Size",
  "Forest_Distance"
)]


# Descriptive statistics

descriptive_result <- data.frame(
  
  Variable = names(numerical_data),
  
  N = colSums(!is.na(numerical_data)),
  
  Mean = sapply(numerical_data, mean, na.rm = TRUE),
  
  SD = sapply(numerical_data, sd, na.rm = TRUE),
  
  Median = sapply(numerical_data, median, na.rm = TRUE),
  
  IQR = sapply(numerical_data, IQR, na.rm = TRUE),
  
  Minimum = sapply(numerical_data, min, na.rm = TRUE),
  
  Maximum = sapply(numerical_data, max, na.rm = TRUE)
  
)

View(descriptive_result)


# Save descriptive statistics

write.csv(
  descriptive_result,
  file.path(results, "Objective_3",
            "Descriptive_Statistics.csv"),
  row.names = FALSE
)


# Frequency of crop types

crop_freq <- table(farm_data$Crop_Type)

crop_freq


# Frequency of activity status

activity_freq <- table(farm_data$Activity_Status)

activity_freq


# Save frequency distributions

write.csv(
  as.data.frame(crop_freq),
  file.path(results, "Objective_3",
            "Crop_Type_Frequency.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(activity_freq),
  file.path(results, "Objective_3",
            "Activity_Status_Frequency.csv"),
  row.names = FALSE
)



# 3.3  shapiro normality test

normality_H <- shapiro.test(farm_data$Shannon)

normality_RA <- shapiro.test(farm_data$Relative_Abundance)

normality_size <- shapiro.test(farm_data$Farm_Size)

normality_distance <- shapiro.test(farm_data$Forest_Distance)


# Display results

normality_H

normality_RA

normality_size

normality_distance


# Combine normality results

normality_result <- data.frame(
  
  Variable = c(
    "Shannon Diversity",
    "Relative Abundance",
    "Farm Size",
    "Forest Distance"
  ),
  
  W = c(
    normality_H$statistic,
    normality_RA$statistic,
    normality_size$statistic,
    normality_distance$statistic
  ),
  
  P_Value = c(
    normality_H$p.value,
    normality_RA$p.value,
    normality_size$p.value,
    normality_distance$p.value
  )
  
)

View(normality_result)


# Save normality test results

write.csv(
  normality_result,
  file.path(results, "Objective_3",
            "Normality_Test.csv"),
  row.names = FALSE
)



# 3.4 normality q-q plots

png(
  file.path(results, "Objective_3",
            "Normality_QQ_Plots.png"),
  width = 2000,
  height = 1600,
  res = 200
)

par(mfrow = c(2, 2))

qqnorm(farm_data$Shannon,
       main = "Shannon Diversity")

qqline(farm_data$Shannon, col = "red")


qqnorm(farm_data$Relative_Abundance,
       main = "Relative Abundance")

qqline(farm_data$Relative_Abundance, col = "red")


qqnorm(farm_data$Farm_Size,
       main = "Farm Size")

qqline(farm_data$Farm_Size, col = "red")


qqnorm(farm_data$Forest_Distance,
       main = "Forest Distance")

qqline(farm_data$Forest_Distance, col = "red")

dev.off()



### 3.5. spearman 

# Farm size and Shannon diversity

cor_size_H <- cor.test(
  farm_data$Farm_Size,
  farm_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_size_H


# Farm size and relative abundance

cor_size_RA <- cor.test(
  farm_data$Farm_Size,
  farm_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_size_RA


# Forest distance and Shannon diversity

cor_distance_H <- cor.test(
  farm_data$Forest_Distance,
  farm_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_distance_H


# Forest distance and relative abundance

cor_distance_RA <- cor.test(
  farm_data$Forest_Distance,
  farm_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_distance_RA


# Combine correlation results

correlation_result <- data.frame(
  
  Farm_Characteristic = c(
    "Farm Size",
    "Farm Size",
    "Forest Distance",
    "Forest Distance"
  ),
  
  Response_Variable = c(
    "Shannon Diversity",
    "Relative Abundance",
    "Shannon Diversity",
    "Relative Abundance"
  ),
  
  N = c(
    sum(complete.cases(farm_data$Farm_Size,
                       farm_data$Shannon)),
    
    sum(complete.cases(farm_data$Farm_Size,
                       farm_data$Relative_Abundance)),
    
    sum(complete.cases(farm_data$Forest_Distance,
                       farm_data$Shannon)),
    
    sum(complete.cases(farm_data$Forest_Distance,
                       farm_data$Relative_Abundance))
  ),
  
  Spearman_Rho = c(
    cor_size_H$estimate,
    cor_size_RA$estimate,
    cor_distance_H$estimate,
    cor_distance_RA$estimate
  ),
  
  P_Value = c(
    cor_size_H$p.value,
    cor_size_RA$p.value,
    cor_distance_H$p.value,
    cor_distance_RA$p.value
  )
  
)

View(correlation_result)


# Save correlation results

write.csv(
  correlation_result,
  file.path(results, "Objective_3",
            "Spearman_Correlation.csv"),
  row.names = FALSE
)


# Save complete test output

capture.output(
  
  cor_size_H,
  cor_size_RA,
  cor_distance_H,
  cor_distance_RA,
  
  file = file.path(results, "Objective_3",
                   "Spearman_Test_Output.txt")
)



# 3.6 correlation scatter plot

png(
  file.path(results, "Objective_3",
            "Correlation_Scatterplots.png"),
  width = 2000,
  height = 1600,
  res = 200
)

par(mfrow = c(2, 2))


# Farm size and Shannon diversity

plot(
  farm_data$Farm_Size,
  farm_data$Shannon,
  pch = 19,
  col = "darkgreen",
  xlab = "Farm Size (ha)",
  ylab = "Shannon Diversity",
  main = "Farm Size and Diversity"
)


# Farm size and relative abundance

plot(
  farm_data$Farm_Size,
  farm_data$Relative_Abundance,
  pch = 19,
  col = "darkgreen",
  xlab = "Farm Size (ha)",
  ylab = "Relative Abundance (%)",
  main = "Farm Size and Abundance"
)


# Forest distance and Shannon diversity

plot(
  farm_data$Forest_Distance,
  farm_data$Shannon,
  pch = 19,
  col = "darkgreen",
  xlab = "Forest Distance (m)",
  ylab = "Shannon Diversity",
  main = "Forest Distance and Diversity"
)


# Forest distance and relative abundance

plot(
  farm_data$Forest_Distance,
  farm_data$Relative_Abundance,
  pch = 19,
  col = "darkgreen",
  xlab = "Forest Distance (m)",
  ylab = "Relative Abundance (%)",
  main = "Forest Distance and Abundance"
)

dev.off()



# 3.7 descriptive by crop type 

# Mean

crop_mean <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Crop_Type,
  data = farm_data,
  FUN = mean
)

View(crop_mean)


# Median

crop_median <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Crop_Type,
  data = farm_data,
  FUN = median
)

View(crop_median)


# Standard deviation

crop_sd <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Crop_Type,
  data = farm_data,
  FUN = sd
)

View(crop_sd)


# Save results

write.csv(
  crop_mean,
  file.path(results, "Objective_3",
            "Crop_Type_Mean.csv"),
  row.names = FALSE
)

write.csv(
  crop_median,
  file.path(results, "Objective_3",
            "Crop_Type_Median.csv"),
  row.names = FALSE
)

write.csv(
  crop_sd,
  file.path(results, "Objective_3",
            "Crop_Type_SD.csv"),
  row.names = FALSE
)



# 3.8 anova assumption tetsing

# ANOVA models

anova_H <- aov(
  Shannon ~ Crop_Type,
  data = farm_data
)

anova_RA <- aov(
  Relative_Abundance ~ Crop_Type,
  data = farm_data
)


# Normality of residuals

shapiro.test(residuals(anova_H))

shapiro.test(residuals(anova_RA))


# Homogeneity of variance

fligner.test(
  Shannon ~ Crop_Type,
  data = farm_data
)

fligner.test(
  Relative_Abundance ~ Crop_Type,
  data = farm_data
)


# Save assumption test results

capture.output(
  
  table(farm_data$Crop_Type),
  
  shapiro.test(residuals(anova_H)),
  
  shapiro.test(residuals(anova_RA)),
  
  fligner.test(
    Shannon ~ Crop_Type,
    data = farm_data
  ),
  
  fligner.test(
    Relative_Abundance ~ Crop_Type,
    data = farm_data
  ),
  
  file = file.path(results, "Objective_3",
                   "Crop_Type_Assumption_Tests.txt")
)



# 33.9 kruskal

# Shannon diversity across crop types

kw_H <- kruskal.test(
  Shannon ~ Crop_Type,
  data = farm_data
)

kw_H


# Relative abundance across crop types

kw_RA <- kruskal.test(
  Relative_Abundance ~ Crop_Type,
  data = farm_data
)

kw_RA


# Combine results

kw_result <- data.frame(
  
  Response_Variable = c(
    "Shannon Diversity",
    "Relative Abundance"
  ),
  
  Chi_Square = c(
    kw_H$statistic,
    kw_RA$statistic
  ),
  
  DF = c(
    kw_H$parameter,
    kw_RA$parameter
  ),
  
  P_Value = c(
    kw_H$p.value,
    kw_RA$p.value
  )
  
)

View(kw_result)


# Save results

write.csv(
  kw_result,
  file.path(results, "Objective_3",
            "Kruskal_Wallis_Test.csv"),
  row.names = FALSE
)


# Save complete test output

capture.output(
  
  table(farm_data$Crop_Type),
  kw_H,
  kw_RA,
  
  file = file.path(results, "Objective_3",
                   "Kruskal_Wallis_Output.txt")
)



# 3.10 crop type boxplot

# Shannon diversity

png(
  file.path(results, "Objective_3",
            "Crop_Type_Diversity_Boxplot.png"),
  width = 2400,
  height = 1600,
  res = 200
)

par(mar = c(10, 5, 4, 2))

boxplot(
  Shannon ~ Crop_Type,
  data = farm_data,
  col = "lightgreen",
  las = 2,
  xlab = "",
  ylab = "Shannon Diversity",
  main = "Bird Diversity Across Crop Types"
)

dev.off()


# Relative abundance

png(
  file.path(results, "Objective_3",
            "Crop_Type_Abundance_Boxplot.png"),
  width = 2400,
  height = 1600,
  res = 200
)

par(mar = c(10, 5, 4, 2))

boxplot(
  Relative_Abundance ~ Crop_Type,
  data = farm_data,
  col = "lightblue",
  las = 2,
  xlab = "",
  ylab = "Relative Abundance (%)",
  main = "Relative Abundance Across Crop Types"
)

dev.off()



# 3.11 desciptive status

# Mean

activity_mean <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Activity_Status,
  data = farm_data,
  FUN = mean
)

View(activity_mean)


# Median

activity_median <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Activity_Status,
  data = farm_data,
  FUN = median
)

View(activity_median)


# Standard deviation

activity_sd <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Activity_Status,
  data = farm_data,
  FUN = sd
)

View(activity_sd)


# Save results

write.csv(
  activity_mean,
  file.path(results, "Objective_3",
            "Activity_Status_Mean.csv"),
  row.names = FALSE
)

write.csv(
  activity_median,
  file.path(results, "Objective_3",
            "Activity_Status_Median.csv"),
  row.names = FALSE
)

write.csv(
  activity_sd,
  file.path(results, "Objective_3",
            "Activity_Status_SD.csv"),
  row.names = FALSE
)



# 3.12 man-whitney

# Shannon diversity

mw_H <- wilcox.test(
  Shannon ~ Activity_Status,
  data = farm_data,
  exact = FALSE
)

mw_H


# Relative abundance

mw_RA <- wilcox.test(
  Relative_Abundance ~ Activity_Status,
  data = farm_data,
  exact = FALSE
)

mw_RA


# Combine results

mw_result <- data.frame(
  
  Response_Variable = c(
    "Shannon Diversity",
    "Relative Abundance"
  ),
  
  U = c(
    mw_H$statistic,
    mw_RA$statistic
  ),
  
  P_Value = c(
    mw_H$p.value,
    mw_RA$p.value
  )
  
)

View(mw_result)


# Save results

write.csv(
  mw_result,
  file.path(results, "Objective_3",
            "Mann_Whitney_U_Test.csv"),
  row.names = FALSE
)


# Save complete test output

capture.output(
  
  table(farm_data$Activity_Status),
  mw_H,
  mw_RA,
  
  file = file.path(results, "Objective_3",
                   "Mann_Whitney_Output.txt")
)



# 3.13 boxplots

png(
  file.path(results, "Objective_3",
            "Activity_Status_Boxplots.png"),
  width = 2000,
  height = 1200,
  res = 200
)

par(mfrow = c(1, 2))


# Shannon diversity

boxplot(
  Shannon ~ Activity_Status,
  data = farm_data,
  col = c("lightgreen", "lightblue"),
  xlab = "Activity Status",
  ylab = "Shannon Diversity",
  main = "Diversity by Activity Status"
)


# Relative abundance

boxplot(
  Relative_Abundance ~ Activity_Status,
  data = farm_data,
  col = c("lightgreen", "lightblue"),
  xlab = "Activity Status",
  ylab = "Relative Abundance (%)",
  main = "Abundance by Activity Status"
)

dev.off()



###3.14 data validation for obj 3

# Number of farms

nrow(farm_data)


# Total bird individuals

sum(farm_data$Abundance)


# Total relative abundance

sum(farm_data$Relative_Abundance)


# Missing values

colSums(is.na(farm_data))


# Crop type frequencies

table(farm_data$Crop_Type)


# Activity status frequencies

table(farm_data$Activity_Status)


# Check duplicated farm codes

anyDuplicated(farm_data$Farm_Code)


# Check saved results

list.files(file.path(results, "Objective_3"))


# Count saved files

length(list.files(file.path(results, "Objective_3")))


#objective 4
#agricultural management practices and bird diveristy
#and relative abundance

###4.1. data prep

management_data <- data.frame(
  Farm_Code = farm_data$Farm_Code,
  Shannon = farm_data$Shannon,
  Relative_Abundance = farm_data$Relative_Abundance,
  Herbicide_Type = farm$`Herbicide Type`,
  Herbicide_Frequency = farm$`Herbicide Frequency`,
  Herbicide_Intensity = farm$`Herbicide Use`,
  Pesticide_Type = farm$`Pesticide Type`,
  Pesticide_Frequency = farm$`Pesticide Frequency`,
  Pesticide_Intensity = farm$`Pesticide Use`
)

View(management_data)

str(management_data)

summary(management_data)

###4.2. frequency distribution

# Herbicide

herbicide_type <- table(
  management_data$Herbicide_Type,
  useNA = "ifany"
)

herbicide_frequency <- table(
  management_data$Herbicide_Frequency,
  useNA = "ifany"
)

herbicide_intensity <- table(
  management_data$Herbicide_Intensity,
  useNA = "ifany"
)

herbicide_type
herbicide_frequency
herbicide_intensity


# Pesticide

pesticide_type <- table(
  management_data$Pesticide_Type,
  useNA = "ifany"
)

pesticide_frequency <- table(
  management_data$Pesticide_Frequency,
  useNA = "ifany"
)

pesticide_intensity <- table(
  management_data$Pesticide_Intensity,
  useNA = "ifany"
)

pesticide_type
pesticide_frequency
pesticide_intensity


# Save frequency distributions

capture.output(
  
  herbicide_type,
  herbicide_frequency,
  herbicide_intensity,
  
  pesticide_type,
  pesticide_frequency,
  pesticide_intensity,
  
  file = file.path(results, "Objective_4",
                   "Management_Frequency_Distributions.txt")
)

###4.3. encoding original variables

# 4.3 ENCODING ORDINAL VARIABLES
# ----------------------------------------------------------

# Herbicide frequency

management_data$Herbicide_Freq_Num <- match(
  management_data$Herbicide_Frequency,
  c("Seasonal", "Monthly", "Weekly")
)


# Herbicide intensity

management_data$Herbicide_Int_Num <- match(
  management_data$Herbicide_Intensity,
  c("None", "Low", "Moderate", "High")
) - 1


# Pesticide frequency

management_data$Pesticide_Freq_Num <- match(
  management_data$Pesticide_Frequency,
  c("Seasonal", "Monthly", "Weekly")
)


# Pesticide intensity

management_data$Pesticide_Int_Num <- match(
  management_data$Pesticide_Intensity,
  c("None", "Low", "Moderate", "High")
) - 1


# View encoded dataset

View(management_data)


# Check encoded categories

table(management_data$Herbicide_Freq_Num,
      useNA = "ifany")

table(management_data$Herbicide_Int_Num,
      useNA = "ifany")

table(management_data$Pesticide_Freq_Num,
      useNA = "ifany")

table(management_data$Pesticide_Int_Num,
      useNA = "ifany")


# Check missing values

colSums(is.na(management_data))


# Save prepared dataset

write.csv(management_data,
          file.path(results, "Objective_4",
                    "Management_Analysis_Data.csv"),
          row.names = FALSE)

####4.3. data validation

# Check unrecognized herbicide frequency entries

management_data[
  is.na(management_data$Herbicide_Freq_Num),
  c("Farm_Code", "Herbicide_Frequency")
]


# Check unrecognized pesticide frequency entries

management_data[
  is.na(management_data$Pesticide_Freq_Num),
  c("Farm_Code", "Pesticide_Frequency")
]


# Check unrecognized herbicide intensity entries

management_data[
  is.na(management_data$Herbicide_Int_Num),
  c("Farm_Code", "Herbicide_Intensity")
]


# Check unrecognized pesticide intensity entries

management_data[
  is.na(management_data$Pesticide_Int_Num),
  c("Farm_Code", "Pesticide_Intensity")
]

###4.5. spearman correlation - herbicide
# Herbicide frequency and Shannon diversity

cor_hf_H <- cor.test(
  management_data$Herbicide_Freq_Num,
  management_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_hf_H


# Herbicide frequency and relative abundance

cor_hf_RA <- cor.test(
  management_data$Herbicide_Freq_Num,
  management_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_hf_RA


# Herbicide intensity and Shannon diversity

cor_hi_H <- cor.test(
  management_data$Herbicide_Int_Num,
  management_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_hi_H


# Herbicide intensity and relative abundance

cor_hi_RA <- cor.test(
  management_data$Herbicide_Int_Num,
  management_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_hi_RA

###4.6. spearman - pesticide

# Pesticide frequency and Shannon diversity

cor_pf_H <- cor.test(
  management_data$Pesticide_Freq_Num,
  management_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_pf_H


# Pesticide frequency and relative abundance

cor_pf_RA <- cor.test(
  management_data$Pesticide_Freq_Num,
  management_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_pf_RA


# Pesticide intensity and Shannon diversity

cor_pi_H <- cor.test(
  management_data$Pesticide_Int_Num,
  management_data$Shannon,
  method = "spearman",
  exact = FALSE
)

cor_pi_H


# Pesticide intensity and relative abundance

cor_pi_RA <- cor.test(
  management_data$Pesticide_Int_Num,
  management_data$Relative_Abundance,
  method = "spearman",
  exact = FALSE
)

cor_pi_RA

### combination of results

spearman_management <- data.frame(
  
  Management_Practice = c(
    "Herbicide Frequency",
    "Herbicide Frequency",
    "Herbicide Intensity",
    "Herbicide Intensity",
    "Pesticide Frequency",
    "Pesticide Frequency",
    "Pesticide Intensity",
    "Pesticide Intensity"
  ),
  
  Response_Variable = rep(
    c("Shannon Diversity", "Relative Abundance"),
    times = 4
  ),
  
  N = c(
    sum(complete.cases(management_data$Herbicide_Freq_Num,
                       management_data$Shannon)),
    
    sum(complete.cases(management_data$Herbicide_Freq_Num,
                       management_data$Relative_Abundance)),
    
    sum(complete.cases(management_data$Herbicide_Int_Num,
                       management_data$Shannon)),
    
    sum(complete.cases(management_data$Herbicide_Int_Num,
                       management_data$Relative_Abundance)),
    
    sum(complete.cases(management_data$Pesticide_Freq_Num,
                       management_data$Shannon)),
    
    sum(complete.cases(management_data$Pesticide_Freq_Num,
                       management_data$Relative_Abundance)),
    
    sum(complete.cases(management_data$Pesticide_Int_Num,
                       management_data$Shannon)),
    
    sum(complete.cases(management_data$Pesticide_Int_Num,
                       management_data$Relative_Abundance))
  ),
  
  Spearman_Rho = c(
    cor_hf_H$estimate,
    cor_hf_RA$estimate,
    cor_hi_H$estimate,
    cor_hi_RA$estimate,
    cor_pf_H$estimate,
    cor_pf_RA$estimate,
    cor_pi_H$estimate,
    cor_pi_RA$estimate
  ),
  
  P_Value = c(
    cor_hf_H$p.value,
    cor_hf_RA$p.value,
    cor_hi_H$p.value,
    cor_hi_RA$p.value,
    cor_pf_H$p.value,
    cor_pf_RA$p.value,
    cor_pi_H$p.value,
    cor_pi_RA$p.value
  )
)

View(spearman_management)


# Save combined results

write.csv(spearman_management,
          file.path(results, "Objective_4",
                    "Spearman_Correlation.csv"),
          row.names = FALSE)


# Save complete statistical outputs

capture.output(
  
  cor_hf_H,
  cor_hf_RA,
  cor_hi_H,
  cor_hi_RA,
  
  cor_pf_H,
  cor_pf_RA,
  cor_pi_H,
  cor_pi_RA,
  
  file = file.path(results, "Objective_4",
                   "Spearman_Test_Output.txt")
)

###4.8. chemical type prep

# Create separate dataset for chemical type analysis

chemical_data <- management_data


# Convert N/A entries to missing values

chemical_data$Herbicide_Type[
  toupper(chemical_data$Herbicide_Type) == "N/A"
] <- NA

chemical_data$Pesticide_Type[
  toupper(chemical_data$Pesticide_Type) == "N/A"
] <- NA


# Convert chemical types into factors

chemical_data$Herbicide_Type <- as.factor(
  chemical_data$Herbicide_Type
)

chemical_data$Pesticide_Type <- as.factor(
  chemical_data$Pesticide_Type
)


# Check group sizes

table(chemical_data$Herbicide_Type)

table(chemical_data$Pesticide_Type)

###4.9 descriptive stat for chemical type

# Mean bird diversity and abundance by herbicide type

herbicide_mean <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Herbicide_Type,
  data = chemical_data,
  FUN = mean
)

View(herbicide_mean)


# Median bird diversity and abundance by herbicide type

herbicide_median <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Herbicide_Type,
  data = chemical_data,
  FUN = median
)

View(herbicide_median)


# Mean bird diversity and abundance by pesticide type

pesticide_mean <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Pesticide_Type,
  data = chemical_data,
  FUN = mean
)

View(pesticide_mean)


# Median bird diversity and abundance by pesticide type

pesticide_median <- aggregate(
  cbind(Shannon, Relative_Abundance) ~ Pesticide_Type,
  data = chemical_data,
  FUN = median
)

View(pesticide_median)


# Save descriptive statistics

write.csv(herbicide_mean,
          file.path(results, "Objective_4",
                    "Herbicide_Type_Mean.csv"),
          row.names = FALSE)

write.csv(herbicide_median,
          file.path(results, "Objective_4",
                    "Herbicide_Type_Median.csv"),
          row.names = FALSE)

write.csv(pesticide_mean,
          file.path(results, "Objective_4",
                    "Pesticide_Type_Mean.csv"),
          row.names = FALSE)

write.csv(pesticide_median,
          file.path(results, "Objective_4",
                    "Pesticide_Type_Median.csv"),
          row.names = FALSE)

###4.10 kruskal 

# Herbicide type and Shannon diversity

kw_herbicide_H <- kruskal.test(
  Shannon ~ Herbicide_Type,
  data = chemical_data
)

kw_herbicide_H


# Herbicide type and relative abundance

kw_herbicide_RA <- kruskal.test(
  Relative_Abundance ~ Herbicide_Type,
  data = chemical_data
)

kw_herbicide_RA


# Pesticide type and Shannon diversity

kw_pesticide_H <- kruskal.test(
  Shannon ~ Pesticide_Type,
  data = chemical_data
)

kw_pesticide_H


# Pesticide type and relative abundance

kw_pesticide_RA <- kruskal.test(
  Relative_Abundance ~ Pesticide_Type,
  data = chemical_data
)

kw_pesticide_RA

### combine kruskal result

kw_management <- data.frame(
  
  Management_Practice = c(
    "Herbicide Type",
    "Herbicide Type",
    "Pesticide Type",
    "Pesticide Type"
  ),
  
  Response_Variable = c(
    "Shannon Diversity",
    "Relative Abundance",
    "Shannon Diversity",
    "Relative Abundance"
  ),
  
  Chi_Square = c(
    kw_herbicide_H$statistic,
    kw_herbicide_RA$statistic,
    kw_pesticide_H$statistic,
    kw_pesticide_RA$statistic
  ),
  
  DF = c(
    kw_herbicide_H$parameter,
    kw_herbicide_RA$parameter,
    kw_pesticide_H$parameter,
    kw_pesticide_RA$parameter
  ),
  
  P_Value = c(
    kw_herbicide_H$p.value,
    kw_herbicide_RA$p.value,
    kw_pesticide_H$p.value,
    kw_pesticide_RA$p.value
  )
)

View(kw_management)


# Save results

write.csv(kw_management,
          file.path(results, "Objective_4",
                    "Kruskal_Wallis_Test.csv"),
          row.names = FALSE)


# Save complete statistical outputs

capture.output(
  
  table(chemical_data$Herbicide_Type),
  
  kw_herbicide_H,
  kw_herbicide_RA,
  
  table(chemical_data$Pesticide_Type),
  
  kw_pesticide_H,
  kw_pesticide_RA,
  
  file = file.path(results, "Objective_4",
                   "Kruskal_Wallis_Output.txt")
)

### herbicide boxplot

png(file.path(results, "Objective_4",
              "Herbicide_Boxplots.png"),
    width = 2400, height = 1800, res = 200)

par(mfrow = c(2, 2))


# Frequency and Shannon diversity

boxplot(
  Shannon ~ factor(
    Herbicide_Freq_Num,
    levels = 1:3,
    labels = c("Seasonal", "Monthly", "Weekly")
  ),
  data = management_data,
  col = "lightgreen",
  xlab = "Herbicide Frequency",
  ylab = "Shannon Diversity",
  main = "Frequency and Diversity"
)


# Frequency and relative abundance

boxplot(
  Relative_Abundance ~ factor(
    Herbicide_Freq_Num,
    levels = 1:3,
    labels = c("Seasonal", "Monthly", "Weekly")
  ),
  data = management_data,
  col = "lightblue",
  xlab = "Herbicide Frequency",
  ylab = "Relative Abundance (%)",
  main = "Frequency and Abundance"
)


# Intensity and Shannon diversity

boxplot(
  Shannon ~ factor(
    Herbicide_Int_Num,
    levels = 0:3,
    labels = c("None", "Low", "Moderate", "High")
  ),
  data = management_data,
  col = "lightgreen",
  xlab = "Herbicide Intensity",
  ylab = "Shannon Diversity",
  main = "Intensity and Diversity"
)


# Intensity and relative abundance

boxplot(
  Relative_Abundance ~ factor(
    Herbicide_Int_Num,
    levels = 0:3,
    labels = c("None", "Low", "Moderate", "High")
  ),
  data = management_data,
  col = "lightblue",
  xlab = "Herbicide Intensity",
  ylab = "Relative Abundance (%)",
  main = "Intensity and Abundance"
)

dev.off()

### boxplot pesticide

png(file.path(results, "Objective_4",
              "Pesticide_Boxplots.png"),
    width = 2400, height = 1800, res = 200)

par(mfrow = c(2, 2))


# Frequency and Shannon diversity

boxplot(
  Shannon ~ factor(
    Pesticide_Freq_Num,
    levels = 1:3,
    labels = c("Seasonal", "Monthly", "Weekly")
  ),
  data = management_data,
  col = "lightgreen",
  xlab = "Pesticide Frequency",
  ylab = "Shannon Diversity",
  main = "Frequency and Diversity"
)


# Frequency and relative abundance

boxplot(
  Relative_Abundance ~ factor(
    Pesticide_Freq_Num,
    levels = 1:3,
    labels = c("Seasonal", "Monthly", "Weekly")
  ),
  data = management_data,
  col = "lightblue",
  xlab = "Pesticide Frequency",
  ylab = "Relative Abundance (%)",
  main = "Frequency and Abundance"
)


# Intensity and Shannon diversity

boxplot(
  Shannon ~ factor(
    Pesticide_Int_Num,
    levels = 1:3,
    labels = c("Low", "Moderate", "High")
  ),
  data = management_data,
  col = "lightgreen",
  xlab = "Pesticide Intensity",
  ylab = "Shannon Diversity",
  main = "Intensity and Diversity"
)


# Intensity and relative abundance

boxplot(
  Relative_Abundance ~ factor(
    Pesticide_Int_Num,
    levels = 1:3,
    labels = c("Low", "Moderate", "High")
  ),
  data = management_data,
  col = "lightblue",
  xlab = "Pesticide Intensity",
  ylab = "Relative Abundance (%)",
  main = "Intensity and Abundance"
)

dev.off()

### final data validation

# Total number of farms

nrow(management_data)


# Check missing values

colSums(is.na(management_data))


# Check duplicated farm codes

anyDuplicated(management_data$Farm_Code)


# Check sample sizes after encoding

sum(!is.na(management_data$Herbicide_Freq_Num))

sum(!is.na(management_data$Herbicide_Int_Num))

sum(!is.na(management_data$Pesticide_Freq_Num))

sum(!is.na(management_data$Pesticide_Int_Num))


# View final correlation results

View(spearman_management)


# View final Kruskal-Wallis results

View(kw_management)


# Check generated files

list.files(file.path(results, "Objective_4"))

####

sessionInfo()

capture.output(
  sessionInfo(),
  file = file.path(results, "Session_Info.txt")
)