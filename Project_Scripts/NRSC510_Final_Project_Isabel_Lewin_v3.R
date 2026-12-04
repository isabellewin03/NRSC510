# NRSC510 final project in R 
## file version 3

## Created by Isabel Lewin 

# installing new packages that I will need for PCA + data visualization
#install.packages("factoextra") # for some PCA visualizations
#install.packages("MASS")
#install.packages("plotly") # for 3D scatter plot 
#install.packages("ggbiplot") # for creating PCA biplots using ggplot
#install.packages("clValid") # for calculating the Dunn's index
#install.packages("fastcluster") # for faster heirarchical clustering
#install.packages("uwot") # for umap 
#install.packages('tidyverse')
#install.packages("svglite") # to save files as .svg for editing in an SVG file editor


# loading packages that I will use for this project
library(vroom)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggbiplot)
library(factoextra)
library(svglite)
library(MASS)
library(plotly)
library(corrplot)
library(cluster) 
library(fastcluster)
library(pheatmap)
library(uwot)
library(tidyverse)

# to set memory limit required for this script file to run, paste this into console:
## mem.maxVSize(25000) 
### sets memory limit to 25 gigabytes

# ------------------------------------------------------------------------------
# DATA CLEANING AND SET-UP

# to copy file path for working directory: 
## option + command + c
setwd('/Users/isabellewin/Documents/UBC MSc GPN/NRSC510/NRSC510 final project')

# reading in dataset (alex's static microglia morphology data) using the vroom function
static_microglia <- vroom(delim = ',',
                          #header = TRUE,
                          'final-dataframe.csv')

# checking dataset format to ensure that it is correct 
View(static_microglia)

# checking the variable type of each column using glimpse()
glimpse(static_microglia)
# the majority of microglia characteristics are double-precision floating-point number <dbl>

# using the summary function to examine characteristics of each variable more closely 
summary(static_microglia)

# removing the 'cluster' column because this was created by a previous student in my lab after conducting K-means clustering 
## the 'cluster' column was column #35 so I used the indexing brackets to remove it and replaced the old dataset with a new one that doesn't contain #35
### I also removed any row from the BrainRegion column that were not HYPO (hypothalamus)
#### this is because the student who generated these data also looked at specific hypothalamic nuclei, which I don't want to examine
static_microglia_filtered <- static_microglia[,-35]%>%
  filter(BrainRegion == 'HYPO')%>%
  rename(Hull.pixels = Density.of.foreground.pixels.in.hull.area,
         Ratio.hull.axes = Span.ratio.of.hull..major.minor.axis., 
         Max.hull.span = Maximum.span.across.hull,
         Width.bound.rect = Width.of.bounding.rectangle, 
         Ht.bound.rect = Height.of.bounding.rectangle,
         Max.hull.radius = Maximum.radius.from.hull.s.center.of.mass,
         Max.min.hull.radius = Max.min.radii.from.hull.s.center.of.mass, 
         CV.hull.radius = Relative.variation..CV..in.radii.from.hull.s.center.of.mass, 
         Diameter.bound.circle = Diameter.of.bounding.circle,
         Max.circle.radius = Maximum.radius.from.circle.s.center.of.mass,
         Max.min.circle.radius = Max.min.radii.from.circle.s.center.of.mass,
         CV.circle.radius = Relative.variation..CV..in.radii.from.circle.s.center.of.mass,
         Mean.circle.radius = Mean.radius.from.circle.s.center.of.mass, 
         Branches = X..of.branches, 
         Junctions = X..of.junctions, 
         End.pt.vox = X..of.end.point.voxels,
         Junction.vox = X..of.junction.voxels,
         Slab.vox = X..of.slab.voxels, 
         Mean.branch.length = Average.branch.length,
         Triple.pts = X..of.triple.points, 
         Quad.pts = X..of.quadruple.points, 
         Max.branch.length = Maximum.branch.length)

# checking to make sure indexing and filtering step worked
glimpse(static_microglia_filtered) 
View(static_microglia_filtered)
# these steps worked! number of columns reduced by 1, rows reduced by ~2000

# i am going to use PCA for the first part of my analysis for this dataset, and before i do that, i need to standardize my data
## this will prevent any variables with large values from skewing the PCA results

# my first step is to prevent the categorical variables from being standardized: 
## to do this i am using the sapply() function to isolate the numeric columns and make them into a vector
static_microglia_num_cols <- sapply(static_microglia_filtered, is.numeric)
# now I will use the lapply() function to standardize the numeric columns in my dataset 
## i will perform z-standardization, using the following operation: z = (value - mean)/standard deviation, where z is the new, standardized value 
### the scale() function automatically performs z-scoring so I will use it for this case
static_microglia_filtered[static_microglia_num_cols] <- lapply(static_microglia_filtered[static_microglia_num_cols], 
                                                               function(x) as.numeric(scale(x)))

# now I am going to process my data to remove any redundant variables 
## first, I am going to check variable correlation empirically using cor(), which uses Pearson correlation
# isolating numbered columns from my data
static_microglia_num_cols <- sapply(static_microglia_filtered, is.numeric)

# using the cor() function to see which variables correlate with each other 
static_microglia_cor <- cor(static_microglia_filtered[static_microglia_num_cols], use = "pairwise.complete.obs")
# plotting this as a correlation matrix
## a Pearson correlation coefficient of |r| = 1 means exact correlation 
### r = +1 means a positive correlation, but r = -1 means a negative correlation
corrplot(static_microglia_cor, method = "color", type = "upper", tl.cex = 0.6) 

# to make this simpler, I am going to list variable pairs with |r| > 0.9, which I am defining as very high correlation
high <- which(abs(static_microglia_cor) > 0.90 & upper.tri(static_microglia_cor), arr.ind = TRUE)
data.frame(var1 = rownames(static_microglia_cor)[high[, 1]],
           var2 = colnames(static_microglia_cor)[high[, 2]],
           r = static_microglia_cor[high])
# from this list and the above plot, I can see that many variables correlate empirically
## but it is still hard to determine what variables need to be removed from this list 

# for a better visual, I am going to use a cluster dendrogram to visualize the different blocks of variables that are redundant 
## this method converts the Pearson correlation coefficients from above into a distance clustering format (by calculating cluster score = 1-|r|), and then creates a dendrogram 
### again, I want to look at variables with high correlation (|r| > 0.9), which in this format translates to cluster score > 0.1 
dist_mat <- as.dist(1 - abs(static_microglia_cor))
hc <- hclust(dist_mat, method = "complete")
plot(hc, cex = 0.7)
abline(h = 0.1, col = "red", lty = 2)   # this red line marks |r| = 0.9

# I am also going to print out the names of the variables in each of these clusters below |r| = 0.9
groups <- cutree(hc, h = 0.1)
split(names(groups), groups) 

# now I can make decisions about what variables to cut based on empirical evidence and my knowledge about how the variables were collected
# ie. I will remove variables if they are both highly correlated with others AND are measuring similar elements

# from group '3', I will keep both "Ratio.of.hull.axes" and "Circularity", because they are negatively correlated and correlation is on the low side |r| = 0.90       
## from group '4', I will keep "Perimeter", "Max.span.across.hull", "Mean.radius", "Mean.radius.from.circle.center", and remove the rest
### from group '5', I will keep both "Area" and "Number.of.slab.voxels", because they are not redundant measurements
#### from group '12', I will keep "Number.of.branches" and "Number.of.triple.points" remove "Number.of.junctions" and "Number.of.junction.voxels", which are very similar measurements to "Number.of.branches" 

# NOTE: after running this entire pipeline once, I came back to this step and also decided to remove 'Quad.pts'
## this is a very rare variable and ended up skewing my UMAP plot so I chose to remove it entirely (full explanation at the end of script v2)

# this brings my total number of (numeric) variables from 27 to 20
keep <- c("BrainRegion", "MouseID", "Treatment", "Sex", "SlideNumber", "ID", "UniqueID", 
          "Foreground.pixels", "Hull.pixels", "Ratio.hull.axes", "Circularity", "Perimeter",
          "Mean.radius", "Mean.circle.radius", "Area", "Slab.vox",
          "Width.bound.rect", "Ht.bound.rect", "Max.min.hull.radius", 
          "CV.hull.radius", "Max.min.circle.radius",
          "CV.circle.radius", "Branches", "Triple.pts", "End.pt.vox", 
          "Mean.branch.length", "Max.branch.length") 

# creating a new dataframe that only keeps the above 20 numeric variables 
static_microglia_non_red  <- static_microglia_filtered[keep]

# checking to make sure the data were processed correctly 
View(static_microglia_non_red)
glimpse(static_microglia_non_red)
# looks good!


# ------------------------------------------------------------------------------
# RUNNING PRINCIPAL COMPONENT ANALYSIS (PCA)

# now that I have removed these highly correlated variables from my dataset, I am going to perform PCA again using the steps from above 
static_microglia_non_red_pca <- prcomp(static_microglia_non_red[,-c(1:7)], 
                                       scale = FALSE)

# generating a scree plot to help me decide how many components to retain in my analysis 
fviz_eig(static_microglia_non_red_pca, 
         addlabels = TRUE, 
         ylim = c(0, 60),
         barfill = 'skyblue',
         barcolor = 'black',
         main = "Microglia Morphology PCA Scree Plot", 
         ggtheme = theme_classic())

# i am also going to make an elbow plot 
pca_scree <- data.frame(
  PC = 1:length(static_microglia_non_red_pca$sdev),
  Eigenvalue = static_microglia_non_red_pca$sdev^2)
ggplot(pca_scree, aes(x = PC, y = Eigenvalue)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_point(color = "blue", size = 3) +
  labs(title = "Scree Plot", x = "Principal Component", y = "Eigenvalue") +
  theme_minimal()
# based on the scree and elbow plots, PCs 1-4 explain most of the variance (83.6% of total variance)


# now I am going to make biplots to visualize the spread of my data with PCA
# biplot that overlays PC1 and PC2 with colour overlay for treatment 
biplot_PCA_treatment_PC12 <- ggbiplot(static_microglia_non_red_pca,
                           groups = static_microglia_non_red$Treatment,
                           ellipse = FALSE,
                           var.axes = FALSE,
                           varname.size = 2,
                           varname.adjust = 2,
                           alpha = 0.8,
                           repel = TRUE, 
                           vector.args = list(linewidth = 0.3)) +
                    scale_color_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
                    scale_fill_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
                    guides(shape = "none") +
                    theme_minimal() +
                    theme(plot.title   = element_text(size = 22),
                          axis.title   = element_text(size = 18),
                          axis.text    = element_text(size = 16),
                          legend.title = element_text(size = 18),
                          legend.text  = element_text(size = 16)) +
                    guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                    labs(title = "Biplot of static microglia PC1 and PC2",
                         color = "Treatment", fill = "Treatment") +
                    coord_fixed()
biplot_PCA_treatment_PC12

# saving plot as PDF 
ggsave("biplot_PCA_treatment_PC12.pdf", biplot_PCA_treatment_PC12, width = 7, height = 9)
# this version does not contain loadings arrows, however, that can be added by adjusting var.axes = TRUE
## if this is performed, the labels will overlap, so the file needs to be saved as an .svg file and edited in an SVG file editor

# biplot that overlays PC1 and PC2 with colour overlay for sex 
biplot_PCA_sex_PC12 <- ggbiplot(static_microglia_non_red_pca,
                          groups = static_microglia_non_red$Sex,
                          ellipse = FALSE,
                          var.axes = FALSE,
                          varname.size = 2,
                          varname.adjust = 2,
                          alpha = 0.8,
                          repel = TRUE, 
                          vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c(F = "#cc79a7", M = "cornflowerblue")) +
  scale_fill_manual(values = c(F = "#cc79a7", M = "cornflowerblue")) +
  guides(shape = "none") +
  theme_minimal() +
  theme(plot.title   = element_text(size = 22),
        axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 16),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16)) +
  guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
  labs(title = "Biplot of static microglia PC1 and PC2",
       color = "Sex", fill = "Sex") +
  coord_fixed()
biplot_PCA_sex_PC12
# saving as PDF
ggsave("biplot_PCA_sex_PC12.pdf", biplot_PCA_sex_PC12, width = 7, height = 9)

# biplot that overlays PC2 and PC3
ggbiplot(static_microglia_non_red_pca,
         choices = c(2, 3), # specifying PCs 2 and 3
         groups = static_microglia_non_red$Treatment,
         ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
  scale_fill_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC2 and PC3",
       color = "Treatment", fill = "Treatment") +
  coord_fixed()

# out of curiosity, creating a biplot of PC3 vs PC4 
ggbiplot(static_microglia_non_red_pca,
         choices = c(3, 4), # specifying PCs 3 and 4
         groups = static_microglia_non_red$Treatment,
         ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
  scale_fill_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC3 and PC4",
       color = "Treatment", fill = "Treatment") +
  coord_fixed()

# now I can also create a 3D scatterplot to look at the spread of PCs 1-3
## i will do this using the plotly package 

# identifying the scores for the first 3 PCs, plus the grouping variable (treatment)
scores_non_red <- as.data.frame(static_microglia_non_red_pca$x[, 1:3])
scores_non_red$Treatment <- static_microglia_filtered$Treatment

# generating the variance explained, for the axis labels
ve <- round(summary(static_microglia_non_red_pca)$importance[2, ] * 100, 1)

# creating the 3D scatter plot 
fig_non_red <- plot_ly(scores_non_red,
               x = ~PC1, y = ~PC2, z = ~PC3,
               color = ~Treatment,
               colors = c(CON = "#E69F00", COLD = "#0072b2"),
               type = "scatter3d",
               mode = "markers",
               marker = list(size = 1, opacity = 0.8))

fig_non_red <- fig_non_red %>% layout(
  title = "Microglia Morphology PCA (PC1-PC3)",
  scene = list(
    xaxis = list(title = paste0("PC1 (", ve[1], "%)")),
    yaxis = list(title = paste0("PC2 (", ve[2], "%)")),
    zaxis = list(title = paste0("PC3 (", ve[3], "%)"))
  )
)
fig_non_red

# ------------------------------------------------------------------------------
# CONDUCTING K-MEANS CLUSTERING 

# I am going to keep PCs 1-4 for this analysis, as they represent the majority of the variance (erring on the cautious side by adding PC4)

# setting the seed to keep my results reproducible each time I run the code 
set.seed(123) # I need to do this because I will be taking random subsamples 

# determining the optimal number of clusters

# creating a df of the first 4 PC scores
static_microglia_pc1_4 <- as.data.frame(static_microglia_non_red_pca$x[, 1:4])
View(static_microglia_pc1_4)
# saving this dataframe as a csv file in my working directory so that I can have access to it and can upload it to GitHub
write_csv(static_microglia_pc1_4, "static_microglia_pc1_4.csv")

# first I am going to use the elbow method  
### here I am taking a random subsample of 10k cells from my dataset to run this on because my computer does not have enough memory to run on the whole dataset
static_microglia_subsample <- sample(nrow(static_microglia_pc1_4), 
                                     min(10000, nrow(static_microglia_pc1_4)), 
                                     replace = FALSE)
fviz_nbclust(static_microglia_pc1_4[static_microglia_subsample,], FUNcluster = kmeans, 
             method = "wss", k.max = 10, nstart = 25, iter.max = 200) +
             labs(subtitle = "Elbow Method")
# this method suggests that either k = 4 or 5 is optimal (this is where a slight plateau occurs)

# now I am going to use the silhouette method 
fviz_nbclust(static_microglia_pc1_4[static_microglia_subsample, ], kmeans, 
             method = "silhouette", k.max = 10, nstart = 25, iter.max = 200) +
             labs(subtitle = "Silhouette Method")
# this method suggests that k = 2 is optimal 

# these two methods likely suggest that fewer clusters are better because the points in my dataset were in one tightly packed cloud after PCA 
## this is because the morphologies in my dataset are very continuos, rather than discrete/dinstinct groups
### for this reason, I will test several k-values ranging from 2-6

# conducting k-means clustering for k = 2, 3, 4, 5, and 6: 

# setting k = 2
static_microglia_kmeans_2 <- kmeans(static_microglia_pc1_4, centers = 2, nstart = 25)
fviz_cluster(static_microglia_kmeans_2, data = static_microglia_pc1_4)
# creating new df with added cluster column 
static_microglia_non_red_k2 <- static_microglia_non_red
static_microglia_non_red_k2$Cluster <- factor(static_microglia_kmeans_2$cluster)
# plotting clusters on biplot of PC1 and PC2
ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k2$Cluster,
         #ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  coord_fixed()

# setting k = 3
static_microglia_kmeans_3 <- kmeans(static_microglia_pc1_4, centers = 3, nstart = 25)
fviz_cluster(static_microglia_kmeans_3, data = static_microglia_pc1_4)
# creating new df with added cluster column 
static_microglia_non_red_k3 <- static_microglia_non_red
static_microglia_non_red_k3$Cluster <- factor(static_microglia_kmeans_3$cluster)
# plotting clusters on biplot of PC1 and PC2
ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k3$Cluster,
         #ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2", '3' = "#d55e00")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2", '3' = "#d55e00")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  coord_fixed()

# setting k = 4

static_microglia_kmeans_4 <- kmeans(static_microglia_pc1_4, centers = 4, nstart = 25)

fviz_cluster(static_microglia_kmeans_4, data = static_microglia_pc1_4)
# creating new df with added cluster column 
static_microglia_non_red_k4 <- static_microglia_non_red
static_microglia_non_red_k4$Cluster <- factor(static_microglia_kmeans_4$cluster)
# plotting clusters on biplot of PC1 and PC2
ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k4$Cluster,
         #ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.8,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                                '3' = "#d55e00", '4' = "#f0e442")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                               '3' = "#d55e00", '4' = "#f0e442")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  coord_fixed()


# setting k = 5 
static_microglia_kmeans_5 <- kmeans(static_microglia_pc1_4, centers = 5, nstart = 25)
fviz_cluster(static_microglia_kmeans_5, data = static_microglia_pc1_4)
# creating new df with added cluster column 
static_microglia_non_red_k5 <- static_microglia_non_red
static_microglia_non_red_k5$Cluster <- factor(static_microglia_kmeans_5$cluster)
# plotting clusters on biplot of PC1 and PC2
ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k5$Cluster,
         #ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                                '3' = "#d55e00", '4' = "#f0e442", '5' = "#cc79a7")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                               '3' = "#d55e00", '4' = "#f0e442", '5' = "#cc79a7")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  coord_fixed()

# setting k = 6
static_microglia_kmeans_6 <- kmeans(static_microglia_pc1_4, centers = 6, nstart = 25)
fviz_cluster(static_microglia_kmeans_6, data = static_microglia_pc1_4)
# creating new df with added cluster column 
static_microglia_non_red_k6 <- static_microglia_non_red
static_microglia_non_red_k6$Cluster <- factor(static_microglia_kmeans_6$cluster)
# plotting clusters on biplot of PC1 and PC2
ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k6$Cluster,
         #ellipse = TRUE,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.4,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                                '3' = "#d55e00", '4' = "#f0e442", 
                                '5' = "#cc79a7", '6' = "darkslateblue")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                               '3' = "#d55e00", '4' = "#f0e442", 
                               '5' = "#cc79a7", '6' = "darkslateblue")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  coord_fixed()


# ------------------------------------------------------------------------------
# RUNNING SILHOUETTE TEST AND DUNN INDEX FOR K-MEANS CLUSTERS

# these tests will help me determine which k value is optimal 

# starting with the average silhouette width method 
## first I am creating a list of all the k-means products I have created 
all_kmeans <- list(k2 = static_microglia_kmeans_2, k3 = static_microglia_kmeans_3,
                k4 = static_microglia_kmeans_4, k5 = static_microglia_kmeans_5,
                k6 = static_microglia_kmeans_6)
# now I am going to calculate the average silhouette widths (ASW) for each k-value 
static_microglia_pc1_4_dist <- dist(static_microglia_pc1_4)   # distances between ALL cells
sil_avg <- sapply(all_kmeans, function(m) {
  silhouette_width <- silhouette(m$cluster, static_microglia_pc1_4_dist) # this calculates the AWS
  mean(silhouette_width[, "sil_width"])
})
round(sil_avg, 3)

##### NOTE: I've included this section of commented out code because I had a lot of issues dealing with a large dataset and having enough memory to do so
# this code here uses a subsample of the objects within all_kmeans (see below) to work around this, however it is not ideal because it does not use the entire dataset
# however, I wanted to include it as a backup option in case anyone references this script and needs another method that will use less memory to run
#sil_avg <- sapply(all_kmeans, function(m) {
  # sample 3000 cells (without replacement) from each cluster for each object in all_kmeans
  # I need to use a subsample because my dataset is too large to run the analysis on all of my cells  
#  cluster_subsample <- unlist(lapply(split(seq_along(m$cluster), m$cluster),
#                                     function(i) i[sample.int(length(i), min(5000, length(i)))]))
#  d <- dist(static_microglia_pc1_4[cluster_subsample, ])
#  s <- silhouette(m$cluster[cluster_subsample], d)
#  mean(s[, "sil_width"])
#})
#round(sil_avg, 3)

# now I will plot these values as I have done before
sil_df <- data.frame(k = 2:6, sil = as.numeric(sil_avg))
best_k <- sil_df$k[which.max(sil_df$sil)] # adds line at the optimal k-value 
# using ggplot to recreate the style of silhouette plots in fviz_nbclust for the above analysis 
ggplot(sil_df, aes(x = k, y = sil, group = 1)) +
  geom_line(color = "steelblue") +
  geom_point(color = "steelblue", size = 2) +
  geom_vline(xintercept = best_k, linetype = "dashed", color = "steelblue") +
  scale_x_continuous(breaks = sil_df$k) +
  labs(title = "Optimal number of clusters (method = \"silhouette\")",
       subtitle = "Silhouette Method",
       x = "Number of clusters k",
       y = "Average silhouette width") +
  theme_classic()
# k = 2 has the highest value, which means 2 clusters are the most optimal. ASW decreases as k-value increases 

# the second method I will use is to calculate the Dunn index
## the Dunn index assesses how compact and well-separated clusters are in cluster analysis
### at first I tried to use the clValid Dunn function, but this took too much memory, so I had an LLM write a faster function for me that uses the same math
fast_dunn <- function(x, cl_list, chunk = 500) {
  x <- as.matrix(x)
  sq <- rowSums(x^2)
  within_max  <- rep(0, length(cl_list))
  between_min <- rep(Inf, length(cl_list))
  for (s in seq(1, nrow(x), by = chunk)) {
    rows <- s:min(s + chunk - 1, nrow(x))
    # distances from this chunk of cells to ALL cells
    dmat <- sqrt(pmax(outer(sq[rows], sq, "+") - 2 * x[rows, , drop = FALSE] %*% t(x), 0))
    for (j in seq_along(cl_list)) {
      cl <- cl_list[[j]]
      same <- outer(cl[rows], cl, "==")
      within_max[j]  <- max(within_max[j],  max(dmat[same]))
      between_min[j] <- min(between_min[j], min(dmat[!same]))}}
  setNames(between_min / within_max, names(cl_list))}
# printing out Dunn index values 
km_cl_list <- lapply(all_kmeans, function(m) m$cluster)
round(fast_dunn(static_microglia_pc1_4, km_cl_list), 4)
# these values are VERY small, which is to because the minimum distance between clusters is very small 
## I can still interpret them, but the differences between should be taken with a grain of salt, since they are also very slight/small
### the Dunn index suggests that k = 4 is optimal, followed by k = 2 

# these two analyses point towards either k = 2 or k = 4 as being the optimal number of clusters
## for that reason, I am going to create heatmaps for clustering with both k-values and see which morphological features contribute to each cluster group 
### this will allow me to determine which number of clusters is the most biologically relevant 

# starting with k = 2 k-means clusters 
## creating a new df that has the numeric columns removed 
static_microglia_non_red_k2_num_cols <- static_microglia_non_red_k2[sapply(static_microglia_non_red_k2, is.numeric)]
# averaging the values for each variable from each cluster (note: I am taking the means of the SCALED values)
## this step divides each clusters and takes the mean value of each variable for that specific cluster 
static_microglia_cluster_means2 <- aggregate(static_microglia_non_red_k2_num_cols,
                                            by = list(Cluster = static_microglia_non_red_k2$Cluster),
                                            FUN = mean)
static_microglia_cluster_means2[-1] <- round(static_microglia_cluster_means2[-1], 2)
# printing a table with the mean values for each variable from each cluster
static_microglia_cluster_means2
# since the values were z-standardized, each value is in standard deviation units relative to all cells
## if the value is positive, it is above average, negative is below average, 0 = exactly average 
# visualizing this as a heatmap for convenience 
pheatmap(t(static_microglia_cluster_means2[, -1]), labels_col = static_microglia_cluster_means2$Cluster,
         cluster_cols = FALSE, scale = "none")
# using k-means clustering with k = 2, each cluster represents: 
## cluster 1: high area and perimeter, many branches, low circularity, high max branch length -> more branched/ramified, larger cells
## cluster 2: low area and perimeter, high circularity, high hull pixels -> ameboid cells 
### this clustering approach is not very biologically relevant because it leaves out more rod-like (long and skinny) cells that are present in the data (we can see them in the IHC images)

# moving on to k = 4 k-means clusters 
## creating a new df that has the numeric columns removed 
static_microglia_non_red_k4_num_cols <- static_microglia_non_red_k4[sapply(static_microglia_non_red_k4, is.numeric)]
# averaging the values for each variable from each cluster (note: I am taking the means of the SCALED values)
## this step divides each clusters and takes the mean value of each variable for that specific cluster 
static_microglia_cluster_means4 <- aggregate(static_microglia_non_red_k4_num_cols,
                                            by = list(Cluster = static_microglia_non_red_k4$Cluster),
                                            FUN = mean)
static_microglia_cluster_means4[-1] <- round(static_microglia_cluster_means4[-1], 2)
# printing a table with the mean values for each variable from each cluster
static_microglia_cluster_means4
# since the values were z-standardized, each value is in standard deviation units relative to all cells
## if the value is positive, it is above average, negative is below average, 0 = exactly average 
# visualizing this as a heatmap for convenience 
pheatmap(t(static_microglia_cluster_means4[, -1]), labels_col = static_microglia_cluster_means4$Cluster,
         cluster_cols = FALSE, scale = "none")
# using k-means clustering with k = 4, each cluster represents: 
## cluster 1: highest circularity, low area and perimeter, few branches -> ameboid 
## cluster 2: second lowest circularity, high area and perimeter, many branches, many foreground pixels -> ramified
## cluster 3: lowest circularity, low area, average perimeter, high max and mean branch length -> rod-like 
## cluster 4: average circularity, perimeter and area, low mean branch length, average number of branches -> somewhat ramified/transitional ramified (multiple short branches)
### this clustering approach is much more biologically relevant as it captures known morphological states of fetal microglia

# now I am going to run statistical tests on k-means clustering (k = 4) to ensure that clusters are distinct from one another 
## I will examine how similar each cluster is based on different variables 
### I will choose variables that have large loadings and correlate with a certain cluster 

# calculating the pca loadings to have an empirical measure when choosing variables 
pca_loadings <- static_microglia_non_red_pca$rotation %*% diag(static_microglia_non_red_pca$sdev)
pca_loadings

## testing variable: FOREGROUND PIXELS - large loading magnitude, aligns with cluster 1
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Foreground.pixels ~ Cluster, data = static_microglia_non_red_k4)
# results: chi-squared = 21143, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_k4$Foreground.pixels, 
                     static_microglia_non_red_k4$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in foreground pixels 

## testing variable: MAX/MIN RATIO OF HULL AXES (measure of cell shape - circularity/length) - large loading magnitude, aligns with cluster 2
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Max.min.hull.radius  ~ Cluster, data = static_microglia_non_red_k4)
# results: chi-squared = 14137, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_k4$Max.min.hull.radius, 
                     static_microglia_non_red_k4$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in cell max/min hull radius (measure of cell shape - circularity/length)

## testing variable: CIRCULARITY - large loading magnitude, aligns with cluster 3
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Circularity ~ Cluster, data = static_microglia_non_red_k4)
# results: chi-squared = 15824, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_k4$Circularity, 
                     static_microglia_non_red_k4$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in cell circularity

# after using these statistical methods, I can be more certain that the clusters created by k-means clustering with k = 4 are separate and distinct based on certain key morphological features


# lastly, since I am happy with k-means (k=4) clustering, I am going to create my final plots that I will use to display my data and save them
# plotting k-means clusters (k = 4) on biplot of PC1 and PC2
PCA_biplot_kmeans_k4_plot <- ggbiplot(static_microglia_non_red_pca,
         groups = static_microglia_non_red_k4$Cluster,
         var.axes = TRUE,
         varname.size = 2,
         varname.adjust = 2,
         alpha = 0.8,
         repel = TRUE, 
         vector.args = list(linewidth = 0.3)) +
  scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                                '3' = "#d55e00", '4' = "#f0e442")) +
  scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2",  
                               '3' = "#d55e00", '4' = "#f0e442")) +
  guides(shape = "none") +
  theme_minimal() +
  labs(title = "Biplot of PC1 and PC2",
       color = "Cluster", fill = "Cluster") +
  theme(plot.title   = element_text(size = 22),
        axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 16),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16)) +
  guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
  coord_fixed()
PCA_biplot_kmeans_k4_plot
# saving plot as PDF 
ggsave("PCA_biplot_kmeans_k4_plot.pdf", plot = PCA_biplot_kmeans_k4_plot, width = 7, height = 9)

# now I want to plot the points alone, without the arrows for better visualization
scores_df_kmeans <- data.frame(PC1 = static_microglia_non_red_pca$x[, 1] / static_microglia_non_red_pca$sdev[1],
                        PC2 = static_microglia_non_red_pca$x[, 2] / static_microglia_non_red_pca$sdev[2],
                        Cluster = factor(static_microglia_non_red_k4$Cluster))
# darker shade of each cluster color for ellipses 
dark_cols <- c('1' = "#006b4f",   # dark green
               '2' = "#004c7a",   # dark blue
               '3' = "#8f3f00",   # dark orange
               '4' = "#A69A00")   # dark yellow
# making the biplot
PCA_biplot_kmeans_k4_points_plot <- ggbiplot(static_microglia_non_red_pca,
                                             groups = static_microglia_non_red_k4$Cluster,
                                             ellipse = FALSE,       # turn off the built-in (faint) ellipses
                                             var.axes = FALSE,
                                             alpha = 0.8) +
                                            scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",
                                                                          '3' = "#d55e00", '4' = "#f0e442")) +
                                            guides(shape = "none") +
                                            theme_minimal() +
                                            labs(title = "PCA biplot with K-means clusters (k=4)", color = "Cluster") +
                                            theme(plot.title   = element_text(size = 22),
                                                  axis.title   = element_text(size = 18),
                                                  axis.text    = element_text(size = 16),
                                                  legend.title = element_text(size = 18),
                                                  legend.text  = element_text(size = 16)) +
                                            guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                                            coord_fixed()
# creating a loop to add ellipses in a different colour 
for (k in names(dark_cols)) {
  PCA_biplot_kmeans_k4_points_plot <- PCA_biplot_kmeans_k4_points_plot +
    stat_ellipse(data = scores_df_kmeans[scores_df_kmeans$Cluster == k, ],
                 aes(x = PC1, y = PC2),
                 type = "norm",          # ordinary covariance, like ggbiplot
                 level = 0.68,
                 color = dark_cols[k], linewidth = 1.5,
                 inherit.aes = FALSE)}
PCA_biplot_kmeans_k4_points_plot
# saving plot as PDF
ggsave("PCA_biplot_kmeans_k4_points_plot.pdf", plot = PCA_biplot_kmeans_k4_points_plot, width = 7, height = 9)

# lastly I want to make a plot of the loadings (arrows) alone 
PCA_biplot_loadings_plot <- fviz_pca_var(static_microglia_non_red_pca,
                                                   col.var = "black",
                                                   repel = TRUE,
                                                   labelsize = 3) +
  labs(title = "Static microglia PCA variable loadings", 
       x = paste0("standardized PC1 (49.4%)"),
       y = paste0("standardized PC2 (24.3%)")) +
  theme_minimal() + 
  coord_fixed()
PCA_biplot_loadings_plot
# saving plot as PDF
ggsave("PCA_biplot_loadings_plot.pdf", plot = PCA_biplot_loadings_plot, width = 7, height = 9)
# this plot is too complicated to read, so I am going to save it as an svg file without the names and edit it in inkscape to make the labels grouped/concise

# creating new plot without names  
PCA_biplot_loadings_no_names_plot <- fviz_pca_var(static_microglia_non_red_pca,
                                                            col.var = "black",
                                                            repel = TRUE,
                                                            label = "none",
                                                            labelsize = 3) +
  labs(title = "Static microglia PCA variable loadings", 
       x = paste0("standardized PC1 (49.4%)"),
       y = paste0("standardized PC2 (24.3%)")) +
  theme_minimal() + 
  theme(plot.title   = element_text(size = 22),
        axis.title   = element_text(size = 18),
        axis.text    = element_text(size = 16),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16)) +
  coord_fixed()
PCA_biplot_loadings_no_names_plot
# saving plot as PDF
ggsave("PCA_biplot_loadings_no_names_plot.pdf", plot = PCA_biplot_loadings_no_names_plot, width = 7, height = 9)
# saving as an .svg file 
ggsave("PCA_biplot_loadings_no_names_plot.svg", plot = PCA_biplot_loadings_no_names_plot, width = 7, height = 9)

# saving my first 4 PCs as a dataframe with K-means clusters (k=4), which can be used to generate synthetic data later in this pipeline
out <- data.frame(static_microglia_pc1_4,
                  Cluster = static_microglia_non_red_k4$Cluster)
write.csv(out, "pc1_4_with_kmeans_clusters.csv", row.names = FALSE)
                     
# ------------------------------------------------------------------------------
# CONDUCTING WARDD2 CLUSTERING 

# since the k-means algorithm is best-suited for round, spherical clusters and my data is very compact and groups aren't spread out, I wanted to attempt another method 
## my data are very spread out because they are from embryonic samples, where microglial morphologies are less distinct and more continuous between subtypes

# wardD2 is a hierarchical clustering method suggested by Margo that works well with data that is tightly packed together 
## website that I referenced (URL): https://rstudio-pubs-static.s3.amazonaws.com/599072_93cf94954aa64fc7a4b99ca524e5371c.html#Hierarchical_clustering

# I am going to be using wardD2 clustering from the fastcluster package, which will allow me to run the whole dataset on my computer 
static_microglia_pc1_4_wardd2 <- hclust.vector(as.matrix(static_microglia_pc1_4), method = "ward") #in this package, the method ward = wardD2 

# creating a dendrogram to represent the clustering data
plot(static_microglia_pc1_4_wardd2, cex = 0.4, labels = FALSE)

# now I need to determine the optimal number of clusters from wardD2 clustering 
## I will first use the 'vertical distance method'
### in this method, you identify the longest vertical line that isn't intersected by horizontal lines and the number of vertical lines parallel to it is the number of clusters 
#### this method is typically done qualitatively (by looking at the dendrogram)
##### from this method, I can identify k = 2 and k = 4 as the optimal number of clusters

# now I am going to conduct average silhouette width analysis 
## creating a list of wardD2 clustering outputs for k-values from 2-6 
k_values2_6 <- 2:6
ward_list <- lapply(k_values2_6, function(k) cutree(static_microglia_pc1_4_wardd2, k = k))
names(ward_list) <- paste0("k", k_values2_6)
# using the silhouette function to run analysis 
sil_avg_wardD2 <- sapply(ward_list, function(cl) mean(silhouette(cl, static_microglia_pc1_4_dist)[, "sil_width"]))
round(sil_avg, 3)
# plotting average silhouette width for wardD2 clustering 
sil_df_wardD2 <- data.frame(k = 2:6, sil = as.numeric(sil_avg_wardD2))
best_k_wardD2 <- sil_df_wardD2$k[which.max(sil_df_wardD2$sil)] # adds line at the optimal k-value 
# using ggplot to recreate the style of silhouette plots in fviz_nbclust for the above analysis 
ggplot(sil_df_wardD2, aes(x = k, y = sil, group = 1)) +
  geom_line(color = "steelblue") +
  geom_point(color = "steelblue", size = 2) +
  geom_vline(xintercept = best_k_wardD2, linetype = "dashed", color = "steelblue") +
  scale_x_continuous(breaks = sil_df_wardD2$k) +
  labs(title = "Optimal number of clusters (method = \"silhouette\")",
       subtitle = "Silhouette Method",
       x = "Number of clusters k",
       y = "Average silhouette width") +
  theme_classic()
# based on this analysis, k = 2 is the optimal number of clusters, followed by k = 3
## however, these values are very low and close together (within 0.07 of each other), so it is difficult to tell which k-value is ideal

# I will also calculate the Dunn index for each number of wardD2 clusters 
## here I am using the function created when calculating Dunn index for K-means clustering, but subbing in the wardD2 data
ward_dunn <- fast_dunn(static_microglia_pc1_4, ward_list)
round(ward_dunn, 4)
# this analysis suggests that k = 2, 3 and 4 are all equivalent numbers of clusters

# after conducting the above analyses, I can conclude that k = 2 and k = 4 are the best k-values (because they are both highlighted in the silhouette and Dunn index calculation)
## k = 2 is optimal, however, it likely has less biological relevance than k = 4 
### to determine which is more relevant in terms of morphological features from my dataset, I am going to create heatmaps for clustering with both k-values and see which features contribute to them

# starting with wardD2 clustering with k = 2 
static_microglia_non_red_ward_k2 <- static_microglia_non_red
static_microglia_non_red_ward_k2$Cluster <- factor(cutree(static_microglia_pc1_4_wardd2, k = 2))
# parsing out the numeric columns (Cluster is a factor, so it is left out)
static_microglia_non_red_ward_k2_num_cols <- static_microglia_non_red_ward_k2[sapply(static_microglia_non_red_ward_k2, is.numeric)]
# averaging the (scaled) values of each variable within each cluster
static_microglia_ward_cluster_means_k2 <- aggregate(static_microglia_non_red_ward_k2_num_cols,
                                                 by = list(Cluster = static_microglia_non_red_ward_k2$Cluster),
                                                 FUN = mean)
static_microglia_ward_cluster_means_k2[-1] <- round(static_microglia_ward_cluster_means_k2[-1], 2)
static_microglia_ward_cluster_means_k2
# creating my heatmap (function from pheatmap package)
pheatmap(t(static_microglia_ward_cluster_means_k2[, -1]),
         labels_col = static_microglia_ward_cluster_means_k2$Cluster,
         cluster_cols = FALSE, scale = "none")
# for k = 2 wardD2 clustering: 
## cluster 1 cells have a larger area and perimeter, more branches, low circularity, and relatively low max branch length
## cluster 2 cells have a smaller area and perimeter, fewer branches, a smaller radius, low circularity, low max branch length
### even though this k = 2 is the better cluster number via empirical methods, it makes less sense when looking at the implicated features 
#### cluster 1 cells have low area and less branches that cluster 2, this likely puts cells that are more ameboid and rod-like in the same cluster (1)

# moving on to wardD2 clustering with k = 4
## making a copy of the df and adding the Ward cluster column 
static_microglia_non_red_ward_k4 <- static_microglia_non_red
static_microglia_non_red_ward_k4$Cluster <- factor(cutree(static_microglia_pc1_4_wardd2, k = 4))
# parsing out the numeric columns 
static_microglia_non_red_ward_k4_num_cols <- static_microglia_non_red_ward_k4[sapply(static_microglia_non_red_ward_k4, is.numeric)]
# averaging the (scaled) values of each variable within each cluster
static_microglia_ward_cluster_means_k4 <- aggregate(static_microglia_non_red_ward_k4_num_cols,
                                                 by = list(Cluster = static_microglia_non_red_ward_k4$Cluster),
                                                 FUN = mean)
static_microglia_ward_cluster_means_k4[-1] <- round(static_microglia_ward_cluster_means_k4[-1], 2)
static_microglia_ward_cluster_means_k4
# creating the heatmap
pheatmap(t(static_microglia_ward_cluster_means_k4[, -1]),
         labels_col = static_microglia_ward_cluster_means_k4$Cluster,
         cluster_cols = FALSE, scale = "none")
# based on the results of wardD2 clustering with k = 4, the following morphological groups emerge: 
## cluster 1: average area, perimeter, number of branches, and circularity, low hull radius -> intermediate, somewhat ramified
## cluster 2: small area, perimeter, few branches, highest circularity (of the 4), many hull pixels, low max branch length -> ameboid cells
## cluster 3: high ratio of hull axes and hull radius, low circularity and hull pixels -> rod-like cells
## cluster 4: large area, perimeter, many branches, low circularity, low mean branch length -> ramified cells 

# k = 4 for wardD2 clustering makes much more sense (biologically) than k = 2, as it fully encompasses the known morphological subgroups of fetal microglia 

# since the ordering for my k-means and wardD2 clustering differs slightly, I am going to re-order the wardD2 clusters to (roughly) match the k-means clusters 
## old wardD2 number -> new number (matching the K-means numbering)
ward_to_km <- c("1" = 4, "2" = 1, "3" = 3, "4" = 2)
# making a copy of my df so the original labels stay untouched
static_microglia_non_red_ward_k4_matched <- static_microglia_non_red_ward_k4
static_microglia_non_red_ward_k4_matched$Cluster <- factor(
  unname(ward_to_km[as.character(static_microglia_non_red_ward_k4$Cluster)]),
  levels = 1:4)
# check: each old cluster should map to exactly one new cluster
table(Old = static_microglia_non_red_ward_k4$Cluster,
      New = static_microglia_non_red_ward_k4_matched$Cluster)
# it worked!


# plotting wardD2 clusters (k = 4) on biplot of PC1 and PC2
PCA_biplot_wardd2_k4_plot <- ggbiplot(static_microglia_non_red_pca,
                                     groups = static_microglia_non_red_ward_k4_matched$Cluster,
                                     #ellipse = TRUE,
                                     var.axes = TRUE,
                                     varname.size = 2,
                                     varname.adjust = 2,
                                     alpha = 0.8,
                                     repel = TRUE, 
                                     vector.args = list(linewidth = 0.3)) +
                              scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2", 
                                                            '3' = "#d55e00", '4' = "#f0e442")) +
                              scale_fill_manual(values = c('1' = "#009e73", '2' = "#0072b2", 
                                                           '3' = "#d55e00", '4' = "#f0e442")) +
                              guides(shape = "none") +
                              theme_minimal() +
                              labs(title = "Biplot of PC1 and PC2",
                                   color = "Cluster", fill = "Cluster") +
                              theme(plot.title   = element_text(size = 22),
                                    axis.title   = element_text(size = 18),
                                    axis.text    = element_text(size = 16),
                                    legend.title = element_text(size = 18),
                                    legend.text  = element_text(size = 16)) +
                              guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                              coord_fixed()
PCA_biplot_wardd2_k4_plot
# saving plot as PDF 
ggsave("PCA_biplot_wardd2_k4_plot.pdf", plot = PCA_biplot_wardd2_k4_plot, width = 7, height = 9)

# now I want to plot the points alone, without the arrows
scores_df <- data.frame(PC1 = static_microglia_non_red_pca$x[, 1] / static_microglia_non_red_pca$sdev[1],
                        PC2 = static_microglia_non_red_pca$x[, 2] / static_microglia_non_red_pca$sdev[2],
                        Cluster = factor(static_microglia_non_red_ward_k4_matched$Cluster))
# darker shade of each cluster color for ellipses 
dark_cols <- c('1' = "#006b4f",   # dark green
               '2' = "#004c7a",   # dark blue
               '3' = "#8f3f00",   # dark orange
               '4' = "#A69A00")   # dark yellow
# making the biplot
PCA_biplot_wardd2_k4_points_plot <- ggbiplot(static_microglia_non_red_pca,
                                             groups = static_microglia_non_red_ward_k4_matched$Cluster,
                                             ellipse = FALSE,       # turn off the built-in (faint) ellipses
                                             var.axes = FALSE,
                                             alpha = 0.8) +
                                             scale_color_manual(values = c('1' = "#009e73", '2' = "#0072b2",
                                                                            '3' = "#d55e00", '4' = "#f0e442")) +
                                             guides(shape = "none") +
                                             theme_minimal() +
                                             labs(title = "PCA biplot with WardD2 clusters (k=4)", color = "Cluster") +
                                             theme(plot.title   = element_text(size = 22),
                                                    axis.title   = element_text(size = 18),
                                                    axis.text    = element_text(size = 16),
                                                    legend.title = element_text(size = 18),
                                                    legend.text  = element_text(size = 16)) +
                                             guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                                             coord_fixed()
# creating a loop to add ellipses in a different colour 
for (k in names(dark_cols)) {
  PCA_biplot_wardd2_k4_points_plot <- PCA_biplot_wardd2_k4_points_plot +
    stat_ellipse(data = scores_df[scores_df$Cluster == k, ],
                 aes(x = PC1, y = PC2),
                 type = "norm",          # ordinary covariance, like ggbiplot
                 level = 0.68,
                 color = dark_cols[k], linewidth = 1.5,
                 inherit.aes = FALSE)}
PCA_biplot_wardd2_k4_points_plot
# saving plot as PDF
ggsave("PCA_biplot_wardd2_k4_points_plot.pdf", plot = PCA_biplot_wardd2_k4_points_plot, width = 7, height = 9)
# I will visualize these plots beside the loadings plots I made for PCA (called: PCA_biplot_loadings_plot and PCA_biplot_loadings_no_names_plot)

# now I will perform statistical tests to evaluate the differences between clusters
## I will examine how similar each cluster is based on different variables 

# calculating the pca loadings to have an empirical measure when choosing variables 
pca_loadings <- static_microglia_non_red_pca$rotation %*% diag(static_microglia_non_red_pca$sdev)
pca_loadings

## testing variable: HULL PIXELS - large loading magnitude, aligns with cluster 2
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Hull.pixels ~ Cluster, data = static_microglia_non_red_ward_k4_matched)
# results: chi-squared = 15099, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_ward_k4_matched$Hull.pixels, 
                     static_microglia_non_red_ward_k4_matched$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in hull pixels

## testing variable: MAX/MIN RATIO OF HULL AXES (measure of cell shape - circularity/length) - large loading magnitude, aligns with cluster 3
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Max.min.hull.radius  ~ Cluster, data = static_microglia_non_red_ward_k4_matched)
# results: chi-squared = 7866.3, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_ward_k4_matched$Max.min.hull.radius, 
                     static_microglia_non_red_ward_k4_matched$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in cell max/min hull radius (measure of cell shape - circularity/length)

## testing variable: FOREGROUND PIXELS - large loading magnitude, aligns with cluster 4
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Foreground.pixels ~ Cluster, data = static_microglia_non_red_ward_k4_matched)
# results: chi-squared = 18694, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_ward_k4_matched$Foreground.pixels, 
                     static_microglia_non_red_ward_k4_matched$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in foreground pixels

## testing variable: CIRCULARITY - large loading magnitude, aligns with cluster 1 AND 2 (on the border of the two clusters)
### I had to use this loading for comparison because there is no loading that directly aligns with cluster 1 and this one is the best option
# I am using kruskall wallis, which is the non-parametric version of anova
kruskal.test(Circularity ~ Cluster, data = static_microglia_non_red_ward_k4_matched)
# results: chi-squared = 9650.4, df = 3, p-value < 2.2e-16
# indicates that there is a significant difference between clusters, so I will follow up with a post-hoc test 
# post-hoc test: wilcox/mann-whitney u-test 
pairwise.wilcox.test(static_microglia_non_red_ward_k4_matched$Circularity, 
                     static_microglia_non_red_ward_k4_matched$Cluster, 
                     p.adjust.method = "BH") # Bonferroni correction for multiple testing
# results: p<2e-16 for each comparison of two clusters 
# indicates that each cluster has significant differences in hull pixels

# after using these statistical methods, I can be more certain that the clusters created by wardD2 clustering with k = 4 are separate and distinct based on certain key morphological features


# ------------------------------------------------------------------------------
# UMAP DIMENSIONALITY REDUCTION

# UMAP (uniform manifold approximation and projection) is another method of dimensionality reduction that I will use to visualize and interpret my data
## to familiarize myself with umap functions in R, I referenced this helpful website: https://www.datanovia.com/learn/machine-learning/dimension-reduction/umap

# I will be using the umap function from the uwot package 
umap_embedding <- umap(static_microglia_pc1_4, n_neighbors = 30, 
                       min_dist = 0.1, n_components = 2)

#####umap_embedding <- umap(static_microglia_non_red[,-c(1:7)], n_neighbors = 50, min_dist = 0.1, n_components = 2)
# storing the UMAP components in a dataframe along with categorical variables (sex and treatment)
umap_df <- data.frame(
  UMAP1   = umap_embedding[, 1],
  UMAP2   = umap_embedding[, 2],
  Sex = static_microglia_non_red$Sex, # adding Sex from original dataset
  Treatment = static_microglia_non_red$Treatment) # adding Treatment from original dataset
head(umap_df)


# visualizing UMAP data using ggplot 
## colouring points by treatment  
UMAP_treatment_plot <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Treatment)) +
                              geom_point(alpha = 1, size = 1) +
                              scale_color_manual(values = c(CON = "#E69F00", COLD = "#0072b2")) +
                              theme_minimal() +
                              theme(plot.title   = element_text(size = 22),
                                    axis.title   = element_text(size = 18),
                                    axis.text    = element_text(size = 16),
                                    legend.title = element_text(size = 18),
                                    legend.text  = element_text(size = 16)) +
                              labs(title = "UMAP projection with cold stress treatment overlay") + 
                              guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                              coord_fixed()
UMAP_treatment_plot
# saving as PDF 
ggsave("UMAP_treatment_plot.pdf", plot = UMAP_treatment_plot, width = 11, height = 8)


## colouring points by sex  
UMAP_sex_plot <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Sex)) +
                        geom_point(alpha = 1, size = 1) +
                        scale_color_manual(values = c(F = "#cc79a7", M = "cornflowerblue")) +
                        theme_minimal() +
                        theme(plot.title   = element_text(size = 22),
                              axis.title   = element_text(size = 18),
                              axis.text    = element_text(size = 16),
                              legend.title = element_text(size = 18),
                              legend.text  = element_text(size = 16)) +
                        labs(title = "UMAP projection with sex overlay")+
                        guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                        coord_fixed()

UMAP_sex_plot
# saving as PDF 
ggsave("UMAP_sex_plot.pdf", plot = UMAP_sex_plot, width = 11, height = 8)
# UMAP dimensionality reduction produces a much different spread of my data than PCA did (discrete clusters of points)
## however, no obvious patterns/cluster differences emerge when overlaying plots with treatment or sex variables

# now I am going to overlay the k-means and wardD2 clusters on the UMAP plot 
## before doing that, I am going to re-work the datasets to replace the cluster numbers with their corresponding categorical names
cluster_names <- c("ameboid", "ramified", "rod-like", "intermediate")   # order = clusters 1, 2, 3, 4
# K-means
static_microglia_non_red_k4_names <- static_microglia_non_red_k4
static_microglia_non_red_k4_names$Morphology <- factor(
  static_microglia_non_red_k4_names$Cluster,
  levels = 1:4, labels = cluster_names)
View(static_microglia_non_red_k4_names)
# wardD2 
static_microglia_non_red_ward_k4_matched_names <- static_microglia_non_red_ward_k4_matched
static_microglia_non_red_ward_k4_matched_names$Morphology <- factor(
  static_microglia_non_red_ward_k4_matched_names$Cluster,
  levels = 1:4, labels = cluster_names)
View(static_microglia_non_red_ward_k4_matched_names)

# plotting with cluster overlay from k-means k = 4
## creating new df with cluster column 
umap_df_kmeans_k4 <- data.frame(
  UMAP1   = umap_embedding[, 1],
  UMAP2   = umap_embedding[, 2],
  Sex = static_microglia_non_red$Sex, 
  Treatment = static_microglia_non_red$Treatment,
  Morphology = static_microglia_non_red_k4_names$Morphology)
## plotting UMAP with clusters overlaid
UMAP_kmeans4_plot <- ggplot(umap_df_kmeans_k4, aes(x = UMAP1, y = UMAP2, color = Morphology)) +
                     geom_point(alpha = 1, size = 1) +
                     scale_color_manual(values = c('ameboid' = "#009e73", 'ramified' = "#0072b2", 
                                                   'rod-like' = "#d55e00", 'intermediate' = "#f0e442")) +
                     theme_minimal() +
                     labs(title = "UMAP projection with K-means clusters (k=4)")+
                     theme(plot.title   = element_text(size = 22),
                            axis.title   = element_text(size = 18),
                            axis.text    = element_text(size = 16),
                            legend.title = element_text(size = 18),
                            legend.text  = element_text(size = 16)) +
                     guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                     coord_fixed()
UMAP_kmeans4_plot
# saving plot as PDF 
ggsave("UMAP_kmeans4_plot.pdf", plot = UMAP_kmeans4_plot, width = 11, height = 8)

# plotting with cluster overlay from wardD2 k = 4 
## creating new df with cluster column 
umap_df_wardD2_k4 <- data.frame(
  UMAP1   = umap_embedding[, 1],
  UMAP2   = umap_embedding[, 2],
  Sex = static_microglia_non_red$Sex, 
  Treatment = static_microglia_non_red$Treatment,
  Morphology = static_microglia_non_red_ward_k4_matched_names$Morphology)
## plotting UMAP with clusters overlaid
UMAP_wardd2_k4_plot <- ggplot(umap_df_wardD2_k4, aes(x = UMAP1, y = UMAP2, color = Morphology)) +
                       geom_point(alpha = 1, size = 1) +
                       scale_color_manual(values = c('ameboid' = "#009e73", 'ramified' = "#0072b2", 
                                                     'rod-like' = "#d55e00", 'intermediate' = "#f0e442")) +
                       theme_minimal() +
                       labs(title = "UMAP projection with WardD2 clusters (k=4)") +
                       theme(plot.title   = element_text(size = 22),
                            axis.title   = element_text(size = 18),
                            axis.text    = element_text(size = 16),
                            legend.title = element_text(size = 18),
                            legend.text  = element_text(size = 16)) +
                        guides(color = guide_legend(override.aes = list(size = 6, alpha = 1))) +
                        coord_fixed()
UMAP_wardd2_k4_plot
# saving plot as PDF 
ggsave("UMAP_wardd2_k4_plot.pdf", plot = UMAP_wardd2_k4_plot, width = 11, height = 8)

# looking to see what variables are representing more highly on different regions of the UMAP plot
morph_data <- static_microglia_non_red[, -c(1:7)]  # numeric variables only 
s <- sample(nrow(morph_data), 10000)               # doing a subsample because it keeps the plotting fast
# I am going to create plots of each variable overlaid on a separate UMAP plot 
plot_df <- data.frame(UMAP1 = umap_embedding[s, 1],
                      UMAP2 = umap_embedding[s, 2],
                      morph_data[s, ], check.names = FALSE)
plot_long <- pivot_longer(plot_df, cols = -c(UMAP1, UMAP2),
                          names_to = "Variable", values_to = "Value")
# plotting with ggplot 
UMAP_variable_spread_plot <- ggplot(plot_long, aes(UMAP1, UMAP2, color = Value)) +
                                    geom_point(size = 0.2) +
                                    scale_color_viridis_c(limits = c(-2, 2), 
                                                          oob = scales::squish) +
                                    facet_wrap(~Variable) +
                                    theme_minimal() + 
                                    theme(plot.title   = element_text(size = 22),
                                          axis.title   = element_text(size = 16),
                                          legend.title = element_text(size = 16),
                                          strip.text   = element_text(size = 16))
UMAP_variable_spread_plot
# in summary: 
## variables including area, perimeter and branches are high on the right side of the plot 
## circularity is high on the lower left side 
## max and mean branch length are high on the top left 'tail'
# saving plot as PDF 
ggsave("UMAP_variable_spread_plot.pdf", plot = UMAP_variable_spread_plot, width = 11, height = 7)

# creating a 3D umap to visualize my data in 3 dimensions
umap_embedding_3D <- umap(static_microglia_pc1_4, n_neighbors = 30, min_dist = 0.1, n_components = 3)

umap_df_kmeans_k4_3D <- data.frame(UMAP1   = umap_embedding_3D[, 1],
                                   UMAP2   = umap_embedding_3D[, 2],
                                   UMAP3   = umap_embedding_3D[, 3],
                                   Sex = static_microglia_non_red$Sex, 
                                   Treatment = static_microglia_non_red$Treatment,
                                   Morphology = static_microglia_non_red_k4_names$Morphology)

# creating the 3D scatter plot 
umap_3D_kmeans <- plot_ly(umap_df_kmeans_k4_3D,
               x = ~UMAP1, y = ~UMAP2, z = ~UMAP3,
               color = ~Morphology,
               colors =(values = c('ameboid' = "#009e73", 'ramified' = "#0072b2", 
                                   'rod-like' = "#d55e00", 'intermediate' = "#f0e442")),
               type = "scatter3d",
               mode = "markers",
               marker = list(size = 1, opacity = 0.8))

umap_3D_kmeans


# ------------------------------------------------------------------------------








