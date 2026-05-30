## Open the packages we want ##

library(corrgram)
library(HDclassif)
library(cluster)
library(mclust)
library(nnet)
library(class)
library(tree)

# Opening the data and checking if they have opened correctly 
data <- read.csv(file.choose())
head(data)

any(is.na(data)) # No missing values
any(duplicated(data)) # No duplicated values
dim(data) 
summary(data)
str(data) 

# Convert characters to factors 
data$region <- factor(data$region)
data$climate_zone <- factor(data$climate_zone)
data$industrial_type <- factor(data$industrial_type)
data$traffic_level <- factor(data$traffic_level)

# Also check for "weird" obs. in our data. e.g. 
# PM2.5, PM10, NO2, SO2, CO, O3 correspond to air concentrations
# so they can not have negative values.
data11 <- data[,1:14]
for(i in names(data11)){
negatives <- sum(data11[[i]]<0)
print(paste(i,":",negatives))
}

# We have 8 negative values in so2 and 9 in pop. density 
# so we remove them.
data <- data[data$population_density >= 0,]
data <- data[data$SO2 >= 0,]
str(data)

# Remove data$id and data$X, they don't offer anything.
# Also lon, lat and region bcz. they might cluster based on
# geographic characteristics and industrial_type and traffic_level
# bcz. they carry the same info with numeric variables
boxplot(data$traffic_density~data$traffic_level,
	  col="lightblue",xlab="Traffic Level",
	  ylab="Traffic Density",
	  main="Boxplot of Traffic Density & Level")
# Also watch the plot in high we have cities from 75-100 densities
# but this is a huge gap so some cities might wrongly get put on
# the same cluster
boxplot(data$industrial_index~data$industrial_type,
	  main="Boxplot of Industrial Index & Type",
	  col="lightblue",xlab="Industrial Type",
	  ylab="Industrial Index")
# does climate zone overlap with other vars?

par(mfrow=c(1,3),mar=c(4,4,3,1),oma=c(0,0,3,0))
boxplot(data$wind_speed~data$climate_zone,ylab="Wind Speed",
	  xlab="Climate Zone",col="lightgreen",
	  main="Wind Speed based on Climate Zone")
boxplot(data$temperature~data$climate_zone,ylab="Temperature",
	  xlab="Climate Zone",col="lightgreen",
	  main="Temperature based on Climate Zone")
boxplot(data$humidity~data$climate_zone,ylab="Humidity",
	  xlab="Climate Zone",col="lightgreen",
	  main="Humidity based on Climate Zone")

# look how all the boxes overlap, no clear pattern
# If we know the index we know the type of industry
region <- data$region
climate_zone <- data$climate_zone
industrial_type <- data$industrial_type
traffic_level <- data$traffic_level

datalabels <- data[,c(1,2)]
data <- data[,-c(1,2,3,4,19,21,22)]
str(data)

# Find correlations between numeric variables
library(corrplot)
datamat <- data.matrix(data[,1:14])
M <- cor(datamat)
corrplot(M,method="number",number.cex=0.75) 

# There are high correlations between some variables even above
# 0.9. Most of them are positive. Remove PM10,PM2.5.
data <- data[,-c(1,2)]

# Check for variables with 0 variance and remove them 
for(i in names(data)){
variances <- round(var(data[[i]]),3)
print(paste(i,":",variances))
}

# Remove green_area_ratio (zero variance)
data <- data[,-12]

# Check for outliers
vars <- c(colnames(data[,1:11]))
outliers <- NULL
for(i in vars){
max <- quantile(data[,i],0.75)+(IQR(data[,i])*1.5)
min <- quantile(data[,i],0.25)-(IQR(data[,i])*1.5)
idx <- which(data[,i] < min | data[,i] > max)
print(paste(i,length(idx),sep=' '))
outliers <- c(outliers,idx)
}

par(mfrow=c(2,3))
names1 <- c(colnames(data[,1:5]))
for(i in names1){
plot(data[,i],main=paste("Plot of ",i),ylab=i)
}

par(mfrow=c(2,3))
names2 <- c(colnames(data[,6:11]))
for(i in names2){
plot(data[,i],main=paste("Plot of ",i),ylab=i)
}

##=============================================##
## Hierarchical Clustering with Gower Distance ##
##=============================================##
library(cluster)
# Plot the dendrogram at 1st to have and idea of how many 
# clusters there are with all the variables
single.all <- daisy(data,metric="gower")
c.single.all <- hclust(single.all,method="single")
plot(c.single.all,labels=FALSE,cex=0.6,
     main="Single Linkage with Gower Distance (all variables)",
     xlab="Cities",sub="")

# Forward Selection for multiple k values (single linkage)
# k= 2:6. Use this many clusters bcz. then maybe we will have 
# overfitting or hard interpretability.
set.seed(096)
selection <- function(data,linkage){
vars <- colnames(data)

# List to store the absolute best results for each k
final1 <- list()

for(k in 2:6) {
# Find the best starting pair for this specific k
allcomb <- t(combn(vars,2))
res <- NULL
  
for(i in 1:dim(allcomb)[1]) {
cur <- allcomb[i,] # take the 1st,2nd comb. etc
distances <- daisy(data[,cur],metric="gower")
hc <- hclust(distances,method=linkage)
clas <- cutree(hc,k=k) # cut the tree based on k
a <- silhouette(clas,distances)
res <- c(res,mean(a[,3]))
}

silhist <- c(max(res)) # keep the max. value for this k
  
selected <- allcomb[which.max(res),] # now select the best pair
# Keep the remaining variables 
pooled <- setdiff(vars,selected)

# This stops when pooled has length = 0 (when all variables
# have been used)
while(length(pooled) > 0){
resfor <- NULL
for(p in 1:length(pooled)){
varsused <- c(selected,pooled[p])
distances <- daisy(data[,varsused],metric="gower")
hc <- hclust(distances,method=linkage)
clas <- cutree(hc,k=k)
a <- silhouette(clas,distances)
resfor <- c(resfor,mean(a[,3]))
}
    
best <- pooled[which.max(resfor)]
selected <- c(selected,best)
pooled <- setdiff(pooled,best)
silhist <- c(silhist,max(resfor))
}

# Save the largest silhouette achieved for this k and the 
# variables (most of the times it will be the 1st value)
idx <- which.max(silhist)
# idx + 1 because we started from 2 variables

# Store in our list: values and selected show all the values
# and how they change when we add variables.   
final1[[paste("k",k)]] <- list(best_sil = max(silhist),
values = silhist,selected = selected)   
}
return(final1)
}

results.single <- selection(data=data,linkage="single")

# use 3 clusters at most now see the selected vars. (based 
# on interpretability)
# Choose 3 highest silhouette with 5 vars

str(data)
data.single <- data[,c("temperature","climate_zone",
			     "humidity","O3","NO2")]

# Run again the selection bcz. k changes based on the 
# numbers of vars
results.single.new <- selection(data=data.single,
					 linkage="single")

single.dist <- daisy(data.single,metric="gower")
c.single <- hclust(single.dist,method="single")
plot(c.single,labels=FALSE,cex=0.6,
     main="Single Linkage with Gower Distance",
     xlab="Cities",sub="")
# We see an image that gives hints of chaining effect
rect.hclust(c.single,3)
plot(c.single$height,main="Height Plot of Single Linkage",
     ylab="Height") # anticipated image of a height plot

# Assign each obs. to each cluster
sub_grp.single <- cutree(c.single,k=3)
table(sub_grp.single)
table(data$climate_zone)

library(dplyr)
data.single <- mutate(cluster=sub_grp.single,data.single)

# Visualize in 2D
library(factoextra)
single.scale <- cmdscale(single.dist,k=2)
single.scale <- as.data.frame(single.scale)
res.single <- list(data=single.scale,cluster=sub_grp.single)
fviz_cluster(res.single,geom="point",ellipse.type="norm",
	       main="Clusters based on Single Linkage (k=3)",
             ggtheme=theme_minimal())  

# Plot the silhouette
sil <- silhouette(sub_grp.single,single.dist)
plot(sil,main="Silhouette Plot",
     sub="",col=c("#E7B800","#FC4E07","#00AFBB"),
     border=NA,cex.names=0.8)
by(sil[,3],sil[,1],mean)

# Results
by(data.single[,-c(2,6)],data.single$cluster,summary)

# Move to complete linkage
complete.all <- daisy(data,metric="gower")
c.complete.all <- hclust(complete.all,method="complete")
plot(c.complete.all,labels=FALSE,cex=0.6,
     main="Complete Linkage with Gower Distance (all variables)",
     xlab="Cities",sub="")
rect.hclust(c.complete.all,3) # it seems like there are 3 clusters

# Choose variables
set.seed(096)
results.complete <- selection(data=data,linkage="complete")

# Results seem to agree with single linkage and the
# intuition we had from the original dendrogram

# Choose again k=3 with 5 vars.
data.complete <- data[,c("temperature","climate_zone",
			       "humidity","O3","NO2")]

results.complete.new <- selection(data=data.complete,
				          linkage="complete")

complete.dist <- daisy(data.complete,metric="gower")
c.complete <- hclust(complete.dist,method="complete")
plot(c.complete,labels=FALSE,cex=0.6,
     main="Complete Linkage with Gower Distance",
     xlab="Cities",sub="")
# Already a better image than single linkage
rect.hclust(c.complete,3)
plot(c.complete$height,main="Height Plot of Complete Linkage",
     ylab="Height")

# Assign each obs. to each cluster
sub_grp.complete <- cutree(c.complete,k=3)
library(dplyr)
data.complete <- mutate(data.complete,cluster=sub_grp.complete)
table(sub_grp.complete)

# Visualize in 2D
library(factoextra)
complete.scale <- cmdscale(complete.dist,k=2)
complete.scale <- as.data.frame(complete.scale)
res.complete <- list(data=complete.scale,cluster=sub_grp.complete)
fviz_cluster(res.complete,geom="point",ellipse.type="norm",
	       main="Clusters based on Complete Linkage (k=3)",
             ggtheme=theme_minimal())  

# Plot the silhouette
sil <- silhouette(sub_grp.complete,complete.dist)
plot(sil,main="Silhouette Plot",
     sub="",col=c("#E7B800","#FC4E07","#00AFBB"),
     border=NA,cex.names=0.8)
by(sil[,3],sil[,1],mean)

# Results 
by(data.complete[,-c(2,6)],data.complete$cluster,summary)
table(data.complete$cluster,data.complete$climate_zone)
# seems like the clustering is based on climate_zone

# Go to average linkage
average.all <- daisy(data,metric="gower")
c.average.all <- hclust(average.all,method="complete")
plot(c.average.all,labels=FALSE,cex=0.6,
     main="Average Linkage with Gower Distance (all variables)",
     xlab="Cities",sub="")
rect.hclust(c.complete.all,3) # it seems like there are 3 clusters

# Choose variables
results.average <- selection(data=data,linkage="average")

# Results seem to agree with single linkage and the
# intuition we had from the original dendrogram

# Choose again k=3 with 5 vars.
data.average <- data[,c("temperature","climate_zone",
			      "humidity","O3","NO2")]
results.average.new <- selection(data=data.average,
				          linkage="average")

average.dist <- daisy(data.average,metric="gower")
c.average <- hclust(average.dist,method="average")
plot(c.average,labels=FALSE,cex=0.6,
     main="Average Linkage with Gower Distance",
     xlab="Cities",sub="")
rect.hclust(c.average,3)
plot(c.average$height,main="Height Plot",ylab="Height") 

# Assign each obs. to each cluster
sub_grp.average <- cutree(c.average,k=3)
library(dplyr)
data.average <- mutate(data.average,cluster=sub_grp.average)
table(sub_grp.average)
# same problem with complete linkage

# Visualize in 2D
library(factoextra)
average.scale <- cmdscale(average.dist,k=2)
average.scale <- as.data.frame(average.scale)
res.average <- list(data=average.scale,cluster=sub_grp.average)
fviz_cluster(res.average,geom="point",ellipse.type="norm",
	       main="Clusters based on Average Linkage (k=3)",
             ggtheme=theme_minimal())  

# Plot the silhouette
sil <- silhouette(sub_grp.average,average.dist)
plot(sil,main="Silhouette Plot",
     sub="",col=c("#E7B800","#FC4E07","#00AFBB"),
     border=NA,cex.names=0.8)
by(sil[,3],sil[,1],mean)

# Results 
by(data.average[,-c(2,6)],data.average$cluster,summary)
table(data.average$cluster,data.average$climate_zone)
# same problem as in the complete linkage

# Maybe it's better to remove ALL categorical variables
# and run an algorithm like k-mean or DBscan

##=========================##
## Clustering with K-MEANS ##
##=========================##
# Remove climate zone
data <- data[,-12]
citydata <- scale(data)
citydata <- as.data.frame(citydata)

# Find the optimal clusters based on silhouette to have 
# a general idea
fviz_nbclust(citydata,kmeans,method="silhouette")
# Two clusters are suggested 

# We have to run the feature selection function again!
selection <- function(data){
vars <- colnames(data)

# List to store the absolute best results for each k
final1 <- list()

for(k in 2:6) {
# Find the best starting pair for this specific k
allcomb <- t(combn(vars,2))
res <- NULL
  
for(i in 1:dim(allcomb)[1]){
cur <- allcomb[i,] # take the 1st,2nd comb. etc
# Change from gower to euclidean
distances <- dist(data[,cur],method="euclidean")
km <- kmeans(data[,cur],centers=k,nstart=25)
clas <- km$cluster # same as cutree
a <- silhouette(clas,distances)
res <- c(res,mean(a[,3]))
}

silhist <- c(max(res)) # keep the max. value for this k
  
selected <- allcomb[which.max(res),] # now select the best pair
# Keep the remaining variables 
pooled <- setdiff(vars,selected)

# This stops when pooled has length = 0 (when all variables
# have been used)
while(length(pooled) > 0){
resfor <- NULL
for(p in 1:length(pooled)){
varsused <- c(selected,pooled[p])
distances <- dist(data[,varsused],method="euclidean")
km <- kmeans(data[,varsused],centers=k,nstart=25)
clas <- km$cluster
a <- silhouette(clas,distances)
resfor <- c(resfor,mean(a[,3]))
}
    
best <- pooled[which.max(resfor)]
selected <- c(selected,best)
pooled <- setdiff(pooled,best)
silhist <- c(silhist,max(resfor))
}

# Save the largest silhouette achieved for this k and the 
# variables (most of the times it will be the 1st value)
idx <- which.max(silhist)
# idx + 1 because we started from 2 variables

# Store in our list: values and selected show all the values
# and how they change when we add variables.   
final1[[paste("k",k)]] <- list(best_sil = max(silhist),
values = silhist,selected = selected)   
}
return(final1)
}

set.seed(096)
km.results <- selection(data=citydata)
# Choose k=2 based on silhouette values
citydata.k <- citydata[,c("NO2","traffic_density",
                          "industrial_index","wind_speed",
			        "temperature")]
km.results <- selection(data=citydata.k)
# same results

sol <- kmeans(citydata.k,centers=2,nstart=25)
citydata.k$cluster <- as.factor(sol$cluster)
table(sol$cluster)

# Silhouette
dist.eu <- dist(citydata.k,method="euclidean")
sil <- silhouette(sol$cluster,dist.eu)
plot(sil,main="Silhouette Plot",sub="",
     col=c("#E7B800","#FC4E07"),border=NA,      
     cex.names=0.8)
by(sil[,3],sil[,1],mean)

# Visualize in 2D
k.scale <- cmdscale(dist.eu,k=2)
k.scale <- as.data.frame(k.scale)
res.k <- list(data=k.scale,cluster=citydata.k$cluster)
fviz_cluster(res.k,geom="point",ellipse.type="norm",
	       main="Clusters based on K-Means (k=2)",
             ggtheme=theme_minimal())  

# Interpretation
# Results 
by(citydata.k[,1:5],citydata.k$cluster,summary)

# create tables
table(citydata.k$cluster,climate_zone)
table(citydata.k$cluster,region)
table(citydata.k$cluster,industrial_type)
table(citydata.k$cluster,traffic_level)

##=========================##
## Hierarchical clustering ##
##=========================##
set.seed(096)
selection <- function(data,linkage){
vars <- colnames(data)

# List to store the absolute best results for each k
final1 <- list()

for(k in 2:6){
# Find the best starting pair for this specific k
allcomb <- t(combn(vars,2))
res <- NULL
  
for(i in 1:dim(allcomb)[1]){
cur <- allcomb[i,] # take the 1st,2nd comb. etc
distances <- dist(data[,cur],method="euclidean")
hc <- hclust(distances,method=linkage)
clas <- cutree(hc,k=k) # cut the tree based on k
a <- silhouette(clas,distances)
res <- c(res,mean(a[,3]))
}

silhist <- c(max(res)) # keep the max. value for this k
  
selected <- allcomb[which.max(res),] # now select the best pair
# Keep the remaining variables 
pooled <- setdiff(vars,selected)

# This stops when pooled has length = 0 (when all variables
# have been used)
while(length(pooled) > 0){
resfor <- NULL
for(p in 1:length(pooled)){
varsused <- c(selected,pooled[p])
distances <- dist(data[,varsused],method="euclidean")
hc <- hclust(distances,method=linkage)
clas <- cutree(hc,k=k)
a <- silhouette(clas,distances)
resfor <- c(resfor,mean(a[,3]))
}
    
best <- pooled[which.max(resfor)]
selected <- c(selected,best)
pooled <- setdiff(pooled,best)
silhist <- c(silhist,max(resfor))
}

# Save the largest silhouette achieved for this k and the 
# variables (most of the times it will be the 1st value)
idx <- which.max(silhist)
# idx + 1 because we started from 2 variables

# Store in our list: values and selected show all the values
# and how they change when we add variables.   
final1[[paste("k",k)]] <- list(best_sil = max(silhist),
values = silhist,selected = selected)   
}
return(final1)
}

# Have an idea of all the clusters based on dendrograms
dist.all <- dist(citydata,method="euclidean")
c.single.all <- hclust(dist.all,method="single")
plot(c.single.all,labels=FALSE,cex=0.6,
     main="Single Linkage with Euclidean Distance",
     xlab="Cities",sub="")

# Have an idea of all the clusters based on dendrograms
c.complete.all <- hclust(dist.all,method="complete")
plot(c.complete.all,labels=FALSE,cex=0.6,
     main="Complete Linkage with Euclidean Distance",
     xlab="Cities",sub="")
rect.hclust(c.complete.all,3)

# Have an idea of all the clusters based on dendrograms
c.avg.all <- hclust(dist.all,method="average")
plot(c.avg.all,labels=FALSE,cex=0.6,
     main="Average Linkage with Euclidean Distance",
     xlab="Cities",sub="")

# Have an idea of all the clusters based on dendrograms
c.ward.all <- hclust(dist.all,method="ward.D2")
plot(c.ward.all,labels=FALSE,cex=0.6,
     main="Ward Linkage with Euclidean Distance",
     xlab="Cities",sub="")
rect.hclust(c.ward.all,2)

sel.hier.single <- selection(data=citydata,linkage="single")
sel.hier.avg <- selection(data=citydata,linkage="average")
sel.hier.comp <- selection(data=citydata,linkage="complete")
sel.hier.ward <- selection(data=citydata,linkage="ward.D2")
# same results as in k-means!!!

# Choose again k=2 with 5 vars.
data.avg <- data[,c("NO2","traffic_density",
			  "temperature","wind_speed",
                    "industrial_index")]

dist.all <- dist(data.avg,method="euclidean")
c.avg <- hclust(dist.all,method="average")
plot(c.avg,labels=FALSE,cex=0.6,
     main="Average Linkage with Euclidean Distance",
     xlab="Cities",sub="")

# Already a better image than before
rect.hclust(c.avg,2)

plot(c.complete$height,ylab="Height",main="Height Plot") 

# Assign each obs. to each cluster
sub_grp.avg <- cutree(c.avg,k=2)
library(dplyr)
data.avg <- mutate(data.avg,cluster=sub_grp.avg)
table(sub_grp.avg)

# Visualize in 2D
library(factoextra)
avg.scale <- cmdscale(dist.all,k=2)
avg.scale <- as.data.frame(avg.scale)
res.avg <- list(data=avg.scale,cluster=sub_grp.avg)
fviz_cluster(res.avg,geom="point",ellipse.type="norm",
	       main="Clusters based on Average Linkage (k=2)",
             ggtheme=theme_minimal())  

# Silhouette
dist.eu <- dist(citydata.k,method="euclidean")
sil <- silhouette(sub_grp.avg,dist.eu)
plot(sil,main="Silhouette Plot",sub="",
     col=c("#E7B800","#FC4E07"),border=NA,      
     cex.names=0.8)
by(sil[,3],sil[,1],mean)

# Results with categorical vars.
clus <- as.factor(sub_grp.avg)
by(citydata.k[,1:5],clus,summary)

##========================##
## Model-Based Clustering ##
##========================##
library(mclust)
library(clustvarsel)

# run forward selection for k=2:6
res <- clustvarsel(citydata,G=2:6,direction="forward", 
                   fit=TRUE)

res$subset # selected vars. (similar with k-means)

mc1 <- Mclust(citydata[,res$subset],G=2:5, 
              modelNames=c("EII","VII","EEI","EVI","VEI","VVI"))

# Same results
summary(res$model)
summary(mc1)
mc1$G # 3 clusters
mc1$bic # model's BIC
plot(mc1)
mc1$parameters$mean # mean of each variable
mc1$parameters$pro # mixing proportions
mc1$classification # clasifications of obs. to the clusters
mc1$z # percentage of all obs. to belong to a cluster
mc1$uncertainty # 1-max(z)

# Calculate the cities with the most uncertainty
sum(mc1$uncertainty>0.1)
ind <- order(mc1$uncertainty,decreasing=TRUE)[1:20]
round(mc1$uncertainty[ind],2) 
citydata[ind[1:5],] # print top 5 cities
ind5 <- ind[1:5]
mc1$classification[ind5] # print their clusters

# Results with categorical vars.
clus <- as.factor(mc1$classification)
by(citydata.k[,1:5],clus,summary)

# create tables
table(clus,climate_zone)
table(clus,region)
table(clus,industrial_type)
table(clus,traffic_level)
t1 <- table(climate_zone,industrial_type)
barplot(t1,beside=TRUE,col=c("#E69F00","#56B4E9","#009E73"),
	  main="Distribution of Climate Zones across Industrial Types",
        xlab="Industrial Type",ylab="Number of Cities",
	  legend.text=rownames(t1),
	  args.legend=list(x="topleft",bty="n"))
chisq.test(t1) # diff between categories

# Rand Index to compare the methods
adjustedRandIndex(sol$cluster,mc1$classification)
adjustedRandIndex(sol$cluster,sub_grp.avg)
adjustedRandIndex(mc1$classification,sub_grp.avg)





