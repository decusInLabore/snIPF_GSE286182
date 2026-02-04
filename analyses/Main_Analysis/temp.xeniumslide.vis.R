## Create spatial only ##


## load data

renv::restore()
plotList <- list()

source("load.biologic.robj.R")

geneVector <- c("CXCL6", "HNF4A", "SOX9")

# geneVector <- c(
#   "RSPO3",
#   "WNT2",
#   "GLUL",
#   "LGR5",
#   "Axin2",
#   "CPS1",
#   "PCK1",
#   "APC"
# )

runVecTemp <- list.files("../../../../../603_spRNAseq_liver_pilot_SC25064spatial/data", full.names = TRUE, pattern = "LIV-0-FFPE-1-S1i")
pos <- grep("output", runVecTemp)
runVecTemp <- runVecTemp[-pos]

runVec <- c(
  list.files("../../../../data", full.names = TRUE),
  runVecTemp
)



pathVec <- as.vector(NULL, mode = "character")

for (i in 1:length(runVec)) {
  if (dir.exists(runVec[i])) {
    pathVec <- c(pathVec, list.files(runVec[i], full.names = TRUE))
  }
}



tempVec2 <- sapply(pathVec, function(x) {
  x <- paste0("DF", unlist(strsplit(x, "__DF"))[2])
  x <- unlist(strsplit(x, "-"))[1]
  return(x)
})

dfOrder <- data.frame(id = tempVec2, order = gsub("DF", "", tempVec2), path = names(tempVec2))
dfOrder <- dfOrder[order(as.numeric(dfOrder$order)), ]

pathVec <- dfOrder$path



plotList <- list()

###############################################################################
##                                                                           ##

for (k in 1:length(pathVec)){
  path <- pathVec[k]

  tempVec <- paste0("DF",unlist(strsplit(path, "__DF"))[2])
  tempVec <- unlist(strsplit(tempVec, "-"))[1]


  if (!is.null(tempVec)){
    sampleName <- tempVec
    file.prefeix <- tempVec
  } else {
    sampleName <- paste0("Sample_", k)
    file.prefeix <- paste0("Sample_", k)
  }



  xenium.obj <- Seurat::LoadXenium(path, fov = "fov")
  xenium.obj@meta.data[["cellID"]] <- row.names(xenium.obj@meta.data)


  geneVector <- geneVector[geneVector %in% row.names(xenium.obj)]

  for (i in 1:length(geneVector)){
    geneName <- geneVector[i]
    geneName <- geneName[geneName %in% row.names(xenium.obj)]
    print(geneName)

    p2 <- Seurat::ImageFeaturePlot(xenium.obj, features = geneName, axes = TRUE, max.cutoff = "q90")
    p2 <- ggrastr::rasterise(p2,dpi = 150) + ggplot2::ggtitle(paste0("Sample: ", sampleName, "\nGene: ", geneName))

    tag <- gsub("[.]", "", paste0(file.prefeix, ".", geneName))


    pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".",geneName,".pdf"))
    print(p2)
    dev.off()

    plotList[[tag]] <- p2
  }

  print(paste0("Finished: ", sampleName, " - ", file.prefeix))
}


## Done                                                                      ##
###############################################################################




path <- "../../../../data/DF1-LIV-0-FFPE-1-S1i/output-XETG00335__0045658__DF1-LIV-0-FFPE-1-S1i__20250428__104113"
sampleName <- "spPSC2b"
file.prefeix <- "DF1.spPSC2b"

# Load the Xenium data
xenium.obj <- Seurat::LoadXenium(path, fov = "fov")
xenium.obj@meta.data[["cellID"]] <- row.names(xenium.obj@meta.data)

## cluster labels to metadata
dfC <- read.delim("../../../../data/SC25064spatial.spatial.celltypist.annotation.csv", sep = "\t")

## DF1 spPSC2b
dfC <- dfC[dfC$sampleName == sampleName, ]
dfC$cellID <- paste0(dfC$cellID, "-1")

dfC$cellID %in% row.names(xenium.obj@meta.data)


dfC <- dfC[dfC$cellID %in% xenium.obj@meta.data$cellID, ]

xenium.obj <- subset(xenium.obj, cells = dfC$cellID)

dfAdd <- dfC
row.names(dfAdd) <- dfC$cellID
dfAdd$cellID <- NULL


xenium.obj <- biologicToolsSC::addDf2seuratMetaData(
  obj = xenium.obj,
  dfAdd = dfAdd
)

xenium.obj@meta.data$clusterName <- factor(xenium.obj@meta.data$clusterName, levels = unique(sort(xenium.obj@meta.data$clusterName)))

Seurat::Idents(xenium.obj) <- "clusterName"


p1 <- Seurat::ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.1)
p1 <- ggrastr::rasterise(p1,dpi = 150)

tag <- paste0(file.prefeix, ".clusters")
plotList[[tag]] <- p1

pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".clusters.pdf"))
p1
dev.off()


## Plot individual cell types ##

celltypes <- unique(sort(as.vector(xenium.obj@meta.data$clusterName)))
clustCols <- Seurat::DiscretePalette(n = length(celltypes), palette = "polychrome", shuffle = FALSE)

#pCT <- list()

for (n in 1:length(celltypes)) {
  nCell <- n
  xenium.obj@meta.data[, "cellType"] <- "Rest"
  xenium.obj@meta.data[xenium.obj@meta.data$clusterName == celltypes[n], "cellType"] <- celltypes[n]
  xenium.obj@meta.data$cellType <- factor(xenium.obj@meta.data$cellType, levels = c(celltypes[n], "Rest"))

  # unique(xenium.obj@meta.data$cellType)
  Seurat::Idents(xenium.obj) <- "cellType"
  pTemp <- Seurat::ImageDimPlot(xenium.obj, cols = c(clustCols[n], "#d3d3d3"), size = 0.1)
  pTemp <- ggrastr::rasterise(pTemp,dpi = 150)
  tag <- paste0(file.prefeix, ".", celltypes[nCell])
  plotList[[tag]] <- pTemp

  pdf(paste0("../../../../html_local/report_figures/",tag,".individual.clusters.pdf"))
  print(pTemp)
  dev.off()
}


geneVector <- geneVector[geneVector %in% row.names(xenium.obj)]

for (i in 1:length(geneVector)){
  geneName <- geneVector[i]
  geneName <- geneName[geneName %in% row.names(xenium.obj)]
  print(geneName)

  p2 <- Seurat::ImageFeaturePlot(xenium.obj, features = geneName, axes = TRUE, max.cutoff = "q90")
  p2 <- ggrastr::rasterise(p2,dpi = 300)

  tag <- gsub("[.]", "", paste0(file.prefeix, ".", geneName))


  pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".",geneName,".pdf"))
  print(p2)
  dev.off()

  plotList[[tag]] <- p2
}

####################################
## DF2
path <- "../../../../data/DF2-LIV-0-FFPE-1-S1ii/output-XETG00335__0045658__DF2-LIV-0-FFPE-1-S1ii__20250428__104113"
sampleName <- "spPBC12b"
file.prefeix <- "DF2.spPBC12b"

# Load the Xenium data
xenium.obj <- Seurat::LoadXenium(path, fov = "fov")
xenium.obj@meta.data[["cellID"]] <- row.names(xenium.obj@meta.data)

## cluster labels to metadata
dfC <- read.delim("../../../../data/SC25064spatial.spatial.celltypist.annotation.csv", sep = "\t")

## DF1 spPSC2b
dfC <- dfC[dfC$sampleName == sampleName, ]
dfC$cellID <- paste0(dfC$cellID, "-1")

dfC$cellID %in% row.names(xenium.obj@meta.data)


dfC <- dfC[dfC$cellID %in% xenium.obj@meta.data$cellID, ]

xenium.obj <- subset(xenium.obj, cells = dfC$cellID)

dfAdd <- dfC
row.names(dfAdd) <- dfC$cellID
dfAdd$cellID <- NULL


xenium.obj <- biologicToolsSC::addDf2seuratMetaData(
  obj = xenium.obj,
  dfAdd = dfAdd
)

xenium.obj@meta.data$clusterName <- factor(xenium.obj@meta.data$clusterName, levels = unique(sort(xenium.obj@meta.data$clusterName)))


Seurat::Idents(xenium.obj) <- "clusterName"


p1 <- Seurat::ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.1)
p1 <- ggrastr::rasterise(p1,dpi = 150)

tag <- paste0(file.prefeix, ".clusters")
plotList[[tag]] <- p1

pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".clusters.pdf"))
p1
dev.off()

## Plot individual cell types ##

celltypes <- unique(sort(as.vector(xenium.obj@meta.data$clusterName)))
clustCols <- Seurat::DiscretePalette(n = length(celltypes), palette = "polychrome", shuffle = FALSE)

#pCT <- list()

for (n in 1:length(celltypes)) {
  nCell <- n
  xenium.obj@meta.data[, "cellType"] <- "Rest"
  xenium.obj@meta.data[xenium.obj@meta.data$clusterName == celltypes[n], "cellType"] <- celltypes[n]
  xenium.obj@meta.data$cellType <- factor(xenium.obj@meta.data$cellType, levels = c(celltypes[n], "Rest"))

  # unique(xenium.obj@meta.data$cellType)
  Seurat::Idents(xenium.obj) <- "cellType"
  pTemp <- Seurat::ImageDimPlot(xenium.obj, cols = c(clustCols[n], "#d3d3d3"), size = 0.1)
  pTemp <- ggrastr::rasterise(pTemp,dpi = 150)
  tag <- paste0(file.prefeix, ".", celltypes[nCell])
  plotList[[tag]] <- pTemp

  pdf(paste0("../../../../html_local/report_figures/",tag,".individual.clusters.pdf"))
  print(pTemp)
  dev.off()
}

geneVector <- geneVector[geneVector %in% row.names(xenium.obj)]

for (i in 1:length(geneVector)){
  geneName <- geneVector[i]
  geneName <- geneName[geneName %in% row.names(xenium.obj)]
  print(geneName)

  p2 <- Seurat::ImageFeaturePlot(xenium.obj, features = geneName, axes = TRUE, max.cutoff = "q90")
  p2 <- ggrastr::rasterise(p2,dpi = 300)

  tag <- gsub("[.]", "", paste0(file.prefeix, ".", geneName))


  pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".",geneName,".pdf"))
  print(p2)
  dev.off()

  plotList[[tag]] <- p2
}


## DF3
path <- "../../../../data/DF3-LIV-0-FFPE-1-S1i/output-XETG00335__0045536__DF3-LIV-0-FFPE-1-S1i__20250428__104112"
sampleName <- "spPSC6b"
file.prefeix <- "DF3.spPSC6b"

# Load the Xenium data
xenium.obj <- Seurat::LoadXenium(path, fov = "fov")
xenium.obj@meta.data[["cellID"]] <- row.names(xenium.obj@meta.data)

## cluster labels to metadata
dfC <- read.delim("../../../../data/SC25064spatial.spatial.celltypist.annotation.csv", sep = "\t")

## DF1 spPSC2b
dfC <- dfC[dfC$sampleName == sampleName, ]
dfC$cellID <- paste0(dfC$cellID, "-1")

dfC$cellID %in% row.names(xenium.obj@meta.data)


dfC <- dfC[dfC$cellID %in% xenium.obj@meta.data$cellID, ]

xenium.obj <- subset(xenium.obj, cells = dfC$cellID)

dfAdd <- dfC
row.names(dfAdd) <- dfC$cellID
dfAdd$cellID <- NULL


xenium.obj <- biologicToolsSC::addDf2seuratMetaData(
  obj = xenium.obj,
  dfAdd = dfAdd
)

xenium.obj@meta.data$clusterName <- factor(xenium.obj@meta.data$clusterName, levels = unique(sort(xenium.obj@meta.data$clusterName)))

Seurat::Idents(xenium.obj) <- "clusterName"


p1 <- Seurat::ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.1)
p1 <- ggrastr::rasterise(p1,dpi = 150)

tag <- paste0(file.prefeix, ".clusters")
plotList[[tag]] <- p1

pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".clusters.pdf"))
p1
dev.off()

## Plot individual cell types ##

celltypes <- unique(sort(as.vector(xenium.obj@meta.data$clusterName)))
clustCols <- Seurat::DiscretePalette(n = length(celltypes), palette = "polychrome", shuffle = FALSE)

#pCT <- list()

for (n in 1:length(celltypes)) {
  nCell <- n
  xenium.obj@meta.data[, "cellType"] <- "Rest"
  xenium.obj@meta.data[xenium.obj@meta.data$clusterName == celltypes[n], "cellType"] <- celltypes[n]
  xenium.obj@meta.data$cellType <- factor(xenium.obj@meta.data$cellType, levels = c(celltypes[n], "Rest"))

  # unique(xenium.obj@meta.data$cellType)
  Seurat::Idents(xenium.obj) <- "cellType"
  pTemp <- Seurat::ImageDimPlot(xenium.obj, cols = c(clustCols[n], "#d3d3d3"), size = 0.1)
  pTemp <- ggrastr::rasterise(pTemp,dpi = 150)
  tag <- paste0(file.prefeix, ".", celltypes[nCell])
  plotList[[tag]] <- pTemp

  pdf(paste0("../../../../html_local/report_figures/",tag,".individual.clusters.pdf"))
  print(pTemp)
  dev.off()
}

geneVector <- geneVector[geneVector %in% row.names(xenium.obj)]

for (i in 1:length(geneVector)){
  geneName <- geneVector[i]
  geneName <- geneName[geneName %in% row.names(xenium.obj)]
  print(geneName)

  p2 <- Seurat::ImageFeaturePlot(xenium.obj, features = geneName, axes = TRUE, max.cutoff = "q90")
  p2 <- ggrastr::rasterise(p2,dpi = 300)

  tag <- gsub("[.]", "", paste0(file.prefeix, ".", geneName))


  pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".",geneName,".pdf"))
  print(p2)
  dev.off()

  plotList[[tag]] <- p2
}


## DF4
path <- "../../../../data/DF4-LIV-0-FFPE-1-S1ii/output-XETG00335__0045536__DF4-LIV-0-FFPE-1-S1ii__20250428__104113"
sampleName <- "spRPSC34b"
file.prefeix <- "DF4.spRPSC34b"

# Load the Xenium data
xenium.obj <- Seurat::LoadXenium(path, fov = "fov")
xenium.obj@meta.data[["cellID"]] <- row.names(xenium.obj@meta.data)

## cluster labels to metadata
dfC <- read.delim("../../../../data/SC25064spatial.spatial.celltypist.annotation.csv", sep = "\t")

## DF1 spPSC2b
dfC <- dfC[dfC$sampleName == sampleName, ]
dfC$cellID <- paste0(dfC$cellID, "-1")

dfC$cellID %in% row.names(xenium.obj@meta.data)


dfC <- dfC[dfC$cellID %in% xenium.obj@meta.data$cellID, ]

xenium.obj <- subset(xenium.obj, cells = dfC$cellID)

dfAdd <- dfC
row.names(dfAdd) <- dfC$cellID
dfAdd$cellID <- NULL


xenium.obj <- biologicToolsSC::addDf2seuratMetaData(
  obj = xenium.obj,
  dfAdd = dfAdd
)

## Add columns for indvidual clusters
xenium.obj@meta.data[["cellType"]] <- "Rest"



xenium.obj@meta.data$clusterName <- factor(xenium.obj@meta.data$clusterName, levels = unique(sort(xenium.obj@meta.data$clusterName)))

Seurat::Idents(xenium.obj) <- "clusterName"
p1 <- Seurat::ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.1)
p1 <- ggrastr::rasterise(p1,dpi = 150)
tag <- paste0(file.prefeix, ".clusters")
plotList[[tag]] <- p1

pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".clusters.pdf"))
p1
dev.off()

## Plot individual cell types ##

 celltypes <- unique(sort(as.vector(xenium.obj@meta.data$clusterName)))
 clustCols <- Seurat::DiscretePalette(n = length(celltypes), palette = "polychrome", shuffle = FALSE)

#pCT <- list()

for (n in 1:length(celltypes)) {
  nCell <- n
  xenium.obj@meta.data[, "cellType"] <- "Rest"
  xenium.obj@meta.data[xenium.obj@meta.data$clusterName == celltypes[n], "cellType"] <- celltypes[n]
  xenium.obj@meta.data$cellType <- factor(xenium.obj@meta.data$cellType, levels = c(celltypes[n], "Rest"))

  # unique(xenium.obj@meta.data$cellType)
  Seurat::Idents(xenium.obj) <- "cellType"
  pTemp <- Seurat::ImageDimPlot(xenium.obj, cols = c(clustCols[n], "#d3d3d3"), size = 0.1)
  pTemp <- ggrastr::rasterise(pTemp,dpi = 150)
  tag <- paste0(file.prefeix, ".", celltypes[nCell])
  plotList[[tag]] <- pTemp

  pdf(paste0("../../../../html_local/report_figures/",tag,".individual.clusters.pdf"))
  print(pTemp)
  dev.off()
}



geneVector <- geneVector[geneVector %in% row.names(xenium.obj)]

for (i in 1:length(geneVector)){
  geneName <- geneVector[i]
  geneName <- geneName[geneName %in% row.names(xenium.obj)]
  print(geneName)

  p2 <- Seurat::ImageFeaturePlot(xenium.obj, features = geneName, axes = TRUE, max.cutoff = "q90")
  # p2 <- ggrastr::rasterise(p2,dpi = 300)
  p2 <- ggrastr::rasterise(p2,dpi = 100)

  tag <- gsub("[.]", "", paste0(file.prefeix, ".", geneName))


  pdf(paste0("../../../../html_local/report_figures/",file.prefeix,".",geneName,".pdf"))
  print(p2)
  dev.off()

  plotList[[tag]] <- p2
}

pdf(paste0("../../../../html_local/report_figures/summary.figures.pdf"))
pdf(paste0("../../../../html_local/report_figures/vein.figures.pdf"))
plotList
dev.off()