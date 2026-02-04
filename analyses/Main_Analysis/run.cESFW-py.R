########################
## Start workflow

# OsC = "Your Seurat object"

## Start workflow
########################


########################
## Start workflow
# module purge
# ml Singularity/3.6.4
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;

## Switch to LIANA folder and start R
# R

## Convert SeuratV5 object to anndata
if (!file.exists("renv.lock")){
  renv::init(
  bare = TRUE,
  bioconductor = TRUE,
  prompt = FALSE
  )
} else {
  renv::restore(prompt = FALSE)
}

library(Seurat)

FN <- "../../../../workdir/temp/temp.workspace.RData"
if (file.exists(FN)){
load(FN)
} else {
 pos <- grep("biologic.Robj", list.files("../../../../data/biologic_active_object/"))
if (length(pos) ==1){
   source("load.biologic.robj.R")
}
}

SeuratFN <- paste0(Obio@parameterList$localWorkDir, list.files(Obio@parameterList$localWorkDir)[grep(".Seurat.Robj", list.files(Obio@parameterList$localWorkDir))])
 if (file.exists(SeuratFN)){
   load(SeuratFN)
 }

## Ensure right order for plotting
OsC@meta.data$clusterName <- factor(OsC@meta.data$clusterName , levels = sort(unique(OsC@meta.data$clusterName ))

Seurat::DefaultAssay(OsC) <- "sketch"

## Write cESFW input file

## Note, cESFW takes each row to be a sample and each column to be a feature. Hence, in this example, each row of Human_Embryo_Counts
# is a cell and each colum is gene.


## If a sketch assay is present, use that
pos <- grep("sketch", names(OsC@assays))

if (length(pos) == 1){
  dfTemp <- OsC@assays$sketch$counts
} else {
  dfTemp <- OsC@assays$sketch$counts
}

dfTemp <- data.frame(t(data.matrix(dfTemp)))
dfTemp[1:5,1:5]
write.table(dfTemp, "../../../../data/cESFW.input.csv", sep=",", quote=FALSE, row.names=TRUE, col.names=TRUE)


#Necessary to remove dim redicutions
#OsCsub <- Seurat::DietSeurat(OsC)

# OsCsub <- Seurat::DietSeurat(
#   OsC,
#   counts = TRUE, # so, raw counts save to adata.layers['counts']
#   data = TRUE, # so, log1p counts save to adata.X when scale.data = False, else adata.layers['data']
#   scale.data = FALSE, # if only scaled highly variable gene, the export to h5ad would fail. set to false
#   features = rownames(OsC), # export all genes, not just top highly variable genes
#   assays = "sketch",
#   dimreducs = c("pca","umap"),
#   graphs = c("RNA_nn", "RNA_snn"), # to RNA_nn -> distances, RNA_snn -> connectivities
#   misc = TRUE
# )
#
# sce <- Seurat::as.SingleCellExperiment(OsCsub, assay = "sketch")
#
# #unlink("../../../../data/MYC.h5ad")
#
# # Option A (faster)
# outfile <- paste0("../../../../data/",Obio@parameterList$project_id,".h5ad")
# sceasy::convertFormat(
#   sce,
#   from = "sce",
#   to = "anndata",
#   outFile = outfile
# )

# Option B - takes longer but might be more accurate
# zellkonverter::writeH5AD(sce, "../../../../data/MYC.h5ad", X_name = 'counts')


## Start decoupler-py
## On in python
# python3


# import scanpy as sc
#
# # get h5ad file
# import os
# files = os.listdir("../../../../data")
# found = []
# for file in files:
#   if 'h5ad' in file:
#     found.append(file)
#
#
#
# # Load data
# OsC =  sc.read_h5ad("../../../../data/" + found[0] )

##### Dependencies #####

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import umap
import pickle
import hdbscan
# The continous entropy sort feature weighting package (cESFW), can be installed from https://github.com/aradley/cESFW
import cESFW

##### Dependencies #####

##### UMAP Plotting Function #####

# def Plot_UMAP(Embedding,Sample_Info):
#   fig, axs = plt.subplots(1,2,figsize=(16, 8))
#   plt.subplot(1,2,1)
#   plt.title("Timepoints",fontsize=18)
#   Timepoints = np.asarray(Sample_Info["EmbryoDay"]).astype("f")
#   Unique_Timepoints = np.unique(Timepoints)
#   Unique_Timepoints = np.delete(Unique_Timepoints,np.where(np.isnan(Unique_Timepoints)))
#   for i in np.arange(Unique_Timepoints.shape[0]):
#     IDs = np.where(Timepoints == Unique_Timepoints[i])[0]
#     plt.scatter(Embedding[IDs,0],Embedding[IDs,1],s=8,label=Unique_Timepoints[i])
#   #
#   plt.legend()
#   #
#   plt.subplot(1,2,2)
#   plt.title("Datasets",fontsize=18)
#   Datasets = np.asarray(Sample_Info["Dataset"])
#   Unique_Datasets = np.unique(Datasets)
#   for i in np.arange(Unique_Datasets.shape[0]):
#   IDs = np.where(Datasets == Unique_Datasets[i])[0]
#   plt.scatter(Embedding[IDs,0],Embedding[IDs,1],s=8,label=Unique_Datasets[i])
#   #
#   plt.legend()
#   #
#   plt.setp(axs, xlabel='UMAP 1', ylabel="UMAP 2")

##### Dependencies #####


## Set path for retreiving and depositing data
# human_embryo_path = "/mnt/c/Users/arthu/OneDrive - University of Exeter/Documents/cESFW_Paper/cESFW_Human_Embryo_Topology/Data/Human_Embryo_Analysis/"

## Load human pre and post implantation embryo sample info and scRNA-seq counts matrix.
# Human_Sample_Info = pd.read_csv(human_embryo_path+"Human_Sample_Info.csv",header=0,index_col=0)
# Human_Embryo_Counts = pd.read_csv(human_embryo_path+"Human_Embryo_Counts.csv",header=0,index_col=0)

# Drop_Mitochondrial_Genes = Human_Embryo_Counts.columns[np.where(Human_Embryo_Counts.columns.str.contains("MTRNR"))[0]]
# Human_Embryo_Counts = Human_Embryo_Counts.drop(Drop_Mitochondrial_Genes,axis=1)

# The cESFW algorithm takes a 2D matrix as an input where the rows are samples and the columns are features. For scRNA-seq, the rows are cells and the columns are genes. Each feature in the 2D matrix should be scaled so that the maximum value is 1 and the minimum value is 0.

##### Data pre-processing #####

### Feature normalisation ###

## Prior to using cESFW, data must be scaled/normalised such that every feature only has values between 0 and 1.
# How this is done is ultimitely up to the user. However, for scRNA-seq data, we tend to find that the following relitively simple
# normalisation approach yeilds good results.

## Note, cESFW takes each row to be a sample and each column to be a feature. Hence, in this example, each row of Human_Embryo_Counts
# is a cell and each colum is gene.

## create input matrix

## Create the scaled matrix from the scRNA-seq counts matrix
path = "../../../../data/"

Scaled_Matrix = pd.read_csv("../../../../data/cESFW.input.csv",header=0,index_col=0)
column_names = Scaled_Matrix.columns.tolist()
print("Column names:", column_names)
row_names = Scaled_Matrix.index.tolist()
print("Row names:", row_names)
# Human_Sample_Info = pd.read_csv(human_embryo_path+"Human_Sample_Info.csv",header=0,index_col=0)
# Sample_Info == meta data?
# Sample_Info = OsC.obs

# In df ("../../../../data/cESFW.input.csv"), each row of is a cell and each colum is gene showing the counts per cell and gene.


## Optional: Log transform the data. Emperically we find that in most cases, log transformation of the data
# appears to lead to poorer results further downstream in most cases. However, in some datasets
# we have worked with, it has lead to improved results. This is obviously dependent on what downstream analysis
# the user chooses to do and how they do it, but we recommend starting without any log transformation (hence the
# next line of code being commented out).
#### Scaled_Matrix = np.log2(Scaled_Matrix+1) ####
## Optional: log transformation
# import numpy as np
# Assuming df is your DataFrame
# df = df.applymap(lambda x: np.log10(x) if np.issubdtype(type(x), np.number) else x)

## Clip the top 2.5 percent of observed values for each gene to mitigate the effect of unusually high
# counts observations.
Upper = np.percentile(Scaled_Matrix,97.5,axis=0)
Scaled_Matrix = Scaled_Matrix.clip(upper=Upper,axis=1)

## Normalise each feature/gene of the clipped matrix.
Normalisation_Values = np.max(Scaled_Matrix,axis=0)
Scaled_Matrix = Scaled_Matrix / Normalisation_Values

### Run cESFW ###

## Given the scaled matrix, cESFW will use the following function to extract all the non-zero values into a single vector. We do this
# because ES calculations can completely ignore 0 values in the data. For sparse data like scRNA-seq data, this dramatically reduces the memory
# required, and the number of calculations that need to be carried out. For relitively dense data, this step will still need to be carried
# out to use cESFW, but will provide little benifit computationally.

## path: A string path pre-designated folder to deposit the computationally efficient objects. E.g. "/mnt/c/Users/arthu/Test_Folder/"
## Scaled_Matrix: The high dimensional DataFrame whose features have been scaled to values between 0 and 1. Format must be a Pandas DataFrame.
## Min_Minority_State_Cardinality: The minimum value of the total minority state mass that a feature contains before it will be automatically
# removed from the data, and hence analysis.

cESFW.Create_ESFW_Objects(path, Scaled_Matrix, Min_Minority_State_Cardinality = 20)

## Now that we have the compute efficient object, we can calculate the ESSs and EPs matricies. The ESSs matrix provides the pairwise
# Entropy Sort Scores for each gene in the data. THe EPs matrix provides the EPs pairwise for each gene.

#Masked_ESSs = cESFW.Parallel_Calculate_ESS_EPs(human_embryo_path)
ESSs, EPs = cESFW.Parallel_Calculate_ESS_EPs(path)

## Un-comment below lines to save results for future useage.
np.save("../../../../workdir/" + "ESSs.npy",ESSs)
np.save("../../../../workdir/" + "EPs.npy",EPs)

## New

def Feature_Weighting(ESS_Threshold, EPs_Threshold, Min_Edges, ESSs, EPs, Used_Features):
    Absolute_ESSs = np.absolute(ESSs)
    ## Network filtering
    # Initial network filtering will be done by pruning the positive EP and ESSs threshold graph until
    # all nodes of the graph have a minimum number of edges. The "OR" logic for thresholding is used
    # here because we want to exclude edges that have negative EPs or low ESSs. Essentially we are looking for a sub-graph
    # of the entire gene network where genes are connected if they show significant (EP > 0) enrichment with one another, while
    # adding heuristic ESS threshold to filter very low positive enrichments (Absolute_ESSs < ESS_Threshold).
    Mask_Inds = np.where((EPs <= EPs_Threshold) | (Absolute_ESSs < ESS_Threshold))
    ESSs_Graph = Absolute_ESSs.copy()
    ESSs_Graph[Mask_Inds] = 0
    EPs_Graph = EPs.copy()
    EPs_Graph[Mask_Inds] = 0
    ## Prune poorly connected genes
    Keep_Features = np.array([])
    while Keep_Features.shape[0] < EPs_Graph.shape[0]:
        print("Genes remaining: " + str(EPs_Graph.shape[0]))
        Keep_Features = np.where(np.sum(EPs_Graph > 0,axis=0) > Min_Edges)[0]
        Used_Features = Used_Features[Keep_Features]
        #
        Absolute_ESSs = Absolute_ESSs[np.ix_(Keep_Features,Keep_Features)]
        EPs = EPs[np.ix_(Keep_Features,Keep_Features)]
        Mask_Inds = np.where((EPs <= EPs_Threshold) | (Absolute_ESSs < ESS_Threshold))
        ESSs_Graph = Absolute_ESSs.copy()
        ESSs_Graph[Mask_Inds] = 0
        EPs_Graph = EPs.copy()
        EPs_Graph[Mask_Inds] = 0
        Keep_Features = np.where(np.sum(EPs_Graph > 0,axis=0) > Min_Edges)[0]
    ## Now we will get the weighted node centrality of each node in the graph. For this, we will use "AND" logic instead of "OR".
    # We do this because although the remaining genes meet the criteria of forming a connected graph with a minimum number of edges, some
    # gene/nodes may still have more non-significant edges than significant ones (EPs < 0) when considering all possible gene interactions,
    # meaning that the presence of these genes/nodes introduce more random noise than they contribute structure, and hence their importance
    # weights should be penalised by the negative EPs. As previously, we add a heuristic ESS threshold
    # to filter very low positive enrichments (Absolute_ESSs < ESS_Threshold).
    Mask_Inds = np.where((EPs <= EPs_Threshold) & (Absolute_ESSs < ESS_Threshold))
    Masked_ESSs = Absolute_ESSs.copy()
    Masked_ESSs[Mask_Inds] = 0
    Masked_EPs = EPs.copy()
    Masked_EPs[Mask_Inds] = 0
    ## Feature weighting via weighted node centrality
    Feature_Weights = np.average(Absolute_ESSs,weights=Masked_EPs,axis=0)
    Significant_Genes_Per_Gene = (Masked_EPs > 0).sum(1)
    Normalised_Network_Feature_Weights = Feature_Weights/Significant_Genes_Per_Gene
    return Used_Features, ESSs, EPs, ESSs_Graph, EPs_Graph, Masked_ESSs, Masked_EPs, Feature_Weights, Normalised_Network_Feature_Weights, Significant_Genes_Per_Gene

#Used_Features = np.load(path + "Used_Features.npy",allow_pickle=True)
#ESSs = np.load(path + "ESSs.npy")
#EPs = np.load(path + "EPs.npy")

ESS_Threshold = 0.02
EPs_Threshold = 0
Min_Edges = 5

Subset_Used_Features, ESSs, EPs, ESSs_Graph, EPs_Graph, Masked_ESSs, Masked_EPs, Feature_Weights, Normalised_Network_Feature_Weights, Significant_Genes_Per_Gene = Feature_Weighting(ESS_Threshold, EPs_Threshold, Min_Edges, ESSs, EPs, Used_Features)

array = np.array(Subset_Used_Features)
array = array.astype(str)

df = pd.DataFrame({'Subset_Used_Features': Subset_Used_Features, 'Feature_Weights': Feature_Weights})
df.to_csv(path + "Feature_Weights.csv", index=True)
np.savetxt(path + 'Feature_Weights.csv', array, fmt='%s', delimiter=',')

df_sorted = df.sort_values(by='Feature_Weights', ascending=False)
df_sorted.reset_index(drop=True, inplace=True)
df_sorted.to_csv(path + "Feature_Weights_sorted.csv", index=True)

## Take the top 4000 ranked genes. 4000 is relitively arbitrary and there is some flexibility, but above 5500 genes, performance
# downstream drops significantly. For now, determining how many of the top ranked genes to choose is an intterative process for every
# dataset.
Use_Inds = np.argsort(-Normalised_Network_Feature_Weights)[np.arange(2000)]
Selected_Genes = Subset_Used_Features[Use_Inds]
Selected_Genes.shape[0]

array = np.array(Selected_Genes)
array = array.astype(str)
np.savetxt(path + 'Selected_Feature_Weights.csv', array, fmt='%s', delimiter=',')

## Sometimes when picking how many of the top ranked genes to take, it is useful to see if important known
# markers are captured by your threshold.
#np.isin(Known_Important_Genes,Selected_Genes)


# ## Visualise the gene clusters on a UMAP.
# Neighbours = 30
# Dist = 0.1
# Gene_Embedding = umap.UMAP(n_neighbors=Neighbours, min_dist=Dist, n_components=2).fit_transform(Masked_ESSs[np.ix_(Use_Inds,Use_Inds)])
#
#
# Plot_Important_Inds = np.where(np.isin(Selected_Genes))[0]
# plt.figure(figsize=(16,8))
# plt.subplot(1,2,1)
# plt.title("Colour = Feature_Weights", fontsize=20)
# plt.scatter(Gene_Embedding[:,0],Gene_Embedding[:,1],s=7,c=Feature_Weights[Use_Inds],vmax=0.1)
# plt.colorbar()
# plt.scatter(Gene_Embedding[Plot_Important_Inds,0],Gene_Embedding[Plot_Important_Inds,1],s=20,c="red")
# plt.xlabel("UMAP 1",fontsize=16)
# plt.ylabel("UMAP 2",fontsize=16)
# plt.subplot(1,2,2)
# plt.title("Colour = Normalised_Network_Feature_Weights", fontsize=20)
# plt.scatter(Gene_Embedding[:,0],Gene_Embedding[:,1],s=7,c=Normalised_Network_Feature_Weights[Use_Inds])#,vmax=0.0002)
# plt.colorbar()
# plt.scatter(Gene_Embedding[Plot_Important_Inds,0],Gene_Embedding[Plot_Important_Inds,1],s=20,c="red")
# # plt.scatter(Gene_Embedding[:,0],Gene_Embedding[:,1],s=7,c=np.log2(Feature_Weights*Significant_Genes_Per_Gene)[Use_Inds])
# plt.xlabel("UMAP 1",fontsize=16)
# plt.ylabel("UMAP 2",fontsize=16)
# # plt.savefig(human_embryo_path + "Gene_Cluster.png",dpi=600)
# # plt.close()
# FN = '../../../../html_local/report_figures/umap.cESFW.pdf'
# plt.savefig(FN)

# plt.show()



## We will now subset the original scRNA-seq data down to the genes the branching cluster to create our high resolution embedding.

# Keep_Genes = np.where((Gene_Embedding[:,0] < 4) & (Gene_Embedding[:,1] < -2))[0]
# # Keep_Genes = np.where((Feature_Weights[Use_Inds] < 0.03))[0]
# # Keep_Genes = np.arange(Selected_Genes.shape[0])
#
# Cluster_Use_Gene_IDs = Selected_Genes[Keep_Genes]
#
#
# Reduced_Input_Data = np.log2(DelileDF[Cluster_Use_Gene_IDs]+1)
# # Reduced_Input_Data = Scaled_Matrix[Cluster_Use_Gene_IDs]
# Reduced_Input_Data.shape[1]
# Neighbours = 50
# Dist = 0.15
#
# Embedding_Model = umap.UMAP(n_neighbors=Neighbours, metric='correlation', min_dist=Dist, n_components=2).fit(Reduced_Input_Data)
# Embedding = Embedding_Model.embedding_
#
# Plot_UMAP(Embedding)

# plt.figure(figsize=(8,8))
# IDs = np.where(Cell_Subtypes == "Progenitor")[0]
# plt.scatter(Embedding[IDs,0],Embedding[IDs,1],s=5,label="Progenitor")
# IDs = np.where(Cell_Subtypes == "Neuron")[0]
# plt.scatter(Embedding[IDs,0],Embedding[IDs,1],s=5,label="Neuron")
# plt.legend()

# plt.show()


## end new

### Simple dataset/batch correction by feature exclusion ###

## An attractive property of the cESFW workflow that we present here is that we can obtain a high resolution UMAP
# embedding without having to augment the original counts matrix through smoothing or feature extraction. Data augmentation
# is typical in many scRNA-seq pipelines, and imputation through smoothing/regression, or feature extraction through methods such as PCA,
# are applied in an attempt to mitigate the contribution of noisy signals or batch effects. However, whenever a smoothign or transformation
# is applied to complex high dimensional data, there is a substantial risk of removing feature correlations/strcuture that is informative
# of the biological process of interest.
#
## cESFW allows us to avoid the use of smoothing/feature extraction methods by simply identifying a set of genes that are
# significantly structured with one another throughout the data. Perhaps more importnatly, this allows us to ignore the thousands
# of features/genes that are noisy and uninformative of teh biological process, which when left in the data for downstream analysis,
# obsfucate the biological signal of interest.
#
# However, genes that are consitently up/down-regualated in a specific batch or dataset due to experimental variation or bias, can
# also be constituted as "highly structured" with one another, and hence should be highlighted by cESFW as informative. Hence, we will
# pre-filter out genes that are significantly and specifically present/absent in a single dataset, so that they cannot manifest as batch
# effects in downstream analysis/visualisation. The assumption behind this pre-filtering is that if a gene is significantly localised to one
# dataset, it is likely a counfounding batch effect. This assumption is reliant on each individual dataset consiting of multiple distinct
# cell types. If a dataset consists almost entirely of one cell type that is not present in any of the other datasets, then biologically
# meaningful gene signatures for that cell type will also look like batch effects and be arbitraility removed.
#
## Crucially, this simple feature exclusion methodology does not require any data augmentation to acheive dataset integration.
# As such, we can be more confident that any gene expression patterns we identify downstream are real signals, rather than computational
# artefacts.

## Load the feature IDs that were saved when creating the computational efficient objects.
# Used_Features = np.load(path + "Used_Features.npy",allow_pickle=True)
# # ESSs = np.load(path + "ESSs.npy")
# # EPs = np.load(path + "EPs.npy")
#
# Dataset_IDs = np.unique(Human_Sample_Info["Dataset"])
# Dataset_IDs = np.unique(Sample_Info["sampleName"])
#
# Dataset_ESSs = np.zeros((Used_Features.shape[0],df.shape[0]))
# Dataset_EPs = np.zeros((Used_Features.shape[0],df.shape[0]))
#
# for i in np.arange(Dataset_IDs.shape[0]):
#   Dataset_Labels = np.zeros(Sample_Info.shape[0])
#   Dataset_Labels[np.where(Sample_Info["sampleName"]==Dataset_IDs[i])[0]] = 1
#   # If the number of samples in the dataset is greater than half the cardinality of the entire data, flip the majority/minority state labels.
#   if np.sum(Dataset_Labels) > (Sample_Info.shape[0]/2):
#     Dataset_Labels = (Dataset_Labels * - 1) + 1
#     ## Calulate the ESSs and EPs of the dataset with every feature/gene in the scaled matrix.
#     Individual_ESSs, Individual_EPs = cESFW.Calculate_Individual_ESS_EPs(Dataset_Labels, path)
#     ## Create a ranked list of features the are enriched in the dataset
#     Dataset_ESSs[:,i] = Individual_ESSs
#     Dataset_EPs[:,i] = Individual_EPs
#
# Dataset_ESSs = pd.DataFrame(Dataset_ESSs,columns=Dataset_IDs)
# Dataset_EPs = pd.DataFrame(Dataset_EPs,columns=Dataset_IDs)
#
# ## We will now exclude all genes that have an EP > 0 with any of the datasets from downstream analysis,
# # under the assumption that their enrichment in these datasets occours to a degree greater than random chance.
# # There are obviously other criteria that one could use which may be better in different cases.
#
# Exclude_Feature_Inds = np.where(Dataset_EPs.max(axis=1) > 0)[0]
# Subset_Use_Feature_Inds = np.delete(np.arange(Used_Features.shape[0]),Exclude_Feature_Inds)
#
# ## Note which featue names remain.
# Subset_Used_Features = Used_Features[Subset_Use_Feature_Inds]
#
# ## These are the features to be used.
#
# ## Subset Masked_ESSs to the remaining features. Masked refers to process of finding all indicies in in EPs matrix that are less than 0
# # and setting the values at these indexes to zero in the ESSs or EPs matrix. This provides a mathmatically defined way to turn and dense
# # correlation matrix into a sparse matrix where non-significant gene-gene correlations are ignored.
# ESSs = ESSs[np.ix_(Subset_Use_Feature_Inds,Subset_Use_Feature_Inds)]
# EPs = EPs[np.ix_(Subset_Use_Feature_Inds,Subset_Use_Feature_Inds)]
#
# Masked_ESSs = ESSs.copy()
# Masked_ESSs[EPs < 0] = 0
# Masked_EPs = EPs.copy()
# Masked_EPs[EPs < 0] = 0
#
# ### Feature selection importance weighting ###
#
# # Some genes that we know are important in early human embryo development
# # Known_Important_Genes = np.array(["NANOG","SOX17","GATA4","PDGFRA","PRSS3"])
# #Known_Important_Gene_Inds = np.where(np.isin(Subset_Used_Features,Known_Important_Genes))[0]
#
# ## The ESSs matrix quantifies the correlations/node edges for every gene with every other gene in the data. The EPs provides an value that
# # quantifies if the pariwise correlations are more significant than random chance. We would like to focus our analysis on genes that have
# # non-random correlations with one another. We can get an unsupervised importance weight for each gene by taking the column averages of the
# # ESSs matrix, while weighting the importance of each correlation by the EPs. By using Masked_EPs as the weights, we are stating that
# # anything with an EP < 0 is more likely to have occured by random chance, and hence we do not want to take these relationships into account.
# Feature_Weights = np.average(np.absolute(ESSs),weights=Masked_EPs,axis=0)
#
# ## Feature_Weights gives an average weight for the significance of each feature. We now add a bioloigcal assumption to workflow analysis
# # that appears to significantly improve gene selection in scRNA-seq data. The assumption is that gene regulatory networks that control
# # cell fate decisions consist of relitively small sets of highly correlated genes. Because Entropy Sorting and the Error Potential implicitly
# # tell us when features are significantly correlated with each other, we can normalise the Feature_Weights of each gene by the number of edges
# # that connect them to other genes. This penalises genes that are part of very large networks.
#
# Significant_Genes_Per_Gene = (Masked_EPs > 0).sum(1)
# Normalised_Network_Feature_Weights = Feature_Weights/Significant_Genes_Per_Gene
#
# ## We can visualise Feature_Weights and Normalised_Network_Feature_Weights in histograms
# plt.figure(figsize=(16,8))
# plt.subplot(1,2,1)
# plt.hist(Feature_Weights,bins=30)
# xcoords = Feature_Weights[Known_Important_Gene_Inds]
# for xc in xcoords:
# plt.axvline(x=xc,c="red")
# plt.xlabel("Weight",fontsize=16)
# plt.ylabel("Frequency",fontsize=16)
# plt.subplot(1,2,2)
# plt.title("Normalised_Network_Feature_Weights",fontsize=20)
# plt.hist(Normalised_Network_Feature_Weights,bins=30)
# xcoords = Normalised_Network_Feature_Weights[Known_Important_Gene_Inds]
# for xc in xcoords:
# plt.axvline(x=xc,c="red")
# plt.xlabel("Weight",fontsize=16)
# plt.ylabel("Frequency",fontsize=16)
# # plt.savefig(human_embryo_path + "Feature_Weights.png",dpi=600)
# # plt.close()
# plt.show()
#
# ## Running the next two lines shows us that genes that we know to be important for early human development, are amongst the highest
# # ranked genes when considering the normalised network feature weights.
# np.where(np.isin(np.argsort(-Feature_Weights),Known_Important_Gene_Inds))[0]
# np.where(np.isin(np.argsort(-Normalised_Network_Feature_Weights),Known_Important_Gene_Inds))[0]
#
# ## Take the top 4000 ranked genes. 4000 is relitively arbitrary and there is some flexibility, but above 5500 genes, performance
# # downstream drops significantly. For now, determining how many of the top ranked genes to choose is an intterative process for every
# # dataset.
# Use_Inds = np.argsort(-Normalised_Network_Feature_Weights)[np.arange(4000)]
# Selected_Genes = Subset_Used_Features[Use_Inds]
# Selected_Genes.shape[0]
# ## Sometimes when picking how many of the top ranked genes to take, it is useful to see if important known
# # markers are captured by your threshold.
# np.isin(Known_Important_Genes,Selected_Genes)
#
# ## Now we will use our Masked_ESSs subsetted to the top 4000 cESFW weighted genes to cluster the genes into groups.
# # We will use hdbscan to cluster the genes because it doesn't require the user to pre-define the number of clusters.
# # However, as you will see in the next plot, using hdbscan is probably overkill, because we tend to find 2 distinct groups of genes.
#
# clusterer = hdbscan.HDBSCAN(min_cluster_size=20)
# clusterer.fit(Masked_ESSs[np.ix_(Use_Inds,Use_Inds)])
#
# ## Extract hdbscan gene cluster labels
# Gene_Labels = clusterer.labels_
# Unique_Gene_Labels = np.unique(Gene_Labels)
#
# ## Visualise the gene clusters on a UMAP.
# Neighbours = 20
# Dist = 0.1
# Gene_Embedding = umap.UMAP(n_neighbors=Neighbours, min_dist=Dist, n_components=2).fit_transform(Masked_ESSs[np.ix_(Use_Inds,Use_Inds)])
#
# ## What we tend to see in this plot, with this data and other scRNA-seq data, is that 2 main clusters appear. One of the clusters
# # has on average, higher Normalised_Network_Feature_Weights, and is relitively "blobby"/lacks branching structure. The other main cluster
# # has on average lower Normalised_Network_Feature_Weights, and contains branching struture, indicating genes that are locally connected,
# # but globally disconnected. It is this second cluster of genes with branches that often produces high reoslution embeddings when these
# # genes are used to interrogate the orignal scRNA-seq dataset. More interrogation of what makes these two clusters of genes distinct, but
# # as an example of their difference we can look at the Gene Ontology (GO) enrichment for each cluster. The non-branching cluster tends to be
# # enriched for genes such as ribosome regulation and catalysis, and RNA regulation. Conversly, for this human pre-implantation embryo
# # dataset, the branching set of genes is enriched for GO terms related to developmental and differentiation processes.
#
# plt.figure(figsize=(16,8))
# plt.subplot(1,2,1)
# plt.title("Colour = hdbscan labels", fontsize=20)
# plt.scatter(Gene_Embedding[:,0],Gene_Embedding[:,1],s=7,c=Gene_Labels)
# plt.colorbar()
# plt.xlabel("UMAP 1",fontsize=16)
# plt.ylabel("UMAP 2",fontsize=16)
# plt.subplot(1,2,2)
# plt.title("Colour = Normalised_Network_Feature_Weights", fontsize=20)
# plt.scatter(Gene_Embedding[:,0],Gene_Embedding[:,1],s=7,c=Feature_Weights[Use_Inds])
# plt.colorbar()
# plt.xlabel("UMAP 1",fontsize=16)
# plt.ylabel("UMAP 2",fontsize=16)
# # plt.savefig(human_embryo_path + "Gene_Cluster.png",dpi=600)
# # plt.close()
# plt.show()
#
# ## We will now subset the original scRNA-seq data down to the genes the branching cluster to create our high resolution embedding.
#
# Cluster_Use_Gene_IDs = Selected_Genes[np.where(np.isin(Gene_Labels,np.array([0])))[0]]
#
# Reduced_Input_Data = Human_Embryo_Counts[Cluster_Use_Gene_IDs]
#
# Neighbours = 50
# Dist = 0.1
#
# Embedding_Model = umap.UMAP(n_neighbors=Neighbours, metric='correlation', min_dist=Dist, n_components=2).fit(Reduced_Input_Data)
# Embedding = Embedding_Model.embedding_
#
# Plot_UMAP(Embedding,Human_Sample_Info)
# plt.show()
#
# ## The above plot is an excellent start, with clear branching points and distinct cell types.
# # However, there appears to still be a little bit of batch effects preventing the Yanagida dataset from integrating with the other
# # datasets. We hypothesise that there might be a few genes remaining that are still overly enriched in the Yanagida and Xiang datasets.
# # We now add one more gene filter, and remove any genes that are in our Cluster_Use_Gene_IDs set, that are also in the top 150 ESS ranked
# # genes for the Xiang and Yanagida datasets.
# Exclude_Xiang_2 = Used_Features[np.flip(np.argsort(np.asarray(Dataset_ESSs["Xiang 2020"])))[np.arange(150)]]
# Exclude_Yanagida_2 = Used_Features[np.flip(np.argsort(np.asarray(Dataset_ESSs["Yanagida 2020"])))[np.arange(150)]]
#
# Exclude_2 = np.union1d(Exclude_Xiang_2,Exclude_Yanagida_2)
#
# Use_Gene_IDs_2 = Cluster_Use_Gene_IDs[np.isin(Cluster_Use_Gene_IDs,Exclude_2)==0]
# Cluster_Use_Gene_IDs.shape[0] - Use_Gene_IDs_2.shape[0]
# ## This filter only removes an additional 93 genes, but make a significant difference to the final plot, without having to smooth
# # or augment the data in any way.
#
# Reduced_Input_Data = Human_Embryo_Counts[Use_Gene_IDs_2]
#
# Neighbours = 50
# Dist = 0.1
#
# Embedding_Model = umap.UMAP(n_neighbors=Neighbours, metric='correlation', min_dist=Dist, n_components=2).fit(Reduced_Input_Data)
# Embedding = Embedding_Model.embedding_
#
# Plot_UMAP(Embedding,Human_Sample_Info)
# # plt.savefig(human_embryo_path + "Meta_Data.png",dpi=600)
# # plt.close()
# plt.show()
#
# ## We shall also remove genes that have exceptionally high expression levels.
#
# Means = np.sum(Human_Embryo_Counts[Use_Gene_IDs_2],axis=0) / np.sum(Human_Embryo_Counts[Use_Gene_IDs_2] > 0,axis=0)
# Drop = Use_Gene_IDs_2[np.where(Means > 2000)[0]]
# Use_Gene_IDs_3 = Use_Gene_IDs_2[np.isin(Use_Gene_IDs_2,Drop)==0]
#
# Reduced_Input_Data = Human_Embryo_Counts[Use_Gene_IDs_3]
#
# Neighbours = 50
# Dist = 0.1
#
# Embedding_Model = umap.UMAP(n_neighbors=Neighbours, metric='correlation', min_dist=Dist, n_components=2).fit(Reduced_Input_Data)
# Embedding = Embedding_Model.embedding_
#
# Plot_UMAP(Embedding,Human_Sample_Info)
# # plt.savefig(human_embryo_path + "Meta_Data.png",dpi=600)
# # plt.close()
# plt.show()

### Un-comment to save the final set of genes and the UMAP model.
# np.save(human_embryo_path+"Saved_cESFW_Genes.npy",Use_Gene_IDs_3)
# f_name = human_embryo_path+'Human_Embryo_Embedding_Model.sav'
# pickle.dump(Embedding_Model, open(f_name, 'wb'))

######################################
## Continue in R
######################################

########################
## Start workflow
# module purge
# ml Singularity/3.6.4
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;

## Switch to LIANA folder and start R
# R

## Convert SeuratV5 object to anndata
if (!file.exists("renv.lock")){
  renv::init(
    bare = TRUE,
    bioconductor = TRUE,
    prompt = FALSE
  )
} else {
  renv::restore(prompt = FALSE)
}

library(Seurat)

FN <- "../../../../workdir/temp/temp.workspace.RData"
if (file.exists(FN)){
  load(FN)
} else {
  pos <- grep("biologic.Robj", list.files("../../../../data/biologic_active_object/"))
  if (length(pos) ==1){
  source("load.biologic.robj.R")
}
}

SeuratFN <- paste0(Obio@parameterList$localWorkDir, list.files(Obio@parameterList$localWorkDir)[grep(".Seurat.Robj", list.files(Obio@parameterList$localWorkDir))])
if (file.exists(SeuratFN)){
load(SeuratFN)
}


## Decide on sketch or RNA assay

if (length(grep("sketch", colnames(OsC@assays)))){
  Qassay <- "sketch"
} else {
  Qassay <- "RNA"
}



###########################
## Evaluate standard     ##
###########################


## Join layers before sketching ##
OsC <- SeuratObject::JoinLayers(OsC, assay = Qassay)

Seurat::DefaultAssay(OsC) <- Qassay
OsC <- Seurat::NormalizeData(OsC)

## Seurat Variable Features
## Note: Seurat variable features will be used here
OsC <- Seurat::FindVariableFeatures(OsC)

## Display Regression in report.
vars.to.regress <- Obio@parameterList$vars.to.regress

vars.to.regress <- vars.to.regress[vars.to.regress %in% names(OsC@meta.data)]

if (length(vars.to.regress) > 0){
cat(paste0("Cell-cycle regression was done on the following data columns: ", paste(vars.to.regress, collapse = ", "), "\n"))
}

OsC@assays[[Qassay]]$scale.data <- NULL
OsC <- Seurat::ScaleData(
  OsC,
  vars.to.regress = vars.to.regress,
  features = VariableFeatures(OsC),
  assay = Qassay
)


## Here we'll run a PCA analysis on the individual layers in the seurat object without any integration.
OsC <- Seurat::RunPCA(
  OsC,
  assay = Qassay,
  npcs = Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction.name = "pca.sketch",
  reduction.key = "PCsketch_"
)

## This now creates clusters and UMAP on the unintegrated samples
OsC <- Seurat::FindNeighbors(OsC, dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA, reduction = "pca.sketch")
OsC <- Seurat::FindClusters(OsC, resolution = Obio@parameterList$singleCellClusterParameter, cluster.name = "unintegrated_clusters_sketch")
OsC <- Seurat::RunUMAP(
OsC,
dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
reduction = "pca.sketch",
reduction.name = "umap.sketch.unintegrated.Seurat",
reduction.key = "UMAPunIntSeurat_"
)

dfAdd <- data.frame(OsC@reductions$umap.sketch.unintegrated.Seurat@cell.embeddings)
names(dfAdd) <- c("UMAPunIntSeurat_1", "UMAPunintSeurat_2")

OsC <- biologicToolsSC::addDf2seuratMetaData(
  obj = OsC,
  dfAdd = dfAdd
)


## Review Unintegrated UMAP ##
plotList <- list()
Seurat::DefaultAssay(OsC) <- Qassay
Seurat::Idents(OsC) <- "meta_Dataset"
tag <- "Unintegrated_UMAP_Seurat_Variable_Features_meta_Dataset"

plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.sketch.unintegrated.Seurat",
label.size = 2,
alpha = 0.5
) + ggplot2::ggtitle(gsub("_", " ", tag))

#+ ggplot2::theme(legend.position = "none")


Seurat::Idents(OsC) <- "clusterName"
tag <- "Unintegrated_UMAP_Seurat_Variable_Features_clusterName"

dfCol <- unique(OsC@meta.data[,c("clusterName", "clusterColor")])

cols <- dfCol$clusterColor
names(cols) <- dfCol$clusterName

plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.sketch.unintegrated.Seurat",
label.size = 2,
alpha = 0.5,
cols = cols
) + ggplot2::ggtitle(gsub("_", " ", tag))
#+ ggplot2::theme(legend.position = "none")

## Now harmony correction
## Run Harmony
harmony.reg.vars <- c("meta_Dataset")


## Harmony will always be done on all genes in the RNA slot ##
OsC@assays$RNA$scale.data <- NULL

OsC <- Seurat::ScaleData(
  OsC,
  vars.to.regress = vars.to.regress,
  features = VariableFeatures(OsC),
  assay = "RNA"
)

OsC <- harmony::RunHarmony(
  OsC,
  group.by.vars = harmony.reg.vars,
  dims.use = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction.save = "harmony.sketch.seurat",
  assay.use = "RNA"
)




OsC <- Seurat::FindNeighbors(OsC, dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA, reduction = "harmony.sketch.seurat")
# OsC <- Seurat::FindClusters(OsC, resolution = Obio@parameterList$singleCellClusterParameter, cluster.name = "unintegrated_clusters_sketch")
OsC <- Seurat::RunUMAP(
  OsC,
  dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction = "harmony.sketch.seurat",
  reduction.name = "umap.harmony.sketch.seurat",
  reduction.key = "UMAPharmonysketchSR_",
  return.model = T
)

dfAdd <- data.frame(OsC@reductions$umap.harmony.sketch.seurat@cell.embeddings)
names(dfAdd) <- c("UMAPharmonySeurat_1", "UMAPharmonySeurat_2")

OsC <- biologicToolsSC::addDf2seuratMetaData(
obj = OsC,
dfAdd = dfAdd
)



tag <- "Harmony_UMAP_Seurat_Variable_Features_meta_Dataset"

Seurat::Idents(OsC) <- "meta_Dataset"
Seurat::DefaultAssay(OsC) <- "sketch"
plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.harmony.sketch.seurat",
label.size = 2,
alpha = 0.5
) + ggplot2::ggtitle(gsub("_", " ", tag)
) #+ ggplot2::theme(legend.position = "none")

tag <- "Harmony_UMAP_Seurat_Variable_Features_clusterName"
Seurat::Idents(OsC) <- "clusterName"
#Seurat::Idents(OsC) <- "meta_Dataset"

dfCol <- unique(OsC@meta.data[,c("clusterName", "clusterColor")])

cols <- dfCol$clusterColor
names(cols) <- dfCol$clusterName

Seurat::DefaultAssay(OsC) <- "sketch"

plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.harmony.sketch.seurat",
label.size = 2,
alpha = 0.5,
cols = cols
) + ggplot2::ggtitle(gsub("_", " ", tag)
) # + ggplot2::theme(legend.position = "none")

###########################
## Start entropy sorting ##
###########################


## Now the plot with entropy sorting variable features
# Load entropy sorting genes


FN <- "../../../../data/Selected_Feature_Weights.csv"
dfC <- read.csv(
FN,
header = F,
stringsAsFactors = F,
#row.names = 1
)

cESFWfeatures <- as.vector(dfC[,1])


############################################
## Make heatmaps                          ##

## Done heatmaps                          ##
############################################

## Store variable Features
Seurat::DefaultAssay(OsC) <- Qassay

stored.variable.features <- Seurat::VariableFeatures(OsC)
Seurat::VariableFeatures(OsC) <- cESFWfeatures

## Add cESFW_UMAP
vars.to.regress <- Obio@parameterList$vars.to.regress

vars.to.regress <- vars.to.regress[vars.to.regress %in% names(OsC@meta.data)]

if (length(vars.to.regress) > 0){
cat(paste0("Cell-cycle regression was done on the following data columns: ", paste(vars.to.regress, collapse = ", "), "\n"))
}

OsC@assays$sketch$scale.data <- NULL

OsC <- Seurat::ScaleData(
  OsC,
  vars.to.regress = vars.to.regress,
  features = Seurat::VariableFeatures(OsC),
  assay = Qassay
)



## Here we'll run a PCA analysis on the individual layers in the seurat object without any integration.
## Run on sketched assay
OsC <- Seurat::RunPCA(
  OsC,
  assay = Qassay,
  npcs = Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction.name = "pca.sketch.ES",
  reduction.key = "PCsketchES_"
)

## This now creates clusters and UMAP on the unintegrated samples
OsC <- Seurat::FindNeighbors(
  OsC,
  assay = Qassay,
  dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction = "pca.sketch.ES"
)
# OsC <- Seurat::FindClusters(OsC, resolution = Obio@parameterList$singleCellClusterParameter, cluster.name = "unintegrated_clusters_sketch")
OsC <- Seurat::RunUMAP(
  OsC,
  assay = Qassay,
  dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction = "pca.sketch.ES",
  reduction.name = "umap.sketch.unintegrated.ES",
  reduction.key = "UMAPsketchES_",
  return.model = T
)

dfAdd <- data.frame(OsC@reductions$umap.sketch.unintegrated.ES@cell.embeddings)
names(dfAdd) <- c("UMAPunIntESFW_1", "UMAPunintESFW_2")

OsC <- biologicToolsSC::addDf2seuratMetaData(
obj = OsC,
dfAdd = dfAdd
)

## Review Unintegrated UMAP ##
tag <- "Unintegrated_UMAP_cESFW_Variable_Features_meta_Dataset"
Seurat::Idents(OsC) <- "meta_Dataset"
Seurat::DefaultAssay(OsC) <- Qassay

plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.sketch.unintegrated.ES",
label.size = 2, alpha = 0.5
) + ggplot2::ggtitle(gsub("_", " ", tag)
) #+ ggplot2::theme(legend.position = "none")


tag <- "Unintegrated_UMAP_cESFW_Variable_Features_clusterName"
Seurat::Idents(OsC) <- "clusterName"
Seurat::DefaultAssay(OsC) <- "sketch"

plotList[[tag]] <- Seurat::DimPlot(
  OsC,
  reduction = "umap.sketch.unintegrated.ES",
  label.size = 2,
  alpha = 0.5,
  cols = cols
) + ggplot2::ggtitle(gsub("_", " ", tag)
) #+ ggplot2::theme(legend.position = "none")



## Run Harmony


## Harmony will always be done on all genes in the RNA slot ##
harmony.reg.vars <- c("meta_Dataset")
OsC@assays$RNA$scale.data <- NULL

OsC <- Seurat::ScaleData(
  OsC,
  assay = "RNA",
  vars.to.regress = vars.to.regress,
  features = Seurat::VariableFeatures(OsC)
)

OsC <- harmony::RunHarmony(
    OsC,
    group.by.vars = harmony.reg.vars,
    dims.use = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
    reduction.save = "harmony.sketch.cESFW",
    assay.use = "RNA",
    project.dim = TRUE
)



OsC <- Seurat::FindNeighbors(OsC, dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA, reduction = "harmony.sketch.cESFW")
# OsC <- Seurat::FindClusters(OsC, resolution = Obio@parameterList$singleCellClusterParameter, cluster.name = "unintegrated_clusters_sketch")
OsC <- Seurat::RunUMAP(
  OsC,
  assay = Qassay,
  dims = 1:Obio@parameterList$singleCellSeuratNpcs4PCA,
  reduction = "harmony.sketch.cESFW",
  reduction.name = "umap.harmony.sketch.cESFW",
  reduction.key = "UMAPharmonysketchES_",
  return.model = T
)

## Add UMAP coordinates to Metadata ##
dfAdd <- data.frame(OsC@reductions$umap.harmony.sketch.cESFW@cell.embeddings)
names(dfAdd) <- c("UMAPharmonyES_1", "UMAPharmonyES_2")

OsC <- biologicToolsSC::addDf2seuratMetaData(
  obj = OsC,
  dfAdd = dfAdd
)


tag <- "Harmony_UMAP_Entropy_Sorting_Variable_Features_meta_Dataset"
Seurat::Idents(OsC) <- "meta_Dataset"
Seurat::DefaultAssay(OsC) <- Qassay


plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.harmony.sketch.cESFW",
label.size = 2,
alpha = 0.5
) + ggplot2::ggtitle(gsub("_", " ", tag)
) #+ ggplot2::theme(legend.position = "none")


tag <- "Harmony_UMAP_Entropy_Sorting_Variable_Features_clusterName"
Seurat::Idents(OsC) <- "clusterName"
Seurat::DefaultAssay(OsC) <- Qassay


dfCol <- unique(OsC@meta.data[,c("clusterName", "clusterColor")])

cols <- dfCol$clusterColor
names(cols) <- dfCol$clusterName

plotList[[tag]] <- Seurat::DimPlot(
OsC,
reduction = "umap.harmony.sketch.cESFW",
label.size = 2,
alpha = 0.5,
cols = cols
) +ggplot2::ggtitle(gsub("_", " ", tag)
) #+ ggplot2::theme(legend.position = "none")


## Cluster entropy sorting variable features
pdf("../../../../html_local/report_figures/UMAP_binder.Seurat.sketch.pdf")
plotList[1:4]
dev.off()

pdf("../../../../html_local/report_figures/UMAP_binder.cESFW.sketch.pdf")
plotList[5:8]
dev.off()