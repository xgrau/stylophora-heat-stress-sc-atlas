# Single-cell transcriptomic atlas of heat stress and recovery in Stylophora pistillata  <!-- omit from toc -->

- [Introduction](#introduction)
  - [What you'll find in this repository](#what-youll-find-in-this-repository)
  - [Accessing the raw expression data](#accessing-the-raw-expression-data)
  - [Analyses](#analyses)
    - [Annotation of cell types from the new transcriptomic time-course](#annotation-of-cell-types-from-the-new-transcriptomic-time-course)
    - [Analysis of metacells of the new transcriptomic time-course](#analysis-of-metacells-of-the-new-transcriptomic-time-course)
- [Coda](#coda)


## Introduction

This repository contains code and essential data to reproduce the analysis of our manuscript:

> [**Cell-resolved gene expression dynamics of coral heat stress and recovery (Grau-Bové et al. 2026, bioRxiv)**](XX)

Here, we present single-cell transcriptomic atlas of the transcriptional response to heat stress and recovery in the tropical stony coral *Stylophora pistillata*.

![Picture of *Stylophora pistillata* (left, taken by Shani Levy) and schematic depiction of the experimental time-course of heat stress and recovery used in this study (right)](data/images/timecourse.png)

> Picture of *Stylophora pistillata* (left, taken by Shani Levy) and schematic depiction of the experimental time-course of heat stress and recovery used in this study (right)

### What you'll find in this repository

This repository is organised as follows:

- `results_scatlas/`: results from the scRNA-seq atlas, including differential gene expression analyses along stages in the stress time-course, gene module delineation, etc.
- `scripts/`: supplementary scripts used in this project.
- `data/`: the reference genome and genome annotations used in the project. Any file not included in this repository that is needed for the scripts below can in principle be copied from the folder of the same name in our recent work on comparative single-cell transcriptomics of stony corals: [github.com/sebepedroslab/oculina-coral-sc-atlas](https://github.com/sebepedroslab/oculina-coral-sc-atlas/) ([link to the `data/` subdirectory](https://github.com/sebepedroslab/oculina-coral-sc-atlas/tree/master/data)).

### Accessing the raw expression data

We provide the following data:

- Matrix Market-style UMI matrices (`.mtx.gz`) and cell-level metadata in [`results_scatlas/data`](results_scatlas/data), both for the whole-organism single-cell transcriptome (10x dataset) and the validated alga-positive single-cell transcriptome (MARS-seq).
- Seurat objects with the raw UMI counts and cell-level metadata: [`dat.tsSpis.seurat_final.rds`](results_scatlas/results_tsSpis_metacell_analysis/). Due to space constraints, this object lacks SCT-corrected counts, dimensionality reductions, graphs, etc. The complete object with all slots is available at NCBI's [GSE repository](XXX). You should download it from there and replace the one bundled in this repository.

If you have any queries, feel free to let me know in the [Issues section](https://github.com/sebepedroslab/stylophora-heat-stress-sc-atlas/issues).

### Analyses

#### Annotation of cell types from the new transcriptomic time-course

At this step, we are working with three samples:

- `Spis01` corresponds to our previous *Stylophora pistillata* single-transcriptomic dataset ([Levy, Grau-Bové et al. 2025](https://www.nature.com/articles/s41586-025-09623-6), link to [Github](https://github.com/sebepedroslab/oculina-coral-sc-atlas/)), which is used as reference (`Ref` in `seu$condition`) for cell type annotation, by co-clustering.
- `Spis02` and `Spis03` are the two biological replicates used in this study, each of them containing five stress conditions (in `seu$condition`: `Spi32T00`, `Spi32T06`, `Spi32T48`, `Spi32T7d`, `Spi32Rec`, i.e. control, three stress samples, and recovery).

These steps should be launched from the `results_scatlas` subfolder, and output will go to `results_scatlas/results_tsSpis_metacell_integrate`.

```R
# 0. Object `seu` is a Seurat object with batches split into assays
library("Seurat")
library("SeuratObject")
seu = readRDS("results_tsSpis_metacell_integrate/dat.tsSpis.seurat_input.rds")

# 1. normalise data for marker selection based on the SCT procedure
SeuratObject::DefaultAssay(seu) = "RNA"
seu = Seurat::SCTransform(
    seu,
    do.scale = TRUE, 
    do.center = TRUE,
    return.only.var.genes = TRUE,
    verbose = TRUE
)

# 2. normalise data (for DE analysis down the line)
seu = Seurat::NormalizeData(seu, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 1e4, block.size = 5e3, verbose = FALSE)

# 3. PCA and Harmony integration
seu = Seurat::RunPCA(seu, verbose = FALSE, npcs = 100, reduction.name = "pca")
seu = Seurat::PrepSCTFindMarkers(seu, verbose = FALSE)
seu = Seurat::IntegrateLayers(
    object = seu,
    method = HarmonyIntegration,
    orig.reduction = "pca",
    new.reduction = "pca_integrated_harmony",
    normalization.method = "SCT",
    k.weight = 50,
    verbose = TRUE)
# find num of PCs to use downstream using the perpendicular line method to identify PC variance elbow
seu_pca_var = (seu@reductions$pca@stdev) ^ 2
# seu_pca_var_total = seu@reductions$pca@misc$total.variance
seu_pca_var_total = sum(seu_pca_var)
seu_pca_var_exp = seu_pca_var / seu_pca_var_total
seu_pca_var_exp_cum = cumsum(seu_pca_var_exp)
# select proper number of PCs
seu_num_pcs_v = find_pca_elbow(seu@reductions$pca@stdev)
seu_num_pcs = seu_num_pcs_v["First derivative"]

# 4. Leiden clustering combining Spis01 and Spis02+Spis03, to annotate the latter two samples
seu = Seurat::FindNeighbors(seu, dims = 1:seu_num_pcs, verbose = FALSE, reduction = "pca_integrated_harmony", return.neighbor = FALSE)
seu = Seurat::FindClusters(seu, resolution = 4, cluster.name = "leiden", verbose = TRUE, algorithm = 4, method = "igraph")
seu$leiden = sprintf("lc%03d", seu$leiden)
seu$leiden = factor(seu$leiden)

# 5. Metacell clustering on the combined Spis01 and Spis02+Spis03 dataset
# first, get genes to blacklist (ribosomal)
# list of genes to blacklist
gene_blacklist = list(
	"Spis"   = c(ribosomal = "data/Spis_gene_lists.ribosomal.txt")
)
ribo_genes = read.table(gene_blacklist[[spi]]["ribosomal"], header = FALSE, sep = "\t")[,2]
ribo_genes = as.character(oga_gtv [ribo_genes])
ribo_genes = gsub("_", "-", ribo_genes)
ribo_genes = ribo_genes [ ribo_genes %in% rownames(seu@assays$SCT) ]
seu@meta.data$percent_ribo = Seurat::PercentageFeatureSet(seu, features = ribo_genes, assay = "RNA")

# on corrected counts
seu_mcs_pca_list = sca_seurat_make_metacells(
    seu_object = seu,
    layer = "SCT",
    cell_subset = NULL,
    mc_prefix = "mc",
    run_name = "tmp",
    tmp_dir = "tmp_scdb",
    tmp_dir_rm = FALSE,
    min_mc_size = 10,
    gset_genes_blacklisted = ribo_genes,
    gset_T_tot = 100,
    gset_T_top3 = 2,
    gset_T_szcor = -0.05,
    gset_T_niche = 0.01,
    cgraph_K = 100,
    coclust_p_resamp = 0.75,
    coclust_n_resamp = 100,
    mc_K = 30,
    mc_alpha = 2, 
    verbose = TRUE
)
# assign mcs
seu_mcs_pca_v = seu_mcs_pca_list$assignments
seu@meta.data$metacell = NA
seu@meta.data$metacell = seu_mcs_pca_v [ rownames(seu@meta.data) ]
```

After cross-tabulating the leiden clusters and the integrated metacells, and manually curating the cell type names, we produce the metacell annotation table ([`annot.tsSpis.mcs_curated.csv`](results_scatlas/results_tsSpis_metacell_integrate/annot.tsSpis.mcs_curated.csv)), and an integrated Seurat object ([dat.tsSpis.seurat_integrated.rds](results_scatlas/results_tsSpis_metacell_integrate/dat.tsSpis.seurat_integrated.rds)).

#### Analysis of metacells of the new transcriptomic time-course

After using the reference sample `Spis01` for cell type annotation, we remove it from the UMI matrices and focus only on the transcriptomic time-course samples (`Spis02` and `Spis03`).

1. First, we will create a new set of metacells from the whole-organism time-course (all conditions together). The following script will also create basic visualisations (2D projections, expression heatmaps, etc.). These metacells are used to define the cell type clusters used all through our study, including for example for differential gene expression analysis (see below).

```bash
Rscript s01_metacell_analysis_post_integration.R # output goes to results_scatlas/results_tsSpis_metacell_analysis
# metacell clustering parameters:
# seu_mcs_pca_list = sca_seurat_make_metacells(
#     seu_object = seu,
#     layer = "SCT",
#     cell_subset = NULL,
#     mc_prefix = "mct",
#     tmp_dir = "mapping/scdb_mc_runs",
#     tmp_dir_rm = FALSE,
#     min_mc_size = 10,
#     gset_genes_blacklisted = ribo_genes,
#     gset_T_tot = 100,
#     gset_T_top3 = 2,
#     gset_T_szcor = -0.05,
#     gset_T_niche = 0.01,
#     cgraph_K = 100,
#     coclust_p_resamp = 0.75,
#     coclust_n_resamp = 100,
#     mc_K = 30,
#     mc_alpha = 2, 
#     verbose = TRUE
# )
```

2. Differential gene expression analysis for the cell types defined above.

```bash
# performs DE analysis using Seurat::FindMarkers on various cell populations (individual cell types and cell type groupings)
# results go to results_tsSpis_pairwise_DE
Rscript s02_DE_pairwise.R
```

3. We will create a hierarchical tree of metacells using `BONSAI` and `Sanity`:

```bash
# 1. Run Sanity normalisation:
# results_bonsai_trees/mat.tsSpis.counts.tsv is a matrix with metacell-level gene UMI counts
conda activate bonsai
mkdir -p results_bonsai_trees/sanity_tsSpis_all
Sanity -e 1 -n 20 -f results_bonsai_trees/mat.tsSpis.counts.tsv -d results_bonsai_trees/sanity_tsSpis_all

# 2. Run Bonsai tree search:
bonsai_folder="bonsai_folder" # define your bonsai install folder here
mkdir -p results_bonsai_trees/results_${s}_all
# create config file
python3 ${bonsai_folder}/create_config_file.py --new_yaml_path config_results_${s}_all.yaml --dataset results_${s}_all --data_folder  $(realpath .)/results_bonsai_trees/sanity_${s}_all --verbose True --results_folder $(realpath .)/results_bonsai_trees/results_${s}_all --input_is_sanity_output True --zscore_cutoff 1.0 --nnn_n_randommoves 1000 --nnn_n_randomtrees 20 --use_knn 10
mv ${bonsai_folder}/config_results_${s}_all.yaml results_bonsai_trees/results_${s}_all/config_results_${s}_all.yaml
# run bonsai
mpiexec -n 20 python3 ${bonsai_folder}/bonsai/bonsai_main.py --config_filepath $(realpath .)/results_bonsai_trees/results_${s}_all/config_results_${s}_all.yaml --step all

# 3. Process and paint trees:
Rscript s201_bonsai_process_tree_2026-03-05.R
```

4. We will also create a second set of metacells using cells from the same condition, that will be used only to delineate modules of co-expressed genes with `WGCNA`.

```bash
 # defines new metacell set, output to results_tsSpisRco_metacell_analysis
Rscript s10_gene_modules_make_condition_metacells.R

# creates WGCNA modules, output to results_tsSpisRco_modules
Rscript s11_gene_modules_wgcna.R     

# downstream analysis of WGNCA modules, output to results_tsSpisRco_modules and results_tsSpisRco_modules/tests
# includes functional gene set enrichments (GO analysis, PFAM domain enrichments)
Rscript s12_gene_modules_analysis.R  
```




## Coda

```R
                                     ⣀⡀           
                                 ⠘⢷⣤⣿⡇        
                         ⢰⡗  ⢠⡀⣠⡄ ⠈⣿   ⢀        
                     ⠸⢶⣤⣄⢿⡇  ⠈⣿⠏   ⣿⡀  ⣴⠟⠁       
                         ⠙⠻⣿⣦⡀⢸⡏    ⢹⣇⣼⣏⣀⣀⣠⣤⡦    
                     ⢰⣶⡄  ⠘⢿⣿⣾⣧    ⣼⣿⠟⠉⠉⠉⢉⡀     
            O  o  ⠘⠷⠶⢿⣿⡄   ⠙⠿⣿⣦⣄⡀⣼⣿⠃ ⠰⣦⣀⣸⡇     
       _\_   o        ⠈⣿⣷    ⢀⠈⠛⠿⣿⣿⡏   ⠈⣹⡟  ⣀⣤⣄ 
    \\/  o\ .       ⢠⡶⠟⠻⣿⣧⡀⣰⠏    ⢸⣿⡇ ⣀⣠⣾⣯⣶⣶⣾⡏⠁  
    //\___=             ⠈⠻⣿⣿⣀     ⠸⣿⣷⣿⣿⣿⣯⣉⡉⠉⠙⢷⡄  
        ''                ⠈⠙⢿⣷⣦⣄ ⣠⣾⣿⠋   ⠈⣩⡿⠷⣤    
                         ⠶⠶⣶⡶⠟⠛⠛⢿⣿⡿⠁    ⣰⡟⠁      
                           ⠹⠇    ⣼⣿⠃     ⠉⠁       
                                 ⣿⣿               
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~^^^^^~~~~~~~~~~~~~~~~            
```
