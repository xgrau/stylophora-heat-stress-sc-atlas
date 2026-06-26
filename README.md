# Single-cell transcriptomic atlas of heat stress and recovery in Stylophora pistillata  <!-- omit from toc -->

- [Introduction](#introduction)
  - [What you'll find in this repository](#what-youll-find-in-this-repository)
  - [Accessing the raw expression data](#accessing-the-raw-expression-data)
- [Single-cell transcriptomic analysis](#single-cell-transcriptomic-analysis)
  - [Annotation of cell types in the heat stress transcriptomic time-course](#annotation-of-cell-types-in-the-heat-stress-transcriptomic-time-course)
  - [Analysis of metacells of the heat stress time-course](#analysis-of-metacells-of-the-heat-stress-time-course)
  - [Annotation the alga-validated transcriptomic stress time-course (MARS-seq)](#annotation-the-alga-validated-transcriptomic-stress-time-course-mars-seq)
- [Comparative genomic analysis](#comparative-genomic-analysis)
  - [LePin gene phylogeny](#lepin-gene-phylogeny)
  - [Whole-genome alignments](#whole-genome-alignments)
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
- `results_genomic_analysis`: results from comparative genomic analyses (whole-genome analyses, gene phylogenetics...)
- `scripts/`: supplementary scripts used in this project.
- `data/`: the reference genome and genome annotations used in the project. Any file not included in this repository that is needed for the scripts below can in principle be copied from the folder of the same name in our recent work on comparative single-cell transcriptomics of stony corals: [github.com/sebepedroslab/oculina-coral-sc-atlas](https://github.com/sebepedroslab/oculina-coral-sc-atlas/) ([link to the `data/` subdirectory](https://github.com/sebepedroslab/oculina-coral-sc-atlas/tree/master/data)).

### Accessing the raw expression data

We provide the following data:

- Matrix Market-style UMI matrices (`.mtx.gz`) and cell-level metadata in [`results_scatlas/data`](results_scatlas/data), both for the whole-organism single-cell transcriptome (10x dataset) and the validated alga-positive single-cell transcriptome (MARS-seq).
- Seurat objects with the raw UMI counts and cell-level metadata: [`dat.tsSpis.seurat_final.rds`](results_scatlas/results_tsSpis_metacell_analysis/). Due to space constraints, this object lacks SCT-corrected counts, dimensionality reductions, graphs, etc.; the complete object can be re-created using the [`results_scatlas/s01_metacell_analysis_post_integration.R`](results_scatlas/s01_metacell_analysis_post_integration.R) script provided here.

If you have any queries, feel free to let me know in the [Issues section](https://github.com/sebepedroslab/stylophora-heat-stress-sc-atlas/issues).

## Single-cell transcriptomic analysis

### Annotation of cell types in the heat stress transcriptomic time-course

At this step, we are working with three single-cell RNA-seq samples, all of them generated from whole-organism samples using 10x:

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
seu_num_pcs_v = find_pca_elbow(seu@reductions$pca@stdev)  # from ../scripts/helper.R script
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

### Analysis of metacells of the heat stress time-course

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
Rscript s03_bonsai_analyse_tree.R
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

5. Batch effect testing with `scCODA` and `pertpy`:

```bash
python s04_sccoda_batch_effects.py
```

### Annotation the alga-validated transcriptomic stress time-course (MARS-seq)

We comapred the cell transcriptomes from the alga-validated heat stress time-course to the annotated whole-organism time-course, to validate annotations and assign cell type labels. 

1. Annotation of cell transcriptomes using `Seurat::FindTransferAnchors` and `Seurat::TransferData`:

```R
# 1. Anchors analysis for validation and annotation. 
# output to results_tsSpis_alga_positive_validation/
# load alga-validated dataset
seu_h = readRDS("data/dat.tsSymSpi.alga.seurat_umis.rds")
# reference dataset (whole-organism timecourse)
seu_r = readRDS("results_tsSpis_alga_positive_validation/dat.tsSpis.seurat_final.rds")

# normalise counts
seu_h = Seurat::NormalizeData(seu_h)
seu_r = Seurat::NormalizeData(seu_r)

# find anchors
seu_num_pcs_v = find_pca_elbow(seu_r@reductions$pca@stdev) # from ../scripts/helper.R script
seu_num_pcs = seu_num_pcs_v["First derivative"]
seu_anchors = Seurat::FindTransferAnchors(
	reference = seu_r,
	query = seu_h,
	dims = 1:seu_num_pcs,
	reduction = "pcaproject",
	normalization.method = "LogNormalize",
	n.trees = 100,
	reference.reduction = "pca")

# transfer data
seu_h_transfer_ct = Seurat::TransferData(anchorset = seu_anchors, refdata = seu_r$cell_type, dims = 1:seu_num_pcs, n.trees = 100)
seu_h@meta.data$cell_type = factor(seu_h_transfer_ct$predicted.id, levels = levels(seu_r$cell_type))
seu_h@meta.data$cell_type_score = seu_h_transfer_ct$prediction.score.max

# filter
seu_h_d = seu_h@meta.data
seu_h_d_f = seu_h_d [ seu_h_d$cell_type_score >= ass_thr,  ]
```

2. Metacell clustering:

```R
# load 
seu = readRDS("results_tsSpis_alga_positive_analysis/dat.tsSymSpi.seurat_final.rds")

# run metacell
seu_mcs_pca_list = sca_seurat_make_metacells(
	seu_object = seu,
	layer = "RNA",
	cell_subset = NULL,
	mc_prefix = "mcma",
	run_name = "tmp",
	tmp_dir = "mapping/scdb_mc_runs",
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
	verbose = FALSE
)

# save metacells
seu_mcs_pca_v = seu_mcs_pca_list$assignments
seu@meta.data$metacell = NA
seu@meta.data$metacell = seu_mcs_pca_v [ rownames(seu@meta.data) ]
```

## Comparative genomic analysis

### LePin gene phylogeny

Phylogenetic tree of *LePin*, a *Xenia* sp C-type lectin related to symbiont acquisition (from [Hu et al. 2023](https://www.nature.com/articles/s41564-023-01397-9)).

```bash
# run from results_genomic_analysis
# from Anthozoa orthology, we know LePin it has dozens of paralogs in scleractinians:
# OG:016114	Xesp	Xesp_002591	Xesp_002591-T1	LePin	
mkdir -p results_gene_trees_lepin
fgrep "OG:016114" ../data/orthology_Anthozoa/orthogroup_conservation.csv | cut -f 4 > results_gene_trees_lepin/hits.anthozoaogdb.txt
cat ../data/orthology_Anthozoa/dataset/*fasta > data/seq_Anthozoa.fasta
esl-sfetch --index data/seq_Anthozoa.fasta
esl-sfetch -f data/seq_Anthozoa.fasta results_gene_trees_lepin/hits.anthozoaogdb.txt > results_gene_trees_lepin/hits.anthozoaogdb.fasta
# align
bash qsub_alignment.sh results_gene_trees_lepin/hits.anthozoaogdb.fasta 20
# pfamscan domains
cat ../data/reference/*pfamscan_archs.csv | fgrep -w -f results_gene_trees_lepin/hits.anthozoaogdb.txt - > results_gene_trees_lepin/hits.anthozoaogdb.pfamscan.csv
```

### Whole-genome alignments

Whole-genome analysis of Pocilloporidae corals using Cactus and the HAL toolkit, and PHAST for PhyloP and PhastCons calculations. To run from `results_genomic_analysis`.

```bash
source <path to CACTUS>/cactus-bin-v3.0.1/venv-cactus-v3.0.1/bin/activate

# results_wga_Pocilloporidae/index_cactus.Pocilloporidae_br.txt is a cactus index with a guide tree with branch lengths
cat results_wga_Pocilloporidae/index_cactus.Pocilloporidae_br.txt 
# ((Madsen:0.0406808,Madaur:0.0403903)Madracis:0.0898122,((((Pocmea:0.0269464,Pocgra:0.00978632)PocN6:0.0061164,Pocver:0.00586116)PocN5:0.00461849,Pocdam:0.0239541)Pocillopora:0.0467004,(Spis:0.00266905,Spisaq:0.0194564)Stylophora:0.0527037)StyPoc:0.0898122)Pocilloporidae;
# Spis    ../data/reference/Spis_gDNA.fasta
# Spisaq  ../data/reference/Spisaq_gDNA.fasta
# Pocdam  ../data/reference/Pocdam_gDNA.fasta
# Pocver  ../data/reference/Pocver_gDNA.fasta
# Pocgra  ../data/reference/Pocgra_gDNA.fasta
# Pocmea  ../data/reference/Pocmea_gDNA.fasta
# Madaur  ../data/reference/Madaur_gDNA.fasta
# Madsen  ../data/reference/Madsen_gDNA.fasta
# check SM for data sources for the genomes

# run cactus for WGA
cactus results_wga_Pocilloporidae/results_wga_cactus_Pocilloporidae_br results_wga_Pocilloporidae/index_cactus.Pocilloporidae_br.txt results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal  --maxCores 24

# hal to MAF
mkdir -p results_wga/results_alignments_Pocilloporidae/
hal2maf results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.root.maf
hal2maf --refGenome Spis results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.Spis.maf

# Various summary results
halStats results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.stats.txt
halSummarizeMutations results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.stats.summary_mutations.txt
halLodExtract results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal results_wga_Pocilloporidae/cactus_Pocilloporidae_br.subsample_100bp.hal 100
halPctId results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal Spis > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.stats.pid.Spis.txt

# Extract ancestral repetitive regions, mapping from extant species of reference to ancestor, and back to reference species 
r=Spis ; q=Pocilloporidae
bioawk -c gff '{print $1,$4-1,$5-1}' ../data/reference/Spis.TE.all.gff3  | sed "s/;.*//" |sed "s/ID=//" > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${r}.bed
halLiftover results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal ${r} results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${r}.bed ${q} results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${q}.from_${r}.bed
halLiftover results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal ${q} results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${q}.from_${r}.bed ${r} results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${r}.from_${q}.bed
# get ancestral repeats of minimal lenght (100bp)
awk '$3-$2 > 100' results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${r}.from_${q}.bed > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_${r}.from_${q}.filtered.bed

# Get alignment coverage (number of alignments and number of aligned species per region)
halCoverage results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal Spis > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.coverage.ref_Spis.bed

# phyloP 
# first, train neutral model based on ancestral repeats of sufficient length
halPhyloPTrain.py --precision HIGH --substMod SSREV --no4d results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal Spis results_wga_Pocilloporidae/cactus_Pocilloporidae_br.repetitive_regions.ref_Spis.from_Pocilloporidae.filtered.bed results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_neutral.out.mod 
# second, train conservation model based on CDS sequences
bioawk -c gff '$3 == "CDS" {print $1,$4-1,$5-1}' ../data/reference/Spis_long.annot.gtf | awk '$3-$2 > 100' > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.cds_regions.ref_Spis.filtered.bed
halPhyloPTrain.py --precision HIGH --substMod SSREV --no4d results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal Spis results_wga_Pocilloporidae/cactus_Pocilloporidae_br.cds_regions.ref_Spis.filtered.bed results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_conserved.out.mod 
# then run phylop scoring
halPhyloPMP.py results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal Spis results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_neutral.out.mod results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.ref_Spis.wig


# phastCons
# train conserved/nonconserved models from whole alignment, starting from neutral model above
# this gives two models, *cons.mod and *noncons.mod, which are then used to score each chromosome (loop below)
phastCons --target-coverage 0.25 --expected-length 12 --estimate-trees results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_phastcons --msa-format MAF results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.Spis.maf results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_neutral.out.mod --no-post-probs
# run on individual chromosmes, and concatenate
for c in $(cut -f1 ../data/reference/Spis_gDNA.fasta.fai) ; do
hal2maf --refGenome Spis --refSequence ${c} results_wga_Pocilloporidae/cactus_Pocilloporidae_br.hal results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.Spis.chrom.${c}.maf
phastCons --target-coverage 0.25 --expected-length 12 --msa-format MAF results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.Spis.chrom.${c}.maf results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_phastcons.cons.mod,results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phylop.model_phastcons.noncons.mod | sed "s/(null)/${c}/" && rm results_wga_Pocilloporidae/cactus_Pocilloporidae_br.node.Spis.chrom.${c}.maf
done > results_wga_Pocilloporidae/cactus_Pocilloporidae_br.phastcons.ref_Spis.twomodtrain.wig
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
