# options
library("future")
options(future.globals.maxSize = 20 * 1e9)
options(java.parameters = "-Xmx8000m")
future::plan()
future::plan("multicore", workers = 24)

# libraries
suppressMessages(source("../scripts/Seurat_functions.R"))
suppressMessages(source("../scripts/Downstream_functions.R"))
suppressMessages(source("../scripts/gene-set-analysis.R"))
suppressMessages(source("../scripts/helper.R"))
suppressMessages(require("Seurat"))
suppressMessages(require("SeuratWrappers"))
graphics.off()


# list of datasets
dat_list = list(
	"tsSpis" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin")
)

# list of conditions per dataset
condition_list = list(
	"tsSpis" = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec")
)


# load orthology
ogm = read.table("../data/orthology_Metazoa/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
oga = read.table("../data/orthology_Anthozoa/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
ogm_gv = dic_from_vecs(names = ogm$gene, terms = ogm$orthogroup_name)
oga_gv = dic_from_vecs(names = oga$gene, terms = oga$orthogroup_name)
ogm_tv = dic_from_vecs(names = ogm$transcript, terms = ogm$orthogroup_name)
oga_tv = dic_from_vecs(names = oga$transcript, terms = oga$orthogroup_name)
oga_gtv = dic_from_vecs(names = oga$transcript, terms = oga$gene)

# list of genes to blacklist
gene_blacklist = list(
	"Spis"   = c(ribosomal = "../data/reference/Spis_gene_lists.ribosomal.txt")
)


for (ddi in names(dat_list)) {

	# get sample info
	spi = dat_list[[ddi]]$species
	sample_set = dat_list[[ddi]]$samples
	reference_set = dat_list[[ddi]]$reference_samples
	reference_id  = dat_list[[ddi]]$reference_id
	nonreference_set = sample_set [ ! sample_set %in% reference_set ]
	condition_v = condition_list[[ddi]]
	
	# recluster id
	ddo = gsub("$", "Rco", ddi)

	# output
	out_fn = sprintf("results_%s_metacell_analysis/", ddo)
	dir.create(out_fn, showWarnings = FALSE)


	## Load annotations ##

	# load gene annotations for this species
	gna_i = ogm [ ogm$species == spi, ]
	gna_p = read.table(sprintf("../data/reference/%s_long.pep.annotations.csv", spi), sep = "\t", col.names = c("transcript","blast","pfam"))
	gna_p$gene = dictionary_t2g(gtf_fn = sprintf("../data/reference/%s_long.annot.gtf", spi), vector_to_fix = gna_p$transcript)
	gna_i = merge(gna_i, gna_p[,c("gene","pfam")], by.x = "gene", by.y = "gene", all.x = TRUE, all.y = TRUE)
	gene_annot = data.frame(gene = gna_i$gene, name = gna_i$orthogroup_name, pfam = gna_i$pfam)
	gene_annot = gene_annot [ !duplicated(gene_annot$gene), ]
	rownames(gene_annot) = gene_annot$gene
	pfa_v = dic_from_vecs(gene_annot$gene, unlist(lapply(gene_annot$pfam, function(v) { paste(unique(unlist(stringr::str_split(v, "/"))), collapse = "/") })))

	# load TF annotations
	gene_annot_tfs = ogm [ grepl(":", ogm$orthogroup_name) & ogm$species == spi, ]
	gene_annot_tfs_v = dic_from_vecs(gene_annot_tfs$gene, gene_annot_tfs$orthogroup_name)
	gene_annot$name [ rownames(gene_annot) %in% gene_annot_tfs$gene ] = paste(gene_annot_tfs_v [ rownames(gene_annot) [ rownames(gene_annot) %in% gene_annot_tfs$gene ] ] , gene_annot$name [ rownames(gene_annot) %in% gene_annot_tfs$gene ], sep = ":")
	gene_annot$is_tf = gene_annot$gene %in% gene_annot_tfs$gene

	# seurat gene dict
	gg_v = dic_from_vecs(gsub("_","-", gna_p$gene), gna_p$gene)

	# gene names from spis, for reference
	message(sprintf("seurat | %s | load annotations, Spis gene names...", ddo))
	gnspis = read.table("../data/reference/Spis_Genes_ncbi_dataset.tsv", header = TRUE, sep = "\t")
	gnspis = gnspis [ !is.na(gnspis$Protein.accession), ]
	gnspis = gnspis [ gnspis$Protein.accession != "", ]
	gnspis$Name = gsub(" ", "_", gnspis$Name)
	gnspis_v = dic_from_vecs(gnspis$Protein.accession, gnspis$Name)


	## Load Seurat ##

	# seurat object with batch info
	message(sprintf("metacell | %s | load Seurat...", ddo))
	seu = readRDS(sprintf("results_%s_metacell_integrate/dat.%s.seurat_sct_processed.rds", ddi, ddi))
	seu$batch_method = factor(seu$batch_method)

	message(sprintf("metacell | %s | load annotated clusters...", ddo))
	ctt = read.table(sprintf("results_%s_metacell_integrate/annot.%s.mcs_curated.csv", ddi, ddi), sep = "\t", header = TRUE, comment.char = "")
	ctt$cell_type = factor(ctt$cell_type, levels = unique(ctt$cell_type))
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)
	ctt_cts_bct_v = dic_from_vecs(ctt$cell_type, ctt$broad_cell_type)
	ctt_mcs_col_v_integrated = dic_from_vecs(ctt$cluster, ctt$color)

	# update metadata
	message(sprintf("metacell | %s | update metadata...", ddo))
	seu@meta.data$cell_type = ctt_mcs_cts_v [ as.character(seu$metacell) ]
	seu@meta.data$color = ctt_cts_col_v [ as.character(seu$cell_type) ]
	
	# remove reference data, and drop cells from discarded metacells
	keep_cells = intersect(
		rownames(seu@meta.data) [ which( seu@meta.data$batch %in% nonreference_set) ],
		rownames(seu@meta.data) [ which( seu@meta.data$metacell %in% ctt$cluster) ]
	)
	message(sprintf("metacell | %s | drop reference set, n=%i cells retained...", ddo, length(keep_cells)))
	seu_f = subset(seu, cells = keep_cells)
	seu = seu_f

	# reset factors
	message(sprintf("metacell | %s | reset factors, store old metacells...", ddo))
	seu@meta.data$cell_type = factor(seu@meta.data$cell_type, levels = unique(ctt$cell_type))
	seu@meta.data$cell_type = droplevels(seu@meta.data$cell_type)
	seu@meta.data$metacell_integrated = droplevels(seu@meta.data$metacell)
	seu@meta.data$metacell = NULL

	# add ribosomal signal
	message(sprintf("prepare | %s | ribosomal genes...", ddo))
	ribo_genes = read.table(gene_blacklist[[spi]]["ribosomal"], header = FALSE, sep = "\t")[,2]
	ribo_genes = as.character(oga_gtv [ribo_genes])
	ribo_genes = gsub("_", "-", ribo_genes)
	ribo_genes = ribo_genes [ ribo_genes %in% rownames(seu@assays$SCT) ]
	seu@meta.data$percent_ribo = Seurat::PercentageFeatureSet(seu, features = ribo_genes, assay = "RNA")

	# on corrected counts
	seu_mcs_pca_v = c()
	for (nni in 1:nlevels(seu@meta.data$condition)) {
		
		cti = levels(seu@meta.data$condition) [nni]
		keep_cells = rownames(seu@meta.data) [ seu@meta.data$condition == cti ]
		seu_i = subset(seu, cells = keep_cells)
		message(sprintf("metacell | %s | make new metacells within %s (n=%i cells)...", ddo, cti, length(keep_cells)))
		
		seu_mcs_pca_list = tryCatch(
			expr = {
				sca_seurat_make_metacells(
					seu_object = seu_i,
					layer = "SCT",
					cell_subset = NULL,
					mc_prefix = sprintf("mcr.%02i.", nni),
					run_name = sprintf("%s_tc_%s", ddo, cti),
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
			},
			error = function(e) { 
				num_old_mcs = nlevels(seu_i$metacell_integrated)
				new_mcs_ids = sprintf("mcr.%02i.%04i", nni, 1:num_old_mcs)
				message(sprintf("ERROR! Too few cells (n=%i), keep previous metacells (n=%i)...", ncol(seu_i), num_old_mcs))
				seu_mcs_pca_list = list()
				seu_mcs_pca_list$assignments = new_mcs_ids [ seu_i$metacell_integrated [ keep_cells ] ]
				names(seu_mcs_pca_list$assignments) = keep_cells
				return(seu_mcs_pca_list)
			}
		)
		
		seu_mcs_pca_v = c(seu_mcs_pca_v, seu_mcs_pca_list$assignments)
		
	}
	
	
	## Create new cell type table ##
	# mapping metacells to reference annotations
	
	# summarised legacy annotations at the metacell level
	xtb = table(seu$metacell, seu$cell_type)
	xtf = xtb / rowSums(xtb)
	xta = data.frame(
		cluster = rownames(xtf),
		annotation_top = apply(xtf, 1, function(v) { names(sort(v, decreasing = TRUE)[1]) }),
		annotation_string = apply(xtf, 1, function(v) {
			vv = sort(v, decreasing = TRUE)
			vv = head(vv [ vv > 0.05 ], 5)
			vs = paste(sprintf("%s(%.2f)", names(vv), vv), collapse = "; ")
		})
	)
	annotation_string_dic = dic_from_vecs(xta$cluster, xta$annotation_string)
	annotation_topctl_dic = dic_from_vecs(xta$cluster, xta$annotation_top)

	# conditions at the metacell level
	xtb = table(seu$metacell, seu$condition)
	xtf = xtb / rowSums(xtb)
	xta = data.frame(
		cluster = rownames(xtf),
		annotation_top = apply(xtf, 1, function(v) { names(sort(v, decreasing = TRUE)[1]) }),
		annotation_string = apply(xtf, 1, function(v) {
			vv = sort(v, decreasing = TRUE)
			vv = head(vv [ vv > 0.05 ], 5)
			vs = paste(sprintf("%s(%.2f)", names(vv), vv), collapse = "; ")
		})
	)
	annotcond_string_dic = dic_from_vecs(xta$cluster, xta$annotation_string)
	annotcond_topctl_dic = dic_from_vecs(xta$cluster, xta$annotation_top)

	# create cell type annotation table
	ctt = data.frame(
		cluster = levels(seu$metacell),
		cell_type = annotation_topctl_dic[ levels(seu$metacell) ],
		color = ctt_cts_col_v [annotation_topctl_dic[ levels(seu$metacell) ]],
		broad_cell_type = ctt_cts_bct_v [annotation_topctl_dic[ levels(seu$metacell) ]],
		cluster_class = "metacell",
		annotation_string = annotation_string_dic [ levels(seu$metacell) ],
		condition_top = annotcond_topctl_dic [ levels(seu$metacell) ],
		condition_string = annotcond_string_dic [ levels(seu$metacell) ]
	)
	ctt$broad_cell_type = factor(ctt$broad_cell_type, levels = unique(ctt$broad_cell_type))
	ctt$cell_type = factor(ctt$cell_type, levels = unique(ctt$cell_type))
	ctt = ctt [ order(ctt$broad_cell_type, ctt$cell_type, ctt$cluster), ]
	write.table(ctt, sprintf("%s/annot.%s.mcs.csv", out_fn, ddo), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)
	ctt_cts_bct_v = dic_from_vecs(ctt$cell_type, ctt$broad_cell_type)

	
	message(sprintf("metacell | %s | get non-orphan...", ddo))
	keep_genes = rownames(seu@assays$RNA$counts)
	keep_genes = keep_genes [ !grepl("orphan", keep_genes) ]

	message(sprintf("metacell | %s | footprints, metacell...", ddo))
	mc_fp = sca_seurat_cell_type_fp(seu_object = seu, cluster = "metacell", data = "RNA", keep_genes = keep_genes)
	mc_counts  = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$metacell, sum) }))
	mc_fracell = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$metacell, function(vv) { 100*sum(vv > 0)/length(vv) } ) } ))
	mc_umifrac = sca_mc_gene_umifrac_noobj(mc_counts, multiplying_factor = 10000)

	# save expression
	saveRDS(mc_fp, sprintf("%s/dat.%s.expression.mcs_fp.rds", out_fn, ddo))
	saveRDS(mc_umifrac, sprintf("%s/dat.%s.expression.mcs_umifrac.rds", out_fn, ddo))
	saveRDS(mc_counts, sprintf("%s/dat.%s.expression.mcs_umicount.rds", out_fn, ddo))
	saveRDS(mc_fracell, sprintf("%s/dat.%s.expression.mcs_fracell.rds", out_fn, ddo))

	
	# end
	message(sprintf("metacell | %s | save object...", ddo))
	saveRDS(seu, sprintf("%s/dat.%s.seurat_final.rds", out_fn, ddo))
	write.table(seu@meta.data, sprintf("%s/dat.%s.cell_metadata.csv", out_fn, ddo), sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)


}

message("All done!")
