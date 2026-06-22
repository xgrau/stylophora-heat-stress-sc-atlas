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

	# output
	out_fn = sprintf("results_%s_metacell_analysis/", ddi)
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
	message(sprintf("seurat | %s | load annotations, Spis gene names...", ddi))
	gnspis = read.table("../data/reference/Spis_Genes_ncbi_dataset.tsv", header = TRUE, sep = "\t")
	gnspis = gnspis [ !is.na(gnspis$Protein.accession), ]
	gnspis = gnspis [ gnspis$Protein.accession != "", ]
	gnspis$Name = gsub(" ", "_", gnspis$Name)
	gnspis_v = dic_from_vecs(gnspis$Protein.accession, gnspis$Name)


	## Load Seurat ##

	# seurat object with batch info
	message(sprintf("metacell | %s | load Seurat...", ddi))
	seu = readRDS(sprintf("results_%s_metacell_integrate/dat.%s.seurat_integrated.rds", ddi, ddi))
	seu$batch_method = factor(seu$batch_method)

	message(sprintf("metacell | %s | load annotated clusters...", ddi))
	ctt = read.table(sprintf("results_%s_metacell_integrate/annot.%s.mcs_curated.csv", ddi, ddi), sep = "\t", header = TRUE, comment.char = "")
	ctt$cell_type = factor(ctt$cell_type, levels = unique(ctt$cell_type))
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)
	ctt_cts_bct_v = dic_from_vecs(ctt$cell_type, ctt$broad_cell_type)

	# update metadata
	message(sprintf("metacell | %s | update metadata...", ddi))
	seu@meta.data$cell_type = ctt_mcs_cts_v [ as.character(seu$metacell) ]
	seu@meta.data$color = ctt_cts_col_v [ as.character(seu$cell_type) ]
	
	# remove reference data, and drop cells from discarded metacells
	keep_cells = intersect(
		rownames(seu@meta.data) [ which( seu@meta.data$batch %in% nonreference_set) ],
		rownames(seu@meta.data) [ which( seu@meta.data$metacell %in% ctt$cluster) ]
	)
	message(sprintf("metacell | %s | drop reference set, n=%i cells retained...", ddi, length(keep_cells)))
	seu_f = subset(seu, cells = keep_cells)
	seu = seu_f

	# reset factors
	message(sprintf("metacell | %s | reset factors, store old metacells...", ddi))
	seu@meta.data$cell_type = factor(seu@meta.data$cell_type, levels = unique(ctt$cell_type))
	seu@meta.data$cell_type = droplevels(seu@meta.data$cell_type)
	seu@meta.data$metacell_integrated = droplevels(seu@meta.data$metacell)
	seu@meta.data$metacell = NULL

	# add ribosomal signal
	message(sprintf("prepare | %s | ribosomal genes...", ddi))
	ribo_genes = read.table(gene_blacklist[[spi]]["ribosomal"], header = FALSE, sep = "\t")[,2]
	ribo_genes = as.character(oga_gtv [ribo_genes])
	ribo_genes = gsub("_", "-", ribo_genes)
	ribo_genes = ribo_genes [ ribo_genes %in% rownames(seu@assays$SCT) ]
	seu@meta.data$percent_ribo = Seurat::PercentageFeatureSet(seu, features = ribo_genes, assay = "RNA")

	# on corrected counts
	message(sprintf("metacell | %s | reset factors, make new metacells...", ddi))
	seu_mcs_pca_list = sca_seurat_make_metacells(
		seu_object = seu,
		layer = "SCT",
		cell_subset = NULL,
		mc_prefix = "mct",
		run_name = sprintf("%s_tc", ddi),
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
		verbose = TRUE
	)
	
	# assign mcs
	seu_mcs_pca_v = seu_mcs_pca_list$assignments
	seu@meta.data$metacell = NA
	seu@meta.data$metacell = seu_mcs_pca_v [ rownames(seu@meta.data) ]

	# cross-tabulation of metacells and cell types
	message(sprintf("metacell | %s | cross-tabulate metacells and cell types...", ddi))
	xtb = table(seu$metacell, seu$cell_type)
	xtf_cts = xtb / rowSums(xtb)
	order_cols = names(sort(apply(xtf_cts,1,function(x) which.max(x))))
	xtf_cts = xtf_cts[order_cols,]
	top_cluster_per_mc = levels(seu$cell_type) [ apply(xtf_cts, 1, which.max) ]
	pp = plot_complex_heatmap(
		xtf_cts,
		color_mat = c("gray95", "skyblue", "dodgerblue3", "midnightblue"),
		cluster_row = FALSE,
		cluster_col = FALSE,
		cell_border = gpar(col = "white", lwd = 1, lty = 1),
		heatmap_border = gpar(col = "black", lwd = 1, lty = 1),
		categories_row = top_cluster_per_mc,
		colors_row = ctt_cts_col_v,
		categories_col = colnames(xtf_cts),
		colors_col = ctt_cts_col_v
	)
	pdf(sprintf("%s/seu.%s.crosstab.cts-metacell.pdf", out_fn, ddi), height = (dim(xtf_cts)[1] / 10) + 5, width = (dim(xtf_cts)[2] / 10) + 5)
	print(pp)
	dev.off()
	
	# provisional order
	seu$metacell = factor(seu$metacell, levels = order_cols)

	## Create new cell type table ##
	
	# metacell-cell type matchings 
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

	# metacell-condition matchings 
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
	write.table(ctt, sprintf("%s/annot.%s.mcs.csv", out_fn, ddi), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)
	ctt_cts_bct_v = dic_from_vecs(ctt$cell_type, ctt$broad_cell_type)


	## Integrate batches ##

	# initial PCA
	message(sprintf("seurat | %s | Seurat initial PCA...", ddi))
	seu = Seurat::RunPCA(seu, verbose = FALSE, npcs = 100, reduction.name = "pca")

	# find new markers
	message(sprintf("seurat | %s | Seurat SCT find markers...", ddi))
	seu = Seurat::PrepSCTFindMarkers(seu, verbose = FALSE)

	# integration with Harmony
	message(sprintf("seurat | %s | Seurat SCT integration...", ddi))
	# split by condition
	seu = split(seu, f = seu$condition)
	seu = Seurat::IntegrateLayers(
		object = seu,
		method = HarmonyIntegration,
		orig.reduction = "pca",
		new.reduction = "pca_integrated_harmony",
		normalization.method = "SCT",
		k.weight = 50,
		verbose = TRUE)
	seu = SeuratObject::JoinLayers(seu)
		
	# normalise data for DE (log normalisation on cell size)
	message(sprintf("prepare | %s | cell size normalization...", ddi))
	SeuratObject::DefaultAssay(seu) = "RNA"
	seu = Seurat::NormalizeData(seu, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 1e4, block.size = 5e3, verbose = FALSE)


	# find num of PCs to use downstream using the perpendicular line method to identify PC variance elbow
	seu_pca_var = (seu@reductions$pca@stdev) ^ 2
	# seu_pca_var_total = seu@reductions$pca@misc$total.variance
	seu_pca_var_total = sum(seu_pca_var)
	seu_pca_var_exp = seu_pca_var / seu_pca_var_total
	seu_pca_var_exp_cum = cumsum(seu_pca_var_exp)

	# select proper number of PCs
	seu_num_pcs_v = find_pca_elbow(seu@reductions$pca@stdev)
	seu_num_pcs = seu_num_pcs_v["Perpendicular line"]
	
	# save PCA variance plot
	pdf(sprintf("%s/seu.%s.pca_var_explained.pdf", out_fn, ddi), height = 6, width = 6)
	plot(seu_pca_var_exp, pch = 19, col = "blue", xlab = "PC", ylab = "Fraction variance explained")
	abline(v = seu_num_pcs, lty = 2, col = "darkblue")
	text(x = seu_num_pcs, y = max(seu_pca_var_exp), sprintf("PC%i", seu_num_pcs))
	title(main = "Variance explained")
	title(sub = sprintf("Total variance = %.2f | Fraction explained at PC%i = %.2f", seu_pca_var_total, seu_num_pcs, seu_pca_var_exp_cum [ seu_num_pcs ]))
	dev.off()

	# report top 20 genes per PC
	seu_pca_loadings = Seurat::Loadings(seu[["pca"]])
	seu_pca_loadings_top = data.frame()
	for (pn in 1:seu_num_pcs) {
		sort_genes = sort(seu_pca_loadings[,pn], decreasing = TRUE)
		names(sort_genes) = gg_v[ names(sort_genes) ]
		sort_genes = sort_genes [ !is.na(names(sort_genes)) ]
		top_genes = c(head(sort_genes, 20), tail(sort_genes, 20))
		seu_pca_loadings_top_pn = data.frame(pc = pn, gene = names(top_genes), gene_name = ogm_gv [ names(top_genes) ], loading = top_genes)
		rownames(seu_pca_loadings_top_pn) = NULL
		seu_pca_loadings_top = rbind(seu_pca_loadings_top, seu_pca_loadings_top_pn)
	}
	write.table(seu_pca_loadings_top, sprintf("%s/seu.%s.pca_var_explained.genes.csv", out_fn, ddi), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)


	## UMAP projection and clusters ##

	# umaps
	message(sprintf("seurat | %s | Seurat SCT integrated UMAPs...", ddi))
	seu = Seurat::RunUMAP(seu, dims = 1:seu_num_pcs, reduction = "pca_integrated_harmony", reduction.name = "umap_integrated", verbose = FALSE, min.dist = 0.3, spread = 1, n.neighbors = 30)

	# nearest neigbours
	message(sprintf("seurat | %s | Seurat SCT integrated nearest neigbours...", ddi))
	seu = Seurat::FindNeighbors(seu, dims = 1:seu_num_pcs, verbose = FALSE, reduction = "pca_integrated_harmony", return.neighbor = FALSE)

	# how much does each component contribute to the umap clustering?
	pdf(sprintf("%s/seu.%s.pca_var_explained.umap.pdf", out_fn, ddi), height = 4, width = 4)
	for (fi in sprintf("PC_%i", 1:seu_num_pcs)) {
		pp = Seurat::FeaturePlot(
			seu,
			cols = c("lightgray","royalblue3"),
			features = fi,
			min.cutoff = "q0",
			max.cutoff = "q90",
			reduction = "umap_integrated",
			raster = FALSE
		)
		print(pp)
	}
	dev.off()


	## Dimensionality reduction ##

	message(sprintf("metacell | %s | plot umap...", ddi))

	# first, calculate medioids
	# cell type centroids
	ct_centroids_d = data.frame(
		umap1 = seu@reductions$umap_integrated@cell.embeddings[,1],
		umap2 = seu@reductions$umap_integrated@cell.embeddings[,2],
		label = seu@meta.data$cell_type)
	ct_centroids_a = aggregate(cbind(ct_centroids_d$umap1,ct_centroids_d$umap2) ~ label, ct_centroids_d, median)
	# metacell centroids
	mc_centroids_d = data.frame(
		umap1 = seu@reductions$umap_integrated@cell.embeddings[,1],
		umap2 = seu@reductions$umap_integrated@cell.embeddings[,2],
		label = seu@meta.data$metacell)
	mc_centroids_a = aggregate(cbind(mc_centroids_d$umap1,mc_centroids_d$umap2) ~ label, mc_centroids_d, median)

	# colors per condition
	coi_colors = viridisLite::mako(n = 9, begin = 0.05, end = 0.95)
	coi_cut_lvs = seu@meta.data$condition
	coi_cut_col = coi_colors [ coi_cut_lvs ]

	# open umap
	pdf(sprintf("%s/seu.%s.umap.pdf", out_fn, ddi), height = 12, width = 12)
	layout(matrix(1:4, nrow = 2, byrow = TRUE))

	# plot integrated, by cell type
	plot(
		seu@reductions$umap_integrated@cell.embeddings[,1], seu@reductions$umap_integrated@cell.embeddings[,2],
		col = "seashell3", pch = 19, cex = 0.5, main = "integrated, by cell type", xlab = "UMAP1", ylab = "UMAP2")
	points(mc_centroids_a[,2], mc_centroids_a[,3], font = 2, col = colorspace::darken(ctt_mcs_col_v[as.character(mc_centroids_a[,1])], 0.4), bg = ctt_mcs_col_v[as.character(mc_centroids_a[,1])], pch = 21)

	# legends
	plot(0,0, xaxt = "n", xlab = "", ylab = "", yaxt = "n", col = NA, axes = FALSE)
	legend("topleft", names(ctt_cts_col_v), col = ctt_cts_col_v, pch = 19, cex = 0.5, title = "cell type", bty = "n", ncol = 2)
	legend("bottomleft", levels(coi_cut_lvs), col = coi_colors, pch = 19, cex = 0.5, title = "condition", bty = "n", ncol = 4)

	layout(1)

	layout(1)
	# plot integrated, by metacell and painted by cell type
	plot(
		seu@reductions$umap_integrated@cell.embeddings[,1], seu@reductions$umap_integrated@cell.embeddings[,2],
		col = seu@meta.data$color, pch = 19, cex = 0.5, main = "integrated, by cell type", xlab = "UMAP1", ylab = "UMAP2")
	text(mc_centroids_a[,2], mc_centroids_a[,3], mc_centroids_a[,1], font = 1, col = colorspace::darken(ctt_mcs_col_v[as.character(mc_centroids_a[,1])], 0.4), cex = 0.4)
	text(ct_centroids_a[,2], ct_centroids_a[,3], ct_centroids_a[,1], font = 2, col = scales::alpha("gray5", 0.7), cex = 0.7)
	title(sub = sprintf("n=%i cells into %i metacells", ncol(seu), nrow(ctt)))

	# colors by condition
	plot(
		seu@reductions$umap_integrated@cell.embeddings[,1], seu@reductions$umap_integrated@cell.embeddings[,2],
		col = coi_cut_col, pch = 19, cex = 0.5, main = "integrated, by condition", xlab = "UMAP1", ylab = "UMAP2")
	text(mc_centroids_a[,2], mc_centroids_a[,3], mc_centroids_a[,1], font = 1, col = "gray15", cex = 0.4)
	text(ct_centroids_a[,2], ct_centroids_a[,3], ct_centroids_a[,1], font = 2, col = scales::alpha("gray5", 0.7), cex = 0.7)
	title(sub = sprintf("n=%i cells into %i metacells", ncol(seu), nrow(ctt)))

	dev.off()


	## Batch effects (conditions) ##

	message(sprintf("metacell | %s | batch effect (conditions)...", ddi))

	# open
	pdf(sprintf("%s/seu.%s.batch_effects.condition.cts.pdf", out_fn, spi), height = 16, width = 24)
	layout(matrix(1:4, ncol = 1))

	# cell types
	xtb = table(seu$cell_type, seu$condition)
	xtf = xtb / rowSums(xtb)
	max_x =  max(100, nrow(xtf))
	b = barplot(t(xtf), col = coi_colors, xlim = c(0.5, max_x), las = 2, ylab = "Fraction cells", main = "Cell types", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])
	b = barplot(t(xtb), col = coi_colors, xlim = c(0.5, max_x), las = 2, ylab = "Number cells", main = "Cell types", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])

	# chisq test
	if(ncol(xtb)>1) {
		pvs = apply(xtb, 1, function(v) { cq = chisq.test(v, p = colSums(xtb) / sum(xtb))$p.value })
		text(x = b, y = rowSums(xtb), sprintf("p=%.1E", pvs), cex = 0.8, col = "gray70", pos = 2, srt = 90, font = 2)
		title(sub = "Chi-square test of batch homogeneity per cell type")
	}

	# legend
	legend("topright", colnames(xtf), fill = coi_colors, cex = 1, ncol = 1, bty = "n")

	# close
	dev.off()

	# metacell
	xtb = table(seu$metacell, seu$condition)
	xtf = xtb / rowSums(xtb)

	# open
	pdf(sprintf("%s/seu.%s.batch_effects.condition.mcs.pdf", out_fn, spi), height = 16, width = (dim(xtf)[1] / 8) + 10)
	layout(matrix(1:4, ncol = 1))

	b = barplot(t(xtf), col = coi_colors, las = 2, ylab = "Fraction cells", main = "Metacells", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])
	b = barplot(t(xtb), col = coi_colors, las = 2, ylab = "Number cells", main = "Metacells", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])

	# legend
	legend("topleft", colnames(xtf), fill = coi_colors, cex = 1, ncol = 1, bty = "n")

	# close
	dev.off()


	## Batch effects (actual batches) ##

	message(sprintf("metacell | %s | batch effect (batches)...", ddi))

	# colors per batch
	bai_colors = viridisLite::turbo(n = nlevels(seu@meta.data[,"batch_method"]), begin = 0.05, end = 0.95)

	# open
	pdf(sprintf("%s/seu.%s.batch_effects.batch.cts.pdf", out_fn, spi), height = 16, width = 24)
	layout(matrix(1:4, ncol = 1))

	# cell types
	xtb = table(seu$cell_type, seu$batch_method)
	xtf = xtb / rowSums(xtb)
	b = barplot(t(xtf), col = bai_colors, xlim = c(0.5, max_x), las = 2, ylab = "Fraction cells", main = "Cell types", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])
	b = barplot(t(xtb), col = bai_colors, xlim = c(0.5, max_x), las = 2, ylab = "Number cells", main = "Cell types", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])

	# chisq test
	if(ncol(xtb)>1) {
		pvs = apply(xtb, 1, function(v) { cq = chisq.test(v, p = colSums(xtb) / sum(xtb))$p.value })
		text(x = b, y = rowSums(xtb), sprintf("p=%.1E", pvs), cex = 0.8, col = "gray70", pos = 2, srt = 90, font = 2)
		title(sub = "Chi-square test of batch homogeneity per cell type")
	}

	# legend
	legend("topright", colnames(xtf), fill = bai_colors, cex = 1, ncol = 1, bty = "n")

	# close
	dev.off()

	# metacell
	xtb = table(seu$metacell, seu$batch_method)
	xtf = xtb / rowSums(xtb)

	# open
	pdf(sprintf("%s/seu.%s.batch_effects.batch.mcs.pdf", out_fn, spi), height = 16, width = (dim(xtf)[1] / 8) + 10)
	layout(matrix(1:4, ncol = 1))

	b = barplot(t(xtf), col = bai_colors, las = 2, ylab = "Fraction cells", main = "Metacells", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])
	b = barplot(t(xtb), col = bai_colors, las = 2, ylab = "Number cells", main = "Metacells", space = 0)
	points(x = b, y = rep(0, length(b)), pch = 22, bg = ctt_cts_col_v[rownames(xtb)], col = ctt_cts_col_v[rownames(xtb)])

	# legend
	legend("topleft", colnames(xtf), fill = bai_colors, cex = 1, ncol = 1, bty = "n")

	# close
	dev.off()


	## Expression table ##

	message(sprintf("metacell | %s | get non-orphan...", ddi))
	keep_genes = rownames(seu@assays$RNA$counts)
	keep_genes = keep_genes [ !grepl("orphan", keep_genes) ]

	message(sprintf("metacell | %s | footprints, metacell...", ddi))
	mc_fp = sca_seurat_cell_type_fp(seu_object = seu, cluster = "metacell", data = "RNA", keep_genes = keep_genes)
	mc_counts  = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$metacell, sum) }))
	mc_fracell = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$metacell, function(vv) { 100*sum(vv > 0)/length(vv) } ) } ))
	mc_umifrac = sca_mc_gene_umifrac_noobj(mc_counts, multiplying_factor = 10000)

	message(sprintf("metacell | %s | footprints, cell type...", ddi))
	ct_fp = sca_seurat_cell_type_fp(seu_object = seu, cluster = "cell_type", data = "RNA", keep_genes = keep_genes)
	ct_counts  = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$cell_type, sum) }))
	ct_fracell = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$cell_type, function(vv) { 100*sum(vv > 0)/length(vv) } ) } ))
	ct_umifrac = sca_mc_gene_umifrac_noobj(ct_counts, multiplying_factor = 10000)

	# save expression
	# footprints
	saveRDS(ct_fp, sprintf("%s/dat.%s.expression.cts_fp.rds", out_fn, ddi))
	saveRDS(mc_fp, sprintf("%s/dat.%s.expression.mcs_fp.rds", out_fn, ddi))
	# umifrac
	saveRDS(ct_umifrac, sprintf("%s/dat.%s.expression.cts_umifrac.rds", out_fn, ddi))
	saveRDS(mc_umifrac, sprintf("%s/dat.%s.expression.mcs_umifrac.rds", out_fn, ddi))
	# umi counts
	saveRDS(ct_counts, sprintf("%s/dat.%s.expression.cts_umicount.rds", out_fn, ddi))
	saveRDS(mc_counts, sprintf("%s/dat.%s.expression.mcs_umicount.rds", out_fn, ddi))
	# cellfrac
	saveRDS(ct_fracell, sprintf("%s/dat.%s.expression.cts_fracell.rds", out_fn, ddi))
	saveRDS(mc_fracell, sprintf("%s/dat.%s.expression.mcs_fracell.rds", out_fn, ddi))


	
	## Plot top markers per cluster (heatmaps) ##
	
	# metacells
	message(sprintf("metacell | %s | expression maps, heatmaps...", ddi))
	top_markers = select_top_markers(mc_fp, matrix_thr = 1.5, n_top_markers = 20, n_markers_rollmean = 4)
	# top_markers = unique(as.character(apply(mc_fp, 2, function(v) { names(head(sort(v, decreasing = TRUE), 20)) } )))
	mc_fp_f = mc_fp[top_markers,ctt$cluster]
	order_rows = rev(names(sort(apply(mc_fp_f,1,function(x) which.max(x)))))
	mc_fp_f = mc_fp_f[order_rows,]
	top_cl_per_gene = colnames(mc_fp_f) [ apply(mc_fp_f, 1, which.max) ]
	rownames(mc_fp_f) = paste(as.character(gg_v [ rownames(mc_fp_f) ]) , ogm_gv [ as.character(gg_v [ rownames(mc_fp_f) ]) ], sep = " | ")
	rownames(mc_fp_f) = stringr::str_trunc(rownames(mc_fp_f), 60)
	pp1 = plot_complex_heatmap(
		mc_fp_f,
		name = "Footprint",
		cluster_row = FALSE,
		cluster_col = FALSE,
		color_min = 1,
		color_max = 8,
		color_mat = c("gray95","orange","orangered2","#520c52"),
		cell_border = gpar(col = NA, lwd = 1, lty = 1),
		heatmap_border = gpar(col = "black", lwd = 1, lty = 1),
		categories_row = top_cl_per_gene,
		colors_row = ctt_mcs_col_v,
		categories_col = colnames(mc_fp_f),
		colors_col = ctt_mcs_col_v,
		fontsize = 5
	)
	pdf(sprintf("%s/seu.%s.markers.top.mcs.pdf", out_fn, ddi), width = 8 + (ncol(mc_fp_f) / 30), height = 10 + (nrow(mc_fp_f) / 20))
	print(pp1)
	dev.off()
	
	
	## Find cluster markers ##

	# find markers for cell types
	SeuratObject::Idents(seu) = seu@meta.data[,"cell_type"]
	mks_cts = data.frame()
	for (loi in levels(seu@meta.data[,"cell_type"])) {
		message(sprintf("seurat | %s | markers cell_type %s...", ddi, loi))
		mki = Seurat::FindMarkers(seu, ident.1 = loi, assay = "RNA", slot = "data", fc.slot = "data", min.pct = 0.05, test.use = "wilcox", min.cells.group = 1)
		mki = mki [ !grepl("orphan", rownames(mki)), ]
		ct_umifrac_i_v = dic_from_vecs(gsub("_", "-", rownames(ct_umifrac)), ct_umifrac[,loi])
		mki$umifrac = sprintf("%.2f", ct_umifrac_i_v [ rownames(mki) ])
		mki$focus_node = loi
		mki$gene = rownames(mki)
		rownames(mki) = NULL
		mks_cts = rbind(mks_cts, mki)
	}
	# dictionary to reconstruct gene names
	mks_cts$gene [ !grepl("orphan", mks_cts$gene) ] = gg_v [ mks_cts$gene ] [ !grepl("orphan", mks_cts$gene) ]
	mks_cts$gene_name = ogm_gv [ mks_cts$gene ]
	mks_cts$is_tf = mks_cts$gene %in% gene_annot_tfs$gene
	mks_cts$pfam = pfa_v [ mks_cts$gene ]
	mks_cts$gene_name_Spis = gnspis_v [ mks_cts$gene ]
	write.table(mks_cts, sprintf("%s/seu.%s.markers.cts.csv", out_fn, ddi), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
	
	# find markers for metacells
	SeuratObject::Idents(seu) = seu@meta.data[,"metacell"]
	mks_mcs = data.frame()
	for (loi in sort(unique(seu@meta.data[,"metacell"]))) {
		message(sprintf("seurat | %s | markers metacell %s...", ddi, loi))
		mki = Seurat::FindMarkers(seu, ident.1 = loi, assay = "RNA", slot = "data", fc.slot = "data", min.pct = 0.05, test.use = "wilcox")
		mki = mki [ !grepl("orphan", rownames(mki)), ]
		mc_umifrac_i_v = dic_from_vecs(gsub("_", "-", rownames(mc_umifrac)), mc_umifrac[,loi])
		mki$umifrac = sprintf("%.2f", mc_umifrac_i_v [ rownames(mki) ])
		mki$focus_node = loi
		mki$gene = rownames(mki)
		rownames(mki) = NULL
		mks_mcs = rbind(mks_mcs, head(mki, 50))
	}
	# dictionary to reconstruct gene names
	mks_mcs$gene [ !grepl("orphan", mks_mcs$gene) ] = gg_v [ mks_mcs$gene ] [ !grepl("orphan", mks_mcs$gene) ]
	mks_mcs$gene_name = ogm_gv [ mks_mcs$gene ]
	mks_mcs$is_tf = mks_mcs$gene %in% gene_annot_tfs$gene
	mks_mcs$pfam = pfa_v [ mks_mcs$gene ]
	mks_mcs$gene_name_Spis = gnspis_v [ mks_mcs$gene ]
	write.table(mks_mcs, sprintf("%s/seu.%s.markers.mcs.csv", out_fn, ddi), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
	

	dev.off()
	

	## Metacell QC ##
	
	message(sprintf("metacell | %s | QC per metacell...", ddi))

	pdf(sprintf("%s/seu.%s.qc_plots.metacell.pdf", out_fn, ddi), height = 20, width = 80)
	layout(matrix(1:6, ncol = 1))

	# first, counts
	# num cells per metacell
	tt_cells_per_mc = table(seu$metacell)[ctt$cluster]
	barplot(tt_cells_per_mc, col = ctt_mcs_col_v[ctt$cluster], cex.names = 0.8, las = 2, ylab = "num cells", main = "Cells per metacell", space = 0)
	# UMI distribution per metacell
	boxplot(nCount_RNA ~ metacell, data = seu@meta.data, col = ctt_mcs_col_v[ctt$cluster], cex.names = 0.8, las = 2, log = "y", ylab = "UMI", main = "UMI per metacell", space = 0)
	# median UMI per metacell
	tt_umim_per_mc = aggregate(nCount_RNA ~ metacell, data = seu@meta.data, median)
	b = barplot(tt_umim_per_mc[,2], names.arg = tt_umim_per_mc[,1], col = ctt_mcs_col_v[ctt$cluster], cex.names = 0.8, las = 2, ylab = "UMI", main = "Median UMI per metacell", space = 0)
	text(b, tt_umim_per_mc[,2], sprintf("%.0f", tt_umim_per_mc[,2]), cex = 0.8, col = "slateblue4", srt = 90)
	# num genes distribution per metacell
	boxplot(nFeature_RNA ~ metacell, data = seu@meta.data, col = ctt_mcs_col_v[ctt$cluster], cex.names = 0.8, las = 2, log = "y", ylab = "num genes", main = "num genes per metacell", space = 0)
	# median num genes per metacell
	tt_gene_per_mc = aggregate(nFeature_RNA ~ metacell, data = seu@meta.data, median)
	b = barplot(tt_gene_per_mc[,2], names.arg = tt_gene_per_mc[,1], col = ctt_mcs_col_v[ctt$cluster], cex.names = 0.8, las = 2, ylab = "num genes", main = "Median num genes per metacell", space = 0)
	text(b, tt_gene_per_mc[,2], sprintf("%.0f", tt_gene_per_mc[,2]), cex = 0.8, col = "slateblue4", srt = 90)

	dev.off()


	## Differentiation status  ##
	
	# run
	cytt = CytoTRACE::CytoTRACE(as.matrix(seu@assays$RNA$counts), ncores = 24, subsamplesize = 1000)
	
	# save
	cyt_d = data.frame(
		cell = rownames(seu@meta.data),
		cytotrace = cytt$CytoTRACE [ rownames(seu@meta.data) ],
		cytotrace_rank = cytt$CytoTRACErank [ rownames(seu@meta.data) ],
		cytotrace_num_genes = cytt$Counts [ rownames(seu@meta.data) ],
		cytotrace_gcs = cytt$GCS [ rownames(seu@meta.data) ],
		metacell = seu@meta.data$metacell,
		cell_type = seu@meta.data$cell_type,
		nFeature_RNA = seu@meta.data$nFeature_RNA
	)
	write.table(cyt_d, sprintf("%s/seu.%s.cytotrace.csv", out_fn, ddi), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
	
	# plot
	pdf(sprintf("%s/seu.%s.cytotrace.pdf", out_fn, ddi), height = 8, width = 20)
	boxplot(cytotrace ~ cell_type, cyt_d, las = 2, col = ctt$color[!duplicated(ctt$cell_type)])
	boxplot(cytotrace ~ metacell, cyt_d, las = 2, col = ctt$color)
	cyt_mcs_v = aggregate(cytotrace ~ metacell, cyt_d, median)
	cyt_mcs_n = aggregate(nFeature_RNA ~ metacell, cyt_d, median)
	col_mcs_v = dic_from_vecs(ctt$cluster, ctt$color)
	plot(cyt_mcs_n[,2], cyt_mcs_v[,2], col = col_mcs_v[cyt_mcs_v[,1]], pch = 19, log = "x", cex = 0.5, ylab = "cytotrace score, median", xlab = "num transcripts, median", main = "Cytotrace per metacell", ylim = c(0,1))
	text(cyt_mcs_n[,2], cyt_mcs_v[,2], cyt_mcs_v[,1], cex = 0.5, col = scales::alpha(colorspace::darken(col_mcs_v[cyt_mcs_v[,1]]), 0.5))
	dev.off()

	# cytotrace object
	saveRDS(cytt, sprintf("%s/dat.%s.cytotrace.rds", out_fn, ddi))
	
	
	## Functional enrichments in markers ##
	
	go_annot = gsa_topgo_load_emapper(emapper_fn = sprintf("../data/reference/%s_ensembl.GO.csv", spi), index_col_GOs = 2)
	pf_annot = gsa_enrichment_load_pfam_list(pfam_architecture_file = sprintf("../data/reference/%s_long.pep.pfamscan_archs.csv", spi))
	names(go_annot) = oga_gtv [ names(go_annot)  ]
	names(pf_annot) = oga_gtv [ names(pf_annot)  ]
	go_annot_list = gsa_topgo_prepare(go_annot)
	
	dir.create(sprintf("%s/tests_cts/", out_fn), showWarnings = FALSE)
	for (cti in levels(seu@meta.data[,"cell_type"])) {

		# get markers
		mki = mks_cts [ mks_cts$focus_node == cti & mks_cts$p_val_adj < 0.01 & mks_cts$avg_log2FC > log2(1.5), ]
		mki_genes = mki$gene
		mki_genes = mki_genes [ !is.na(mki_genes) ]
		bgi_genes = gg_v [rownames(seu)]
		bgi_genes = bgi_genes [ !is.na(bgi_genes) ]

		message(sprintf("functional enrichments | %s, n=%i genes", cti, length(mki_genes)))
		if (length(mki_genes)>0) {
			
			# test domain enrichment
			message(sprintf("functional enrichment %s | %s test pfam...", ddi, cti))
			pf_enrichment_l = gsa_enrichment_hypergeometric_v2(
				annotation = pf_annot,
				genes_fg = mki_genes,
				genes_bg = bgi_genes,
				out_fn = sprintf("%s/tests_cts/test.%s.%s.pfam.csv", out_fn, ddi, make.names(cti)),
				name_fg = make.names(cti)
			)

			# test GOs
			message(sprintf("functional enrichment %s | %s test GOs...", ddi, cti))
			go_enrichment_l = gsa_topgo_enrichment_v2(
				annotation = go_annot,
				# go_annot_object_list = go_annot_list,
				genes_fg = mki_genes,
				genes_bg = bgi_genes,
				out_fn = sprintf("%s/tests_cts/test.%s.%s.topgo.csv", out_fn, ddi, make.names(cti)),
				name_fg = make.names(cti),
				ontologyset = c("BP","MF","CC"),
				tg_test = "fisher",
				tg_algorithm = "elim",
				top_markers = 30,
				nodesize = 10
			)
			
			# integrate GOs and pfam in a single table
			message(sprintf("functional enrichment %s | merge GO+pfam...", ddi, cti))
			gsa_merge_tables_v2(
				main_enrichment = go_enrichment_l[[1]],
				main_mapping = go_enrichment_l[[2]],
				pfam_enrichment = pf_enrichment_l[[1]],
				pfam_mapping = pf_enrichment_l[[2]],
				out_fn = sprintf("%s/tests_cts/test.%s.%s.summary.csv", out_fn, ddi, make.names(cti)),
				extra_annot_dict = ogm_gv
			) 

		}
		
	}


	## Save outputs ##

	# end
	message(sprintf("metacell | %s | save object...", ddi))
	saveRDS(seu, sprintf("%s/dat.%s.seurat_final.rds", out_fn, ddi))
	write.table(seu@meta.data, sprintf("%s/dat.%s.cell_metadata.csv", out_fn, ddi), sep = "\t", col.names = TRUE, row.names = TRUE, quote = FALSE)


}

message("All done!")
