#### Input ####

# libraries
suppressMessages(source("../scripts/Downstream_functions.R"))
suppressMessages(source("../scripts/Seurat_functions.R"))
suppressMessages(source("../scripts/helper.R"))
suppressMessages(source("../scripts/gene-set-analysis.R"))
suppressMessages(library("ape"))
suppressMessages(library("phangorn"))
graphics.off()

# input
out_fn = "results_bonsai_trees/"
dir.create(out_fn, showWarnings = FALSE)
options(future.globals.maxSize = 20 * 1e9)

# orthogroups
message(sprintf("bonsai | orthology info load"))
ogm = read.table("../data/orthology_Metazoa_plus/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
oga = read.table("../data/orthology_Anthozoa_plus/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
oga_gv = dic_from_vecs(names = oga$gene, terms = oga$orthogroup)
ogm_gv = dic_from_vecs(names = ogm$gene, terms = ogm$orthogroup_name)
ogm_gv_seu = dic_from_vecs(names = gsub("_", "-", ogm$gene), terms = ogm$orthogroup_name)
oga_gtv = dic_from_vecs(names = oga$transcript, terms = oga$gene)

dat_list = list(
	"tsSpis" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin")
)

# loop
for (ddi in names(dat_list)) {
	
	spi = dat_list[[ddi]]$species

	# load annotations
	message(sprintf("bonsai | %s load ctt", ddi))
	ctt = read.table(sprintf("results_%s_metacell_analysis/annot.%s.mcs.csv", ddi, ddi), header = TRUE, comment.char = "", sep = "\t")
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	if (is.null(ctt$condition_top)) ctt$condition_top = ctt$condition
	if (is.null(ctt$condition)) ctt$condition_top = "none"
	ctt_mcs_coi_v = dic_from_vecs(ctt$cluster, ctt$condition_top)
	ctt_mcc_col_v = dic_from_vecs(sprintf("%s | %s | %s",ctt$cluster, ctt_mcs_cts_v[ctt$cluster], ctt_mcs_coi_v[ctt$cluster]), ctt$color)
	
	# load seurat
	message(sprintf("bonsai | %s load seu", ddi))
	seu = readRDS(sprintf("results_%s_metacell_analysis/dat.%s.seurat_final.rds", ddi, ddi))
	SeuratObject::DefaultAssay(seu) = "RNA"
	# seu = Seurat::NormalizeData(seu)
	# SeuratObject::Idents(seu) = seu@meta.data[,"metacell"]
	# mc_fp	
	mc_fp = readRDS(sprintf("results_%s_metacell_analysis/dat.%s.expression.mcs_fp.rds", ddi, ddi))

	# load gene annotations for this species
	message(sprintf("bonsai | %s load gene annots", ddi))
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


	## Load and plot bonsai tree ##

	tri = "all"
	message(sprintf("bonsai | %s load tree: %s", ddi, tri))
	nwk_fn = list.files(path = sprintf("results_bonsai_trees/results_%s_%s/", ddi, tri), pattern = "final_bonsai_zscore.*", full.names = TRUE)
	phy = ape::read.tree(sprintf("%s/tree.nwk", nwk_fn))
	phy_mod = phy
	phy_mod$tip.label = sprintf("%s | %s | %s", phy_mod$tip.label, ctt_mcs_cts_v[phy_mod$tip.label], ctt_mcs_coi_v[ctt$cluster])

	# plot tree
	plot_height = ceiling(length(phy$tip.label) / 6 + 4)
	pdf(sprintf("%s/bonsai.%s_%s.tree.pdf", out_fn, ddi, tri), height = plot_height, width = 2 + (plot_height / 2))
	# phylogram
	ape::plot.phylo(phy_mod, tip.color = colorspace::darken(ctt_mcs_col_v[phy$tip.label], 0.1), font = 2, underscore = TRUE, type = "phylo", main = sprintf("bonsai %s, %s genes", spi, tri))
	ape::tiplabels(text = rep("", length(phy_mod$tip.label)), cex = 1, col = colorspace::darken(ctt_mcs_col_v[phy$tip.label], 0.1), frame = "none", font = 2, pch = 20)
	ape::add.scale.bar()
	# with conditions
	ape::plot.phylo(phy_mod, font = 2, underscore = TRUE, type = "phylo", main = sprintf("bonsai %s, %s genes", spi, tri), show.tip.label = FALSE, use.edge.length = FALSE, show.node.label = TRUE)
	ape::tiplabels(text = rep("", length(phy_mod$tip.label)), cex = 5, col = colorspace::darken(ctt_mcs_col_v[phy$tip.label], 0.1), frame = "none", font = 2, pch = 20)
	tt = table(seu@meta.data$metacell, seu@meta.data$condition)[phy$tip.label,]
	ttf = tt / rowSums(tt)
	ape::tiplabels(thermo = ttf, piecol = c("cadetblue2","darkgoldenrod1","chocolate1","brown2","dodgerblue3"), frame = "none", font = 2, cex = 0.2, horiz = TRUE, offset = 4, height = 0.8)
	ape::add.scale.bar()
	dev.off()


	## Flatten based on markers ##
	
	key_tips = "metacell" 

	# color dictionary (modified)
	ctt_mcs_col_v_dark = colorspace::darken(ctt_mcs_col_v, 0.1)
	names(ctt_mcs_col_v_dark) = names(ctt_mcs_col_v)
	
	# for all markers 
	message(sprintf("bonsai | %s flatten %s, all markers", ddi, tri))
	phy_mks = sca_seurat_tree_flatten(
		seu_object = seu,
		seu_phylo = phy,
		fp = mc_fp,
		fp_thr_fg = 1.5,
		fp_thr_bg = 1.1,
		fp_consistency_fraction_fg = 0.7,
		fp_consistency_fraction_bg = 0.7,
		min_markers_per_node = 10,
		tip_color_dictionary = ctt_mcs_col_v_dark,
		background_is = "sister",
		key_tips = key_tips,
		key_to_annotate = "cell_type",
		assay = "RNA",
		slot = "data",
		test = "wilcox",
		min_pct = 0.01,
		pval_thr = 1e-3,
		fc_thr = 1.5,
		do_make_node_labels = FALSE,
		verbose = FALSE,
		output_file = sprintf("%s/bonsai.%s_%s.all.tree_flat.pdf", out_fn, ddi, tri))
		
	write.table(phy_mks$nodes_support_expanded, sprintf("%s/bonsai.%s_%s.all.tree_flat.node_annot_expanded.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)
	write.table(phy_mks$nodes_support, sprintf("%s/bonsai.%s_%s.all.tree_flat.node_annot.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)
	write.table(phy_mks$markers_per_bipartition, sprintf("%s/bonsai.%s_%s.all.tree_flat.node_markers.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)

	# for tfs markers 
	message(sprintf("bonsai | %s flatten %s, tfs markers", ddi, tri))
	phy_mks_tfs = sca_seurat_tree_flatten(
		seu_object = seu,
		seu_phylo = phy,
		fp = mc_fp,
		feature_subset = gsub("_","-", names(gene_annot_tfs_v)),
		fp_thr_fg = 1.5,
		fp_thr_bg = 1.1,
		fp_consistency_fraction_fg = 0.7,
		fp_consistency_fraction_bg = 0.7,
		min_markers_per_node = 2,
		tip_color_dictionary = ctt_mcs_col_v_dark,
		background_is = "sister",
		key_tips = key_tips,
		key_to_annotate = "cell_type",
		assay = "RNA",
		slot = "data",
		test = "wilcox",
		min_pct = 0.01,
		pval_thr = 1e-3,
		fc_thr = 1.5,
		do_make_node_labels = FALSE,
		verbose = FALSE,
		output_file = sprintf("%s/bonsai.%s_%s.tfs.tree_flat.pdf", out_fn, ddi, tri))
		
	write.table(phy_mks_tfs$nodes_support_expanded, sprintf("%s/bonsai.%s_%s.tfs.tree_flat.node_annot_expanded.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)
	write.table(phy_mks_tfs$nodes_support, sprintf("%s/bonsai.%s_%s.tfs.tree_flat.node_annot.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)
	write.table(phy_mks_tfs$markers_per_bipartition, sprintf("%s/bonsai.%s_%s.tfs.tree_flat.node_markers.tsv", out_fn, ddi, tri), sep = "\t", row.names = FALSE, quote = FALSE)
	
	
	# Check composition heterogeneity per node
	
	phy = phy_mks$phylo
	list_labels = c(phy$tip.label, phy$node.label)
	list_descendants = phangorn::Descendants(phy, type = "tips")
	names(list_descendants) = list_labels
	nodes_to_test = phy$node.label
	node_median_entropy = c()
	for (noi in nodes_to_test) {
		ttl = list_labels[ list_descendants[[noi]] ]
		tti = tt [ ttl , ]
		node_median_entropy_i = median(apply(tti, 1, function(vv) {
			vvv = as.character(unlist(sapply(names(vv), function(vvv) rep(vvv, vv[vvv]))))
			vvv = factor(vvv, levels = names(vv))
			posterior::entropy(vvv)
		}))
		# DescTools::Entropy(vv, base = 2) ))
		node_median_entropy = c(node_median_entropy, node_median_entropy_i)
	}
	names(node_median_entropy) = nodes_to_test
	node_median_entropy_inverse = 1 / node_median_entropy
	
	# plot tree
	plot_height = ceiling(length(phy$tip.label) / 6 + 4)
	pdf(sprintf("%s/bonsai.%s_%s.tree.condition_entropy.pdf", out_fn, ddi, tri), height = plot_height, width = 2 + (plot_height / 10))
	# with conditions
	ape::plot.phylo(phy, font = 2, underscore = TRUE, type = "phylo", main = sprintf("bonsai %s, %s genes", spi, tri), show.tip.label = TRUE, use.edge.length = FALSE, show.node.label = FALSE, node.depth = 2)
	ape::tiplabels(cex = 2.5, col = ctt_mcs_col_v[phy$tip.label], frame = "none", font = 2, pch = 20)
	tt = table(seu@meta.data$metacell, seu@meta.data$condition)[phy$tip.label,]
	ttf = tt / rowSums(tt)
	ape::tiplabels(thermo = ttf, piecol = c("cadetblue2","darkgoldenrod1","chocolate1","brown2","dodgerblue3"), frame = "none", font = 2, cex = 0.2, horiz = TRUE, offset = 0.8, height = 0.9, width = 0.75)
	ape::nodelabels(col = "indianred3", bg = "indianred1", pch = 21, cex = pmin(sqrt(node_median_entropy) * 4, 5))
	ape::nodelabels(sprintf("%s\ne=%.2f", names(node_median_entropy), node_median_entropy), col = "indianred4", cex = 1, frame = "none")
	dev.off()


}

