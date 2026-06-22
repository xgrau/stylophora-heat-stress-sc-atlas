# libraries
suppressMessages(source("../scripts/Gene_module_functions.R"))
suppressMessages(source("../scripts/Downstream_functions.R"))
suppressMessages(source("../scripts/Seurat_functions.R"))
suppressMessages(source("../scripts/gene-set-analysis.R"))
suppressMessages(source("../scripts/helper.R"))
suppressMessages(require("Seurat"))
suppressMessages(require("SeuratWrappers"))
graphics.off()

# list of datasets
dat_list = list(
	"tsSpisRco" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin")
)

# list of conditions per dataset
condition_list = list(
	"tsSpisRco" = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec")
)

# load orthology
ogm = read.table("../data/orthology_Metazoa/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
oga = read.table("../data/orthology_Anthozoa/orthogroup_conservation.csv", sep = "\t", header = TRUE, quote = "")
ogm_gv = dic_from_vecs(names = ogm$gene, terms = ogm$orthogroup_name)
oga_gv = dic_from_vecs(names = oga$gene, terms = oga$orthogroup_name)
ogm_tv = dic_from_vecs(names = ogm$transcript, terms = ogm$orthogroup_name)
oga_tv = dic_from_vecs(names = oga$transcript, terms = oga$orthogroup_name)
oga_gtv = dic_from_vecs(names = oga$transcript, terms = oga$gene)
# for extra annotations
ogm_gv_hh = ogm_gv
names(ogm_gv_hh) = gsub("_","-" , names(ogm_gv_hh))


for (ddi in names(dat_list)) {

	# get sample info
	spi = dat_list[[ddi]]$species
	sample_set = dat_list[[ddi]]$samples
	reference_set = dat_list[[ddi]]$reference_samples
	reference_id  = dat_list[[ddi]]$reference_id
	nonreference_set = sample_set [ ! sample_set %in% reference_set ]
	condition_v = condition_list[[ddi]]

	## Load annotations ##

	# ct annots
	message(sprintf("seurat | %s | load ct annots...", ddi))
	ctt = read.table(sprintf("results_%s_metacell_analysis/annot.%s.mcs.csv", ddi, ddi), sep = "\t", header = TRUE, comment.char = "")
	ctt$cell_type = factor(ctt$cell_type, levels = unique(ctt$cell_type))
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)

	# load gene annotations for this species
	message(sprintf("seurat | %s | load annotations...", ddi))
	gna_i = ogm [ ogm$species == spi, ]
	gna_p = read.table(sprintf("../data/reference/%s_long.pep.annotations.csv", spi), sep = "\t", col.names = c("transcript","blast","pfam"))
	gna_p$gene = dictionary_t2g(gtf_fn = sprintf("../data/reference/%s_long.annot.gtf", spi), vector_to_fix = gna_p$transcript)
	gna_i = merge(gna_i, gna_p[,c("gene","pfam")], by.x = "gene", by.y = "gene", all.x = TRUE, all.y = TRUE)
	gene_annot = data.frame(gene = gna_i$gene, name = gna_i$orthogroup_name, pfam = gna_i$pfam)
	gene_annot = gene_annot [ !duplicated(gene_annot$gene), ]
	rownames(gene_annot) = gene_annot$gene
	pfa_v = dic_from_vecs(gene_annot$gene, unlist(lapply(gene_annot$pfam, function(v) { paste(unique(unlist(stringr::str_split(v, "/"))), collapse = "/") })))
	
	# load TF annotations
	message(sprintf("seurat | %s | load annotations, TFs...", ddi))
	gene_annot_tfs = ogm [ grepl(":", ogm$orthogroup_name) & ogm$species == spi, ]
	gene_annot_tfs_v = dic_from_vecs(gene_annot_tfs$gene, gene_annot_tfs$orthogroup_name)
	gene_annot$name [ rownames(gene_annot) %in% gene_annot_tfs$gene ] = paste(gene_annot_tfs_v [ rownames(gene_annot) [ rownames(gene_annot) %in% gene_annot_tfs$gene ] ] , gene_annot$name [ rownames(gene_annot) %in% gene_annot_tfs$gene ], sep = ":")
	gene_annot$is_tf = gene_annot$gene %in% gene_annot_tfs$gene
	
	# annotations
	message(sprintf("seurat | %s | load annotations, GO and Pfam...", ddi))
	go_annot = gsa_topgo_load_emapper(emapper_fn = sprintf("../data/reference/%s_ensembl.GO.csv", spi), index_col_GOs = 2)
	pf_annot = gsa_enrichment_load_pfam_list(pfam_architecture_file = sprintf("../data/reference/%s_long.pep.pfamscan_archs.csv", spi))
	names(go_annot) = oga_gtv [ names(go_annot)  ]
	names(pf_annot) = oga_gtv [ names(pf_annot)  ]
	go_annot_list = gsa_topgo_prepare(go_annot)

	# seurat gene dict
	gg_v = dic_from_vecs(gsub("_","-", gna_p$gene), gna_p$gene)

	# output
	out_fn = sprintf("results_%s_modules", ddi)
	inp_fn = sprintf("results_%s_metacell_analysis/", ddi)
	dir.create(out_fn, showWarnings = FALSE, recursive = TRUE)

	# reload seurat
	message(sprintf("wgcna | %s | load object...", ddi))
	seu = readRDS(sprintf("%s/dat.%s.seurat_final.rds", inp_fn, ddi))
	mc_fp = readRDS(sprintf("%s/dat.%s.expression.mcs_fp.rds", inp_fn, ddi))
	mc_uf = readRDS(sprintf("%s/dat.%s.expression.mcs_umifrac.rds", inp_fn, ddi))
	mc_wgcna_gmods = readRDS(sprintf("%s/gmod.%s.wgcna.memberships.rds", out_fn, ddi))
	mc_wgcna_me = readRDS(sprintf("%s/gmod.%s.wgcna.ME.rds", out_fn, ddi))
	
	# conditions
	conditions_i = condition_list[[ddi]]
	conditions_i = conditions_i [ conditions_i != "Ref" ]
		
	# metacell annotations	
	message(sprintf("wgcna | %s | load mc data...", ddi))
	if (is.null(ctt$condition_top)) {
		ctt$condition_top = ctt$condition
	}
	ctt$condition_top = factor(ctt$condition_top, levels = conditions_i)
	
	# condition color
	coi_col_v = viridisLite::mako(n = length(conditions_i), begin = 0.05, end = 0.95)
	names(coi_col_v) = conditions_i
	coi_col_v = coi_col_v [ !is.na(names(coi_col_v)) ]
	ctt$condition_color = coi_col_v [ ctt$condition_top ]
	
	# dictionaries of colors
	ctt_mcs_cts_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_mcs_coi_col_v = dic_from_vecs(ctt$cluster, ctt$condition_color)
	cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)


	# order metacells within cell type be condition factor
	# xtb = table(seu$metacell, seu$condition)
	# xtf = xtb / rowSums(xtb)
	ctt$cell_type_short = as.character(ctt$cell_type)
	ctt$cell_type_short [ grepl("neuron_", ctt$cell_type_short) ] = "neuron"
	ctt$cell_type_short [ grepl("gastrodermis_like", ctt$cell_type_short) ] = "gastrodermis"
	ctt$cell_type_short [ grepl("gastrodermis_muscle", ctt$cell_type_short) ] = "gastrodermis"
	ctt$cell_type_short [ grepl("gland_", ctt$cell_type_short) ] = "gland"
	ctt$cell_type_short [ grepl("immune_", ctt$cell_type_short) ] = "immune"
	ctt$cell_type_short = factor(ctt$cell_type_short, levels = unique(ctt$cell_type_short))
	ctto = ctt [ order(ctt$cell_type_short, ctt$condition_top, ctt$cluster), ]

	# filter out bad modules (single metacell)
	message(sprintf("wgcna | %s | drop single-mc modules...", ddi))
	mc_wgcna_me_keep_modules_bool = rep(TRUE, ncol(mc_wgcna_me))
	mc_wgcna_me_f = mc_wgcna_me [ ctto$cluster , mc_wgcna_me_keep_modules_bool  ]

	# sort modules by categorical condition correlation
	message(sprintf("wgcna | %s | module-condition correlation (only for sorting)...", ddi))
	cor_eig_coi_m = cor(mc_wgcna_me_f, as.numeric(ctt$condition_top), method = "spearman")
	cor_eig_coi_v = cor_eig_coi_m[,1] 
	cor_eig_coi_v = sort(cor_eig_coi_v, decreasing = TRUE)
		
	# score module activity per metacell in this solution
	message(sprintf("wgcna | %s | module-condition plots, metacells from this solution...", ddi))
	pdf(sprintf("%s/gmod.%s.module_activity_per_mc_for_plots.pdf", out_fn, ddi), height = 18, width = 16)
	for (moi in names(cor_eig_coi_v)) {
		layout(matrix(1:8, nrow = 8, byrow = FALSE))
		# eigenvalues
		moi_ev = mc_wgcna_me_f[,moi]
		names(moi_ev) = rownames(mc_wgcna_me_f)
		moi_roll = zoo::rollmean(moi_ev, 2, align = "center")
		plot(moi_ev, pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "Eigenvalue")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		abline(h = 0, lty = 3, col = "gray")
		title(main = sprintf("%s\nspearman to condition factor = %.2f | n=%i genes", moi, cor_eig_coi_v[moi], length(mc_wgcna_gmods[[moi]])), font.main = 1, cex.main = 1)
		plot(moi_ev, pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "Eigenvalue")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		abline(h = 0, lty = 3, col = "gray")
		# scaled eigenvalues
		moi_ev_sc = as.numeric(scale(moi_ev))
		names(moi_ev_sc) = rownames(mc_wgcna_me_f)
		moi_roll = zoo::rollmean(moi_ev_sc, 2, align = "center")
		plot(moi_ev_sc, pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "scaled Eigenvalue")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		abline(h = 0, lty = 3, col = "gray")
		plot(moi_ev_sc, pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "Eigenvalue")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		abline(h = 0, lty = 3, col = "gray")
		# umifrac
		moi_uf = colSums(mc_uf[mc_wgcna_gmods[[moi]],as.character(ctto$cluster)])
		moi_roll = zoo::rollmean(moi_uf, 2, align = "center")
		plot(moi_uf, pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)))
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		plot(moi_uf, pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)))
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		# scaled umifrac
		moi_uf_sc = as.numeric(scale(moi_uf))
		names(moi_uf_sc) = names(moi_uf)
		moi_roll = zoo::rollmean(moi_uf_sc, 2, align = "center")
		plot(moi_uf_sc, pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "scaled UMI/10k")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		plot(moi_uf_sc, pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "scaled UMI/10k")
		lines(moi_roll[ctto$cluster], lty = 1, col = "darkgray")
		# legend
		plot(NA, xlim = c(0,0), ylim = c(0,0), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
		legend("topleft", names(coi_col_v), col = coi_col_v, bty = "n", title = "condition", pch = 19, cex = 0.9)
		legend("topright", names(cts_col_v), col = cts_col_v, bty = "n", title = "cell type", pch = 19, ncol = 4, cex = 0.9)
		# mean umifrac
		moi_uf_d = data.frame(umifrac = moi_uf, condition = factor(ctto$condition_top, levels = conditions_i), cell_type = factor(ctto$cell_type, levels = levels(ctto$cell_type)))
		moi_uf_d_a = aggregate(umifrac ~ condition + cell_type, data = moi_uf_d, mean)
		# boxplot(umifrac ~ condition + cell_type, data = moi_uf_d, las = 2, cex = 0.1, xlab = "", col = coi_col_v, outline = FALSE, border = colorspace::darken(coi_col_v, 0.5))
		b = barplot(moi_uf_d_a[,3], names.arg = paste(moi_uf_d_a[,1], moi_uf_d_a[,2], sep = "-"), las = 2, cex.names = 0.5, xlab = "", col = coi_col_v[moi_uf_d_a[,1]], outline = FALSE, border = NA, space = 0, ylab = "Mean UMI/10k")
		text(x = b, y = max(moi_uf_d_a[,3] / 2), labels = sprintf("%.1f", moi_uf_d_a[,3]), srt = 90, cex = 0.5, col = "darkgray")
		# eigenvalues grouped by cell type
		plot(x = as.numeric(ctto$cell_type), y = mc_wgcna_me_f[,moi], pch = 21, bg = ctto$color, col = ctto$condition_color, space = 0, las = 2, ylab = "Eigenvalue", xlim = c(0,80))
		abline(h = 0, lty = 3, col = "gray")
	}
	dev.off()


	
	# order metacells within cell type be condition factor
	# xtb = table(seu$metacell, seu$condition)
	# xtf = xtb / rowSums(xtb)
	ctto = ctt [ order(ctt$cell_type, ctt$condition_top, ctt$cluster), ]

	# filter out bad modules (single metacell)
	message(sprintf("wgcna | %s | drop single-mc modules...", ddi))
	mc_wgcna_me_keep_modules_bool = rep(TRUE, ncol(mc_wgcna_me))
	mc_wgcna_me_f = mc_wgcna_me [ ctto$cluster , mc_wgcna_me_keep_modules_bool  ]

	# sort modules by categorical condition correlation
	message(sprintf("wgcna | %s | module-condition correlation (only for sorting)...", ddi))
	cor_eig_coi_m = cor(mc_wgcna_me_f, as.numeric(ctt$condition_top), method = "spearman")
	cor_eig_coi_v = cor_eig_coi_m[,1] 
	cor_eig_coi_v = sort(cor_eig_coi_v, decreasing = TRUE)
		
	# score module activity per metacell in this solution
	message(sprintf("wgcna | %s | module-condition plots, metacells from this solution...", ddi))
	pdf(sprintf("%s/gmod.%s.module_activity_per_mc.pdf", out_fn, ddi), height = 16, width = 8)
	for (moi in names(cor_eig_coi_v)) {
		layout(matrix(1:7, nrow = 7, byrow = FALSE))
		# eigenvalues
		plot(mc_wgcna_me_f[,moi], pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "Eigenvalue")
		abline(h = 0, lty = 3, col = "gray")
		title(main = sprintf("%s\nspearman to condition factor = %.2f | n=%i genes", moi, cor_eig_coi_v[moi], length(mc_wgcna_gmods[[moi]])), font.main = 1, cex.main = 1)
		plot(mc_wgcna_me_f[,moi], pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "Eigenvalue")
		abline(h = 0, lty = 3, col = "gray")
		# umifrac
		moi_uf = colSums(mc_uf[mc_wgcna_gmods[[moi]],as.character(ctto$cluster)])
		plot(moi_uf, pch = 19, col = ctto$color, space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)))
		plot(moi_uf, pch = 19, col = ctto$condition_color, space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)))
		# legend
		plot(NA, xlim = c(0,0), ylim = c(0,0), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
		legend("topleft", names(coi_col_v), col = coi_col_v, bty = "n", title = "condition", pch = 19, cex = 0.9)
		legend("topright", names(cts_col_v), col = cts_col_v, bty = "n", title = "cell type", pch = 19, ncol = 4, cex = 0.9)
		# mean umifrac
		moi_uf_d = data.frame(umifrac = moi_uf, condition = factor(ctto$condition_top, levels = conditions_i), cell_type = factor(ctto$cell_type, levels = levels(ctto$cell_type)))
		moi_uf_d_a = aggregate(umifrac ~ condition + cell_type, data = moi_uf_d, mean)
		# boxplot(umifrac ~ condition + cell_type, data = moi_uf_d, las = 2, cex = 0.1, xlab = "", col = coi_col_v, outline = FALSE, border = colorspace::darken(coi_col_v, 0.5))
		b = barplot(moi_uf_d_a[,3], names.arg = paste(moi_uf_d_a[,1], moi_uf_d_a[,2], sep = "-"), las = 2, cex.names = 0.5, xlab = "", col = coi_col_v[moi_uf_d_a[,1]], outline = FALSE, border = NA, space = 0, ylab = "Mean UMI/10k")
		text(x = b, y = max(moi_uf_d_a[,3] / 2), labels = sprintf("%.1f", moi_uf_d_a[,3]), srt = 90, cex = 0.5, col = "darkgray")
		# eigenvalues grouped by cell type
		plot(x = as.numeric(ctto$cell_type), y = mc_wgcna_me_f[,moi], pch = 21, bg = ctto$color, col = ctto$condition_color, space = 0, las = 2, ylab = "Eigenvalue", xlim = c(0,80))
		abline(h = 0, lty = 3, col = "gray")
	}
	dev.off()

	# score module activity per metacell in this solution
	message(sprintf("wgcna | %s | module-condition plots, cell types and condition, init...", ddi))
	
	# first, get umifracs combined by ct and condition
	keep_genes = rownames(seu@assays$RNA$counts)
	keep_genes = keep_genes [ !grepl("orphan", keep_genes) ]
	seu$cell_type_condition = paste(seu$cell_type, seu$condition, sep = ".")
	ct_coi_levels = c()
	for (cti in levels(ctto$cell_type)) {
		for (coi in levels(seu$condition)) {
			ct_coi_levels = c(ct_coi_levels, paste(cti, coi, sep = "."))
		}
	}
	seu$cell_type_condition = factor(seu$cell_type_condition, levels = ct_coi_levels)
	combinations_to_keep = levels(seu$cell_type_condition) [ table(seu$cell_type_condition) > 1 ]
	seu$cell_type_condition = factor(seu$cell_type_condition, levels = ct_coi_levels [ ct_coi_levels %in% combinations_to_keep ])
	# ctco_counts  = t(apply(as.matrix(seu@assays$RNA$counts[keep_genes,]), 1, function(v) { tapply(v, seu$cell_type_condition, sum) }))
	# ctco_umifrac = sca_mc_gene_umifrac_noobj(ctco_counts, multiplying_factor = 10000)
	message(sprintf("wgcna | %s | module-condition plots, cell types and condition, get umifrac...", ddi))
	mm = as.matrix(seu@assays$RNA$counts[keep_genes,])
	ctco_counts_l = parallel::mclapply(keep_genes, FUN = function(vv) { tapply(mm[vv,], seu$cell_type_condition, sum) }, mc.cores = 32)
	ctco_counts_m = matrix(unlist(ctco_counts_l), ncol = nlevels(seu$cell_type_condition), byrow = TRUE)
	rownames(ctco_counts_m) = keep_genes
	colnames(ctco_counts_m) = levels(seu$cell_type_condition)
	ctco_umifrac_m = sca_mc_gene_umifrac_noobj(ctco_counts_m, multiplying_factor = 10000)
	saveRDS(ctco_umifrac_m, sprintf("%s/dat.%s.expression.ctscoi_umifrac.rds", out_fn, spi))
	saveRDS(ctco_counts_m, sprintf("%s/dat.%s.expression.ctscoi_counts.rds", out_fn, spi))
	
	message(sprintf("wgcna | %s | module-condition plots, cell types and condition, get fp...", ddi))
	ctco_fp_m = sca_seurat_cell_type_fp(seu_object = seu, cluster = "cell_type_condition", data = "RNA", keep_genes = keep_genes)
	saveRDS(ctco_fp_m, sprintf("%s/dat.%s.expression.ctscoi_fp.rds", out_fn, spi))

	# plot fps per ctcoi
	message(sprintf("metacell | %s | plot marker heatmap for ct-coi...", ddi))
	# get matrix and order genes
	gene_order = select_top_markers(ctco_fp_m, matrix_thr = 1.5, n_top_markers = 20, n_markers_rollmean = 2)
	mat_i = ctco_fp_m [ rev(gene_order), ]
	top_cl_per_gene = gsub("\\..*", "", colnames(mat_i)) [ apply(mat_i, 1, which.max) ]
	rownames(mat_i) = paste(as.character(gg_v [ rownames(mat_i) ]) , ogm_gv [ as.character(gg_v [ rownames(mat_i) ]) ], sep = " | ")
	rownames(mat_i) = stringr::str_trunc(rownames(mat_i), 100)
		
	# save plot
	pp = plot_complex_heatmap(
		mat_i,
		name = "fp",
		cluster_row = FALSE,
		cluster_col = FALSE,
		color_min = 1,
		color_max = min(10, quantile(mat_i, 0.999)),
		color_mat = c("gray95","orange","orangered2","#520c52"),
		cell_border = gpar(col = NA, lwd = 1, lty = 1),
		heatmap_border = gpar(col = "black", lwd = 1, lty = 1),
		categories_row = top_cl_per_gene,
		colors_row = ctt_cts_col_v,
		categories_col = gsub("\\..*", "", colnames(mat_i)),
		colors_col = ctt_cts_col_v,
		name_col_show = TRUE,
		hm_body_width  = unit(ncol(mat_i)/10, "cm"),
		hm_body_height = unit(nrow(mat_i)/8, "cm"),
		fontsize = 4,
		use_raster = FALSE,
		show_legend_hm = TRUE,
		both_sides_row = TRUE
	)
	pdf(sprintf("%s/gmod.%s.expression.ctcoi.pdf", out_fn, ddi), width = 8 + (ncol(mat_i) / 30), height = 10 + (nrow(mat_i) / 20))
	print(pp)
	dev.off()


	# second, plot
	message(sprintf("wgcna | %s | module-condition plots, cell types and condition, plot...", ddi))
	pdf(sprintf("%s/gmod.%s.module_activity_per_ct_and_condition.pdf", out_fn, ddi), height = 16, width = 8)
	for (moi in names(cor_eig_coi_v)) {
		layout(matrix(1:7, nrow = 7, byrow = FALSE))
		ctcoi_d = stringr::str_split(colnames(ctco_umifrac_m), pattern = "\\.", simplify = TRUE)
		# umifrac
		moi_uf = colSums(ctco_umifrac_m[mc_wgcna_gmods[[moi]],], na.rm = TRUE)
		barplot(moi_uf, col = ctt_cts_col_v[ctcoi_d[,1]], space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)), names.arg = "")
		title(main = sprintf("%s\nspearman to condition factor = %.2f | n=%i genes", moi, cor_eig_coi_v[moi], length(mc_wgcna_gmods[[moi]])), font.main = 1, cex.main = 1)
		b = barplot(moi_uf, col = coi_col_v[ctcoi_d[,2]], space = 0, border = NA, las = 2, ylab = "UMI/10k", ylim = c(0,max(moi_uf)), cex.names = 0.4)
		text(x = b, y = max(moi_uf) / 2, labels = sprintf("%.1f", moi_uf), srt = 90, cex = 0.5, col = "darkgray")
		# cell counts
		ctcoi_counts_t = table(seu$cell_type_condition)
		ctcoi_counts_tp = ctcoi_counts_t
		ctcoi_counts_tp [ ctcoi_counts_tp > 100 ] = 100 
		b = barplot(ctcoi_counts_tp, col = ctt_cts_col_v[ctcoi_d[,1]], space = 0, border = NA, las = 2, ylab = "cells", ylim = c(0,100), cex.names = 0.4)
		text(x = b, y = 90, labels = sprintf("%i", ctcoi_counts_t), srt = 90, cex = 0.5, col = "darkgray")
		# legend
		plot(NA, xlim = c(0,0), ylim = c(0,0), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
		legend("topleft", names(coi_col_v), col = coi_col_v, bty = "n", title = "condition", pch = 19, cex = 0.9)
		legend("topright", names(cts_col_v), col = cts_col_v, bty = "n", title = "cell type", pch = 19, ncol = 4, cex = 0.9)
	}
	dev.off()

	# plot gene expression per mc, for each module
	pdf(sprintf("%s/gmod.%s.expression.module_fp_hm.pdf", out_fn, ddi), width = 8 + (ncol(mc_fp) / 30), height = 10 + (max(lengths(mc_wgcna_gmods)) / 20))
	for (moi in names(cor_eig_coi_v)) {

		# plot fps per ctcoi
		message(sprintf("metacell | %s | plot marker heatmap for mcs, %s module...", ddi, moi))
		mc_fp_f = mc_fp [ mc_wgcna_gmods[[moi]] , ]
		# get matrix and order genes
		gene_order = select_top_markers(mc_fp_f, matrix_thr = 1.5, n_top_markers = 1e6, n_markers_rollmean = 2)
		mat_i = mc_fp_f [ rev(gene_order), ]
		top_cl_per_gene = colnames(mat_i) [ apply(mat_i, 1, which.max) ]
		rownames(mat_i) = paste(as.character(gg_v [ rownames(mat_i) ]) , ogm_gv [ as.character(gg_v [ rownames(mat_i) ]) ], sep = " | ")
		rownames(mat_i) = stringr::str_trunc(rownames(mat_i), 100)
			
		# save plot
		pp = plot_complex_heatmap(
			mat_i,
			name = "fp",
			cluster_row = FALSE,
			cluster_col = FALSE,
			color_min = 1,
			color_max = min(10, quantile(mat_i, 0.999)),
			color_mat = c("gray95","orange","orangered2","#520c52"),
			cell_border = gpar(col = NA, lwd = 1, lty = 1),
			title_col = moi,
			heatmap_border = gpar(col = "black", lwd = 1, lty = 1),
			categories_row = top_cl_per_gene,
			colors_row = ctt_mcs_col_v,
			categories_col = colnames(mat_i),
			colors_col = ctt_mcs_col_v,
			name_col_show = TRUE,
			hm_body_width  = unit(ncol(mat_i)/10, "cm"),
			hm_body_height = unit(nrow(mat_i)/8, "cm"),
			fontsize = 4,
			use_raster = FALSE,
			show_legend_hm = TRUE,
			both_sides_row = TRUE
		)
		print(pp)
		
	}
	dev.off()
	
	# plot gene expression per mc, for each module
	for (moi in names(cor_eig_coi_v)) {

		message(sprintf("metacell | %s | plot marker barplots, %s module...", ddi, moi))
		pdf(sprintf("%s/modules.%s.expression.module_fp_bp.%s.pdf", out_fn, ddi, moi), width = 20, height = 12)
		layout(matrix(1:4, nrow = 4, byrow = FALSE))
		# plot fps per ctcoi
		mc_fp_f = mc_fp [ mc_wgcna_gmods[[moi]] , ]
		# get matrix and order genes
		gene_order = select_top_markers(mc_fp_f, matrix_thr = 1.5, n_top_markers = 1e6, n_markers_rollmean = 2)
		mat_i = mc_fp_f [ rev(gene_order), ]
		
		for (gg in rownames(mat_i)) {
			gt = gsub("-","_", gg)
			gn = ogm_gv[gt]
			gp = pfa_v[gt]
			vv = mat_i[gg,]
			vvexcessix = which(vv > 6)
			vv [ vvexcessix ] = 6
			b = barplot(vv, col = ctto$color, space = 0, ylim = c(0,6), names.arg = NA, ylab = "Footprint")
			abline(h = 1, lty = 2, col = "darkgray")
			title(main = sprintf("%s\n%s\n%s", gt,stringr::str_trunc(gn, 80),stringr::str_trunc(gp, 80)), cex.main = 1, font.main = 1) 
			if (length(vvexcessix) > 0) text(x = b[vvexcessix], y = 6, rep("^", length(vvexcessix)), col = "red")
			barplot(vv, col = ctto$condition_color, space = 0, ylim = c(0,6), names.arg = NA, ylab = "Footprint")
			abline(h = 1, lty = 2, col = "darkgray")
			if (length(vvexcessix) > 0) text(x = b[vvexcessix], y = 6, rep("^", length(vvexcessix)), col = "red")
			# umifrac
			vv = mc_uf[gg,]
			b = barplot(vv, col = ctto$color, space = 0, names.arg = NA, ylab = "UMI/10k")
			abline(h = 0, lty = 2, col = "darkgray")
			title(main = sprintf("%s\n%s\n%s", gt,stringr::str_trunc(gn, 80),stringr::str_trunc(gp, 80)), cex.main = 1, font.main = 1) 
			barplot(vv, col = ctto$condition_color, space = 0, names.arg = NA, ylab = "UMI/10k")
			abline(h = 0, lty = 2, col = "darkgray")

		}
		dev.off()
			
	}
	
	## Functional enrichments ##
	
	# per module
	dir.create(sprintf("%s/tests/", out_fn), showWarnings = FALSE)
	for (moi in colnames(mc_wgcna_me_f)) {

		# get markers
		mki_genes = as.character(gg_v [ mc_wgcna_gmods[[moi]]] )
		bgi_genes = as.character(gg_v [ rownames(mc_fp) ] )

		if (length(mki_genes)>0) {
			
			# test domain enrichment
			message(sprintf("functional enrichment %s | %s test pfam...", ddi, moi))
			pf_enrichment_l = gsa_enrichment_hypergeometric_v2(
				annotation = pf_annot,
				genes_fg = mki_genes,
				genes_bg = bgi_genes,
				out_fn = sprintf("%s/tests/test.%s.pfam.csv", out_fn, make.names(moi)),
				name_fg = make.names(moi)
			)

			# test GOs
			message(sprintf("functional enrichment %s | %s test GOs...", ddi, moi))
			go_enrichment_l = gsa_topgo_enrichment_v2(
				annotation = go_annot,
				genes_fg = mki_genes,
				genes_bg = bgi_genes,
				out_fn = sprintf("%s/tests/test.%s.topgo.csv", out_fn, make.names(moi)),
				name_fg = make.names(moi),
				ontologyset = c("BP","MF","CC"),
				tg_test = "fisher",
				tg_algorithm = "elim",
				top_markers = 30,
				nodesize = 10
			)
			
			# integrate GOs and pfam in a single table
			message(sprintf("functional enrichment %s | %s merge GO+pfam...", ddi, moi))
			gsa_merge_tables_v2(
				main_enrichment = go_enrichment_l[[1]],
				main_mapping = go_enrichment_l[[2]],
				pfam_enrichment = pf_enrichment_l[[1]],
				pfam_mapping = pf_enrichment_l[[2]],
				out_fn = sprintf("%s/tests/test.%s.summary.csv", out_fn, make.names(moi)),
				extra_annot_dict = ogm_gv
			) 

		}
		
	}

	
	message(sprintf("wgcna | %s | post analysis done", ddi))
	
}

message("All done!")
