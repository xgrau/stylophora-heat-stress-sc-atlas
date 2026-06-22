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
	# "tsSpis" =    list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin"),
	# "tsAmis" =    list(species = "Amil", samples = c("Amil01","Amil02","Amil03","Amil04"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsAmin" =    list(species = "Amil", samples = c("Amil01","Amil02","Amil05"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsSpisRec" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin"),
	# "tsAmisRec" = list(species = "Amil", samples = c("Amil01","Amil02","Amil03","Amil04"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsAminRec" = list(species = "Amil", samples = c("Amil01","Amil02","Amil05"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsSpisRin" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin"),
	# "tsAmisRin" = list(species = "Amil", samples = c("Amil01","Amil02","Amil03","Amil04"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsAminRin" = list(species = "Amil", samples = c("Amil01","Amil02","Amil05"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	# "tsSpisRco" = list(species = "Spis", samples = c("Spis01","Spis02","Spis03"), reference_samples = c("Spis01"), reference_id = "Spin"),
	"tsAmisRco" = list(species = "Amil", samples = c("Amil01","Amil02","Amil03","Amil04"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil"),
	"tsAminRco" = list(species = "Amil", samples = c("Amil01","Amil02","Amil05"), reference_samples = c("Amil01","Amil02"), reference_id = "Amil")
)

# list of conditions per dataset
condition_list = list(
	"tsAmis"    = c("Ref", "Ami30T00", "Ami30T06", "Ami30T48", "Ami30T7d", "Ami30Rec"),
	"tsAmisRec" = c("Ref", "Ami30T00", "Ami30T06", "Ami30T48", "Ami30T7d", "Ami30Rec"),
	"tsAmisRin" = c("Ref", "Ami30T00", "Ami30T06", "Ami30T48", "Ami30T7d", "Ami30Rec"),
	"tsAmisRco" = c("Ref", "Ami30T00", "Ami30T06", "Ami30T48", "Ami30T7d", "Ami30Rec"),
	"tsAmin"    = c("Ref", "Ami32T0", "Ami32T6", "Ami32T48"),
	"tsAminRec" = c("Ref", "Ami32T0", "Ami32T6", "Ami32T48"),
	"tsAminRin" = c("Ref", "Ami32T0", "Ami32T6", "Ami32T48"),
	"tsAminRco" = c("Ref", "Ami32T0", "Ami32T6", "Ami32T48"),
	"tsSpis"    = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec"),
	"tsSpisRec" = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec"),
	"tsSpisRin" = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec"),
	"tsSpisRco" = c("Ref", "Spi32T00", "Spi32T06", "Spi32T48", "Spi32T7d", "Spi32Rec")
)

# significance thresholds
fc_thr = 1.2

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
	
	# seurat gene dict
	gg_v = dic_from_vecs(gsub("_","-", gna_p$gene), gna_p$gene)

	# annotations
	message(sprintf("seurat | %s | load annotations, GO and Pfam...", ddi))
	go_annot = gsa_topgo_load_emapper(emapper_fn = sprintf("../data/reference/%s_ensembl.GO.csv", spi), index_col_GOs = 2)
	pf_annot = gsa_enrichment_load_pfam_list(pfam_architecture_file = sprintf("../data/reference/%s_long.pep.pfamscan_archs.csv", spi))
	names(go_annot) = oga_gtv [ names(go_annot)  ]
	names(pf_annot) = oga_gtv [ names(pf_annot)  ]
	go_annot_list = gsa_topgo_prepare(go_annot)

	# output
	out_fn = sprintf("results_%s_modules", ddi)
	dir.create(out_fn, showWarnings = FALSE, recursive = TRUE)
		
	# reload seurat
	message(sprintf("wgcna | %s | load object...", ddi))
	seu = readRDS(sprintf("results_%s_metacell_analysis/dat.%s.seurat_final.rds", ddi, ddi))
	mc_fp = readRDS(sprintf("results_%s_metacell_analysis/dat.%s.expression.mcs_fp.rds", ddi, ddi))
		
	# reorder metacells?
	mc_fp = mc_fp [ , ctt$cluster ]

	# define variable genes
	message(sprintf("wgcna | %s | variable genes...", ddi))
	var_genes = names(which(apply(mc_fp, 1, function(vv) { sum(vv > fc_thr) > 1 } )))
	var_genes = var_genes [ !grepl("orphan", var_genes) ]
	write.table(var_genes, sprintf("%s/gmod.%s.wgcna.var_genes.txt", out_fn, ddi), quote = FALSE, row.names = FALSE, col.names = FALSE)
		
	# determine soft power
	message(sprintf("wgcna | %s | soft power...", ddi))
	softpower_estimate = gmod_determineSoftPowerWGCNA(
		data = mc_fp[var_genes,], 
		output_file = sprintf("%s/gmod.%s.wgcna.softpower.pdf", out_fn, ddi)
	)
	if (ddi == "tsSpisRec") { softpower_estimate = 4 }
	write.table(softpower_estimate, sprintf("%s/gmod.%s.wgcna.softpower.txt", out_fn, ddi), row.names = FALSE, col.names = FALSE)
		
	# run wgcna with soft power value determined above (first value above line)
	message(sprintf("wgcna | %s | wgcna with soft power = %i...", ddi, softpower_estimate))
	mc_wgcna = gmod_runWGCNA(
		data = mc_fp[var_genes,],
		propGenes = 1,
		softPower = softpower_estimate,
		cor_method = "pearson",
		signedNetwork = TRUE)
	
	# plot dendrogram
	message(sprintf("wgcna | %s | dendrogram...", ddi))
	gmod_plotModulesCut(
		mc_wgcna, 
		output_file = sprintf("%s/gmod.%s.wgcna.dendrogram.pdf", out_fn, ddi)
	)
	
	# calculate module eigengenes
	message(sprintf("wgcna | %s | eigenvalues...", ddi))
	mc_wgcna_me = gmod_calculate_module_eigengenes_v2(
		mc_wgcna,
		split = 0, 
		minClusterSize = 10, 
		cutHeight = 0.99)
	message(sprintf("wgcna | %s | eigenvalues, n=%i modules across %i clusters...", ddi, ncol(mc_wgcna_me), nrow(mc_wgcna_me)))
		
	# non-overlapping memberships
	message(sprintf("wgcna | %s | gene memberships...", ddi))
	mc_wgcna_gmods = gmod_moduleNonoverlapingMembership(
		mc_wgcna, 
		mc_wgcna_me, 
		kME_threshold = 0.5)
	mc_wgcna_gmods = mc_wgcna_gmods [ lengths(mc_wgcna_gmods) > 0 ]
		
	# make into a table...
	mc_wgcna_gmods_d = data.frame()
	for (nn in 1:length(mc_wgcna_gmods)) {
		mc_wgcna_gmods_d = rbind(mc_wgcna_gmods_d, data.frame(gene = mc_wgcna_gmods[[nn]], module = names(mc_wgcna_gmods)[nn]))
	}
	mc_wgcna_gmods_d$gene_clean = gg_v [ mc_wgcna_gmods_d$gene ]
	mc_wgcna_gmods_d$gene_clean [ is.na(mc_wgcna_gmods_d$gene_clean) ] = gsub("-","_", mc_wgcna_gmods_d$gene [ is.na(mc_wgcna_gmods_d$gene_clean) ])
	mc_wgcna_gmods_d$gene = mc_wgcna_gmods_d$gene_clean
	mc_wgcna_gmods_d$gene_clean = NULL
	mc_wgcna_gmods_d = merge(mc_wgcna_gmods_d, gene_annot, by = "gene", all.x = TRUE, all.y = FALSE)
	mc_wgcna_gmods_d$is_tf [ is.na(mc_wgcna_gmods_d$is_tf) ] = FALSE
	mc_wgcna_gmods_d$is_tf = factor(mc_wgcna_gmods_d$is_tf, levels = c(TRUE,FALSE))
	mc_wgcna_gmods_d = mc_wgcna_gmods_d [ order(mc_wgcna_gmods_d$module, mc_wgcna_gmods_d$is_tf, mc_wgcna_gmods_d$name) ,]
	write.table(mc_wgcna_gmods_d, sprintf("%s/gmod.%s.wgcna.memberships.csv", out_fn, ddi), row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

	# plot mc fp
	gene_annot_gm = gene_annot
	gene_annot_gm$gene = NULL
	rownames(gene_annot_gm) = gsub("_","-", rownames(gene_annot_gm))
	gmod_plotMCheatmap_annotate_modules(
		expr_matrix = mc_fp[,ctt$cluster],
		gmods = mc_wgcna_gmods,
		me = mc_wgcna_me[ctt$cluster,],
		expr_matrix_colors = ctt_mcs_col_v,
		ex_output_file = "/dev/null",
		an_output_file = "/dev/null",
		me_output_file = sprintf("%s/gmod.%s.wgcna.eigengenes.pdf", out_fn, ddi),
		ex_width = 200, ex_height = 100,
		me_width = (2 + nrow(mc_wgcna_me) / 10), me_height = (2 + ncol(mc_wgcna_me) / 15),
		resolution_rate = 1, 
		do_expression = FALSE,
		eigen_min = 0,
		cor_cutoff_max = NULL,
		annotation = gene_annot_gm,
		highlight_genes = rownames(gene_annot[gene_annot$is_tf,]), 
		heatmap_colors = c("gray95","orange","orangered2","#520c52"),
		heatmap_colors_cor = c("gray95", "skyblue", "dodgerblue3", "midnightblue"),
		highlight_genes_annot = gene_annot_gm[gene_annot_gm$is_tf,"name"]
	)
	

	# fix module names
	colnames(mc_wgcna_me) = gsub("^ME", "", colnames(mc_wgcna_me))
	
	# save objects for later use
	message(sprintf("wgcna | %s | save...", ddi))
	saveRDS(mc_wgcna_gmods, sprintf("%s/gmod.%s.wgcna.memberships.rds", out_fn, ddi))
	saveRDS(mc_wgcna_me,    sprintf("%s/gmod.%s.wgcna.ME.rds", out_fn, ddi))
	saveRDS(mc_wgcna,       sprintf("%s/gmod.%s.wgcna.wgcna.rds", out_fn, ddi))

	# filter out bad modules (single metacell)
	mc_wgcna_me_keep_modules_bool = sapply(1:ncol(mc_wgcna_me), function(nn) {
		sum(mc_wgcna_me[,nn] > 0.9) != 1
	})
	mc_wgcna_me_f = mc_wgcna_me [ ,mc_wgcna_me_keep_modules_bool  ]

	message(sprintf("wgcna | %s | done!", ddi))

}

message("All done!")
