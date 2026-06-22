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

# list of pairwise comparisons among conditions
comparison_list = list(
	"tsSpis" = list(
		s32_t06_t00 = list(c("Spi32T06"), c("Spi32T00")),
		s32_t48_t06 = list(c("Spi32T48"), c("Spi32T06")),
		s32_t48_t00 = list(c("Spi32T48"), c("Spi32T00")),
		s32_t7d_t48 = list(c("Spi32T7d"), c("Spi32T48")),
		s32_t7d_t00 = list(c("Spi32T7d"), c("Spi32T00")),
		s32_rec_t7d = list(c("Spi32Rec"), c("Spi32T7d")),
		s32_rec_t00 = list(c("Spi32Rec"), c("Spi32T00"))
	)
)

# significance thresholds
sig_thr_p = 1e-3
sig_thr_log2fc_for_plot = 1
sig_thr_fc_for_dge = 1.1

# options
options(java.parameters = "-Xmx8000m")
options(future.globals.maxSize= 40000 * 1024 ^ 2)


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
	
	# input
	inp_fn = sprintf("results_%s_metacell_analysis/", ddi)


	## Load annotations ##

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
	
	# gene names from spis, for reference
	message(sprintf("seurat | %s | load annotations, Spis gene names...", ddi))
	gnspis = read.table("../data/reference/Spis_Genes_ncbi_dataset.tsv", header = TRUE, sep = "\t")
	gnspis = gnspis [ !is.na(gnspis$Protein.accession), ]
	gnspis = gnspis [ gnspis$Protein.accession != "", ]
	gnspis$Name = gsub(" ", "_", gnspis$Name)
	gnspis_v = dic_from_vecs(gnspis$Protein.accession, gnspis$Name)


	## Reload Seurat ##
	
	# object
	message(sprintf("seurat | %s | load object...", ddi))
	seu = readRDS(sprintf("%s/dat.%s.seurat_final.rds", inp_fn, ddi))
	
	# ct annots
	message(sprintf("seurat | %s | load ct annots...", ddi))
	ctt = read.table(sprintf("%s/annot.%s.mcs.csv", inp_fn, ddi), sep = "\t", header = TRUE, comment.char = "")
	ctt$cell_type = factor(ctt$cell_type, levels = unique(ctt$cell_type))
	ctt_mcs_cts_v = dic_from_vecs(ctt$cluster, ctt$cell_type)
	ctt_mcs_col_v = dic_from_vecs(ctt$cluster, ctt$color)
	ctt_cts_col_v = dic_from_vecs(ctt$cell_type, ctt$color)

	# get non-orphan features
	genes_non_orphan = rownames(seu)
	genes_non_orphan = genes_non_orphan [ !grepl("orphan", genes_non_orphan) ]
	
	# normalise data for DE (log normalisation on cell size)
	message(sprintf("seurat | %s | cell size lognormalisation...", ddi))
	SeuratObject::DefaultAssay(seu) = "RNA"
	# seu = Seurat::NormalizeData(seu, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 1e4, block.size = 5e3, verbose = FALSE)


	## Differential gene expression analysis ##
	
	# Loop through dge list

	# define list of cell types or groups of cell types
	list_ct_groups = as.list(levels(ctt$cell_type))
	names(list_ct_groups) = levels(ctt$cell_type)
	list_ct_groups[["allcells"]]               = levels(ctt$cell_type)
	list_ct_groups[["gastrodermis_allcells"]] = c("gastrodermis","gastrodermis_1","gastrodermis_2")
	list_ct_groups[["neuron_allcells"]]       = levels(ctt$cell_type) [ grepl("neuron", levels(ctt$cell_type)) ]
	list_ct_groups[["gland_allcells"]]        = levels(ctt$cell_type) [ grepl("gland", levels(ctt$cell_type)) ]
	list_ct_groups[["immune_allcells"]]       = levels(ctt$cell_type) [ grepl("immune", levels(ctt$cell_type)) ]
	list_ct_groups[["epidermis_allcells"]]    = levels(ctt$cell_type) [ grepl("epidermis", levels(ctt$cell_type)) ]
	list_ct_groups[["gastrodermis_engulfment"]] = read.table(sprintf("data/candidate_engulfing_cells.tsv"), header = TRUE)$cell
	
	# add colors for "main" categories
	ctt_cts_col_v_main = dic_from_vecs(names(list_ct_groups)[grepl("allcells|engulfment", names(list_ct_groups))], viridisLite::cividis(length(grep("allcells|engulfment", names(list_ct_groups)))))
	ctt_cts_col_v = c(ctt_cts_col_v, ctt_cts_col_v_main)

	# Loop through cell types or groups of cell types
	for (cti in names(list_ct_groups)) {
		
		cti_list = list_ct_groups[[cti]]

		for (dei in names(comparison_list[[ddi]])) {
		
			# log
			d_g1 = comparison_list[[ddi]][[dei]][[1]]
			d_g2 = comparison_list[[ddi]][[dei]][[2]]
			
			# output
			out_fn = sprintf("results_%s_pairwise_DE/%s", ddi, dei)
			dir.create(out_fn, showWarnings = FALSE, recursive = TRUE)
	
			# get cells list
			message(sprintf("dge | %s | markers %s : %s : %s ~ %s : get cells...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
			if (any(cti_list %in% rownames(seu@meta.data))) {
				cells1 = cti_list [ seu@meta.data[cti_list,"condition"] %in% d_g1  ]
				cells2 = cti_list [ seu@meta.data[cti_list,"condition"] %in% d_g2  ]
			} else {
				cells1 = rownames(seu@meta.data) [ seu@meta.data[,"condition"] %in% d_g1 & seu@meta.data[,"cell_type"] %in% cti_list ]
				cells2 = rownames(seu@meta.data) [ seu@meta.data[,"condition"] %in% d_g2 & seu@meta.data[,"cell_type"] %in% cti_list ]
			}
		
			# dge per se
			if (length(cells1) >= 3 & length(cells2) >= 3) {
				
				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : test...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
				mkt = Seurat::FindMarkers(seu@assays$RNA, slot = "data", fc.slot = "data", cells.1 = cells1, cells.2 = cells2, min.pct = 0.0, test.use = "wilcox", features = genes_non_orphan)

				# counts in cells of interest
				counts_per_gene = rowSums(seu@assays$RNA$counts[genes_non_orphan,c(cells1, cells2)])
				counts_per_gene = counts_per_gene [ !is.na(names(counts_per_gene)) ]
				umifrac_per_gene = counts_per_gene / sum(counts_per_gene)
				expressed_genes_in_focus = names(counts_per_gene) [ counts_per_gene >= 5 ]
				
				# umifrac in cells1 and cells2
				counts_per_gene_1 = rowSums(seu@assays$RNA$counts[genes_non_orphan,c(cells1)])
				counts_per_gene_2 = rowSums(seu@assays$RNA$counts[genes_non_orphan,c(cells2)])
				umifrac_per_gene_1 = (counts_per_gene_1) / sum(counts_per_gene_1) * 10000
				umifrac_per_gene_2 = (counts_per_gene_2) / sum(counts_per_gene_2) * 10000
				log2fc_umifrac = log2( (umifrac_per_gene_1 + 1e-4) / (umifrac_per_gene_2 + 1e-4) )
				
				# reformat markers table
				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : table...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
				mkt = mkt [ rownames(mkt) %in% names(gg_v), ]
				mks = data.frame(gene = rownames(mkt))
				mks$log2FC = round(mkt[mks$gene,"avg_log2FC"], 4)
				mks$p_val     = as.numeric(sprintf("%.2E", mkt[mks$gene,"p_val"]))
				mks$p_val_adj = as.numeric(sprintf("%.2E", mkt[mks$gene,"p_val_adj"]))
				mks$umifrac_1 = round(umifrac_per_gene_1[mks$gene], 3)
				mks$umifrac_2 = round(umifrac_per_gene_2[mks$gene], 3)
				mks$cellfrac_1 = round(mkt[mks$gene,"pct.1"], 3)
				mks$cellfrac_2 = round(mkt[mks$gene,"pct.2"], 3)
				mks$counts     = counts_per_gene [ mks$gene ]
				mks$log2FC_umifrac = round(log2fc_umifrac [ mks$gene ], 4)
				# add gene annotations to markers table				
				mks$gene_name = ogm_gv_hh [ mks$gene ]
				mks$pfam = pfa_v [ gg_v [mks$gene] ]
				mks$gene_name_Spis = gnspis_v [ gg_v[mks$gene] ]
				mks$is_tf = gg_v[mks$gene] %in% gene_annot_tfs$gene
				# add group annotations to markers table				
				mks$focus = dei
				mks$group_1 = paste(d_g1, collapse = ",")
				mks$group_2 = paste(d_g2, collapse = ",")
				mks$subset = cti
				# keep only proper genes
				mks$gene = as.character(gg_v [ mks$gene ])
				mks = mks [ !is.na(mks$gene), ]
				
				# sort
				mks = mks [ order(mks$p_val_adj), ]

				# save
				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : table save...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
				mks = mks [ !is.na(mks$gene), ]
				write.table(mks, sprintf("%s/dge.%s.%s.%s.csv", out_fn, ddi, make.names(cti), make.names(dei)), sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
				mks_f = mks [ mks$p_val_adj < 0.1, ]
				xlsx::write.xlsx2(mks_f, sprintf("%s/dge.%s.%s.%s.xlsx", out_fn, ddi, make.names(cti), make.names(dei)), row.names = FALSE)

				# prepare plot
				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : volcano...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
				mks$log_p = -log10(mks$p_val_adj)
				pct_num_col = 4
				pct_log_lim = ceiling(max(abs(mks$log_p)))
				color_palette = colorRampPalette(interpolate="l",c("gray90", "#9ae445","#44aa2c","#1a622d"))
				mks$log_p_cat = cut(mks$log_p, breaks = c(-1,-log10(sig_thr_p), -log10(sig_thr_p) * 2,  -log10(sig_thr_p) * 3, Inf))
				pct_col = color_palette(pct_num_col)
				names(pct_col) = levels(mks$log_p_cat)
				bool_sig_p  = mks$log_p >= -log10(sig_thr_p)
				bool_sig_1 = bool_sig_p & mks$log2FC >= log2(sig_thr_fc_for_dge)
				bool_sig_2 = bool_sig_p & mks$log2FC <= -log2(sig_thr_fc_for_dge)
				bool_sig_c = bool_sig_1 | bool_sig_2
				
				# plot
				pdf(sprintf("%s/dge.%s.%s.%s.volcano.pdf", out_fn, ddi, make.names(cti), make.names(dei)), height = 8, width = 8)
				plot(mks$log2FC[!bool_sig_c], mks$counts[!bool_sig_c]+1, pch = 19, cex=0.7, col = "gray90", ylab = "counts+1", xlab = "", log = "y", las = 1, xlim = c(-max(abs(mks$log2FC)), max(abs(mks$log2FC))), ylim = c(1,max(counts_per_gene)))
				points(mks$log2FC[bool_sig_c], mks$counts[bool_sig_c]+1, pch = 19, cex=0.7, col = pct_col [ mks$log_p_cat[ bool_sig_c] ])
				abline(v=0, lty=2)
				ixx = mks$p_val_adj <= sig_thr_p & abs(mks$log2FC) >= sig_thr_log2fc_for_plot & grepl(":", mks$gene_name)
				ixg = mks$gene_name[ixx]
				ixg = stringr::str_trunc(ixg, 50)
				if (length(ixg) > 0) {
					text(mks$log2FC[ixx], mks$counts[ixx]+1, ixg, col = scales::alpha("darkblue", 0.3), cex = 0.6, pos = ifelse(mks$log2FC[ixx]>0, 4, 2))
				}
				title(sub = sprintf("n=%i (+%i / -%i) DGE genes (p<%.1E)\n-%s / +%s", sum(bool_sig_c), sum(bool_sig_1), sum(bool_sig_2), sig_thr_p, paste(d_g2, collapse = ","), paste(d_g1, collapse = ",")), main = sprintf("%s\nlog2(fc)", dei))
				legend("bottomleft", names(pct_col), col = pct_col, cex = 0.7, pch = 19, title = "-log10p")
				dev.off()


				## Functional enrichments ##

				# functional enrichments, list of groups to test
				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : enrichment get lists...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))
				mks_genes_list = list()
				mks_genes_list[["G1"]] = mks [ mks$p_val_adj <= sig_thr_p & mks$log2FC >= log2(sig_thr_fc_for_dge) , "gene" ]
				mks_genes_list[["G2"]] = mks [ mks$p_val_adj <= sig_thr_p & mks$log2FC <= -log2(sig_thr_fc_for_dge) , "gene" ]
				
				# functional enrichments, background (expressed genes)
				bgi_genes = as.character(gg_v[expressed_genes_in_focus])
				bgi_genes = bgi_genes [ !is.na(bgi_genes) ]

				# loop over over- and under-expressed lists (G1 and G2)
				for (gli in names(mks_genes_list)) {
				
					fgi_genes = mks_genes_list[[gli]]
					
					message(sprintf("dge | %s | markers %s : %s : %s ~ %s : enrichment %s...", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ","), gli))
					if (length(fgi_genes)>0) {
						
						# test domain enrichment
						pf_enrichment_l = gsa_enrichment_hypergeometric_v2(
							annotation = pf_annot,
							genes_fg = fgi_genes,
							genes_bg = bgi_genes [ bgi_genes %in% names(pf_annot) ],
							out_fn = sprintf("%s/dge.%s.%s.%s.%s.pfam.csv", out_fn, ddi, make.names(cti), make.names(dei), gli),
							name_fg = gli
						)

						# test GOs
						go_enrichment_l = gsa_topgo_enrichment_v2(
							annotation = go_annot,
							genes_fg = fgi_genes,
							genes_bg = bgi_genes [ bgi_genes %in% names(go_annot) ],
							out_fn = sprintf("%s/dge.%s.%s.%s.%s.topgo.csv", out_fn, ddi, make.names(cti), make.names(dei), gli),
							name_fg = gli,
							ontologyset = c("BP","MF","CC"),
							tg_test = "fisher",
							tg_algorithm = "elim",
							top_markers = 30,
							nodesize = 10
						)
						
						# integrate GOs and pfam in a single table
						gsa_merge_tables_v2(
							main_enrichment = go_enrichment_l[[1]],
							main_mapping = go_enrichment_l[[2]],
							pfam_enrichment = pf_enrichment_l[[1]],
							pfam_mapping = pf_enrichment_l[[2]],
							out_fn = sprintf("%s/dge.%s.%s.%s.%s.summary.csv", out_fn, ddi, make.names(cti), make.names(dei), gli),
							extra_annot_dict = ogm_gv
						) 

					}
					
				}

			} else {

				message(sprintf("dge | %s | markers %s : %s : %s ~ %s : TOO FEW CELLS, SKIP!", ddi, cti, dei, paste(d_g1, collapse = ","), paste(d_g2, collapse = ",")))

			}
			
		}
		
	}

	
}

message("All done!")
