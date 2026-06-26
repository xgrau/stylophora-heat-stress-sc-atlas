import pertpy as pt
import pandas as pd
import warnings
import matplotlib.pyplot as plt
import scanpy as sc
import anndata
import numpy as np

# ignore warnings
warnings.filterwarnings("ignore")


dat_list = [ "tsAmis","tsSpis" ]

ref_cts = {
	"tsSpis" : "cnidocyte",
	"tsAmis" : "cnidocyte"
}

out_fn = "results_perturbation_effects/host_cnid/"

# create output dir
from pathlib import Path
Path(out_fn).mkdir(parents=True, exist_ok=True)


for dai in dat_list:
	
	# load
	print("scCODA | %s load data" % dai)
	cmd = pd.read_csv("results_%s_metacell_analysis/dat.%s.cell_metadata.csv" % (dai, dai), sep="\t", header = 0)
	
	# drop reference
	cmd = cmd [ cmd["condition"] != "Ref" ]	
	
	# drop alga-hosting cells (spiked in)
	# cmd = cmd [ cmd["cell_type"] != "gastrodermis_alga_hosting" ]	
	
	# ad-hoc broad ct
	cmd["broad_cell_type"] = cmd["cell_type"].values
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_like.*", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_\\d+", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_muscle", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_mitotic", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("Pou4_.*", "Pou4", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_$", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_Xbp", "", regex=True)                                                                                                                                             
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_macrophage", "", regex=True)    
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_nascent", "", regex=True)    
	cmd["broad_cell_type"] = cmd["broad_cell_type"].replace("_Nkx6", "", regex=True)    
	
	# condition and batch subset
	cmd["condition_and_batch"] = cmd["batch_method"] + "-" + cmd["condition"]
	
	# reference cell type
	ref_cti = ref_cts[dai]
	
	# create anndata object
	print("scCODA | %s set up anndata" % dai)
	cma = anndata.AnnData(X = np.empty(shape = (cmd.shape[0], 0)))
	cma.obs = cmd
	cma.obs.condition.values [ cma.obs.condition.values == "Spi32T00" ] = "00control"
	cma.obs.condition.values [ cma.obs.condition.values == "Ami30T00" ] = "00control"

	for ctc in ["cts","ctsadhoc"]:
		
		if ctc == "cts":
			ctcs = "cell_type"
		elif ctc == "ctsadhoc":
			ctcs = "broad_cell_type"

		# first, run model across conditions	
		# run scCODA
		print("scCODA | %s %s model init, condition" % (dai, ctcs))
		sccoda_model_bb = pt.tl.Sccoda()
		sccoda_data_bb = sccoda_model_bb.load(
			cma,
			type = "cell_level",
			generate_sample_level = True,
			cell_type_identifier = ctcs,
			sample_identifier = "condition_and_batch",
			covariate_obs = ["condition"]
		)

		print("scCODA | %s %s model prepare, condition" % (dai, ctcs))
		sccoda_data_bb = sccoda_model_bb.prepare(
			sccoda_data_bb,
			modality_key = "coda",
			formula = "condition",
			reference_cell_type = ref_cti
		)

		print("scCODA | %s %s model run, condition" % (dai, ctcs))
		sccoda_model_bb.run_nuts(sccoda_data_bb, modality_key = "coda")

		print("scCODA | %s %s model summarise, condition" % (dai, ctcs))
		sccoda_model_bb.set_fdr(sccoda_data_bb, modality_key = "coda", est_fdr = 0.05)
		# sccoda_model_bb.summary(sccoda_data_bb, modality_key = "coda")
		sccoda_model_bb_icp_df = sccoda_model_bb.get_intercept_df(sccoda_data_bb, modality_key = "coda")
		sccoda_model_bb_eff_df = sccoda_model_bb.get_effect_df(sccoda_data_bb, modality_key = "coda")

		print("scCODA | %s %s model save, condition" % (dai, ctcs))
		sccoda_model_bb_eff_df.to_csv("%s/sccoda.%s.%s.effect_conditions.csv" % (out_fn, dai, ctc), index = True, sep = "\t")
		sccoda_model_bb_icp_df.to_csv("%s/sccoda.%s.%s.effect_conditions_intercept.csv" % (out_fn, dai, ctc), index = True, sep = "\t")


		# second, run model across batches	
		# run scCODA
		print("scCODA | %s %s model init, batches" % (dai, ctcs))
		sccoda_model_bb = pt.tl.Sccoda()
		sccoda_data_bb = sccoda_model_bb.load(
			cma,
			type = "cell_level",
			generate_sample_level = True,
			cell_type_identifier = ctcs,
			sample_identifier = "condition_and_batch",
			covariate_obs = ["batch"]
		)

		print("scCODA | %s %s model prepare, batches" % (dai, ctcs))
		sccoda_data_bb = sccoda_model_bb.prepare(
			sccoda_data_bb,
			modality_key = "coda",
			formula = "batch",
			reference_cell_type = ref_cti
		)

		print("scCODA | %s %s model run, batches" % (dai, ctcs))
		sccoda_model_bb.run_nuts(sccoda_data_bb, modality_key = "coda")

		print("scCODA | %s %s model summarise, batches" % (dai, ctcs))
		sccoda_model_bb.set_fdr(sccoda_data_bb, modality_key = "coda", est_fdr = 0.05)
		# sccoda_model_bb.summary(sccoda_data_bb, modality_key = "coda")
		sccoda_model_bb_icp_df = sccoda_model_bb.get_intercept_df(sccoda_data_bb, modality_key = "coda")
		sccoda_model_bb_eff_df = sccoda_model_bb.get_effect_df(sccoda_data_bb, modality_key = "coda")

		print("scCODA | %s %s model save, batches" % (dai, ctcs))
		sccoda_model_bb_eff_df.to_csv("%s/sccoda.%s.%s.effect_batches.csv" % (out_fn, dai, ctc), index = True, sep = "\t")
		sccoda_model_bb_icp_df.to_csv("%s/sccoda.%s.%s.effect_batches_intercept.csv" % (out_fn, dai, ctc), index = True, sep = "\t")
