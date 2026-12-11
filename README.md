# CA19-9-associated transcriptional programs in pancreatic ductal adenocarcinoma

Analysis code for Goralski et al., "CA19-9-associated transcriptional programs in pancreatic ductal
adenocarcinoma are linked to survival and drug sensitivity" (PR001761, Haab and Jang labs, Van Andel Institute).

NanoString GeoMx DSP, Human Whole Transcriptome Atlas (RNA) + IO Proteome Atlas (protein),
172 AOIs from three PDAC resections, Element AVITI paired-end 27 x 27 bp.

- `GeoMx_Analysis_Haab_PancDuct_Manuscript_042826.Rmd` - manuscript analysis (GeoMx QC, clustering,
  differential expression, Visium, TCGA-PAAD survival, DepMap drug response, power analysis)
- `Helper_functions_Pipeline_PancDuctHAAB_20251001.Rmd` - helper functions
- `metacells_calc.R` - metacell calculation

Raw data: GEO accession GSE______ (pending).
Input paths in the Rmds are absolute VAI HPC paths; edit them to your local copies.
