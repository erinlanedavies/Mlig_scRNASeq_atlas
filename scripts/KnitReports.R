## knit Rmarkdown documents

#setwd("~/Projects/Erin/M_lignano/Mlig_scRNASeq_atlas/")

#if (file.exists(".Rprofile")) source(".Rprofile")
#renv::load(project = getwd())

#rmarkdown::render(
#  "Rmarkdown/00_CreateSeuratFromCounts.Rmd",
#  output_file = "00_CreateSeuratFromCounts.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/00_1_CreateSeuratFromCounts_S1.Rmd",
#  output_file = "00_1_CreateSeuratFromCounts_S1.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

rmarkdown::render(
  "Rmarkdown/00_2_CompareDASH_noDASH.Rmd",
  output_file = "00_2_CompareDASH_noDASH.html",
  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
)


#rmarkdown::render(
#  "Rmarkdown/01_ComputeQCMetrics.Rmd",
#   output_file = "01_ComputeQCMetrics.html",
#   output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(  
#  "Rmarkdown/02_FilterPlotQCData.Rmd",
#   output_file = "02_FilterPlotQCData.html",
#   output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/03_ComputeSCT.Rmd",
#  output_file = "03_ComputeSCT.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/04_IntegrateSeuratObjects.Rmd",
#   output_file = "04_IntegrateSeuratObjects.html",
#   output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/05_ComputeModuleScores.Rmd",
#  output_file = "05_ComputeModuleScores.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/06_Export_M_lignano_to_H5AD.Rmd",
#  output_file = "06_Export_M_lignano_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/09_1_AddSAMapAnnotationMajorCellType.Rmd",
#  output_file = "09_1_AddSAMapAnnotationMajorCellType.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/01_ComputeQCMetrics.Rmd",
#  output_file = "01_ComputeQCMetrics.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "02_IntegrateSeurat.Rmd",
#  output_file = "02_IntegrateSeurat.html",
#  output_dir  = "../results/rmarkdown_reports"
#)

#rm(list=ls())
#gc()

#rmarkdown::render(
#  "Rmarkdown/04_IntegrateSeuratObjects.Rmd",
#  output_file = "04_IntegrateSeuratObjects.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/05_ComputeModuleScores.Rmd",
#   output_file = "05_ComputeModuleScores.html",
#   output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/06_Export_M_lignano_to_H5AD.Rmd",
#  output_file = "06_Export_M_lignano_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/06_1_Export_M_lignano_Neural_to_H5AD.Rmd",
#  output_file = "06_1_Export_M_lignano_Neural_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/06_2_Export_M_lignano_Digestive_System_to_H5AD.Rmd",
#  output_file = "06_2_Export_M_lignano_Digestive_System_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/06_7_Export_M_lignano_Secretory_cells_to_H5AD.Rmd",
#  output_file = "06_7_Export_M_lignano_Secretory_cells_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/08_PrepareReferenceAtlas_S_mansoni.Rmd",
#  output_file = "08_PrepareReferenceAtlas_S_mansoni.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/08_1_Export_S_mansoni_to_H5AD.Rmd",
#  output_file = "08_1_Export_S_mansoni_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/07_0_PrepareReferenceAtlas_S_mediterranea.Rmd",
#  output_file = "07_0_PrepareReferenceAtlas_S_mediterranea.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/07_1_Subset_S_mediterranea_Intestine_to_H5AD.Rmd",
#  output_file = "07_1_Subset_S_mediterranea_Intestine_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#		    "Rmarkdown/07_2_Subset_S_mediterranea_Cathepsin_positive_cells_to_H5AD.Rmd",
#		      output_file = "07_2_Subset_S_mediterranea_Cathepsin_positive_cells_to_H5AD.html",
#		      output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#  )

#rmarkdown::render(
#  "Rmarkdown/07_5_Subset_S_mediterranea_Neural_cells_to_H5AD.Rmd",
#  output_file = "07_5_Subset_S_mediterranea_Neural_cells_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/07_7_Subset_S_mediterranea_Parapharyngeal_cells_to_H5AD.Rmd",
#  output_file = "07_7_Subset_S_mediterranea_Parapharyngeal_cells_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/08_9_Subset_S_mansoni_flame_cells_to_H5AD.Rmd",
#  output_file = "08_9_Subset_S_mansoni_flame_cells_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)


#rmarkdown::render(
#  "Rmarkdown/08_2_Subset_S_mansoni_Parenchyma_cells_to_H5AD.Rmd",
#  output_file = "08_2_Subset_S_mansoni_Parenchyma_cells_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/06_3_Export_M_lignano_Cathepsin_to_H5AD.Rmd",
#  output_file = "06_3_Export_M_lignano_Cathepsin_to_H5AD.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#		    "Rmarkdown/06_4_Export_M_lignano_Reproductive_System_to_H5AD.Rmd",
#		      output_file = "06_4_Export_M_lignano_Reproductive_System_to_H5AD.html",
#		      output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#		      )

#rmarkdown::render(
#  "Rmarkdown/07_PrepareReferenceAtlas_S_mediterranea.Rmd",
#  output_file = "07_PrepareReferenceAtlas_S_mediterranea.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#		    "Rmarkdown/07_2_Subset_S_mediterranea_Intestine_to_H5AD.Rmd",
#		      output_file = "07_2_Subset_S_mediterranea_Intestine_to_H5AD.html",
#		      output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#		      )

#rmarkdown::render(
#		  "Rmarkdown/09_GO_enrichment_gut.Rmd",
#		  output_file = "09_GO_enrichment_gut.html",
#		  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)

#rmarkdown::render(
#  "Rmarkdown/08_PrepareReferenceAtlas_S_mansoni.Rmd",
#  output_file = "08_PrepareReferenceAtlas_S_mansoni.html",
#  output_dir  = "/data/Mlig_scRNA_Seq/Francisco/Mlig_scRNASeq_atlas/results/rmarkdown_reports"
#)
