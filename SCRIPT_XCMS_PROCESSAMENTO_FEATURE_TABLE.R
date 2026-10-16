#-------------------------------------------------------------------------------
# Projeto: Metaboloma 2026
# Nome: PEDRO HUGO DINIZ GONÇALVES
# Data: 16/10/2026
# Script: Processamento dos dados .mzML
# Output: Feature_table.csv
#-------------------------------------------------------------------------------

library(xcms)
library(MSnbase)
library(ggplot2)

#-------------------------------------------------------------------------------
# IMPORTANDO OS ARQUIVOS
#-------------------------------------------------------------------------------
files <- list.files(
  "D:\\Users\\pedro\\Documents\\Documentos\\8 - Pesquisa\\Mestrado\\Mestrado Em Imunologia\\4 - Pesquisa\\treino Analise de Metaboloma\\malaria_LCMS",
  pattern = "\\.mzML$",
  full.names = TRUE
)

raw_data <- readMSData(
  files,
  mode = "onDisk"
)

#-------------------------------------------------------------------------------
# DEFININDO OS GRUPOS
#-------------------------------------------------------------------------------

# GRUPOS
# Naive
# Semi
# QC

sample_group <- sub("_.*", "", basename(files))

sample_group


#-------------------------------------------------------------------------------
# ENCONTRANDO OS PICOS - equivalente ao ROI extraction
#-------------------------------------------------------------------------------

cwp <- CentWaveParam(
  ppm = 15,
  peakwidth = c(5, 30),
  snthresh = 10
)

xdata <- findChromPeaks(
  raw_data,
  param = cwp
)



#-------------------------------------------------------------------------------
# ALINHAMENTO DE RT
#-------------------------------------------------------------------------------
xdata <- adjustRtime(
  xdata,
  param = ObiwarpParam()
)
# duvida: porque a amostra 8 foi usada como center sample

#-------------------------------------------------------------------------------
# AGRUPAR FEATURES
#-------------------------------------------------------------------------------
xdata <- groupChromPeaks(
  xdata,
  param = PeakDensityParam(
    sampleGroups = sample_group,
    bw = 5
  )
)

#-------------------------------------------------------------------------------
# PREENCHER PICOS AUSENTES
#-------------------------------------------------------------------------------

xdata <- fillChromPeaks(xdata)

#-------------------------------------------------------------------------------
# GERAR A MATRIZ
#-------------------------------------------------------------------------------

feature_matrix <- featureValues(
  xdata,
  value = "into"
)

dim(feature_matrix)


#-------------------------------------------------------------------------------
# MATRIZ LIMPA
#-------------------------------------------------------------------------------
feature_matrix <- featureValues(
  xdata,
  value = "into",
  filled = TRUE
)

feature_matrix[is.na(feature_matrix)] <- 0

X <- log2(feature_matrix + 1)

sample_group <- sub("_.*", "", basename(files))

table(sample_group)

#-------------------------------------------------------------------------------
# EXPORTANDO OS RESULTADOS
#-------------------------------------------------------------------------------

write.csv(feature_matrix, "feature_table.csv")
