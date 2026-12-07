library(coda)
library(Hmsc)
library(pROC)
library(ggplot2)

project_dir <- "E:/AB JSDM/paper1/data"
data <- read.csv(
  file.path(project_dir, "data", "data.csv"),
  fileEncoding = "GBK", stringsAsFactors = TRUE
)
model_dir <- file.path(project_dir, "model")

XData <- data.frame(Reef = data$Reef, Season = data$Season, data[, 5:23])
nutrients <- c("SiO2", "PO43", "NH4", "NO2", "NO3")
XData[nutrients] <- lapply(XData[nutrients], pmax, 0)

YData <- data[, 24:ncol(data)]
present <- YData > 0
positive_times <- apply(present, 2, function(x) length(unique(data$Time[which(x)])))
selected <- colSums(present, na.rm = TRUE) >= 30 & positive_times >= 6
YData <- YData[, selected, drop = FALSE]
Y_occ <- 1 * (YData > 0)
Y_cond <- log(YData)
Y_cond[YData == 0] <- NA
network_species <- names(YData)

study_design <- data.frame(sample = factor(data$ID), time = factor(data$Time),
                           spatial = factor(data$SID))

spatial_coords <- unique(data.frame(
  SID = as.character(data$SID),
  longitude = as.numeric(data$Lon), latitude = as.numeric(data$Lat)
))
stopifnot(!anyNA(spatial_coords), !anyDuplicated(spatial_coords$SID),
          !anyDuplicated(spatial_coords[c("longitude", "latitude")]))
rownames(spatial_coords) <- spatial_coords$SID
xy <- as.matrix(spatial_coords[levels(study_design$spatial), c("longitude", "latitude")])
stopifnot(identical(rownames(xy), levels(study_design$spatial)))

time_levels <- levels(study_design$time)
time_dates <- as.Date(paste0(gsub("[[:space:]]+", "-", trimws(time_levels)), "-01"))
stopifnot(!anyNA(time_dates), !anyDuplicated(time_dates))
time_coords <- matrix(
  as.numeric(time_dates - min(time_dates)) / 365.25,
  ncol = 1, dimnames = list(time_levels, "years_since_first_survey")
)

ran_levels <- list(
  spatial = setPriors(HmscRandomLevel(sData = xy, longlat = TRUE), nfMin = 1, nfMax = 2),
  time = setPriors(HmscRandomLevel(sData = time_coords), nfMin = 1, nfMax = 2)
)

base_formula <- ~ Reef + Season + Year + scale(Depth) +
  scale(log(PO43 + 0.0001)) + scale(log(NO3 + 0.0001)) + scale(DO)
extra_terms <- list(
  "4.1" = ~ . + scale(Chla) + scale(SS) + scale(Temperature) + scale(Salinity),
  "4.2" = ~ . + scale(Chla) + scale(SS) + scale(Salinity) +
    poly(scale(Temperature), 2, raw = TRUE),
  "4.3" = ~ . + scale(Chla) + scale(SS) + poly(scale(Salinity), 2, raw = TRUE) +
    scale(Temperature),
  "4.4" = ~ . + poly(scale(Chla), 2, raw = TRUE) + scale(SS) +
    scale(Temperature) + scale(Salinity),
  "4.5" = ~ . + scale(SS) + scale(Salinity) + poly(scale(Chla), 2, raw = TRUE) +
    poly(scale(Temperature), 2, raw = TRUE),
  "4.6" = ~ . + scale(Chla) + scale(SS) + poly(scale(Temperature), 2, raw = TRUE) +
    poly(scale(Salinity), 2, raw = TRUE),
  "4.7" = ~ . + poly(scale(Chla), 2, raw = TRUE) + scale(SS) + scale(Temperature) +
    poly(scale(Salinity), 2, raw = TRUE),
  "4.8" = ~ . + scale(SS) + poly(scale(Chla), 2, raw = TRUE) +
    poly(scale(Temperature), 2, raw = TRUE) + poly(scale(Salinity), 2, raw = TRUE)
)
formulas <- lapply(extra_terms, function(x) update(base_formula, x))

build_models <- function(formula) {
  list(
    occurrence = Hmsc(
      Y = Y_occ, XData = XData, XFormula = formula, studyDesign = study_design,
      ranLevels = ran_levels, distr = "probit", YScale = FALSE
    ),
    abundance = Hmsc(
      Y = Y_cond, XData = XData, XFormula = formula, studyDesign = study_design,
      ranLevels = ran_levels, distr = "normal", YScale = FALSE
    )
  )
}

n_chains <- 4
samples <- 4000
transient <- 8000
thin <- 10
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_along(formulas)) {
  model_name <- names(formulas)[i]
  message("Fitting model ", model_name)
  set.seed(100 + i)
  models <- lapply(
    build_models(formulas[[i]]), sampleMcmc,
    thin = thin, samples = samples, transient = transient,
    nChains = n_chains, nParallel = n_chains, initPar = NULL
  )
  models$network_species <- network_species
  filename <- sprintf("models_hurdle_%s_chains%d_samp%d_thin%d.rda",
                      model_name, n_chains, samples, thin)
  save(models, file = file.path(model_dir, filename))
  rm(models)
}
