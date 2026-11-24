# devtools::install_github("jaromilfrossard/permuco", build_vignettes = TRUE)
# devtools::install_github("jaromilfrossard/permuco4brain", build_vignettes = TRUE)
# install.packages("reticulate")
# install.packages("jsonlite")

library(permuco4brain)
library(permuco)
library(igraph)
library(abind)
library(future)
library(Matrix)
library(reticulate)

# Load data for permutation ANCOVA (aperiodic analysis)

setwd(".../permuco_aperiodic")

X1 <- py_load_object("X1.pkl")
X2 <- py_load_object("X2.pkl")

stopifnot(
  length(dim(X1)) == 2L,
  length(dim(X2)) == 2L,
  ncol(X1) == ncol(X2)
)

signal <- abind(X1, X2, along = 1)

# brainperm requires subjects x samples x channels.
# Aperiodic data have no frequency axis, so use one dummy sample.
n_sub <- nrow(signal)
n_chan <- ncol(signal)
signal <- array(signal, dim = c(n_sub, 1L, n_chan))

adjacency <- readMM("adjacency.mtx")
channels <- read.csv("channel_names.csv")
channel_names <- as.character(channels$channel)

stopifnot(
  length(channel_names) == n_chan,
  !anyNA(channel_names),
  all(nzchar(channel_names)),
  !anyDuplicated(channel_names),
  all(dim(adjacency) == c(n_chan, n_chan))
)

graph <- graph_from_adjacency_matrix(
  adjacency,
  mode = "undirected",
  weighted = NULL,
  diag = FALSE
)

# Assign channel names to the graph and signal.
V(graph)$name <- channel_names
dimnames(signal) <- list(NULL, NULL, channel_names)
stopifnot(identical(V(graph)$name, dimnames(signal)[[3]]))

# Age and group information (metadata rows must follow X1, then X2).
metadata <- read.csv("metadata.csv")
metadata$group <- factor(metadata$group)
metadata$age_c <- as.numeric(scale(metadata$age, center = TRUE, scale = FALSE))

stopifnot(
  dim(signal)[1] == nrow(metadata),
  !anyNA(metadata$group),
  all(is.finite(metadata$age_c))
)

# Age-adjusted group cluster test.
# A mass-univariate ANCOVA is fitted at each channel.
# Freedman-Lane permutations; cluster-mass correction across channels.
plan(multisession)

Xdesign <- model.matrix(~ group + age_c, data = metadata)
df1 <- sum(attr(Xdesign, "assign") == 1)
df2 <- nrow(Xdesign) - qr(Xdesign)$rank
stopifnot(df1 > 0L, df2 > 0L, qr(Xdesign)$rank == ncol(Xdesign))

# Extract all significant spatial clusters and observed F-statistics.
extract_results <- function(model_group, F_threshold) {
  tab <- summary(model_group)[["group"]]
  clust_data <- model_group$multiple_comparison$group$clustermass$data

  clusters <- list()
  if (!is.null(tab) && nrow(tab) > 0L) {
    sig_tab <- tab[which(tab[["P(>mass)"]] < 0.05), , drop = FALSE]

    clusters <- lapply(seq_len(nrow(sig_tab)), function(i) {
      id <- sig_tab[["Cluster id"]][i]
      d <- clust_data[clust_data$cluster_id == id, , drop = FALSE]

      # Convert R channel indices to zero-based Python indices.
      chan_idx <- as.integer(match(as.character(d$channel), channel_names) - 1L)

      stopifnot(
        length(chan_idx) > 0L,
        !anyNA(chan_idx),
        all(chan_idx >= 0L & chan_idx < length(channel_names))
      )

      list(
        cluster_id = as.integer(id),
        p_corrected = as.numeric(sig_tab[["P(>mass)"]][i]),
        # as.list keeps single-channel clusters as JSON arrays.
        chan_idx = as.list(sort(unique(chan_idx)))
      )
    })
  }

  # Only one sample per channel: export F_obs as a one-dimensional array.
  statistic <- model_group$multiple_comparison$group$uncorrected$statistic
  stopifnot(length(statistic) == length(channel_names))
  if (!is.null(dim(statistic))) {
    stopifnot(length(dim(statistic)) == 2L,
              any(dim(statistic) == 1L))
  }
  F_obs <- as.numeric(statistic)

  list(
    F_threshold = F_threshold,
    F_obs = as.list(F_obs),
    clusters = clusters
  )
}

# Retain the original aperiodic cluster-forming thresholds.
# Change to c(0.01, 0.005) to match the PSD/DFA thresholds exactly.
thresholds <- c(0.05, 0.01)
results <- list()

for (p_form in thresholds) {
  F_threshold <- qf(1 - p_form, df1 = df1, df2 = df2)

  model_group <- brainperm(
    signal ~ group + age_c,
    data = metadata,
    graph = graph,
    np = 5000,
    method = "freedman_lane",
    test = "fisher",
    threshold = F_threshold,
    multcomp = "clustermass",
    effect = 1
  )

  print(summary(model_group))
  results[[as.character(p_form)]] <- extract_results(model_group, F_threshold)
}

# Export all thresholds and significant clusters into one JSON file.
jsonlite::write_json(
  list(
    channel_names = as.list(channel_names),
    results = results
  ),
  path = "permuco_aperiodic_results.json",
  auto_unbox = TRUE,
  digits = NA,
  pretty = TRUE
)
