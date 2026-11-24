# devtools::install_github("jaromilfrossard/permuco", build_vignettes = TRUE)
# devtools::install_github("jaromilfrossard/permuco4brain", build_vignettes = TRUE)
# install.packages("reticulate")


library(permuco4brain)
library(permuco)
library(igraph)
library(abind)
library(future)
library(Matrix)
library(RcppCNPy)
library(reticulate)

# load data for permutation ANCOVA (PSD or spectral DFA analysis)

setwd(".../permuco_psd")
# setwd(".../permuco_dfa")

X1 <- py_load_object("X1.pkl")
X2 <- py_load_object("X2.pkl")

dim(X1)
dim(X2)

signal <- abind(X1, X2, along = 1)

dim(signal)

adjacency <- readMM("adjacency.mtx")

dim(adjacency)

graph <- graph_from_adjacency_matrix(
  adjacency,
  mode = "undirected",
  weighted = NULL,
  diag = FALSE
)

channels <- read.csv("channel_names.csv")
freqs <- read.csv("freqs.csv")

# assign channels names to the graph
V(graph)$name <- channels$channel
# assign channels to the channel dimension of the graph
dimnames(signal)[[3]] <- channels$channel

V(graph)$name
dimnames(signal)[[3]]

identical(
  V(graph)$name,
  dimnames(signal)[[3]]
)

# age and group info
metadata <- read.csv("metadata.csv")

head(metadata)

metadata$group <- factor(metadata$group)

# center age
metadata$age_c <- as.numeric(
  scale(
    metadata$age,
    center = TRUE,
    scale = FALSE
  )
)

dim(signal)[1]
nrow(metadata)
stopifnot(dim(signal)[1] == nrow(metadata))


# age adjusted group cluster test
# For a fixed-effects model containing nuisance variables such as age, 
# permuco uses the Freedman-Lane permutation procedure by default

plan(multisession)

# effect returns the effect of group (with correction for age)
# threshold = NULL gives an F threshold corresponding to a point-wise (p=0.05),
# computes a cluster-forming threshold from the 0.95 quantile of the chosen test statistic

# permuco4brain performs a mass-univariate ANCOVA, 
# it fits a separate ANCOVA at every frequency × channel combination

# The package's summary methods return cluster-level or individual-test results.
# https://jaromilfrossard.github.io/permuco4brain/reference/brainperm.html

# Export all significant clusters for both cluster-forming thresholds.
# install.packages("jsonlite")  # if needed

Xdesign <- model.matrix(~ group + age_c, data = metadata)
df1 <- sum(attr(Xdesign, "assign") == 1)
df2 <- nrow(Xdesign) - qr(Xdesign)$rank

freq_values <- as.numeric(freqs$freqs)
channel_names <- as.character(channels$channel)

stopifnot(
  length(freq_values) == dim(signal)[2],
  length(channel_names) == dim(signal)[3],
  !anyDuplicated(channel_names)
)

extract_results <- function(model_group, F_threshold) {
  tab <- summary(model_group)[["group"]]
  sig_tab <- tab[which(tab[["P(>mass)"]] < 0.05), , drop = FALSE]
  clust_data <- model_group$multiple_comparison$group$clustermass$data

  clusters <- lapply(seq_len(nrow(sig_tab)), function(i) {
    id <- sig_tab[["Cluster id"]][i]
    d <- clust_data[clust_data$cluster_id == id, , drop = FALSE]

    # Convert R indices to zero-based Python indices.
    freq_idx <- as.integer(d$sample - 1L)
    chan_idx <- as.integer(match(as.character(d$channel), channel_names) - 1L)

    stopifnot(
      length(freq_idx) > 0L,
      length(freq_idx) == length(chan_idx),
      !anyNA(freq_idx), !anyNA(chan_idx),
      all(freq_idx >= 0L & freq_idx < length(freq_values)),
      all(chan_idx >= 0L & chan_idx < length(channel_names))
    )

    list(
      cluster_id = as.integer(id),
      p_corrected = as.numeric(sig_tab[["P(>mass)"]][i]),
      # as.list keeps even one-element vectors as JSON arrays.
      freq_idx = as.list(sort(unique(freq_idx))),
      chan_idx = as.list(sort(unique(chan_idx))),
      freq_idx_pairs = as.list(freq_idx),
      chan_idx_pairs = as.list(chan_idx)
    )
  })

  # The plotting notebook expects frequency x channel.
  F_obs <- t(model_group$multiple_comparison$group$uncorrected$statistic)
  stopifnot(identical(dim(F_obs), c(length(freq_values), length(channel_names))))

  list(
    F_threshold = F_threshold,
    F_obs = F_obs,
    clusters = clusters
  )
}

results <- list()

for (p_form in c(0.01, 0.005)) {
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

jsonlite::write_json(
  list(
    freqs = as.list(freq_values),
    channel_names = as.list(channel_names),
    results = results
  ),
  path = "permuco_psd_results.json",
  # path = "permuco_dfa_results.json",
  auto_unbox = TRUE,
  matrix = "rowmajor",
  digits = NA,
  pretty = TRUE
)
