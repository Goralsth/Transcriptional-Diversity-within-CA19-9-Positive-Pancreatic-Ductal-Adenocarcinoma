

############################################################
# FULL METACELL + HEATMAP WORKFLOW (Epi malignant vs nonmal)
# "BEST START" SEED MAPPING FOR NON-OVERLAPPING kNN METACELLS
#
# - Computes kNN (indices + distances) directly from PCA (FNN)
# - Scores each cell as a potential "best start" seed by how tight its local neighborhood is
# - Builds NON-overlapping metacells by iterating seeds in best->worst order (option 2)
# - Aggregates mean expression per metacell
# - Plots 4 heatmaps (Cluster1–4), malignant + nonmal together
############################################################

library(Seurat)
library(Matrix)
library(FNN)
library(pheatmap)

# ----------------------------
# USER SETTINGS
# ----------------------------
k       <- 100    # kNN computed from PCA
k_meta  <- 90     # target metacell size cap (subset of k)
dims_use <- 1:30
top_n   <- 50
seed    <- 1

# heatmap palette + clipped z display
hm_cols <- colorRampPalette(c("#0092b5", "white", "#BE75BA"))(101)
bk <- seq(-3, 3, length.out = 101)

# group colors (match your earlier annotation colors)
group_cols <- c("Epi malignant" = "#00BFC4", "Epi non-malignant" = "#F8766D")

# marker gene sets (must exist)
gene_sets <- list(
  Cluster1 = cluster1_markerGenes,
  Cluster2 = cluster2_markerGenes,
  Cluster3 = cluster3_markerGenes,
  Cluster4 = cluster4_markerGenes
)

# ----------------------------
# 1) Compute kNN indices + distances from PCA (FNN)
# ----------------------------
get_knn_from_pca <- function(obj, dims = 1:30, k = 100) {
  emb <- Embeddings(obj, "pca")[, dims, drop = FALSE]
  knn <- FNN::get.knn(emb, k = k)
  list(nn_idx = knn$nn.index, nn_dist = knn$nn.dist)  # both nCells x k
}

# ----------------------------
# 2) Score seeds: "best starts" have tight, compact neighborhoods
#    Score = -mean(distance to first k_meta neighbors)
#    (higher score = tighter = better seed)
# ----------------------------
score_seeds_from_knn <- function(nn_dist, k_meta = 40) {
  stopifnot(ncol(nn_dist) >= k_meta)
  -rowMeans(nn_dist[, 1:k_meta, drop = FALSE])
}

# Return indices in best->worst seed order
rank_seeds_from_scores <- function(scores) {
  order(scores, decreasing = TRUE)
}

# Optional: inspect the best starts (names + scores)
inspect_top_seeds <- function(cells, scores, n = 20) {
  ord <- order(scores, decreasing = TRUE)
  out <- data.frame(
    cell  = cells[ord[seq_len(min(n, length(ord)))]],
    score = scores[ord[seq_len(min(n, length(ord)))]],
    stringsAsFactors = FALSE
  )
  out
}

# ----------------------------
# 3) Build NON-overlapping metacells using ranked seeds + nn_idx
#    Uses PCA kNN list (FNN), NOT Seurat graph edges
# ----------------------------
# k_meta becomes a *minimum* metacell size (min_cells)
# - We try to make groups with at least k_meta cells.
# - If a seed can't reach k_meta (not enough unassigned neighbors), we SKIP it for now.
# - After all seeds, we merge leftovers into existing metacells whenever possible,
#   and only then create new metacells (which may still be < k_meta if truly impossible).

make_metacells_from_ranked_knn <- function(cells, nn_idx, seed_order,
                                           k_meta = 40, prefix = "MC") {
  stopifnot(length(cells) == nrow(nn_idx))
  
  assigned <- setNames(rep(FALSE, length(cells)), cells)
  mc_id <- setNames(rep(NA_character_, length(cells)), cells)
  mc <- 1
  
  # keep a list of metacells as vectors (so we can append leftovers later)
  mc_members <- list()
  
  for (seed_i in seed_order) {
    seed_cell <- cells[seed_i]
    if (assigned[seed_cell]) next
    
    nbr_cells <- cells[nn_idx[seed_i, ]]
    nbr_cells <- nbr_cells[!is.na(nbr_cells)]
    nbr_cells <- nbr_cells[!assigned[nbr_cells]]
    
    group <- unique(c(seed_cell, nbr_cells))
    
    # enforce MIN size: if we cannot reach k_meta, don't create a tiny metacell
    if (length(group) < k_meta) next
    
    # if you still want a CAP, set cap_size <- k_meta or another value; otherwise keep all available
    # here: keep exactly k_meta to make uniform sizes (comment out if you want variable sizes)
    group <- group[1:k_meta]
    
    mc_name <- paste0(prefix, "_", mc)
    mc_id[group] <- mc_name
    assigned[group] <- TRUE
    mc_members[[mc_name]] <- group
    mc <- mc + 1
  }
  
  # ----------------------------
  # Handle leftovers: try to MERGE them into existing metacells to avoid <k_meta
  # Strategy: for each leftover cell, assign it to the metacell of its nearest assigned neighbor.
  # This preserves non-overlap of "core" metacells but allows leftover absorption.
  # ----------------------------
  leftovers <- cells[!assigned]
  if (length(leftovers) > 0 && length(mc_members) > 0) {
    # map cell -> row index for nn_idx lookups
    cell_to_i <- setNames(seq_along(cells), cells)
    
    for (c0 in leftovers) {
      i0 <- cell_to_i[[c0]]
      
      # nearest assigned neighbor among its nn list
      nbrs <- cells[nn_idx[i0, ]]
      nbrs <- nbrs[!is.na(nbrs)]
      nbrs_assigned <- nbrs[assigned[nbrs]]
      
      if (length(nbrs_assigned) == 0) next
      
      # take the closest assigned neighbor (first in nn_idx order)
      anchor <- nbrs_assigned[1]
      anchor_mc <- mc_id[[anchor]]
      
      mc_id[[c0]] <- anchor_mc
      assigned[[c0]] <- TRUE
      mc_members[[anchor_mc]] <- c(mc_members[[anchor_mc]], c0)
    }
  }
  
  # any remaining leftovers that couldn't be merged: create new metacells
  leftovers2 <- cells[!assigned]
  if (length(leftovers2) > 0) {
    # make them into chunks of size k_meta where possible
    chunks <- split(leftovers2, ceiling(seq_along(leftovers2) / k_meta))
    
    for (grp in chunks) {
      mc_name <- paste0(prefix, "_", mc)
      mc_id[grp] <- mc_name
      assigned[grp] <- TRUE
      mc_members[[mc_name]] <- grp
      mc <- mc + 1
    }
  }
  
  # OPTIONAL: warn if any metacells ended up smaller than k_meta (can happen at the end)
  final_sizes <- table(mc_id)
  small <- names(final_sizes)[final_sizes < k_meta]
  if (length(small) > 0) {
    warning("Some metacells are < k_meta (unavoidable at dataset boundary): ",
            paste0(head(small, 20), collapse = ", "),
            if (length(small) > 20) " ..." else "")
  }
  
  mc_id
}


# ----------------------------
# 4) Aggregate expression per metacell (mean of RNA data)
# ----------------------------
aggregate_metacell_expr <- function(obj, group_col = "metacell",
                                    assay = "RNA", layer = "data") {
  mat <- tryCatch(
    GetAssayData(obj, assay = assay, layer = layer),
    error = function(e) GetAssayData(obj, assay = assay, slot = layer) # backward compat
  )
  
  grp <- obj[[group_col]][, 1]
  stopifnot(!any(is.na(grp)))
  grp_levels <- unique(grp)
  
  M <- Matrix::sparseMatrix(
    i = seq_along(grp),
    j = match(grp, grp_levels),
    x = 1
  )
  rownames(M) <- colnames(mat)  # cells
  colnames(M) <- grp_levels     # metacells
  
  expr_sum <- mat %*% M
  sizes <- Matrix::colSums(M)
  expr_mean <- t(t(expr_sum) / as.numeric(sizes))
  
  list(expr = expr_mean, sizes = sizes)
}

# ----------------------------
# 5) Prep matrix for pheatmap(scale="row") safely
# ----------------------------
prep_for_pheatmap <- function(mat, genes) {
  genes <- intersect(genes, rownames(mat))
  if (length(genes) == 0) stop("No genes from this set found in expression matrix.")
  
  m <- as.matrix(mat[genes, , drop = FALSE])
  m[!is.finite(m)] <- 0
  
  sds <- apply(m, 1, sd, na.rm = TRUE)
  keep <- is.finite(sds) & sds > 0
  m <- m[keep, , drop = FALSE]
  m
}

# ----------------------------
# 6) Plot one cluster heatmap with malignant+nonmal metacells together
# ----------------------------
plot_cluster_metacell_heatmap <- function(cluster_name, genes, top_n = 50,
                                          mc_expr_malig, mc_expr_nonmal,
                                          mc_sizes_malig, mc_sizes_nonmal) {
  
  genes_m <- intersect(genes, rownames(mc_expr_malig))
  genes_n <- intersect(genes, rownames(mc_expr_nonmal))
  genes_use <- head(intersect(genes_m, genes_n), top_n)
  
  mat_combined <- cbind(as.matrix(mc_expr_malig), as.matrix(mc_expr_nonmal))
  m <- prep_for_pheatmap(mat_combined, genes_use)
  
  ann_col <- data.frame(
    group = c(rep("Epi malignant", ncol(mc_expr_malig)),
              rep("Epi non-malignant", ncol(mc_expr_nonmal))),
    metacell_size = c(as.numeric(mc_sizes_malig), as.numeric(mc_sizes_nonmal))
  )
  rownames(ann_col) <- colnames(mat_combined)
  ann_col <- ann_col[colnames(m), , drop = FALSE]
  
  pheatmap::pheatmap(
    m,
    scale = "row",
    color = hm_cols,
    breaks = bk,
    cluster_cols = TRUE,
    cluster_rows = TRUE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    annotation_col = ann_col,
    annotation_colors = list(group = group_cols),
    main = paste0(cluster_name, " markers (metacells; row z clipped ±3; top ",
                  min(top_n, length(genes_use)), " genes)")
  )
}

# ============================================================
# RUN IT
# ============================================================

set.seed(seed)

# (A) Malignant: compute kNN + seed scores + ranked non-overlapping metacells
knn_m <- get_knn_from_pca(obj_epi_malig, dims = dims_use, k = k)
scores_m <- score_seeds_from_knn(knn_m$nn_dist, k_meta = k_meta)
seed_order_m <- rank_seeds_from_scores(scores_m)

cells_m <- colnames(obj_epi_malig)

# OPTIONAL: map/inspect the "best starts"
top_seeds_m <- inspect_top_seeds(cells_m, scores_m, n = 20)
print(top_seeds_m)
print(summary(scores_m))
print(quantile(scores_m, c(0.01, 0.05, 0.1, 0.5, 0.9, 0.95, 0.99)))

obj_epi_malig$metacell <- make_metacells_from_ranked_knn(
  cells = cells_m,
  nn_idx = knn_m$nn_idx,
  seed_order = seed_order_m,
  k_meta = k_meta,
  prefix = "EpiMal_MC"
)

# (B) Non-malignant: compute kNN + seed scores + ranked non-overlapping metacells
knn_n <- get_knn_from_pca(obj_epi_nonmal, dims = dims_use, k = k)
scores_n <- score_seeds_from_knn(knn_n$nn_dist, k_meta = k_meta)
seed_order_n <- rank_seeds_from_scores(scores_n)

cells_n <- colnames(obj_epi_nonmal)

# OPTIONAL: map/inspect the "best starts"
top_seeds_n <- inspect_top_seeds(cells_n, scores_n, n = 20)
print(top_seeds_n)
print(summary(scores_n))
print(quantile(scores_n, c(0.01, 0.05, 0.1, 0.5, 0.9, 0.95, 0.99)))

obj_epi_nonmal$metacell <- make_metacells_from_ranked_knn(
  cells = cells_n,
  nn_idx = knn_n$nn_idx,
  seed_order = seed_order_n,
  k_meta = k_meta,
  prefix = "EpiNonMal_MC"
)

# (C) Sanity checks on metacell sizes
sizes_m <- table(obj_epi_malig$metacell)
sizes_n <- table(obj_epi_nonmal$metacell)
print(summary(as.numeric(sizes_m)))
print(summary(as.numeric(sizes_n)))

# (D) Aggregate mean expression per metacell
mc_malig <- aggregate_metacell_expr(obj_epi_malig, group_col = "metacell", layer = "data")
mc_nonmal <- aggregate_metacell_expr(obj_epi_nonmal, group_col = "metacell", layer = "data")

mc_expr_malig <- mc_malig$expr
mc_expr_nonmal <- mc_nonmal$expr
mc_sizes_malig <- mc_malig$sizes
mc_sizes_nonmal <- mc_nonmal$sizes

# (E) Plot heatmaps per cluster (malignant + nonmal together)
plot_cluster_metacell_heatmap("Cluster1", gene_sets$Cluster1, top_n = top_n,
                              mc_expr_malig = mc_expr_malig, mc_expr_nonmal = mc_expr_nonmal,
                              mc_sizes_malig = mc_sizes_malig, mc_sizes_nonmal = mc_sizes_nonmal)

plot_cluster_metacell_heatmap("Cluster2", gene_sets$Cluster2, top_n = top_n,
                              mc_expr_malig = mc_expr_malig, mc_expr_nonmal = mc_expr_nonmal,
                              mc_sizes_malig = mc_sizes_malig, mc_sizes_nonmal = mc_sizes_nonmal)

plot_cluster_metacell_heatmap("Cluster3", gene_sets$Cluster3, top_n = top_n,
                              mc_expr_malig = mc_expr_malig, mc_expr_nonmal = mc_expr_nonmal,
                              mc_sizes_malig = mc_sizes_malig, mc_sizes_nonmal = mc_sizes_nonmal)

plot_cluster_metacell_heatmap("Cluster4", gene_sets$Cluster4, top_n = top_n,
                              mc_expr_malig = mc_expr_malig, mc_expr_nonmal = mc_expr_nonmal,
                              mc_sizes_malig = mc_sizes_malig, mc_sizes_nonmal = mc_sizes_nonmal)
