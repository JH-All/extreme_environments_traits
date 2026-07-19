set.seed(20260719)

# Regional species pool and latent stress-tolerance axes
n_species <- 160
n_sites_per_metacommunity <- 30
species_per_site <- 30

species <- paste0("sp_", seq_len(n_species))

stress_axes <- scale(
  matrix(rnorm(n_species * 3), nrow = n_species, ncol = 3)
)

colnames(stress_axes) <- c(
  "stress_axis_1",
  "stress_axis_2",
  "stress_axis_3"
)
rownames(stress_axes) <- species



# Candidate trait pool: 10 traditional + 3 stress-relevant
# All traits are continuous, so every 10-trait matrix has
# the same number and type of variables.

remove_stress_signal <- function(x) {
  residuals(
    lm(
      x ~ stress_axes[, 1] +
        stress_axes[, 2] +
        stress_axes[, 3]
    )
  )
}

traditional_traits <- as.data.frame(
  replicate(
    10,
    remove_stress_signal(rnorm(n_species))
  )
)

names(traditional_traits) <- paste0("traditional_", 1:10)
rownames(traditional_traits) <- species

stress_traits <- data.frame(
  stress_relevant_1 =
    1.10 * stress_axes[, 1] + rnorm(n_species, 0, 0.25),
  stress_relevant_2 =
    1.10 * stress_axes[, 2] + rnorm(n_species, 0, 0.25),
  stress_relevant_3 =
    1.10 * stress_axes[, 3] + rnorm(n_species, 0, 0.25)
)

rownames(stress_traits) <- species

candidate_traits <- cbind(
  traditional_traits,
  stress_traits
)

traditional_names <- colnames(traditional_traits)
stress_names <- colnames(stress_traits)


# Simulate two metacommunities from the same regional pool

assemble_metacommunity <- function(
    site_optima,
    selection_sd = 0.62,
    background_probability = 0.00001) {
  
  community <- matrix(
    0,
    nrow = nrow(site_optima),
    ncol = n_species,
    dimnames = list(NULL, species)
  )
  
  for (i in seq_len(nrow(site_optima))) {
    
    squared_distance <-
      (stress_axes[, 1] - site_optima[i, 1])^2 +
      (stress_axes[, 2] - site_optima[i, 2])^2 +
      (stress_axes[, 3] - site_optima[i, 3])^2
    
    selection_weights <-
      exp(-squared_distance / (2 * selection_sd^2)) +
      background_probability
    
    selected_species <- sample(
      species,
      size = species_per_site,
      replace = FALSE,
      prob = selection_weights
    )
    
    community[i, selected_species] <- 1
  }
  
  community
}

non_extreme_optima <- cbind(
  rnorm(n_sites_per_metacommunity, mean = -0.75, sd = 0.35),
  rnorm(n_sites_per_metacommunity, mean = -0.45, sd = 0.35),
  rnorm(n_sites_per_metacommunity, mean = -0.60, sd = 0.35)
)

extreme_optima <- cbind(
  rnorm(n_sites_per_metacommunity, mean = 0.75, sd = 0.35),
  rnorm(n_sites_per_metacommunity, mean = 0.45, sd = 0.35),
  rnorm(n_sites_per_metacommunity, mean = 0.60, sd = 0.35)
)

comm_non_extreme <- assemble_metacommunity(non_extreme_optima)
comm_extreme <- assemble_metacommunity(extreme_optima)

rownames(comm_non_extreme) <-
  paste0("NE_", seq_len(n_sites_per_metacommunity))

rownames(comm_extreme) <-
  paste0("EX_", seq_len(n_sites_per_metacommunity))

community_matrix <- rbind(
  comm_non_extreme,
  comm_extreme
)

environment <- factor(
  rep(
    c("Non-extreme assemblages", "Extreme assemblages"),
    each = n_sites_per_metacommunity
  ),
  levels = c("Non-extreme assemblages", "Extreme assemblages")
)


# Standardized Euclidean functional space and
# metacommunity-centroid distance

trait_space <- function(traits) {
  
  # Standardize every continuous trait to mean 0 and SD 1.
  standardized_traits <- scale(traits)
  
  # Calculate Euclidean distances among species.
  euclidean_distance <- dist(
    standardized_traits,
    method = "euclidean"
  )
  
  pcoa_result <- cmdscale(
    euclidean_distance,
    k = 2,
    eig = TRUE
  )
  
  scores <- pcoa_result$points
  
  rownames(scores) <- rownames(traits)
  scores
}

community_centroids <- function(species_scores) {
  
  ordered_community <- community_matrix[
    ,
    rownames(species_scores),
    drop = FALSE
  ]
  
  ordered_community %*% species_scores /
    rowSums(ordered_community)
}

between_centroid_distance <- function(site_centroids) {
  
  non_extreme_centroid <- colMeans(
    site_centroids[environment == "Non-extreme assemblages", , drop = FALSE]
  )
  
  extreme_centroid <- colMeans(
    site_centroids[environment == "Extreme assemblages", , drop = FALSE]
  )
  
  sqrt(
    sum(
      (non_extreme_centroid - extreme_centroid)^2
    )
  )
}

evaluate_trait_set <- function(trait_names, return_scores = FALSE) {
  
  species_scores <- trait_space(
    candidate_traits[, trait_names, drop = FALSE]
  )
  
  site_centroids <- community_centroids(species_scores)
  centroid_distance <- between_centroid_distance(site_centroids)
  
  if (return_scores) {
    return(
      list(
        species_scores = species_scores,
        site_centroids = site_centroids,
        centroid_distance = centroid_distance
      )
    )
  }
  
  centroid_distance
}


# Evaluate every 10-trait combination from the 13 traits

trait_combinations <- combn(
  colnames(candidate_traits),
  10,
  simplify = FALSE
)

combination_results <- data.frame(
  combination_id = seq_along(trait_combinations),
  n_stress_traits = vapply(
    trait_combinations,
    function(x) sum(x %in% stress_names),
    integer(1)
  ),
  centroid_distance = vapply(
    trait_combinations,
    evaluate_trait_set,
    numeric(1)
  )
)

combination_results$traits <- vapply(
  trait_combinations,
  paste,
  collapse = "; ",
  character(1)
)

# Baseline: the only matrix containing all 10 traditional traits.
baseline_index <- which(
  combination_results$n_stress_traits == 0
)

baseline_traits <- trait_combinations[[baseline_index]]
baseline_result <- evaluate_trait_set(
  baseline_traits,
  return_scores = TRUE
)

# Representative partial replacement: among the 120 matrices containing
# all three stress-relevant traits, select the one closest to the median.
three_stress_indices <- which(
  combination_results$n_stress_traits == 3
)

median_three_stress <- median(
  combination_results$centroid_distance[three_stress_indices]
)

representative_index <- three_stress_indices[
  which.min(
    abs(
      combination_results$centroid_distance[three_stress_indices] -
        median_three_stress
    )
  )
]

representative_traits <- trait_combinations[[representative_index]]
representative_result <- evaluate_trait_set(
  representative_traits,
  return_scores = TRUE
)



# Plotting functions for panels A and B

ellipse_coordinates <- function(x, y, level = 0.95, n = 200) {
  
  xy <- cbind(x, y)
  centre <- colMeans(xy)
  covariance <- cov(xy)
  
  angles <- seq(0, 2 * pi, length.out = n)
  
  unit_circle <- rbind(
    cos(angles),
    sin(angles)
  )
  
  decomposition <- eigen(
    covariance,
    symmetric = TRUE
  )
  
  transformation <- decomposition$vectors %*%
    diag(sqrt(pmax(decomposition$values, 0)), 2) %*%
    unit_circle * sqrt(qchisq(level, df = 2))
  
  sweep(
    t(transformation),
    2,
    centre,
    "+"
  )
}

plot_metacommunities <- function(
    site_centroids,
    panel_title,
    centroid_distance,
    show_legend = FALSE) {
  
  colours <- c("#6A3D9A", "#C45100")
  
  displayed_centroids <- site_centroids[, 1:2, drop = FALSE]
  
  x_padding <- diff(range(displayed_centroids[, 1])) * 0.15
  y_padding <- diff(range(displayed_centroids[, 2])) * 0.15
  
  plot(
    displayed_centroids[, 1],
    displayed_centroids[, 2],
    type = "n",
    xlim = range(displayed_centroids[, 1]) + c(-x_padding, x_padding),
    ylim = range(displayed_centroids[, 2]) + c(-y_padding, y_padding),
    xlab = "PCoA axis 1",
    ylab = "PCoA axis 2",
    main = "",
    bty = "l"
  )
  
  mtext(
    panel_title,
    side = 3,
    line = 1.45,
    adj = 0,
    font = 2,
    cex = 1.12
  )
  
  mtext(
    sprintf(
      "Two-axis centroid distance = %.2f",
      centroid_distance
    ),
    side = 3,
    line = 0.20,
    adj = 0,
    cex = 0.88
  )
  
  for (g in seq_along(levels(environment))) {
    
    index <- environment == levels(environment)[g]
    
    ellipse <- ellipse_coordinates(
      displayed_centroids[index, 1],
      displayed_centroids[index, 2]
    )
    
    polygon(
      ellipse,
      border = colours[g],
      col = adjustcolor(colours[g], alpha.f = 0.10),
      lwd = 2.2,
      lty = 2
    )
    
    points(
      displayed_centroids[index, 1],
      displayed_centroids[index, 2],
      pch = 21,
      bg = colours[g],
      col = "black",
      lwd = 0.85,
      cex = 1.25
    )
  }
  
  if (show_legend) {
    legend(
      "topleft",
      legend = levels(environment),
      pt.bg = colours,
      col = "black",
      pch = 21,
      pt.lwd = 0.85,
      pt.cex = 1.30,
      bty = "n",
      cex = 0.92
    )
  }
}



# Panel C: combinatorial sensitivity analysis

plot_sensitivity <- function(results) {
  
  baseline_distance <- results$centroid_distance[
    results$n_stress_traits == 0
  ]
  
  y_range <- range(results$centroid_distance)
  y_padding <- diff(y_range) * 0.14
  
  plot(
    NA,
    xlim = c(-0.45, 3.45),
    ylim = y_range + c(-0.05, 1) * y_padding,
    xaxt = "n",
    xlab = "",
    ylab = "Distance between metacommunity centroids",
    main = "",
    bty = "l"
  )
  
  mtext(
    "C. Sensitivity analysis",
    side = 3,
    line = 1.45,
    adj = 0,
    font = 2,
    cex = 1.12
  )
  
  axis(
    side = 1,
    at = 0:3,
    labels = 0:3,
    cex.axis = 1.06
  )
  
  mtext(
    "Combinations: 1, 30, 135, and 120",
    side = 1,
    line = 1.9,
    cex = 0.82
  )
  
  mtext(
    "Number of stress-relevant traits",
    side = 1,
    line = 3.5,
    cex = 1.10
  )
  
  abline(
    h = baseline_distance,
    col = "darkgray",
    lty = 2,
    lwd = 2.2
  )
  
  boxplot(
    list(
      results$centroid_distance[results$n_stress_traits == 1],
      results$centroid_distance[results$n_stress_traits == 2],
      results$centroid_distance[results$n_stress_traits == 3]
    ),
    at = c(1, 2, 3),
    add = TRUE,
    axes = FALSE,
    outline = FALSE,
    boxwex = 0.48,
    border = "black",
    col = "darkgray",
    boxlwd = 1.5,
    whisklwd = 1.5,
    staplelwd = 1.5,
    medcol = "black",
    medlwd = 2.4
  )
  
  set.seed(20260720)
  
  jittered_x <- unlist(
    lapply(0:3, function(k) {
      n <- sum(results$n_stress_traits == k)
      if (n == 1) {
        return(k)
      }
      k + runif(n, -0.16, 0.16)
    })
  )
  
  ordered_y <- unlist(
    lapply(0:3, function(k) {
      results$centroid_distance[results$n_stress_traits == k]
    })
  )
  
  points(
    jittered_x,
    ordered_y,
    pch = 21,
    bg = "white",
    col = "black",
    lwd = 0.85,
    cex = 1.12
  )
  
  legend(
    "topleft",
    legend = "Traditional-only baseline",
    col = "darkgray",
    lty = 2,
    lwd = 2.2,
    bty = "n",
    cex = 0.90
  )
}



# Export the complete Figure 1

png(
  filename = "Figure_1.png",
  width = 4800,
  height = 1600,
  res = 300
)

par(
  mfrow = c(1, 3),
  mar = c(6.2, 5.8, 4.6, 1.2),
  oma = c(0, 0, 0, 0),
  family = "serif",
  cex.axis = 1.15,
  cex.lab = 1.18,
  mgp = c(3.3, 0.85, 0),
  las = 1
)

plot_metacommunities(
  baseline_result$site_centroids,
  "A. Traditional traits",
  baseline_result$centroid_distance
)

plot_metacommunities(
  representative_result$site_centroids,
  "B. Partial replacement (7 + 3)",
  representative_result$centroid_distance,
  show_legend = TRUE
)

plot_sensitivity(combination_results)

dev.off()



# Print diagnostics

proportion_above_baseline <- tapply(
  combination_results$centroid_distance >
    baseline_result$centroid_distance,
  combination_results$n_stress_traits,
  mean
)

cat("Number of combinations:", nrow(combination_results), "\n")
cat("Combinations with 0 stress-relevant traits: 1\n")
cat("Combinations with 1 stress-relevant trait: 30\n")
cat("Combinations with 2 stress-relevant traits: 135\n")
cat("Combinations with 3 stress-relevant traits: 120\n")
cat(
  "Traditional-only centroid distance:",
  round(baseline_result$centroid_distance, 3),
  "\n"
)
cat(
  "Median centroid distance with one stress-relevant trait:",
  round(
    median(
      combination_results$centroid_distance[
        combination_results$n_stress_traits == 1
      ]
    ),
    3
  ),
  "\n"
)
cat(
  "Median centroid distance with two stress-relevant traits:",
  round(
    median(
      combination_results$centroid_distance[
        combination_results$n_stress_traits == 2
      ]
    ),
    3
  ),
  "\n"
)
cat(
  "Median centroid distance with three stress-relevant traits:",
  round(median_three_stress, 3),
  "\n"
)

