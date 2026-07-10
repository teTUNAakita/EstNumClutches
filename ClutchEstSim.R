setwd("~/git/EstNumClutches/")
set.seed(123)

# True number of clutches
n_true <- 15 # Fig.2
# n_true <- 20 # Fig.S1
# n_true <- 30 # Fig.S2

# Helper function to generate a skewed (geometrically increasing) p_vec
make_p_exp <- function(n_true, r = 0.7) {
  # Weights following a geometric series
  w <- r ^ ((1:n_true) - 1)
  # Normalize to obtain probabilities
  p_vec <- w / sum(w)
  return(p_vec)
}

# Helper function to generate a multimodal p_vec
make_p_multimodal <- function(n_true, peaks = 2, sigma = 0.8) {
  # Clutch index: 1..n_true
  x <- 1:n_true
  # Locations of the peaks
  centers <- seq(1, n_true, length.out = peaks)
  # Initialize weight vector
  w <- rep(0, n_true)
  # Add Gaussian components for each peak
  for (c in centers) {
    w <- w + exp(-0.5 * ((x - c) / sigma)^2)
  }
  # Normalize to obtain probabilities
  p_vec <- w / sum(w)
  return(p_vec)
}

# Apply a lower bound to p_vec and renormalize
apply_lower_bound <- function(p_vec, min_prob = 0.01) {
  # Step 1: Enforce the lower bound
  p_new <- pmax(p_vec, min_prob)
  # Step 2: Renormalize to ensure sum equals 1
  p_final <- p_new / sum(p_new)
  return(p_final)
}

# Construct skewed and multimodal sampling probability vectors
p_vec_exp <- apply_lower_bound(make_p_exp(n_true, r = 0.7), min_prob = 0.01)
p_vec_multimodal <- apply_lower_bound(
  make_p_multimodal(n_true, peaks = 3, sigma = 0.8),
  min_prob = 0.01
)

# Sampling probability vectors for each distribution scenario
p_list <- list(
  Uniform    = rep(1 / n_true, n_true),  # Uniform sampling
  Skewed     = p_vec_exp,                # Skewed sampling
  Multimodal = p_vec_multimodal          # Multimodal sampling
)

# Sample sizes considered in the simulation
# sample_sizes <- c(10, 15, 20, 25, 30, 35, 40)
sample_sizes <- c(5, 10, 20, 40, 80, 160)

# Number of simulation replicates
nrep <- 1000

# Data frame to store simulation results
results <- data.frame(
  sample_size = integer(),
  n_hat       = numeric(),
  k_obs       = integer()
)

# ---- Estimator (Chao1-type estimator) ----
chao1_estimator <- function(f1, f2, k_obs, S) {
  return(k_obs + f1^2 / (2 * (f2 + 1)) * (S - 1) / S)
}

# ---- Simulation loop ----
for (ptype in names(p_list)) {
  p_vec <- p_list[[ptype]]
  
  for (S in sample_sizes) {
    for (r in 1:nrep) {
      
      # Multinomial sampling of offspring across clutches
      sampled <- rmultinom(1, size = S, prob = p_vec)
      
      # Observed number of clutches
      k_obs <- sum(sampled > 0)
      # Singletons and doubletons
      f1 <- sum(sampled == 1)
      f2 <- sum(sampled == 2)
      
      # Chao1 estimate of the number of clutches
      n_hat <- chao1_estimator(f1, f2, k_obs, S)
      
      # Store results
      results <- rbind(
        results,
        data.frame(
          p_type      = ptype,
          sample_size = S,
          n_hat       = n_hat,
          k_obs       = k_obs
        )
      )
    }
  }
}

library(dplyr)
library(ggplot2)
library(patchwork)  # Used to combine panels vertically

# ---- Data frame for panel (a): sampling probability profiles ----
df_p <- lapply(names(p_list), function(nm) {
  v <- p_list[[nm]]
  data.frame(
    p_type = nm,
    clutch = seq_along(v),
    prob   = as.numeric(v)
  )
}) %>% bind_rows()

# Set factor levels to control plotting order
df_p$p_type <- factor(
  df_p$p_type,
  levels = c("Uniform", "Skewed", "Multimodal")
)

# Panel (a): Sampling probability distributions
p1 <- ggplot(df_p, aes(
  x = factor(clutch),
  y = prob,
  fill = p_type
)) +
  geom_col(color = "black") +
  facet_wrap(~ p_type, ncol = 1) +
  scale_fill_manual(
    values = c(
      "Uniform"    = "white",
      "Skewed"     = "grey70",
      "Multimodal" = "grey40"
    ),
    name = "Distribution scenario"
  ) +
  labs(
    x = "Clutch order",
    y = "Sampling probability",
    title = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_blank(),
    legend.position  = "none"
  )

# Ensure consistent factor levels in the results data frame
results <- results %>%
  mutate(
    p_type = factor(
      p_type,
      levels = c("Uniform", "Skewed", "Multimodal")
    )
  )

# Function to compute the mode
get_mode <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

# Mode of the observed number of clutches (k_obs)
k_mode <- results %>%
  group_by(p_type, sample_size) %>%
  summarise(k_mode = get_mode(k_obs), .groups = "drop")

# Dodge position to align violins and points
pd <- position_dodge(width = 0.8)

# Upper limit for the y-axis (95th percentile)
y_max <- quantile(results$n_hat, 0.95)

# Panel (b): Violin plots of estimated clutch numbers
p2 <- ggplot(results, aes(
  x = factor(sample_size),
  y = n_hat,
  fill = p_type
)) +
  geom_violin(
    color    = "black",
    position = pd,
    trim     = FALSE,
    scale    = "width"  # Equalize maximum width across violins
  ) +
  geom_hline(
    yintercept = n_true,
    linetype   = "dashed",
    color      = "black"
  ) +
  geom_point(
    data = k_mode,
    aes(
      x = factor(sample_size),
      y = k_mode,
      group = p_type
    ),
    position = pd,
    shape    = 23,
    size     = 3.5,
    fill     = "white",
    color    = "black",
    stroke   = 1
  ) +
  stat_summary(
    fun      = median,
    geom     = "point",
    position = pd,
    color    = "black",
    size     = 2.5,
    shape    = 16
  ) +
  scale_fill_manual(
    values = c(
      "Uniform"    = "white",
      "Skewed"     = "grey70",
      "Multimodal" = "grey40"
    ),
    name = "Distribution scenario"
  ) +
  coord_cartesian(ylim = c(0, y_max)) +
  labs(
    x = "Sample size of YOY per maternal sibling group",
    y = "Estimated number of clutches"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.box       = "horizontal"
  )

# Combine panels into a single figure
p_all <- p1 / p2 +
  plot_layout(heights = c(2.2, 1.4))

# Save the figure
ggsave("result.pdf", p_all, width = 8, height = 5)
