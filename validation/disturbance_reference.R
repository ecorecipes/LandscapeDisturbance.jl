#!/usr/bin/env Rscript
# Independent R cross-validation reference generator for LandscapeDisturbance.jl.
#
# Uses ONLY public API calls of Rothermel 1.4.1, terra, markovchain 1.2.3, igraph 2.3.4,
# and jsonlite 2.0.0; zero GPL R source code is copied into the Julia package.
# Writes provenance-stamped JSON to test/fixtures/validation/r_disturbance_reference.json.

local_lib <- Sys.getenv("R_LOCAL_LIB", "")
if (nzchar(local_lib) && dir.exists(local_lib)) {
  .libPaths(c(local_lib, .libPaths()))
}

suppressPackageStartupMessages({
  library(Rothermel)
  library(terra)
  library(markovchain)
  library(igraph)
  library(jsonlite)
})

# ==============================================================================
# 1. Rothermel (1972) surface fire spread across Anderson fuel models & regimes
# ==============================================================================
data(SFM_metric)

fuel_ids <- c(1, 2, 4, 8, 10, 12)
regimes <- list(
  list(name = "calm_flat",          m_dead = 6,  m_live = 100, u_kmh = 0,  slope_pct = 0),
  list(name = "moderate_wind_slope", m_dead = 6,  m_live = 100, u_kmh = 10, slope_pct = 15),
  list(name = "extreme_dry_steep",  m_dead = 4,  m_live = 70,  u_kmh = 25, slope_pct = 35),
  list(name = "moist_mild",         m_dead = 11, m_live = 150, u_kmh = 10, slope_pct = 10)
)

rothermel_cases <- list()
idx <- 1
for (fid in fuel_ids) {
  w <- as.numeric(SFM_metric[fid, 2:6])
  s <- as.numeric(SFM_metric[fid, 7:11])
  delta <- as.numeric(SFM_metric[fid, 12])
  mx <- as.numeric(SFM_metric[fid, 13])
  h <- as.numeric(SFM_metric[fid, 14:18])
  for (reg in regimes) {
    m_vec <- c(reg$m_dead, reg$m_dead, reg$m_dead, reg$m_live, reg$m_live)
    out <- ros("S", w, s, delta, mx, h, m_vec, reg$u_kmh, reg$slope_pct)
    rothermel_cases[[idx]] <- list(
      fuel_id = fid,
      regime = reg$name,
      moisture_dead = reg$m_dead / 100.0,
      moisture_live = reg$m_live / 100.0,
      wind_ms = reg$u_kmh / 3.6,
      slope_deg = atan(reg$slope_pct / 100.0) * 180.0 / pi,
      characteristic_sav = as.numeric(out[[4]]),
      bulk_density = as.numeric(out[[5]]),
      packing_ratio = as.numeric(out[[6]]),
      relative_packing_ratio = as.numeric(out[[7]]),
      live_moisture_extinction = as.numeric(out[[3]]) / 100.0,
      reaction_intensity_dead = as.numeric(out[[8]]),
      reaction_intensity_live = as.numeric(out[[9]]),
      reaction_intensity = as.numeric(out[[10]]),
      wind_factor = as.numeric(out[[11]]),
      slope_factor = as.numeric(out[[12]]),
      heat_source = as.numeric(out[[13]]),
      heat_sink = as.numeric(out[[14]]),
      ros_m_min = as.numeric(out[[15]])
    )
    idx <- idx + 1
  }
}

# ==============================================================================
# 2. terra::terrain Horn (1981) 3x3 slope & aspect (square and rectangular cells)
# ==============================================================================
ny <- 8; nx <- 8
dem_mat <- matrix(0, nrow = ny, ncol = nx)
for (r in 1:ny) {
  for (c in 1:nx) {
    dem_mat[r, c] <- 220.0 - 11.5 * r - 8.2 * c + 14.0 * sin(0.65 * r) * cos(0.55 * c) +
      0.7 * (r - 4.5)^2
  }
}

r_sq <- rast(dem_mat, extent = ext(0, nx * 30, 0, ny * 30), crs = "")
slope_sq_rad <- as.matrix(terrain(r_sq, v = "slope", unit = "radians", neighbors = 8), wide = TRUE)
aspect_sq_rad <- as.matrix(terrain(r_sq, v = "aspect", unit = "radians", neighbors = 8), wide = TRUE)
slope_sq_deg <- as.matrix(terrain(r_sq, v = "slope", unit = "degrees", neighbors = 8), wide = TRUE)
aspect_sq_deg <- as.matrix(terrain(r_sq, v = "aspect", unit = "degrees", neighbors = 8), wide = TRUE)

r_rect <- rast(dem_mat, extent = ext(0, nx * 25, 0, ny * 40), crs = "")
slope_rect_rad <- as.matrix(terrain(r_rect, v = "slope", unit = "radians", neighbors = 8), wide = TRUE)
aspect_rect_rad <- as.matrix(terrain(r_rect, v = "aspect", unit = "radians", neighbors = 8), wide = TRUE)

# ==============================================================================
# 3. markovchain 1.2.3 LUCC empirical estimation & multi-step projection
# ==============================================================================
set.seed(42)
n_cells <- 400
# Deterministic synthetic 4-class landscape transitions (1=Forest, 2=Shrub, 3=Ag, 4=Urban)
map_t0 <- rep(1:4, times = c(160, 100, 100, 40))
P_true <- matrix(c(
  0.80, 0.10, 0.08, 0.02,
  0.15, 0.65, 0.15, 0.05,
  0.05, 0.10, 0.75, 0.10,
  0.00, 0.00, 0.02, 0.98
), nrow = 4, byrow = TRUE)

map_t1 <- integer(n_cells)
for (i in 1:n_cells) {
  map_t1[i] <- sample.int(4, size = 1, prob = P_true[map_t0[i], ])
}

counts <- matrix(0L, nrow = 4, ncol = 4)
for (i in 1:n_cells) {
  counts[map_t0[i], map_t1[i]] <- counts[map_t0[i], map_t1[i]] + 1L
}
P_emp <- sweep(counts, 1, rowSums(counts), "/")
mc <- new("markovchain", states = c("1", "2", "3", "4"), transitionMatrix = P_emp)
state0 <- c(0.40, 0.25, 0.25, 0.10)
proj_1  <- as.numeric(state0 %*% (mc^1)@transitionMatrix)
proj_5  <- as.numeric(state0 %*% (mc^5)@transitionMatrix)
proj_20 <- as.numeric(state0 %*% (mc^20)@transitionMatrix)

# ==============================================================================
# 4. igraph 2.3.4 directed anisotropic 8-neighbor wildfire Dijkstra reference
# ==============================================================================
# 6x6 flat landscape with heterogeneous Anderson models (1, 4, 8), partial fuel-break
# wall, wind u = 6 m/s toward NE (pi/4). Build exact directed edge travel times from
# Rothermel headfire ROS + Anderson (1983) elliptical polar speed, and solve shortest
# paths with igraph::distances(mode = "out").
gny <- 6; gnx <- 6; gdx <- 30.0; gdy <- 30.0
fuel_grid <- matrix(c(
  4, 4, 4, 1, 1, 1,
  4, 4, 4, 1, 1, 1,
  4, 4, 0, 1, 1, 1,
  4, 8, 0, 8, 1, 1,
  8, 8, 0, 8, 8, 1,
  8, 8, 8, 8, 8, 1
), nrow = gny, ncol = gnx, byrow = TRUE)

# Exact headfire ROS (m/min) under flat terrain, m_dead=0.06, m_live=1.0, u=6 m/s (21.6 km/h)
# using exact unrounded Rothermel (1972) physics (identical to our Julia core)
u_ms <- 6.0
wdir <- pi / 4.0
lb <- min(8.0, 0.936 * exp(0.2566 * u_ms) + 0.461 * exp(-0.1548 * u_ms) - 0.397)
ecc <- sqrt(max(0.0, lb^2 - 1.0)) / lb
ellip_ros <- function(rh, heading) {
  rh * (1.0 - ecc) / (1.0 - ecc * cos(heading - wdir))
}

# Precompute headfire ROS in exact double precision for models 1, 4, 8 (same formula as Julia)
rothermel_exact <- function(fid, m_d, m_l, u_m_s) {
  w <- as.numeric(SFM_metric[fid, 2:6]) * 0.1 * 0.2048161436225216
  s <- as.numeric(SFM_metric[fid, 7:11]) * 0.3048
  delta <- as.numeric(SFM_metric[fid, 12]) * 0.01 / 0.3048
  mx_d <- as.numeric(SFM_metric[fid, 13]) / 100.0
  h <- as.numeric(SFM_metric[fid, 14:18]) * 0.429922614141881
  m <- c(m_d, m_d, m_d, m_l, m_l)
  rhop <- 512.5908 / 16.01846337396
  etas <- min(1.0, 0.174 * (0.01^(-0.19)))
  A <- ifelse(w > 0 & s > 0, s * w / rhop, 0.0)
  Ad <- sum(A[1:3]); Al <- sum(A[4:5]); At <- Ad + Al
  fd <- Ad / At; fl <- Al / At
  f <- c(if (Ad > 0) A[1:3] / Ad else rep(0, 3), if (Al > 0) A[4:5] / Al else rep(0, 2))
  wn <- w * (1.0 - 0.0555)
  Wd <- sum(f[1:3] * wn[1:3]); Wl <- sum(f[4:5] * wn[4:5])
  sig <- fd * sum(f[1:3] * s[1:3]) + fl * sum(f[4:5] * s[4:5])
  hd <- sum(f[1:3] * h[1:3]); hl <- sum(f[4:5] * h[4:5])
  mfd <- sum(f[1:3] * m[1:3]); mfl <- sum(f[4:5] * m[4:5])
  if (Al > 0) {
    idx_d <- which(w[1:3] > 0 & s[1:3] > 0)
    idx_l <- 3 + which(w[4:5] > 0 & s[4:5] > 0)
    num <- sum(w[idx_d] * exp(-138.0 / s[idx_d]))
    den <- sum(w[idx_l] * exp(-500.0 / s[idx_l]))
    mfd_p <- sum(m[idx_d] * w[idx_d] * exp(-138.0 / s[idx_d])) / num
    mx_l <- max(mx_d, 2.9 * (num / den) * (1.0 - mfd_p / mx_d) - 0.226)
  } else {
    mx_l <- mx_d
  }
  eta_m <- function(mf, mx) {
    r <- min(1.0, max(0.0, mf / mx))
    max(0.0, 1.0 - 2.59 * r + 5.11 * r^2 - 3.52 * r^3)
  }
  rhob <- sum(w) / delta
  beta <- rhob / rhop
  beta_op <- 3.348 * (sig^(-0.8189))
  gmax <- (sig^1.5) / (495.0 + 0.0594 * (sig^1.5))
  Ae <- 133.0 * (sig^(-0.7913))
  gp <- gmax * ((beta / beta_op)^Ae) * exp(Ae * (1.0 - beta / beta_op))
  IR <- gp * (Wd * hd * eta_m(mfd, mx_d) + Wl * hl * (if (Al > 0) eta_m(mfl, mx_l) else 0)) * etas
  xi <- exp((0.792 + 0.681 * sqrt(sig)) * (beta + 0.1)) / (192.0 + 0.2595 * sig)
  Cw <- 7.47 * exp(-0.133 * (sig^0.55))
  Bw <- 0.02526 * (sig^0.54)
  Ew <- 0.715 * exp(-3.59e-4 * sig)
  u_ftmin <- u_m_s * 60.0 / 0.3048
  phi_w <- if (u_ftmin > 0) Cw * (u_ftmin^Bw) * ((beta / beta_op)^(-Ew)) else 0.0
  qig <- 250.0 + 1116.0 * m
  eps <- ifelse(s > 0, exp(-138.0 / s), 0.0)
  hs <- rhob * (fd * sum(f[1:3] * eps[1:3] * qig[1:3]) + fl * sum(f[4:5] * eps[4:5] * qig[4:5]))
  (IR * xi * (1.0 + phi_w) / hs) * 0.3048
}

rhead_map <- c("1" = rothermel_exact(1, 0.06, 1.0, u_ms),
               "4" = rothermel_exact(4, 0.06, 1.0, u_ms),
               "8" = rothermel_exact(8, 0.06, 1.0, u_ms))

offs <- list(c(0,1), c(-1,1), c(-1,0), c(-1,-1), c(0,-1), c(1,-1), c(1,0), c(1,1))
cell_id <- function(r, c) (c - 1L) * gny + r  # Julia column-major indexing
from_v <- integer(0); to_v <- integer(0); w_v <- numeric(0)
for (c in 1:gnx) {
  for (r in 1:gny) {
    fu <- fuel_grid[r, c]
    if (fu == 0) next
    rhu <- rhead_map[[as.character(fu)]]
    u <- cell_id(r, c)
    for (o in offs) {
      rv <- r + o[1]; cv <- c + o[2]
      if (rv < 1 || rv > gny || cv < 1 || cv > gnx) next
      fv <- fuel_grid[rv, cv]
      if (fv == 0) next
      rhv <- rhead_map[[as.character(fv)]]
      d_step <- sqrt((o[2] * gdx)^2 + (o[1] * gdy)^2)
      hd <- atan2(-o[1] * gdy, o[2] * gdx)
      dt <- 0.5 * d_step / ellip_ros(rhu, hd) + 0.5 * d_step / ellip_ros(rhv, hd)
      from_v <- c(from_v, u)
      to_v <- c(to_v, cell_id(rv, cv))
      w_v <- c(w_v, dt)
    }
  }
}
g_fire <- graph_from_edgelist(cbind(from_v, to_v), directed = TRUE)
if (vcount(g_fire) < gny * gnx) {
  g_fire <- add_vertices(g_fire, gny * gnx - vcount(g_fire))
}
E(g_fire)$weight <- w_v
ign_rc <- c(5L, 2L)
arr_vec <- as.numeric(distances(g_fire, v = cell_id(ign_rc[1], ign_rc[2]), mode = "out"))
arr_mat <- matrix(arr_vec, nrow = gny, ncol = gnx)

# Convert matrices cleanly with Inf/NaN serialized as null/string via jsonlite
payload <- list(
  provenance = list(
    r_version = R.version.string,
    packages = list(
      Rothermel = as.character(packageVersion("Rothermel")),
      terra = as.character(packageVersion("terra")),
      markovchain = as.character(packageVersion("markovchain")),
      igraph = as.character(packageVersion("igraph")),
      jsonlite = as.character(packageVersion("jsonlite"))
    )
  ),
  rothermel = rothermel_cases,
  terra_terrain = list(
    dem = dem_mat,
    dx_sq = 30.0, dy_sq = 30.0,
    slope_sq_rad = slope_sq_rad,
    aspect_sq_rad = aspect_sq_rad,
    slope_sq_deg = slope_sq_deg,
    aspect_sq_deg = aspect_sq_deg,
    dx_rect = 25.0, dy_rect = 40.0,
    slope_rect_rad = slope_rect_rad,
    aspect_rect_rad = aspect_rect_rad
  ),
  markov_lucc = list(
    classes = 1:4,
    map_t0 = map_t0,
    map_t1 = map_t1,
    counts = counts,
    transition_matrix = P_emp,
    state0 = state0,
    proj_1 = proj_1,
    proj_5 = proj_5,
    proj_20 = proj_20
  ),
  igraph_mtt_fire = list(
    fuel_grid = fuel_grid,
    dx = gdx, dy = gdy,
    wind_speed = u_ms,
    wind_dir = wdir,
    moisture_dead = 0.06,
    moisture_live = 1.0,
    ignition = ign_rc,
    arrival_time = arr_mat
  )
)

out_dir <- "test/fixtures/validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(out_dir, "r_disturbance_reference.json")
write_json(payload, out_path, auto_unbox = TRUE, digits = NA, na = "string", pretty = TRUE)
cat("Wrote", out_path, "\n")
