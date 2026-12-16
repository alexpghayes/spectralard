# Build `karnataka_villages` from the Wave 2 Karnataka microfinance network
# data (Banerjee, Chandrasekhar, Duflo, and Jackson). These are the networks
# used in the semi-synthetic experiments of the accompanying paper.
#
# The raw files are not part of this repository: wave2_covars_9Nov2016.dta
# contains household GPS coordinates and HH_Covariates.dta contains door
# numbers, map identifiers and free-text interviewer comments, none of which
# are distributed. Point `raw_dir` at the "MicroFinance Wave 2" directory,
# which needs Graphs.mat, HH_Covariates.dta and wave2_covars_9Nov2016.dta.
#
# Graphs.mat holds, for each village, 13 symmetric 0/1 household adjacency
# matrices, one per survey question. Layer 12 ("locleader") is empty. Villages
# 13 and 22 have no network data.

library(dplyr)
library(tidygraph)

raw_dir <- Sys.getenv(
  "KARNATAKA_RAW_DIR",
  "../ard-trait-selection/data-raw/Network Data/MicroFinance Wave 2"
)

layer_codes <- c(
  "visitgo",
  "visitcome",
  "nonrel",
  "rel",
  "medic",
  "keroricego",
  "keroricecome",
  "templecompany",
  "borrowmoney",
  "lendmoney",
  "helpdecision",
  "locleader",
  "giveadvice"
)

# Edge column name for each survey question
relationship_columns <- c(
  visitgo = "visit_home",
  visitcome = "visited_at_home",
  nonrel = "socialize_nonrelative",
  rel = "socialize_relative",
  medic = "medical_help",
  keroricego = "borrow_kerosene_rice",
  keroricecome = "lend_kerosene_rice",
  templecompany = "temple_company",
  borrowmoney = "borrow_money",
  lendmoney = "lend_money",
  helpdecision = "seek_advice",
  giveadvice = "give_advice"
)

# ---- Networks ---------------------------------------------------------------

Z <- R.matlab::readMat(file.path(raw_dir, "Graphs.mat"))$Z
villages <- which(!vapply(Z, is.null, logical(1)))
stopifnot(
  length(villages) == 75,
  identical(setdiff(1:77, villages), c(13L, 22L))
)

village_edges <- function(v) {
  layers <- Z[[v]][[1]]
  stopifnot(length(layers) == length(layer_codes))
  out <- list()
  for (l in seq_along(layers)) {
    x <- layers[[l]][[1]]
    if (is.null(x)) {
      stopifnot(layer_codes[l] == "locleader")
      next
    }
    x <- as(x, "TsparseMatrix")
    stopifnot(
      Matrix::isSymmetric(x),
      !anyNA(x@x),
      all(x@x %in% c(0, 1)),
      all(Matrix::diag(x) == 0)
    )
    # Each undirected tie once: keep the upper triangle
    keep <- x@x == 1 & x@i < x@j
    out[[l]] <- tibble(
      village = v,
      from_vertex = x@i[keep] + 1L,
      to_vertex = x@j[keep] + 1L,
      code = layer_codes[l]
    )
  }
  bind_rows(out)
}

edges_raw <- bind_rows(lapply(villages, village_edges))
village_sizes <- tibble(
  village = villages,
  n = vapply(villages, \(v) nrow(Z[[v]][[1]][[1]][[1]]), integer(1))
)

# ---- Households ---------------------------------------------------------------

# Vertex index -> household id crosswalk. GPS columns are dropped here.
crosswalk <- haven::read_dta(file.path(raw_dir, "wave2_covars_9Nov2016.dta")) |>
  transmute(
    village = as.integer(village),
    vertex = as.integer(w2_vertex),
    hhid = as.integer(newhhid)
  )

stopifnot(
  nrow(crosswalk) == sum(village_sizes$n),
  !anyDuplicated(crosswalk[c("village", "vertex")]),
  !anyDuplicated(crosswalk$hhid)
)

sentinels <- c(
  "Don't Know",
  "Don't know",
  "Refuse to say",
  "-111",
  "-333",
  "-666",
  "-888",
  "-999",
  "333",
  "409"
)

clean_factor <- function(x) {
  x <- trimws(as.character(haven::as_factor(x)))
  x[x %in% sentinels | x == ""] <- NA
  factor(x)
}

covariates <- haven::read_dta(file.path(raw_dir, "HH_Covariates.dta")) |>
  transmute(
    hhid = as.integer(newHHID),
    caste = clean_factor(hhcaste2_0),
    sub_caste = clean_factor(hhsubc2_1),
    ownership = clean_factor(hhtype4_0),
    rooms = as.integer(hhroom4_2),
    electricity = clean_factor(hhelec4_3),
    occupation = clean_factor(hhoccu3_0),
    respondent_sex = clean_factor(gender0_3),
    # Same coding as the paper: the first roof material that applies
    roof = factor(case_when(
      hhroof4_1th == 1 ~ "Thatch",
      hhroof4_1ti == 1 ~ "Tile",
      hhroof4_1st == 1 ~ "Stone",
      hhroof4_1sh == 1 ~ "Sheet",
      hhroof4_1rcc == 1 ~ "Reinforced concrete",
      .default = "Other"
    ))
  ) |>
  mutate(rooms = if_else(rooms < 0, NA_integer_, rooms))

nodes <- crosswalk |>
  arrange(village, vertex) |>
  left_join(covariates, by = "hhid") |>
  mutate(node = row_number())

stopifnot(nrow(nodes) == 16228)

# ---- Graph --------------------------------------------------------------------

node_index <- nodes |> select(village, vertex, node)

# One edge per household pair, with a logical column per relationship type
edges <- edges_raw |>
  mutate(column = relationship_columns[code], value = TRUE) |>
  select(-code) |>
  tidyr::pivot_wider(
    names_from = column,
    values_from = value,
    values_fill = FALSE
  ) |>
  left_join(node_index, by = c("village", from_vertex = "vertex")) |>
  rename(from = node) |>
  left_join(node_index, by = c("village", to_vertex = "vertex")) |>
  rename(to = node) |>
  arrange(from, to)

edges <- edges |>
  mutate(
    relationships = as.integer(rowSums(pick(all_of(unname(relationship_columns)))))
  ) |>
  select(from, to, village, relationships, all_of(unname(relationship_columns)))

stopifnot(
  !anyNA(edges$from),
  !anyNA(edges$to),
  all(edges$from < edges$to),
  !anyDuplicated(edges[c("from", "to")]),
  all(edges$relationships >= 1)
)

karnataka_villages <- tbl_graph(
  nodes = nodes |> select(-vertex, -node),
  edges = edges,
  directed = FALSE
)

usethis::use_data(karnataka_villages, overwrite = TRUE, compress = "xz")
