#!/usr/bin/env Rscript

# Rebuild Table 2.2 directly from the field workbook. Prism values are basal-
# area contributions (2 = fully included, 1 = borderline), not inclusion flags.

required_packages <- c(
  "dplyr",
  "readxl",
  "openxlsx",
  "stringr",
  "tidyr",
  "flextable",
  "officer"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages)) {
  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(openxlsx)
  library(stringr)
  library(tidyr)
})

normalize_ascii <- function(x) {
  x |>
    iconv(from = "", to = "ASCII//TRANSLIT") |>
    tolower() |>
    str_replace_all("[^a-z0-9]+", "_") |>
    str_replace_all("_+", "_") |>
    str_replace_all("^_|_$", "")
}

coerce_numeric <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }
  
  suppressWarnings(
    as.numeric(
      str_replace_all(
        str_replace_all(
          as.character(x),
          ",",
          "."
        ),
        "[^0-9.\\-]+",
        ""
      )
    )
  )
}

resolve_project_root <- function() {
  args <- commandArgs(
    trailingOnly = FALSE
  )
  
  file_arg <- args[
    grepl("^--file=", args)
  ]
  
  start <- if (length(file_arg)) {
    dirname(
      normalizePath(
        sub(
          "^--file=",
          "",
          file_arg[1]
        ),
        mustWork = FALSE
      )
    )
  } else {
    getwd()
  }
  
  probe <- start
  
  for (i in seq_len(8)) {
    if (
      dir.exists(
        file.path(
          probe,
          "scripts"
        )
      )
    ) {
      return(probe)
    }
    
    parent <- dirname(probe)
    
    if (identical(parent, probe)) {
      break
    }
    
    probe <- parent
  }
  
  stop(
    "Could not locate the project root.",
    call. = FALSE
  )
}

pick_column <- function(
    df,
    candidates,
    label
) {
  normalized_names <- normalize_ascii(
    names(df)
  )
  
  normalized_candidates <- normalize_ascii(
    candidates
  )
  
  matches <- match(
    normalized_candidates,
    normalized_names,
    nomatch = 0
  )
  
  matches <- matches[
    matches > 0
  ]
  
  if (!length(matches)) {
    stop(
      "Missing ",
      label,
      ". Columns found: ",
      paste(
        names(df),
        collapse = ", "
      ),
      call. = FALSE
    )
  }
  
  names(df)[matches[1]]
}

match_sheet <- function(
    sheets,
    requested_name
) {
  matches <- which(
    normalize_ascii(sheets) ==
      normalize_ascii(requested_name)
  )
  
  if (!length(matches)) {
    stop(
      "Required sheet '",
      requested_name,
      "' was not found.",
      call. = FALSE
    )
  }
  
  sheets[matches[1]]
}

find_raw_workbook <- function(path) {
  if (!dir.exists(path)) {
    stop(
      "Raw-data directory not found: ",
      path,
      call. = FALSE
    )
  }
  
  files <- list.files(
    path,
    pattern = "\\.xlsx?$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (!length(files)) {
    stop(
      "No raw Excel workbook found in ",
      path,
      call. = FALSE
    )
  }
  
  required_sheets <- c(
    "arbre",
    "gaule",
    "genetique",
    "site_lookup",
    "species_lookup"
  )
  
  viable <- vapply(
    files,
    function(file_path) {
      workbook_sheets <- tryCatch(
        excel_sheets(file_path),
        error = function(e) {
          character()
        }
      )
      
      all(
        normalize_ascii(required_sheets) %in%
          normalize_ascii(workbook_sheets)
      )
    },
    logical(1)
  )
  
  files <- files[viable]
  
  if (length(files) != 1) {
    stop(
      paste(
        "Expected exactly one workbook containing",
        "arbre, gaule, genetique, site_lookup, and",
        "species_lookup sheets; found"
      ),
      " ",
      length(files),
      ".",
      call. = FALSE
    )
  }
  
  files
}

make_lookup <- function(
    df,
    source_candidates,
    result_candidates,
    lookup_name
) {
  source_column <- pick_column(
    df,
    source_candidates,
    paste(
      lookup_name,
      "source-code column"
    )
  )
  
  result_column <- pick_column(
    df,
    result_candidates,
    paste(
      lookup_name,
      "translated-label column"
    )
  )
  
  lookup <- tibble(
    key = normalize_ascii(
      str_trim(
        as.character(
          df[[source_column]]
        )
      )
    ),
    value = str_trim(
      as.character(
        df[[result_column]]
      )
    )
  ) |>
    filter(
      !is.na(key),
      key != "",
      !is.na(value),
      value != ""
    )
  
  duplicated_keys <- lookup |>
    count(key) |>
    filter(n > 1)
  
  if (nrow(duplicated_keys)) {
    stop(
      lookup_name,
      " contains duplicate source codes: ",
      paste(
        duplicated_keys$key,
        collapse = ", "
      ),
      call. = FALSE
    )
  }
  
  lookup
}

translate_codes <- function(
    x,
    lookup,
    label,
    allow_unmapped = FALSE
) {
  original_values <- str_trim(
    as.character(x)
  )
  
  lookup_positions <- match(
    normalize_ascii(original_values),
    lookup$key
  )
  
  if (
    anyNA(lookup_positions) &&
    !allow_unmapped
  ) {
    stop(
      "Unmapped ",
      label,
      ": ",
      paste(
        sort(
          unique(
            original_values[
              is.na(lookup_positions)
            ]
          )
        ),
        collapse = ", "
      ),
      call. = FALSE
    )
  }
  
  translated_values <-
    lookup$value[
      lookup_positions
    ]
  
  # Do not guess or discard unknown species. Preserve the original
  # workbook code in the dominant-species result.
  translated_values[
    is.na(lookup_positions)
  ] <- original_values[
    is.na(lookup_positions)
  ]
  
  translated_values
}

extract_dbh <- function(x) {
  raw_values <- str_replace_all(
    str_trim(
      as.character(x)
    ),
    ",",
    "."
  )
  
  exact_values <- suppressWarnings(
    as.numeric(raw_values)
  )
  
  range_matches <- str_match(
    str_replace_all(
      raw_values,
      "\\s+",
      ""
    ),
    "^([0-9]+(?:\\.[0-9]+)?)[^0-9]+([0-9]+(?:\\.[0-9]+)?)$"
  )
  
  lower_values <- suppressWarnings(
    as.numeric(
      range_matches[, 2]
    )
  )
  
  upper_values <- suppressWarnings(
    as.numeric(
      range_matches[, 3]
    )
  )
  
  midpoint_values <- (
    lower_values +
      upper_values
  ) / 2
  
  ifelse(
    !is.na(exact_values),
    exact_values,
    midpoint_values
  )
}

assert_close <- function(
    actual,
    expected,
    label,
    tolerance = 1e-6
) {
  if (
    length(actual) != 1 ||
    is.na(actual) ||
    abs(actual - expected) > tolerance
  ) {
    stop(
      label,
      " validation failed: calculated ",
      paste(
        actual,
        collapse = ", "
      ),
      "; expected ",
      expected,
      ".",
      call. = FALSE
    )
  }
}

caption <- paste(
  "Table 2.2. Characteristics of the 12 study sites,",
  "ordered from south to north."
)

notes <- paste(
  paste(
    "Notes: Values are site means across three measured sampling",
    "points/subplots; latitude is shown to five decimals and",
    "other measurements to one decimal."
  ),
  paste(
    "Mature-tree basal area and dominant species use each tree's",
    "prism contribution (2 m²/ha for fully included trees;",
    "1 m²/ha for borderline trees)."
  ),
  paste(
    "Quadratic mean DBH is calculated after pooling all three",
    "prism points and weighting trees by their stem-density",
    "expansion factors."
  ),
  paste(
    "Living and dead trees are included, consistent with the",
    "field dataset."
  ),
  paste(
    "Beech sapling basal area uses each measured subplot's",
    "recorded radius; measured subplots without beech",
    "contribute zero."
  ),
  paste(
    "Recorded radii are 2.81 and 3.57 m; the 2.81 m field value",
    "differs from the 2.82 m radius stated in the thesis methods",
    "and was not altered."
  ),
  paste(
    "Species codes are translated according to the workbook",
    "lookup. NA indicates that no beech tree was sampled by",
    "the prisms."
  )
)

project_root <- resolve_project_root()

raw_directory <- file.path(
  project_root,
  "data",
  "raw"
)

output_directory <- file.path(
  project_root,
  "outputs",
  "tables"
)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

workbook_path <- find_raw_workbook(
  raw_directory
)

workbook_sheets <- excel_sheets(
  workbook_path
)

read_workbook_sheet <- function(sheet_name) {
  read_excel(
    workbook_path,
    sheet = match_sheet(
      workbook_sheets,
      sheet_name
    ),
    # Prevent messages for empty trailing Excel columns.
    .name_repair = "unique_quiet"
  )
}

arbre_raw <- read_workbook_sheet(
  "arbre"
)

gaule_raw <- read_workbook_sheet(
  "gaule"
)

genetique_raw <- read_workbook_sheet(
  "genetique"
)

site_lookup <- make_lookup(
  read_workbook_sheet(
    "site_lookup"
  ),
  c(
    "Site",
    "site_code",
    "original_site_code",
    "site_code_original",
    "original_site",
    "old_site_code"
  ),
  c(
    "Site_label",
    "final_site_label",
    "site_final",
    "final_site",
    "new_site_label"
  ),
  "site_lookup"
)

species_lookup <- make_lookup(
  read_workbook_sheet(
    "species_lookup"
  ),
  c(
    "Espece",
    "species_code_fr",
    "code_fr",
    "espece_fr",
    "species_fr",
    "code_espece",
    "code_espece_fr"
  ),
  c(
    "Species",
    "species_label",
    "species_code_en",
    "code_en",
    "espece_en",
    "species_en",
    "code_espece_en"
  ),
  "species_lookup"
)

site_candidates <- c(
  "Site",
  "site_id",
  "station",
  "placette",
  "parcelle"
)

point_candidates <- c(
  "Point_prisme",
  "prism_point",
  "point",
  "subplot"
)

species_candidates <- c(
  "Espece",
  "species",
  "taxon",
  "essence",
  "sp"
)

dbh_candidates <- c(
  "DBH",
  "DBH_cm",
  "DHP",
  "DHP_cm",
  "diametre",
  "diameter"
)

beech_code <- normalize_ascii(
  "HEG"
)

# -------------------------------------------------------------------------
# Mature-tree prism calculations
# -------------------------------------------------------------------------

arbre_site_column <- pick_column(
  arbre_raw,
  site_candidates,
  "arbre site"
)

arbre_point_column <- pick_column(
  arbre_raw,
  point_candidates,
  "arbre prism point"
)

arbre_species_column <- pick_column(
  arbre_raw,
  species_candidates,
  "arbre species"
)

arbre_dbh_column <- pick_column(
  arbre_raw,
  dbh_candidates,
  "arbre DBH"
)

arbre_prism_column <- pick_column(
  arbre_raw,
  c(
    "Valeur_prisme",
    "prism_value"
  ),
  "arbre Valeur_prisme"
)

arbre <- arbre_raw |>
  transmute(
    Site = str_trim(
      as.character(
        .data[[arbre_site_column]]
      )
    ),
    Point = str_trim(
      as.character(
        .data[[arbre_point_column]]
      )
    ),
    species = str_trim(
      as.character(
        .data[[arbre_species_column]]
      )
    ),
    DBH_cm = coerce_numeric(
      .data[[arbre_dbh_column]]
    ),
    Valeur_prisme = coerce_numeric(
      .data[[arbre_prism_column]]
    )
  ) |>
  filter(
    !is.na(Site),
    Site != "",
    !is.na(Point),
    Point != ""
  )

if (
  any(
    is.na(arbre$species) |
    arbre$species == ""
  )
) {
  stop(
    "Blank species codes occur in measured arbre records.",
    call. = FALSE
  )
}

if (
  any(
    !is.finite(arbre$DBH_cm) |
    arbre$DBH_cm <= 0
  )
) {
  stop(
    "Missing or non-positive DBH occurs in measured arbre records.",
    call. = FALSE
  )
}

if (
  any(
    is.na(arbre$Valeur_prisme) |
    !arbre$Valeur_prisme %in% c(1, 2)
  )
) {
  stop(
    paste(
      "Valeur_prisme must be 1 (borderline) or 2",
      "(fully included) for every measured tree."
    ),
    call. = FALSE
  )
}

arbre <- arbre |>
  mutate(
    species_key =
      normalize_ascii(species),
    individual_basal_area_m2 =
      pi * (DBH_cm / 200)^2,
    expansion_factor_stems_ha =
      Valeur_prisme /
      individual_basal_area_m2
  )

prism_points <- arbre |>
  distinct(
    Site,
    Point
  )

prism_point_counts <- prism_points |>
  count(
    Site,
    name = "n_prism_points"
  )

if (
  any(
    prism_point_counts$n_prism_points != 3
  )
) {
  incorrect_counts <- prism_point_counts |>
    filter(
      n_prism_points != 3
    )
  
  stop(
    "Expected three measured prism points per site; found: ",
    paste0(
      incorrect_counts$Site,
      "=",
      incorrect_counts$n_prism_points,
      collapse = ", "
    ),
    call. = FALSE
  )
}

point_basal_area <- arbre |>
  group_by(
    Site,
    Point
  ) |>
  summarise(
    total_basal_area_m2_ha =
      sum(Valeur_prisme),
    
    beech_basal_area_m2_ha =
      sum(
        Valeur_prisme[
          species_key == beech_code
        ]
      ),
    
    estimated_density_stems_ha =
      sum(
        expansion_factor_stems_ha
      ),
    
    .groups = "drop"
  )

site_tree_results <- arbre |>
  group_by(Site) |>
  summarise(
    `Quadratic mean DBH (cm)` =
      sqrt(
        sum(
          expansion_factor_stems_ha *
            DBH_cm^2
        ) /
          sum(
            expansion_factor_stems_ha
          )
      ),
    
    `Beech quadratic mean DBH (cm)` = {
      use_beech <-
        species_key == beech_code
      
      if (!any(use_beech)) {
        NA_real_
      } else {
        sqrt(
          sum(
            expansion_factor_stems_ha[use_beech] *
              DBH_cm[use_beech]^2
          ) /
            sum(
              expansion_factor_stems_ha[use_beech]
            )
        )
      }
    },
    
    n_tree_records = n(),
    
    n_beech_tree_records =
      sum(
        species_key == beech_code
      ),
    
    .groups = "drop"
  ) |>
  left_join(
    point_basal_area |>
      group_by(Site) |>
      summarise(
        `Basal area (m²·ha⁻¹)` =
          mean(
            total_basal_area_m2_ha
          ),
        
        `Beech basal area (m²·ha⁻¹)` =
          mean(
            beech_basal_area_m2_ha
          ),
        
        estimated_density_stems_ha =
          mean(
            estimated_density_stems_ha
          ),
        
        .groups = "drop"
      ),
    by = "Site"
  ) |>
  left_join(
    prism_point_counts,
    by = "Site"
  )

# -------------------------------------------------------------------------
# Dominant species
# -------------------------------------------------------------------------

dominant_species_results <- arbre |>
  group_by(
    Site,
    species
  ) |>
  summarise(
    species_basal_area =
      sum(Valeur_prisme) / 3,
    .groups = "drop"
  ) |>
  mutate(
    species_label = translate_codes(
      species,
      species_lookup,
      "tree species code",
      allow_unmapped = TRUE
    )
  ) |>
  arrange(
    Site,
    desc(species_basal_area),
    species_label
  ) |>
  group_by(Site) |>
  slice_head(n = 3) |>
  summarise(
    `Top 3 dominant species` =
      paste(
        species_label,
        collapse = ", "
      ),
    
    dominant_species_basal_areas =
      paste(
        format(
          round(
            species_basal_area,
            6
          ),
          trim = TRUE
        ),
        collapse = ", "
      ),
    
    .groups = "drop"
  )

unmapped_species_codes <- arbre |>
  distinct(species) |>
  filter(
    !normalize_ascii(species) %in%
      species_lookup$key
  ) |>
  pull(species) |>
  sort()

if (length(unmapped_species_codes)) {
  warning(
    "Species code(s) absent from species_lookup were preserved unchanged: ",
    paste(
      unmapped_species_codes,
      collapse = ", "
    ),
    ". Add them to species_lookup if translated labels are required.",
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# Beech sapling calculations
# -------------------------------------------------------------------------

gaule_site_column <- pick_column(
  gaule_raw,
  site_candidates,
  "gaule site"
)

gaule_point_column <- pick_column(
  gaule_raw,
  point_candidates,
  "gaule subplot"
)

gaule_species_column <- pick_column(
  gaule_raw,
  species_candidates,
  "gaule species"
)

gaule_dbh_column <- pick_column(
  gaule_raw,
  dbh_candidates,
  "gaule DBH"
)

gaule_radius_column <- pick_column(
  gaule_raw,
  c(
    "R_utilise",
    "radius",
    "rayon"
  ),
  "gaule R_utilise"
)

count_matches <- match(
  normalize_ascii(
    c(
      "n",
      "count",
      "nombre",
      "effectif",
      "nb"
    )
  ),
  normalize_ascii(
    names(gaule_raw)
  ),
  nomatch = 0
)

count_matches <- count_matches[
  count_matches > 0
]

if (length(count_matches)) {
  gaule_count_column <-
    names(gaule_raw)[
      count_matches[1]
    ]
} else {
  gaule_count_column <-
    NA_character_
}

gaule <- gaule_raw |>
  transmute(
    Site = str_trim(
      as.character(
        .data[[gaule_site_column]]
      )
    ),
    
    Point = str_trim(
      as.character(
        .data[[gaule_point_column]]
      )
    ),
    
    species = str_trim(
      as.character(
        .data[[gaule_species_column]]
      )
    ),
    
    DBH_cm = extract_dbh(
      .data[[gaule_dbh_column]]
    ),
    
    radius_m = coerce_numeric(
      .data[[gaule_radius_column]]
    ),
    
    n_stems = if (
      is.na(gaule_count_column)
    ) {
      1
    } else {
      coerce_numeric(
        .data[[gaule_count_column]]
      )
    }
  ) |>
  filter(
    !is.na(Site),
    Site != "",
    !is.na(Point),
    Point != ""
  )

# Establish all measured subplots before filtering for beech.
measured_subplots <- gaule |>
  group_by(
    Site,
    Point
  ) |>
  summarise(
    radius_m = {
      recorded_radii <- unique(
        radius_m[
          !is.na(radius_m)
        ]
      )
      
      if (
        length(recorded_radii) != 1
      ) {
        NA_real_
      } else {
        recorded_radii
      }
    },
    
    .groups = "drop"
  )

if (
  any(
    !is.finite(
      measured_subplots$radius_m
    ) |
    measured_subplots$radius_m <= 0
  )
) {
  stop(
    paste(
      "Each measured gaule subplot must contain",
      "exactly one valid R_utilise value."
    ),
    call. = FALSE
  )
}

gaule_subplot_counts <- measured_subplots |>
  count(
    Site,
    name = "n_gaule_subplots"
  )

if (
  any(
    gaule_subplot_counts$n_gaule_subplots != 3
  )
) {
  incorrect_counts <- gaule_subplot_counts |>
    filter(
      n_gaule_subplots != 3
    )
  
  stop(
    "Expected three measured gaule subplots per site; found: ",
    paste0(
      incorrect_counts$Site,
      "=",
      incorrect_counts$n_gaule_subplots,
      collapse = ", "
    ),
    call. = FALSE
  )
}

recorded_radius_values <- sort(
  unique(
    measured_subplots$radius_m
  )
)

if (
  !identical(
    round(
      recorded_radius_values,
      2
    ),
    c(
      2.81,
      3.57
    )
  )
) {
  stop(
    "Unexpected R_utilise values: ",
    paste(
      recorded_radius_values,
      collapse = ", "
    ),
    call. = FALSE
  )
}

beech_gaule_rows <- gaule |>
  filter(
    normalize_ascii(species) ==
      beech_code
  )

if (
  any(
    !is.finite(
      beech_gaule_rows$DBH_cm
    ) |
    beech_gaule_rows$DBH_cm <= 0
  )
) {
  stop(
    "Missing or non-positive DBH occurs in HEG gaule records.",
    call. = FALSE
  )
}

if (
  any(
    !is.finite(
      beech_gaule_rows$n_stems
    ) |
    beech_gaule_rows$n_stems <= 0
  )
) {
  stop(
    "Missing or non-positive stem count occurs in HEG gaule records.",
    call. = FALSE
  )
}

beech_basal_area_by_subplot <-
  beech_gaule_rows |>
  group_by(
    Site,
    Point
  ) |>
  summarise(
    beech_basal_area_m2 =
      sum(
        pi *
          (DBH_cm / 200)^2 *
          n_stems
      ),
    
    .groups = "drop"
  )

gaule_site_results <- measured_subplots |>
  left_join(
    beech_basal_area_by_subplot,
    by = c(
      "Site",
      "Point"
    )
  ) |>
  mutate(
    # A measured subplot without beech contributes zero.
    beech_basal_area_m2 =
      coalesce(
        beech_basal_area_m2,
        0
      ),
    
    beech_sapling_basal_area_m2_ha =
      beech_basal_area_m2 /
      (
        pi *
          radius_m^2 /
          10000
      )
  ) |>
  group_by(Site) |>
  summarise(
    `Beech sapling basal area (m²·ha⁻¹)` =
      mean(
        beech_sapling_basal_area_m2_ha
      ),
    
    n_gaule_subplots = n(),
    
    gaule_radius_values =
      paste(
        sort(
          unique(radius_m)
        ),
        collapse = ", "
      ),
    
    beech_sapling_ba_by_subplot =
      paste0(
        Point,
        ":",
        format(
          round(
            beech_sapling_basal_area_m2_ha,
            6
          ),
          trim = TRUE
        ),
        collapse = " | "
      ),
    
    .groups = "drop"
  )

# -------------------------------------------------------------------------
# Latitude and elevation
# -------------------------------------------------------------------------

genetique_site_column <- pick_column(
  genetique_raw,
  site_candidates,
  "genetique site"
)

genetique_latitude_column <- pick_column(
  genetique_raw,
  c(
    "Latitude",
    "lat"
  ),
  "genetique latitude"
)

genetique_elevation_column <- pick_column(
  genetique_raw,
  c(
    "Elevation",
    "elevation_m",
    "altitude",
    "alt"
  ),
  "genetique elevation"
)

site_geography <- genetique_raw |>
  transmute(
    Site = str_trim(
      as.character(
        .data[[genetique_site_column]]
      )
    ),
    
    latitude = coerce_numeric(
      .data[[genetique_latitude_column]]
    ),
    
    elevation = coerce_numeric(
      .data[[genetique_elevation_column]]
    )
  ) |>
  filter(
    !is.na(Site),
    Site != ""
  ) |>
  group_by(Site) |>
  summarise(
    Latitude = mean(
      latitude,
      na.rm = TRUE
    ),
    
    `Elevation (m)` = mean(
      elevation,
      na.rm = TRUE
    ),
    
    n_elevation_records =
      sum(
        !is.na(elevation)
      ),
    
    .groups = "drop"
  )

if (
  any(
    !is.finite(
      site_geography$Latitude
    )
  ) ||
  any(
    !is.finite(
      site_geography$`Elevation (m)`
    )
  )
) {
  stop(
    "Missing site latitude or elevation.",
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# Validate and translate site identifiers
# -------------------------------------------------------------------------

all_sites <- sort(
  unique(
    c(
      arbre$Site,
      gaule$Site,
      site_geography$Site
    )
  )
)

if (length(all_sites) != 12) {
  stop(
    "Expected 12 sites, found ",
    length(all_sites),
    ": ",
    paste(
      all_sites,
      collapse = ", "
    ),
    call. = FALSE
  )
}

if (
  !setequal(
    all_sites,
    unique(arbre$Site)
  ) ||
  !setequal(
    all_sites,
    unique(gaule$Site)
  ) ||
  !setequal(
    all_sites,
    unique(site_geography$Site)
  )
) {
  stop(
    paste(
      "Site identifiers do not agree across",
      "arbre, gaule, and genetique sheets."
    ),
    call. = FALSE
  )
}

site_labels <- tibble(
  Site = all_sites,
  
  Site_label = translate_codes(
    all_sites,
    site_lookup,
    "site code"
  )
)

results <- site_geography |>
  inner_join(
    site_tree_results,
    by = "Site"
  ) |>
  inner_join(
    gaule_site_results,
    by = "Site"
  ) |>
  inner_join(
    dominant_species_results,
    by = "Site"
  ) |>
  inner_join(
    site_labels,
    by = "Site"
  ) |>
  arrange(Latitude)

# -------------------------------------------------------------------------
# Independent reference checks before rounding
# -------------------------------------------------------------------------

lgg_code <- results$Site[
  results$Site_label == "S5"
]

cpf_code <- results$Site[
  results$Site_label == "N4"
]

ldf_code <- results$Site[
  results$Site_label == "N6"
]

if (
  length(lgg_code) != 1 ||
  length(cpf_code) != 1 ||
  length(ldf_code) != 1
) {
  stop(
    paste(
      "Could not uniquely resolve S5, N4, and N6",
      "through the site_lookup sheet."
    ),
    call. = FALSE
  )
}

lgg_prism_1 <- point_basal_area |>
  filter(
    Site == lgg_code,
    normalize_ascii(Point) %in%
      c(
        "1",
        "p1",
        "prisme_1",
        "prism_1"
      )
  )

if (nrow(lgg_prism_1) != 1) {
  stop(
    "Could not uniquely identify LGG prism 1.",
    call. = FALSE
  )
}

lgg_prism_1_trees <- arbre |>
  filter(
    Site == lgg_code,
    Point == lgg_prism_1$Point
  )

assert_close(
  lgg_prism_1$total_basal_area_m2_ha,
  30,
  "LGG prism 1 total basal area"
)

assert_close(
  sum(
    lgg_prism_1_trees$
      expansion_factor_stems_ha
  ),
  489.111137568,
  "LGG prism 1 estimated density"
)

lgg_prism_1_qmd <- sqrt(
  sum(
    lgg_prism_1_trees$
      expansion_factor_stems_ha *
      lgg_prism_1_trees$DBH_cm^2
  ) /
    sum(
      lgg_prism_1_trees$
        expansion_factor_stems_ha
    )
)

assert_close(
  lgg_prism_1_qmd,
  27.945501682,
  "LGG prism 1 QMD"
)

lgg_prism_1_beech <-
  lgg_prism_1_trees |>
  filter(
    species_key == beech_code
  )

lgg_prism_1_beech_qmd <- sqrt(
  sum(
    lgg_prism_1_beech$
      expansion_factor_stems_ha *
      lgg_prism_1_beech$DBH_cm^2
  ) /
    sum(
      lgg_prism_1_beech$
        expansion_factor_stems_ha
    )
)

assert_close(
  lgg_prism_1_beech_qmd,
  33.451296467,
  "LGG prism 1 beech QMD"
)

assert_close(
  results$`Quadratic mean DBH (cm)`[
    results$Site == lgg_code
  ],
  22.098330861,
  "LGG/S5 pooled QMD"
)

assert_close(
  results$`Beech quadratic mean DBH (cm)`[
    results$Site == lgg_code
  ],
  20.702838588,
  "LGG/S5 pooled beech QMD"
)

assert_close(
  results$`Beech basal area (m²·ha⁻¹)`[
    results$Site == cpf_code
  ],
  0,
  "CPF/N4 beech basal area"
)

if (
  !is.na(
    results$`Beech quadratic mean DBH (cm)`[
      results$Site == cpf_code
    ]
  )
) {
  stop(
    "CPF/N4 beech QMD must be NA, not zero.",
    call. = FALSE
  )
}

assert_close(
  results$`Beech quadratic mean DBH (cm)`[
    results$Site == ldf_code
  ],
  56,
  "LDF/N6 beech QMD"
)

# -------------------------------------------------------------------------
# Final table
# -------------------------------------------------------------------------

final_numeric <- results |>
  transmute(
    Site = Site_label,
    Latitude,
    `Elevation (m)`,
    `Basal area (m²·ha⁻¹)`,
    `Beech basal area (m²·ha⁻¹)`,
    `Quadratic mean DBH (cm)`,
    `Beech quadratic mean DBH (cm)`,
    `Beech sapling basal area (m²·ha⁻¹)`,
    `Top 3 dominant species`
  )

final_display <- final_numeric |>
  mutate(
    Latitude = ifelse(
      is.na(Latitude),
      NA_character_,
      sprintf(
        "%.5f",
        Latitude
      )
    ),
    
    across(
      c(
        -Site,
        -Latitude,
        -`Top 3 dominant species`
      ),
      ~ ifelse(
        is.na(.x),
        NA_character_,
        sprintf(
          "%.1f",
          .x
        )
      )
    )
  )

# -------------------------------------------------------------------------
# Diagnostics without standard deviations
# -------------------------------------------------------------------------

diagnostics <- results |>
  transmute(
    original_site_code = Site,
    site_label = Site_label,
    Latitude,
    
    elevation_m =
      `Elevation (m)`,
    
    basal_area_m2_ha =
      `Basal area (m²·ha⁻¹)`,
    
    beech_basal_area_m2_ha =
      `Beech basal area (m²·ha⁻¹)`,
    
    quadratic_mean_dbh_cm =
      `Quadratic mean DBH (cm)`,
    
    beech_quadratic_mean_dbh_cm =
      `Beech quadratic mean DBH (cm)`,
    
    beech_sapling_basal_area_m2_ha =
      `Beech sapling basal area (m²·ha⁻¹)`,
    
    n_prism_points,
    n_tree_records,
    n_beech_tree_records,
    estimated_density_stems_ha,
    n_gaule_subplots,
    gaule_radius_values,
    beech_sapling_ba_by_subplot,
    n_elevation_records,
    
    top_3_dominant_species =
      `Top 3 dominant species`,
    
    dominant_species_basal_areas,
    
    unmapped_species_codes =
      if (
        length(
          unmapped_species_codes
        )
      ) {
        paste(
          unmapped_species_codes,
          collapse = ", "
        )
      } else {
        ""
      },
    
    prism_method = paste(
      "Valeur_prisme summed by point then averaged;",
      "2 = fully included and 1 = borderline"
    ),
    
    qmd_method = paste(
      "Pooled over three points;",
      "expansion factor = Valeur_prisme /",
      "[pi * (DBH_cm / 200)^2]"
    ),
    
    sapling_method = paste(
      "Fixed-radius basal area using recorded R_utilise;",
      "a measured non-beech subplot contributes zero"
    )
  )

# -------------------------------------------------------------------------
# Export files
# -------------------------------------------------------------------------

csv_path <- file.path(
  output_directory,
  "site_description_table_article.csv"
)

xlsx_path <- file.path(
  output_directory,
  "site_description_table_article.xlsx"
)

diagnostics_path <- file.path(
  output_directory,
  "site_description_table_article_diagnostics.csv"
)

docx_path <- file.path(
  output_directory,
  "site_description_table_article_formatted.docx"
)

notes_path <- file.path(
  output_directory,
  "site_description_table_article_caption_notes.txt"
)

write.csv(
  final_display,
  csv_path,
  row.names = FALSE,
  na = "NA"
)

output_workbook <- createWorkbook()

addWorksheet(
  output_workbook,
  "Table 2.2"
)

writeData(
  output_workbook,
  "Table 2.2",
  caption,
  startRow = 1
)

writeData(
  output_workbook,
  "Table 2.2",
  final_display,
  startRow = 3
)

writeData(
  output_workbook,
  "Table 2.2",
  notes,
  startRow = nrow(final_display) + 5
)

setColWidths(
  output_workbook,
  "Table 2.2",
  cols = seq_len(
    ncol(final_display)
  ),
  widths = "auto"
)

addWorksheet(
  output_workbook,
  "Diagnostics"
)

writeData(
  output_workbook,
  "Diagnostics",
  diagnostics
)

saveWorkbook(
  output_workbook,
  xlsx_path,
  overwrite = TRUE
)

write.csv(
  diagnostics,
  diagnostics_path,
  row.names = FALSE,
  na = "NA"
)

writeLines(
  c(
    caption,
    "",
    notes,
    "",
    "Directly affected thesis wording:",
    paste(
      "- Methods—prism sampling: clarify that borderline trees",
      "contribute 1 m²/ha and fully included trees contribute",
      "2 m²/ha; define the expansion-factor-weighted pooled QMD."
    ),
    paste(
      "- Methods—sapling sampling: reconcile the stated 2.82 m",
      "radius with recorded R_utilise values of 2.81 and 3.57 m,",
      "and state that measured zero-beech subplots enter the",
      "mean as zero."
    ),
    paste(
      "- Results—site characteristics/Table 2.2: replace",
      "references to mean diameter and SDs with quadratic mean",
      "DBH and the corrected basal-area and QMD summaries."
    )
  ),
  notes_path
)

# -------------------------------------------------------------------------
# Formatted Word table
# -------------------------------------------------------------------------

formatted_table <- flextable::flextable(
  final_display
) |>
  flextable::theme_booktabs() |>
  flextable::bold(
    part = "header"
  ) |>
  flextable::fontsize(
    size = 8.5,
    part = "all"
  ) |>
  flextable::fontsize(
    size = 8,
    part = "header"
  ) |>
  flextable::align(
    align = "center",
    part = "all"
  ) |>
  flextable::align(
    j = c(
      "Site",
      "Top 3 dominant species"
    ),
    align = "left",
    part = "body"
  ) |>
  flextable::valign(
    valign = "center",
    part = "all"
  ) |>
  flextable::padding(
    padding = 2,
    part = "all"
  ) |>
  flextable::set_table_properties(
    layout = "autofit",
    width = 1
  ) |>
  flextable::fit_to_width(
    max_width = 9.4
  )

word_document <- officer::read_docx()

word_document <-
  officer::body_set_default_section(
    word_document,
    officer::prop_section(
      page_size =
        officer::page_size(
          orient = "landscape"
        ),
      
      page_margins =
        officer::page_mar(
          top = 0.45,
          bottom = 0.45,
          left = 0.45,
          right = 0.45
        )
    )
  )

word_document <-
  officer::body_add_fpar(
    word_document,
    officer::fpar(
      officer::ftext(
        caption,
        officer::fp_text(
          bold = TRUE,
          font.size = 9
        )
      )
    )
  )

word_document <-
  flextable::body_add_flextable(
    word_document,
    formatted_table
  )

word_document <-
  officer::body_add_fpar(
    word_document,
    officer::fpar(
      officer::ftext(
        notes,
        officer::fp_text(
          font.size = 8
        )
      )
    )
  )

print(
  word_document,
  target = docx_path
)

message(
  paste(
    "Validated all requested reference values",
    "and all sampling-point counts."
  )
)

message(
  "Saved:\n - ",
  paste(
    c(
      csv_path,
      xlsx_path,
      diagnostics_path,
      docx_path,
      notes_path
    ),
    collapse = "\n - "
  )
)