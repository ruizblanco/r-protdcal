test_that("all documented sequence tags parse across catalog, modifier, invariant, and tag-order cross-products", {
  index_catalog <- pdc_registry("index")
  indices <- index_catalog$id[index_catalog$category == "sequence"]
  groups <- pdc_registry("group")$id
  modifiers <- pdc_registry("modifier")$id
  invariants <- pdc_registry("invariant")$id
  grid <- expand.grid(index = indices, group = groups, modifier = modifiers,
                      invariant = invariants, KEEP.OUT.ATTRS = FALSE,
                      stringsAsFactors = FALSE)
  for (order in c("index_first", "group_first")) {
    tags <- if (order == "index_first") {
      paste(grid$index, grid$modifier, grid$group, grid$invariant, sep = "_")
    } else {
      paste(grid$group, grid$index, grid$modifier, grid$invariant, sep = "_")
    }
    chunks <- split(seq_along(tags), ceiling(seq_along(tags) / 100L))
    for (positions in chunks) {
      actual <- do.call(rbind, lapply(tags[positions], pdc_parse_tag))
      rownames(actual) <- NULL
      expected <- data.frame(
        tag = tags[positions], index = grid$index[positions],
        index_category = "sequence", modifier = grid$modifier[positions],
        group = grid$group[positions], invariant = grid$invariant[positions],
        invariant_suffix = NA_character_, tag_order = order,
        validation_status = "documented_unverified", catalog_version = pdc_catalog_version,
        stringsAsFactors = FALSE
      )
      expect_identical(actual, expected,
                       info = sprintf("%s tag batch %d", order, positions[[1L]]))
    }
  }
})

test_that("every catalog identifier is rejected when mutated in its own tag field", {
  indices <- pdc_registry("index")
  indices <- indices$id[indices$category == "sequence"]
  groups <- pdc_registry("group")$id
  modifiers <- pdc_registry("modifier")$id
  invariants <- pdc_registry("invariant")$id
  invalid_mutant <- function(value, valid_ids) {
    candidate <- paste0(value, "X")
    if (candidate %in% valid_ids) candidate <- paste0(value, "Z")
    candidate
  }
  for (value in indices) {
    expect_error(pdc_parse_tag(paste0(invalid_mutant(value, indices), "_NO_PRT_N1")),
                 class = "protdcal_unknown_identifier", info = paste("index", value))
  }
  for (value in groups) {
    expect_error(pdc_parse_tag(paste("Mw", "NO", invalid_mutant(value, groups), "N1", sep = "_")),
                 class = "protdcal_unknown_identifier", info = paste("group", value))
  }
  for (value in modifiers) {
    expect_error(pdc_parse_tag(paste("Mw", invalid_mutant(value, modifiers), "PRT", "N1", sep = "_")),
                 class = "protdcal_unknown_identifier", info = paste("modifier", value))
  }
  for (value in invariants) {
    expect_error(pdc_parse_tag(paste("Mw", "NO", "PRT", invalid_mutant(value, invariants), sep = "_")),
                 class = "protdcal_unknown_identifier", info = paste("invariant", value))
  }
})

test_that("information suffix parser accepts a numeric boundary matrix", {
  suffixes <- c("1", "2", "9", "10", "50", "99", "100", "999", "1000", "999999")
  for (operator in c("MI", "SI", "TI")) {
    for (suffix in suffixes) {
      parsed <- pdc_parse_tag(paste("Mw", "NO", "PRT", paste0(operator, suffix), sep = "_"))
      expect_identical(parsed$invariant, operator, info = paste(operator, suffix))
      expect_identical(parsed$invariant_suffix, suffix, info = paste(operator, suffix))
    }
  }
  for (bad in c("MI0", "SI00", "TI-1", "TI+1", "MI1.0", "SIX")) {
    expect_error(pdc_parse_tag(paste("Mw", "NO", "PRT", bad, sep = "_")),
                 class = "protdcal_unknown_identifier", info = bad)
  }
  expect_error(pdc_parse_tag("Mw_NO_PRT_TI_50"), class = "protdcal_parse_error")
  huge_suffix <- pdc_parse_tag("Mw_NO_PRT_TI999999999999999999999")
  expect_identical(huge_suffix$invariant_suffix, "999999999999999999999")
})
