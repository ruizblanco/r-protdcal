test_that("the JAR registry exposes the safety boundary", {
  catalog <- pdc_registry()
  expect_true(all(c("id", "type", "category", "source", "weighting_policy",
                    "validation_status", "catalog_version") %in% names(catalog)))
  index <- catalog[catalog$type == "index", , drop = FALSE]
  expect_setequal(index$id[index$validation_status == "engine_unavailable"], c("Vm", "Anp", "At"))
  groups <- catalog[catalog$type == "group", , drop = FALSE]
  residue_groups <- groups[groups$category == "residue", , drop = FALSE]
  expect_true(all(residue_groups$validation_status == "engine_characterized_limited"))
  expect_true(all(nzchar(residue_groups$limitations)))
  expect_true(all(catalog$validation_status[catalog$type == "compatibility"] == "engine_unavailable"))
  expect_true(any(catalog$weighting_policy == "unit_contact_syntax_unverified"))
  expect_true(all(c("Mw", "Gw(U)", "wCO", "wPhiH", "lnFD") %in% index$id))
  expect_true(all(c("PRT", "HEX", "ALA") %in% groups$id))
  expect_false(anyDuplicated(paste(catalog$type, catalog$id)) > 0)
})

test_that("one catalog lists every identifier and what each engine does with it", {
  catalog <- pdc_catalog()
  expect_identical(names(catalog), c("type", "id", "family", "structure", "parameter", "description", "r", "jar",
                                     "jar_status", "jar_source", "jar_limitations", "jar_evidence_sha256"))
  expect_identical(attr(catalog, "version"), pdc_catalog_version)
  expect_identical(unique(catalog$type), pdc_catalog_types)
  expect_false(anyDuplicated(paste(catalog$type, catalog$id)) > 0)
  for (column in c("id", "description", "structure", "r", "jar")) expect_false(anyNA(catalog[[column]]), info = column)
  for (type in pdc_catalog_types) {
    part <- catalog[catalog$type == type, , drop = FALSE]
    rownames(part) <- NULL
    attr(part, "version") <- pdc_catalog_version
    expect_identical(pdc_catalog(type), part, info = type)
  }
  # The R engine's part is its grammar, in the same order.
  for (type in c("index", "modifier", "group", "invariant", "weight")) {
    expect_identical(catalog$id[catalog$type == type & catalog$r], pdc_grammar_catalog(type)$id, info = type)
  }
  # The JAR column is the allowlist of the JAR plan.
  index <- pdc_catalog("index")
  expect_setequal(index$id[index$jar], c("Gw(U)", "Gs(U)", "W(U)", "Mw", "HP", "IP", "ECI", "Z1", "Z2", "Z3", "ISA",
                                         "Ap", "Pa", "Pb", "Pt", "L1-9", "DHf", "Xi"))
  modifiers <- pdc_catalog("modifier")
  expect_setequal(modifiers$id[modifiers$jar], c("NO", "ES"))
  groups <- pdc_catalog("group")
  expect_setequal(groups$id[groups$jar], c(pdc_aa3, names(pdc_property_groups), "PRT"))
  expect_true(all(pdc_catalog("invariant")$jar))
  expect_false(any(pdc_catalog("weight")$jar))
  none <- list(properties = list(), groups = list())
  for (tag in c("Mw_NO_PRT_N1", "Xi_ES_NPR_MI5", "Gw(U)_NO_ARG_N2", "L1-9_ES_PRT_TI3")) {
    expect_identical(pdc_plan_tags(tag, none), tag)
  }
  expect_error(pdc_plan_tags("Mw_AC2_PRT_N1", none), class = "protdcal_error")
  # Identifiers that only the JAR's catalog lists are calculated by neither engine.
  only <- index[!index$r, , drop = FALSE]
  expect_setequal(only$id, c("Vm", "Anp", "At", "wRG"))
  expect_false(any(only$jar))
  expect_identical(only$jar_status[match(c("Vm", "Anp", "At"), only$id)], rep("engine_unavailable", 3L))
  expect_identical(only$structure[match(c("Vm", "wRG"), only$id)], c(FALSE, TRUE))
  # Combinations the JAR omits from its output; the R engine calculates them.
  combinations <- pdc_catalog("compatibility")
  expect_identical(nrow(combinations), 11L)
  expect_true(all(combinations$r) && !any(combinations$jar))
  expect_identical(combinations$description[[1L]], "Index Gw(U) over group ALA")
  expect_identical(index$jar_status[index$id == "Mw"], "documented_unverified")
  expect_true(all(is.na(index$jar_status[!index$id %in% pdc_registry()$id])))
  expect_error(pdc_catalog("unknown"), class = "protdcal_invalid_argument")
})

test_that("engine objects preserve paths without executing", {
  engine <- pdc_engine("not-installed/ProtDCal.jar")

  expect_s3_class(engine, "protdcal_engine")
  expect_false(engine$exists)
  expect_true(grepl("ProtDCal.jar", engine$jar, fixed = TRUE))
  expect_error(pdc_engine(character()), class = "protdcal_invalid_argument")
})
