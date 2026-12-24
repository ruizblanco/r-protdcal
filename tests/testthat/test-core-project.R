# Projects for the R engine: construction, template, 4.0 and annotated files,
# expansion to descriptors, IDL files. The last tests run the JAR.

project_file <- function(lines) {
  path <- tempfile(fileext = ".proj")
  writeLines(lines, path)
  path
}

# The example project shipped with ProtDCal 4.0 (Projects/example_proj.proj),
# with fewer groups and invariants.
example_proj <- c(
  "directory:", "Datasets/Fasta_Protein_Format",
  "indices:", "Gw(U),Gs(U),W(U),Mw,HP,",
  "groups:", "ALA,GLU,NPR,PRT,",
  "invariants:", "N1,Ar,K,MI,",
  "parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):", "4.0,8.0,5.0,9.4,3.0,50,5,3",
  "options(decimals,harmonicMeanType,geometricMeanType,windexID,datasetType,outputOrder):", "2,0,0,4,fasta,true")

test_that("a ProtDCal 4.0 project is read with its modifier, settings and order", {
  p <- pdc_project_read(project_file(example_proj))
  expect_s3_class(p, "pdc_project")
  expect_identical(p$modifier, "ES")
  expect_identical(p$input, "fasta")
  expect_identical(p$settings$decimals, 2L)
  expect_identical(p$settings$bins, 50L)
  tags <- pdc_project_descriptors(p)
  expect_length(tags, 5 * 4 * 4)
  expect_identical(head(tags, 5), c("Gw(U)_ES_ALA_N1", "Gw(U)_ES_ALA_Ar", "Gw(U)_ES_ALA_K", "Gw(U)_ES_ALA_MI50", "Gw(U)_ES_GLU_N1"))
  # windexID and the K / SubG parameters give the modifier.
  for (case in list(c("0", "AC7"), c("1", "GR7"), c("2", "KH2"), c("3", "IB"), c("-1", "NO"))) {
    lines <- example_proj
    lines[10] <- "4.0,8.0,5.0,9.4,3.0,50,7,2"
    lines[12] <- sprintf("2,0,0,%s,fasta,true", case[1])
    expect_identical(pdc_project_read(project_file(lines))$modifier, case[2])
  }
  # D002: options field 2 is the geometric, field 3 the harmonic option.
  lines <- example_proj
  lines[12] <- "2,1,2,4,fasta,true"
  s <- pdc_project_read(project_file(lines))$settings
  expect_identical(c(s$geometric_zero, s$harmonic_zero), c(1L, 2L))
  # The package's header names the fields in that order; the meaning is the same.
  lines[11] <- "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):"
  expect_identical(pdc_project_read(project_file(lines))$settings[c("geometric_zero", "harmonic_zero")],
                   list(geometric_zero = 1L, harmonic_zero = 2L))
  # D014: only `pdb` selects structures.
  lines[12] <- "2,0,0,4,true,true"
  expect_identical(pdc_project_read(project_file(lines))$input, "fasta")
})

test_that("the expansion keeps every combination, including those 4.0 leaves out (D022)", {
  p <- pdc_project(c("Gw(U)", "Mw", "W(U)", "ISA"), groups = c("PRT", "ALA", "UFR", "LYS"), invariants = c("N1", "Ar"))
  tags <- pdc_project_descriptors(p)
  expect_length(tags, 4 * 4 * 2)
  # Left out by the JAR: Mw on residue groups
  # except N1-N3, and Gw(U) on ALA and UFR.
  expect_true(all(c("Mw_NO_ALA_Ar", "Mw_NO_LYS_Ar", "Gw(U)_NO_ALA_N1", "Gw(U)_NO_UFR_Ar") %in% tags))
  expect_identical(tags[1:4], c("Gw(U)_NO_PRT_N1", "Gw(U)_NO_PRT_Ar", "Gw(U)_NO_ALA_N1", "Gw(U)_NO_ALA_Ar"))
})

test_that("index order, weights, custom resources and labels follow the 4.0 output", {
  zz <- stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1)
  p <- pdc_project(c("zz", "wNc", "Mw", "A", "wCO(Mw)"), weights = list(wNc = c("None", "HP")), groups = c("PRT", "INT", "g"),
                   invariants = c("N1", "MI"), properties = list(zz = zz), custom_groups = list(g = c(1, 4)), input = "pdb",
                   settings = list(percent_area = 12.5, bins = 7L))
  tags <- pdc_project_descriptors(p)
  indices <- unique(sub("_.*$", "", tags))
  expect_identical(indices, c("wNc(None)", "wNc(HP)", "Mw", "A", "wCO(Mw)", "zz"))
  expect_identical(unique(sub("^[^_]+_NO_([^_]+)_.*$", "\\1", tags)), c("PRT", "INT12.5", "g"))
  expect_identical(unique(sub("^.*_", "", tags)), c("N1", "MI7"))
  q <- p
  q$settings$output_order <- FALSE
  expect_identical(head(pdc_project_descriptors(q), 3), c("wNc(None)_NO_PRT_N1", "wNc(None)_NO_PRT_MI7", "wNc(HP)_NO_PRT_N1"))
  expect_setequal(pdc_project_descriptors(q), tags)
  # Strict file: custom properties under user-defined:, weights in sections.
  path <- tempfile(fileext = ".proj")
  pdc_project_write(p, path)
  lines <- readLines(path)
  expect_identical(lines[1:11], c("directory:", "input", "indices:", "wNc,Mw,A,wCO,", "wNc:", "None,HP,", "wCO:", "Mw,",
                                  "user-defined:", "zz,", "groups:"))
  expect_identical(tail(lines, 4), c("parameters(t_cont,s_cont,A%,HydGroup,n,bins,K,SubG):", "4.0,8.0,12.5,9.4,3.0,7,5,3",
                                     "options(decimals,geometricMeanType,harmonicMeanType,windexID,datasetType,outputOrder):",
                                     "-1,0,0,-1,pdb,true"))
  expect_false(any(grepl("\r", readChar(path, file.size(path), useBytes = TRUE), fixed = TRUE)))
  # A 4.0 file names custom resources only; their values come as arguments.
  expect_error(pdc_project_read(path), "unknown index", class = "protdcal_descriptor_error")
  back <- pdc_project_read(path, properties = list(zz = zz), custom_groups = list(g = c(1, 4)))
  expect_identical(pdc_project_descriptors(back), tags)
  # ProtDCal's `cdk:` section has no counterpart in the package.
  expect_error(pdc_project_read(project_file(c(lines[1:10], "cdk:", "SIK,", lines[-(1:10)])), properties = list(zz = zz),
                                custom_groups = list(g = c(1, 4))), "Unknown project sections: cdk", class = "protdcal_project_error")
})

test_that("annotated files round-trip and carry their resources", {
  zz <- stats::setNames(c(1.25, 2:20), pdc_aa1)
  p <- pdc_project(c("Mw", "zz"), groups = c("PRT", "g"), invariants = c("N1", "G", "TI"), modifier = "KH3",
                   properties = list(zz = zz), custom_groups = list(g = rbind(c(1, 2), c(5, 9))),
                   settings = list(geometric_zero = 2L, bins = 10L))
  path <- tempfile(fileext = ".proj")
  pdc_project_write(p, path, dialect = "annotated")
  back <- pdc_project_read(path)
  back$path <- NULL
  expect_identical(back, p)
  strict <- tempfile(fileext = ".proj")
  pdc_project_write(back, strict)
  again <- pdc_project_read(strict, properties = list(zz = zz), custom_groups = list(g = rbind(c(1, 2), c(5, 9))))
  expect_identical(pdc_project_descriptors(again), pdc_project_descriptors(p))
  # The calculation engine is chosen at run time, not in the project.
  expect_error(pdc_project_read(project_file(c("engine:", "  mode = corrected", readLines(path)))), "Unknown project sections",
               class = "protdcal_project_error")
})

test_that("the comprehensive templates parse and cover the catalog", {
  for (input in c("fasta", "pdb")) {
    path <- tempfile(fileext = ".proj")
    pdc_project_template(path, input = input)
    lines <- readLines(path)
    expect_true(any(grepl("^# Guidelines", lines)))
    p <- pdc_project_read(path)
    catalog <- pdc_index_catalog()
    expected <- catalog$id[if (input == "fasta") !catalog$structure else TRUE]
    expect_setequal(p$indices, expected)
    expect_identical(p$invariants, pdc_catalog("invariant")$id)
    expect_identical(p$input, input)
    # A user selection: delete lines.
    keep <- !grepl("^  (HP|Z[123]|ALA|ARG|K|S) ", lines)
    small <- pdc_project_read(project_file(lines[keep]))
    expect_false(any(c("HP", "Z1") %in% small$indices))
    expect_false(any(c("ALA", "ARG") %in% small$groups))
    expect_false(any(c("K", "S") %in% small$invariants))
  }
  # wCLQ is marked as slow in the structure template and in annotated files.
  pdb <- pdc_project_template(input = "pdb")
  expect_true(any(grepl("^# \\* wCLQ is the slowest index", pdb)))
  expect_length(grep("^  wCLQ\\(None\\) .*# .*SLOW", pdb), 1L)
  annotated <- pdc_project_annotated_lines(pdc_project(c("wNc", "wCLQ"), weights = list(wCLQ = c("None", "HP")),
                                                       groups = "PRT", invariants = "N1", input = "pdb"))
  expect_length(grep("SLOW", annotated), 2L)
  expect_length(grep("^  wNc.*SLOW", annotated), 0L)
  s <- pdc_project_summary(pdc_project_read(project_file(pdc_project_template(input = "fasta"))))
  expect_identical(s$descriptors, (15L + 3L) * 32L * 23L)
  expect_false(s$structure)
  expect_output(print(s), "descriptors")
})

test_that("invalid projects are refused with a reason", {
  expect_error(pdc_project("Mw", modifier = "AC"), "modifier", class = "protdcal_project_error")
  expect_error(pdc_project("Mw", modifier = c("NO", "ES")), class = "protdcal_project_error")
  expect_error(pdc_project("Mw", weights = list(Mw = "HP")), "not selected contact", class = "protdcal_project_error")
  expect_error(pdc_project("Mw", functions = "DGx"), "Unknown functions", class = "protdcal_project_error")
  expect_error(pdc_project("Mw", settings = list(bins = 0L)), class = "protdcal_project_error")
  expect_error(pdc_project("Mw", settings = list(foo = 1)), class = "protdcal_project_error")
  expect_error(pdc_project("Foo"), "unknown index", class = "protdcal_descriptor_error")
  expect_error(pdc_project("wNc(Foo)"), "unknown weight", class = "protdcal_descriptor_error")
  expect_error(pdc_project("Mw", groups = c("PRT", "PRT")), class = "protdcal_project_error")
  expect_error(pdc_project_read(project_file(c("indices:", "Mw,", "colours:", "red,"))), "Unknown project sections",
               class = "protdcal_project_error")
  expect_error(pdc_project_read(project_file(c("indices:", "Mw,", "indices:", "HP,"))), "Duplicate", class = "protdcal_project_error")
  expect_error(pdc_project_read(project_file(c("indices:", "Mw,", "options:", "colour = red"))), "Unknown names",
               class = "protdcal_project_error")
  expect_error(pdc_project_read(project_file(c(example_proj[1:11], "2,0,0,4,fasta"))), "needs 6 values",
               class = "protdcal_project_error")
  expect_error(pdc_project_write(pdc_project("zz", properties = list(zz = stats::setNames(rep(1, 20), pdc_aa1))), tempfile()),
               "built-in index", class = "protdcal_project_error")
})

test_that("lists cannot hide values, and files are read whatever their line ends or byte order mark", {
  for (value in c("Mw,,", "Mw,,HP", ",Mw", "Mw, ,HP", ",")) {
    lines <- replace(example_proj, 4L, value)
    expect_error(pdc_project_read(project_file(lines)), "empty item", class = "protdcal_project_error", info = value)
  }
  # One trailing comma per line, as ProtDCal writes them.
  expect_identical(pdc_project_read(project_file(replace(example_proj, 4L, "Mw,HP,")))$indices, c("Mw", "HP"))
  expect_identical(pdc_project_read(project_file(replace(example_proj, 4L, "Mw,HP")))$indices, c("Mw", "HP"))
  want <- pdc_project_read(project_file(example_proj))
  path <- tempfile(fileext = ".proj")
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(paste0(paste(example_proj, collapse = "\r\n"), "\r\n"))), path)
  got <- pdc_project_read(path)
  expect_identical(got[setdiff(names(got), "path")], want[setdiff(names(want), "path")])
  # The IDL writer checks every tag before writing anything.
  idl <- tempfile(fileext = ".idl")
  for (tags in list("Foo_NO_PRT_N1", c("Mw_NO_PRT_N1", "PRT_Mw_NO_N1"), "Mw_NO_PRT_MI", "zz_NO_PRT_N1")) {
    expect_error(pdc_idl_write(tags, idl), class = "protdcal_error")
    expect_false(file.exists(idl))
  }
  pdc_idl_write(c("zz_NO_g_N1", "wNc(zz)_NO_PRT_Ar"), idl, properties = "zz", groups = "g")
  expect_identical(pdc_idl_read(idl, properties = "zz", groups = "g"), c("zz_NO_g_N1", "wNc(zz)_NO_PRT_Ar"))
})

test_that("calculating a project equals calculating its descriptors", {
  seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQ", b = "GSHMLEDPVAAW", c = "ACD")
  zz <- stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1)
  p <- pdc_project(c("Mw", "zz", "ISA"), groups = c("PRT", "ALA", "g"), invariants = c("N1", "K", "G", "MI"),
                   properties = list(zz = zz), custom_groups = list(g = c(2, 6)), settings = list(geometric_zero = 1L))
  got <- pdc_calculate(seqs, project = p)
  want <- pdc_calculate(seqs, pdc_project_descriptors(p), properties = list(zz = zz),
                        groups = list(g = c(2, 6)), settings = list(geometric_zero = 1L))
  expect_identical(got, want)
  # A path works too, and a 4.0 file plus resources given to pdc_calculate().
  path <- tempfile(fileext = ".proj")
  pdc_project_write(p, path, "annotated")
  expect_identical(pdc_calculate(seqs, project = path), got)
  strict <- tempfile(fileext = ".proj")
  pdc_project_write(p, strict)
  expect_identical(pdc_calculate(seqs, project = strict, properties = list(zz = zz), groups = list(g = c(2, 6))), got)
  expect_error(pdc_calculate(seqs, "Mw_NO_PRT_N1", project = p), class = "protdcal_invalid_argument")
})

test_that("IDL files are read and written", {
  path <- tempfile(fileext = ".idl")
  pdc_idl_write(c("Mw_NO_PRT_N1", "wNc(HP)_NO_INT5.0_Ar"), path)
  expect_identical(readLines(path), c("Mw_NO_PRT_N1", "wNc(HP)_NO_INT5.0_Ar"))
  writeLines(c("# selection", "Mw_NO_PRT_N1", "", "zz_ES_g_K   # custom"), path)
  expect_identical(pdc_idl_read(path, properties = "zz", groups = "g"), c("Mw_NO_PRT_N1", "zz_ES_g_K"))
  expect_error(pdc_idl_read(path), class = "protdcal_descriptor_error")
  expect_error(pdc_idl_write(c("Mw_NO_PRT_N1", "Mw_NO_PRT_N1"), path), class = "protdcal_project_error")
  p <- pdc_project(c("Mw", "HP"), groups = c("PRT", "ALA"), invariants = c("N1", "Ar"), functions = "DGfold", input = "pdb")
  expect_warning(pdc_project_to_idl(p, path), "Functions")
  expect_identical(readLines(path), setdiff(pdc_project_descriptors(p), "DGfold"))
})

test_that("strict project files run unchanged in ProtDCal 4.0 with the predicted columns and values", {
  # 4.0 leaves some combinations of residue groups out (D022); values are
  # compared where no correction applies (no S, K: D016, D017; no Z1 with
  # GLN or GLU: D018; no MI, TI: D001). With option 1, 4.0 gives G = 0 for a
  # group with a zero (Gw(U)); R skips the zero (D003). The sign of G is the
  # majority's in R and the product's in 4.0 (D024): same magnitude.
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  seqs <- c(a = "MKTAYIAKQRQISFVKSHFSRQ", b = "GSHMLEDPVAAWKL", c = "ACDEFGHIKLMNPQRSTVWY")
  zz <- stats::setNames(seq(0.5, 10, by = 0.5), pdc_aa1)
  groups <- list(g = rbind(c(2, 6), c(9, 12)))
  oracle_groups <- list(g = list(c(2, 0, 6, 0), c(9, 0, 12, 0)))
  for (modifier in c("NO", "AC3", "KH2", "ES")) {
    p <- pdc_project(c("zz", "ISA", "Mw", "Gw(U)", "Z1"), groups = c("PRT", "ALA", "NPR", "g"),
                     invariants = c("N1", "Ar", "G", "M", "K", "S", "MI", "TI"), modifier = modifier,
                     properties = list(zz = zz), custom_groups = groups, settings = list(geometric_zero = 1L, harmonic_zero = 2L))
    path <- tempfile(fileext = ".proj")
    pdc_project_write(p, path)
    jar <- oracle_project_lines(readLines(path), sequences = seqs, properties = list(zz = zz), groups = oracle_groups)$table
    tags <- pdc_project_descriptors(p)
    expect_identical(colnames(jar), intersect(tags, colnames(jar)), info = modifier)
    left_out <- setdiff(tags, colnames(jar))
    expect_true(all(grepl("_NO_ALA_", left_out)), info = modifier)
    if (modifier != "NO") expect_length(left_out, 0L)
    r <- pdc_calculate(seqs, project = p)
    m <- as.matrix(r[, -1L])
    rownames(m) <- r$id
    compared <- colnames(jar)[!grepl("_(S|K)$|^Z1_", colnames(jar))]
    rel <- abs(m[rownames(jar), compared] - jar[, compared]) / pmax(1, abs(jar[, compared]))
    rel[is.na(m[rownames(jar), compared]) & jar[, compared] == -9999] <- 0
    bad <- compared[unique(which(!(rel <= 1e-9), arr.ind = TRUE)[, 2L])]
    d003 <- grepl("_G$", bad)
    for (tag in bad[d003]) {
      differs <- is.na(rel[, tag]) | rel[, tag] > 1e-9
      x <- m[rownames(jar), tag][differs]
      j <- jar[differs, tag]
      expect_true(all(j == 0 | (!is.na(x) & abs(abs(x) - abs(j)) <= 1e-9 * pmax(1, abs(j)))), info = paste(modifier, tag))
    }
    expect_identical(bad[!grepl("_(MI|TI)50$", bad) & !d003], character(), info = modifier)
  }
})

test_that("weighted 3D indices give the same values from a project, either dialect, and its IDL", {
  path <- testthat::test_path("fixtures", "1UBQ.pdb")
  project <- pdc_project(c("A", "wNc", "wCLQ", "wR2"), groups = c("PRT", "HEX"), invariants = c("N1", "MX"), modifier = "AC2",
                         weights = list(wNc = c("HP", "Z2", "TopDist"), wCLQ = "None", wR2 = c("Mw", "Z1")), input = "pdb")
  direct <- pdc_calculate(path, project = project)
  expect_identical(ncol(direct), 29L)
  for (dialect in c("protdcal4", "annotated")) {
    file <- tempfile(fileext = ".proj")
    pdc_project_write(project, file, dialect = dialect)
    expect_identical(pdc_calculate(path, project = file), direct, info = dialect)
  }
  idl <- tempfile(fileext = ".idl")
  pdc_project_to_idl(project, idl)
  from_idl <- pdc_calculate(path, pdc_idl_read(idl))
  expect_identical(unlist(from_idl[1, names(direct)[-1L]]), unlist(direct[1, -1L]))
})
