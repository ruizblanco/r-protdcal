# Use cases

Worked examples of protdcal, each a vignette of the package. Every example
runs in seconds on the example data shipped with the package
(`system.file("extdata", package = "protdcal")`: 20 sequences and 5 PDB
structures of small proteins).

Read them online on R-universe, in R with `vignette("<name>", package = "protdcal")`
once the package is installed from R-universe, or as source in
[`vignettes/`](../vignettes).

| Use case | Vignette | Online |
|---|---|---|
| First steps: descriptor tags, example data, first calculations, map of the use cases | [protdcal](../vignettes/protdcal.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/protdcal.html) |
| Project files: their sections, the template, choosing what to compute, `.proj` and `.idl` files | [project-files](../vignettes/project-files.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/project-files.html) |
| Every protein-level descriptor of a set of sequences or structures; trivial columns; several modifiers; large data sets | [protein-features](../vignettes/protein-features.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/protein-features.html) |
| Descriptors of each residue, for residue-level models; joining residue labels | [residue-features](../vignettes/residue-features.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/residue-features.html) |
| 3D structures: structural indices, weighted contacts, structure groups, energy functions, scoring of models | [structures](../vignettes/structures.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/structures.html) |
| Feature sets for inference: freezing selected columns and calculating them for new proteins | [feature-sets](../vignettes/feature-sets.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/feature-sets.html) |
| Custom residue properties (indices and contact weights) and custom groups of positions | [custom-properties-groups](../vignettes/custom-properties-groups.Rmd) | [read](https://ruizblanco.r-universe.dev/articles/protdcal/custom-properties-groups.html) |

The formula and meaning of every descriptor are in the descriptor reference,
[`docs/tables`](../docs/tables/index.Rmd). The JAR engine, which runs the
original ProtDCal 4.5 program, is described on the
[JAR engine page](../docs/tables/jar-engine.Rmd).
