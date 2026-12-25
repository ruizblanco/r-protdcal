# Read custom residue properties from a file

Reads custom residue properties, one value for each of the 20 amino
acids, from a delimited text file such as a CSV file exported from a
spreadsheet. The result can be passed as `properties` to
[`pdc_calculate`](https://ruizblanco.github.io/r-protdcal/reference/pdc_calculate.md),
[`pdc_project`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md)
and
[`pdc_project_read`](https://ruizblanco.github.io/r-protdcal/reference/pdc_project.md);
these functions also accept the path of the file directly.

## Usage

``` r
pdc_read_properties(path)
```

## Arguments

- path:

  Path of a property file, or several paths; a property may be defined
  in one file only.

## Details

The file has a header line, then one line per property or one line per
residue. Either layout is recognized:

- *One property per line*, as in ProtDCal's own `PropertyIndices.idx`:
  the header names the residues after a first cell of any content, and
  each line gives a property name followed by its 20 values.

- *One residue per line*, as a table with residues in rows: the header
  names the properties after a first cell of any content, and each of
  the 20 lines gives a residue code followed by one value per property.

Residues are named by one- or three-letter codes, in any order and in
upper or lower case (`HYS`, the spelling of ProtDCal's file, is read as
histidine); each residue must appear exactly once. Values are separated
by commas, semicolons, tabs or blanks, as found in the header line;
quotes around cells, a byte-order mark, trailing separators, blank lines
and lines starting with `#` are allowed. In a file separated by
semicolons, a comma in a value is read as the decimal mark (`11,5`), as
spreadsheets write it in many languages. Values must be finite numbers;
exponents (`1.5e-3`) are allowed. Property names start with a letter,
contain only letters and digits, and differ from the names of the
built-in indices.

## Value

A named list with one element per property: 20 values named by
one-letter residue codes, in the order
`A R N D C Q E G H I L K M F P S T W Y V`.

## Examples

``` r
path <- tempfile(fileext = ".csv")
residues <- strsplit("ARNDCQEGHILKMFPSTWYV", "")[[1]]
charge <- c(0, 1, 0, -1, 0, 0, -1, 0, 0.1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0)
writeLines(c("residue,MyScale,Charge", paste(residues, seq(0.5, 10, by = 0.5), charge, sep = ",")), path)
scales <- pdc_read_properties(path)
pdc_calculate(c(p1 = "MKTAYIAKQRQISFVKSHFSRQ"), c("MyScale_NO_PRT_Ar", "Charge_AC2_PRT_N1"),
              properties = path)
#>   id MyScale_NO_PRT_Ar Charge_AC2_PRT_N1
#> 1 p1          5.318182               2.2
```
