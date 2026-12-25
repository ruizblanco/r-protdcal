# Residue properties

The residue properties are the simplest ProtDCal indices: each residue
gets the value of its amino acid on a published scale. They work on
sequences and structures alike, and they are the starting point of most
feature sets: modifiers mix each residue’s value with those of its
neighbours, groups select residues, and invariants summarize the values
into one number per protein (`HP_NO_PRT_Ar`: the mean hydrophobicity of
the protein). They also serve as weights of the contact indices of
structures (`wNc(HP)`).

Choosing properties. The scales capture different aspects of a residue:
size (`Mw`, `ISA`), hydrophobicity (`HP`, `Z1`), charge and polarity
(`IP`, `ECI`, `Z3`), shape (`Z2`) and conformational preferences (`Pa`,
`Pb`, `Pt`). Some are strongly correlated (for example `HP` and `Z1`, or
`Mw` and `ISA`), so a feature set rarely needs all of them; your own
scales can be added as custom properties
(`pdc_calculate(..., properties = )`).

The values are read from the package, so the table always shows what the
R engine uses. Cells in bold differ from Table SM-4 of the supporting
information and from the JAR engine (the ProtDCal 4 program).

## Table

| Residue | Mw | HP | IP | ECI | Z1 | Z2 | Z3 | ISA | Pa | Pb | Pt |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ALA | 71 | 1.8 | 6.01 | 0.05 | 0.07 | -1.73 | 0.09 | 62.9 | 1.29 | 0.9 | **0.77**^(b) |
| ARG | 156 | -4.5 | 10.76 | 1.69 | 2.88 | 2.52 | -3.44 | 52.98 | 0.96 | 0.99 | 0.88 |
| ASN | 114 | -3.5 | 5.41 | 1.31 | 3.22 | 1.45 | 0.84 | 17.87 | 0.9 | 0.76 | 1.28 |
| ASP | 115 | -3.5 | 2.77 | 1.25 | 3.64 | 1.13 | 2.36 | 18.46 | 1.04 | 0.72 | 1.41 |
| CYS | 103 | 2.5 | 5.07 | 0.15 | 0.71 | -0.97 | 4.13 | 78.51 | 1.11 | 0.74 | **0.81**^(b) |
| GLN | 128 | -3.5 | **5.65**^(a) | **1.36**^(a) | **2.18**^(a) | **0.53**^(a) | **-1.14**^(a) | 19.53 | **1.27**^(a) | **0.8**^(a) | **0.98**^(b) |
| GLU | 129 | -3.5 | **3.22**^(a) | **1.31**^(a) | **3.08**^(a) | **0.39**^(a) | **-0.07**^(a) | 30.19 | **1.44**^(a) | **0.75**^(a) | **0.99**^(b) |
| GLY | 57 | -0.4 | 5.97 | 0.02 | 2.23 | -5.36 | 0.3 | 19.93 | 0.56 | 0.92 | 1.64 |
| HIS | 137 | -3.2 | 7.59 | 0.56 | 2.41 | 1.74 | 1.11 | 87.38 | 1.22 | 1.08 | **0.68**^(b) |
| ILE | 113 | 4.5 | 6.02 | 0.09 | -4.44 | -1.68 | -1.03 | 149.77 | 0.97 | 1.45 | 0.51 |
| LEU | 113 | 3.8 | 5.98 | 0.01 | -4.19 | -1.03 | -0.98 | 154.35 | 1.3 | 1.02 | **0.58**^(b) |
| LYS | 128 | -3.9 | 9.74 | 0.53 | 2.84 | 1.41 | -3.14 | 102.78 | 1.23 | 0.77 | 0.96 |
| MET | 131 | 1.9 | 5.74 | 0.34 | -2.49 | -0.27 | -0.41 | 132.22 | 1.47 | 0.97 | **0.41**^(b) |
| PHE | 147 | 2.8 | 5.48 | 0.14 | -4.92 | 1.3 | 0.45 | 189.42 | 1.07 | 1.32 | **0.59**^(b) |
| PRO | 97 | -1.6 | 6.48 | 0.16 | -1.22 | 0.88 | 2.23 | 122.35 | 0.52 | 0.64 | 1.91 |
| SER | 87 | -0.8 | 5.68 | 0.56 | 1.96 | -1.63 | 0.57 | 19.75 | 0.82 | 0.95 | **1.32**^(b) |
| THR | 101 | -0.7 | 5.87 | 0.65 | 0.92 | -2.09 | -1.4 | 59.44 | 0.82 | 1.21 | **1.04**^(b) |
| TRP | 186 | -0.9 | 5.89 | 1.08 | -4.75 | 3.65 | 0.85 | 179.16 | 0.99 | 1.14 | **0.76**^(b) |
| TYR | 163 | -1.3 | 5.66 | 0.72 | -1.39 | 2.32 | 0.01 | 132.16 | 0.72 | 1.25 | 1.05 |
| VAL | 99 | 4.2 | 5.97 | 0.07 | -2.69 | -2.53 | -1.29 | 120.91 | 0.91 | 1.49 | 0.47 |

^(a) GLN and GLU are exchanged in SM-4 and in the JAR engine; the R
engine has them in place. ^(b) Levitt’s turn scale LEVM780103; SM-4 and
the JAR engine have a column of unknown source.

| Acronym | Property | Source |
|----|----|----|
| `Mw` | Molar weight of the residue (g/mol) | Lehninger (2005) |
| `HP` | Hydrophobicity (hydropathy) scale | Kyte and Doolittle (1982); AAindex KYTJ820101 |
| `IP` | Isoelectric point | Lehninger (2005) |
| `ECI` | Electronic charge index | Collantes and Dunn (1995) |
| `Z1` | z-scale 1, related to hydrophilicity | Hellberg et al. (1987) |
| `Z2` | z-scale 2, related to steric features | Hellberg et al. (1987) |
| `Z3` | z-scale 3, related to electronic features | Hellberg et al. (1987) |
| `ISA` | Isotropic surface area | Collantes and Dunn (1995) |
| `Pa` | Normalized frequency of alpha helix, with weights | Levitt (1978); AAindex LEVM780101 |
| `Pb` | Normalized frequency of beta sheet, with weights | Levitt (1978); AAindex LEVM780102 |
| `Pt` | Normalized frequency of reverse turn, with weights | Levitt (1978); AAindex LEVM780103 |

## GLN and GLU

Seven columns of SM-4 have the values of glutamine and glutamic acid
exchanged. The R engine has them in place:

- `Pa`, `Pb` and `Z1`-`Z3` agree with their sources (AAindex, z-scales)
  except for the two exchanged rows.
- `IP`: chemistry decides. Glutamic acid has the acidic side chain and
  the low isoelectric point (3.22), glutamine the neutral one (5.65).
- `ECI`: checked against Collantes and Dunn (1995). `ISA`, from the same
  source, is correct.

A probable cause: sorted by English name, glutamic acid comes before
glutamine, while by three-letter code GLN comes before GLU. These are
the only two amino acids for which the two orders differ.

For `Pt`, whose source table in SM-4 is unknown, the R engine uses the
closest of Levitt’s scales, LEVM780103 (normalized frequency of reverse
turn, with weights). `Pt` of SM-4 matches none of Levitt’s turn scales.
It differs from LEVM780103 in 13 residues: GLN and GLU are the other way
round (1.00 and 0.97 in SM-4; 0.98 and 0.99 in LEVM780103), and 11
others differ by 0.01 or 0.02. It differs from the unweighted scale
LEVM780106 in all 20.

Because `ECI` is also the charge in the electrostatic energy `DGel`
(Table SM-1), the correction changes `DGel` of every structure that
contains GLN or GLU.

**JAR engine.** The JAR has the values of SM-4. These are the cells in
which it differs from the R engine:

| Property | Residue | SM-4 and JAR engine | R engine |
|:---------|:--------|:--------------------|:---------|
| IP       | GLN     | 3.22                | 5.65     |
| IP       | GLU     | 5.65                | 3.22     |
| ECI      | GLN     | 1.31                | 1.36     |
| ECI      | GLU     | 1.36                | 1.31     |
| Z1       | GLN     | 3.08                | 2.18     |
| Z1       | GLU     | 2.18                | 3.08     |
| Z2       | GLN     | 0.39                | 0.53     |
| Z2       | GLU     | 0.53                | 0.39     |
| Z3       | GLN     | -0.07               | -1.14    |
| Z3       | GLU     | -1.14               | -0.07    |
| Pa       | GLN     | 1.44                | 1.27     |
| Pa       | GLU     | 1.27                | 1.44     |
| Pb       | GLN     | 0.75                | 0.8      |
| Pb       | GLU     | 0.8                 | 0.75     |
| Pt       | ALA     | 0.78                | 0.77     |
| Pt       | CYS     | 0.8                 | 0.81     |
| Pt       | GLN     | 1                   | 0.98     |
| Pt       | GLU     | 0.97                | 0.99     |
| Pt       | HIS     | 0.69                | 0.68     |
| Pt       | LEU     | 0.59                | 0.58     |
| Pt       | MET     | 0.39                | 0.41     |
| Pt       | PHE     | 0.58                | 0.59     |
| Pt       | SER     | 1.33                | 1.32     |
| Pt       | THR     | 1.03                | 1.04     |
| Pt       | TRP     | 0.75                | 0.76     |

Descriptors of these properties from the JAR can be reproduced in the R
engine by supplying the JAR engine’s column as a custom property, and
the other way round. See also [the JAR engine
page](https://ruizblanco.github.io/r-protdcal/articles/jar-engine.md).

SM-4 also has columns `Vm` and `At`, which no version of ProtDCal
defines; they are not part of the R engine.

## Other residue properties

Both engines also define these properties, which SM-4 does not describe.
Their values are those of the JAR engine; their sources are not
documented.

| Residue |      Ap |  L1-9 |     DHf |      Xi |
|:--------|--------:|------:|--------:|--------:|
| ALA     |  24.509 |  19.2 | -433.66 |  -77.85 |
| ARG     | 140.715 |  17.8 | -403.21 |  108.86 |
| ASN     |  98.361 | 21.72 | -466.91 |  -55.42 |
| ASP     | 81.9821 | 17.14 |  -518.1 |   47.89 |
| CYS     | 15.9412 | 18.83 | -425.69 |  160.13 |
| GLN     | 113.389 | 18.55 | -479.54 |  134.68 |
| GLU     | 93.8918 | 17.31 | -531.69 |   53.27 |
| GLY     | 24.7384 | 19.48 | -420.86 | -148.03 |
| HIS     | 68.2011 | 13.97 | -378.92 |   -4.57 |
| ILE     | 20.3518 | 20.76 | -449.27 |  -104.8 |
| LEU     | 22.8996 | 17.65 | -448.27 |  -148.5 |
| LYS     | 82.4033 | 17.05 | -446.97 |   47.61 |
| MET     | 30.6992 | 17.88 | -435.34 |   46.37 |
| PHE     | 18.6573 | 16.81 | -376.77 |   47.67 |
| PRO     | 14.6056 | 18.55 | -422.17 |  169.73 |
| SER     | 55.2101 | 18.91 | -479.75 |   30.24 |
| THR     | 46.1437 | 17.15 | -483.37 |   46.04 |
| TRP     | 38.8295 | 20.94 | -365.49 |  178.69 |
| TYR     | 53.8428 | 16.86 | -446.32 |   49.11 |
| VAL     | 21.6939 | 17.88 |  -434.3 |  -106.5 |

`Ap` is shown to six significant digits; the package stores the full
values of the JAR engine. `pdc_catalog("index")` lists every index.

## Custom properties

Any other residue scale, from AAindex, the literature or your own data,
can be added as a custom property. It then works wherever a built-in
property does: with every modifier, group and invariant, and as a weight
of the contact indices (Table SM-3). A custom property has a name
(letters and digits, starting with a letter, other than the name of a
built-in index) and one value for each of the 20 amino acids.

The simplest source is a delimited text file such as a spreadsheet
exports, with a header line and either one line per residue:

    residue,MyScale,Charge
    A,0.5,0
    R,1,1
    N,1.5,0
    ...

or one line per property, as in ProtDCal’s own `PropertyIndices.idx`:

    name ALA ARG ASN ASP ...
    MyScale 0.5 1 1.5 2 ...
    Charge 0 1 0 -1 ...

Residues are named by one- or three-letter codes, in any order and in
upper or lower case, each exactly once. Values may be separated by
commas, semicolons (then with a decimal point or a decimal comma), tabs
or blanks; blank lines and lines starting with `#` are skipped. The file
is given wherever custom properties are accepted, or read first:

``` r

x <- pdc_calculate("proteins.fasta", c("MyScale_NO_PRT_Ar", "Charge_AC2_PRT_N1"),
                   properties = "my-scales.csv")
scales <- pdc_read_properties("my-scales.csv")  # named list, one element per property
project <- pdc_project(c("Mw", "MyScale"), groups = "PRT", invariants = "Ar", properties = scales)
```

A file that misses a residue, repeats one, or holds a value that is not
a finite number is refused with the reason. A custom property can also
be given in R as a named list of 20 values named by residue. Project
files in the annotated dialect store the values of their custom
properties; files in the ProtDCal 4 format list only the names, and the
values are given again when the project is read
(`pdc_project_read(path, properties = "my-scales.csv")`).

## References

- Collantes, E.R. and Dunn, W.J. (1995) Amino acid side chain
  descriptors for quantitative structure-activity relationship studies
  of peptide analogues. *J. Med. Chem.*, 38, 2705-2713.
- Hellberg, S., Sjöström, M., Skagerberg, B. and Wold, S. (1987) Peptide
  quantitative structure-activity relationships, a multivariate
  approach. *J. Med. Chem.*, 30, 1126-1135.
- Kyte, J. and Doolittle, R.F. (1982) A simple method for displaying the
  hydropathic character of a protein. *J. Mol. Biol.*, 157, 105-132.
- Lehninger (2005) *Biochemistry*, pp. 76-115 (as cited in the
  supporting information).
- Levitt, M. (1978) Conformational preferences of amino acids in
  globular proteins. *Biochemistry*, 17, 4277-4285.
- Kawashima, S. and Kanehisa, M. (2000) AAindex: amino acid index
  database. *Nucleic Acids Res.*, 28, 374. (Entries KYTJ820101,
  LEVM780101, LEVM780102, LEVM780103, LEVM780106.)
- Ruiz-Blanco, Y.B., Paz, W., Green, J. and Marrero-Ponce, Y. (2015)
  ProtDCal: a program to compute general-purpose-numerical descriptors
  for sequences and 3D-structures of proteins. *BMC Bioinformatics*, 16,
  162.
