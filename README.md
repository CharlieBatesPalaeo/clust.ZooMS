# clust.ZooMS

`clust.ZooMS` provides tools for clustering ZooMS spectra. For more details, see Bates and Buckley (...).

## Installation

```r
install.packages("remotes")
remotes::install_github("CharlieBatesPalaeo/clust.ZooMS")
```

## Workflow

Peak-occurrence matrices can be read from a directory and passed through the clustering workflow:

```r
matrices <- readPeakMatrices("path/to/matrices")
hierarchies <- hierarchicalClustering(matrices)
solutions <- getOptimalTreeCuts(hierarchies)
final_solutions <- getFinalSolution(solutions)
saveClusteredMZXML(
    matrices = matrices,
    solution = final_solutions,
    solutionDir = OutputDir
)
```

if all spectra are unidentified, store them in a single folder. if some/all are identified, store in sub-folders (one for each known taxon and a final sub-folder for any unidentified spectra).

See the package documentation for supported clustering methods functions for plotting, validating, and exporting results. This is available [HERE](https://github.com/CharlieBatesPalaeo/clust.ZooMS/wiki), or through [help()](https://www.rdocumentation.org/packages/utils/versions/3.6.2/topics/help) or [?](https://www.rdocumentation.org/packages/utils/versions/3.6.2/topics/Question) within R.

## Development status

The package is under active development. Interfaces and output formats may
change before the first stable release.

## License

Copyright (C) Charles Bates. This project is licensed under the GNU General
Public License, version 3. See [LICENSE](LICENSE) for details.