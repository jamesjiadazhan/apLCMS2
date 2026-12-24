# apLCMS2

apLCMS2 is an R package that turns raw LC-MS metabolomics files into one feature table: the intensity of every feature (m/z and retention time) in every file.

It is a cleaned-up and faster version of **apLCMS** by Tianwei Yu, with the same results and fewer dependencies. The tables can be passed on to [xMSanalyzer2](https://github.com/jamesjiadazhan/xMSanalyzer2), a separate package for quality control, merging and batch correction.

## Why use apLCMS2

**The code was simplified and reorganized for easier maintenance and better performance.** The method and the results are those of the original.

| | apLCMS 6.6.9 | apLCMS2 |
|---|---|---|
| **Results** | reference | identical to the last digit (6 and 102 files, same random numbers) |
| **Speed**, 102 files, 8 at a time | 1 h 43 min | **36 min (2.9x faster)** |
| **Code** | the same steps repeated in several functions | simplified; shared steps are in one place, with comments |
| **Required packages**, besides those that come with R | 12 | 1 (`mzR`) |
| **Current R versions** | most workflows stop with an error in R 4.3 | works (tested with R 4.3.2) |

Existing scripts keep working: the functions and arguments are the same.

Measured on an Apple silicon Mac (20 cores, R 4.3.2) with mzXML files of about 230 MB, one run per version. Only the errors that stopped the original under R 4.3 were fixed in it.

## How it works

`cdf.to.ftr()` runs the whole workflow:

| Step | What happens | Function |
|---|---|---|
| 1 | Reads each raw file | `load.lcms()` |
| 2 | Groups the signals by m/z and removes noise with a run filter | `proc.cdf()` |
| 3 | Finds the peaks in each group with a bi-Gaussian model | `prof.to.features()` |
| 4 | Corrects retention times across files | `adjust.time()` |
| 5 | Aligns the peaks of all files into one table | `feature.align()` |
| 6 | Searches the raw files again for weak peaks that were missed | `recover.weaker()` |

## Installation

You need R 4.0 or later (tested with R 4.3.2 on macOS). In R, run:

```r
install.packages(c("remotes", "BiocManager"))
BiocManager::install("mzR")
remotes::install_github("jamesjiadazhan/apLCMS2")
```

`mzR`, which reads the raw files, is the only package that apLCMS2 needs. Some functions use optional packages:

| Function | Optional packages |
|---|---|
| `present.cdf.3d()` | `rgl` |
| `semi.sup.learn()` | `randomForest`, `e1071`, `gbm`, `ROCR`, `ROCS` |

The package is called `apLCMS2`, so it can be installed next to the original `apLCMS`. In older scripts, replace `library(apLCMS)` with `library(apLCMS2)`.

## Getting started

Put the raw files (mzXML, mzML, mzData or netCDF) in one folder. **Work on a copy**: intermediate results are saved in that folder, and a file that cannot be processed is moved to its subfolder `error_files`.

```r
library(apLCMS2)

result <- cdf.to.ftr(
    folder = "/path/to/raw_files",
    file.pattern = ".mzXML",
    n.nodes = 4,
    min.exp = 28,
    min.run = 3,
    min.pres = 0.8,
    mz.tol = 2.5e-6,
    align.mz.tol = 5e-6,
    align.chr.tol = 10,
    baseline.correct = NA,
    baseline.correct.noise.percentile = 0.25,
    sd.cut = c(0.125, 15),
    moment.power = 2
)

# feature table for xMSanalyzer2
write.table(result$final.ftrs, "/path/to/aplcms_tables/run3_pres0.8.txt", sep = "\t", row.names = FALSE)
```

If a run is interrupted, start it again with the same settings: finished files are not processed again, and a file that was being saved during the interruption is computed again.

When you change only `recover.min.count` or `baseline.correct.noise.percentile`, use a new folder. These two are not part of the names of the saved files, so old results would be used again.

`cdf.to.ftr()` also writes two files to the folder: `cdf.to.ftr.settings.txt` with the settings, and `cdf.to.ftr.runlog_<date>.txt` with everything that was printed. If the last step fails for some files, `recover.weaker_failures.log` lists them with the errors.

## Main settings

| Argument | Default | Meaning |
|---|---|---|
| `n.nodes` | 4 | Raw files processed at the same time. Each one uses a processor core and memory |
| `min.exp` | 2 | A feature must be found in at least this many files |
| `min.run` | 12 | Minimum length of a peak in retention time (seconds) |
| `min.pres` | 0.5 | Minimum fraction of scans with a signal within that length |
| `mz.tol` | 1e-5 | m/z tolerance within a file, as a fraction (1e-5 is 10 ppm) |
| `align.mz.tol`, `align.chr.tol` | `NA` | m/z and retention time tolerance across files. `NA`: found from the data |
| `baseline.correct` | 0 | Minimum peak height. `NA`: found from the noise |
| `sd.cut` | c(0.01, 500) | Smallest and largest allowed peak width (standard deviation) |

All arguments are described in the help page: `?cdf.to.ftr`.

## Results

`cdf.to.ftr()` returns a list:

| Element | Content |
|---|---|
| `final.ftrs` | **The feature table**: m/z, retention time, m/z range, then one intensity column per file (0 when not found) |
| `final.times` | Retention time of every feature in every file |
| `aligned.ftrs`, `pk.times` | The same tables before weak peaks were recovered |
| `features`, `features2` | Peaks of each file, before and after retention time correction |

## Other workflows

| Function | Use |
|---|---|
| `semi.sup()` | Also uses a table of known features, and updates it |
| `semi.sup.learn()` | Known features, with peaks selected by machine learning |
| `two.step.hybrid()` | Studies measured in several batches |
| `target.search()` | Searches only for the features in a given table |
| `EIC.plot()`, `plot.cdf.2d()`, `present.cdf.3d()` | Plots |

## How the code is organized

All code is in `R/`, one file per function, with the same name as the function.

| Part | Files |
|---|---|
| Whole workflows | `cdf.to.ftr.R`, `semi.sup.R`, `semi.sup.learn.R`, `two.step.hybrid.R`, `target.search.R` |
| Reading and noise removal | `load.lcms.R`, `proc.cdf.R`, `proc.txt.R`, `adaptive.bin.R`, `cont.index.R` |
| Peak detection | `prof.to.features.R`, `find.turn.point.R`, `interpol.area.R`, `merge.seq.3.R` |
| Alignment | `adjust.time.R`, `feature.align.R`, `find.tol.R`, `find.tol.time.R` |
| Weak peak recovery | `recover.weaker.R` |
| Known features | `make.known.table.R`, `mass.match.R`, `find.match.R`, `peak.characterize.R` |
| Machine learning | `learn.cdf.R`, `adaptive.bin.2.R`, `rm.ridge.R`, `eic.disect.R`, `eic.pred.R`, `eic.qual.R` |
| Plots | `EIC.plot.R`, `EIC.plot.learn.R`, `plot.cdf.2d.R`, `plot.txt.2d.R`, `present.cdf.3d.R` |
| Shared by the workflows | `utils_workflow.R`, `utils_parallel.R` |

## Known behavior kept from the original

These points affect results, so they were not changed:

- The workflow functions accept `sigma.ratio.lim` but do not use it. Peak detection always uses its default, `c(0.1, 10)`. To set it, call `prof.to.features()` directly.
- Two runs can differ slightly, because random samples are used to estimate the noise level and to relate original and corrected retention times during weak peak recovery.

## Authors

Jiada James Zhan maintains this version. Tianwei Yu wrote the original apLCMS.

## Citation

If you use this software, please cite the original apLCMS paper:

> Yu T, Park Y, Johnson JM, Jones DP. apLCMS: adaptive processing of high-resolution LC/MS data. *Bioinformatics* 2009;25(15):1930-1936.

## License

GNU General Public License, version 2 or later, as for the original apLCMS.
