# apLCMS2

apLCMS2 is an R package that turns raw LC-MS metabolomics files into one feature table: the intensity of every feature (m/z and retention time) in every file.

It is a cleaned-up and faster version of **apLCMS** by Tianwei Yu, with the same results and fewer dependencies. The tables can be passed on to [xMSanalyzer2](https://github.com/jamesjiadazhan/xMSanalyzer2), a separate package for quality control, merging and batch correction.

## Why use apLCMS2

**The code was simplified and reorganized for easier maintenance and better performance.** The method and the results are those of the original.

| | apLCMS 6.6.9 | apLCMS2 |
|---|---|---|
| **Results** | reference | identical to the last digit (102 files, same random numbers) |
| **Speed**, 102 files, 8 at a time | 1 h 43 min | **36 min (2.9x faster)** |
| **Code** | the same steps repeated in several functions | simplified; shared steps are in one place, with comments |
| **Required packages**, besides those that come with R | 12 | 1 (`mzR`) |
| **Current R versions** | most workflows stop with an error in R 4.3 | works (tested with R 4.3.2) |

Existing scripts keep working: the functions and arguments are the same. Details are in [Performance](#performance-compared-with-the-original-aplcms) and [What changed](#what-changed-from-the-original).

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

## Same results as the original apLCMS

The whole workflow, `cdf.to.ftr()`, was run with apLCMS 6.6.9 and with apLCMS2 on the same raw files, with the same settings and the same random numbers:

| | 6 files | 102 files |
|---|---:|---:|
| Features, apLCMS | 53,913 | 68,602 |
| Features, apLCMS2 | 53,913 | 68,602 |
| **Feature table** (m/z, retention time and all intensities) | **identical** | **identical** |
| Table before the recovery of weak peaks | identical | identical |
| Retention times of every peak in every file | identical | identical |
| Peaks of every file, before and after time correction | identical | identical |
| Tolerances | identical | identical |

"Identical" means equal to the last digit, not rounded.

To repeat an analysis, use the same settings for every step. The names of the saved files contain only some of them: when you change only `recover.min.count` or `baseline.correct.noise.percentile`, use a new folder, otherwise old results are used again.

## Performance compared with the original apLCMS

Same computer (Apple silicon Mac, R 4.3.2), same settings, and real mzXML files of about 230 MB each:

| Workflow | Files | Files at a time | apLCMS 6.6.9 | apLCMS2 |
|---|---:|---:|---:|---:|
| `cdf.to.ftr()`: whole workflow | 6 | 6 | 463 s | **183 s (2.5x faster)** |
| `cdf.to.ftr()`: whole workflow | 102 | 8 | 6,176 s (1 h 43 min) | **2,159 s (36 min; 2.9x faster)** |
| `semi.sup()`: alignment and recovery steps | 3 | 3 | 115 s | **57 s (2.0x faster)** |
| `two.step.hybrid()`: alignment and recovery steps | 4 | 2 | 1,371 s | **799 s (1.7x faster)** |
| `target.search()`: 1,200 targets | 2 | 2 | 17 s | **6 s (3.0x faster)** |
| `learn.cdf()` and peak detection, m/z 150 to 250 | 1 | 1 | 57 s | **34 s (1.7x faster)** |

**Same results.** With the same random numbers, all results of these runs were bit-identical to the original, including every intermediate file of `cdf.to.ftr()`.

Notes:

- `cdf.to.ftr()` with 6 files was timed twice for each version (465 and 460 s, 184 and 182 s; the table shows the average), the other workflows once.
- During part of the original's run with 102 files, one or two other R calculations were running on the same computer (20 cores), so its time may be slightly too long.
- A complete apLCMS2 run of 279 files, 8 at a time, took 1 hour 56 minutes (`min.run` 4, `min.pres` 0.5). The original was not timed on all 279 files.
- For `semi.sup()` and `two.step.hybrid()`, the peaks of each file were already saved, so peak detection is not part of those times.
- The original stops with an error under R 4.3 in most workflows. Only those errors were fixed in it for this comparison.

## What changed from the original

- Slow loops were replaced by vectorized calculations and sorted searches.
- A free processor core now takes the next file, instead of every core getting a fixed share of the files.
- `mzR` is the only required package. The original also loaded `MASS`, `rgl`, `doParallel`, `foreach`, `iterators`, `snow`, `gbm`, `e1071`, `randomForest`, `ROCR`, `ROCS` and `Rcpp`.
- `cdf.to.ftr()` and `semi.sup()` stopped with an error under R 4.2 and later. This was fixed.
- `semi.sup.learn()` could not run, because of a misspelled package name and an argument that did not exist. This was fixed.
- `mzR` sometimes fails to read a valid file and succeeds the next time. A file is now tried three times before an error is reported.
- The number of finished files is shown during long steps, without the `pbapply` package.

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
