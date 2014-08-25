# Pre-requisites

This task can only be completed if the following pre-requisites are available/installed on the user's computer:

1. R version 3.1.0 or greater
   * [R 3.1.1 for Windows](http://cran.rstudio.com/bin/windows/base/R-3.1.1-win.exe)
   * [R 3.1.1 for Linux](http://cran.rstudio.com/bin/linux/)
   * [R 3.1.1 for Mac OS X - 10.6, 10.7 and 10.8](http://cran.rstudio.com/bin/macosx/R-3.1.1-snowleopard.pkg)
   * [R 3.1.1 for Mac OS X - 10.9](http://cran.rstudio.com/bin/macosx/R-3.1.1-mavericks.pkg)
2. RStudio Desktop 0.98.1028 or greater
   * [RStudio Desktop 0.98.1028 for Windows](http://download1.rstudio.org/RStudio-0.98.1028.exe)
   * [RStudio Desktop 0.98.1028 for Debian 6+/Ubuntu 10.04+ 32-bit](http://download1.rstudio.org/rstudio-0.98.1028-i386.deb)
   * [RStudio Desktop 0.98.1028 for Debian 6+/Ubuntu 10.04+ 64-bit](http://download1.rstudio.org/rstudio-0.98.1028-amd64.deb)
   * [RStudio 0.98.1028 - Fedora 13+/openSUSE 11.4+ 32-bit](http://download1.rstudio.org/rstudio-0.98.1028-i686.rpm)
   * [RStudio 0.98.1028 - Fedora 13+/openSUSE 11.4+ 64-bit](http://download1.rstudio.org/rstudio-0.98.1028-x86_64.rpm)
   * [RStudio 0.98.1028 - Mac OS X 10.6+ 64-bit](http://download1.rstudio.org/RStudio-0.98.1028.dmg)
3. Bioconductor packages (`DESeq2` and `genefilter`) and R/CRAN packages (`gplots` and `RColorBrewer`)
   * To install the packages, open RStudio and run the following commands:
   ```
   source('http://www.bioconductor.org/biocLite.R')
   biocLite(c('DESeq2', 'genefilter', 'gplots', 'RColorBrewer'))
   ```
4. File with sample data

# teste

For this task, we assume that the samples have been aligned (using, for example, Tophat) and that the user counted the features using tools like `HTSeq` or `Rsubread::featureCounts`. On this example, we will use an example dataset stored in the `exampleRNASeq.txt` file.

To load this file into R, the user can run the following command:
```
actual <- read.table('exampleRNASeq.txt', sep='\t', header=TRUE)
```

We will use the DESeq2 and genefilter.
```
## Loading packages
library(DESeq2)
library(genefilter)
```

Create the table that contains phenotypic information.
```
## Phenotype information
pd <- data.frame(group=rep(c('control', 'treated'), each=3),
                 lane=rep(c('lane1', 'lane2', 'lane3'), 2))
pd
```

We use the `DESeqDataSetFromMatrix` to load both our data and phenotypic information into a DESeq2-compatible object.
```
## Create object that will be used by DESeq
rawData <- DESeqDataSetFromMatrix(actual, pd, ~ group + lane)
dds <- DESeq(rawData)
resultsNames(dds)
```

And, now, genes that are candidate for differential expression.
```
## Genes candidatos a DE
res <- results(dds, contrast=c('group', 'treated', 'control'))
res <- res[order(res$padj),]
```

Who are the genes that have adjusted p-values below 0.10?
```
top10 <- subset(res, padj < 0.10)
rns10 <- rownames(top10)
rns10
```

The MA-plot is shown below.
```
## MAplot
plotMA(res)
```

Transformation
```
rld <- rlogTransformation(dds, blind=TRUE)
```

PCA
```
plotPCA(rld, intgroup='group')
plotPCA(rld, intgroup='lane')
plotPCA(rld, intgroup=c('group', 'lane'))
```

Heatmaps
```
library(RColorBrewer)
hmcol <- rev(colorRampPalette(brewer.pal(9, "RdBu"))(500))
heatmap(assay(rld, normalized=TRUE)[rns10,], col=hmcol, scale='none', Rowv=FALSE, Colv=FALSE)
```
