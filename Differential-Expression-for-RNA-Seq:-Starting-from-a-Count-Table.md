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
as.data.frame(subset(res, padj < 0.05))
```

The MA-plot is shown below.
```
## MAplot
plotMA(res)
```

Some extra visualizations
```
rld <- rlogTransformation(dds, blind=TRUE)
plotPCA(rld, intgroup='group')
plotPCA(rld, intgroup='lane')
plotPCA(rld, intgroup=c('group', 'lane'))
```
