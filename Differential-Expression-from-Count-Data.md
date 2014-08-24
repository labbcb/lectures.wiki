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

Let's observe what happens to the distribution of variances:
```
## Get the variances
vars <- log(rowVars(actual))
plot(density(vars), xlab='log-variance', ylab='density', main='Distribution of the log-variances')
## NSF
i <- vars < 5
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

The MA-plot is shown below.
```
## MAplot
plotMA(dds, 'group_pilo_vs_control')
```

And, now, genes that are candidate for differential expression.
```
## Genes candidatos a DE
res <- results(dds, 'group_pilo_vs_control')
## Converte para um formato mais amigavel
res <- as.data.frame(res)
## Selectiona apenas aqueles com FDR < 0.05
res <- subset(res, padj < 0.05)
## Ordenar por p-valor
res <- res[order(res$padj),]
head(res)
```

Some extra visualizations
```
rld <- rlogTransformation(dds, blind=TRUE)
plotPCA(rld, intgroup='group')
plotPCA(rld, intgroup='lane')
```