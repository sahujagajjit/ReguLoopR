# ReguLoopR

**Node-type-agnostic identification and comparative analysis of signed regulatory network motifs.**

ReguLoopR treats nodes as arbitrary labels. It does not require node-type annotations such as TF, miRNA, lncRNA, gene, or protein. Its core input is a directed edge list with an optional regulatory sign (`activation`, `repression`, or `unknown`), confidence score, and condition.

## Current scope (0.1.0)

- Import edge tables, adjacency matrices, igraph objects, CSV/TSV, GraphML, and GML.
- Identify signed three-node feed-forward loops (FFLs).
- Classify signed FFLs as coherent, incoherent, or unknown.
- Identify directed feedback cycles (FBLs), default length 2–4.
- Classify feedback cycles as positive, negative, or unknown based on the product of edge signs.
- Group multi-output FFLs.
- Identify motif pairs sharing nodes.
- Summarize and compare motif counts across conditions.
- Plot individual motifs, networks, and motif landscapes.

## Installation

```r
# Development installation
# install.packages("devtools")
devtools::install_local("ReguLoopR")
```

## Quick start

```r
library(ReguLoopR)

edges <- read.csv(system.file("extdata", "example_edges.csv",
                              package = "ReguLoopR"))
net <- readReguNetwork(edges)

ffl <- findFFL(net)
fbl <- findFBL(net, max_length = 4)
multi <- findMultiOutputFFL(net)
overlap <- findInterconnectedMotifs(ffl, fbl)

motifSummary(ffl, fbl)
plotNetwork(net)
plotMotif(ffl[1, , drop = FALSE])

# Compare conditions in a single edge table
comparison <- compareConditions(edges, condition_col = "Condition")
comparison$Counts
comparison$Comparison
plotMotifLandscape(comparison)
```

## Input schema

| Column | Required | Description |
|---|---:|---|
| Source | Yes | Directed source node |
| Target | Yes | Directed target node |
| Sign | No | activation, repression, or unknown |
| Confidence | No | Numeric confidence in [0, 1] |
| Condition | No | Experimental condition |

The default column names can be changed using `source`, `target`, `sign`, `confidence`, and `condition` arguments in `readReguNetwork()`.

## Important interpretation notes

1. Motif detection identifies graph architectures; it does not prove that a motif is dynamically active in vivo.
2. A coherent/incoherent FFL classification requires known signs for all three edges.
3. A positive/negative feedback classification requires known signs for every edge in the cycle.
4. Unknown signs are retained and classified as `unknown`, not guessed.
5. `findFBL()` enumerates simple directed cycles up to the requested maximum length. Enumeration can become expensive in dense networks.
6. The current condition comparison reports motif counts, predominant motif classes, and descriptive count ranges across conditions. These are exploratory summaries, not statistical differential-motif tests. Degree-preserving null-model enrichment and formal differential-motif inference are planned for a subsequent release.

## CRAN preparation

Before submission, run `R CMD build ReguLoopR` and `R CMD check --as-cran ReguLoopR_0.1.0.tar.gz` on current supported R versions and address all warnings and notes. Update maintainer metadata, add complete references, and verify package checks on the CRAN incoming-feasibility environment.

## License

MIT.
