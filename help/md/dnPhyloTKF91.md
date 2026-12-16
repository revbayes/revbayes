## name
dnPhyloTKF91
## title
Distribution of an alignment on a tree under the TKF91 model of insertion, deletion and substitution
## description
Gives the probability of an alignment of sequences at the tips of a
phylogenetic tree under the TKF91 model, in which residues are inserted,
deleted and substituted along the branches of the tree.
## details
Under the TKF91 model (Thorne et al. 1991) a sequence is a chain of links, and
each link carries one residue. Each link is deleted at the rate `deletionRate`.
To the right of each link, and of an immortal link at the left end of the
sequence that is never deleted, a new link is inserted at the rate
`insertionRate`. The residue of a new link is drawn from the stationary
frequencies of the rate matrix `Q`, and the residue of a link changes according
to `Q`, which must be time reversible. The insertion rate must be less than the
deletion rate. The length of a sequence then has a geometric stationary
distribution, with mean insertionRate / (deletionRate - insertionRate). If the
insertion rate is not less than the deletion rate, the log probability is
negative infinity.

The value of the distribution is an alignment. A gap (`-`) means that the taxon
has no residue in the column. The gaps are therefore part of the model, and are
not treated as missing data as they are by `dnPhyloCTMC`. The probability is
that of the alignment with its columns in the given order, summed over all
sequences at the interior nodes of the tree, and is computed with the algorithm
of Lunter et al. (2003). It is the `Likelihood` of the `mnModel` and `mnScreen`
monitors when the variable is clamped.

A column holds the residues that one link of an ancestor leaves at the taxa.
Usually they are that link itself, and are homologous. The sum also has the
case in which the link is deleted on a branch and the first residue inserted
to its right on that branch survives: that residue is in the column of the
link at the taxa below the branch, though it does not descend from the link.
Two residues in one column are therefore not always homologous. The monitor
`mnTKF91StochasticMap` samples one history of the alignment, and gives every
link of that history a column of its own.

The sequences are the observations, and their alignment is not: an alignment
is one of many ways in which the sequences can have arisen. A variable that is
clamped to an alignment keeps that alignment unless a move changes it. The move
`mvTKF91Alignment` proposes new alignments of the same sequences, so that an
analysis integrates over the alignments, and the monitor `mnAlignment` writes
the sampled alignments to a file. The current alignment of a clamped variable
is saved in checkpoint files.

The characters of the alignment are read as follows:

- A taxon whose row consists of missing characters (`?`) only, or a taxon of
  the tree that has no row in the alignment, does not have the sequence. It is
  pruned from the tree for this alignment.
- In a taxon that has the sequence, a character with more than one possible
  state (an ambiguity code such as `R` or `N` for DNA) is a residue with one
  of those states, and `?` is a residue of unknown state. Neither is a
  possible gap.
- A row that consists of missing characters and gaps only is refused.
- Columns in which no taxon has a residue are ignored.

The tree may be rooted or unrooted, and must be binary. Because the model is
time reversible, the position of the root plays no part. The length of a branch
is its length in the tree times its rate in `branchRates`. Insertion, deletion
and substitution all run on that length. The rates in `siteRates` are
categories with equal probabilities that multiply the rate of substitution
only; each column of the alignment has the rate of one category.

The `type` argument gives the data type of the alignment, and must agree with
the number of states of `Q`. The default, `"NaturalNumbers"`, allows any number
of states; `"Standard"` allows at most 32.

Alignments with many states, such as words written in the segments of a
language, can be read with `readCharacterDataDelimited`, with one file for each
alignment: a line for each taxon that has the sequence, with the name of the
taxon and the states of its row as numbers from 0, `-` for a gap, separated by
tabs. The argument `stateLabels` of that function is the number of states. A
taxon that is not in the file does not have the sequence.

A variable that is not clamped has an alignment that is drawn from the model,
with a sequence for every taxon of the tree.

A data set usually has many alignments, each with its own variable. Variables
that are given the same rate matrix variable as `Q` share their transition
probability matrices, which are then computed once for all of them. With many
states this saves most of the computing time, so the rate matrix should be made
once, outside the loop over the alignments, and not once for each alignment.

These variables can also be computed at the same time. If the option
`numThreads` is set to more than 1 (`setOption("numThreads", 8)`, or
`-o numThreads=8` when RevBayes is started), a change of the tree, of the rate
matrix or of the insertion or deletion rate has the probabilities of all the
alignments that share the rate matrix computed on that many threads. The
results are the same as with one thread.

The computation works with the tree of the taxa that have the sequence, rooted
at one of its tips. That tree can have at most 64 nodes, so an alignment can
have at most 33 taxa with a sequence. The tree itself can have more taxa than
that.
## authors
## see_also
dnPhyloPIP
dnPhyloCTMC
mvTKF91Alignment
mnAlignment
mnTKF91StochasticMap
readCharacterDataDelimited
setOption
## example
    # A tree with four taxa
    taxa <- v(taxon("A"), taxon("B"), taxon("C"), taxon("D"))
    tree ~ dnUniformTopologyBranchLength( taxa, branchLengthDistribution=dnExponential(10.0) )

    # The rates of deletion and insertion; the insertion rate must be the smaller one.
    # The mean length of a sequence is insertion_rate / (deletion_rate - insertion_rate), here 19.
    deletion_rate ~ dnExponential(1.0)
    insertion_rate := deletion_rate * 0.95

    # The substitution model
    q_matrix <- fnJC(4)

    # Draw an alignment from the model
    sim ~ dnPhyloTKF91(tree=tree, Q=q_matrix, insertionRate=insertion_rate, deletionRate=deletion_rate, type="DNA")
    sim.show()

    # Write the alignment to a file and read it again
    writeNexus("simulatedAlignment.nex", sim)
    data <- readDiscreteCharacterData("simulatedAlignment.nex")

    # Create a stochastic node and clamp the alignment to it
    x ~ dnPhyloTKF91(tree=tree, Q=q_matrix, insertionRate=insertion_rate, deletionRate=deletion_rate, type="DNA")
    x.clamp(data)

    # Calculate the probability of the alignment
    x.lnProbability()

## references
- citation: Thorne JL, Kishino H, Felsenstein J (1991). An evolutionary model for maximum likelihood alignment of DNA sequences. Journal of Molecular Evolution, 33(2):114--124.
  doi: 10.1007/BF02193625
- citation: Lunter GA, Miklós I, Song YS, Hein J (2003). An efficient algorithm for statistical multiple alignment on arbitrary phylogenetic trees. Journal of Computational Biology, 10(6):869--889.
  doi: 10.1089/106652703322756122
