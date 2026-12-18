## name
dnPhyloPIP
## title
Distribution of an alignment on a tree under the Poisson Indel Process of insertion, deletion and substitution
## description
Gives the probability of an alignment of sequences at the tips of a
phylogenetic tree under the Poisson Indel Process, in which residues are
inserted, deleted and substituted along the branches of the tree.
## details
Under the Poisson Indel Process (Bouchard-Côté and Jordan 2013) new residues
are inserted into a sequence at the rate `insertionRate`, whatever the length
of the sequence, and each residue is deleted at the rate `deletionRate`. The
residue that is inserted is drawn from the stationary frequencies of the rate
matrix `Q`, and a residue changes according to `Q`, which must be time
reversible. The length of a sequence has a Poisson stationary distribution,
with mean insertionRate / deletionRate. The insertion rate need not be less
than the deletion rate.

This is the difference from the TKF91 model (`dnPhyloTKF91`), in which a
residue is inserted next to each residue at the insertion rate, so that the
rate of insertion into a sequence grows with its length. Because insertions do
not depend on the residues that are there, the columns of an alignment are
independent under the Poisson Indel Process, and the probability of an
alignment is computed in a time that grows in proportion to the number of
columns times the number of taxa. There is no limit on the number of taxa.

The value of the distribution is an alignment. A gap (`-`) means that the taxon
has no residue in the column. The gaps are therefore part of the model, and are
not treated as missing data as they are by `dnPhyloCTMC`. All residues of a
column descend from one inserted residue, and are homologous. The probability
is that of the alignment with its columns in the given order, summed over the
places and times of the insertions, the deletions, and the states at the
interior nodes of the tree. The model gives the residues of a sequence no
order: every order of the same columns has the same probability. The
probability is the `Likelihood` of the `mnModel` and `mnScreen` monitors when
the variable is clamped.

The sequences are the observations, and their alignment is not: an alignment
is one of many ways in which the sequences can have arisen. A variable that is
clamped to an alignment keeps that alignment unless a move changes it. The move
`mvTKF91Alignment` proposes new alignments of the same sequences, so that an
analysis integrates over the alignments, and the monitor `mnAlignment` writes
the sampled alignments to a file. The current alignment of a clamped variable
is saved in checkpoint files. The monitor `mnTKF91StochasticMap` samples
histories of the alignment: the insertions, deletions and substitutions on the
branches of the tree.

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
time reversible, the position of the root plays no part in the probability.
The length of a branch is its length in the tree times its rate in
`branchRates`. Insertion, deletion and substitution all run on that length.
The rates in `siteRates` are categories with equal probabilities that multiply
the rate of substitution only; each column of the alignment has the rate of one
category.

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
with a sequence for every taxon of the tree. Its columns are in a random order.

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
## authors
## see_also
dnPhyloTKF91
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

    # The rates of insertion and deletion.
    # The mean length of a sequence is insertion_rate / deletion_rate.
    insertion_rate ~ dnExponential(0.1)
    deletion_rate ~ dnExponential(1.0)

    # The substitution model
    q_matrix <- fnJC(4)

    # Draw an alignment from the model
    sim ~ dnPhyloPIP(tree=tree, Q=q_matrix, insertionRate=insertion_rate, deletionRate=deletion_rate, type="DNA")
    sim.show()

    # Write the alignment to a file and read it again
    writeNexus("simulatedAlignment.nex", sim)
    data <- readDiscreteCharacterData("simulatedAlignment.nex")

    # Create a stochastic node and clamp the alignment to it
    x ~ dnPhyloPIP(tree=tree, Q=q_matrix, insertionRate=insertion_rate, deletionRate=deletion_rate, type="DNA")
    x.clamp(data)

    # Calculate the probability of the alignment
    x.lnProbability()

    # Sample the alignments of the sequences along with the rates
    moves = VectorMoves()
    moves.append( mvScale(insertion_rate, weight=1) )
    moves.append( mvScale(deletion_rate, weight=1) )
    moves.append( mvTKF91Alignment(x, weight=5) )

## references
- citation: Bouchard-Côté A, Jordan MI (2013). Evolutionary inference via the Poisson Indel Process. Proceedings of the National Academy of Sciences, 110(4):1160--1166.
  doi: 10.1073/pnas.1220450110
