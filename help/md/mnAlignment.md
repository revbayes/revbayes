## name
mnAlignment
## title
Monitor that writes the alignments sampled by an analysis to a file
## description
Saves the alignment that is the value of a character data variable to a file,
once every `printgen` iterations.
## details
An alignment is sampled when a move changes it during the analysis, as
`mvTKF91Alignment` does for a variable with a `dnPhyloTKF91` or `dnPhyloPIP`
distribution.
`mnModel` does not write alignments, so this monitor is needed to keep them.

The file has one line for each sample, with its columns separated by
`separator`. The first column is the iteration, and each further column is the
row of one taxon in the alignment. The first line of the file has the names of
the taxa. Alignments from different samples can have different numbers of
characters.

A row is written character by character: a gap as `-`, a missing character as
`?`, and a state by its symbol. A character with more than one possible state
is written as its ambiguity code or, for data types without such codes, as its
states in parentheses with commas between them. For the data type
`NaturalNumbers`, in which a state can have more than one digit, the characters
of a row are separated by spaces. Excluded characters are left out.

For example, three samples of a DNA alignment of the taxa A, B and C:

    Iteration	A	B	C
    0	ACG-T	AC--T	A-GGT
    10	ACG-T	AC--T	AG-GT
    20	ACGT	AC-T	AGGT

## authors
## see_also
dnPhyloTKF91
dnPhyloPIP
mvTKF91Alignment
mnTKF91StochasticMap
mnModel
mnFile
## example
    # A tree with four taxa
    taxa <- v(taxon("A"), taxon("B"), taxon("C"), taxon("D"))
    tree ~ dnUniformTopologyBranchLength( taxa, branchLengthDistribution=dnExponential(10.0) )

    # An alignment under the TKF91 model, here drawn from the model and then treated as data
    deletion_rate ~ dnExponential(1.0)
    q_matrix <- fnJC(4)
    x ~ dnPhyloTKF91(tree=tree, Q=q_matrix, insertionRate=deletion_rate * 0.95, deletionRate=deletion_rate, type="DNA")
    x.clamp(x)

    moves = VectorMoves()
    moves.append( mvScale(deletion_rate, weight=1) )
    moves.append( mvTKF91Alignment(x, weight=5) )

    # Write the alignment every 10 iterations
    monitors = VectorMonitors()
    monitors.append( mnAlignment(x, filename="alignments.txt", printgen=10) )
    monitors.append( mnModel(filename="parameters.log", printgen=10) )

    mymcmc = mcmc(model(tree), monitors, moves)
    mymcmc.run(generations=200)

## references
