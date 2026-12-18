## name
mvTKF91Alignment
## title
Move that proposes a new alignment of the sequences of a variable with the TKF91 model or the Poisson Indel Process
## description
Changes the alignment of a variable with a `dnPhyloTKF91` or `dnPhyloPIP`
distribution, and leaves its sequences as they are.
## details
Under the TKF91 model and the Poisson Indel Process the sequences are the
observations and their alignment is a random variable. A variable with a
`dnPhyloTKF91` or `dnPhyloPIP` distribution is clamped
to one alignment of the sequences, and stays at that alignment unless a move
changes it. With `mvTKF91Alignment` an MCMC analysis samples the alignments of
the sequences along with the other parameters of the model. Each alignment
variable needs its own move.

The move uses the proposal of Lunter et al. (2005):

1. A window of adjacent columns of the alignment is chosen. The window starts
   with one column, and one more column is added with probability `extension`,
   again and again, as long as there are columns left. The position of the
   window is uniform.
2. The gaps are taken out of the window, which leaves each sequence with its
   residues of the window.
3. The residues are aligned again along the tree, from the tips to the root.
   At each node the alignments of its two descendants are aligned with each
   other, and the way they are aligned is drawn at random, with probabilities
   that favor putting residues in the same column when the substitution model
   makes them likely to be related.
4. The new columns take the place of the window.

The number of columns of the alignment can change. The residues of each
sequence, and their order, never do.

A larger value of `extension` gives larger windows, and so larger changes that
are accepted less often. With `tune=TRUE` the value is adjusted during burnin
so that the fraction of accepted proposals approaches `tuneTarget`. With a
value of exactly 1 the window is always the whole alignment.

The move is the same for the two models. Under the Poisson Indel Process the
residues of different sequences that are in different columns have no order,
and the alignments that differ only in the order of such columns are sampled
with the same probability.

The move refuses an alignment that has excluded characters.
## authors
## see_also
dnPhyloTKF91
dnPhyloPIP
mnAlignment
mnTKF91StochasticMap
## example
    # A tree with four taxa
    taxa <- v(taxon("A"), taxon("B"), taxon("C"), taxon("D"))
    tree ~ dnUniformTopologyBranchLength( taxa, branchLengthDistribution=dnExponential(10.0) )

    # The rates of deletion and insertion, and the substitution model
    deletion_rate ~ dnExponential(1.0)
    indel_ratio ~ dnBeta(19.0, 1.0)
    insertion_rate := deletion_rate * indel_ratio
    q_matrix <- fnJC(4)

    # An alignment, here drawn from the model and then treated as data
    x ~ dnPhyloTKF91(tree=tree, Q=q_matrix, insertionRate=insertion_rate, deletionRate=deletion_rate, type="DNA")
    x.clamp(x)

    moves = VectorMoves()
    moves.append( mvScale(deletion_rate, weight=1) )
    moves.append( mvBetaProbability(indel_ratio, weight=1) )

    # Sample the alignments of the sequences
    moves.append( mvTKF91Alignment(x, extension=0.5, weight=5) )

    monitors = VectorMonitors()
    monitors.append( mnAlignment(x, filename="alignments.txt", printgen=10) )

    mymcmc = mcmc(model(tree), monitors, moves)
    mymcmc.run(generations=200)

## references
- citation: Lunter G, Miklós I, Drummond A, Jensen JL, Hein J (2005). Bayesian coestimation of phylogeny and sequence alignment. BMC Bioinformatics, 6:83.
  doi: 10.1186/1471-2105-6-83
