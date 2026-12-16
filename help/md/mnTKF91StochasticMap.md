## name
mnTKF91StochasticMap
## title
Monitor that writes histories of insertions, deletions and substitutions under the TKF91 model or the Poisson Indel Process to a file
## description
Draws a history of an alignment that has a `dnPhyloTKF91` or `dnPhyloPIP`
distribution, once
every `printgen` iterations, and writes it to a file: the residues at the
common ancestor, and the insertions, deletions and substitutions on the
branches of the tree.
## details
A history says how the sequences of the alignment came about. It starts with
a sequence at the most recent common ancestor of the taxa that have a
sequence, and has the events on each branch below that node, with their
times. Many histories give the same alignment. At each sample the monitor
draws one of them, with the probability it has under the model given
the alignment and the values of the tree and the other parameters at that
iteration (stochastic mapping). Over the samples of an analysis the histories
are draws from the posterior distribution of histories, so the mean of a
number computed from each history, for example the number of insertions on a
branch, estimates its posterior mean.

The residues are called links here, as in the TKF91 model. A link is one
residue from its insertion to its deletion; a substitution changes its
state. The links of a sample are numbered from 1. The numbers of one sample
have nothing to do with those of another.

The file has many lines for each sample: one for each link at the start, in
the order of the sequence there, and one for each event. Its columns,
separated by `separator`, are

    Iteration   the iteration
    Node        the index of the node below the branch of the event, as in
                the tree written by mnFile ("index="); in a "start" line, the
                index of the node at which the history starts
    Time        the distance of the event from the upper end of its branch,
                in the units of the branch lengths of the tree
    Event       start, insertion, deletion or substitution
    Link        the number of the link
    After       in a "start" or "insertion" line: the link directly to the
                left of the link, or 0 if the link is the first one; NA
                under the Poisson Indel Process, in which the residues
                of a sequence have no order
    Column      the column of the link in the alignment of the history (see
                below); NA for a link that is at no tip
    From        the state before a substitution or a deletion
    To          the state after a substitution or an insertion, and the state
                of a link at the start

with NA where a column does not apply. A sample that has no link and no event
has one line, with the event `none`.

The sequence at any node follows from the lines of a sample: take the links
of the "start" lines, go down the tree, and on each branch apply the events
in the order of their times. At a tip this gives the sequence of the taxon.

The columns are those of the alignment that the history gives. Two residues
are in one column only if they are the same link, that is, if they are
homologous. This alignment can have more columns than the alignment of the
same iteration that mnAlignment writes. In that alignment a column can hold
a link that is deleted on a branch together with a link that is inserted to
its right on the same branch and is there at the lower end, in its place
(the term N of Lunter et al. 2003; the probability of the alignment has both
this case and the case of one link that changes its state). The two links
are not homologous. In the history each has a column of its own: the column
of the deleted link, in which the taxa below that branch have a gap, and
directly to its right the column of the inserted link. The columns are
numbered from 1 in this order.

A history has events that the alignment does not show: a link that is
inserted and deleted on the same branch, a link that is present at interior
nodes only, and substitutions that are followed by others. Their numbers are
those the model expects given the alignment.

Under the Poisson Indel Process (`dnPhyloPIP`) every column of the alignment
is one link, so the columns of a history are those of the alignment, numbered
from 1 without the columns in which no taxon has a residue. The "start" lines
are in the order of the numbers of the links.

The direction of time on a branch is that of the tree as RevBayes holds it,
from its root to its tips. Both models are the same in both directions of
time, so for a tree without a root (for example from
`dnUniformTopologyBranchLength`) the node at which the history starts is a
matter of how the tree is held and not of the data, and an insertion on a
branch above which the root could as well be is, seen from the other side, a
deletion. The branches that lead only to taxa without the sequence have no
events.

With `siteRates`, the substitutions of a link use the rate of one category,
drawn with the probability the category has given the alignment.

The histories are drawn with the random number generator of the analysis, so
an analysis with this monitor takes a different course from the same analysis
without it.

For example, a sample in which the common ancestor (node 5) has the sequence
AC, a G is inserted between the two links on the branch to node 1, and the A
changes to T on the branch to node 2:

    Iteration	Node	Time	Event	Link	After	Column	From	To
    10	5	NA	start	1	0	1	NA	A
    10	5	NA	start	2	1	3	NA	C
    10	1	0.0412	insertion	3	1	2	NA	G
    10	2	0.1307	substitution	1	NA	1	A	T

## authors
## see_also
dnPhyloTKF91
dnPhyloPIP
mvTKF91Alignment
mnAlignment
mnFile
mnStochasticCharacterMap
mnCTMCStochasticMap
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
    moves.append( mvBranchLengthScale(tree, weight=5) )
    moves.append( mvTKF91Alignment(x, weight=5) )

    # Write a history every 10 iterations, and the tree and the alignment it belongs to
    monitors = VectorMonitors()
    monitors.append( mnTKF91StochasticMap(x, filename="histories.tsv", printgen=10) )
    monitors.append( mnFile(tree, filename="trees.trees", printgen=10) )
    monitors.append( mnAlignment(x, filename="alignments.txt", printgen=10) )

    mymcmc = mcmc(model(tree), monitors, moves)
    mymcmc.run(generations=200)

## references
- citation: Thorne JL, Kishino H, Felsenstein J (1991). An evolutionary model for maximum likelihood alignment of DNA sequences. Journal of Molecular Evolution, 33(2):114--124.
  doi: 10.1007/BF02193625
- citation: Lunter GA, Miklós I, Song YS, Hein J (2003). An efficient algorithm for statistical multiple alignment on arbitrary phylogenetic trees. Journal of Computational Biology, 10(6):869--889.
  doi: 10.1089/106652703322756122
- citation: Nielsen R (2002). Mapping mutations on phylogenies. Systematic Biology, 51(5):729--739.
  doi: 10.1080/10635150290102393
- citation: Bouchard-Côté A, Jordan MI (2013). Evolutionary inference via the Poisson Indel Process. Proceedings of the National Academy of Sciences, 110(4):1160--1166.
  doi: 10.1073/pnas.1220450110
