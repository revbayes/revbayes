## name
mnCTMCStochasticMap
## title
Monitor that writes histories of substitutions at all sites of an alignment to a file
## description
Draws a history of an alignment that has a `dnPhyloCTMC` distribution, once
every `printgen` iterations, and writes it to a file: the state of each site
at the root of the tree, and the substitutions on the branches of the tree.
## details
A history says how the characters of the alignment came about. It has the
state of each site at the root of the tree and the substitutions of the site
on each branch, with their times. Many histories give the same alignment. At
each sample the monitor draws one of them, with the probability it has under
the substitution model given the alignment and the values of the tree and the
other parameters at that iteration (stochastic mapping). Over the samples of
an analysis the histories are draws from the posterior distribution of
histories, so the mean of a number computed from each history, for example
the number of substitutions on a branch, estimates its posterior mean.

The monitor differs from `mnStochasticCharacterMap` in three ways. It maps
all sites and writes them to one file, where `mnStochasticCharacterMap` maps
the one site given by `index`. It draws the states at the nodes once for a
sample, for all sites. And it maps every branch of the tree, also the
branches at a root with three children (an unrooted tree, for example from
`dnUniformTopologyBranchLength`).

The file has the columns of the file of `mnTKF91StochasticMap`, so that a
program that reads one reads the other. It has many lines for each sample:
one for each site at the start of the history, in the order of the sites,
and then one for each substitution, branch by branch and on a branch in the
order of their times. Its columns, separated by `separator`, are

    Iteration   the iteration
    Node        the index of the node below the branch of the substitution,
                as in the tree written by mnFile ("index="); in a "start"
                line, the index of the root
    Time        the distance of the substitution from the upper end of its
                branch, in the units of the branch lengths of the tree
    Event       start or substitution
    Link        the number of the site, from 1, counted over the characters
                that are not excluded
    After       in a "start" line: the site directly to the left of the
                site, or 0 if the site is the first one
    Column      the number of the site again (under the TKF91 model the
                two numbers differ)
    From        the state before a substitution
    To          the state after a substitution, and the state of a site at
                the start

with NA where a column does not apply.

The states at any node follow from the lines of a sample: take the states of
the "start" lines, go down the tree, and on each branch apply the
substitutions of each site in the order of their times. At a tip this gives
the states of the taxon. Where a taxon has an ambiguity code, a gap or a
missing character, the history has one of the states that the character
allows, drawn with the probability the state has given the data.

A history has substitutions that the alignment does not show: substitutions
that are followed by others at the same site.

The direction of time on a branch is that of the tree as RevBayes holds it,
from its root to its tips. For a tree without a root the node at which the
history starts is a matter of how the tree is held and not of the data.

With rates that vary over the sites (`siteRates`) or a mixture of rate
matrices over the sites, the substitutions of a site use the rate or the
matrix of one category, drawn with the probability the category has given
the data at the site.

With a proportion of invariable sites (`pInv`), each site at which every
taxon can have the same state is first drawn to be one of the invariable
sites or not, with the probability this has given the data at the site. A
site that is drawn to be invariable has one state in the whole tree and no
substitutions. The substitutions of the other sites use the rates of the
model divided by 1 - `pInv`, as the likelihood does.

The histories are drawn with the random number generator of the analysis, so
an analysis with this monitor takes a different course from the same analysis
without it.

For example, a sample in which the root (node 5) has the states A and C at
the two sites of the alignment, and the A changes to T on the branch to
node 2:

    Iteration	Node	Time	Event	Link	After	Column	From	To
    10	5	NA	start	1	0	1	NA	A
    10	5	NA	start	2	1	2	NA	C
    10	2	0.1307	substitution	1	NA	1	A	T

## authors
## see_also
dnPhyloCTMC
mnStochasticCharacterMap
mnTKF91StochasticMap
mnJointConditionalAncestralState
mnFile
## example
    # A tree with four taxa
    taxa <- v(taxon("A"), taxon("B"), taxon("C"), taxon("D"))
    tree ~ dnUniformTopologyBranchLength( taxa, branchLengthDistribution=dnExponential(10.0) )

    # An alignment under the Jukes-Cantor model, here drawn from the model and then treated as data
    q_matrix <- fnJC(4)
    x ~ dnPhyloCTMC(tree=tree, Q=q_matrix, nSites=20, type="DNA")
    x.clamp(x)

    moves = VectorMoves()
    moves.append( mvNNI(tree, weight=2) )
    moves.append( mvBranchLengthScale(tree, weight=5) )

    # Write a history every 10 iterations, and the tree it belongs to
    monitors = VectorMonitors()
    monitors.append( mnCTMCStochasticMap(x, filename="histories.tsv", printgen=10) )
    monitors.append( mnFile(tree, filename="trees.trees", printgen=10) )

    mymcmc = mcmc(model(tree), monitors, moves)
    mymcmc.run(generations=200)

## references
- citation: Nielsen R (2002). Mapping mutations on phylogenies. Systematic Biology, 51(5):729--739.
  doi: 10.1080/10635150290102393
- citation: Huelsenbeck JP, Nielsen R, Bollback JP (2003). Stochastic mapping of morphological characters. Systematic Biology, 52(2):131--158.
  doi: 10.1080/10635150390192780
