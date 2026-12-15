#ifndef CTMCStochasticMapMonitor_H
#define CTMCStochasticMapMonitor_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "AbstractPhyloCTMCSiteHomogeneous.h"
#include "DagNodeTypeUtilities.h"
#include "Monitor.h"
#include "RbException.h"
#include "RbSettings.h"
#include "StochasticNode.h"
#include "TypedDagNode.h"
#include "VariableMonitor.h"

namespace RevBayesCore {

    class DagNode;

    /**
     * @brief Monitor that writes histories of all sites of an alignment under a substitution model to a file.
     *
     * At each sample the monitor draws one history of the alignment, given
     * the alignment and the current values of the tree and the parameters:
     * the state of each site at the root and the substitutions on the
     * branches of the tree (see AbstractPhyloCTMCSiteHomogeneous::drawStochasticMap).
     * The states at the nodes are drawn once for all sites, and every branch
     * of the tree gets a history, also the branches at a root with three
     * children (an unrooted tree). Over the samples of an analysis the
     * histories are draws from the posterior distribution of the history.
     *
     * The file has the columns of the file of TKF91StochasticMapMonitor, so
     * that one reader serves both: one line for each site at the start of
     * the history, and then one for each substitution, branch by branch and
     * on a branch in the order of their times, each with the iteration
     * first. The columns are
     *
     *     Iteration   the iteration
     *     Node        the index of the node below the branch of the substitution, as in a tree file; for "start", of the root
     *     Time        the distance of the substitution from the upper end of the branch, in units of branch length
     *     Event       start or substitution
     *     Link        the number of the site, from 1 over the included characters
     *     After       for start: the site to the left of the site, 0 for the first site
     *     Column      the number of the site again (under the TKF91 model a link and its column differ)
     *     From        the state before a substitution
     *     To          the state after a substitution, and of a site at the start
     *
     * with NA where a column does not apply.
     *
     * The histories are drawn with the random number generator of the
     * analysis.
     */
    template<class characterType>
    class CTMCStochasticMapMonitor : public VariableMonitor {

    public:
                                                CTMCStochasticMapMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del);    //!< Constructor

        CTMCStochasticMapMonitor*               clone(void) const override;                             //!< Clone the object

        void                                    monitor(std::uint64_t gen) override;                    //!< Draw a history and write its lines
        void                                    printFileHeader(void) override;                         //!< Write the names of the columns
        void                                    swapNode(DagNode* oldN, DagNode* newN) override;        //!< Swap the variable

    private:

        AbstractPhyloCTMCSiteHomogeneous<characterType>&        getDistribution(void) const;            //!< The distribution of the variable

        TypedDagNode<AbstractHomologousDiscreteCharacterData>*  alignment;                              //!< The variable whose history is written
    };

}


/**
 * Constructor.
 *
 * @param a         The variable whose histories are written; its distribution must be a substitution model on a tree (dnPhyloCTMC).
 * @param g         The number of iterations between samples.
 * @param fname     The name of the file.
 * @param del       The separator between the columns of the file.
 */
template<class characterType>
RevBayesCore::CTMCStochasticMapMonitor<characterType>::CTMCStochasticMapMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del) :
    VariableMonitor(a, g, fname, del, false, false, false),
    alignment( a )
{

    addVariable( alignment );

    // fail now, and not at the first sample, if the variable is of another kind
    getDistribution();
}


/**
 * Create an independent clone of the monitor.
 */
template<class characterType>
RevBayesCore::CTMCStochasticMapMonitor<characterType>* RevBayesCore::CTMCStochasticMapMonitor<characterType>::clone(void) const
{

    return new CTMCStochasticMapMonitor<characterType>(*this);
}


/** The distribution of the variable, which must be a substitution model on a tree. */
template<class characterType>
RevBayesCore::AbstractPhyloCTMCSiteHomogeneous<characterType>& RevBayesCore::CTMCStochasticMapMonitor<characterType>::getDistribution(void) const
{

    StochasticNode<AbstractHomologousDiscreteCharacterData>* node = dynamic_cast< StochasticNode<AbstractHomologousDiscreteCharacterData>* >( alignment );
    AbstractPhyloCTMCSiteHomogeneous<characterType>* distribution = ( node != NULL ) ? dynamic_cast< AbstractPhyloCTMCSiteHomogeneous<characterType>* >( &node->getDistribution() ) : NULL;
    if ( distribution == NULL )
    {
        throw RbException("The monitor of stochastic maps of all sites needs a variable with the distribution dnPhyloCTMC. For a variable with the distribution dnPhyloTKF91, use mnTKF91StochasticMap.");
    }

    return *distribution;
}


/**
 * Draw a history of the alignment at this iteration and write it: one line
 * for each site at the start and one for each substitution.
 *
 * @param gen   The iteration.
 */
template<class characterType>
void RevBayesCore::CTMCStochasticMapMonitor<characterType>::monitor(std::uint64_t gen)
{

    if ( enabled == false || gen % printgen != 0 )
    {
        return;
    }

    auto& separator = to<SeparatorFormat>(format)->separator;

    AbstractPhyloCTMCSiteHomogeneous<characterType>& distribution = getDistribution();

    std::vector<size_t> root_states;
    std::vector<CTMCMappedSubstitution> substitutions;
    distribution.drawStochasticMap(root_states, substitutions);

    // branch by branch, and on a branch in the order of the times (as in the file of the TKF91 histories)
    std::stable_sort(substitutions.begin(), substitutions.end(), [](const CTMCMappedSubstitution& a, const CTMCMappedSubstitution& b)
    {
        return a.node != b.node ? a.node < b.node : a.time < b.time;
    });

    // a state without a label is written by its index
    const std::vector<std::string> labels = distribution.getStateLabels();
    auto write_state = [&](size_t state)
    {
        if ( state < labels.size() )
        {
            out_stream << labels[state];
        }
        else
        {
            out_stream << state;
        }
    };

    const size_t root = distribution.getTree()->getValue().getRoot().getIndex();

    out_stream.seekg(0, std::ios::end);

    const std::streamsize previous_precision = out_stream.precision();
    const std::ios_base::fmtflags previous_flags = out_stream.flags();
    out_stream.precision(RbSettings::userSettings().getOutputPrecision());

    for (size_t site=0; site<root_states.size(); site++)
    {
        out_stream << gen << separator << (root + 1) << separator << "NA" << separator << "start" << separator << (site + 1)
                   << separator << site << separator << (site + 1) << separator << "NA" << separator;
        write_state( root_states[site] );
        out_stream << "\n";
    }

    for (size_t i=0; i<substitutions.size(); i++)
    {
        const CTMCMappedSubstitution& s = substitutions[i];

        out_stream << gen << separator << (s.node + 1) << separator << s.time << separator << "substitution" << separator << (s.site + 1)
                   << separator << "NA" << separator << (s.site + 1) << separator;
        write_state( s.from );
        out_stream << separator;
        write_state( s.to );
        out_stream << "\n";
    }

    out_stream.setf(previous_flags);
    out_stream.precision(previous_precision);
    out_stream.flush();
}


/** Write the names of the columns that follow the iteration. */
template<class characterType>
void RevBayesCore::CTMCStochasticMapMonitor<characterType>::printFileHeader(void)
{

    auto& separator = to<SeparatorFormat>(format)->separator;

    out_stream << separator << "Node" << separator << "Time" << separator << "Event" << separator << "Link"
               << separator << "After" << separator << "Column" << separator << "From" << separator << "To";
}


/**
 * Replace the alignment variable with another node.
 */
template<class characterType>
void RevBayesCore::CTMCStochasticMapMonitor<characterType>::swapNode(DagNode* oldN, DagNode* newN)
{

    if ( oldN == alignment )
    {
        replaceNodeReference(alignment, newN);
    }

    Monitor::swapNode( oldN, newN );
}

#endif
