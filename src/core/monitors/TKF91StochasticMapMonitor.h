#ifndef TKF91StochasticMapMonitor_H
#define TKF91StochasticMapMonitor_H

#include <cstdint>
#include <string>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "TypedDagNode.h"
#include "VariableMonitor.h"

namespace RevBayesCore {

    class DagNode;
    class AbstractPhyloIndelProcess;

    /**
     * @brief Monitor that writes histories of an alignment under the TKF91 model to a file.
     *
     * At each sample the monitor draws one history of the alignment, given
     * the alignment and the current values of the tree and the parameters:
     * the insertions, deletions and substitutions on the branches of the tree
     * (see PhyloTKF91::drawStochasticMap and TKF91StochasticMapper). Over the
     * samples of an analysis the histories are draws from the posterior
     * distribution of the history.
     *
     * The file has one line for each link at the start of the history and
     * one for each event, so a sample has many lines, each with the
     * iteration first. The columns are
     *
     *     Iteration   the iteration
     *     Node        the index of the node below the branch of the event, as in a tree file; for "start", of the node at which the history starts
     *     Time        the distance of the event from the upper end of the branch, in units of branch length
     *     Event       start, insertion, deletion or substitution
     *     Link        the number of the link (the residue), from 1 within a sample
     *     After       for start and insertion: the link to the left of the link, 0 if it is the first
     *     Column      the column of the link in the alignment of the history, in which each link at a tip has a column of its own; NA for a link that is at no tip
     *     From        the state before a substitution or a deletion
     *     To          the state after a substitution or an insertion, and of a link at the start
     *
     * with NA where a column does not apply. A sample without links and
     * events has one line with the event "none".
     *
     * The histories are drawn with the random number generator of the
     * analysis.
     */
    class TKF91StochasticMapMonitor : public VariableMonitor {

    public:
                                                TKF91StochasticMapMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del); //!< Constructor: the alignment, the number of generations between samples, the file name and the separator

        TKF91StochasticMapMonitor*              clone(void) const override;                             //!< Clone the object

        void                                    monitor(std::uint64_t gen) override;                    //!< Draw a history and write its lines
        void                                    printFileHeader(void) override;                         //!< Write the names of the columns
        void                                    swapNode(DagNode* oldN, DagNode* newN) override;        //!< Swap the variable

    private:

        AbstractPhyloIndelProcess&                             getDistribution(void) const;                            //!< The distribution of the variable

        TypedDagNode<AbstractHomologousDiscreteCharacterData>*  alignment;                              //!< The variable whose history is written
    };

}

#endif
