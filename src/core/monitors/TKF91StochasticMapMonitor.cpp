#include "TKF91StochasticMapMonitor.h"

#include <cstddef>
#include <ostream>
#include <vector>

#include "DagNodeTypeUtilities.h"
#include "Monitor.h"
#include "AbstractPhyloIndelProcess.h"
#include "RbException.h"
#include "RbSettings.h"
#include "StochasticNode.h"

using namespace RevBayesCore;


/**
 * Constructor.
 *
 * @param a         The variable whose histories are written; its distribution must be the TKF91 model.
 * @param g         The number of iterations between samples.
 * @param fname     The name of the file.
 * @param del       The separator between the columns of the file.
 */
TKF91StochasticMapMonitor::TKF91StochasticMapMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del) :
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
TKF91StochasticMapMonitor* TKF91StochasticMapMonitor::clone(void) const
{

    return new TKF91StochasticMapMonitor(*this);
}


/** The distribution of the variable, which must be the TKF91 model. */
AbstractPhyloIndelProcess& TKF91StochasticMapMonitor::getDistribution(void) const
{

    StochasticNode<AbstractHomologousDiscreteCharacterData>* node = dynamic_cast< StochasticNode<AbstractHomologousDiscreteCharacterData>* >( alignment );
    AbstractPhyloIndelProcess* distribution = ( node != NULL ) ? dynamic_cast<AbstractPhyloIndelProcess*>( &node->getDistribution() ) : NULL;
    if ( distribution == NULL )
    {
        throw RbException("The monitor of histories of an alignment needs a variable with the distribution dnPhyloTKF91 or dnPhyloPIP.");
    }

    return *distribution;
}


/**
 * Draw a history of the alignment as it is at this iteration and write it:
 * one line for each link at the start and one for each event.
 *
 * @param gen   The iteration.
 */
void TKF91StochasticMapMonitor::monitor(std::uint64_t gen)
{

    if ( enabled == false || gen % printgen != 0 )
    {
        return;
    }

    auto& separator = to<SeparatorFormat>(format)->separator;

    AbstractPhyloIndelProcess& distribution = getDistribution();

    std::vector<AbstractPhyloIndelProcess::MappedEvent> rows;
    distribution.drawStochasticMap(rows);
    const std::vector<std::string> labels = distribution.getStateLabels();

    out_stream.seekg(0, std::ios::end);

    const std::streamsize previous_precision = out_stream.precision();
    const std::ios_base::fmtflags previous_flags = out_stream.flags();
    out_stream.precision(RbSettings::userSettings().getOutputPrecision());

    static const char* const names[4] = { "start", "insertion", "deletion", "substitution" };

    for (size_t i=0; i<rows.size(); i++)
    {
        const AbstractPhyloIndelProcess::MappedEvent& row = rows[i];
        const bool placed = ( row.kind == AbstractPhyloIndelProcess::MappedEvent::START || row.kind == AbstractPhyloIndelProcess::MappedEvent::INSERTION );

        out_stream << gen << separator << (row.node + 1) << separator;
        if ( row.time < 0.0 )
        {
            out_stream << "NA";
        }
        else
        {
            out_stream << row.time;
        }
        out_stream << separator << names[row.kind] << separator << (row.link + 1) << separator;
        if ( placed == true && row.after >= -1 )
        {
            out_stream << (row.after + 1);
        }
        else
        {
            out_stream << "NA";
        }
        out_stream << separator;
        if ( row.column >= 0 )
        {
            out_stream << (row.column + 1);
        }
        else
        {
            out_stream << "NA";
        }
        out_stream << separator << ( row.from >= 0 && (size_t)row.from < labels.size() ? labels[(size_t)row.from] : "NA" );
        out_stream << separator << ( row.to >= 0 && (size_t)row.to < labels.size() ? labels[(size_t)row.to] : "NA" );
        out_stream << "\n";
    }

    if ( rows.empty() )
    {
        out_stream << gen << separator << "NA" << separator << "NA" << separator << "none";
        for (int i=0; i<5; i++)
        {
            out_stream << separator << "NA";
        }
        out_stream << "\n";
    }

    out_stream.setf(previous_flags);
    out_stream.precision(previous_precision);
    out_stream.flush();
}


/** Write the names of the columns that follow the iteration. */
void TKF91StochasticMapMonitor::printFileHeader(void)
{

    auto& separator = to<SeparatorFormat>(format)->separator;

    out_stream << separator << "Node" << separator << "Time" << separator << "Event" << separator << "Link"
               << separator << "After" << separator << "Column" << separator << "From" << separator << "To";
}


/**
 * Replace the alignment variable with another node.
 */
void TKF91StochasticMapMonitor::swapNode(DagNode* oldN, DagNode* newN)
{

    if ( oldN == alignment )
    {
        replaceNodeReference(alignment, newN);
    }

    Monitor::swapNode( oldN, newN );
}
