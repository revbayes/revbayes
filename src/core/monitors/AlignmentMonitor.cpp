#include "AlignmentMonitor.h"

#include <algorithm>
#include <cstddef>
#include <ostream>

#include "DagNodeTypeUtilities.h"
#include "DiscreteCharacterState.h"
#include "Monitor.h"

using namespace RevBayesCore;


/**
 * Constructor.
 *
 * @param a         The variable whose value, an alignment, is written.
 * @param g         The number of iterations between samples.
 * @param fname     The name of the file.
 * @param del       The separator between the columns of the file.
 */
AlignmentMonitor::AlignmentMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del) :
    VariableMonitor(a, g, fname, del, false, false, false),
    alignment( a )
{

    addVariable( alignment );
}


/**
 * Create an independent clone of the monitor.
 */
AlignmentMonitor* AlignmentMonitor::clone(void) const
{

    return new AlignmentMonitor(*this);
}


/**
 * Write the row of every taxon in the alignment as it is at this iteration.
 *
 * @param gen   The iteration.
 */
void AlignmentMonitor::monitorVariables(std::uint64_t gen)
{

    auto& separator = to<SeparatorFormat>(format)->separator;

    const AbstractHomologousDiscreteCharacterData& data = alignment->getValue();

    // states that are numbers can have more than one digit
    const bool with_spaces = ( data.getDataType() == "NaturalNumbers" );

    for (size_t r=0; r<data.getNumberOfTaxa(); r++)
    {
        out_stream << separator;

        bool first = true;
        for (size_t c=0; c<data.getNumberOfCharacters(); c++)
        {
            if ( data.isCharacterExcluded(c) == true )
            {
                continue;
            }

            // a character with more than one possible state is written as "(0 1)";
            // the space would not do here
            std::string s = data.getCharacter(r, c).getStringValue();
            std::replace(s.begin(), s.end(), ' ', ',');

            if ( with_spaces == true && first == false )
            {
                out_stream << ' ';
            }
            out_stream << s;
            first = false;
        }
    }
}


/** Write the names of the taxa, in the order of the rows of the alignment. */
void AlignmentMonitor::printFileHeader(void)
{

    auto& separator = to<SeparatorFormat>(format)->separator;

    const AbstractHomologousDiscreteCharacterData& data = alignment->getValue();
    for (size_t r=0; r<data.getNumberOfTaxa(); r++)
    {
        out_stream << separator << data.getTaxonNameWithIndex(r);
    }
}


/**
 * Replace the alignment variable with another node.
 */
void AlignmentMonitor::swapNode(DagNode* oldN, DagNode* newN)
{

    if ( oldN == alignment )
    {
        replaceNodeReference(alignment, newN);
    }

    Monitor::swapNode( oldN, newN );
}
