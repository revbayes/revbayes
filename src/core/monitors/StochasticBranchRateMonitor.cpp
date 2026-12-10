#include "DagNodeTypeUtilities.h"
#include "StochasticBranchRateMonitor.h"

#include <cmath>
#include <cstddef>
#include <ostream>
#include <vector>

#include "GeneralizedLineageHeterogeneousBirthDeathSamplingProcess.h"
#include "StochasticNode.h"
#include "StateDependentSpeciationExtinctionProcess.h"
#include "Cloneable.h"
#include "Tree.h"
#include "TypedDistribution.h"

namespace RevBayesCore { class DagNode; }

using namespace RevBayesCore;


/* Constructor for state dependent birth death process */
StochasticBranchRateMonitor::StochasticBranchRateMonitor(StochasticNode<Tree>* ch, std::uint64_t g, const std::string &fname, const std::string &del) : VariableMonitor(ch, g, fname, del, false, false, false),
    cdbdp( ch )
{
    // the cdbdp is both the tree and character evolution model
    addVariable( cdbdp );
}



/**
 * Copy constructor.
 */
StochasticBranchRateMonitor::StochasticBranchRateMonitor( const StochasticBranchRateMonitor &m) : VariableMonitor( m ),
    cdbdp( m.cdbdp )
{
    
}


/**
 * Destructor.
 */
StochasticBranchRateMonitor::~StochasticBranchRateMonitor()
{
    
}


/**
 * The clone function is a convenience function to create proper copies of inherited objected.
 * E.g. a.clone() will create a clone of the correct type even if 'a' is of derived type 'B'.
 *
 * \return A new copy of myself
 */
StochasticBranchRateMonitor* StochasticBranchRateMonitor::clone(void) const
{
    
    return new StochasticBranchRateMonitor(*this);
}


/**
 * Monitor value at given generation.
 *
 * \param[in]   gen    The current generation.
 */
void StochasticBranchRateMonitor::monitorVariables(std::uint64_t gen)
{
    auto& separator = to<SeparatorFormat>(format)->separator;
    
	std::vector<double> speciation;
	std::vector<double> extinction;
	std::vector<double> sampling;
	std::vector<double> destructive_sampling;
    std::vector<std::int64_t>   n_shifts;

    size_t num_nodes = cdbdp->getValue().getNumberOfNodes();
    std::vector<std::string> character_histories( num_nodes );

    StateDependentSpeciationExtinctionProcess *sse = dynamic_cast<StateDependentSpeciationExtinctionProcess*>( &cdbdp->getDistribution() );
    if ( sse != NULL )
    {
        // draw stochastic character map
        sse->drawStochasticCharacterMap( character_histories );
        speciation = sse->getAverageSpeciationRatePerBranch();
        extinction = sse->getAverageExtinctionRatePerBranch();
        n_shifts   = sse->getNumberOfShiftEventsPerBranch();
    }
    else
    {
    	GeneralizedLineageHeterogeneousBirthDeathSamplingProcess *glhbdsp = dynamic_cast<GeneralizedLineageHeterogeneousBirthDeathSamplingProcess*>( &cdbdp->getDistribution() );
    	if ( glhbdsp != NULL )
    	{
    		glhbdsp->drawStochasticCharacterMap(character_histories, speciation, extinction, sampling, destructive_sampling, n_shifts);
    	}

    }
    
    for (const auto* rates : {&speciation, &extinction})
    {
        for (double rate : *rates)
        {
            out_stream << separator;
            if (sse == nullptr && std::isnan(rate))
                out_stream << "NA";
            else
                out_stream << rate;
        }
    }
    for (auto count : n_shifts)
        out_stream << separator << count;

}


/**
 * Print header for monitored values
 */
void StochasticBranchRateMonitor::printFileHeader()
{
    auto& separator = to<SeparatorFormat>(format)->separator;
    
    const Tree& tree = cdbdp->getValue();
    const auto* glhbdsp = dynamic_cast<const GeneralizedLineageHeterogeneousBirthDeathSamplingProcess*>(&cdbdp->getDistribution());
    if (!glhbdsp)
    {
        // Preserve the CDBDP monitor's initial character-history draw.
        auto& sse = cast_to_derived<StateDependentSpeciationExtinctionProcess&>(cdbdp->getDistribution());
        std::vector<std::string> histories(tree.getNumberOfNodes());
        sse.drawStochasticCharacterMap(histories);
    }

    for (const char* label : {"avg_lambda", "avg_mu", "num_shifts"})
        for (size_t index = 0; index < tree.getNumberOfNodes(); ++index)
            if (!glhbdsp || index != tree.getRoot().getIndex())
                out_stream << separator << label << "[" << index + 1 << "]";

}


void StochasticBranchRateMonitor::swapNode(DagNode *oldN, DagNode* newN)
{
    
    if ( oldN == cdbdp )
    {
        replaceNodeReference(cdbdp, newN);
    }
    
    VariableMonitor::swapNode( oldN, newN );
    
}


