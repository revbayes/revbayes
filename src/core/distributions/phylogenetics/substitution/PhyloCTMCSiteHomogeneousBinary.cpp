#include "PhyloCTMCSiteHomogeneousBinary.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include "RbBitSet.h"
#include "TopologyNode.h"
#include "Tree.h"
#include "TypedDagNode.h"

RevBayesCore::PhyloCTMCSiteHomogeneousBinary::PhyloCTMCSiteHomogeneousBinary(const TypedDagNode<Tree> *t, bool c, size_t nSites, bool amb, BinaryAscertainmentBias::Coding ty, bool internal, bool gapmatch) :
PhyloCTMCSiteHomogeneousConditional<StandardState>(  t, 2, c, nSites, amb, AscertainmentBias::Coding(ty), internal, gapmatch )
{
    
}

RevBayesCore::PhyloCTMCSiteHomogeneousBinary* RevBayesCore::PhyloCTMCSiteHomogeneousBinary::clone( void ) const {
    
    return new PhyloCTMCSiteHomogeneousBinary( *this );
}


bool RevBayesCore::PhyloCTMCSiteHomogeneousBinary::isSitePatternCompatible( std::map<size_t, size_t> charCounts )
{
    std::map<size_t, size_t>::iterator zero = charCounts.find(0);
    std::map<size_t, size_t>::iterator one  = charCounts.find(1);
    
    bool compatible = true;
    
    if ( charCounts.size() == 1 )
    {
        if (zero != charCounts.end() && (coding & BinaryAscertainmentBias::NOABSENCESITES) )
        {
            compatible = false;
        }
        else if (one != charCounts.end()  && (coding & BinaryAscertainmentBias::NOPRESENCESITES) )
        {
            compatible = false;
        }
    }
    else
    {
        if (zero != charCounts.end() && zero->second == 1 && (coding & BinaryAscertainmentBias::NOSINGLETONABSENCE) )
        {
            compatible = false;
        }
        else if (one != charCounts.end() && one->second == 1 && (coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE) )
        {
            compatible = false;
        }
    }
    
    return compatible;
}


bool RevBayesCore::PhyloCTMCSiteHomogeneousBinary::isSitePatternCompatible( std::map<RbBitSet, size_t> charCounts )
{
    size_t width = charCounts.empty() ? 2 : charCounts.begin()->first.size();
    RbBitSet z(width, false);
    RbBitSet o(width, false);
    
    z.set(0);
    o.set(1);
    
    std::map<RbBitSet, size_t>::iterator zero = charCounts.find(z);
    std::map<RbBitSet, size_t>::iterator one  = charCounts.find(o);
    
    bool compatible = true;
    
    if ( charCounts.size() == 1 )
    {
        if (zero != charCounts.end() && (coding & BinaryAscertainmentBias::NOABSENCESITES) )
        {
            compatible = false;
        }
        else if (one != charCounts.end()  && (coding & BinaryAscertainmentBias::NOPRESENCESITES) )
        {
            compatible = false;
        }
    }
    else
    {
        if (zero != charCounts.end() && zero->second == 1 && (coding & BinaryAscertainmentBias::NOSINGLETONABSENCE) )
        {
            compatible = false;
        }
        else if (one != charCounts.end() && one->second == 1 && (coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE) )
        {
            compatible = false;
        }
    }
    
    return compatible;
}

// Sum the root probabilities of the constant and singleton patterns excluded
// by the selected combination of binary ascertainment conditions.
double RevBayesCore::PhyloCTMCSiteHomogeneousBinary::getExclusionProbability(size_t mask, size_t mixture) const
{
    const auto rootIndex = this->tau->getValue().getRoot().getIndex();
    const auto rootLikelihoods = getCorrectionLikelihoodsForNode(rootIndex);
    double prob = 0.0;

    // iterate over ancestral (non-autapomorphic) states
    for (size_t a = 0; a < this->num_chars; a++)
    {
        size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

        const auto u = rootLikelihoods + offset;

        // iterate over combinations of autapomorphic states
        for (size_t c = 0; c < numCorrectionPatterns; c++)
        {
            // With one observation a singleton is also constant. With two, a
            // single presence is also a single absence. Count each excluded
            // pattern only once when the corresponding conditions overlap.
            const auto uc = u + c*this->num_chars;

            if ( ((coding & BinaryAscertainmentBias::NOABSENCESITES)      && a == 0 && c == 0) ||
               ((coding & BinaryAscertainmentBias::NOPRESENCESITES)     && a == 1 && c == 0) ||
               ((coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE) && a == 0 && c == 1
                && (maskObservationCounts[mask] > 1 || !(coding & BinaryAscertainmentBias::NOPRESENCESITES)) ) ||
               ((coding & BinaryAscertainmentBias::NOSINGLETONABSENCE)  && a == 1 && c == 1
                && (maskObservationCounts[mask] > 1 || !(coding & BinaryAscertainmentBias::NOABSENCESITES))
                && (maskObservationCounts[mask] > 2 || !(coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE)) )
               )
            {
                // Sum over the actual root states.
                for (size_t ci = 0; ci < this->num_chars; ci++)
                {
                    prob += uc[ci];
                }
            }
        }
    }

    // A component can exclude every pattern (e.g. an invariant component)
    // or none of them. Allow the same roundoff as in the Standard calculation.
    if (prob < 0.0 || prob > 1.00000000001)
        return RbConstants::Double::nan;
    return std::min(prob, 1.0);
}

// A site in the pInv class has the root state at every tip. Only the excluded
// constant states contribute, and their frequencies can depend on the component.
double RevBayesCore::PhyloCTMCSiteHomogeneousBinary::getInvariantExclusionProbability(
    const std::vector<double>& rootFreqs) const
{
    double excluded = 0.0;
    if (coding & BinaryAscertainmentBias::NOABSENCESITES)
        excluded += rootFreqs[0];
    if (coding & BinaryAscertainmentBias::NOPRESENCESITES)
        excluded += rootFreqs[1];
    return excluded;
}
