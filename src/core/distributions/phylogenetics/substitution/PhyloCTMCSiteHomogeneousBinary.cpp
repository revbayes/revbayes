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

double RevBayesCore::PhyloCTMCSiteHomogeneousBinary::sumRootLikelihood( void )
{
    double sumPartialProbs = PhyloCTMCSiteHomogeneous<StandardState>::sumRootLikelihood();
    
    if (coding == BinaryAscertainmentBias::ALL)
        return sumPartialProbs;
    
    // get the root node
    const TopologyNode &root = this->tau->getValue().getRoot();
    
    // get root frequencies
    std::vector<std::vector<double> >   ff;
    getRootFrequencies(ff);
    
    // get the index of the root node
    size_t node_index = root.getIndex();
    
    std::vector<double>::const_iterator p_node = getCorrectionLikelihoodsForNode(node_index);
    
    const auto mixtureProbs = this->getMixtureProbs();
    const double prob_invariant = getPInv();

    for (size_t mask = 0; mask < numCorrectionMasks; mask++)
    {
        double excluded = 0.0;
        for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
        {
            const std::vector<double> &f = ff[mixture % ff.size()];
            
            double prob = 0.0;
            
            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;
                
                std::vector<double>::const_iterator             u = p_node   + offset;
                
                // iterate over combinations of autapomorphic states
                for (size_t c = 0; c < numCorrectionPatterns; c++)
                {
                    // With one observation a singleton is also constant. With two, a
                    // single presence is also a single absence. Count each excluded
                    // pattern only once when the corresponding conditions overlap.
                    std::vector<double>::const_iterator         uc = u  + c*this->num_chars;
                    
                    if ( ((coding & BinaryAscertainmentBias::NOABSENCESITES)      && a == 0 && c == 0) ||
                       ((coding & BinaryAscertainmentBias::NOPRESENCESITES)     && a == 1 && c == 0) ||
                       ((coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE) && a == 0 && c == 1
                        && (maskObservationCounts[mask] > 1 || !(coding & BinaryAscertainmentBias::NOPRESENCESITES)) ) ||
                       ((coding & BinaryAscertainmentBias::NOSINGLETONABSENCE)  && a == 1 && c == 1
                        && (maskObservationCounts[mask] > 1 || !(coding & BinaryAscertainmentBias::NOABSENCESITES))
                        && (maskObservationCounts[mask] > 2 || !(coding & BinaryAscertainmentBias::NOSINGLETONPRESENCE)) )
                       )
                    {
                        // iterate over initial states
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
            prob = std::min(prob, 1.0);
            
            // An invariant site has the root state. Only the excluded constant
            // states contribute, and their frequencies can depend on the component.
            double excluded_invariant = 0.0;
            if (coding & BinaryAscertainmentBias::NOABSENCESITES)
                excluded_invariant += f[0];
            if (coding & BinaryAscertainmentBias::NOPRESENCESITES)
                excluded_invariant += f[1];

            excluded += mixtureProbs[mixture] * ((1.0 - prob_invariant) * prob + prob_invariant * excluded_invariant);
            perMaskMixtureCorrections[mask*this->num_site_mixtures + mixture] =
                (1.0 - prob_invariant) * (1.0 - prob) * mixtureProbs[mixture];
        }

        // Only a mask represented in the data needs a positive acceptance probability.
        if (correctionMaskCounts[mask] == 0)
            continue;
        if (excluded >= 1.0)
            return RbConstants::Double::nan;

        sumPartialProbs -= std::log1p(-excluded) * correctionMaskCounts[mask];
    }
    
    return sumPartialProbs;
}
