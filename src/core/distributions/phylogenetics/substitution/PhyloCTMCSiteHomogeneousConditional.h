#ifndef PhyloCTMCSiteHomogeneousConditional_H
#define PhyloCTMCSiteHomogeneousConditional_H

#include <algorithm>
#include <bitset>
#include <cmath>
#include "PhyloCTMCSiteHomogeneous.h"
#include "DistributionBinomial.h"
#include "DistributionNegativeBinomial.h"
#include "RlUserInterface.h"

namespace RevBayesCore {

    struct AscertainmentBias {
        
        enum Coding { ALL                 = 0x00,
                      VARIABLE            = 0x03,
                      INFORMATIVE         = 0x0F
                    };
    };

    // Some matrices contain only sites satisfying an ascertainment criterion. For example,
    // variable coding omits constant sites. Let A be the event that a site passes the
    // criterion. For a fully observed pattern x satisfying it, P(x | A) = P(x) / P(A).
    //
    // Ordinary pruning computes the likelihoods of the observed patterns. Additional pruning
    // sums the probabilities of patterns that fail the criterion, giving 1 - P(A). Which
    // patterns fail depends on which tips are observed. Sites with the same gap mask share
    // the same ascertainment probability.
    template<class charType>
    class PhyloCTMCSiteHomogeneousConditional : public PhyloCTMCSiteHomogeneous<charType> {

    public:
        PhyloCTMCSiteHomogeneousConditional(const TypedDagNode< Tree > *t, size_t nChars, bool c, size_t nSites, bool amb, AscertainmentBias::Coding cod = AscertainmentBias::ALL, bool internal = false, bool gapmatch = true);
        PhyloCTMCSiteHomogeneousConditional(const PhyloCTMCSiteHomogeneousConditional &n);
        virtual                                            ~PhyloCTMCSiteHomogeneousConditional(void);                                                                   //!< Virtual destructor

        // public member functions
        PhyloCTMCSiteHomogeneousConditional*                clone(void) const;                                                                        //!< Create an independent clone
        void                                                setValue(AbstractHomologousDiscreteCharacterData *v, bool f=false);
        virtual void                                        redrawValue(void);

    protected:

        virtual void                                        computeRootLikelihood(size_t root, size_t l, size_t r);
        virtual void                                        computeRootLikelihood(size_t root, size_t l, size_t r, size_t m);
        virtual void                                        computeInternalNodeLikelihood(const TopologyNode &n, size_t nIdx, size_t l, size_t r);
        virtual void                                        computeTipLikelihood(const TopologyNode &node, size_t nIdx);

        virtual void                                        computeRootCorrection(size_t root, size_t l, size_t r);
        virtual void                                        computeRootCorrection(size_t root, size_t l, size_t r, size_t m);
        virtual void                                        computeInternalNodeCorrection(const TopologyNode &n, size_t nIdx, size_t l, size_t r);
        virtual void                                        computeInternalNodeCorrection(const TopologyNode &n, size_t nIdx, size_t l, size_t r, size_t m);
        virtual void                                        computeTipCorrection(const TopologyNode &node, size_t nIdx);

        virtual void                                        resizeLikelihoodVectors(void);

        // Both pruning calculations depend on the same tree and substitution process.
        // Separate caches allow correction-only traversals during simulation.
        bool                                                markPartialLikelihoodsDirtyForNode(int node) const override;
        void                                                markAllPartialLikelihoodsDirty() const override;
        void                                                touchSpecialization(const DagNode*, bool) override;
        void                                                keepSpecialization(const DagNode*) override;
        void                                                restoreSpecialization(const DagNode*) override;

        vector<double>::const_iterator                      getCorrectionLikelihoodsForNode(int node_index) const;
        vector<double>::iterator                            initCorrectionLikelihoodsForNode(int node_index);

        bool                                                warned;

        int                                                 coding;
        size_t                                              N;

        size_t                                              numCorrectionMasks;
        size_t                                              correctionMixtureOffset = 0;
        size_t                                              correctionMaskOffset = 0;
        size_t                                              correctionOffset = 0;

        // Number of correction pattern classes per gap mask and ancestral state a.
        // Variable coding needs just one class, the constant pattern with state a at
        // every observed tip. Informative coding also considers autapomorphic states.
        //
        // The bits of the class index c specify a set of autapomorphic states, in state
        // index order skipping a. Each occurs once in the subtree. We sum over all their
        // placements among observed tips, with state a at all remaining observed tips.
        // For example, a = A and the set {B,C} include every permutation of AAABC on
        // five tips. The "ancestral state" a need not be the actual state at the root.
        size_t                                              numCorrectionPatterns = 0;

        // Each node stores [mixture][gap mask][ancestral state a][correction pattern c][state].
        // Below the root the last index is the state at the parent end of the incoming branch.
        // At the root it is the root state and the likelihood includes its root frequency.
        mutable IndexedCache<std::vector<double>>           correctionLikelihoods;

        // One row per gap mask. A true entry means that we treat the tip as a gap,
        // including missing or ambiguous observations when the corresponding options apply.
        std::vector<std::vector<bool> >                     correctionMaskMatrix;
        std::vector<size_t>                                 correctionMaskCounts;
        std::vector<size_t>                                 maskObservationCounts;

        virtual double getExclusionProbability(size_t mask, size_t mixture) const;
        virtual double getInvariantExclusionProbability(const std::vector<double>& rootFreqs) const;

        double                                              sumRootLikelihood() override;
        virtual bool                                        isSitePatternCompatible( std::map<size_t, size_t> );
        virtual bool                                        isSitePatternCompatible( std::map<RbBitSet, size_t> );
        std::vector<size_t>                                 getIncludedSiteIndices( void );
        void                                                updateCorrections( const TopologyNode& node, size_t nodeIndex );

    private:
        virtual void                                        simulateConditional( const TopologyNode &node, std::vector<charType> &taxa, size_t rateIndex, std::map<size_t, size_t>& charCounts);
    };

}

#include <climits>

template<class charType>
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::PhyloCTMCSiteHomogeneousConditional(const TypedDagNode<Tree> *t, size_t nChars, bool c, size_t nSites, bool amb, AscertainmentBias::Coding ty, bool internal, bool gapmatch) :
    PhyloCTMCSiteHomogeneous<charType>(  t, nChars, c, nSites, amb, internal, gapmatch ), warned(false), coding(ty), N(nSites), numCorrectionMasks(0),
    correctionLikelihoods(ty == AscertainmentBias::ALL ? 0 : this->num_nodes)
{
    if (coding != AscertainmentBias::ALL)
    {
        numCorrectionMasks      = 1;
        correctionMaskMatrix    = std::vector<std::vector<bool> >(1, std::vector<bool>(this->num_nodes,0) );
        
        // number of correction patterns per character state
        if (coding & (AscertainmentBias::INFORMATIVE ^ AscertainmentBias::VARIABLE))
        {
            numCorrectionPatterns = std::pow(2.0f, float(this->num_chars - 1));
        }
        else
        {
            numCorrectionPatterns = 1;
        }

        correctionOffset        = this->num_chars*numCorrectionPatterns;
        correctionMaskOffset    = correctionOffset*this->num_chars;
        correctionMixtureOffset = numCorrectionMasks*correctionMaskOffset;
    }
}


template<class charType>
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::~PhyloCTMCSiteHomogeneousConditional( void ) {
    // We don't delete the parameters, because they might be used somewhere else too. The model needs to do that!

}


template<class charType>
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>* RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::clone( void ) const {

    return new PhyloCTMCSiteHomogeneousConditional<charType>( *this );
}

template<class charType>
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::PhyloCTMCSiteHomogeneousConditional(const PhyloCTMCSiteHomogeneousConditional &n) :
    PhyloCTMCSiteHomogeneous< charType>( n ),
    warned(n.warned),
    coding(n.coding),
    N(n.N),
    numCorrectionMasks(n.numCorrectionMasks),
    correctionMixtureOffset(n.correctionMixtureOffset),
    correctionMaskOffset(n.correctionMaskOffset),
    correctionOffset(n.correctionOffset),
    numCorrectionPatterns(n.numCorrectionPatterns),
    correctionLikelihoods(n.correctionLikelihoods.size()),
    correctionMaskMatrix(n.correctionMaskMatrix),
    correctionMaskCounts(n.correctionMaskCounts),
    maskObservationCounts(n.maskObservationCounts)
{

}

template<class charType>
std::vector<size_t> RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::getIncludedSiteIndices( void )
{
    correctionMaskCounts.clear();
    maskObservationCounts.clear();
    correctionMaskMatrix.clear();

    // find the unique site patterns and compute their respective frequencies
    std::vector<TopologyNode*> nodes = this->tau->getValue().getNodes();
    size_t tips = this->tau->getValue().getNumberOfTips();

    // create a vector with the correct site indices
    // some of the sites may have been excluded
    std::vector<size_t> siteIndices;
    size_t siteIndex = 0;
    size_t incompatible = 0;

    std::map<std::string, size_t> maskIndices;

    if (coding != AscertainmentBias::ALL)
    {
        // if we are using a correction, add a correction mask with 0 gaps.
        // it is required when simulating data, but not necessarily used
        // in computing the likelihood (e.g. if all sites have at least one gap)

        std::string gapless(tips, ' ');
        std::vector<bool> mask(tips, false);

        maskIndices[gapless] = 0;

        correctionMaskCounts.push_back(0);
        maskObservationCounts.push_back(tips);
        correctionMaskMatrix.push_back(mask);
    }

    this->num_sites = this->value->getNumberOfIncludedCharacters();

    for (size_t i = 0; i < this->num_sites; ++i)
    {
        while ( this->value->isCharacterExcluded(siteIndex) )
        {
            siteIndex++;
            if ( siteIndex >= this->value->getNumberOfCharacters()  )
            {
                throw RbException( "The character matrix cannot set to this variable because it does not have enough included characters." );
            }
        }


        std::map<size_t,size_t> charCounts;
        std::map<RbBitSet,size_t> bitCounts;
        size_t numGap = 0;

        std::string mask = "";
        std::vector<bool> maskData;
        for (std::vector<TopologyNode*>::iterator it = nodes.begin(); it != nodes.end(); ++it)
        {
            if ( (*it)->isTip() )
            {
                AbstractDiscreteTaxonData& taxon = this->value->getTaxonData( (*it)->getName() );
                DiscreteCharacterState &c = taxon.getCharacter(siteIndex);

                bool gap = c.isGapState();
                // if we treat unknown characters as gaps and this is an unknown character then we change it
                // because we might then have a pattern more
                if ( this->treatAmbiguousAsGaps && (c.isAmbiguous() || c.isMissingState()) )
                {
                    gap = true;
                }
                else if ( this->treatUnknownAsGap && (c.getNumberOfStates() == c.getNumberObservedStates() || c.isMissingState()) )
                {
                    gap = true;
                }

                if (gap)
                {
                    if (coding != AscertainmentBias::ALL)
                        mask += "-";
                    numGap++;
                }
                else
                {
                    if (coding != AscertainmentBias::ALL)
                        mask += " ";

                    bitCounts[c.getState()]++;
                }

                if (coding != AscertainmentBias::ALL)
                    maskData.push_back(gap);
            }
        }

        // A variable column needs at least two observed tips. In particular, an empty
        // count map would otherwise pass the compatibility check and add an all-gap mask.
        if ( (coding == AscertainmentBias::VARIABLE && tips - numGap < 2) || !isSitePatternCompatible(bitCounts) )
        {
            incompatible++;
        }
        else
        {
            siteIndices.push_back(siteIndex);

            if (coding != AscertainmentBias::ALL)
            {
                // increase the count for this mask
                std::map<std::string, size_t>::iterator it = maskIndices.find(mask);
                if (it != maskIndices.end())
                {
                    correctionMaskCounts[it->second]++;
                }
                else
                {
                    maskIndices[mask] = correctionMaskCounts.size();

                    correctionMaskCounts.push_back(1);
                    maskObservationCounts.push_back(tips - numGap);
                    correctionMaskMatrix.push_back(maskData);
                }
            }
        }

        siteIndex++;
    }

    // test if there were additional sites that we did not use
    while ( siteIndex < this->value->getNumberOfCharacters() )
    {
        if ( !this->value->isCharacterExcluded(siteIndex)  )
        {
            throw RbException( "The character matrix cannot set to this variable because it has too many included characters." );
        }
        siteIndex++;
    }

    // warn if we have to exclude some incompatible characters.
    if (incompatible > 0)
    {
        if (!warned)
        {
            std::stringstream ss;
            ss << "WARNING: There are " << incompatible << " characters incompatible with the specified coding bias. These characters will be excluded.";
            RBOUT(ss.str());

            warned = true;
        }

        // resize our datset to account for the newly excluded characters
        this->num_sites = siteIndices.size();
        this->site_pattern.clear();
        this->site_pattern.resize(this->num_sites);
    }

    // readjust the number of correction sites to account for masked sites
    if (coding != AscertainmentBias::ALL)
    {
        numCorrectionMasks = correctionMaskCounts.size();
    }

    return siteIndices;
}


// Continue up the tree if either pruning calculation had a valid result at this node.
template<class charType>
bool RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::markPartialLikelihoodsDirtyForNode(int node) const
{
    bool changed = PhyloCTMCSiteHomogeneous<charType>::markPartialLikelihoodsDirtyForNode(node);
    if (coding == AscertainmentBias::ALL || correctionLikelihoods.is_dirty(node))
        return changed;

    correctionLikelihoods.mark_dirty(node);
    return true;
}

// Invalidate both sets of likelihoods for a change affecting the whole tree.
template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::markAllPartialLikelihoodsDirty() const
{
    PhyloCTMCSiteHomogeneous<charType>::markAllPartialLikelihoodsDirty();
    correctionLikelihoods.mark_all_dirty();
}

// Save the pre-proposal state unless an earlier tree event already saved it.
template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::touchSpecialization(const DagNode* node, bool touchAll)
{
    PhyloCTMCSiteHomogeneous<charType>::touchSpecialization(node, touchAll);
    if (coding != AscertainmentBias::ALL)
        correctionLikelihoods.touch();
}

// Accept both sets of likelihoods.
template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::keepSpecialization(const DagNode* node)
{
    PhyloCTMCSiteHomogeneous<charType>::keepSpecialization(node);
    if (coding != AscertainmentBias::ALL)
        correctionLikelihoods.keep();
}

// Restore both sets of likelihoods after rejecting a proposal.
template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::restoreSpecialization(const DagNode* node)
{
    PhyloCTMCSiteHomogeneous<charType>::restoreSpecialization(node);
    if (coding != AscertainmentBias::ALL)
        correctionLikelihoods.restore();
}

// Allocate space for the current mixtures and gap masks when this slot is first used.
template<class charType>
inline vector<double>::iterator
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::initCorrectionLikelihoodsForNode(int node_index)
{
    auto& entries = correctionLikelihoods.init_for_writing(node_index);
    entries.resize(this->num_site_mixtures * correctionMixtureOffset);
    return entries.begin();
}

template<class charType>
inline vector<double>::const_iterator
RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::getCorrectionLikelihoodsForNode(int node_index) const
{
    return correctionLikelihoods[node_index].begin();
}

template<class charType>
bool RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::isSitePatternCompatible( std::map<size_t, size_t> charCounts )
{

    size_t num_informative = 0;
    for (std::map<size_t, size_t>::iterator it = charCounts.begin(); it != charCounts.end(); it++)
    {
        if (it->second > 1)
        {
            num_informative++;
        }
    }

    bool informative = num_informative > 1;

    if ( (charCounts.size() == 1 && (coding == AscertainmentBias::VARIABLE)) || (!informative && (coding == AscertainmentBias::INFORMATIVE)) )
    {
        return false;
    }

    return true;
}


// Thanks to MH
template<class charType>
bool RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::isSitePatternCompatible( std::map<RbBitSet, size_t> charCounts )
{
    // if the pattern is constant, then it is incompatible with the variable coding
    if (charCounts.size() == 1) return !(coding & AscertainmentBias::VARIABLE);

    // find the common_states
    std::map<size_t,size_t> stateCounts;
    size_t max = 0;

    for (std::map<RbBitSet, size_t>::iterator it = charCounts.begin(); it != charCounts.end(); it++)
    {
        RbBitSet r = it->first;
        for (size_t i = 0; i < r.size(); i++)
        {
            stateCounts[i] += r.test(i) * it->second;
            if (stateCounts[i] > max)
            {
                max = stateCounts[i];
            }
        }
    }

    std::vector<size_t> common_states;
    for (std::map<size_t, size_t>::iterator it = stateCounts.begin(); it != stateCounts.end(); it++)
    {
        if (it->second == max)
        {
            common_states.push_back(it->first);
        }
    }

    // find characters not intersecting common state
    // then get state counts
    for (size_t i = 0; i < common_states.size(); i++)
    {
        stateCounts.clear();
        for (std::map<RbBitSet, size_t>::iterator it = charCounts.begin(); it != charCounts.end(); it++)
        {
            RbBitSet r = it->first;

            if ( r.test(common_states[i]) ) continue;

            if ( it->second > 1 )
            {
                return true;
            }

            for (size_t j = 0; j < r.size(); j++)
            {
                if ( r.test(j) == false ) continue;

                // if a state is found more than once among characters lacking the common state
                // then this site pattern is parsimony informative
                if ( stateCounts[j] > 0 )
                {
                    return true;
                }
                stateCounts[j]++;
            }
        }
    }

    // if the pattern is uninformative, then it is incompatible with the informative coding
    return (coding != AscertainmentBias::INFORMATIVE);
}


template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeRootLikelihood( size_t root, size_t left, size_t right)
{

    PhyloCTMCSiteHomogeneous<charType>::computeRootLikelihood(root, left, right);

    if (coding != AscertainmentBias::ALL && correctionLikelihoods.is_dirty(root))
    {
        computeRootCorrection(root, left, right);
    }
}


template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeRootLikelihood( size_t root, size_t left, size_t right, size_t middle)
{

    PhyloCTMCSiteHomogeneous<charType>::computeRootLikelihood(root, left, right, middle);

    if (coding != AscertainmentBias::ALL && correctionLikelihoods.is_dirty(root))
    {
        computeRootCorrection(root, left, right, middle);
    }
}


template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeInternalNodeLikelihood(const TopologyNode &node, size_t node_index, size_t left, size_t right)
{

    PhyloCTMCSiteHomogeneous<charType>::computeInternalNodeLikelihood(node, node_index, left, right);

    if (coding != AscertainmentBias::ALL && correctionLikelihoods.is_dirty(node_index))
    {
        computeInternalNodeCorrection(node, node_index, left, right);
    }
}


template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeTipLikelihood(const TopologyNode &node, size_t node_index)
{

    PhyloCTMCSiteHomogeneous<charType>::computeTipLikelihood(node, node_index);

    if (coding != AscertainmentBias::ALL && correctionLikelihoods.is_dirty(node_index))
    {
        computeTipCorrection(node, node_index);
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeTipCorrection(const TopologyNode &node, size_t node_index)
{
    // ensure we actually have a matrix to use
    this->updateTransitionProbabilityMatrix(node_index);

    std::vector<double>::iterator p_node = initCorrectionLikelihoodsForNode(node_index);
    
    // For informative coding the tip loop leaves entries for multiple autapomorphies
    // unwritten. A reused slot may still contain values from a different layout.
    if (numCorrectionPatterns > 1)
        std::fill_n(p_node, this->num_site_mixtures * correctionMixtureOffset, 0.0);

    size_t data_tip_index = this->taxon_name_2_tip_index_map[ node.getName() ];
    
    // iterate over all mixture categories
    for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
    {
        // const TransitionProbabilityMatrix&    pij = this->transition_prob_matrices[mixture];
        const TransitionProbabilityMatrix&    pij = this->pmatrices[node_index][mixture];

        // iterate over correction masks
        for (size_t mask = 0; mask < numCorrectionMasks; mask++)
        {
            bool gap = correctionMaskMatrix[mask][data_tip_index];

            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

                std::vector<double>::iterator                 u = p_node   + offset;

                // A single observed tip can account for at most one autapomorphic state.
                // Entries for larger sets of states must therefore remain zero.
                for (size_t i = 0; i < this->num_chars; i++)
                {
                    if (i > 0 && numCorrectionPatterns == 1)
                        break;

                    // get bit pattern for this constant/autapomorphic state
                    size_t c = ( i == 0 ? 0 : std::pow(2.0f, float(i - 1)) );

                    std::vector<double>::iterator         uc = u  + c*this->num_chars;

                    // A gap imposes no constraint on the tip state and accounts for no
                    // autapomorphic states. Only the empty set has likelihood one.
                    if (gap)
                    {
                        std::fill(uc, uc + this->num_chars, i == 0);
                    }
                    // if this is a constant pattern, fill with transition prob from ci to a
                    else if (c == 0)
                    {
                        // iterate over initial states
                        for (size_t ci = 0; ci < this->num_chars; ci++)
                        {
                            uc[ci] = pij[ci][a];
                        }
                    }
                    // if this is an autapomorphic state cj, fill with transition prob from ci to cj
                    else
                    {
                        // get autamorphic state
                        size_t cj = (i-1 >= a ? i : i-1);

                        // iterate over initial states
                        for (size_t ci = 0; ci < this->num_chars; ci++)
                        {
                            uc[ci] = pij[ci][cj];
                        }
                    }
                }
            }
        }
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeInternalNodeCorrection(const TopologyNode &node, size_t node_index, size_t left, size_t right, size_t middle)
{
    // ensure we actually have a matrix to use
    this->updateTransitionProbabilityMatrix(node_index);

    // get the pointers to the partial likelihoods for this node and the two descendant subtrees
    std::vector<double>::const_iterator   p_left   = getCorrectionLikelihoodsForNode(left);
    std::vector<double>::const_iterator   p_right  = getCorrectionLikelihoodsForNode(right);
    std::vector<double>::const_iterator   p_middle = getCorrectionLikelihoodsForNode(middle);
    std::vector<double>::iterator         p_node   = initCorrectionLikelihoodsForNode(node_index);
    
    // iterate over all mixture categories
    for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
    {
        // const TransitionProbabilityMatrix&    pij = this->transition_prob_matrices[mixture];
        const TransitionProbabilityMatrix&    pij = this->pmatrices[node_index][mixture];

        // iterate over correction masks
        for (size_t mask = 0; mask < numCorrectionMasks; mask++)
        {
            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

                std::vector<double>::iterator                 u = p_node   + offset;
                std::vector<double>::const_iterator         u_l = p_left   + offset;
                std::vector<double>::const_iterator         u_r = p_right  + offset;
                std::vector<double>::const_iterator         u_m = p_middle + offset;

                // iterate over combinations of autapomorphic states
                for (size_t c = 0; c < numCorrectionPatterns; c++)
                {
                    std::vector<double>::iterator         uc = u  + c*this->num_chars;

                    std::fill(uc, uc + this->num_chars, 0.0);

                    // Each autapomorphic state belongs to exactly one subtree. Assign any
                    // subset of c to the left subtree and partition the rest between the others.
                    for (size_t p1 = 0; p1 <= c; p1++)
                    {
                        if ( (p1 | c) == c)
                        {
                            size_t p_tmp = p1 ^ c;

                            // iterate over partitions of p_tmp
                            for (size_t p2 = 0; p2 <= p_tmp; p2++)
                            {
                                if ( (p2 | p_tmp) == p_tmp)
                                {
                                    size_t p3 = p2 ^ p_tmp;

                                    std::vector<double>::const_iterator         lc = u_l  + p1*this->num_chars;
                                    std::vector<double>::const_iterator         rc = u_r  + p2*this->num_chars;
                                    std::vector<double>::const_iterator         mc = u_m  + p3*this->num_chars;

                                    // iterate over initial states
                                    for (size_t ci = 0; ci < this->num_chars; ci++)
                                    {
                                        // iterate over ending states
                                        for (size_t cj = 0; cj < this->num_chars; cj++)
                                        {
                                            uc[ci] += pij[ci][cj] * lc[cj] * rc[cj] * mc[cj];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeInternalNodeCorrection(const TopologyNode &node, size_t node_index, size_t left, size_t right)
{
    // ensure we actually have a matrix to use
    this->updateTransitionProbabilityMatrix(node_index);

    // get the pointers to the partial likelihoods for this node and the two descendant subtrees
    std::vector<double>::const_iterator   p_left  = getCorrectionLikelihoodsForNode(left);
    std::vector<double>::const_iterator   p_right = getCorrectionLikelihoodsForNode(right);
    std::vector<double>::iterator         p_node  = initCorrectionLikelihoodsForNode(node_index);
    
    // iterate over all mixture categories
    for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
    {
        // const TransitionProbabilityMatrix&    pij = this->transition_prob_matrices[mixture];
        const TransitionProbabilityMatrix&    pij = this->pmatrices[node_index][mixture];

        // iterate over correction masks
        for (size_t mask = 0; mask < numCorrectionMasks; mask++)
        {
            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

                std::vector<double>::iterator                 u = p_node   + offset;
                std::vector<double>::const_iterator         u_l = p_left   + offset;
                std::vector<double>::const_iterator         u_r = p_right  + offset;

                // iterate over combinations of autapomorphic states
                for (size_t c = 0; c < numCorrectionPatterns; c++)
                {
                    std::vector<double>::iterator         uc = u  + c*this->num_chars;

                    std::fill(uc, uc + this->num_chars, 0.0);

                    // Each autapomorphic state must occur in exactly one subtree. Assign a
                    // subset of c to the left and its complement to the right. This counts
                    // every possible placement once.
                    for (size_t p1 = 0; p1 <= c; p1++)
                    {
                        if ( (p1 | c) == c)
                        {
                            size_t p2 = p1 ^ c;

                            std::vector<double>::const_iterator         lc = u_l  + p1*this->num_chars;
                            std::vector<double>::const_iterator         rc = u_r  + p2*this->num_chars;

                            // iterate over initial states
                            for (size_t ci = 0; ci < this->num_chars; ci++)
                            {
                                // iterate over ending states
                                for (size_t cj = 0; cj < this->num_chars; cj++)
                                {
                                    uc[ci] += pij[ci][cj] * lc[cj] * rc[cj];
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeRootCorrection( size_t root, size_t left, size_t right, size_t middle)
{
    // get the pointers to the partial likelihoods for this node and the two descendant subtrees
    std::vector<double>::iterator         p_node   = initCorrectionLikelihoodsForNode(root);
    std::vector<double>::const_iterator   p_left   = getCorrectionLikelihoodsForNode(left);
    std::vector<double>::const_iterator   p_right  = getCorrectionLikelihoodsForNode(right);
    std::vector<double>::const_iterator   p_middle = getCorrectionLikelihoodsForNode(middle);

    // get the root frequencies
    std::vector<std::vector<double> > ff;
    this->getRootFrequencies(ff);

    // iterate over all mixture categories
    for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
    {
        const std::vector<double> &f = ff[mixture % ff.size()];

        // iterate over correction masks
        for (size_t mask = 0; mask < numCorrectionMasks; mask++)
        {
            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

                std::vector<double>::iterator                 u = p_node   + offset;
                std::vector<double>::const_iterator         u_l = p_left   + offset;
                std::vector<double>::const_iterator         u_r = p_right  + offset;
                std::vector<double>::const_iterator         u_m = p_middle + offset;

                // iterate over combinations of autapomorphic states
                for (size_t c = 0; c < numCorrectionPatterns; c++)
                {
                    std::vector<double>::iterator         uc = u  + c*this->num_chars;

                    std::fill(uc, uc + this->num_chars, 0.0);

                    // iterate over partitions of c
                    for (size_t p1 = 0; p1 <= c; p1++)
                    {
                        if ( (p1 | c) == c)
                        {
                            size_t p_tmp = p1 ^ c;

                            // iterate over partitions of p_tmp
                            for (size_t p2 = 0; p2 <= p_tmp; p2++)
                            {
                                if ( (p2 | p_tmp) == p_tmp)
                                {
                                    size_t p3 = p2 ^ p_tmp;

                                    std::vector<double>::const_iterator         lc = u_l  + p1*this->num_chars;
                                    std::vector<double>::const_iterator         rc = u_r  + p2*this->num_chars;
                                    std::vector<double>::const_iterator         mc = u_m  + p3*this->num_chars;

                                    // iterate over initial states
                                    for (size_t ci = 0; ci < this->num_chars; ci++)
                                    {
                                        uc[ci] += f[ci] * lc[ci] * rc[ci] * mc[ci];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::computeRootCorrection( size_t root, size_t left, size_t right)
{
    // get the pointers to the partial likelihoods for this node and the two descendant subtrees
    std::vector<double>::iterator         p_node  = initCorrectionLikelihoodsForNode(root);
    std::vector<double>::const_iterator   p_left  = getCorrectionLikelihoodsForNode(left);
    std::vector<double>::const_iterator   p_right = getCorrectionLikelihoodsForNode(right);

    // get the root frequencies
    std::vector<std::vector<double> > ff;
    this->getRootFrequencies(ff);

    // iterate over all mixture categories
    for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
    {
        const std::vector<double> &f = ff[mixture % ff.size()];

        // iterate over correction masks
        for (size_t mask = 0; mask < numCorrectionMasks; mask++)
        {
            // iterate over ancestral (non-autapomorphic) states
            for (size_t a = 0; a < this->num_chars; a++)
            {
                size_t offset = mixture*correctionMixtureOffset + mask*correctionMaskOffset + a*correctionOffset;

                std::vector<double>::iterator                 u = p_node   + offset;
                std::vector<double>::const_iterator         u_l = p_left   + offset;
                std::vector<double>::const_iterator         u_r = p_right  + offset;

                // iterate over combinations of autapomorphic states
                for (size_t c = 0; c < numCorrectionPatterns; c++)
                {
                    std::vector<double>::iterator         uc = u  + c*this->num_chars;

                    std::fill(uc, uc + this->num_chars, 0.0);
                    
                    // iterate over partitions of c
                    for (size_t p1 = 0; p1 <= c; p1++)
                    {
                        if ( (p1 | c) == c)
                        {
                            size_t p2 = p1 ^ c;

                            std::vector<double>::const_iterator         lc = u_l  + p1*this->num_chars;
                            std::vector<double>::const_iterator         rc = u_r  + p2*this->num_chars;

                            // iterate over initial states
                            for (size_t ci = 0; ci < this->num_chars; ci++)
                            {
                                uc[ci] += f[ci] * lc[ci] * rc[ci];
                            }
                        }
                    }
                }
            }
        }
    }
}

// Probability that a site drawn from this mixture component fails the ascertainment
// criterion, before mixing in the additional invariant sites specified by pInv.
// The mixture component itself may have a zero rate.
template<class charType>
double RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::getExclusionProbability(
    size_t mask, size_t mixture) const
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
            const auto uc = u + c*this->num_chars;

            bool excluded = (coding == AscertainmentBias::VARIABLE && c == 0);
            if (coding == AscertainmentBias::INFORMATIVE)
            {
                // Count patterns with at least two observations of a. If every state is
                // distinct, any observed state could serve as a, so count the pattern
                // only when a is the smallest observed state. Bits below a in c represent
                // states below a. This also skips cases where a is absent.
                const size_t numAutapomorphies = std::bitset<sizeof(size_t)*CHAR_BIT>(c).count();
                const size_t observations = maskObservationCounts[mask];
                excluded = observations > numAutapomorphies + 1 ||
                           (observations == numAutapomorphies + 1 && (c & ((size_t(1) << a) - 1)) == 0);
            }

            // Sum over the actual root states.
            if (excluded)
            {
                for (size_t ci = 0; ci < this->num_chars; ++ci)
                    prob += uc[ci];
            }
        }
    }

    assert(std::isnan(prob) || (0.0 <= prob && prob <= 1.00000000001));
    return std::min(prob, 1.0);
}

// Without observation error every site assigned to the pInv class is constant,
// so both variable and informative coding exclude it regardless of the root state.
template<class charType>
double RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::getInvariantExclusionProbability(
    const std::vector<double>&) const
{
    return 1.0;
}

// Condition the ordinary likelihood on each site passing the ascertainment criterion.
template<class charType>
double RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::sumRootLikelihood()
{
    double logLikelihood = PhyloCTMCSiteHomogeneous<charType>::sumRootLikelihood();
    if (coding == AscertainmentBias::ALL)
        return logLikelihood;

    const auto mixtureProbs = this->getMixtureProbs();
    const double pInv = this->getPInv();
    std::vector<std::vector<double>> rootFrequencies;
    if (pInv != 0.0)
        this->getRootFrequencies(rootFrequencies);

    for (size_t mask = 0; mask < numCorrectionMasks; ++mask)
    {
        // The gapless mask is present for simulation even when no observed site uses it.
        if (correctionMaskCounts[mask] == 0)
            continue;

        // For component m, let E[m] and I[m] be the probabilities of exclusion under the
        // substitution process and the additional invariant-site class, respectively.
        // I[m] can depend on the component's root frequencies.
        //
        // P(excluded) = sum_m w[m] ((1 - pInv) E[m]       + pInv I[m])
        // P(accepted) = sum_m w[m] ((1 - pInv) (1 - E[m]) + pInv (1 - I[m]))
        //
        // Accumulate both probabilities directly. If acceptance is rare, the weighted
        // exclusion probability can round to one even when some sites can be retained.
        double excluded = 0.0;
        double accepted = 0.0;
        for (size_t mixture = 0; mixture < this->num_site_mixtures; ++mixture)
        {
            const double weight = mixtureProbs[mixture];
            const double e = getExclusionProbability(mask, mixture);
            double componentExcluded = (1.0 - pInv) * e;
            double componentAccepted = (1.0 - pInv) * (1.0 - e);

            if (pInv != 0.0)
            {
                const auto& rootFreqs = rootFrequencies[mixture % rootFrequencies.size()];
                const double i = getInvariantExclusionProbability(rootFreqs);
                componentExcluded += pInv * i;
                componentAccepted += pInv * (1.0 - i);
            }
            excluded += weight * componentExcluded;
            accepted += weight * componentAccepted;
        }

        // A component can exclude all patterns, but conditioning on a zero-probability
        // event for the entire mixture is undefined.
        if (accepted <= 0.0)
            return RbConstants::Double::nan;

        // When exclusion is rare, log1p retains precision even if accepted rounds to one.
        // Otherwise use accepted directly to avoid cancellation when it is small.
        const double logAcceptance = excluded < 0.5 ? std::log1p(-excluded) : std::log(accepted);
        logLikelihood -= correctionMaskCounts[mask] * logAcceptance;
    }
    return logLikelihood;
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::resizeLikelihoodVectors( void )
{

    RevBayesCore::PhyloCTMCSiteHomogeneous<charType>::resizeLikelihoodVectors();
    
    if (coding != AscertainmentBias::ALL)
    {
        correctionMixtureOffset = numCorrectionMasks*correctionMaskOffset;
        // Even if the dimensions are unchanged, the masks can refer to different tips.
        correctionLikelihoods.resize(this->num_nodes);
    }
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::updateCorrections( const TopologyNode& node, size_t nodeIndex )
{

    if (!correctionLikelihoods.is_dirty(nodeIndex))
        return;

    // start by filling the likelihood vector for the children of the root
    if ( node.isTip() )
    {
        computeTipCorrection( node, nodeIndex );
    }
    else if ( node.getNumberOfChildren() == 2 ) // rooted trees have two children for the root
    {
        const TopologyNode &left = node.getChild(0);
        size_t leftIndex = left.getIndex();
        updateCorrections( left, leftIndex );
        const TopologyNode &right = node.getChild(1);
        size_t rightIndex = right.getIndex();
        updateCorrections( right, rightIndex );

        if (node.isRoot())
            computeRootCorrection( nodeIndex, leftIndex, rightIndex );
        else
        {
            computeInternalNodeCorrection( node, nodeIndex, leftIndex, rightIndex );
        }

    }
    else if ( node.getNumberOfChildren() == 3 ) // unrooted trees have three children for the root
    {
        const TopologyNode &left = node.getChild(0);
        size_t leftIndex = left.getIndex();
        updateCorrections( left, leftIndex );
        const TopologyNode &right = node.getChild(1);
        size_t rightIndex = right.getIndex();
        updateCorrections( right, rightIndex );
        const TopologyNode &middle = node.getChild(2);
        size_t middleIndex = middle.getIndex();
        updateCorrections( middle, middleIndex );

        if (node.isRoot())
            computeRootCorrection( nodeIndex, leftIndex, rightIndex, middleIndex );
        else
        {
            computeInternalNodeCorrection( node, nodeIndex, leftIndex, rightIndex, middleIndex );
        }

    }
    else
    {
        throw RbException("Node has an unexpected number of children. Only 2 or 3 are allowed.");
    }

}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::redrawValue( void ) {

    if (coding == AscertainmentBias::ALL)
    {
        PhyloCTMCSiteHomogeneous<charType>::redrawValue();
        
        return;
    }

    // delete the old value first
    delete this->value;

    // create a new character data object
    this->value = new HomologousDiscreteCharacterData<charType>();

    size_t num_tips = this->tau->getValue().getNumberOfTips();
    size_t num_nodes = this->tau->getValue().getNumberOfNodes();

    RandomNumberGenerator* rng = GLOBAL_RNG;

    const TopologyNode &root = this->tau->getValue().getRoot();
    size_t root_index = this->tau->getValue().getRoot().getIndex();

    // for safety, we resize the likelihood vectors here
    resizeLikelihoodVectors();
    
    updateCorrections(root, root_index);

    std::vector< DiscreteTaxonData<charType> > taxa = std::vector< DiscreteTaxonData<charType> >(num_tips, DiscreteTaxonData<charType>( Taxon("") ) );

    /*// first sample a total number of characters (M) from the marginal posterior:
    // M - N | N ~ NegBinomial(N+1, exp(lnCorrection) )
    double M_minus_N = RbStatistics::NegativeBinomial::rv(N + 1, exp(perMaskCorrections[0]), *rng);

    // then sample the observed number of characters (num_sites) from the likelihood:
    // num_sites | M ~ Binomial(M, exp(lnCorrection) )
    this->num_sites = RbStatistics::Binomial::rv( M_minus_N + N, exp(perMaskCorrections[0]), *rng);*/

    // sample the rate categories in proportion to the total probability (correction) for each mixture.
    double total = 0.0;
    std::vector<double> mixtureProbs = this->getMixtureProbs();
    for ( size_t i = 0; i < this->num_site_mixtures; ++i )
        total += mixtureProbs[i];

    std::vector<size_t> perSiteRates;
    for ( size_t i = 0; i < this->num_sites; ++i )
    {
        // draw the state
        double u = rng->uniform01()*total;
        size_t rateIndex = 0;

        double tmp = 0.0;
        while(tmp < u)
        {
            tmp += mixtureProbs[rateIndex];
            if (tmp < u)
                rateIndex++;
        }

        perSiteRates.push_back( rateIndex );
    }
    
    // get the root frequencies
    std::vector<std::vector<double> > ff;
    this->getRootFrequencies(ff);

    // then sample site-patterns using rejection sampling,
    // rejecting those that match the unobservable ones.
    for ( size_t i = 0; i < this->num_sites; i++ )
    {
        size_t rateIndex = perSiteRates[i];

        const std::vector< double > &freqs = ff[perSiteRates[i] % ff.size()];

        std::vector<charType> siteData(num_nodes, charType(this->num_chars));

        // create the character
        charType &c = siteData[root_index];
        c.setToFirstState();
        // draw the state
        double u = rng->uniform01();
        size_t stateIndex = 0;
        while ( true )
        {
            u -= freqs[stateIndex];
            ++stateIndex;

            if ( u > 0.0 && stateIndex < this->num_chars)
            {
                ++c;
            }
            else
            {
                break;
            }

        }

        // recursively simulate the sequences
        std::map<size_t, size_t> charCounts;
        simulateConditional( root, siteData, rateIndex, charCounts);

        if ( !isSitePatternCompatible(charCounts) )
        {
            i--;
            continue;
        }

        // add the taxon data to the character data
        for (size_t t = 0; t < num_tips; ++t)
        {
            taxa[t].addCharacter(siteData[t]);
        }
    }

    // add the taxon data to the character data
    for (size_t i = 0; i < this->tau->getValue().getNumberOfTips(); ++i)
    {
        taxa[i].setTaxon( this->tau->getValue().getNode(i).getTaxon() );
        this->value->addTaxonData( taxa[i] );
    }

    // compress the data and initialize internal variables
    this->reInitialized();

    this->markAllPartialLikelihoodsDirty();
    this->pmatrices.mark_all_dirty();

    updateCorrections(root, root_index);
}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::simulateConditional( const TopologyNode &node, std::vector<charType> &data, size_t rateIndex, std::map<size_t, size_t>& charCounts) {

    // get the children of the node
    const std::vector<TopologyNode*>& children = node.getChildren();

    // get the sequence of this node
    size_t node_index = node.getIndex();
    charType &parentState = data[ node_index ];

    // simulate the sequence for each child
    RandomNumberGenerator* rng = GLOBAL_RNG;
    for (auto child: node.getChildren())
    {
        // update the transition probability matrix
        this->updateTransitionProbabilityMatrix( child->getIndex() );

        std::uint64_t cp = parentState.getStateIndex();

        const double *freqs = this->pmatrices[child->getIndex()][ rateIndex ][ cp ];

        // create the character
        charType &c = data[ child->getIndex() ];
        c.setToFirstState();
        // draw the state
        double u = rng->uniform01();
        size_t stateIndex = 0;
        while ( true )
        {
            u -= *freqs;
            ++stateIndex;

            if ( u > 0.0 && stateIndex < this->num_chars)
            {
                ++c;
                ++freqs;
            }
            else
            {
                break;
            }

        }

        if (child->isTip())
            charCounts[c.getStateIndex()]++;
        else
            simulateConditional( *child, data, rateIndex, charCounts);
    }

}

template<class charType>
void RevBayesCore::PhyloCTMCSiteHomogeneousConditional<charType>::setValue(AbstractHomologousDiscreteCharacterData *v, bool force)
{
    warned = false;

    // delegate to the parent class
    PhyloCTMCSiteHomogeneous<charType>::setValue(v, force);
}

#endif
