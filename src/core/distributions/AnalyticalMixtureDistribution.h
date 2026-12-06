#ifndef AnalyticalMixtureDistribution_H
#define AnalyticalMixtureDistribution_H

#include <algorithm>

#include "DagNodeTypeUtilities.h"
#include "MemberObject.h"
#include "Simplex.h"
#include "TypedDagNode.h"
#include "TypedDistribution.h"

namespace RevBayesCore {
    
    
    /**
     * This class implements a generic mixture distribution between several possible values.
     *
     * This mixture can be considered as a multinomial distribution. We specify a Analytical of probabilities
     * and a Analytical of values. Then, a value drawn from this distribution takes each value corresponding to
     * its probability.
     * The values are already of the correct mixture type. You may want to apply a mixture allocation move
     * to change between the current value. The values themselves change automatically when the input parameters change.
     *
     * @copyright Copyright 2009-
     * @author The RevBayes Development Core Team (Sebastian Hoehna)
     * @since 2014-11-18, version 1.0
     */
    template <class mixtureType>
    class AnalyticalMixtureDistribution : public TypedDistribution< mixtureType >, public MemberObject< Simplex > {
        
    public:
        // constructor(s)
        AnalyticalMixtureDistribution(std::vector<TypedDistribution< mixtureType > *> base_dist, const TypedDagNode< Simplex > *p);
        AnalyticalMixtureDistribution(const AnalyticalMixtureDistribution<mixtureType> &d);
        
        // public member functions
        AnalyticalMixtureDistribution*                          clone(void) const override;                                                             //!< Create an independent clone
        double                                                  computeLnProbability(void) override;
        void                                                    executeMethod(const std::string &n, const std::vector<const DagNode*> &args, Simplex &rv) const override; //!< Map the member methods to internal function calls
        void                                                    redrawValue(void) override;
        void                                                    redrawValue(SimulationCondition c) override;
        void                                                    setValue(mixtureType *v, bool f=false) override;                                        //!< Set the current value, e.g. attach an observation (clamp)
        
        // special handling of state changes
        void                                                    getAffected(RbOrderedSet<DagNode *>& affected, const DagNode* affecter) override;       //!< Get affected nodes
        void                                                    keepSpecialization(const DagNode* affecter) override;
        void                                                    restoreSpecialization(const DagNode *restorer) override;
        void                                                    touchSpecialization(const DagNode *toucher, bool touchAll) override;
        
        // Clamping preparation remains the default no-op: components can disagree on constraints
        // or precision. Sequential repair would impose a component order on the observation.
        void                                                    repairCheckpointValue(mixtureType& v) override;

    protected:
        // Parameter management functions
        void                                                    swapParameterInternal(const DagNode *oldP, const DagNode *newP) override;               //!< Swap a parameter
        
        
    private:
        // helper methods
        
        // private members
        std::vector<TypedDistribution< mixtureType >* >         base_distributions;
        const TypedDagNode< Simplex >*                          probabilities;
        
        bool                                                    dirty;
        std::vector<double>                                     ln_probabilities;
    };
    
}

#include "RandomNumberFactory.h"
#include "RandomNumberGenerator.h"

#include <cassert>
#include <cmath>

template <class mixtureType>
RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::AnalyticalMixtureDistribution(std::vector<TypedDistribution< mixtureType > *> base_dists, const TypedDagNode< Simplex > *p) : TypedDistribution< mixtureType >( new mixtureType() ),
    base_distributions( base_dists ),
    probabilities( p )
{
    // add the parameters to our set (in the base class)
    // in that way other class can easily access the set of our parameters
    // this will also ensure that the parameters are not getting deleted before we do
    this->addParameter( probabilities );
        
    // let's initialize this distribution with a proper value
    if ( base_distributions.size() > 0  )
    {
        delete this->value;
        this->value = Cloner<mixtureType, IsDerivedFrom<mixtureType, Cloneable>::Is >::createClone( base_distributions[0]->getValue() );
    }
    
    // add the parameters of the distribution
    for ( size_t i=0; i<base_distributions.size(); ++i)
    {
        const std::vector<const DagNode*>& pars = base_distributions[i]->getParameters();
        for (std::vector<const DagNode*>::const_iterator it = pars.begin(); it != pars.end(); ++it)
        {
            this->addParameter( *it );
        }
        
        base_distributions[i]->setOwnsValue( false );
        base_distributions[i]->setValue( this->value, true );
    }
    
    ln_probabilities = std::vector<double>(base_distributions.size(), 0.0);
    dirty = true;
    
    this->redrawValue();
}


template <class mixtureType>
RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::AnalyticalMixtureDistribution( const AnalyticalMixtureDistribution<mixtureType> &d ) : TypedDistribution< mixtureType >(d),
    base_distributions(),
    probabilities( d.probabilities ),
    dirty( d.dirty ),
    ln_probabilities( d.ln_probabilities )
{
    
    // add the parameters of the distribution
    for ( size_t i=0; i<d.base_distributions.size(); ++i )
    {
        // first we need to clone the base distribution
        base_distributions.push_back( d.base_distributions[i]->clone() );
        
        const std::vector<const DagNode*>& prior_pars = base_distributions[i]->getParameters();
        for (std::vector<const DagNode*>::const_iterator it = prior_pars.begin(); it != prior_pars.end(); ++it)
        {
            this->addParameter( *it );
        }
        
        base_distributions[i]->setOwnsValue( false );
        base_distributions[i]->setValue( this->value, true );

    }
    
}



template <class mixtureType>
RevBayesCore::AnalyticalMixtureDistribution<mixtureType>* RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::clone( void ) const
{
    
    return new AnalyticalMixtureDistribution<mixtureType>( *this );
}



template <class mixtureType>
double RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::computeLnProbability( void )
{
    dirty = false;
    
#ifndef NDEBUG
    mixtureType* val_ptr = this->value;
    for ( size_t i=0; i<base_distributions.size(); ++i )
    {
        assert( val_ptr == &base_distributions[i]->getValue() );
    }
#endif
    const Simplex &probs = probabilities->getValue();
    for ( size_t i=0; i<base_distributions.size(); ++i )
    {
        // get the i-th base distribution
        TypedDistribution<mixtureType> *this_base_dist = base_distributions[i];
        
        // multiply with the prior probability for this base distribution (i.e., mixture type)
        ln_probabilities[i] = log( probs[i] );
        
        // now compute the probability for each value under this base distribution
//        const mixtureType &tmp_val = (*this->value);
//        this_base_dist->setValue( Cloner<mixtureType, IsDerivedFrom<mixtureType, Cloneable>::Is >::createClone( tmp_val ) );
        ln_probabilities[i] = this_base_dist->computeLnProbability();

    }
    
    double max_prob = ln_probabilities[0];
    for (size_t i=1; i<base_distributions.size(); ++i)
    {
        if ( ln_probabilities[i] > max_prob )
        {
            max_prob = ln_probabilities[i];
        }
    }
    
    // If every component has zero density, the mixture does too. Subtracting -infinity
    // from itself in the log-sum below would instead turn an impossible value into NaN.
    if (max_prob == RbConstants::Double::neginf) return max_prob;

    // safe summation of exp-transformed values
    double sum_probs = 0.0;
    for (size_t i=0; i<base_distributions.size(); ++i)
    {
        sum_probs += exp( ln_probabilities[i] - max_prob );
    }
    double ln_sum_probs = log( sum_probs ) + max_prob;
    
    
    return ln_sum_probs;
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::executeMethod(const std::string &n, const std::vector<const DagNode *> &args, Simplex &rv) const
{
    
    if ( n == "getMixtureProbabilities" )
    {
        rv = Simplex( base_distributions.size() );
        
        if (dirty == true)
        {
            const_cast< AnalyticalMixtureDistribution<mixtureType>* >(this)->computeLnProbability();
        }
        
        // first, find the maximum probability
        double max_prob = ln_probabilities[0];
        for (size_t i=1; i<base_distributions.size(); ++i)
        {
            if ( ln_probabilities[i] > max_prob )
            {
                max_prob = ln_probabilities[i];
            }
        }
        
        // next, compute the total probability needed for normalization
        double sum_probs = 0.0;
        for (size_t i=0; i<base_distributions.size(); ++i)
        {
            sum_probs += exp( ln_probabilities[i] - max_prob );
        }
        double ln_sum_probs = log( sum_probs ) + max_prob;
        
        // finally, compute each probability
        for (size_t i=0; i<base_distributions.size(); ++i)
        {
            rv[i] = exp( ln_probabilities[i] - ln_sum_probs );
        }
        
    }
    else
    {
        throw RbException() << "A Analytical-mixture distribution does not have a member method called '" << n << "'.";
    }
    
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::getAffected(RbOrderedSet<DagNode *> &affected, const DagNode* affecter)
{
    
    // also delegate to different base distributions
    for (int j = 0; j < base_distributions.size(); ++j)
    {
        TypedDistribution<mixtureType> *this_prior = base_distributions[j];
        this_prior->getAffected(affected, affecter);
    }
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::keepSpecialization( const DagNode* affecter )
{

    // also delegate to different base distributions
    for (int j = 0; j < base_distributions.size(); ++j)
    {
        TypedDistribution<mixtureType>* this_prior = base_distributions[j];
        this_prior->keep(affecter);
    }
    
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::redrawValue( void )
{
    
    const Simplex &probs = probabilities->getValue();
    
    RandomNumberGenerator *rng = GLOBAL_RNG;
    double u = rng->uniform01();
    size_t index = 0;
    while ( u > probs[index] )
    {
        u -= probs[index];
        ++index;
    }

    TypedDistribution<mixtureType> *selected_base_dist = base_distributions[index];
    selected_base_dist->redrawValue();

    (*this->value) = selected_base_dist->getValue();
        
    for (int i = 0; i< base_distributions.size(); ++i)
    {
        base_distributions[i]->setValue( this->value, true );
    }
    
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::redrawValue( SimulationCondition c )
{
    
    const Simplex &probs = probabilities->getValue();
    
    RandomNumberGenerator *rng = GLOBAL_RNG;
    double u = rng->uniform01();
    size_t index = 0;
    while ( u > probs[index] )
    {
        u -= probs[index];
        ++index;
    }
    
    TypedDistribution<mixtureType> *selected_base_dist = base_distributions[index];
    selected_base_dist->redrawValue( c );
    
    (*this->value) = selected_base_dist->getValue();
    
    for (int i = 0; i< base_distributions.size(); ++i)
    {
        base_distributions[i]->setValue( this->value, true );
    }
    
}


/** Swap a parameter of the distribution */
template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::swapParameterInternal( const DagNode *old_p, const DagNode *new_p )
{
    bool found = false;
    
    if (old_p == probabilities)
    {
        found = true;
        replaceNodeReference(probabilities, new_p);
    }
    else
    {
        for (int j = 0; j < base_distributions.size(); ++j)
        {
            
            TypedDistribution<mixtureType> *this_prior = base_distributions[j];
            // Skip absent parameters, but let errors from an actual replacement propagate.
            const auto& parameters = this_prior->getParameters();
            if (std::find(parameters.begin(), parameters.end(), old_p) != parameters.end())
            {
                this_prior->swapParameter(old_p,new_p);
                found = true;
            }
            
        }
        
    }
    
    if ( found == false )
    {
        throw RbException() << "Could not find the distribution parameter to be swapped: " << old_p->getName() << " to " << new_p->getName(); 
    }
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::restoreSpecialization( const DagNode *restorer )
{
    
    // only do this when the toucher was our parameters
    dirty = true;
    
    
    // also delegate to different base distributions
    for (int j = 0; j < base_distributions.size(); ++j)
    {
        TypedDistribution<mixtureType>* this_prior = base_distributions[j];
        this_prior->restore(restorer);
    }
    
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::setValue( mixtureType *v, bool force )
{
    
    // the base class frees the old value and stores the new one
    TypedDistribution<mixtureType>::setValue(v, force);
    
    // The components do not own the value, so each of them is pointed at the
    // value the mixture now holds. Without the force flag, a component would
    // copy into its old pointer, which the base class has just freed.
    for (size_t j = 0; j < base_distributions.size(); ++j)
    {
        base_distributions[j]->setValue( this->value, true );
    }
    
}


template <class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::touchSpecialization( const DagNode *toucher, bool touch_all )
{
    // only do this when the toucher was our parameters
    dirty = true;
    
    // also delegate to different base distributions
    for (int j = 0; j < base_distributions.size(); ++j)
    {
        TypedDistribution<mixtureType>* this_prior = base_distributions[j];
        this_prior->touch(toucher, touch_all);
    }
}

// Propagate checkpoint-only repair to the component distributions on the restored value.
template<class mixtureType>
void RevBayesCore::AnalyticalMixtureDistribution<mixtureType>::repairCheckpointValue(mixtureType& v)
{
    for (auto* component : base_distributions) component->repairCheckpointValue(v);
}

#endif
