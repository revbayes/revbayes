#ifndef Dist_phyloIndelProcess_H
#define Dist_phyloIndelProcess_H

#include <iosfwd>
#include <string>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlTypedDistribution.h"
#include "TypedDistribution.h"

namespace RevBayesCore {
    class AbstractDiscreteTaxonData;
    class AbstractPhyloIndelProcess;
    class RateGenerator;
    class Tree;
    template <class valueType> class TypedDagNode;
}

namespace RevLanguage {

    class TypeSpec;

    /**
     * @brief The shared part of the Rev wrappers of the models of an alignment
     *        on a tree with insertion and deletion (see Dist_phyloTKF91 and
     *        Dist_phyloPIP).
     *
     * The models have the same arguments and the same kind of value. This
     * class holds the arguments and makes the core distribution from them; a
     * model gives its names, the description of its insertion rate, and the
     * core distribution (see RevBayesCore::AbstractPhyloIndelProcess).
     */
    class Dist_phyloIndelProcess : public TypedDistribution< AbstractHomologousDiscreteCharacterData > {

    public:
                                                        Dist_phyloIndelProcess(void);                                                           //!< Constructor
        virtual                                        ~Dist_phyloIndelProcess(void);                                                           //!< Destructor

        void                                            printValue(std::ostream& o) const;                                                      //!< Print the general information on the function ('usage')

        // Distribution functions you have to override
        RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >*      createDistribution(void) const;  //!< Create the internal distribution object

    protected:

        void                                            addParameterRules(MemberRules& dist_member_rules, const std::string& insertion_rate_description) const; //!< Add the rules of the arguments
        virtual std::string                             getModelName(void) const = 0;                                                           //!< The name of the model, for printValue
        virtual RevBayesCore::AbstractPhyloIndelProcess* makeDistribution(RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau, RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm,
                                                                         RevBayesCore::TypedDagNode<double>* lambda, RevBayesCore::TypedDagNode<double>* mu,
                                                                         RevBayesCore::AbstractHomologousDiscreteCharacterData* empty, RevBayesCore::AbstractDiscreteTaxonData* row) const = 0; //!< Make the core distribution
        void                                            setConstParameter(const std::string& name, const RevPtr<const RevVariable>& var);       //!< Set member variable

    private:
        RevPtr<const RevVariable>                       tree;                                                                           //!< The tree
        RevPtr<const RevVariable>                       q;                                                                              //!< The rate matrix
        RevPtr<const RevVariable>                       insertion_rate;                                                                 //!< The insertion rate
        RevPtr<const RevVariable>                       deletion_rate;                                                                  //!< The deletion rate
        RevPtr<const RevVariable>                       rate;                                                                           //!< The branch rate or rates
        RevPtr<const RevVariable>                       site_rates;                                                                     //!< The rates of the rate categories
        RevPtr<const RevVariable>                       type;                                                                           //!< The data type of the alignment
    };

}

#endif
