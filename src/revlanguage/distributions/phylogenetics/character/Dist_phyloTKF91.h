#ifndef Dist_phyloTKF91_H
#define Dist_phyloTKF91_H

#include <string>

#include "Dist_phyloIndelProcess.h"

namespace RevLanguage {

    class TypeSpec;

    /**
     * @brief The Rev wrapper of the TKF91 model of an alignment on a tree.
     *
     * See RevBayesCore::PhyloTKF91 for the model.
     */
    class Dist_phyloTKF91 : public Dist_phyloIndelProcess {

    public:
                                                        Dist_phyloTKF91(void);                                                                   //!< Constructor
        virtual                                        ~Dist_phyloTKF91(void);                                                                   //!< Destructor

        // Basic utility functions
        Dist_phyloTKF91*                                clone(void) const;                                                                      //!< Clone the object
        static const std::string&                       getClassType(void);                                                                     //!< Get Rev type
        static const TypeSpec&                          getClassTypeSpec(void);                                                                 //!< Get class type spec
        std::string                                     getDistributionFunctionName(void) const;                                                //!< Get the Rev-name for this distribution.
        const TypeSpec&                                 getTypeSpec(void) const;                                                                //!< Get the type spec of the instance
        const MemberRules&                              getParameterRules(void) const;                                                          //!< Get member rules (const)

    protected:

        std::string                                     getModelName(void) const { return "TKF91"; }                                            //!< The name of the model, for printValue
        RevBayesCore::AbstractPhyloIndelProcess*        makeDistribution(RevBayesCore::TypedDagNode<RevBayesCore::Tree>* tau, RevBayesCore::TypedDagNode<RevBayesCore::RateGenerator>* rm,
                                                                         RevBayesCore::TypedDagNode<double>* lambda, RevBayesCore::TypedDagNode<double>* mu,
                                                                         RevBayesCore::AbstractHomologousDiscreteCharacterData* empty, RevBayesCore::AbstractDiscreteTaxonData* row) const; //!< Make the core distribution

    };

}

#endif
