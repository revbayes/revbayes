#ifndef Dist_phyloTKF91_H
#define Dist_phyloTKF91_H

#include <iosfwd>
#include <string>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlAbstractHomologousDiscreteCharacterData.h"
#include "RlTypedDistribution.h"
#include "TypedDistribution.h"

namespace RevLanguage {

    class TypeSpec;

    /**
     * @brief The Rev wrapper of the TKF91 model of an alignment on a tree.
     *
     * See RevBayesCore::PhyloTKF91 for the model.
     */
    class Dist_phyloTKF91 : public TypedDistribution< AbstractHomologousDiscreteCharacterData > {

    public:
                                                        Dist_phyloTKF91(void);                                                          //!< Constructor
        virtual                                        ~Dist_phyloTKF91(void);                                                          //!< Destructor

        // Basic utility functions
        Dist_phyloTKF91*                                clone(void) const;                                                                      //!< Clone the object
        static const std::string&                       getClassType(void);                                                                     //!< Get Rev type
        static const TypeSpec&                          getClassTypeSpec(void);                                                                 //!< Get class type spec
        std::string                                     getDistributionFunctionName(void) const;                                                //!< Get the Rev-name for this distribution.
        const TypeSpec&                                 getTypeSpec(void) const;                                                                //!< Get the type spec of the instance
        const MemberRules&                              getParameterRules(void) const;                                                          //!< Get member rules (const)
        void                                            printValue(std::ostream& o) const;                                                      //!< Print the general information on the function ('usage')

        // Distribution functions you have to override
        RevBayesCore::TypedDistribution< RevBayesCore::AbstractHomologousDiscreteCharacterData >*      createDistribution(void) const;  //!< Create the internal distribution object

    protected:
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
