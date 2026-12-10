#ifndef RlSimplex_H
#define RlSimplex_H


#include <cstddef>
#include <iostream>
#include <memory>
#include <vector>
#include <string>

#include "Probability.h"
#include "Simplex.h"
#include "TypedDagNode.h"
#include "RlContainer.h"
#include "ConstantNode.h"
#include "DagNode.h"
#include "DeterministicNode.h"
#include "DynamicNode.h"
#include "IndirectReferenceFunction.h"
#include "ModelObject.h"
#include "RevObject.h"
#include "RevPtr.h"
#include "RlConstantNode.h"
#include "TypedFunction.h"
#include "UserFunctionNode.h"

namespace RevLanguage {
class Argument;
class RevVariable;
class TypeSpec;
    
    /**
     * @brief Rev simplex variable class
     *
     * Wraps a core Simplex as a Rev container. Element copies are Probability wrappers;
     * the underlying values can be accessed through getValue(). Composite-container
     * assignment is disabled to preserve the simplex representation.
     */
    
    class Simplex : public ModelObject<RevBayesCore::Simplex>, public Container {
        
    public:
        Simplex(void);                                                                                                  //!< Construct empty simplex
        Simplex(const RevBayesCore::Simplex& v);                                                                        //!< Construct simplex from double (real) vector
        Simplex(RevBayesCore::TypedDagNode<RevBayesCore::Simplex>* c);                                                  //!< Construct simplex from DAG node

        virtual                                    ~Simplex(void);                                                      //!< Destructor        

        // Basic utility functions you have to override
        virtual RevObject*                          convertTo(const TypeSpec& type) const override;                     //!< Convert to type
        virtual Simplex*                            clone(void) const override;                                         //!< Clone object
        void                                        constructInternalObject(void) override;                             //!< We construct the a new internal MCMC object.
        RevPtr<RevVariable>                         executeMethod( std::string const &name, const std::vector<Argument> &args, bool &found ) override;
        static const std::string&                   getClassType(void);                                                 //!< Get Rev type
        static const TypeSpec&                      getClassTypeSpec(void);                                             //!< Get class type spec
        std::string                                 getConstructorFunctionName(void) const override;                    //!< Get the name used for the constructor function in Rev.
        std::vector<std::string>                    getConstructorFunctionAliases(void) const override;                 //!< Get the aliases used for the constructor function in Rev.

        const MemberRules&                          getParameterRules(void) const override;                             //!< Get member rules (const)
        virtual const TypeSpec&                     getTypeSpec(void) const override;                                   //!< Get language type of the object
        std::unique_ptr<RevObject>                  copyElement(size_t idx) const override;
        double                                      isConvertibleTo( const TypeSpec& type, bool convert_by_value ) const override;
        void                                        initMethods(void);
        void                                        printValue( std::ostream& o, bool user ) const override;
        virtual void                                push_back(const double &x);                                         //!< Append element to end
        virtual void                                push_back(const Probability &x);                                    //!< Append element to end
        virtual void                                push_back(const RevObject &x) override;                             //!< Append element to end
        virtual size_t                              size(void) const override;                                          //!< Get number of elements in container

        // ModelVector functions that we override here to stop inappropriate actions
        void                                        sort(void);                                                         //!< Sort vector
        void                                        unique(void);                                                       //!< Remove consecutive duplicates
        
        virtual bool                                allowsModificationToCompositeContainer(void) const override { return false;} //!< Does an object of this type allow transformation into a composite container?
        
    protected:
        void                                        setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var) override; //!< Set member variable

        std::vector<RevPtr<const RevVariable> >     args;
        
    };
    
}


#endif

