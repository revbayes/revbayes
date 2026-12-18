#ifndef Mntr_CTMCStochasticMap_H
#define Mntr_CTMCStochasticMap_H

#include <ostream>
#include <string>

#include "RevObject.h"
#include "RevPtr.h"
#include "RevVariable.h"
#include "RlFileMonitor.h"

namespace RevLanguage {

    class TypeSpec;

    /**
     * @brief The Rev monitor mnCTMCStochasticMap, which writes histories of all sites of an alignment under a substitution model to a file.
     *
     * See RevBayesCore::CTMCStochasticMapMonitor for the format of the file.
     */
    class Mntr_CTMCStochasticMap : public FileMonitor {

    public:

                                                        Mntr_CTMCStochasticMap(void);                                                                   //!< Default constructor

        // Basic utility functions
        virtual Mntr_CTMCStochasticMap*                         clone(void) const;                                                                      //!< Clone object
        void                                            constructInternalObject(void);                                                          //!< We construct the a new internal monitor.
        static const std::string&                       getClassType(void);                                                                     //!< Get Rev type
        static const TypeSpec&                          getClassTypeSpec(void);                                                                 //!< Get class type spec
        std::string                                     getMonitorName(void) const;                                                             //!< Get the name used for the constructor function in Rev.
        const MemberRules&                              getParameterRules(void) const;                                                          //!< Get member rules (const)
        virtual const TypeSpec&                         getTypeSpec(void) const;                                                                //!< Get language type of the object
        virtual void                                    printValue(std::ostream& o) const;                                                      //!< Print value (for user)

    protected:

        void                                            setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var);       //!< Set member variable

        RevPtr<const RevVariable>                       ctmc;                                                                                   //!< The variable with the alignment

    };

}

#endif
