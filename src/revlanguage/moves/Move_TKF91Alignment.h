#ifndef Move_TKF91Alignment_H
#define Move_TKF91Alignment_H

#include <ostream>
#include <string>

#include "RlMove.h"

namespace RevLanguage {

    /**
     * @brief Rev wrapper of the alignment move for a variable with the TKF91 distribution or the
     *        Poisson Indel Process.
     *
     * The move takes a window of adjacent columns of the alignment, takes the
     * gaps out, and aligns the residues of the window again along the tree.
     * See TKF91AlignmentProposal for the details.
     */
    class Move_TKF91Alignment : public Move {

    public:

        Move_TKF91Alignment(void);                                                                                                              //!< Default constructor

        // Basic utility functions
        virtual Move_TKF91Alignment*                clone(void) const;                                                                          //!< Clone object
        void                                        constructInternalObject(void);                                                              //!< We construct the a new internal move.
        static const std::string&                   getClassType(void);                                                                         //!< Get Rev type
        static const TypeSpec&                      getClassTypeSpec(void);                                                                     //!< Get class type spec
        std::string                                 getMoveName(void) const;                                                                    //!< Get the name used for the constructor function in Rev.
        const MemberRules&                          getParameterRules(void) const;                                                              //!< Get member rules (const)
        virtual const TypeSpec&                     getTypeSpec(void) const;                                                                    //!< Get language type of the object
        virtual void                                printValue(std::ostream& o) const;                                                          //!< Print value (for user)

    protected:

        void                                        setConstParameter(const std::string& name, const RevPtr<const RevVariable> &var);           //!< Set member variable

        RevPtr<const RevVariable>                   x;                                                                                          //!< The alignment
        RevPtr<const RevVariable>                   extension;                                                                                  //!< The probability of adding a column to the window
        RevPtr<const RevVariable>                   tune;                                                                                       //!< Whether to tune that probability

    };

}

#endif
