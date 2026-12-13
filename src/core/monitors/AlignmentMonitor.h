#ifndef AlignmentMonitor_H
#define AlignmentMonitor_H

#include <cstdint>
#include <string>

#include "AbstractHomologousDiscreteCharacterData.h"
#include "TypedDagNode.h"
#include "VariableMonitor.h"

namespace RevBayesCore {

    class DagNode;

    /**
     * @brief Monitor that writes an alignment, the value of a variable, to a file.
     *
     * The file has one line for each sample: the iteration, and then one column
     * for each taxon, with the row of the taxon in the alignment. The first
     * line has the names of the taxa. The alignments of different samples can
     * have different numbers of characters, for example when the alignment is
     * changed during the analysis (see TKF91AlignmentProposal).
     *
     * A row is written character by character: a gap as "-", a missing
     * character as "?", a state by its symbol, and a character with more than
     * one possible state by its ambiguity code or, for data types without
     * such codes, as its states in parentheses with commas between them.
     * States that are numbers (the data type NaturalNumbers) can have more
     * than one digit, so the characters of such a row are separated by spaces.
     * Excluded characters are left out.
     */
    class AlignmentMonitor : public VariableMonitor {

    public:
                                                AlignmentMonitor(TypedDagNode<AbstractHomologousDiscreteCharacterData>* a, std::uint64_t g, const std::string& fname, const std::string& del); //!< Constructor: the alignment, the number of generations between samples, the file name and the separator

        AlignmentMonitor*                       clone(void) const override;                             //!< Clone the object

        void                                    monitorVariables(std::uint64_t gen) override;           //!< Write the rows of the alignment
        void                                    printFileHeader(void) override;                         //!< Write the names of the taxa
        void                                    swapNode(DagNode* oldN, DagNode* newN) override;        //!< Swap the variable

    private:

        TypedDagNode<AbstractHomologousDiscreteCharacterData>*  alignment;                              //!< The variable whose value is written
    };

}

#endif
