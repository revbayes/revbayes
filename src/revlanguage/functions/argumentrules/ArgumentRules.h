/**
 * @file
 * This file contains the declaration of ArgumentRules, which is
 * the container for argument rules. Copies have independent sequences
 * that share their immutable rule objects.
 *
 * @brief Declaration of ArgumentRules
 *
 * (c) Copyright 2009-
 * @date Last modified: $Date$
 * @author The RevBayes Development Core Team
 * @license GPL version 3
 * @version 1.0
 * @since 2012-02-13, version 1.0
 *
 * $Id$
 */

#ifndef ArgumentRules_H
#define ArgumentRules_H



#include <cstddef>
#include <memory>
#include <iosfwd>
#include <string>
#include <vector>

namespace RevLanguage {

    class ArgumentRule;

    class ArgumentRules {
    
    public:
        typedef std::vector<std::shared_ptr<const ArgumentRule>>::iterator        iterator;
        typedef std::vector<std::shared_ptr<const ArgumentRule>>::const_iterator  const_iterator;
        
        ArgumentRules() = default;
        ArgumentRules(const ArgumentRules& a) = default;
        ArgumentRules(ArgumentRules&& a) noexcept = default;
        virtual                                    ~ArgumentRules() = default;
    
        ArgumentRules&                              operator=(const ArgumentRules& a) = default;
        ArgumentRules&                              operator=(ArgumentRules&& a) noexcept = default;
        const ArgumentRule&                         operator[](size_t index) const;
    
        iterator                                    begin(void);
        const_iterator                              begin(void) const;
        void                                        clear(void);
        iterator                                    end(void);
        const_iterator                              end(void) const;
        void                                        insert(const_iterator it, std::shared_ptr<const ArgumentRule> rule);
        void                                        insert(const_iterator it, const_iterator first, const_iterator last);
        void                                        push_back(std::shared_ptr<const ArgumentRule> rule);
        void                                        push_front(std::shared_ptr<const ArgumentRule> rule);
        size_t                                      size(void) const;
        void                                        printValue(std::ostream& o) const;
        std::string                                 show() const;

    private:
    
        std::vector<std::shared_ptr<const ArgumentRule>>                  rules;
    
    };
    
}

#endif
