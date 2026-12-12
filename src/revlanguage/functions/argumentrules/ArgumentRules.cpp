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

#include <sstream>
#include <utility>
#include "ArgumentRules.h"
#include "ArgumentRule.h"

using namespace RevLanguage;

ArgumentRules::iterator ArgumentRules::begin()
{
    return rules.begin();
}

ArgumentRules::const_iterator ArgumentRules::begin() const
{
    return rules.begin();
}

const ArgumentRule& ArgumentRules::operator[](size_t index) const
{
    return *rules[index];
}

void ArgumentRules::clear()
{
    rules.clear();
}

ArgumentRules::iterator ArgumentRules::end()
{
    return rules.end();
}

ArgumentRules::const_iterator ArgumentRules::end() const
{
    return rules.end();
}

void ArgumentRules::insert(const_iterator it, std::shared_ptr<const ArgumentRule> rule)
{
    rules.insert(it, std::move(rule));
}

// Retain the source handles before insertion so ranges from this same container remain valid.
void ArgumentRules::insert(const_iterator it, const_iterator first, const_iterator last)
{
    std::vector<std::shared_ptr<const ArgumentRule>> copy(first, last);
    rules.insert(it, copy.begin(), copy.end());
}

/** Append a shared immutable rule. */
void ArgumentRules::push_back(std::shared_ptr<const ArgumentRule> rule)
{
    rules.push_back(std::move(rule));
}

/** Prepend a shared immutable rule. */
void ArgumentRules::push_front(std::shared_ptr<const ArgumentRule> rule)
{
    rules.insert(rules.begin(), std::move(rule));
}

/** Get the size of the vector. We delegate to the member. */
size_t ArgumentRules::size() const
{
    return rules.size();
}

void ArgumentRules::printValue(std::ostream& o) const
{
    o << " (";
    for (size_t i=0; i<size(); i++)
    {
        if (i != 0)
        {
            o << ", ";
        }
        (*this)[i].printValue(o);
    }
    o << ")";
}

std::string ArgumentRules::show() const
{
    std::stringstream o;
    printValue(o);
    return o.str();
}
