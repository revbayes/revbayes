#ifndef DistributionValue_H
#define DistributionValue_H

#include <memory>

namespace RevBayesCore {

    template <class variableType>
    class TypedDistribution;

    /**
     * The value of a random variable, as held by a distribution.
     *
     * The pointer to the value lives in one place, and that place alone frees the value.
     * Usually a single distribution holds it. A distribution that wraps other distributions
     * of the same variable (a constrained tree distribution around a tree prior, a mixture
     * around its components) holds it together with them: all of them read the same pointer,
     * so when any of them replaces the value, the others see the new one, and the value
     * is freed once, when the last of them is destroyed.
     *
     * Reading works as with a plain pointer (value->f(), *value, value == NULL), plus get()
     * where an actual pointer is needed. Replacing or freeing the value is reserved to
     * TypedDistribution (replaceValue, useValueOf, setValue), so "delete value" and
     * "value = ..." in a derived class do not compile.
     */
    template <class variableType>
    class DistributionValue {

    public:
        variableType*                       get(void) const { return storage->pointer; }                    //!< The current value (may be NULL)
        variableType&                       operator*(void) const { return *storage->pointer; }
        variableType*                       operator->(void) const { return storage->pointer; }

        friend bool                         operator==(const DistributionValue &a, const variableType *b) { return a.get() == b; }
        friend bool                         operator!=(const DistributionValue &a, const variableType *b) { return a.get() != b; }
        friend bool                         operator==(const variableType *a, const DistributionValue &b) { return a == b.get(); }
        friend bool                         operator!=(const variableType *a, const DistributionValue &b) { return a != b.get(); }

    private:
        friend class TypedDistribution<variableType>;

        struct Storage {
            Storage(variableType *v) : pointer( v ) {}
            Storage(const Storage &s) = delete;
            Storage&                        operator=(const Storage &s) = delete;
            ~Storage(void) { delete pointer; }

            variableType*                   pointer;
        };

        explicit                            DistributionValue(variableType *v) : storage( std::make_shared<Storage>( v ) ) {}
                                            DistributionValue(const DistributionValue &v) = delete;
        DistributionValue&                  operator=(const DistributionValue &v) = delete;

        void                                replace(variableType *v);                                       //!< Free the current value and hold v instead
        void                                useStorageOf(const DistributionValue &v) { storage = v.storage; } //!< Hold the same value as v from now on

        std::shared_ptr<Storage>            storage;
    };

}


template <class variableType>
void RevBayesCore::DistributionValue<variableType>::replace(variableType *v)
{

    if ( storage->pointer != v )
    {
        delete storage->pointer;
        storage->pointer = v;
    }

}

#endif
