#ifndef TKF91BranchFactors_H
#define TKF91BranchFactors_H

#include <cmath>

namespace RevBayesCore {

    /**
     * @brief The TKF91 probabilities of one branch.
     *
     * These are the factors of equation (1) of Lunter et al. (2003). For a branch
     * of length t, with insertion rate lambda and deletion rate mu,
     *
     *     beta = (1 - e^{(lambda-mu) t}) / (mu - lambda e^{(lambda-mu) t})
     *     B    = lambda beta                                  a link has one more child
     *     E    = mu beta                                      a link dies with no descendants
     *     H    = e^{-mu t} (1 - lambda beta)                  a link survives
     *     N    = (1 - e^{-mu t} - mu beta) (1 - lambda beta)  a link dies but leaves descendants
     *
     * Written like this, the formulas lose digits in two places. When lambda is
     * close to mu, the numerator and the denominator of beta are both differences
     * of nearly equal numbers. When the branch is short, N is of order
     * lambda mu t^2 / 2 but is the difference of terms of order 1.
     *
     * The functions here use the same quantities in a form with no such
     * differences. With
     *
     *     x   = (mu - lambda) t
     *     y   = lambda t
     *     phi = (1 - e^{-x}) / x        (phi = 1 when x = 0)
     *     D   = 1 + y phi
     *
     * the factors are
     *
     *     beta  = t phi / D
     *     B     = y phi / D
     *     1 - B = 1 / D
     *     E     = mu t phi / D
     *     H     = e^{-mu t} / D
     *     N     = e^{-mu t} (e^{y} - 1 - y phi) / D^2
     *
     * and e^{y} - 1 - y phi = (e^{y} - 1 - y) + y (1 - phi) is a sum of two terms
     * that are not negative. Each is computed from its power series when its
     * argument is small.
     *
     * At the root the branch is infinitely long: beta = 1/mu, B = lambda/mu,
     * E = 1 and H = N = 0.
     *
     * Thorne JL, Kishino H, Felsenstein J. 1991. An evolutionary model for maximum
     * likelihood alignment of DNA sequences. Journal of Molecular Evolution 33:114-124.
     *
     * Lunter GA, Miklos I, Song YS, Hein J. 2003. An efficient algorithm for statistical
     * multiple alignment on arbitrary phylogenetic trees. Journal of Computational
     * Biology 10:869-889.
     */
    namespace TKF91 {

        struct BranchFactors {

            double  beta;                                                                                                           //!< beta of Thorne et al. (1991)
            double  birth;              //!< B
            double  one_minus_birth;    //!< 1 - B
            double  extinction;         //!< E
            double  homologous;         //!< H
            double  non_homologous;     //!< N
        };

        /** e^y - 1 - y for 0 <= y <= 1, from the power series y^2/2! + y^3/3! + ... */
        inline double expMinusOneMinusArg(double y)
        {

            double term = 0.5 * y * y;
            double sum = term;
            for (int k=3; k<40; k++)
            {
                term *= y / k;
                sum += term;
                if (term <= 1.0e-17 * sum)
                {
                    break;
                }
            }
            return sum;
        }

        /**
         * 1 - phi(x) = (x - 1 + e^{-x}) / x for x >= 0. For x < 1 this is the
         * power series x/2! - x^2/3! + x^3/4! - ...
         */
        inline double oneMinusPhi(double x)
        {

            if (x >= 1.0)
            {
                return (x + std::expm1(-x)) / x;
            }
            double term = 0.5 * x;
            double sum = term;
            for (int k=3; k<40; k++)
            {
                term *= -x / k;
                sum += term;
                if (std::fabs(term) <= 1.0e-17 * std::fabs(sum))
                {
                    break;
                }
            }
            return sum;
        }

        /** The factors of a branch of length t >= 0. Requires 0 < lambda <= mu. */
        inline BranchFactors branchFactors(double lambda, double mu, double t)
        {

            const double x = (mu - lambda) * t;
            const double y = lambda * t;
            const double phi = (x > 0.0) ? -std::expm1(-x) / x : 1.0;
            const double d = 1.0 + y * phi;
            const double exp_mu_t = std::exp(-mu * t);

            BranchFactors f;
            f.beta            = t * phi / d;
            f.birth           = y * phi / d;
            f.one_minus_birth = 1.0 / d;
            f.extinction      = mu * t * phi / d;
            f.homologous      = exp_mu_t / d;
            if (y <= 1.0)
            {
                f.non_homologous = exp_mu_t * (expMinusOneMinusArg(y) + y * oneMinusPhi(x)) / (d * d);
            }
            else
            {
                // no loss of digits here, and e^{y} cannot overflow
                f.non_homologous = (std::exp(-x) - exp_mu_t * d) / (d * d);
            }
            return f;
        }

        /** The factors at the root, where the branch is infinitely long. */
        inline BranchFactors rootFactors(double lambda, double mu)
        {

            BranchFactors f;
            f.beta            = 1.0 / mu;
            f.birth           = lambda / mu;
            f.one_minus_birth = (mu - lambda) / mu;
            f.extinction      = 1.0;
            f.homologous      = 0.0;
            f.non_homologous  = 0.0;
            return f;
        }

    }

}

#endif
