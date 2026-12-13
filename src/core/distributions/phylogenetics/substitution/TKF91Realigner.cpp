#include "TKF91Realigner.h"

#include <algorithm>
#include <cmath>

#include "RandomNumberGenerator.h"
#include "RbException.h"

using namespace RevBayesCore;


TKF91Realigner::TKF91Realigner(void) :
    num_nodes( 0 ),
    num_states( 0 ),
    left_probabilities( NULL ),
    right_probabilities( NULL ),
    stamp( 0 ),
    table_width( 0 )
{

}


/**
 * Choose the two nodes whose branches the scores are for: a residue of the
 * left profile is at the end of the branch of the left node, and a residue of
 * the right profile at the end of the branch of the right node. The scores
 * themselves are computed when they are asked for (see score).
 *
 * The sequence of the root tip has no branch of its own, so the left node can
 * be the root.
 */
void TKF91Realigner::chooseScores(size_t left, size_t right)
{

    if ( transition_probabilities[right] == NULL || ( tree.parent[left] >= 0 && transition_probabilities[left] == NULL ) )
    {
        throw RbException("TKF91: a branch of the tree has no transition probabilities.");
    }

    left_probabilities  = ( tree.parent[left] < 0 ) ? NULL : transition_probabilities[left];
    right_probabilities = transition_probabilities[right];

    // a new stamp makes all scores unknown
    const size_t nn = num_states * num_states;
    stamp++;
    if ( scores.size() != nn || stamp == 0 )
    {
        scores.assign(nn, 0.0);
        score_stamps.assign(nn, 0);
        stamp = 1;
    }
}


/**
 * The profile of a set of rows for the columns of a window: the columns of
 * the window in which at least one of the rows has a residue.
 *
 * @param rows      The rows of the alignment.
 * @param nc        The number of columns of the alignment.
 * @param cells     The alignment, by row.
 * @param pos       The first column of the window.
 * @param len       The number of columns of the window.
 */
TKF91Realigner::Profile TKF91Realigner::extract(const std::vector<size_t>& rows, size_t nc, const std::vector<int>& cells, size_t pos, size_t len) const
{

    std::vector<size_t> columns;
    for (size_t c=pos; c<pos+len; c++)
    {
        for (size_t r=0; r<rows.size(); r++)
        {
            if ( cells[rows[r] * nc + c] >= 0 )
            {
                columns.push_back(c);
                break;
            }
        }
    }

    Profile p;
    p.rows        = rows;
    p.num_columns = columns.size();
    p.cells.resize(rows.size() * columns.size());
    for (size_t r=0; r<rows.size(); r++)
    {
        for (size_t c=0; c<columns.size(); c++)
        {
            p.cells[r * columns.size() + c] = cells[rows[r] * nc + columns[c]];
        }
    }

    return p;
}


/**
 * Fill the Needleman-Wunsch table for two profiles. Entry (i, j) is the best
 * score of an alignment of the first i columns of the left profile with the
 * first j columns of the right one.
 */
void TKF91Realigner::fillTable(const Profile& left, const Profile& right)
{

    const size_t nl = left.num_columns;
    const size_t nr = right.num_columns;

    table_width = nr + 1;
    table.resize((nl + 1) * (nr + 1));

    table[0] = 0.0;
    for (size_t i=1; i<=nl; i++)
    {
        table[i * table_width] = table[(i - 1) * table_width] + gap_penalty;
    }
    for (size_t j=1; j<=nr; j++)
    {
        table[j] = table[j - 1] + gap_penalty;
    }

    for (size_t i=1; i<=nl; i++)
    {
        for (size_t j=1; j<=nr; j++)
        {
            const double s_left  = table[(i - 1) * table_width + j] + gap_penalty;
            const double s_right = table[i * table_width + j - 1] + gap_penalty;
            const double s_both  = table[(i - 1) * table_width + j - 1] + matchScore(left, right, i - 1, j - 1);
            table[i * table_width + j] = std::max(s_left, std::max(s_right, s_both));
        }
    }
}


/**
 * The score of column i of the left profile in the same column as column j
 * of the right profile: the average of the scores of the pairs of residues,
 * one from each profile. Gaps, and residues whose state is not known
 * exactly, are left out; without any pair the score is 0.
 */
double TKF91Realigner::matchScore(const Profile& left, const Profile& right, size_t i, size_t j) const
{

    const int n = (int)num_states;

    size_t count = 0;
    double total = 0.0;
    for (size_t l=0; l<left.rows.size(); l++)
    {
        const int x = left.cell(l, i);
        if ( x < 0 || x >= n )
        {
            continue;
        }
        for (size_t m=0; m<right.rows.size(); m++)
        {
            const int y = right.cell(m, j);
            if ( y < 0 || y >= n )
            {
                continue;
            }
            total += score((size_t)x, (size_t)y);
            count++;
        }
    }

    return ( count > 0 ) ? total / (double)count : 0.0;
}


/**
 * The probabilities of the three moves that lead to entry (i, j) of the
 * table: a column of the left profile only, a column of the right profile
 * only, or one of each in the same column. A move has probability
 * proportional to basis^score, and probability 0 when it is not possible.
 */
void TKF91Realigner::moveProbabilities(const Profile& left, const Profile& right, size_t i, size_t j, double& p_left, double& p_right, double& p_both) const
{

    static const double log_basis = std::log(basis);

    const bool can_left  = (i > 0);
    const bool can_right = (j > 0);
    const bool can_both  = (i > 0 && j > 0);

    const double s_left  = can_left  ? table[(i - 1) * table_width + j] + gap_penalty : 0.0;
    const double s_right = can_right ? table[i * table_width + j - 1] + gap_penalty : 0.0;
    const double s_both  = can_both  ? table[(i - 1) * table_width + j - 1] + matchScore(left, right, i - 1, j - 1) : 0.0;

    // take the largest score out before the scores go into the exponent, so
    // that a long window does not underflow
    double largest = can_left ? s_left : s_right;
    if ( can_right && s_right > largest )
    {
        largest = s_right;
    }
    if ( can_both && s_both > largest )
    {
        largest = s_both;
    }

    p_left  = can_left  ? std::exp((s_left  - largest) * log_basis) : 0.0;
    p_right = can_right ? std::exp((s_right - largest) * log_basis) : 0.0;
    p_both  = can_both  ? std::exp((s_both  - largest) * log_basis) : 0.0;

    const double sum = p_left + p_right + p_both;
    p_left  /= sum;
    p_right /= sum;
    p_both  /= sum;
}


/**
 * Propose a new alignment.
 *
 * @param nr                    The number of rows (the tips of the tree).
 * @param nc                    The number of columns.
 * @param cells                 The alignment by row (row * nc + column): -1
 *                              for a gap, a state, or a number not less than
 *                              the number of states for a residue whose
 *                              state is not known exactly. Every column must
 *                              have a residue.
 * @param extension_probability The probability of adding a column to the window.
 * @param rng                   The random number generator.
 * @param new_cells             The proposed alignment, by row.
 * @param new_nc                Its number of columns.
 *
 * @return The log of the Hastings ratio.
 */
double TKF91Realigner::propose(size_t nr, size_t nc, const std::vector<int>& cells, double extension_probability, RandomNumberGenerator& rng,
                               std::vector<int>& new_cells, size_t& new_nc)
{

    if ( cells.size() != nr * nc )
    {
        throw RbException("TKF91: the alignment does not have the size it was given.");
    }

    new_cells = cells;
    new_nc    = nc;

    // without columns, or with one sequence, there is one alignment only
    if ( nc == 0 || num_nodes < 2 )
    {
        return 0.0;
    }

    // the window
    size_t len = 1;
    while ( len < nc && rng.uniform01() < extension_probability )
    {
        len++;
    }
    size_t pos = (size_t)(rng.uniform01() * (double)(nc - len + 1));
    if ( pos > nc - len )
    {
        pos = nc - len;
    }

    // One profile for each node, and one more for the last step: the profile
    // of the root is the sequence of the root tip alone.
    const size_t root = num_nodes - 1;
    std::vector<Profile> proposed(num_nodes + 1);
    std::vector<Profile> current(num_nodes + 1);

    double ln_forward = 0.0;
    double ln_reverse = 0.0;
    for (size_t i=0; i<=num_nodes; i++)
    {
        if ( i < num_nodes && tree.sequence_row[i] >= 0 )
        {
            // a tip: its residues in the window
            const std::vector<size_t> rows(1, (size_t)tree.sequence_row[i]);
            proposed[i] = extract(rows, nc, cells, pos, len);
            current[i]  = proposed[i];
            continue;
        }

        // An interior node: align the profiles of its two descendants. The
        // last step: align the sequence of the root tip with the profile of
        // its descendant.
        const size_t left  = (i < num_nodes) ? (size_t)tree.left[i]  : root;
        const size_t right = (i < num_nodes) ? (size_t)tree.right[i] : (size_t)tree.left[root];

        chooseScores(left, right);

        // the proposal: draw a path through the table
        fillTable(proposed[left], proposed[right]);
        ln_forward += traceback(proposed[left], proposed[right], proposed[i], &rng);

        // the reverse: the path that gives the columns of the window as they are
        current[i] = extract(proposed[i].rows, nc, cells, pos, len);
        fillTable(current[left], current[right]);
        ln_reverse += traceback(current[left], current[right], current[i], NULL);
    }

    const Profile& result = proposed[num_nodes];
    if ( result.rows.size() != nr )
    {
        throw RbException("TKF91: the rows of the alignment are not the tips of the tree.");
    }

    // put the new columns in the place of the window
    const size_t len2 = result.num_columns;
    new_nc = nc - len + len2;
    new_cells.assign(nr * new_nc, -1);
    for (size_t r=0; r<nr; r++)
    {
        for (size_t c=0; c<pos; c++)
        {
            new_cells[r * new_nc + c] = cells[r * nc + c];
        }
        for (size_t c=pos+len; c<nc; c++)
        {
            new_cells[r * new_nc + c - len + len2] = cells[r * nc + c];
        }
    }
    for (size_t r=0; r<result.rows.size(); r++)
    {
        for (size_t c=0; c<len2; c++)
        {
            new_cells[result.rows[r] * new_nc + pos + c] = result.cell(r, c);
        }
    }

    // The window of the reverse proposal has len2 columns. A window of n
    // columns is chosen with probability proportional to extension^(n-1);
    // the number of positions and the factor for stopping are the same in
    // the two directions, because the window is the whole alignment in both
    // or in neither.
    double ln_hastings_ratio = ln_reverse - ln_forward;
    if ( len2 != len && extension_probability < 1.0 )
    {
        ln_hastings_ratio += ((double)len2 - (double)len) * std::log(extension_probability);
    }

    return ln_hastings_ratio;
}


/**
 * The score of a residue x in the left profile against a residue y in the
 * right one, for the two nodes at hand (see chooseScores):
 *
 *   log( sum_k P_left(x, k) P_right(k, y) / pi_y ),
 *
 * which for a time-reversible model is the log of P(x, y) / (pi_x pi_y). When
 * the left node is the root the sum is P_right(x, y). A score is computed the
 * first time it is asked for.
 */
double TKF91Realigner::score(size_t x, size_t y) const
{

    const size_t n = num_states;
    const size_t index = x * n + y;
    if ( score_stamps[index] != stamp )
    {
        double sum = 0.0;
        if ( left_probabilities == NULL )
        {
            sum = right_probabilities[x * n + y];
        }
        else
        {
            for (size_t k=0; k<n; k++)
            {
                sum += left_probabilities[x * n + k] * right_probabilities[k * n + y];
            }
        }
        scores[index]       = std::log(sum / frequencies[y]);
        score_stamps[index] = stamp;
    }

    return scores[index];
}


/**
 * Set the number of states and the stationary frequencies of the
 * substitution model. The tree must have been set. The transition
 * probabilities of the branches are to be given afterwards (see
 * setTransitionProbabilities).
 */
void TKF91Realigner::setSubstitutionModel(size_t ns, const std::vector<double>& f)
{

    if ( ns == 0 || f.size() != ns )
    {
        throw RbException("TKF91: the substitution model needs at least one state, and one frequency for each state.");
    }

    num_states  = ns;
    frequencies = f;
    transition_probabilities.assign(num_nodes, NULL);
    left_probabilities  = NULL;
    right_probabilities = NULL;
}


/**
 * Set the transition probabilities of the branch above a node: by rows, the
 * entry for a change from x to y at x * (number of states) + y. With rate
 * variation among sites this is the average over the rate categories. The
 * realigner keeps the pointer and does not copy the matrix, so the caller must
 * keep the matrix until the proposal has been made.
 */
void TKF91Realigner::setTransitionProbabilities(size_t node, const double* p)
{

    transition_probabilities[node] = p;
}


/**
 * Set the tree: in post-order and rooted at a tip (see TKF91Tree).
 */
void TKF91Realigner::setTree(const TKF91Tree& t)
{

    tree      = t;
    num_nodes = t.size();
}


/**
 * The path through the table for two profiles, from its last entry back to
 * its first.
 *
 * With a random number generator the path is drawn, and the profile it gives
 * is put in merged. Without one, the path is the one that gives the profile
 * in merged, which must hold the rows of the left profile followed by those
 * of the right profile, without a column of gaps only.
 *
 * @return The log of the probability of the path.
 */
double TKF91Realigner::traceback(const Profile& left, const Profile& right, Profile& merged, RandomNumberGenerator* rng) const
{

    const size_t num_left  = left.rows.size();
    const size_t num_right = right.rows.size();

    // the moves of the path, from the last column to the first: 0 for a
    // column of the left profile, 1 for one of the right, 2 for one of each
    std::vector<int> moves;

    size_t i = left.num_columns;
    size_t j = right.num_columns;
    size_t column = (rng == NULL) ? merged.num_columns : 0;
    double ln_probability = 0.0;

    while ( i > 0 || j > 0 )
    {
        double p_left, p_right, p_both;
        moveProbabilities(left, right, i, j, p_left, p_right, p_both);

        int move = 2;
        if ( rng != NULL )
        {
            const double u = rng->uniform01();
            if ( u < p_left )
            {
                move = 0;
            }
            else if ( u < p_left + p_right )
            {
                move = 1;
            }
            else if ( i == 0 )
            {
                move = 1;                       // not possible but for rounding
            }
            else if ( j == 0 )
            {
                move = 0;
            }
        }
        else
        {
            if ( column == 0 )
            {
                throw RbException("TKF91: the alignment and the profiles of its parts do not agree.");
            }
            column--;

            bool left_has_residue = false;
            for (size_t r=0; r<num_left && left_has_residue == false; r++)
            {
                left_has_residue = (merged.cell(r, column) >= 0);
            }
            bool right_has_residue = false;
            for (size_t r=0; r<num_right && right_has_residue == false; r++)
            {
                right_has_residue = (merged.cell(num_left + r, column) >= 0);
            }
            move = ( left_has_residue && right_has_residue ) ? 2 : ( left_has_residue ? 0 : 1 );

            if ( (move != 1 && i == 0) || (move != 0 && j == 0) )
            {
                throw RbException("TKF91: the alignment and the profiles of its parts do not agree.");
            }
        }

        ln_probability += std::log( move == 0 ? p_left : ( move == 1 ? p_right : p_both ) );
        moves.push_back(move);
        if ( move != 1 )
        {
            i--;
        }
        if ( move != 0 )
        {
            j--;
        }
    }

    if ( rng == NULL )
    {
        if ( column != 0 )
        {
            throw RbException("TKF91: the alignment and the profiles of its parts do not agree.");
        }
        return ln_probability;
    }

    // the profile the path gives
    merged.rows = left.rows;
    merged.rows.insert(merged.rows.end(), right.rows.begin(), right.rows.end());
    merged.num_columns = moves.size();
    merged.cells.assign(merged.rows.size() * merged.num_columns, -1);

    size_t next_left  = 0;
    size_t next_right = 0;
    for (size_t c=0; c<merged.num_columns; c++)
    {
        const int move = moves[merged.num_columns - 1 - c];
        if ( move != 1 )
        {
            for (size_t r=0; r<num_left; r++)
            {
                merged.cells[r * merged.num_columns + c] = left.cell(r, next_left);
            }
            next_left++;
        }
        if ( move != 0 )
        {
            for (size_t r=0; r<num_right; r++)
            {
                merged.cells[(num_left + r) * merged.num_columns + c] = right.cell(r, next_right);
            }
            next_right++;
        }
    }

    return ln_probability;
}
