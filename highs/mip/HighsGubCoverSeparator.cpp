/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsGubCoverSeparator.h"

#include <algorithm>
#include <vector>

#include "mip/HighsMipSolverData.h"
#include "mip/HighsTransformedLp.h"
#include "util/HighsCDouble.h"

void HighsGubCoverSeparator::separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                                HighsLpAggregator&,
                                                HighsTransformedLp& transLp,
                                                HighsCutPool& cutpool) {
  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();
  HighsMipSolverData& data = *mipsolver.mipdata_;
  // Bound the extra work to the first two separation rounds at the main root.
  if (mipsolver.submip || data.num_nodes != 0 || getNumCalls() > 2) return;

  const HighsDomain& globaldom = transLp.getGlobaldom();
  const double feastol = data.feastol;

  const auto& table = data.cliquetable;
  if (table.numCliques() == 0) return;
  const auto& sol = lpRelaxation.getSolution().col_value;
  using Literal = HighsCliqueTable::CliqueVar;
  struct Group {
    std::vector<Literal> members;
    double weight;
    double activity;
  };

  int64_t queries = 0;
  HighsInt added = 0;
  for (HighsInt row = 0; row < mipsolver.numRow(); ++row) {
    HighsInt len;
    const HighsInt* indices;
    const double* values;
    data.getRow(row, len, indices, values);
    if (len < 3 || len > 64) continue;
    if (!std::all_of(indices, indices + len,
                     [&](HighsInt col) { return globaldom.isBinary(col); }))
      continue;

    for (HighsInt sign : {1, -1}) {
      HighsCDouble capacity =
          sign > 0 ? mipsolver.rowUpper(row) : -mipsolver.rowLower(row);
      if (capacity >= kHighsInf) continue;
      // Complement negative terms, then partition the support into
      // disjoint sets of pairwise incompatible literals.
      std::vector<Group> groups;
      for (HighsInt k = 0; k < len; ++k) {
        const double a = sign * values[k];
        Literal lit(indices[k], a > 0);
        if (a < 0) capacity -= a;
        const double weight = std::abs(a);
        const double activity = lit.weight(sol);
        auto compatible = [&](const Group& group) {
          for (Literal other : group.members) {
            if (!table.haveCommonClique(queries, lit, other)) return false;
          }
          return true;
        };
        auto group = std::find_if(groups.begin(), groups.end(), compatible);
        if (queries > 100000) return;
        if (group == groups.end()) {
          groups.push_back({{lit}, weight, activity});
        } else {
          group->members.push_back(lit);
          group->weight = std::min(group->weight, weight);
          group->activity += activity;
        }
      }
      if (groups.size() == static_cast<size_t>(len) || capacity <= feastol)
        continue;

      // Each group sum is binary. Selecting it consumes at least its
      // minimum weight. Seek a cover with total LP deficit below one.
      std::sort(
          groups.begin(), groups.end(), [](const Group& a, const Group& b) {
            return (1 - a.activity) / a.weight < (1 - b.activity) / b.weight;
          });
      HighsCDouble sum = 0;
      double deficit = 0;
      HighsInt count = 0;
      bool hasGroup = false;
      const double tolerance =
          feastol * std::max(10.0, static_cast<double>(capacity));
      for (const Group& group : groups) {
        sum += group.weight;
        deficit += 1 - group.activity;
        hasGroup |= group.members.size() > 1;
        ++count;
        if (sum - capacity > tolerance) break;
      }
      if (!hasGroup || count < 2 || sum - capacity <= tolerance ||
          deficit >= 1 - 10 * feastol)
        continue;

      // At most count - 1 groups can be selected. Expand their sums
      // and move the constants from complemented literals to the RHS.
      std::vector<HighsInt> cols;
      std::vector<double> coeffs;
      double rhs = count - 1;
      for (HighsInt i = 0; i < count; ++i) {
        for (Literal lit : groups[i].members) {
          cols.push_back(lit.col);
          coeffs.push_back(lit.val ? 1 : -1);
          if (!lit.val) --rhs;
        }
      }
      if (cutpool.addCut(mipsolver, cols.data(), coeffs.data(),
                         static_cast<HighsInt>(cols.size()), rhs, true) >= 0)
        ++added;
      if (added == 20) return;
    }
  }
}
