/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsKnapsackSeparator.h"

#include <algorithm>
#include <vector>

#include "mip/HighsCutGeneration.h"
#include "mip/HighsMipSolverData.h"

void HighsKnapsackSeparator::separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                                HighsLpAggregator&,
                                                HighsTransformedLp& transLp,
                                                HighsCutPool& cutpool) {
  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();
  HighsMipSolverData& data = *mipsolver.mipdata_;
  // Bound the extra work to the first two separation rounds at the main root.
  if (mipsolver.submip || data.num_nodes != 0 || getNumCalls() > 2) return;

  const HighsDomain& globaldom = transLp.getGlobaldom();
  const double feastol = data.feastol;
  const HighsSolution& sol = lpRelaxation.getSolution();
  HighsCutGeneration cutGen(lpRelaxation, cutpool);

  constexpr HighsInt kMaxRows = 50;
  HighsInt fed = 0;
  std::vector<std::pair<double, HighsInt>> arcs;  // (coef, col)
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  for (HighsInt i = 0; i != mipsolver.numRow() && fed != kMaxRows; ++i) {
    HighsInt len;
    const HighsInt* rinds;
    const double* rvals;
    data.getRow(i, len, rinds, rvals);
    // a cover needs at least two binary columns; a two-column row leaves
    // nothing for the lifted cover to strengthen
    if (len < 3) continue;
    // sign = 1: the row as a.x <= upper; sign = -1: -a.x <= -lower
    for (HighsInt sign = 1; sign >= -1 && fed != kMaxRows; sign -= 2) {
      const double rhs =
          sign > 0 ? mipsolver.rowUpper(i) : -mipsolver.rowLower(i);
      if (rhs >= kHighsInf || rhs <= 10 * feastol) continue;
      bool allBinary = true;
      arcs.clear();
      for (HighsInt p = 0; p != len; ++p) {
        const HighsInt j = rinds[p];
        const double a = sign * rvals[p];
        if (!globaldom.isBinary(j)) {
          allBinary = false;
          break;
        }
        if (a > feastol && sol.col_value[j] > feastol) arcs.emplace_back(a, j);
      }
      if (!allBinary || arcs.size() < 2) continue;
      // Greedily test a cover in decreasing weight order. This is only
      // a screen. Pass the entire signed row to the lifting routine.
      std::sort(arcs.begin(), arcs.end(),
                [](const std::pair<double, HighsInt>& x,
                   const std::pair<double, HighsInt>& y) { return x > y; });
      double coverSum = 0.0;
      double coverActivity = 0.0;
      HighsInt coverSize = 0;
      for (const std::pair<double, HighsInt>& arc : arcs) {
        if (coverSum > rhs) break;
        coverSum += arc.first;
        coverActivity += sol.col_value[arc.second];
        ++coverSize;
      }
      if (coverSum <= rhs || coverSize < 2) continue;
      if (coverActivity <= (double)coverSize - 1.0 + feastol) continue;
      inds.assign(rinds, rinds + len);
      vals.resize(len);
      for (HighsInt p = 0; p != len; ++p) vals[p] = sign * rvals[p];
      cutGen.generateCut(transLp, inds, vals, rhs);
      ++fed;
    }
  }
}
