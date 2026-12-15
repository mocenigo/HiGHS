/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/HighsFlowCoverSeparator.h"

#include <cmath>
#include <vector>

#include "mip/HighsCutGeneration.h"
#include "mip/HighsMipSolverData.h"

void HighsFlowCoverSeparator::separateLpSolution(
    HighsLpRelaxation& lpRelaxation, HighsLpAggregator&,
    HighsTransformedLp& transLp, HighsCutPool& cutpool) {
  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();
  HighsMipSolverData& data = *mipsolver.mipdata_;
  // Bound the extra work to the first two separation rounds at the main root.
  if (mipsolver.submip || data.num_nodes != 0 || getNumCalls() > 2) return;

  const HighsDomain& globaldom = transLp.getGlobaldom();
  const double feastol = data.feastol;
  // A mixed row can yield a cover after bound substitution. Keep
  // continuous terms for the mixed-binary lifting function.
  HighsCutGeneration cutGen(lpRelaxation, cutpool);

  constexpr HighsInt kMaxRows = 50;
  HighsInt fed = 0;
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  // model rows only: these hold globally whatever the cut pools contain
  for (HighsInt i = 0; i != mipsolver.numRow() && fed != kMaxRows; ++i) {
    HighsInt len;
    const HighsInt* rinds;
    const double* rvals;
    data.getRow(i, len, rinds, rvals);
    if (len < 3) continue;
    // sign = 1: the row as a.x <= upper; sign = -1: -a.x <= -lower
    for (HighsInt sign = 1; sign >= -1 && fed != kMaxRows; sign -= 2) {
      const double rhs =
          sign > 0 ? mipsolver.rowUpper(i) : -mipsolver.rowLower(i);
      if (rhs >= kHighsInf) continue;
      bool hasContinuous = false;
      HighsInt positiveBinary = 0;
      for (HighsInt p = 0; p != len; ++p) {
        const HighsInt j = rinds[p];
        const double a = sign * rvals[p];
        if (globaldom.isBinary(j)) {
          if (a > feastol) ++positiveBinary;
        } else if (!mipsolver.isColIntegral(j) && std::abs(a) > feastol) {
          hasContinuous = true;
        }
      }
      if (positiveBinary < 2 || !hasContinuous) continue;
      inds.assign(rinds, rinds + len);
      vals.resize(len);
      for (HighsInt p = 0; p != len; ++p) vals[p] = sign * rvals[p];
      cutGen.generateCut(transLp, inds, vals, rhs);
      ++fed;
    }
  }
}
