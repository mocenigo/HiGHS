/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef MIP_HIGHSKNAPSACKSEPARATOR_H_
#define MIP_HIGHSKNAPSACKSEPARATOR_H_

#include "mip/HighsSeparator.h"

class HighsKnapsackSeparator : public HighsSeparator {
 public:
  explicit HighsKnapsackSeparator(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Lifted knapsack cover") {}

  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;
};

#endif
