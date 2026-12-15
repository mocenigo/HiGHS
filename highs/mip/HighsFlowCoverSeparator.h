/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef MIP_HIGHSFLOWCOVERSEPARATOR_H_
#define MIP_HIGHSFLOWCOVERSEPARATOR_H_

#include "mip/HighsSeparator.h"

class HighsFlowCoverSeparator : public HighsSeparator {
 public:
  explicit HighsFlowCoverSeparator(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: Lifted flow cover") {}

  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;
};

#endif
