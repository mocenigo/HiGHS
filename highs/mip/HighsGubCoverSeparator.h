/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef MIP_HIGHSGUBCOVERSEPARATOR_H_
#define MIP_HIGHSGUBCOVERSEPARATOR_H_

#include "mip/HighsSeparator.h"

class HighsGubCoverSeparator : public HighsSeparator {
 public:
  explicit HighsGubCoverSeparator(const HighsMipSolver& mipsolver)
      : HighsSeparator(mipsolver, "Separation: GUB cover") {}

  void separateLpSolution(HighsLpRelaxation& lpRelaxation,
                          HighsLpAggregator& lpAggregator,
                          HighsTransformedLp& transLp,
                          HighsCutPool& cutpool) override;
};

#endif
