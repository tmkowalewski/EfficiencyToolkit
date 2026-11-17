#ifndef EFFICIENCY_TOOLKIT_RADWARE_FIT_HPP
#define EFFICIENCY_TOOLKIT_RADWARE_FIT_HPP

#include "efficiency_plots.hpp"

#include <TF1.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <memory>

namespace EfficiencyPlots {

/// A RadWare curve and its ROOT minimization result.
struct RadwareFit_t {
   std::unique_ptr<TF1> fFunction;
   TFitResultPtr fResult;
   std::unique_ptr<TGraphErrors> fUncertainty;
   double fDataMin, fDataMax;
   bool fPassedChecks = true; ///< false if no candidate had a reliable covariance and positive branches
   int fBandOmitted = 0;      ///< uncertainty-band energies skipped as non-positive or invalid
};

/// Fit combined source points with RadWare's efficiency parameterization.
RadwareFit_t FitRadwareEfficiency(const Sources_t& sources, const std::string& name,
                                 const RadwareFitOptions_t& options = {});

} // namespace EfficiencyPlots
#endif
