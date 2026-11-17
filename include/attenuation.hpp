#ifndef EFFICIENCY_TOOLKIT_ATTENUATION_HPP
#define EFFICIENCY_TOOLKIT_ATTENUATION_HPP

#include "efficiency_plots.hpp"

namespace EfficiencyPlots {

/// Input paths for optional capsule attenuation correction.
struct AttenuationFiles_t {
   std::string fCapsules, fPositions, fCoefficients;
};

/// Capsule material, density, dimensions, and cylinder-axis direction.
struct Capsule_t {
   std::string fMaterial;
   double fDensity, fRadius, fThickness, fTheta, fPhi;
};

/// Detector direction in the laboratory spherical coordinate system.
struct Direction_t {
   double fTheta, fPhi;
};

/// Parsed attenuation inputs and their original content for provenance.
struct AttenuationData_t {
   std::map<std::string, Capsule_t> fCapsules;
   std::map<std::string, Direction_t> fPositions;
   std::map<std::string, Curve_t> fCoefficients;
   std::string fCapsuleCSV, fPositionCSV, fCoefficientCSV;
};

/// Read and validate all attenuation inputs.
AttenuationData_t ReadAttenuationData(const AttenuationFiles_t& files);

/// Distance from the cylinder center to its surface in the detector direction.
double CalculateCapsulePath(const Capsule_t& capsule, const Direction_t& detector);

/// Correct intensity-adjusted experimental counts and report detector paths.
std::map<std::string, std::string> ApplyAttenuation(Experiment_t& experiment, const Simulations_t& simulation,
                                                   const AttenuationData_t& data);

} // namespace EfficiencyPlots
#endif
