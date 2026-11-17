#include "attenuation.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace EfficiencyPlots {
namespace {

/// Read a named numeric field with its row context.
double Number(const std::map<std::string, size_t>& columns, const std::vector<std::string>& values,
              const std::string& name, const std::string& context)
{
    return ParseNumber(values[FindColumn(columns, name)], context);
}

/// Validate a spherical polar angle in degrees.
void CheckTheta(double theta, const std::string& context)
{
    if (theta < 0 || theta > 180) throw std::runtime_error("Theta must be in [0,180] in " + context);
}

/// Interpolate positive attenuation coefficients on log-log axes.
double MassCoefficient(const Curve_t& curve, double energy, const std::string& context)
{
    if (curve.empty() || energy < curve.front().fEnergy || energy > curve.back().fEnergy)
        throw std::runtime_error("Attenuation coefficient energy outside table for " + context);
    const auto upper = std::lower_bound(curve.begin(), curve.end(), energy,
                                        [](const Point_t& point, double value) { return point.fEnergy < value; });
    if (upper != curve.end() && upper->fEnergy == energy) return upper->fValue;
    const auto& a = *(upper - 1);
    const auto& b = *upper;
    const double t = std::log(energy / a.fEnergy) / std::log(b.fEnergy / a.fEnergy);
    return std::exp(std::log(a.fValue) * (1 - t) + std::log(b.fValue) * t);
}
} // namespace

////////////////////////////////////////////////////////////////////////////////
/// Read homogeneous capsule geometry, detector angles, and material coefficients.
AttenuationData_t ReadAttenuationData(const AttenuationFiles_t& files)
{
    AttenuationData_t data;
    const auto capsules = ReadCSV(files.fCapsules, "attenuation input");
    data.fCapsuleCSV = capsules.fContent;
    for (const auto& [context, values] : capsules.fRows)
    {
        const auto& columns = capsules.fColumns;
        const auto& source = values[FindColumn(columns, "source")];
        const auto& material = values[FindColumn(columns, "material")];
        Capsule_t capsule{material, Number(columns, values, "density_g_cm3", context),
            Number(columns, values, "radius_cm", context), Number(columns, values, "thickness_cm", context),
            Number(columns, values, "axis_theta_deg", context), Number(columns, values, "axis_phi_deg", context)};
        CheckTheta(capsule.fTheta, context);
        if (source.empty() || material.empty() || capsule.fDensity <= 0 || capsule.fRadius <= 0 || capsule.fThickness <= 0)
            throw std::runtime_error("Invalid capsule in " + context);
        if (!data.fCapsules.emplace(source, capsule).second) throw std::runtime_error("Duplicate capsule source in " + context);
    }
    const auto positions = ReadCSV(files.fPositions, "attenuation input");
    data.fPositionCSV = positions.fContent;
    for (const auto& [context, values] : positions.fRows)
    {
        const auto& columns = positions.fColumns;
        const auto& detector = values[FindColumn(columns, "detector")];
        const auto thetaColumn = FindColumn(columns, "theta_deg");
        const auto phiColumn = FindColumn(columns, "phi_deg");
        if (detector.empty()) throw std::runtime_error("Empty detector in " + context);
        if (values[thetaColumn].empty() && values[phiColumn].empty()) continue;
        Direction_t position{Number(columns, values, "theta_deg", context), Number(columns, values, "phi_deg", context)};
        CheckTheta(position.fTheta, context);
        if (!data.fPositions.emplace(detector, position).second)
            throw std::runtime_error("Duplicate detector in " + context);
    }
    const auto coefficients = ReadCSV(files.fCoefficients, "attenuation input");
    data.fCoefficientCSV = coefficients.fContent;
    for (const auto& [context, values] : coefficients.fRows)
    {
        const auto& columns = coefficients.fColumns;
        const auto& material = values[FindColumn(columns, "material")];
        const double energy = Number(columns, values, "energy_keV", context);
        const double coefficient = Number(columns, values, "mass_attenuation_cm2_g", context);
        if (material.empty() || energy <= 0 || coefficient <= 0) throw std::runtime_error("Invalid coefficient in " + context);
        data.fCoefficients[material].push_back({energy, 0, coefficient, 0});
    }
    if (data.fCapsules.empty() || data.fPositions.empty() || data.fCoefficients.empty())
        throw std::runtime_error("Attenuation input tables must not be empty");
    for (auto& entry : data.fCoefficients) SortCurveByEnergy(entry.second, "attenuation material " + entry.first);
    return data;
}

////////////////////////////////////////////////////////////////////////////////
/// Calculate the first intersection of a central ray with a finite cylinder.
double CalculateCapsulePath(const Capsule_t& capsule, const Direction_t& detector)
{
    constexpr double radians = std::numbers::pi / 180.;
    const double a = capsule.fTheta * radians, b = detector.fTheta * radians;
    const double deltaPhi = std::remainder(detector.fPhi - capsule.fPhi, 360.) * radians;
    const double cosine = std::clamp(std::abs(std::cos(a) * std::cos(b) +
                                            std::sin(a) * std::sin(b) * std::cos(deltaPhi)), 0., 1.);
    const double sine = std::sqrt(std::max(0., 1. - cosine * cosine));
    const double axial = cosine > 0 ? capsule.fThickness / (2 * cosine) : std::numeric_limits<double>::infinity();
    const double radial = sine > 0 ? capsule.fRadius / sine : std::numeric_limits<double>::infinity();
    return std::min(axial, radial);
}

////////////////////////////////////////////////////////////////////////////////
/// Correct counts using center-ray transmissions and simulation-weighted detector sums.
std::map<std::string, std::string> ApplyAttenuation(Experiment_t& experiment, const Simulations_t& simulation,
                                                   const AttenuationData_t& data)
{
    std::map<std::string, std::string> metadata;
    for (auto& detector : experiment.fCorrected)
    {
        const auto components = SplitDetectorComponents(detector.first);
        std::ostringstream description;
        description << std::setprecision(17) << "model=center-ray homogeneous-cylinder; ";
        for (auto& source : detector.second)
        {
            const auto capsule = data.fCapsules.find(source.first);
            if (capsule == data.fCapsules.end()) throw std::runtime_error("Missing capsule for source " + source.first);
            const auto coeff = data.fCoefficients.find(capsule->second.fMaterial);
            if (coeff == data.fCoefficients.end()) throw std::runtime_error("Missing attenuation material " + capsule->second.fMaterial);
            std::vector<double> paths;
            description << source.first << ": material=" << capsule->second.fMaterial << ", path_cm=";
            for (const auto& component : components)
            {
                const auto position = data.fPositions.find(component);
                if (position == data.fPositions.end()) throw std::runtime_error("Missing position for detector " + component);
                const double path = CalculateCapsulePath(capsule->second, position->second);
                paths.push_back(path);
                description << component << "=" << path << " ";
            }
            description << "; ";
            for (auto& point : source.second)
            {
                const double mu = MassCoefficient(coeff->second, point.fEnergy, capsule->second.fMaterial);
                double weightedTransmission = 0, totalWeight = 0;
                for (size_t i = 0; i < components.size(); ++i)
                {
                    double weight = 1;
                    if (components.size() > 1)
                    {
                        const auto sim = simulation.find(components[i]);
                        if (sim == simulation.end()) throw std::runtime_error("Missing simulation for " + components[i]);
                        const auto curve = sim->second.find("addback");
                        if (curve == sim->second.end()) throw std::runtime_error("Missing addback simulation for " + components[i]);
                        double error = 0;
                        if (!InterpolateCurve(curve->second, point.fEnergy, weight, error) || weight < 0)
                            throw std::runtime_error("No simulation weight at energy " + std::to_string(point.fEnergy) + " for " + components[i]);
                    }
                    weightedTransmission += weight * std::exp(-mu * capsule->second.fDensity * paths[i]);
                    totalWeight += weight;
                }
                if (!std::isfinite(weightedTransmission) || weightedTransmission <= 0 ||
                    !std::isfinite(totalWeight) || totalWeight <= 0)
                    throw std::runtime_error("Invalid attenuation transmission for " + detector.first + " " + source.first);
                const double transmission = weightedTransmission / totalWeight;
                point.fValue /= transmission;
                point.fValueError /= transmission;
                if (!std::isfinite(point.fValue) || !std::isfinite(point.fValueError))
                    throw std::runtime_error("Invalid corrected value for " + detector.first + " " + source.first);
            }
        }
        metadata.emplace(detector.first, description.str());
    }
    return metadata;
}

} // namespace EfficiencyPlots
