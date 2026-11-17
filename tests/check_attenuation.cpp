#include "attenuation.hpp"

#include <TFile.h>
#include <TGraphErrors.h>
#include <TNamed.h>
#include <TObjString.h>

#include <cmath>
#include <iostream>
#include <stdexcept>

/// Check a numerical result against an independently evaluated expectation.
void CheckNear(double actual, double expected, const char* message)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-10 * std::max(std::abs(expected), 1e-15))
        throw std::runtime_error(message);
}

/// Retrieve a required graph.
TGraphErrors& Graph(TFile& file, const char* name)
{
    auto* graph = file.Get<TGraphErrors>(name);
    if (!graph) throw std::runtime_error(std::string("Missing graph: ") + name);
    return *graph;
}

/// Compare geometry and corrected ROOT graphs against explicit calculations.
int main(int argc, char** argv)
{
    try
    {
        if (argc != 3) throw std::runtime_error("Usage: check_attenuation baseline.root corrected.root");
        const EfficiencyPlots::Capsule_t capsule{"test", 1, 1, 0.2, 0, 0};
        CheckNear(EfficiencyPlots::CalculateCapsulePath(capsule, {0, 0}), 0.1, "Axial path");
        CheckNear(EfficiencyPlots::CalculateCapsulePath(capsule, {90, 0}), 1., "Radial path");
        CheckNear(EfficiencyPlots::CalculateCapsulePath(capsule, {45, 70}), std::sqrt(2.) * 0.1, "Oblique path");
        const EfficiencyPlots::Capsule_t rotated{"test", 1, 1, 0.2, 90, 0};
        CheckNear(EfficiencyPlots::CalculateCapsulePath(rotated, {90, 0}), 0.1, "Rotated axial path");
        CheckNear(EfficiencyPlots::CalculateCapsulePath(rotated, {90, 90}), 1., "Azimuthal path");

        TFile baseline(argv[1], "READ"), corrected(argv[2], "READ");
        if (baseline.IsZombie() || corrected.IsZombie()) throw std::runtime_error("Cannot open test output");
        auto& oldPair = Graph(baseline, "C1+C5/absolute_152Eu");
        auto& newPair = Graph(corrected, "C1+C5/absolute_152Eu");
        auto& oldSingle = Graph(baseline, "B2/absolute_152Eu");
        auto& newSingle = Graph(corrected, "B2/absolute_152Eu");
        const double energy = oldPair.GetPointX(0);
        const double mu = 4 / std::sqrt(energy);
        auto& first = Graph(baseline, "C1/simulation_addback");
        auto& second = Graph(baseline, "C5/simulation_addback");
        const auto interpolate = [energy](TGraphErrors& graph) {
            for (int i = 1; i < graph.GetN(); ++i)
                if (energy <= graph.GetPointX(i))
                {
                    const double t = std::log(energy / graph.GetPointX(i-1)) / std::log(graph.GetPointX(i) / graph.GetPointX(i-1));
                    return std::pow(graph.GetPointY(i-1), 1-t) * std::pow(graph.GetPointY(i), t);
                }
            throw std::runtime_error("Missing simulation interpolation point");
        };
        const double w1 = interpolate(first), w2 = interpolate(second);
        const double transmission = (w1 * std::exp(-mu * 0.1) + w2 * std::exp(-mu)) / (w1 + w2);
        CheckNear(newPair.GetPointY(0), oldPair.GetPointY(0) / transmission, "Weighted combined correction");
        CheckNear(newPair.GetErrorY(0), oldPair.GetErrorY(0) / transmission, "Weighted combined uncertainty");
        CheckNear(newSingle.GetPointY(0), oldSingle.GetPointY(0) / std::exp(-mu * 0.1), "Single detector correction");
        auto& oldRaw = Graph(baseline, "C1+C5/raw_counts_152Eu");
        auto& newRaw = Graph(corrected, "C1+C5/raw_counts_152Eu");
        CheckNear(newRaw.GetPointY(0), oldRaw.GetPointY(0), "Raw counts changed");
        auto* metadata = corrected.Get<TNamed>("C1+C5/attenuation_geometry");
        if (!metadata || std::string(metadata->GetTitle()).find("C1=0.1") == std::string::npos ||
            std::string(metadata->GetTitle()).find("C5=1") == std::string::npos)
            throw std::runtime_error("Missing path metadata");
        for (const char* path : {"attenuation_capsules_csv", "attenuation_positions_csv", "attenuation_coefficients_csv"})
            if (!corrected.Get<TObjString>(path)) throw std::runtime_error("Missing input provenance");
        std::cout << "Attenuation geometry and integration checks passed\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
