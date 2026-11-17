#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TKey.h>
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

/// Require numerical agreement with an independently calculated value.
void CheckNear(double actual, double expected, const std::string& context)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-10 * std::max(std::abs(expected), 1e-20))
        throw std::runtime_error(context);
}

/// Retrieve a required graph.
TGraphErrors& GetGraph(TDirectory& dir, const std::string& name)
{
    auto* graph = dir.Get<TGraphErrors>(name.c_str());
    if (!graph) throw std::runtime_error("Missing graph " + name);
    return *graph;
}

/// Verify the fitted scale, common overlays, and retained unscaled simulation.
void CheckDetector(TFile& file, const std::string& name, const std::string& type)
{
    auto* dir = file.GetDirectory(name.c_str());
    if (!dir) throw std::runtime_error("Missing detector " + name);
    auto& simulation = GetGraph(*dir, "simulation_" + type);
    double numerator = 0, denominator = 0;
    for (auto* object : *dir->GetListOfKeys())
    {
        const std::string key = object->GetName();
        if (key.find("absolute_") != 0 || key.find("absolute_simulation_") == 0) continue;
        auto* graph = dir->Get<TGraphErrors>(key.c_str());
        if (!graph) continue;
        for (int i = 0; i < graph->GetN(); ++i)
        {
            const double x = graph->GetPointX(i);
            for (int j = 0; j < simulation.GetN(); ++j)
            {
                if (simulation.GetPointX(j) < x) continue;
                double y = simulation.GetPointY(j);
                if (simulation.GetPointX(j) != x)
                {
                    if (j == 0) break;
                    const double t = std::log(x / simulation.GetPointX(j - 1)) /
                                     std::log(simulation.GetPointX(j) / simulation.GetPointX(j - 1));
                    y = std::pow(simulation.GetPointY(j - 1), 1 - t) * std::pow(y, t);
                }
                const double error = graph->GetErrorY(i);
                numerator += y * graph->GetPointY(i) / (error * error);
                denominator += y * y / (error * error);
                break;
            }
        }
    }
    if (denominator <= 0) throw std::runtime_error("No fit points for " + name);
    const double scale = numerator / denominator;
    auto* metadata = dir->Get<TNamed>("absolute_simulation_normalization");
    if (!metadata) throw std::runtime_error("Missing absolute scale metadata");
    const std::string text = metadata->GetTitle();
    const std::string prefix = "simulation_scale=";
    if (text.find(prefix) != 0 || text.find("; simulation_scale_curve=" + type) == std::string::npos)
        throw std::runtime_error("Invalid absolute scale metadata");
    CheckNear(std::stod(text.substr(prefix.size())), scale, "Wrong fitted scale for " + name);
    const std::vector<std::string> curves = type == "addback" ? std::vector<std::string>{"addback", "sum"}
                                                              : std::vector<std::string>{"single"};
    for (const auto& curve : curves)
    {
        auto& original = GetGraph(*dir, "simulation_" + curve);
        auto& overlay = GetGraph(*dir, "absolute_simulation_" + curve);
        if (original.GetN() != overlay.GetN()) throw std::runtime_error("Simulation sizes differ");
        for (int i = 0; i < original.GetN(); ++i)
        {
            CheckNear(overlay.GetPointX(i), original.GetPointX(i), "Simulation energy changed");
            CheckNear(overlay.GetPointY(i), original.GetPointY(i) * scale, "Simulation value scale");
            CheckNear(overlay.GetErrorY(i), original.GetErrorY(i) * scale, "Simulation uncertainty scale");
        }
    }
}

/// Verify clover and synthetic CeBr simulation scales.
int main(int argc, char** argv)
{
    try
    {
        if (argc != 3) throw std::runtime_error("Usage: check_simulation_scale clover.root cebr.root");
        TFile clover(argv[1], "READ"), cebr(argv[2], "READ");
        if (clover.IsZombie() || cebr.IsZombie()) throw std::runtime_error("Cannot open output files");
        for (const char* detector : {"B2", "B3", "B1+B5", "C1+C5", "C3+C7"})
            CheckDetector(clover, detector, "addback");
        CheckDetector(cebr, "B", "single");
        std::cout << "Absolute simulation scaling checks passed\n";
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
