#ifndef EFFICIENCY_TOOLKIT_EFFICIENCY_PLOTS_HPP
#define EFFICIENCY_TOOLKIT_EFFICIENCY_PLOTS_HPP

#include <RtypesCore.h>
#include <map>
#include <string>
#include <vector>

namespace EfficiencyPlots {

struct AttenuationFiles_t;

/// One energy and value, with their respective uncertainties.
struct Point_t {
   Double_t fEnergy, fEnergyError, fValue, fValueError;
};

using Curve_t = std::vector<Point_t>;
using Sources_t = std::map<std::string, Curve_t>;
using Simulations_t = std::map<std::string, std::map<std::string, Curve_t>>;

/// Experimental detector curves before and after intensity correction.
struct Experiment_t {
   std::map<std::string, Sources_t> fRaw;
   std::map<std::string, Sources_t> fCorrected;
   std::vector<std::string> fDetectors;
};

/// Source curves aligned to a common reference and their scale factors.
struct Alignment_t {
   Sources_t fCurves;
   std::map<std::string, Double_t> fFactors;
   std::string fReference;
};

/// Run-averaged activity and exposure for an experimental source.
struct SourceExposure_t {
   Double_t fActivityBq = 0, fActivityErrorBq = 0, fElapsedSeconds = 0, fLiveFraction = 0, fLiveFractionError = 0;
   std::string fStatus;
};

using SourceExposures_t = std::map<std::string, SourceExposure_t>;

/// RadWare shape settings and an optional efficiency scale.
struct RadwareFitOptions_t {
   Double_t fLowSlope = 1;
   Double_t fTurnover = 20;
   Double_t fScale = 0;
   bool fFixLowSlope = false;
};

/// Absolute curves and fitted scales for sources without measured exposures.
struct AbsoluteEfficiencies_t {
   Sources_t fCurves;
   std::map<std::string, Double_t> fNormalizationFactors;
   std::map<std::string, std::vector<std::string>> fNormalizationReferences;
};

/// Remove surrounding whitespace from a string.
std::string TrimWhitespace(const std::string &value);

/// Parse a CSV row, index its columns, and parse finite numeric values.
std::vector<std::string> ParseCSVRow(const std::string& line);
std::map<std::string, size_t> BuildColumnIndex(const std::vector<std::string>& fields);
size_t FindColumn(const std::map<std::string, size_t>& columns, const std::string& name);
double ParseNumber(const std::string& text, const std::string& context);

/// A CSV file: header, column index, non-blank rows with "path:line" context, and raw content.
struct CSVTable_t {
   std::vector<std::string> fHeader;
   std::map<std::string, size_t> fColumns;
   std::vector<std::pair<std::string, std::vector<std::string>>> fRows;
   std::string fContent;
};

/// Read a CSV and check that every row has as many fields as the header.
CSVTable_t ReadCSV(const std::string& path, const std::string& description);
bool InterpolateCurve(const Curve_t& curve, double x, double& y, double& ey);
void SortCurveByEnergy(Curve_t& curve, const std::string& context);
std::vector<std::string> SplitDetectorComponents(const std::string& name);

/// Read the input data and write the detector plots to a ROOT file.
void WriteEfficiencyPlots(const std::string &rawFile, const std::string &simulationFile, const std::string &outputFile,
                          const std::string &sourceInfoFile = "", bool radwareFit = false,
                          const RadwareFitOptions_t &fitOptions = {}, bool debug = false,
                          const AttenuationFiles_t* attenuation = nullptr);
} // namespace EfficiencyPlots

#endif
