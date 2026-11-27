#include "cluster_geometry.hxx"
#include <TFile.h>
#include <TF1.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace cluster_resolution {
constexpr int minBinPairs = 300;

struct CoreFit {
    double mean = NAN, sigma = NAN, error = NAN;
};

CoreFit fitCore(const std::vector<double>& samples, const std::string& name)
{
    if (samples.empty()) return {};
    auto sorted = samples;
    std::sort(sorted.begin(), sorted.end());
    const double median = sorted[sorted.size() / 2];
    const double low = sorted[sorted.size() * 16 / 100];
    const double high = sorted[sorted.size() * 84 / 100];
    const double radius = std::max(4., 2.5 * std::max(median - low, high - median));
    const int histogramBins = std::clamp(std::ceil(2 * radius / 0.02), 400., 4000.);
    TH1D hist(name.c_str(), name.c_str(), histogramBins, median - radius, median + radius);
    for (double value : samples) hist.Fill(value);
    hist.Write();
    if (samples.size() < minBinPairs) return {};
    double mean = median;
    double sigma = std::max(0.05, (high - low) / 2);
    TF1 gaussian("coreGaussian", "gaus");
    for (int i = 0; i < 2; ++i) {
        gaussian.SetParameters(hist.GetMaximum(), mean, sigma);
        const int status = hist.Fit(&gaussian, "QNL", "", mean - 1.5 * sigma, mean + 1.5 * sigma);
        if (status != 0) return {};
        mean = gaussian.GetParameter(1);
        sigma = std::abs(gaussian.GetParameter(2));
        if (!std::isfinite(mean) || !std::isfinite(sigma) || sigma <= 0) return {};
    }
    if (mean - 1.5 * sigma < hist.GetXaxis()->GetXmin() ||
        mean + 1.5 * sigma > hist.GetXaxis()->GetXmax()) return {};
    const auto inCore = std::upper_bound(sorted.begin(), sorted.end(), mean + 1.5 * sigma) -
        std::lower_bound(sorted.begin(), sorted.end(), mean - 1.5 * sigma);
    if (inCore < 60) return {};
    const double error = gaussian.GetParError(2);
    return std::isfinite(error) && error > 0 ? CoreFit{mean, sigma, error} : CoreFit{};
}

constexpr int amplitudeBins = 11;
constexpr double speedOfLight = 299.792458; // mm/ns

struct DownwardLine {
    double x, y, ux, uy;
};

// Clip the parametric line p(s) = (x,y) + s*(ux,uy) to the square.
bool crystalCrossing(const DownwardLine& line, double x, double y, double width,
                     double& first)
{
    first = -INFINITY;
    double last = INFINITY;
    const auto clip = [&](double center, double origin, double direction) {
        const double low = center - width / 2, high = center + width / 2;
        if (std::abs(direction) < 1e-12) return origin >= low && origin <= high;
        const double a = (low - origin) / direction, b = (high - origin) / direction;
        first = std::max(first, std::min(a, b));
        last = std::min(last, std::max(a, b));
        return last > first;
    };
    if (!clip(x, line.x, line.ux) || !clip(y, line.y, line.uy)) return false;
    return true;
}


struct ClusterKey {
    TTreeReaderValue<Long64_t> entry;
    TTreeReaderValue<int> index;
    explicit ClusterKey(TTreeReader& reader)
        : entry(reader, "entry"), index(reader, "clusterIndex") {}
};

// The line points downwards, so the first entrance has the smallest s.
struct RowEntrance {
    int index = -1;
    double s = INFINITY;
};

RowEntrance firstEntrance(const TTreeReaderArray<double>& x, const TTreeReaderArray<double>& y,
                         double row, const DownwardLine& line, double width)
{
    RowEntrance best;
    for (std::size_t i = 0; i < x.GetSize(); ++i) {
        if (y[i] != row) continue;
        double entrance;
        if (crystalCrossing(line, x[i], y[i], width, entrance) && entrance < best.s)
            best = {static_cast<int>(i), entrance};
    }
    return best;
}

}

void cluster_time_resolution(
    const char* clustersPath = "output/clusters_125472.root",
    const char* fitsPath = "output/cluster_fit_125472.root",
    const char* output = "output/cluster_resolution_125472.root",
    const char* summary = "output/cluster_resolution_125472.csv",
    double minADC = 200., Long64_t maxEntries = 0)
{
    using namespace cluster_resolution;
    constexpr double maxADC = 2000.;
    if (!(minADC > 0. && minADC < maxADC) || maxEntries < 0)
        throw std::runtime_error("Invalid ADC range or entry limit");
    TFile clustersFile(clustersPath, "READ"), fitsFile(fitsPath, "READ");
    auto* clusters = clustersFile.Get<TTree>("clusters");
    auto* fits = fitsFile.Get<TTree>("fits");
    auto* id = clustersFile.Get<TNamed>("sidet_uuid");
    auto* fitId = fitsFile.Get<TNamed>("sidet_uuid");
    auto* sigma = fitsFile.Get<TParameter<double>>("sigmaXY_mm");
    if (!clusters || !fits || !id || !fitId || !sigma ||
        std::string(id->GetTitle()) != fitId->GetTitle() ||
        clusters->GetEntries() != fits->GetEntries())
        throw std::runtime_error("Expected clusters and fits from the same sidet source");
    const double width = sigma->GetVal() * std::sqrt(12.);

    std::array<double, amplitudeBins + 1> edges;
    for (int i = 0; i <= amplitudeBins; ++i)
        edges[i] = minADC * std::pow(maxADC / minADC, double(i) / amplitudeBins);
    edges.front() = minADC;
    edges.back() = maxADC;
    const auto binOfAmplitude = [&](double adc) {
        if (adc < edges.front() || adc > edges.back()) return -1;
        if (adc == edges.back()) return amplitudeBins - 1;
        return int(std::upper_bound(edges.begin(), edges.end(), adc) - edges.begin()) - 1;
    };
    std::array<std::vector<double>, amplitudeBins> samples;
    std::array<double, amplitudeBins> sumADC{};

    TFile destination(output, "CREATE");
    if (destination.IsZombie()) throw std::runtime_error("Cannot create resolution ROOT file");
    if (id->Write() <= 0) throw std::runtime_error("Cannot write sidet UUID");
    if (auto* calibration = clustersFile.Get<TNamed>("time_calibration");
        calibration && calibration->Write() <= 0)
        throw std::runtime_error("Cannot write calibration metadata");

    Long64_t entry;
    int clusterIndex, upperId, lowerId, bin;
    double upperADC, lowerADC, upperTime, lowerTime, upperY, lowerY, phi, distance, tof, residual;
    TTree result("residuals", "Adjacent-row time residuals from leave-one-row-out fits");
    result.Branch("entry", &entry);
    result.Branch("clusterIndex", &clusterIndex);
    result.Branch("upperId", &upperId);
    result.Branch("lowerId", &lowerId);
    result.Branch("upperY", &upperY);
    result.Branch("lowerY", &lowerY);
    result.Branch("upperADC", &upperADC);
    result.Branch("lowerADC", &lowerADC);
    result.Branch("upperTime", &upperTime);
    result.Branch("lowerTime", &lowerTime);
    result.Branch("phi", &phi);
    result.Branch("distance", &distance);
    result.Branch("tof", &tof);
    result.Branch("residual", &residual);
    result.Branch("amplitudeBin", &bin);

    TTreeReader cr(clusters), fr(fits);
    ClusterKey clusterKey(cr), fitKey(fr);
    TTreeReaderArray<int> ids(cr, "crystalId");
    TTreeReaderArray<double> x(cr, "x"), y(cr, "y"), adc(cr, "adc"), time(cr, "time");
    TTreeReaderArray<double> rowX(fr, "rowX"), rowY(fr, "rowY");
    Long64_t attempted = 0, missedEntrance = 0, missingTime = 0, binned = 0;
    bool reachedLimit = false;
    while (cr.Next()) {
        if (!fr.Next() || *fitKey.entry != *clusterKey.entry || *fitKey.index != *clusterKey.index)
            throw std::runtime_error("Cluster and fit entries disagree");
        entry = *clusterKey.entry;
        if (maxEntries > 0 && entry >= maxEntries) {
            reachedLimit = true;
            break;
        }
        clusterIndex = *clusterKey.index;
        if (x.GetSize() != y.GetSize() || x.GetSize() != ids.GetSize() ||
            ids.GetSize() != adc.GetSize() || ids.GetSize() != time.GetSize() ||
            rowX.GetSize() != rowY.GetSize() || rowY.GetSize() < 4 ||
            std::adjacent_find(rowY.begin(), rowY.end(), std::greater_equal<double>()) != rowY.end())
            throw std::runtime_error("Invalid crystal or row arrays");
        // rowY is ascending. For each pair, remove the upper point from the fit.
        for (std::size_t upper = rowY.GetSize() - 1; upper > 0; --upper) {
            ++attempted;
            const std::size_t lower = upper - 1;
            std::vector<double> fitX(rowX.begin(), rowX.end()), fitY(rowY.begin(), rowY.end());
            fitX.erase(fitX.begin() + upper);
            fitY.erase(fitY.begin() + upper);
            const auto line = cluster_geometry::fit(fitX, fitY);
            phi = line.phi;
            const double uy = std::sin(phi), ux = std::cos(phi);
            if (uy <= 1e-12) {
                ++missedEntrance;
                continue;
            }
            upperY = rowY[upper];
            lowerY = rowY[lower];
            const DownwardLine downward{line.x, line.y, -ux, -uy};
            const auto upperEntrance = firstEntrance(x, y, upperY, downward, width);
            const auto lowerEntrance = firstEntrance(x, y, lowerY, downward, width);
            const int u = upperEntrance.index, l = lowerEntrance.index;
            if (u < 0 || l < 0 || lowerEntrance.s <= upperEntrance.s) {
                ++missedEntrance;
                continue;
            }
            if (!std::isfinite(time[u]) || !std::isfinite(time[l]) ||
                !std::isfinite(adc[u]) || !std::isfinite(adc[l])) {
                ++missingTime;
                continue;
            }

            upperId = ids[u];
            lowerId = ids[l];
            upperADC = adc[u];
            lowerADC = adc[l];
            upperTime = time[u];
            lowerTime = time[l];
            distance = lowerEntrance.s - upperEntrance.s;
            tof = distance / speedOfLight;
            residual = lowerTime - upperTime - tof;
            const int upperBin = binOfAmplitude(upperADC), lowerBin = binOfAmplitude(lowerADC);
            bin = upperBin == lowerBin ? upperBin : -1;
            if (bin >= 0) {
                ++binned;
                samples[bin].push_back(residual);
                sumADC[bin] += (upperADC + lowerADC) / 2.;
            }
            if (result.Fill() < 0) throw std::runtime_error("Cannot fill residuals tree");
        }
    }
    if (!reachedLimit && (cr.GetEntryStatus() != TTreeReader::kEntryBeyondEnd || fr.Next() ||
        fr.GetEntryStatus() != TTreeReader::kEntryBeyondEnd))
        throw std::runtime_error("Could not finish reading clusters and fits");
    if (result.Write() <= 0) throw std::runtime_error("Cannot write residuals tree");

    std::ofstream csv(summary);
    if (!csv) throw std::runtime_error("Cannot create resolution CSV");
    csv << "low_adc,high_adc,mean_adc,pairs,core_mean_ns,residual_sigma_ns,residual_error_ns,"
           "crystal_sigma_ns,crystal_error_ns\n";
    TGraphErrors graph;
    graph.SetName("crystal_resolution");
    graph.SetTitle("Risoluzione temporale per cristallo;Ampiezza media [ADC];#sigma [ns]");
    for (int i = 0; i < amplitudeBins; ++i) {
        const auto core = fitCore(samples[i], "residual_bin_" + std::to_string(i));
        const auto n = samples[i].size();
        const double adc = n ? sumADC[i] / n : NAN;
        const double crystalSigma = core.sigma / std::sqrt(2.);
        const double crystalError = core.error / std::sqrt(2.);
        csv << edges[i] << ',' << edges[i + 1] << ',' << adc << ',' << n << ',' << core.mean
            << ',' << core.sigma << ',' << core.error << ',' << crystalSigma << ',' << crystalError << '\n';
        if (std::isfinite(crystalSigma)) {
            const int point = graph.GetN();
            graph.SetPoint(point, adc, crystalSigma);
            graph.SetPointError(point, 0., crystalError);
        }
    }
    csv.close();
    if (graph.Write() <= 0 || destination.TestBit(TFile::kWriteError) || !csv)
        throw std::runtime_error("Cannot write resolution results");
    std::cout << attempted << " refits, " << missedEntrance << " without ordered crystal entrances, "
              << missingTime << " without finite cluster times or amplitudes, " << binned << " same-bin residuals, "
              << graph.GetN() << " fitted amplitude bins\n";
}
