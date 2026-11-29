#include "cosmic_clusters.C"

#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TParameter.h>

#include <limits>

namespace {
std::map<int, double> readEnergyCalibration(const char* path)
{
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line) || line.find("TABLE CalEnergyCalib ") != 0)
        throw std::runtime_error(std::string("Missing CalEnergyCalib header in ") + path);

    std::map<int, double> factors;
    while (std::getline(input, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int channel;
        double factor;
        std::string trailing;
        if (!(row >> channel >> factor) || (row >> trailing) || channel < 0 ||
            !std::isfinite(factor) || factor <= 0. || !factors.emplace(channel, factor).second)
            throw std::runtime_error("Invalid or duplicate energy calibration row: " + line);
    }
    for (int channel = 0; channel < 2 * adjacency::nCrystals; ++channel)
        if (!factors.count(channel))
            throw std::runtime_error("Missing energy calibration for OfflineID " +
                                     std::to_string(channel));
    return factors;
}
}

void cluster_fit(
    const char* input = "output/clusters_125472.root",
    const char* output = "output/cluster_fit_pol1_125472.root",
    const char* sidetPath = "/Users/francesco/Desktop/Mu2e/templates/data/cosmics/run125472_caloreco.root",
    const char* calibrationPath = "/Users/francesco/Desktop/CalEnergyCalib_125472.csv",
    double xErrorScale = 1., double yError = 1e-3, double maxAbsSlope = 100.,
    Long64_t maxClusters = 0)
{
    if (!std::isfinite(xErrorScale) || xErrorScale <= 0. ||
        !std::isfinite(yError) || yError <= 0. ||
        !std::isfinite(maxAbsSlope) || maxAbsSlope <= 0. || maxClusters < 0)
        throw std::runtime_error("Invalid fit uncertainties, slope limit or cluster limit");

    const auto factors = readEnergyCalibration(calibrationPath);
    std::unique_ptr<TFile> source(TFile::Open(input, "READ"));
    if (!source || source->IsZombie()) throw std::runtime_error("Cannot open clusters ROOT file");
    auto* clusters = source->Get<TTree>("clusters");
    if (!clusters) throw std::runtime_error("Missing clusters TTree");

    std::unique_ptr<TFile> sidetFile(TFile::Open(sidetPath, "READ"));
    if (!sidetFile || sidetFile->IsZombie()) throw std::runtime_error("Cannot open sidet ROOT file");
    auto* sidet = sidetFile->Get<TTree>("sidet");
    auto* id = source->Get<TNamed>("sidet_uuid");
    if (!sidet || !id || std::string(id->GetTitle()) != sidetFile->GetUUID().AsString())
        throw std::runtime_error("Expected the original sidet source used to build the clusters");
    adjacency::Input pulses(*sidet);

    TTreeReader reader(clusters);
    TTreeReaderValue<Long64_t> inputEntry(reader, "entry");
    TTreeReaderValue<int> inputRun(reader, "nrun"), inputSubrun(reader, "nsubrun"),
        inputEvent(reader, "evnum"), inputCluster(reader, "clusterIndex");
    TTreeReaderArray<double> x(reader, "x"), y(reader, "y");
    TTreeReaderArray<int> crystalId(reader, "crystalId"),
        indexLeft(reader, "indexLeft"), indexRight(reader, "indexRight");
    if (maxClusters > 0 && maxClusters < clusters->GetEntries())
        reader.SetEntriesRange(0, maxClusters);

    TFile destination(output, "CREATE");
    if (destination.IsZombie()) throw std::runtime_error("Cannot create fit ROOT file");
    if (id->Write() <= 0 ||
        TNamed("energy_calibration", calibrationPath).Write() <= 0 ||
        TParameter<double>("x_error_scale_mm_per_sqrt_MeV", xErrorScale).Write() <= 0 ||
        TParameter<double>("y_error_mm", yError).Write() <= 0 ||
        TParameter<double>("max_abs_slope", maxAbsSlope).Write() <= 0 ||
        TNamed("fit_status_codes", "0=accepted, 1=vertical, 2=ROOT failure, 3=slope limit").Write() <= 0)
        throw std::runtime_error("Cannot write fit metadata");

    enum FitStatus { accepted, vertical, failed, steep };
    std::array<Long64_t, 4> counts{};
    Long64_t entry, loadedEntry = -1;
    int nrun, nsubrun, evnum, clusterIndex, nRows, ndf, fitStatus, rootStatus;
    double intercept, slope, chi2, x0, y0, phi;
    std::vector<double> rowX, rowY, rowEnergy, rowErrorX, rowErrorY;
    TTree fits("fits", "ROOT pol1 fit with energy-dependent X errors");
    fits.Branch("entry", &entry);
    fits.Branch("nrun", &nrun);
    fits.Branch("nsubrun", &nsubrun);
    fits.Branch("evnum", &evnum);
    fits.Branch("clusterIndex", &clusterIndex);
    fits.Branch("nRows", &nRows);
    fits.Branch("fitStatus", &fitStatus);
    fits.Branch("rootStatus", &rootStatus);
    fits.Branch("intercept", &intercept);
    fits.Branch("slope", &slope);
    fits.Branch("x0", &x0);
    fits.Branch("y0", &y0);
    fits.Branch("phi", &phi);
    fits.Branch("chi2", &chi2);
    fits.Branch("ndf", &ndf);
    fits.Branch("rowX", &rowX);
    fits.Branch("rowY", &rowY);
    fits.Branch("rowEnergy", &rowEnergy);
    fits.Branch("rowErrorX", &rowErrorX);
    fits.Branch("rowErrorY", &rowErrorY);

    TF1 line("cluster_pol1", "pol1");
    while (reader.Next()) {
        entry = *inputEntry;
        nrun = *inputRun;
        nsubrun = *inputSubrun;
        evnum = *inputEvent;
        clusterIndex = *inputCluster;
        const auto size = x.GetSize();
        if (size != y.GetSize() || size != crystalId.GetSize() ||
            size != indexLeft.GetSize() || size != indexRight.GetSize())
            throw std::runtime_error("Inconsistent crystal arrays");

        if (entry != loadedEntry) {
            if (pulses.reader.SetEntry(entry) != TTreeReader::kEntryValid ||
                *pulses.nHits < 0 || !pulses.complete(*pulses.nHits))
                throw std::runtime_error("Cannot load sidet waveforms for entry " + std::to_string(entry));
            loadedEntry = entry;
        }

        struct RowSum {
            double weightedX = 0., energy = 0.;
        };
        std::map<double, RowSum> rows;
        for (std::size_t i = 0; i < size; ++i) {
            const int crystal = crystalId[i], left = indexLeft[i], right = indexRight[i];
            if (crystal < 0 || crystal >= adjacency::nCrystals ||
                left < 0 || left >= *pulses.nHits || right < 0 || right >= *pulses.nHits ||
                pulses.iCry[left] != crystal || pulses.iCry[right] != crystal ||
                pulses.SiPM[left] != 0 || pulses.SiPM[right] != 1 ||
                !std::isfinite(x[i]) || !std::isfinite(y[i]))
                throw std::runtime_error("Invalid cluster crystal or sidet pulse indices");

            double leftPeak, rightPeak;
            if (!adjacency::passesWaveform(pulses, left, leftPeak) ||
                !adjacency::passesWaveform(pulses, right, rightPeak))
                throw std::runtime_error("Cluster waveform fails peak selection");
            const double energy = (leftPeak * factors.at(2 * crystal) +
                                   rightPeak * factors.at(2 * crystal + 1)) / 2.;
            if (!std::isfinite(energy) || energy <= 0.)
                throw std::runtime_error("Invalid calibrated crystal energy");

            auto& row = rows[y[i]];
            row.weightedX += energy * x[i];
            row.energy += energy;
        }
        if (rows.size() < 4) throw std::runtime_error("Cluster has fewer than four distinct rows");

        rowX.clear();
        rowY.clear();
        rowEnergy.clear();
        rowErrorX.clear();
        rowErrorY.assign(rows.size(), yError);
        for (const auto& [coordinate, row] : rows) {
            rowX.push_back(row.weightedX / row.energy);
            rowY.push_back(coordinate);
            rowEnergy.push_back(row.energy);
            rowErrorX.push_back(xErrorScale * std::sqrt(row.energy));
        }
        nRows = rows.size();

        constexpr double verticalTolerance = 1e-9; // mm
        const auto [minX, maxX] = std::minmax_element(rowX.begin(), rowX.end());
        const double nan = std::numeric_limits<double>::quiet_NaN();
        intercept = slope = chi2 = x0 = y0 = phi = nan;
        ndf = 0;
        rootStatus = -1;
        fitStatus = vertical;
        if (*maxX - *minX > verticalTolerance) {
            // Seed with X-on-Y regression, appropriate when the X errors dominate.
            const double centerX = (*minX + *maxX) / 2.;
            std::vector<double> fitX;
            double sumW = 0., sumX = 0., sumY = 0., sumYY = 0., sumXY = 0.;
            for (int i = 0; i < nRows; ++i) {
                fitX.push_back(rowX[i] - centerX);
                const double weight = 1. / (rowErrorX[i] * rowErrorX[i]);
                sumW += weight;
                sumX += weight * fitX.back();
                sumY += weight * rowY[i];
                sumYY += weight * rowY[i] * rowY[i];
                sumXY += weight * fitX.back() * rowY[i];
            }
            const double covXY = sumXY - sumX * sumY / sumW;
            const double varY = sumYY - sumY * sumY / sumW;
            const double seedSlope = std::copysign(
                std::min(maxAbsSlope, varY / std::abs(covXY)), covXY);
            line.SetParameters((sumY - seedSlope * sumX) / sumW, seedSlope);
            TGraphErrors graph(nRows, fitX.data(), rowY.data(), rowErrorX.data(), rowErrorY.data());
            // F forces ROOT to account for the X errors when fitting pol1.
            const TFitResultPtr result = graph.Fit(&line, "FQSN");
            rootStatus = result;
            if (result.Get()) {
                slope = result->Parameter(1);
                intercept = result->Parameter(0) - slope * centerX;
                chi2 = result->Chi2();
                ndf = result->Ndf();
            }

            fitStatus = failed;
            if (std::isfinite(slope) && std::abs(slope) > maxAbsSlope) {
                fitStatus = steep;
            } else if (rootStatus == 0 && result.Get() && result->IsValid() &&
                       std::isfinite(intercept) && std::isfinite(slope) && std::isfinite(chi2)) {
                fitStatus = accepted;
                x0 = centerX;
                y0 = result->Parameter(0);
                phi = std::atan(slope);
                if (phi < 0.) phi += std::acos(-1.);
            }
        }
        ++counts[fitStatus];
        if (fits.Fill() < 0) throw std::runtime_error("Cannot fill fits tree");
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("Could not finish reading clusters");
    if (fits.Write() <= 0) throw std::runtime_error("Cannot write fits tree");
    std::cout << fits.GetEntries() << " clusters: " << counts[accepted] << " accepted, "
              << counts[vertical] << " vertical, " << counts[failed] << " ROOT failures, "
              << counts[steep] << " above slope limit\n";
}
