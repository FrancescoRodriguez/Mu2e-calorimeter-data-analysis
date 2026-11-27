#include "cluster_geometry.hxx"

#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

void cluster_fit(const char* input = "output/clusters_125472.root",
                 const char* output = "output/cluster_fit_125472.root")
{
    std::unique_ptr<TFile> source(TFile::Open(input, "READ"));
    if (!source || source->IsZombie()) throw std::runtime_error("Cannot open clusters ROOT file");
    auto* clusters = source->Get<TTree>("clusters");
    if (!clusters) throw std::runtime_error("Missing clusters TTree");

    TTreeReader reader(clusters);
    TTreeReaderValue<Long64_t> inputEntry(reader, "entry");
    TTreeReaderValue<int> inputRun(reader, "nrun"), inputSubrun(reader, "nsubrun"),
        inputEvent(reader, "evnum"), inputCluster(reader, "clusterIndex");
    TTreeReaderArray<double> x(reader, "x"), y(reader, "y"), adc(reader, "adc");

    TFile destination(output, "CREATE");
    if (destination.IsZombie()) throw std::runtime_error("Cannot create fit ROOT file");
    if (auto* id = source->Get<TNamed>("sidet_uuid"); id && id->Write() <= 0)
        throw std::runtime_error("Cannot write sidet UUID");
    const double sigma = 34. / std::sqrt(12.);
    if (TParameter<double>("sigmaXY_mm", sigma).Write() <= 0)
        throw std::runtime_error("Cannot write measurement uncertainty");

    Long64_t entry;
    int nrun, nsubrun, evnum, clusterIndex, nRows, ndf;
    double x0, y0, phi, chi2;
    std::vector<double> rowX, rowY, residual;
    TTree fits("fits", "Orthogonal straight-line fit for each cluster");
    fits.Branch("entry", &entry);
    fits.Branch("nrun", &nrun);
    fits.Branch("nsubrun", &nsubrun);
    fits.Branch("evnum", &evnum);
    fits.Branch("clusterIndex", &clusterIndex);
    fits.Branch("nRows", &nRows);
    fits.Branch("x0", &x0);
    fits.Branch("y0", &y0);
    fits.Branch("phi", &phi);
    fits.Branch("chi2", &chi2);
    fits.Branch("ndf", &ndf);
    fits.Branch("rowX", &rowX);
    fits.Branch("rowY", &rowY);
    fits.Branch("residual", &residual);

    while (reader.Next()) {
        entry = *inputEntry;
        nrun = *inputRun;
        nsubrun = *inputSubrun;
        evnum = *inputEvent;
        clusterIndex = *inputCluster;
        if (x.GetSize() != y.GetSize() || x.GetSize() != adc.GetSize())
            throw std::runtime_error("Inconsistent crystal arrays");

        struct RowSum {
            double weightedX = 0., weight = 0.;
        };
        std::map<double, RowSum> rows;
        for (std::size_t i = 0; i < x.GetSize(); ++i) {
            if (!std::isfinite(x[i]) || !std::isfinite(y[i]) ||
                !std::isfinite(adc[i]) || adc[i] <= 0)
                throw std::runtime_error("Invalid crystal coordinates or amplitude");
            auto& row = rows[y[i]];
            row.weightedX += adc[i] * x[i];
            row.weight += adc[i];
        }
        if (rows.size() < 4) throw std::runtime_error("Cluster has fewer than four distinct rows");

        rowX.clear();
        rowY.clear();
        for (const auto& [rowYValue, sums] : rows) {
            const double rowXValue = sums.weightedX / sums.weight;
            rowX.push_back(rowXValue);
            rowY.push_back(rowYValue);
        }
        nRows = rows.size();

        const auto line = cluster_geometry::fit(rowX, rowY);
        x0 = line.x;
        y0 = line.y;
        phi = line.phi;

        // Signed residual along the normal (-sin(phi), cos(phi)).
        const double ux = std::cos(phi), uy = std::sin(phi);
        chi2 = 0.;
        residual.clear();
        for (int i = 0; i < nRows; ++i) {
            const double distance = ux * (rowY[i] - y0) - uy * (rowX[i] - x0);
            residual.push_back(distance);
            const double pull = distance / sigma;
            chi2 += pull * pull;
        }
        ndf = nRows - 2;
        if (fits.Fill() < 0) throw std::runtime_error("Cannot fill fits tree");
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("Could not finish reading clusters");
    if (fits.Write() <= 0) throw std::runtime_error("Cannot write fits tree");
    std::cout << fits.GetEntries() << " fitted clusters\n";
}
