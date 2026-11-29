#include "cosmic_clusters.C"

#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>

void inspect_cosmic_times(
    const char* input,
    const char* neighborPath = "crystal_neighbors.txt",
    const char* output = "cosmic_time_inspection.root",
    Long64_t maxEntries = 0, double minADC = 200.,
    const char* offsetCsv = "CalTimeCalib_125472.csv",
    double maxTimeSpan = 100.)
{
    if (maxEntries < 0 || !std::isfinite(minADC) || minADC < 0 ||
        !std::isfinite(maxTimeSpan) || maxTimeSpan < 0)
        throw std::runtime_error("Invalid entry limit, ADC threshold or time span");

    const auto neighbors = adjacency::readNeighbors(neighborPath);
    const auto offsets = adjacency::readOffsets(offsetCsv);
    for (int channel = 0; channel < 2 * adjacency::nCrystals; ++channel)
        if (!offsets.count(channel))
            throw std::runtime_error("Missing T0 for OfflineID " + std::to_string(channel));

    std::unique_ptr<TFile> source(TFile::Open(input, "READ"));
    if (!source || source->IsZombie()) throw std::runtime_error("Cannot open input ROOT file");
    auto* tree = source->Get<TTree>("sidet");
    if (!tree) throw std::runtime_error("Missing sidet TTree");
    adjacency::Input in(*tree);
    if (!in.laser || !tree->GetBranch("Tval") || !tree->GetBranch("templTime"))
        throw std::runtime_error("Missing sidet isLaser, Tval or templTime");
    if (maxEntries > 0 && maxEntries < tree->GetEntries())
        in.reader.SetEntriesRange(0, maxEntries);

    TFile destination(output, "CREATE");
    if (destination.IsZombie()) throw std::runtime_error("Cannot create new output ROOT file");

    TH1D leftRight("left_minus_right",
                   "Selected SiPM pairs;t_{left} - t_{right} [ns];Pairs",
                   800, -100., 100.);
    TH2D byCrystal("left_minus_right_by_crystal",
                   "Selected SiPM pairs by crystal;Crystal ID;t_{left} - t_{right} [ns]",
                   adjacency::nCrystals, -0.5, adjacency::nCrystals - 0.5, 800, -100., 100.);
    const double spanAxisMax = maxTimeSpan > 0. ? std::nextafter(maxTimeSpan, INFINITY) : 1.;
    TH1D spans("cluster_time_span",
               "Accepted clusters;t_{max} - t_{min} [ns];Clusters",
               400, 0., spanAxisMax);

    Long64_t entry;
    int crystalId, clusterIndex, nCrystals;
    double tLeft, tRight, deltaT, tMin, tMax, timeSpan;
    TTree pairs("sipm_pairs", "One row per selected crystal pair before clustering");
    pairs.Branch("entry", &entry);
    pairs.Branch("crystalId", &crystalId);
    pairs.Branch("tLeft", &tLeft);
    pairs.Branch("tRight", &tRight);
    pairs.Branch("deltaT", &deltaT);

    TTree clusters("cluster_spans", "One row per accepted cluster");
    clusters.Branch("entry", &entry);
    clusters.Branch("clusterIndex", &clusterIndex);
    clusters.Branch("nCrystals", &nCrystals);
    clusters.Branch("tMin", &tMin);
    clusters.Branch("tMax", &tMax);
    clusters.Branch("timeSpan", &timeSpan);

    while (in.reader.Next()) {
        entry = in.reader.GetCurrentEntry();
        // Apply the same event selection as cosmic_clusters.
        if (entry % 2 == 0) continue;
        const int nHits = *in.nHits;
        if (nHits < 8 || nHits > 100) continue;
        if (in.laser->GetBranch()->GetEntry(entry) <= 0)
            throw std::runtime_error("Cannot read sidet isLaser");
        if (in.laser->GetValue() != 0 || !in.complete(nHits)) continue;

        const auto hits = adjacency::makeHits(in, minADC, offsets);
        for (const auto& [id, hit] : hits) {
            crystalId = id;
            tLeft = in.Tval[hit.left] + in.templTime[hit.left] - offsets.at(2 * id);
            tRight = in.Tval[hit.right] + in.templTime[hit.right] - offsets.at(2 * id + 1);
            deltaT = tLeft - tRight;
            leftRight.Fill(deltaT);
            byCrystal.Fill(crystalId, deltaT);
            if (pairs.Fill() < 0) throw std::runtime_error("Cannot fill SiPM pairs tree");
        }

        clusterIndex = 0;
        for (const auto& component : adjacency::findClusters(hits, neighbors, maxTimeSpan)) {
            nCrystals = component.size();
            tMin = tMax = hits.at(component.front()).time;
            for (int id : component) {
                const double time = hits.at(id).time;
                tMin = std::min(tMin, time);
                tMax = std::max(tMax, time);
            }
            timeSpan = tMax - tMin;
            spans.Fill(timeSpan);
            if (clusters.Fill() < 0) throw std::runtime_error("Cannot fill cluster spans tree");
            ++clusterIndex;
        }
    }
    if (in.reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("Could not finish reading sidet");

    if (TNamed("sidet_uuid", source->GetUUID().AsString()).Write() <= 0 ||
        TNamed("time_calibration", offsetCsv).Write() <= 0 ||
        TParameter<double>("min_adc", minADC).Write() <= 0 ||
        TParameter<double>("max_cluster_time_span_ns", maxTimeSpan).Write() <= 0 ||
        leftRight.Write() <= 0 || byCrystal.Write() <= 0 || spans.Write() <= 0 ||
        pairs.Write() <= 0 || clusters.Write() <= 0)
        throw std::runtime_error("Cannot write inspection ROOT file");

    std::cout << pairs.GetEntries() << " selected SiPM pairs, "
              << clusters.GetEntries() << " accepted clusters in " << output << '\n';
}
