#include <TFile.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TNamed.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace adjacency {
constexpr int nCrystals = 1348; // Two calorimeter disks, 674 crystals each.
using Table = std::map<int, double>;

// Read the T0 calibration table. Thanks Sabrina!
Table readOffsets(const std::string& path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open " + path);
    Table values;
    std::string line;
    if (!std::getline(input, line) || line.find("TABLE CalTimeCalib ") != 0)
        throw std::runtime_error("Missing CalTimeCalib header in " + path);
    while (std::getline(input, line)) {
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int key;
        double value;
        std::string trailing;
        if (!(row >> key >> value) || (row >> trailing) || key < 0 ||
            !std::isfinite(value) || !values.emplace(key, value).second)
            throw std::runtime_error("Invalid or duplicate row in " + path + ": " + line);
    }
    if (values.empty()) throw std::runtime_error("Empty table: " + path);
    return values;
}

// Read input data
struct Input {
    static constexpr int waveStride = 200; // sidet leaf wave[nHits][200].
    TTreeReader reader;
    TTreeReaderValue<Int_t> nrun{reader,"nrun"}, nsubrun{reader,"nsubrun"},
        evnum{reader,"evnum"}, nHits{reader,"nHits"};
    TTreeReaderArray<Int_t> iCry{reader,"iCry"}, SiPM{reader,"SiPM"}, type{reader,"type"},
        iDAQ{reader,"iDAQ"}, nSamples{reader,"nSamples"};
    TTreeReaderArray<Double_t> Xval{reader,"Xval"}, Yval{reader,"Yval"},
        Tval{reader,"Tval"}, templTime{reader,"templTime"}, bline{reader,"bline"};
    TLeaf* wave;
    TLeaf* laser;
    const double* samples = nullptr;

    explicit Input(TTree& tree) : reader(&tree), wave(tree.GetLeaf("wave")), laser(tree.GetLeaf("isLaser"))
    {
        if (!wave || std::string(wave->GetTypeName()) != "Double_t" ||
            wave->GetLenStatic() != waveStride || wave->GetLeafCount() != tree.GetLeaf("nHits"))
            throw std::runtime_error("Expected sidet leaf wave[nHits][200]/D");
    }

    bool complete(std::size_t n)
    {
        if (iCry.GetSize() != n || SiPM.GetSize() != n || type.GetSize() != n ||
            iDAQ.GetSize() != n || Xval.GetSize() != n || Yval.GetSize() != n ||
            nSamples.GetSize() != n || bline.GetSize() != n)
            return false;
        if (Tval.GetSize() != n || templTime.GetSize() != n) return false;

        samples = nullptr;
        if (wave->GetBranch()->GetEntry(reader.GetCurrentEntry()) <= 0 ||
            static_cast<std::size_t>(wave->GetNdata()) < n * waveStride)
            return false;
        samples = static_cast<const double*>(wave->GetValuePointer());
        return samples != nullptr;
    }
};

// Waveforms selection
bool passesWaveform(Input& in, int hit, double& peak)
{
    const int count = in.nSamples[hit];
    const double baseline = in.bline[hit];
    if (count < 10 || count > Input::waveStride || !std::isfinite(baseline))
        return false;
    const auto start = static_cast<std::size_t>(hit) * Input::waveStride;
    peak = -INFINITY;
    for (int k = 0; k < count; ++k) {
        const double sample = in.samples[start + k];
        if (!std::isfinite(sample)) return false;
        peak = std::max(peak, sample);
    }
    // sidet stores pedestal-subtracted samples. Restore the baseline for saturation check
    return peak + baseline < 4090.;
}

constexpr int crystalsPerDisk = nCrystals / 2;
using Neighbors = std::array<std::set<int>, nCrystals>;

// I have made a .txt file with the neighbors crystal for each crystal
Neighbors readNeighbors(const char* path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error(std::string("Cannot open ") + path);

    Neighbors neighbors;
    std::set<int> seen;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        int id;
        if (!(row >> id) || id < 0 || id >= nCrystals || !seen.insert(id).second)
            throw std::runtime_error("Invalid or duplicate crystal row: " + line);
        int neighbor;
        while (row >> std::ws && !row.eof()) {
            if (!(row >> neighbor) || neighbor < 0 || neighbor >= nCrystals ||
                neighbor == id || neighbor / crystalsPerDisk != id / crystalsPerDisk ||
                !neighbors[id].insert(neighbor).second)
                throw std::runtime_error("Invalid neighbor row: " + line);
        }
        if (neighbors[id].size() > 6)
            throw std::runtime_error("Too many neighbors: " + line);
    }
    if (seen.size() != neighbors.size())
        throw std::runtime_error("Incomplete crystal adjacency map");
    for (int id : seen)
        for (int neighbor : neighbors[id])
            if (!neighbors[neighbor].count(id))
                throw std::runtime_error("Non-reciprocal adjacency for crystal " + std::to_string(id));
    return neighbors;
}

struct Hit {
    int id;
    double x, y, adc, time;
    int left, right;
};

std::map<int, Hit> makeHits(Input& input, double minADC, const Table& offsets)
{
    // Count all crystal pulses before applying cuts, so duplicate sides stay ambiguous.
    std::map<int, std::array<std::vector<int>, 2>> indices;
    for (int i = 0; i < *input.nHits; ++i) {
        const int id = input.iCry[i], side = input.SiPM[i];
        if (id >= 0 && id < nCrystals && side >= 0 && side < 2 && input.type[i] == 0)
            indices[id][side].push_back(i);
    }

    std::map<int, Hit> hits;
    for (const auto& [id, sides] : indices) {
        if (sides[0].size() != 1 || sides[1].size() != 1) continue;
        const int l = sides[0].front(), r = sides[1].front();
        const double x = input.Xval[l], y = input.Yval[l];
        if (input.iDAQ[l] < 0 || input.iDAQ[r] < 0 || input.iDAQ[l] == input.iDAQ[r] ||
            !std::isfinite(x) || !std::isfinite(y) || x != input.Xval[r] || y != input.Yval[r])
            continue;
        double leftPeak, rightPeak;
        if (!passesWaveform(input, l, leftPeak) ||
            !passesWaveform(input, r, rightPeak)) continue;
        const double adc = (leftPeak + rightPeak) / 2.;
        // templTime is the peak time from the template fit already stored in sidet.
        const double leftTime = input.Tval[l] + input.templTime[l] - offsets.at(2 * id); // Compute the calibrated times
        const double rightTime = input.Tval[r] + input.templTime[r] - offsets.at(2 * id + 1);
        if (std::abs(leftTime - rightTime) > 0.5) continue;
        const double time = (leftTime + rightTime) / 2.;
        if (adc > minADC && std::isfinite(time)) hits.emplace(id, Hit{id, x, y, adc, time, l, r});
    }
    return hits;
}

std::vector<std::vector<int>> findClusters(const std::map<int, Hit>& hits, const Neighbors& neighbors,
                                           double maxTimeSpan)
{
    std::vector<std::vector<int>> clusters;
    std::set<int> visited;
    for (const auto& entry : hits) {
        const int seed = entry.first;
        if (!visited.insert(seed).second) continue; // If the second hit is not visited yet, it becomes a new cluster seed

        // The cluster vector is also the queue of crystals whose neighbors we visit.
        std::vector<int> cluster{seed};
        double earliest = entry.second.time, latest = earliest;
        std::set<double> rows;
        for (std::size_t next = 0; next < cluster.size(); ++next) {
            const int id = cluster[next];
            rows.insert(hits.at(id).y);
            for (int neighbor : neighbors[id]) {
                const auto hit = hits.find(neighbor);
                if (hit == hits.end() || visited.count(neighbor)) continue;
                const double newEarliest = std::min(earliest, hit->second.time);
                const double newLatest = std::max(latest, hit->second.time);
                if (newLatest - newEarliest > maxTimeSpan) continue; // Time consistency inside the cluster

                earliest = newEarliest;
                latest = newLatest;
                visited.insert(neighbor);
                cluster.push_back(neighbor);
            }
        }
        if (cluster.size() >= 4 && rows.size() >= 4) clusters.push_back(std::move(cluster));
    }
    return clusters;
}
}

void cosmic_clusters(
    const char* input = "/Users/francesco/Desktop/Mu2e/templates/data/cosmics/run125472_caloreco.root",
    const char* neighborPath = "crystal_neighbors.txt",
    const char* output = "output/clusters_125472.root",
    Long64_t maxEntries = 0, double minADC = 200.,
    const char* offsetCsv = "/Users/francesco/Desktop/CalTimeCalib_125472.csv",
    double maxTimeSpan = 100.)
{
    if (maxEntries < 0 || !std::isfinite(minADC) || minADC < 0 ||
        !std::isfinite(maxTimeSpan) || maxTimeSpan < 0)
        throw std::runtime_error("Invalid entry limit, ADC threshold or time span");
    const auto neighbors = adjacency::readNeighbors(neighborPath);
    const auto offsets = adjacency::readOffsets(offsetCsv);
    for (int offlineId = 0; offlineId < 2 * adjacency::nCrystals; ++offlineId)
        if (!offsets.count(offlineId))
            throw std::runtime_error("Missing T0 for OfflineID " + std::to_string(offlineId));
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
    if (TNamed("sidet_uuid", source->GetUUID().AsString()).Write() <= 0 ||
        TNamed("time_calibration", offsetCsv).Write() <= 0)
        throw std::runtime_error("Cannot write cluster metadata");

    Long64_t entry;
    int nrun, nsubrun, evnum, nHits, clusterIndex, nCrystals, nRows;
    std::vector<int> crystalId, indexLeft, indexRight;
    std::vector<double> x, y, adc, time;
    TTree clusters("clusters", "One row per accepted adjacency cluster");
    clusters.Branch("entry", &entry);
    clusters.Branch("nrun", &nrun);
    clusters.Branch("nsubrun", &nsubrun);
    clusters.Branch("evnum", &evnum);
    clusters.Branch("nHits", &nHits);
    clusters.Branch("clusterIndex", &clusterIndex);
    clusters.Branch("nCrystals", &nCrystals);
    clusters.Branch("nRows", &nRows);
    clusters.Branch("crystalId", &crystalId);
    clusters.Branch("indexLeft", &indexLeft);
    clusters.Branch("indexRight", &indexRight);
    clusters.Branch("x", &x);
    clusters.Branch("y", &y);
    clusters.Branch("adc", &adc);
    clusters.Branch("time", &time);

    Long64_t selected = 0, malformed = 0;
    while (in.reader.Next()) {
        entry = in.reader.GetCurrentEntry();
        if (entry % 2 == 0) continue; // Original zero-based sidet entry.
        nHits = *in.nHits;
        if (nHits < 8 || nHits > 100) continue;
        if (in.laser->GetBranch()->GetEntry(entry) <= 0)
            throw std::runtime_error("Cannot read sidet isLaser");
        if (in.laser->GetValue() != 0) continue;
        if (!in.complete(nHits)) {
            ++malformed;
            continue;
        }

        ++selected;
        nrun = *in.nrun;
        nsubrun = *in.nsubrun;
        evnum = *in.evnum;
        clusterIndex = 0;
        const auto hits = adjacency::makeHits(in, minADC, offsets);
        for (const auto& component : adjacency::findClusters(hits, neighbors, maxTimeSpan)) {
            crystalId = component;
            nCrystals = crystalId.size();
            indexLeft.clear();
            indexRight.clear();
            x.clear();
            y.clear();
            adc.clear();
            time.clear();
            for (int id : crystalId) {
                const auto& hit = hits.at(id);
                indexLeft.push_back(hit.left);
                indexRight.push_back(hit.right);
                x.push_back(hit.x);
                y.push_back(hit.y);
                adc.push_back(hit.adc);
                time.push_back(hit.time);
            }
            nRows = std::set<double>(y.begin(), y.end()).size();
            if (clusters.Fill() < 0) throw std::runtime_error("Cannot fill clusters tree");
            ++clusterIndex;
        }
    }
    if (in.reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error("Could not finish reading sidet");
    if (clusters.Write() <= 0) throw std::runtime_error("Cannot write clusters tree");
    std::cout << selected << " selected events, " << malformed << " malformed events, "
              << clusters.GetEntries() << " accepted clusters\n";
}
