//
// Online DQM of the luminosity (intensity) stream
// Original author: Hope Applegate, 2026
//
// The LumiStreamFilter (Offline/DAQ) records a few observables of every event --
// calorimeter hits per disk, calorimeter energy, CAPHRI hits, tracker hits,
// proton and electron time clusters (TZClusterFinder) -- and the event header, as
// index-aligned vectors written into the sub-run (or into every `eventFreq`-th event).
// The two time-cluster products share a type and are told apart by their instance
// name: "<app>Proton" / "<app>Electron" in the sub-run, "proton" / "electron" in the
// event (mu2e-trig-config core/filters/trigDAQFilters.fcl). From each event this
// module reconstructs N(POT) with every estimator in RecoNPOT.hh and monitors:
//
//   input/          which products each event carried
//   observables/    per-event distributions of the observables
//   recoNPOT/       per-event N(POT) from each estimator; primary = mean of tracker
//                   hits and calorimeter disk 1
//   consistency/    agreement of the two primary estimators
//   spill/          event-header spill flag, primary N(POT) on / off spill
//   subrun_summary/ count of OK / WARN / FLAG sub-runs
//
// and, as live graphs capped at maxGraphPoints points each:
//
//   trend/          means over blocks of nEventsPerBin events
//   subrun_trend/   per-sub-run means, status, event count, on-spill fraction,
//                   integrated N(POT) and muon stops over the run
//
// Booking and filling live in LumiDQMClient (an Offline/DQMHelpers DQMClient); the
// module collects the input and publishes through detail/DQMPublisher.hh as
// lumi/<group> and lumi/graphs. The `hists` table chooses what is published; without
// one, every histogram is, grouped by its directory, and the graphs are booked.

// art includes
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Provenance.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalTable.h"

// ROOT includes
#include <TGraph.h>
#include <TH1F.h>
#include <TH2F.h>

// Mu2e includes
#include "Offline/DQMHelpers/inc/DQMClient.hh"
#include "Offline/DQMHelpers/inc/DQMHistSetConfig.hh"
#include "Offline/RecoDataProducts/inc/IntensityInfoCalo.hh"
#include "Offline/RecoDataProducts/inc/IntensityInfoTimeCluster.hh"
#include "Offline/RecoDataProducts/inc/IntensityInfoTrackerHits.hh"
#include "artdaq-core-mu2e/Data/EventHeader.hh"

// OTS includes
#include "otsdaq-mu2e-dqm/ArtModules/RecoNPOT.hh"
#include "otsdaq-mu2e-dqm/ArtModules/detail/DQMPublisher.hh"

// std includes
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace mu2e
{

// One lumi-stream event. The LumiStreamFilter keeps its vectors index-aligned, so
// element i of each product describes the same event; a product the filter was not
// configured to write leaves its pointer null.
struct LumiEntry
{
	const IntensityInfoCalo*        calo{nullptr};
	const IntensityInfoTrackerHits* tracker{nullptr};
	const IntensityInfoTimeCluster* protonClusters{nullptr};
	const IntensityInfoTimeCluster* electronClusters{nullptr};
	const EventHeader*              header{nullptr};
};

// ======================================================================
// LumiDQMClient: books and fills everything; knows nothing about art input or sending
// ======================================================================
class LumiDQMClient : public DQMClient
{
  public:
	static constexpr int kBinningVersion = 1;

	enum class Status
	{
		OK   = 0,
		WARN = 1,
		FLAG = 2
	};

	struct Settings
	{
		double      minPOT;
		double      maxPOT;
		double      maxEstimatorDiff;
		double      minCaloHits;
		double      maxCaloHits;
		double      minTrackerHits;
		double      maxTrackerHits;
		std::size_t eventsPerTrendPoint;
		std::size_t maxGraphPoints;
		bool        onSpillOnly;
		double      muonStopsPerPOT;
	};

	// Every per-event quantity. Its entry in kQuantities books the histogram and, when
	// marked for trending, the two trend graphs, so adding one is a line in each list.
	enum Quantity : std::size_t
	{
		kNCaloHits,
		kNCaloHitsD0,
		kNCaloHitsD1,
		kCaloEnergy,
		kNCaphriHits,
		kNTrackerHits,
		kNProtonTCs,
		kNElectronTCs,
		kRecoPrimary,
		kRecoTrackerHits,
		kRecoCaloEnergy,
		kRecoCaloHits,
		kRecoCaloHitsD0,
		kRecoCaloHitsD1,
		kRecoCaphriHits,
		kRecoProtonTCs,
		kEstimatorDiff,
		kNQuantities
	};

	LumiDQMClient(const DQMHistSet::Config& hists, const Settings& settings)
	    : DQMClient("LumiDQM", kBinningVersion, hists), settings_(settings)
	{
	}

	void Fill(const LumiEntry& entry);

	static const char* statusString(Status status);

  private:
	using Values = std::array<std::optional<double>, kNQuantities>;

	// Sum and count per quantity; a quantity missing from an event is not counted.
	struct Sums
	{
		std::array<double, kNQuantities>      sum{};
		std::array<std::size_t, kNQuantities> count{};

		void add(const Values& values)
		{
			for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
				if(values[quantity])
				{
					sum[quantity] += *values[quantity];
					++count[quantity];
				}
		}
		std::optional<double> mean(std::size_t quantity) const
		{
			if(count[quantity] == 0)
				return std::nullopt;
			return sum[quantity] / count[quantity];
		}
		void clear()
		{
			sum.fill(0.);
			count.fill(0);
		}
	};

	void book() override;
	void endSubRun() override;
	void resetForNewRun() override;

	static Values compute(const LumiEntry& entry);
	Status        evaluateSubRun(std::vector<std::string>& reasons) const;
	void printSubRunSummary(Status status, const std::vector<std::string>& reasons) const;
	void clearSubRun();

	Settings settings_;

	// Histograms
	std::array<DQMH1<TH1F>, kNQuantities> quantityHists_;
	DQMH2<TH2F>                           estimatorDiffVsPOT_;
	DQMH2<TH2F>                           trackerVsCaloD1_;
	DQMH1<TH1F>                           entryContent_;
	DQMH1<TH1F>                           spillFlag_;
	DQMH1<TH1F>                           recoPrimaryOnSpill_;
	DQMH1<TH1F>                           recoPrimaryOffSpill_;
	DQMH1<TH1F>                           subRunStatus_;

	// Live graphs (inert unless the hists table sets liveSeries)
	std::array<DQMSeries*, kNQuantities> blockTrend_{};
	std::array<DQMSeries*, kNQuantities> subRunTrend_{};
	DQMSeries*                           statusVsSubRun_{nullptr};
	DQMSeries*                           nEventsVsSubRun_{nullptr};
	DQMSeries*                           onSpillFractionVsSubRun_{nullptr};
	DQMSeries*                           integratedPOTVsSubRun_{nullptr};
	DQMSeries* muonStopsVsSubRun_{nullptr};  // null when muonStopsPerPOT is 0

	// Accumulators. "Averaged" events are those not excluded by onSpillOnly.
	Sums        blockSums_;
	Sums        subRunSums_;
	std::size_t blockEvents_{0};
	std::size_t runEvents_{0};  // x axis of the block trend graphs
	std::size_t subRunEvents_{0};
	std::size_t subRunAveragedEvents_{0};
	std::size_t subRunEventsWithHeader_{0};
	std::size_t subRunOnSpillEvents_{0};
	double      runIntegratedPOT_{0.};
};

namespace
{
struct QuantitySpec
{
	const char* path;    // directory/name of the histogram
	const char* label;   // histogram and graph title
	const char* xTitle;  // the quantity's axis title
	DQMAxis     axis;
	bool        trend;  // also book block and per-sub-run trend graphs
};

constexpr DQMAxis kPOTAxis{200, 0., 2.e8};
constexpr DQMAxis kPOTAxis2D{100, 0., 2.e8};
constexpr DQMAxis kEstimatorDiffAxis{100, -5.e7, 5.e7};

// In LumiDQMClient::Quantity order
constexpr QuantitySpec kQuantities[] = {
    {"observables/NCaloHits",
     "N(calorimeter hits)",
     "N(hits)",
     DQMAxis(100, 0., 5000.),
     true},
    {"observables/NCaloHitsD0",
     "N(calorimeter hits, disk 0)",
     "N(hits)",
     DQMAxis(100, 0., 3000.),
     true},
    {"observables/NCaloHitsD1",
     "N(calorimeter hits, disk 1)",
     "N(hits)",
     DQMAxis(100, 0., 2000.),
     true},
    {"observables/CaloEnergy",
     "Calorimeter energy",
     "E (MeV)",
     DQMAxis(100, 0., 12000.),
     true},
    {"observables/NCaphriHits",
     "N(CAPHRI hits)",
     "N(hits)",
     DQMAxis::Counts(0, 29),
     true},
    {"observables/NTrackerHits",
     "N(tracker hits)",
     "N(hits)",
     DQMAxis(100, 0., 10000.),
     true},
    {"observables/NProtonTCs",
     "N(proton time clusters)",
     "N(time clusters)",
     DQMAxis::Counts(0, 39),
     true},
    {"observables/NElectronTCs",
     "N(electron time clusters)",
     "N(time clusters)",
     DQMAxis::Counts(0, 99),
     true},
    {"recoNPOT/RecoNPOT_primary",
     "Reco N(POT), primary = mean(tracker hits, calo disk 1)",
     "N(POT)",
     kPOTAxis,
     true},
    {"recoNPOT/RecoNPOT_trackerHits",
     "Reco N(POT) from tracker hits",
     "N(POT)",
     kPOTAxis,
     true},
    {"recoNPOT/RecoNPOT_caloEnergy",
     "Reco N(POT) from calorimeter energy",
     "N(POT)",
     kPOTAxis,
     false},
    {"recoNPOT/RecoNPOT_caloHits",
     "Reco N(POT) from calorimeter hits",
     "N(POT)",
     kPOTAxis,
     false},
    {"recoNPOT/RecoNPOT_caloHitsD0",
     "Reco N(POT) from calorimeter disk 0 hits",
     "N(POT)",
     kPOTAxis,
     false},
    {"recoNPOT/RecoNPOT_caloHitsD1",
     "Reco N(POT) from calorimeter disk 1 hits",
     "N(POT)",
     kPOTAxis,
     true},
    {"recoNPOT/RecoNPOT_caphriHits",
     "Reco N(POT) from CAPHRI hits",
     "N(POT)",
     kPOTAxis,
     false},
    {"recoNPOT/RecoNPOT_protonTCs",
     "Reco N(POT) from proton time clusters",
     "N(POT)",
     kPOTAxis,
     false},
    {"consistency/EstimatorDiff",
     "Reco N(POT), tracker hits - calo disk 1",
     "#DeltaN(POT)",
     kEstimatorDiffAxis,
     true},
};
static_assert(std::size(kQuantities) == LumiDQMClient::kNQuantities,
              "kQuantities must list every LumiDQMClient::Quantity, in order");

std::string leafName(const std::string& path) { return path.substr(path.rfind('/') + 1); }

std::string formatNumber(double value)
{
	std::ostringstream out;
	out << std::setprecision(4) << value;
	return out.str();
}

void labelBins(const DQMH1<TH1F>& hist, std::initializer_list<const char*> labels)
{
	hist.ForEach([&labels](TH1F* h) {
		int bin = 1;
		for(const char* label : labels)
			h->GetXaxis()->SetBinLabel(bin++, label);
	});
}
}  // namespace

const char* LumiDQMClient::statusString(Status status)
{
	switch(status)
	{
	case Status::OK:
		return "OK";
	case Status::WARN:
		return "WARN";
	case Status::FLAG:
		return "FLAG <<<";
	}
	return "UNKNOWN";
}

void LumiDQMClient::book()
{
	const std::string blockSize = std::to_string(settings_.eventsPerTrendPoint);
	for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
	{
		const QuantitySpec& spec  = kQuantities[quantity];
		const std::string   name  = leafName(spec.path);
		const std::string   label = spec.label;
		const std::string   mean  = std::string("#LT") + spec.xTitle + "#GT";

		quantityHists_[quantity] = hists().book1<TH1F>(
		    spec.path, label + ";" + spec.xTitle + ";Events", spec.axis);
		if(!spec.trend)
			continue;
		blockTrend_[quantity] = &series().book(
		    "trend/" + name + "_vs_Nevents",
		    label + ", mean of " + blockSize + " events;Lumi-stream event in run;" + mean,
		    settings_.maxGraphPoints);
		subRunTrend_[quantity] =
		    &series().book("subrun_trend/" + name + "_vs_subrun",
		                   label + ", mean per sub-run;Sub-run;" + mean,
		                   settings_.maxGraphPoints);
	}

	estimatorDiffVsPOT_ =
	    hists().book2<TH2F>("consistency/EstimatorDiff_vs_POT",
	                        "Estimator difference vs primary reco N(POT);Primary reco "
	                        "N(POT);Tracker hits - calo disk 1 #DeltaN(POT)",
	                        kPOTAxis2D,
	                        kEstimatorDiffAxis);
	trackerVsCaloD1_ =
	    hists().book2<TH2F>("consistency/RecoNPOT_trackerHits_vs_caloHitsD1",
	                        "Reco N(POT), tracker hits vs calo disk 1;N(POT) from calo "
	                        "disk 1;N(POT) from tracker hits",
	                        kPOTAxis2D,
	                        kPOTAxis2D);

	entryContent_ =
	    hists().book1<TH1F>("input/EntryContent",
	                        "Lumi-stream events carrying each product;;Events",
	                        DQMAxis::Counts(0, 4));
	labelBins(entryContent_,
	          {"calo", "tracker", "proton TCs", "electron TCs", "event header"});

	spillFlag_ = hists().book1<TH1F>(
	    "spill/SpillFlag", "Event-header spill flag;;Events", DQMAxis::Counts(0, 1));
	labelBins(spillFlag_, {"off spill", "on spill"});
	recoPrimaryOnSpill_ =
	    hists().book1<TH1F>("spill/RecoNPOT_primary_onSpill",
	                        "Primary reco N(POT), on spill;N(POT);Events",
	                        kPOTAxis);
	recoPrimaryOffSpill_ =
	    hists().book1<TH1F>("spill/RecoNPOT_primary_offSpill",
	                        "Primary reco N(POT), off spill;N(POT);Events",
	                        kPOTAxis);

	subRunStatus_ = hists().book1<TH1F>("subrun_summary/SubRunStatus",
	                                    "Sub-run DQM status;;Sub-runs",
	                                    DQMAxis::Counts(0, 2));
	labelBins(subRunStatus_, {"OK", "WARN", "FLAG"});

	const std::size_t maxPoints = settings_.maxGraphPoints;
	statusVsSubRun_ =
	    &series().book("subrun_trend/SubRunStatus_vs_subrun",
	                   "DQM status per sub-run;Sub-run;Status (0=OK 1=WARN 2=FLAG)",
	                   maxPoints);
	nEventsVsSubRun_ = &series().book("subrun_trend/NEvents_vs_subrun",
	                                  "Lumi-stream events per sub-run;Sub-run;N(events)",
	                                  maxPoints);
	onSpillFractionVsSubRun_ =
	    &series().book("subrun_trend/OnSpillFraction_vs_subrun",
	                   "Fraction of events on spill (event header);Sub-run;Fraction",
	                   maxPoints);
	integratedPOTVsSubRun_ =
	    &series().book("subrun_trend/IntegratedRecoNPOT_vs_subrun",
	                   "Primary reco N(POT) summed over the run;Sub-run;#SigmaN(POT)",
	                   maxPoints);
	if(settings_.muonStopsPerPOT > 0.)
		muonStopsVsSubRun_ = &series().book("subrun_trend/MuonStops_vs_subrun",
		                                    "Stopped muons over the run (" +
		                                        formatNumber(settings_.muonStopsPerPOT) +
		                                        " per POT);Sub-run;N(stopped #mu)",
		                                    maxPoints);
}

LumiDQMClient::Values LumiDQMClient::compute(const LumiEntry& entry)
{
	Values values;
	if(const IntensityInfoCalo* calo = entry.calo)
	{
		const int nCaphri       = static_cast<int>(calo->nCaphriHits());
		values[kNCaloHits]      = calo->nCaloHits();
		values[kNCaloHitsD0]    = calo->nCaloHitsD0();
		values[kNCaloHitsD1]    = calo->nCaloHitsD1();
		values[kCaloEnergy]     = calo->caloEnergy();
		values[kNCaphriHits]    = nCaphri;
		values[kRecoCaloEnergy] = RecoNPOT::POTfromCaloEnergy(calo->caloEnergy());
		values[kRecoCaloHits]   = RecoNPOT::POTfromCaloHits(calo->nCaloHits());
		values[kRecoCaloHitsD0] = RecoNPOT::POTfromnHitsD0(calo->nCaloHitsD0());
		values[kRecoCaloHitsD1] = RecoNPOT::POTfromnHitsD1(calo->nCaloHitsD1());
		values[kRecoCaphriHits] = RecoNPOT::POTfromCAPHRI(nCaphri);
	}
	if(const IntensityInfoTrackerHits* tracker = entry.tracker)
	{
		values[kNTrackerHits]    = tracker->nTrackerHits();
		values[kRecoTrackerHits] = RecoNPOT::POTfromTrackerHits(tracker->nTrackerHits());
	}
	// Both come from TZClusterFinder, so the TZ fit applies; electrons have no fit yet
	if(const IntensityInfoTimeCluster* protonClusters = entry.protonClusters)
	{
		values[kNProtonTCs]    = protonClusters->nTCs();
		values[kRecoProtonTCs] = RecoNPOT::POTfromTZTCs(protonClusters->nTCs());
	}
	if(const IntensityInfoTimeCluster* electronClusters = entry.electronClusters)
		values[kNElectronTCs] = electronClusters->nTCs();
	if(values[kRecoTrackerHits] && values[kRecoCaloHitsD1])
	{
		values[kRecoPrimary] =
		    (*values[kRecoTrackerHits] + *values[kRecoCaloHitsD1]) / 2.;
		values[kEstimatorDiff] = *values[kRecoTrackerHits] - *values[kRecoCaloHitsD1];
	}
	return values;
}

void LumiDQMClient::Fill(const LumiEntry& entry)
{
	const EventHeader* header = entry.header;
	beginEvent(header ? std::optional<uint64_t>(header->ewt) : std::nullopt);
	++runEvents_;
	++subRunEvents_;

	if(entry.calo)
		entryContent_.Fill(0);
	if(entry.tracker)
		entryContent_.Fill(1);
	if(entry.protonClusters)
		entryContent_.Fill(2);
	if(entry.electronClusters)
		entryContent_.Fill(3);
	if(header)
		entryContent_.Fill(4);

	const Values values = compute(entry);
	for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
		if(values[quantity])
			quantityHists_[quantity].Fill(*values[quantity]);
	if(values[kRecoPrimary])
	{
		estimatorDiffVsPOT_.Fill(*values[kRecoPrimary], *values[kEstimatorDiff]);
		trackerVsCaloD1_.Fill(*values[kRecoCaloHitsD1], *values[kRecoTrackerHits]);
	}

	if(header)
	{
		++subRunEventsWithHeader_;
		const bool onSpill = header->isOnSpill();
		spillFlag_.Fill(onSpill ? 1 : 0);
		if(onSpill)
			++subRunOnSpillEvents_;
		if(values[kRecoPrimary])
			(onSpill ? recoPrimaryOnSpill_ : recoPrimaryOffSpill_)
			    .Fill(*values[kRecoPrimary]);
		// No beam off spill: with onSpillOnly these events stay out of the means,
		// the sub-run status and the integrated N(POT)
		if(settings_.onSpillOnly && !onSpill)
			return;
	}

	++subRunAveragedEvents_;
	subRunSums_.add(values);
	blockSums_.add(values);
	if(++blockEvents_ < settings_.eventsPerTrendPoint)
		return;
	for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
		if(blockTrend_[quantity])
			if(const auto mean = blockSums_.mean(quantity))
				blockTrend_[quantity]->Add(runEvents_, *mean);
	blockSums_.clear();
	blockEvents_ = 0;
}

LumiDQMClient::Status LumiDQMClient::evaluateSubRun(
    std::vector<std::string>& reasons) const
{
	Status status = Status::OK;

	auto flag = [&](const std::string& why) {
		status = Status::FLAG;
		reasons.push_back("[FLAG] " + why);
	};
	auto warn = [&](const std::string& why) {
		if(status == Status::OK)
			status = Status::WARN;
		reasons.push_back("[WARN] " + why);
	};

	if(subRunAveragedEvents_ == 0)
	{
		flag(settings_.onSpillOnly ? "no on-spill lumi-stream events"
		                           : "no lumi-stream events");
		return status;
	}

	// low = FLAG (dead detector or no beam), high = WARN (noisy or unusually intense)
	auto checkRange = [&](std::size_t quantity,
	                      double      low,
	                      double      high,
	                      const char* what,
	                      const char* lowKey,
	                      const char* highKey) {
		const auto mean = subRunSums_.mean(quantity);
		if(!mean)
			flag(std::string("no ") + what + " information");
		else if(*mean < low)
			flag("mean " + std::string(what) + " " + formatNumber(*mean) + " below " +
			     lowKey + " (" + formatNumber(low) + ")");
		else if(*mean > high)
			warn("mean " + std::string(what) + " " + formatNumber(*mean) + " above " +
			     highKey + " (" + formatNumber(high) + ")");
	};
	checkRange(kRecoPrimary,
	           settings_.minPOT,
	           settings_.maxPOT,
	           "primary reco N(POT)",
	           "minPOTthreshold",
	           "maxPOTthreshold");
	checkRange(kNCaloHits,
	           settings_.minCaloHits,
	           settings_.maxCaloHits,
	           "N(calo hits)",
	           "minCaloHits",
	           "maxCaloHits");
	checkRange(kNTrackerHits,
	           settings_.minTrackerHits,
	           settings_.maxTrackerHits,
	           "N(tracker hits)",
	           "minTrackerHits",
	           "maxTrackerHits");

	const auto diff = subRunSums_.mean(kEstimatorDiff);
	if(diff && std::abs(*diff) > settings_.maxEstimatorDiff)
		warn("mean estimator difference " + formatNumber(*diff) +
		     " beyond maxEstimatorDiff (" + formatNumber(settings_.maxEstimatorDiff) +
		     ")");
	return status;
}

void LumiDQMClient::endSubRun()
{
	const double             x = subrun();
	std::vector<std::string> reasons;
	const Status             status = evaluateSubRun(reasons);

	subRunStatus_.Fill(static_cast<int>(status));
	statusVsSubRun_->Add(x, static_cast<int>(status));
	nEventsVsSubRun_->Add(x, subRunEvents_);
	if(subRunEventsWithHeader_ > 0)
		onSpillFractionVsSubRun_->Add(
		    x, static_cast<double>(subRunOnSpillEvents_) / subRunEventsWithHeader_);
	for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
		if(subRunTrend_[quantity])
			if(const auto mean = subRunSums_.mean(quantity))
				subRunTrend_[quantity]->Add(x, *mean);

	runIntegratedPOT_ += subRunSums_.sum[kRecoPrimary];
	integratedPOTVsSubRun_->Add(x, runIntegratedPOT_);
	if(muonStopsVsSubRun_)
		muonStopsVsSubRun_->Add(x, runIntegratedPOT_ * settings_.muonStopsPerPOT);

	printSubRunSummary(status, reasons);
	clearSubRun();
}

void LumiDQMClient::printSubRunSummary(Status                          status,
                                       const std::vector<std::string>& reasons) const
{
	std::ostringstream out;
	out << "\n===================================================\n"
	    << "  LumiDQM sub-run summary: run " << run() << " sub-run " << subrun() << "\n"
	    << "  Events                  : " << subRunEvents_ << " (with header "
	    << subRunEventsWithHeader_ << ", on spill " << subRunOnSpillEvents_
	    << ", averaged " << subRunAveragedEvents_ << ")\n";
	for(std::size_t quantity = 0; quantity < kNQuantities; ++quantity)
	{
		const auto mean = subRunSums_.mean(quantity);
		out << "  " << std::left << std::setw(32) << leafName(kQuantities[quantity].path)
		    << ": " << (mean ? formatNumber(*mean) : "n/a") << "\n";
	}
	out << "  " << std::setw(32) << "Run integrated reco N(POT)"
	    << ": " << formatNumber(runIntegratedPOT_) << "\n";
	if(settings_.muonStopsPerPOT > 0.)
		out << "  " << std::setw(32) << "Run stopped muons"
		    << ": " << formatNumber(runIntegratedPOT_ * settings_.muonStopsPerPOT)
		    << "\n";
	out << "  STATUS                  : " << statusString(status) << "\n";
	for(const std::string& reason : reasons)
		out << "    " << reason << "\n";
	out << "===================================================\n";
	std::cout << out.str() << std::endl;
}

void LumiDQMClient::clearSubRun()
{
	subRunSums_.clear();
	subRunEvents_           = 0;
	subRunAveragedEvents_   = 0;
	subRunEventsWithHeader_ = 0;
	subRunOnSpillEvents_    = 0;
}

void LumiDQMClient::resetForNewRun()
{
	clearSubRun();
	blockSums_.clear();
	blockEvents_      = 0;
	runEvents_        = 0;
	runIntegratedPOT_ = 0.;
}

// ======================================================================
// LumiDQM: collects the lumi-stream products and publishes the client
// ======================================================================
class LumiDQM : public art::EDAnalyzer
{
  public:
	struct Config
	{
		using Name    = fhicl::Name;
		using Comment = fhicl::Comment;

		fhicl::Atom<int> diagLevel{
		    Name("diagLevel"),
		    Comment("0 = sub-run summary only, 1 = input per fill, 2 = per source"),
		    0};

		// Sub-run status. Below a minimum is FLAG, above a maximum is WARN.
		fhicl::Atom<double> minPOTthreshold{
		    Name("minPOTthreshold"),
		    Comment("FLAG if mean primary reco N(POT) is below this -- beam dropout"),
		    1.e6};
		fhicl::Atom<double> maxPOTthreshold{
		    Name("maxPOTthreshold"),
		    Comment("WARN if mean primary reco N(POT) is above this"),
		    2.e8};
		fhicl::Atom<double> maxEstimatorDiff{
		    Name("maxEstimatorDiff"),
		    Comment("WARN if |mean(tracker - calo disk 1 N(POT))| is above this"),
		    5.e6};
		fhicl::Atom<int> minCaloHits{
		    Name("minCaloHits"),
		    Comment("FLAG if mean N(calo hits) is below this -- dead calorimeter"),
		    10};
		fhicl::Atom<int> maxCaloHits{
		    Name("maxCaloHits"),
		    Comment("WARN if mean N(calo hits) is above this -- noisy calorimeter"),
		    8000};
		fhicl::Atom<int> minTrackerHits{
		    Name("minTrackerHits"),
		    Comment("FLAG if mean N(tracker hits) is below this -- dead tracker"),
		    10};
		fhicl::Atom<int> maxTrackerHits{
		    Name("maxTrackerHits"),
		    Comment("WARN if mean N(tracker hits) is above this -- noisy tracker"),
		    12000};
		fhicl::Atom<bool> onSpillOnly{
		    Name("onSpillOnly"),
		    Comment(
		        "leave events whose header says off spill out of the means, status and "
		        "integrated N(POT); events without a header always count"),
		    false};

		// Trend graphs
		fhicl::Atom<int> nEventsPerBin{
		    Name("nEventsPerBin"), Comment("events per point of the trend/ graphs"), 500};
		fhicl::Atom<int> maxGraphPoints{
		    Name("maxGraphPoints"),
		    Comment("points kept per graph; the oldest is dropped beyond this"),
		    2000};
		fhicl::Atom<double> muonStopsPerPOT{
		    Name("muonStopsPerPOT"),
		    Comment("stopped muons per POT for the muon-stop graph (inconel production "
		            "target); 0 = no graph"),
		    7.e-4};

		// Sending, read by DQMPublisher
		fhicl::Atom<std::string> address{
		    Name("address"), Comment("HistoSender address"), "localhost"};
		fhicl::Atom<int>  port{Name("port"), Comment("HistoSender port"), 6000};
		fhicl::Atom<bool> sendHists{
		    Name("sendHists"), Comment("send to the visualizer"), true};
		fhicl::Atom<double> sendIntervalSec{
		    Name("sendIntervalSec"), Comment("minimum seconds between sends"), 0.5};
		fhicl::OptionalTable<DQMHistSetFhicl> hists{
		    Name("hists"),
		    Comment(
		        "copies and publishing (Offline/DQMHelpers/README.md); omit to publish "
		        "every histogram grouped by directory, with live graphs")};
	};
	using Parameters = art::EDAnalyzer::Table<Config>;

	explicit LumiDQM(const Parameters& config);

  private:
	void beginJob() override;
	void beginRun(const art::Run& run) override;
	void beginSubRun(const art::SubRun& subRun) override;
	void analyze(const art::Event& event) override;
	void endSubRun(const art::SubRun& subRun) override;
	void endJob() override;

	// Fill from the lumi-stream products of an event or a sub-run
	template<class Principal>
	void fillFrom(const Principal& principal, const char* where);

	int               diagLevel_;
	bool              warnedUnknownClusters_{false};
	ots::DQMPublisher publisher_;
	LumiDQMClient     dqm_;
};

namespace
{
// Without a `hists` table: publish everything, one group per directory, with graphs.
DQMHistSet::Config histsConfig(const std::optional<DQMHistSetFhicl>& hists)
{
	if(hists)
		return toConfig(*hists);
	DQMHistSet::Config config;
	config.stampMetadata = false;
	config.liveSeries    = true;
	for(const char* group :
	    {"input", "observables", "recoNPOT", "consistency", "spill", "subrun_summary"})
	{
		DQMHistSet::Rule rule;
		rule.match   = std::string(group) + "/*";
		rule.publish = true;
		rule.group   = group;
		config.rules.push_back(rule);
	}
	return config;
}

LumiDQMClient::Settings settingsFrom(const LumiDQM::Config& config)
{
	LumiDQMClient::Settings settings;
	settings.minPOT              = config.minPOTthreshold();
	settings.maxPOT              = config.maxPOTthreshold();
	settings.maxEstimatorDiff    = config.maxEstimatorDiff();
	settings.minCaloHits         = config.minCaloHits();
	settings.maxCaloHits         = config.maxCaloHits();
	settings.minTrackerHits      = config.minTrackerHits();
	settings.maxTrackerHits      = config.maxTrackerHits();
	settings.eventsPerTrendPoint = std::max(1, config.nEventsPerBin());
	settings.maxGraphPoints      = std::max(1, config.maxGraphPoints());
	settings.onSpillOnly         = config.onSpillOnly();
	settings.muonStopsPerPOT     = config.muonStopsPerPOT();
	return settings;
}

using Sources = std::map<std::string, std::vector<LumiEntry>>;

// Case-insensitive: the sub-run instance is "<app>Proton", the event one "proton".
bool endsWith(const std::string& text, const std::string& suffix)
{
	return text.size() >= suffix.size() &&
	       std::equal(suffix.rbegin(), suffix.rend(), text.rbegin(), [](char a, char b) {
		       return std::tolower(static_cast<unsigned char>(a)) ==
		              std::tolower(static_cast<unsigned char>(b));
	       });
}

// Spread one product over the events of each source. A source is one
// LumiStreamFilter instance (module label, instance name = writing app, process); its
// products are index-aligned, so element i of each lands in the same LumiEntry.
// Products sharing a type are told apart by an instance-name suffix: only handles
// ending in `suffix` are taken, and the suffix is dropped from the source key.
template<class Collection>
void collect(const std::vector<art::Handle<Collection>>& handles,
             const typename Collection::value_type* LumiEntry::* member,
             Sources&                                            sources,
             const std::string&                                  suffix = "")
{
	for(const auto& handle : handles)
	{
		if(!handle.isValid())
			continue;
		const art::Provenance& provenance = *handle.provenance();
		const std::string&     instance   = provenance.productInstanceName();
		if(!endsWith(instance, suffix))
			continue;
		auto& entries = sources[provenance.moduleLabel() + ":" +
		                        instance.substr(0, instance.size() - suffix.size()) +
		                        ":" + provenance.processName()];
		if(entries.size() < handle->size())
			entries.resize(handle->size());
		for(std::size_t i = 0; i < handle->size(); ++i)
			entries[i].*member = &(*handle)[i];
	}
}
}  // namespace

LumiDQM::LumiDQM(const Parameters& config)
    : art::EDAnalyzer{config}
    , diagLevel_(config().diagLevel())
    , publisher_(config.get_PSet(), "lumi")
    , dqm_(histsConfig(config().hists()), settingsFrom(config()))
{
}

void LumiDQM::beginJob()
{
	art::ServiceHandle<art::TFileService> tfs;
	dqm_.Book(tfs->mkdir("LumiDQM"));
	publisher_.add(dqm_);
	// A failed connection disables sending, not the module
	publisher_.connect();
}

void LumiDQM::beginRun(const art::Run& run)
{
	// The DQM art process can outlive a run; a new run must not inherit the last one
	std::cout << "LumiDQM: run " << run.run() << ": resetting histograms and graphs"
	          << std::endl;
	dqm_.ResetForNewRun();
}

void LumiDQM::beginSubRun(const art::SubRun& subRun)
{
	const int run    = static_cast<int>(subRun.run());
	const int subrun = static_cast<int>(subRun.subRun());
	dqm_.BeginSubRun(run, subrun);
}

// Products are in the event only when the LumiStreamFilter sets eventFreq
void LumiDQM::analyze(const art::Event& event)
{
	fillFrom(event, "event");
	if(publisher_.due())
		publisher_.send();
}

// Sub-run products: the usual case, and whatever was left after the last eventFreq write
void LumiDQM::endSubRun(const art::SubRun& subRun)
{
	fillFrom(subRun, "sub-run");
	dqm_.EndSubRun();
	// Most of the data arrives here, so do not wait for the next event to send it
	publisher_.send();
}

void LumiDQM::endJob()
{
	dqm_.EndJob();
	publisher_.send();
	publisher_.logPublished();
	publisher_.disconnect();
	std::cout << "LumiDQM: processed " << dqm_.nEvents() << " lumi-stream events"
	          << std::endl;
}

template<class Principal>
void LumiDQM::fillFrom(const Principal& principal, const char* where)
{
	Sources sources;
	collect(principal.template getMany<IntensityInfosCalo>(), &LumiEntry::calo, sources);
	collect(principal.template getMany<IntensityInfosTrackerHits>(),
	        &LumiEntry::tracker,
	        sources);
	collect(principal.template getMany<EventHeaders>(), &LumiEntry::header, sources);
	const auto clusterHandles = principal.template getMany<IntensityInfosTimeCluster>();
	collect(clusterHandles, &LumiEntry::protonClusters, sources, "proton");
	collect(clusterHandles, &LumiEntry::electronClusters, sources, "electron");
	if(!warnedUnknownClusters_)
		for(const auto& handle : clusterHandles)
		{
			if(!handle.isValid())
				continue;
			const std::string& instance = handle.provenance()->productInstanceName();
			if(!endsWith(instance, "proton") && !endsWith(instance, "electron"))
			{
				std::cout
				    << "LumiDQM: ignoring time-cluster product with instance \""
				    << instance
				    << "\": neither proton nor electron (old single-tag lumi stream?)"
				    << std::endl;
				warnedUnknownClusters_ = true;
			}
		}

	std::vector<LumiEntry> entries;
	for(const auto& [source, sourceEntries] : sources)
	{
		if(diagLevel_ > 1)
			std::cout << "LumiDQM: " << where << " source " << source << ": "
			          << sourceEntries.size() << " events" << std::endl;
		entries.insert(entries.end(), sourceEntries.begin(), sourceEntries.end());
	}
	if(entries.empty())
		return;

	// Each writing app has its own source; put their events back in EWT order so the
	// block trend follows the beam rather than the order of the sources
	const bool allHaveHeaders =
	    std::all_of(entries.begin(), entries.end(), [](const LumiEntry& entry) {
		    return entry.header != nullptr;
	    });
	if(allHaveHeaders)
		std::stable_sort(
		    entries.begin(), entries.end(), [](const LumiEntry& a, const LumiEntry& b) {
			    return a.header->ewt < b.header->ewt;
		    });

	if(diagLevel_ > 0)
		std::cout << "LumiDQM: " << where << " " << principal.id() << ": "
		          << entries.size() << " events from " << sources.size() << " source(s)"
		          << std::endl;
	for(const LumiEntry& entry : entries)
		dqm_.Fill(entry);
}

}  // namespace mu2e

DEFINE_ART_MODULE(mu2e::LumiDQM)
