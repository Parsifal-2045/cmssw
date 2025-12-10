#ifndef RecoMuon_L2MuonSeedCreator_Phase2L2MuonSeedCreator_H
#define RecoMuon_L2MuonSeedCreator_Phase2L2MuonSeedCreator_H

/** \class Phase2L2MuonSeedCreator
 * 
 *  Standalone Muon seeds for Phase-2
 *  This class takes in input the full L1 Tracker Muon collection,
 *  optionally the L1 Standalone Muon collection, and the collections
 *  of (DT/CSC) segments in the muon chambers.
 *  For each L1 Tracker Muon, the stubs used to produce it are 
 *  matched with segments in the muon chambers looking, in order,
 *  at deltaPhi, number of hits, and deltaTheta. All matched segments
 *  are added to the seed, together with the pT information from the
 *  tracker muon itself. Specifically for the barrel region and in 
 *  stations where no stub is found, a simple extrapolation is 
 *  attempted from nearby stations with a match (e.g no stub found in 
 *  station 2, attempt to match segments extrapolating from station
 *  1, 3, and 4 in this order).
 *
 *  L1 Standalone Muons are seeded in the same way, after the L1 Tracker
 *  Muons. An L1 Standalone Muon gives no seed if one of its matched
 *  segments is already matched by an L1 Tracker or Standalone Muon that
 *  gave a seed, so that each muon gives at most one seed. This keeps the
 *  seeding efficient when an L1 Tracker Muon is missing.
 * 
 *  The logic allows a single-step extension to seed displaced muons
 *  (currently not implemented)
 * 
 *  \author Luca Ferragina (INFN BO), 2024
 */

#include "DataFormats/MuonSeed/interface/L2MuonTrajectorySeed.h"
#include "DataFormats/L1TMuonPhase2/interface/SAMuon.h"
#include "DataFormats/L1TMuonPhase2/interface/TrackerMuon.h"

#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/ConsumesCollector.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "FWCore/Utilities/interface/InputTag.h"

#include "DataFormats/L1TMuonPhase2/interface/MuonStub.h"
#include "DataFormats/CSCRecHit/interface/CSCSegment.h"
#include "DataFormats/DTRecHit/interface/DTRecSegment4D.h"
#include "DataFormats/MuonDetId/interface/DTChamberId.h"
#include "DataFormats/MuonDetId/interface/CSCDetId.h"

#include "Geometry/CSCGeometry/interface/CSCGeometry.h"
#include "Geometry/DTGeometry/interface/DTGeometry.h"
#include "Geometry/Records/interface/MuonGeometryRecord.h"

#include "RecoMuon/TransientTrackingRecHit/interface/MuonTransientTrackingRecHit.h"
#include "RecoMuon/MeasurementDet/interface/MuonDetLayerMeasurements.h"
#include "RecoMuon/DetLayers/interface/MuonDetLayerGeometry.h"
#include "RecoMuon/Records/interface/MuonRecoGeometryRecord.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "TrackingTools/KalmanUpdators/interface/Chi2MeasurementEstimator.h"

#include "RecoMuon/TrackingTools/interface/MuonServiceProxy.h"

#include "TrackingTools/TrajectoryState/interface/TrajectoryStateOnSurface.h"

#include <map>
#include <optional>
#include <utility>
#include <vector>

class RecHit;
class Plane;
class GeomDet;
class MagneticField;
class MuonTransientTrackingRecHit;

enum MuonRegion { barrel, overlap, endcap };

class Phase2L2MuonSeedCreator : public edm::stream::EDProducer<> {
public:
  typedef MuonTransientTrackingRecHit::MuonRecHitContainer SegmentContainer;

  // Constructor
  explicit Phase2L2MuonSeedCreator(const edm::ParameterSet& pset);

  // Destructor
  ~Phase2L2MuonSeedCreator() override = default;

  // Operations
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);
  void produce(edm::Event&, const edm::EventSetup&) override;

private:
  // Kinematics of the L1 muon used to build the seed
  struct L1MuonKinematics {
    float pt;
    float eta;
    float phi;
    int charge;
    float theta;
    float sinTheta;
    float cosTheta;
    float sinPhi;
    float cosPhi;
    MuonRegion region;
  };

  // Segments matched to the stubs of one L1 muon: (segment index, quality) for each chamber
  struct StubMatches {
    std::map<DTChamberId, std::pair<int, int>> inBarrel;
    std::map<CSCDetId, std::pair<int, int>> inEndcap;
    bool atLeastOneMatch = false;
    bool bestInDt = false;
  };

  // Use the L1 Standalone Muons in addition to the L1 Tracker Muons
  const bool useL1SAMuons_;

  // Tokens
  const edm::EDGetTokenT<l1t::TrackerMuonCollection> l1TkMuCollToken_;
  const edm::EDGetTokenT<l1t::SAMuonCollection> l1SAMuCollToken_;
  const edm::EDGetTokenT<CSCSegmentCollection> cscSegmentCollToken_;
  const edm::EDGetTokenT<DTRecSegment4DCollection> dtSegmentCollToken_;

  const edm::ESGetToken<CSCGeometry, MuonGeometryRecord> cscGeometryToken_;
  const edm::ESGetToken<DTGeometry, MuonGeometryRecord> dtGeometryToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> magneticFieldToken_;

  // Minimum pT of the L1 muon
  const double minL1pT_;

  // Parameters to match L1 stubs to DT/CSC segments
  const double matchingPhiWindow_;
  const double matchingThetaWindow_;

  // Parameters to extrapolate matches in nearby stations
  const double extrapolationDeltaPhiClose_;
  const double extrapolationDeltaPhiFar_;

  const double maxEtaBarrel_;   // barrel with |eta| < 0.7
  const double maxEtaOverlap_;  // overlap with |eta| < 1.3, endcap after that

  // Handles
  edm::ESHandle<CSCGeometry> cscGeometry_;
  edm::ESHandle<DTGeometry> dtGeometry_;

  std::unique_ptr<MuonServiceProxy> service_;
  std::unique_ptr<MeasurementEstimator> estimator_;

  const std::string propagatorName_;

  // Kinematics and muon region of an L1 Tracker or Standalone Muon
  template <typename L1MuonRef>
  L1MuonKinematics kinematics(const L1MuonRef& l1Mu) const;

  // Match the stubs of an L1 Tracker or Standalone Muon to DT/CSC segments
  template <typename L1MuonRef>
  StubMatches matchStubs(const L1MuonRef& l1Mu,
                         const L1MuonKinematics& kin,
                         const DTRecSegment4DCollection& dtSegments,
                         const CSCSegmentCollection& cscSegments) const;

  // Build the seed from the matched segments, if the propagation to MB2/ME2 succeeds
  template <typename L1MuonRef>
  std::optional<L2MuonTrajectorySeed> makeSeed(const L1MuonRef& l1Mu,
                                               const L1MuonKinematics& kin,
                                               const StubMatches& matches,
                                               const DTRecSegment4DCollection& dtSegments,
                                               const CSCSegmentCollection& cscSegments,
                                               const MagneticField& magneticField) const;

  // In DT station 4 the top and bottom sectors are made of two chambers
  // due to material requirements. Online is not split:
  // Online sector 4 == offline sector 4 or 10, Online sector 10 == offline sector 10 or 14
  const std::vector<DTChamberId> matchingIds(const DTChamberId& stubId) const;

  // Match online-level CSCDetIds with offline
  const std::vector<CSCDetId> matchingIds(const CSCDetId& stubId) const;

  // Logic to match L1 stubs to DT segments
  const std::pair<int, int> matchingStubSegment(const DTChamberId& stubId,
                                                const l1t::MuonStubRef stub,
                                                const DTRecSegment4DCollection& segments,
                                                const float l1TkMuTheta) const;

  // Logic to match L1 stubs to CSC segments
  const std::pair<int, int> matchingStubSegment(const CSCDetId& stubId,
                                                const l1t::MuonStubRef stub,
                                                const CSCSegmentCollection& segments,
                                                const float l1TkMuTheta) const;

  // Logic to extrapolate from nearby stations in the barrel
  const std::pair<int, int> extrapolateToNearbyStation(const int endingStation,
                                                       const std::map<DTChamberId, std::pair<int, int>>& matchesInBarrel,
                                                       const DTRecSegment4DCollection& segments) const;

  const std::pair<int, int> extrapolateMatch(const int bestStartingSegIndex,
                                             const int endingStation,
                                             const DTRecSegment4DCollection& segments) const;
};
#endif
