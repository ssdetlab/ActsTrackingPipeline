#pragma once
#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackParameters.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstddef>
#include <unordered_map>

#include "TChain.h"
#include "TLorentzVector.h"
#include "TMatrixD.h"
#include "TTree.h"
#include "TVector3.h"
#include "TVectorD.h"
#include "TrackingPipeline/EventData/ClusterMatrix.hpp"
#include "TrackingPipeline/EventData/E320EpicsParity.hpp"
#include "TrackingPipeline/EventData/E320EventMetaData.hpp"
#include "TrackingPipeline/EventData/E320IndexSeed.hpp"
#include "TrackingPipeline/EventData/ExtendedSourceLink.hpp"
#include "TrackingPipeline/Infrastructure/AlgorithmContext.hpp"
#include "TrackingPipeline/Infrastructure/DataHandle.hpp"
#include "TrackingPipeline/Infrastructure/IReader.hpp"
#include "TrackingPipeline/Infrastructure/ProcessCode.hpp"
#include "TrackingPipeline/MagneticField/MagneticFieldStore.hpp"

namespace E320 {

/// @brief E320-specific reader of fitted tracks
class E320RootTrackReader : public IReader {
 public:
  /// Exntended sizes shorthands
  static constexpr const std::size_t ExtendedLocalSize =
      ExtendedSourceLink::localSubspaceSize;
  static constexpr const std::size_t ExtendedGlobalSize =
      ExtendedSourceLink::globalSubspaceSize;

  /// @brief Cluster pixel matrixset shorthand
  using ClusterMatrixSet = std::vector<ClusterMatrix<std::uint16_t>>;

  /// @brief Cuts on the tracks read
  struct Constraints {
    /// Flag to require specific EPICS parity
    bool requireEpicsParity;
    /// Required EPICS parity
    EpicsParity requiredEpicsParity;
    /// Range of HT cell intersections counts
    std::size_t minXCount;
    std::size_t maxXCount;
    /// Track predicted chi2 range
    double minPredictedChi2;
    double maxPredictedChi2;
    /// Track filtered chi2 range
    double minFilteredChi2;
    double maxFilteredChi2;
    /// Track smoothed chi2 range
    double minSmoothedChi2;
    double maxSmoothedChi2;
    /// Smoothed residual cuts per chip
    /// [minX, maxX, minY, maxY]
    std::unordered_map<std::size_t, std::tuple<double, double, double, double>>
        smoothedResidualsRanges;
    /// Transverse vertex range
    double minVertexEstLong;
    double maxVertexEstLong;
    double minVertexEstShort;
    double maxVertexEstShort;
    /// Momentum range
    double minAbsMomentumEst;
    double maxAbsMomentumEst;
    /// Maximum size of a pixel cluster
    std::size_t maxClusterSize;
  };

  /// @brief The nested configuration struct
  struct Config {
    /// Output source links
    std::string outputSourceLinks;
    /// Collection with the cluster matrices data
    std::string outputClusterMatrices;
    /// Output seeds
    std::string outputSeedsGuess;
    /// Output track parameters guess
    std::string outputTrackParametersGuess;
    /// Output fitted seeds
    std::string outputSeedsEst;
    /// Output track parameters est
    std::string outputTrackParametersEst;
    /// Output track-specific mag field configurations
    std::string outputMagneticFieldParameters;
    /// Collection with the event meta data
    std::string outputEventMetaData;
    /// The names of the input files
    std::vector<std::string> filePaths;
    /// Name of the input tree
    std::string treeName;
    /// Cuts on the read tracks
    Constraints constraints;
    /// Merge into a single event flag
    bool mergeIntoOneEvent;
    /// Backwards propagation flag
    bool backwards;
  };

  E320RootTrackReader(const E320RootTrackReader&) = delete;
  E320RootTrackReader(const E320RootTrackReader&&) = delete;

  /// @brief Constructor
  ///
  /// @param config configuration struct
  /// @param level logging level
  E320RootTrackReader(const Config& config, Acts::Logging::Level level);

  /// Writer name() method
  std::string name() const override { return "E320RootTrackReader"; }

  /// Return the available events range.
  std::pair<std::size_t, std::size_t> availableEvents() const final;

  /// Write out data to the input stream
  ProcessCode read(const AlgorithmContext& ctx) override;

  /// Readonly access to the config
  const Config& config() const { return m_cfg; }

 private:
  /// Private access to the logging instance
  const Acts::Logger& logger() const { return *m_logger; }

  /// The config class
  Config m_cfg;

  /// WriteDataHandles for the data
  WriteDataHandle<std::vector<Acts::SourceLink>> m_outputSourceLinks{
      this, "OutputSourceLinks"};

  WriteDataHandle<ClusterMatrixSet> m_outputClusterMatrices{
      this, "OutputClusterMatrices"};

  WriteDataHandle<E320IndexSeeds> m_outputSeedsGuess{this, "SeedsGuess"};

  WriteDataHandle<std::vector<Acts::CurvilinearTrackParameters>>
      m_outputTrackParametersGuess{this, "OutputTrackParametersGuess"};

  WriteDataHandle<E320IndexSeeds> m_outputSeedsEst{this, "SeedsEst"};

  WriteDataHandle<std::vector<Acts::CurvilinearTrackParameters>>
      m_outputTrackParametersEst{this, "OutputTrackParametersEst"};

  WriteDataHandle<std::vector<std::shared_ptr<MagneticFieldStore>>>
      m_outputMagneticFieldParameters{this, "OutputMagneticFieldParameters"};

  WriteDataHandle<EventMetaData> m_outputEventMetaData{this, "OutputMetaData"};

  /// Logging instance
  std::unique_ptr<const Acts::Logger> m_logger;

  /// Mutex used to protect multi-threaded reads
  std::mutex m_read_mutex;

  /// Vector of {eventNr, entryMin, entryMax}
  std::vector<std::tuple<std::size_t, std::size_t, std::size_t>> m_eventMap;

  /// The IO handles
  TFile* m_file = nullptr;
  TTree* m_tree = nullptr;
  TChain* m_chainOwner = nullptr;

  /// List of constraint surface IDs
  std::unordered_set<std::size_t> m_constraintSurfacesGeoIds;

 protected:
  /// Quadrupole triplet focuing energy
  double m_quadTripletFocusingEnergy = 0;

  /// Quadrupole triplet object z
  double m_quadTripletObjectZ = 0;

  /// Quadrupole triplet image z
  double m_quadTripletImageZ = 0;

  /// Quadrupole triplet M12 transport matrix element
  double m_quadTripletM12 = 0;

  /// Quadrupole triplet M34 transport matrix element
  double m_quadTripletM34 = 0;

  /// EUDAQ trigger ID
  std::size_t m_eudaqTrgN = 0;

  /// EUDAQ DAQ run number
  std::size_t m_eudaqDAQNumber = 0;

  /// EUDAQ DAQ run start timestamp
  std::size_t m_eudaqRunStartTs = 0;

  /// EUDAQ DAQ run end timestamp
  std::size_t m_eudaqRunEndTs = 0;

  /// Event EPICS parity
  std::size_t m_epicsParity = 0;

  /// Event EPICS PID
  std::size_t m_epicsPulseId = 0;

  /// Event EPICS DAQ number
  std::size_t m_epicsDAQNumber = 0;

  /// Magnet configuration as seen by track
  double m_quad1Grad = 0;
  double m_quad2Grad = 0;
  double m_quad3Grad = 0;
  double m_xCorrectorStrength = 0;
  double m_dipoleStrength = 0;

  /// Measurement hits in the surface frame
  std::vector<TVector2>* m_trackHitsLocal = nullptr;

  /// Measurement hits in the global frame
  std::vector<TVector3>* m_trackHitsGlobal = nullptr;

  /// Direction measurements in the track frame
  std::vector<TVector3>* m_onSurfaceTrackDirection = nullptr;

  /// Covariances of the track hits
  std::vector<TMatrixD>* m_trackHitCovs = nullptr;

  /// Covariances of the track agnles
  std::vector<TMatrixD>* m_trackAngleCovs = nullptr;

  /// Measurements cluster matrices
  std::vector<TMatrixD>* m_trackHitClusterMatrices = nullptr;

  /// Measurements cluster matrices extents in local X
  std::vector<std::size_t>* m_trackHitClusterMatrixLengthsX = nullptr;

  /// Measurements cluster matrices extents in local Y
  std::vector<std::size_t>* m_trackHitClusterMatrixLengthsY = nullptr;

  /// Measurements cluster matrices pixel count
  std::vector<std::size_t>* m_trackHitClusterMatrixSizes = nullptr;

  /// Measurements cluster matrices shape IDs
  std::vector<std::size_t>* m_trackHitClusterMatrixShapeIds = nullptr;

  /// Measurements cluster matrices pixels
  std::vector<std::vector<std::pair<std::uint16_t, std::uint16_t>>>*
      m_trackHitClusterMatrixPixels = nullptr;

  /// Geometry ids of the track hits
  std::vector<std::size_t>* m_geometryIds = nullptr;

  /// KF predicted track hits in the surface frame
  std::vector<TVector2>* m_predictedTrackHitsLocal = nullptr;
  std::vector<TVector2>* m_filteredTrackHitsLocal = nullptr;
  std::vector<TVector2>* m_smoothedTrackHitsLocal = nullptr;

  std::vector<TVector2>* m_leaveOneOutTrackHitsLocal = nullptr;

  /// KF predicted track hits in the global frame
  std::vector<TVector3>* m_predictedTrackHitsGlobal = nullptr;
  std::vector<TVector3>* m_filteredTrackHitsGlobal = nullptr;
  std::vector<TVector3>* m_smoothedTrackHitsGlobal = nullptr;

  std::vector<TVector3>* m_leaveOneOutTrackHitsGlobal = nullptr;

  /// KF predicted on surface momenta in the track frame
  std::vector<TLorentzVector>* m_predictedOnSurfaceMomentum = nullptr;
  std::vector<TLorentzVector>* m_filteredOnSurfaceMomentum = nullptr;
  std::vector<TLorentzVector>* m_smoothedOnSurfaceMomentum = nullptr;

  /// KF residuals with respect to the measurements
  std::vector<TVector2>* m_predictedHitResiduals = nullptr;
  std::vector<TVector2>* m_filteredHitResiduals = nullptr;
  std::vector<TVector2>* m_smoothedHitResiduals = nullptr;

  std::vector<TVector2>* m_predictedAngleResiduals = nullptr;
  std::vector<TVector2>* m_filteredAngleResiduals = nullptr;
  std::vector<TVector2>* m_smoothedAngleResiduals = nullptr;

  std::vector<TVector2>* m_leaveOneOutHitResiduals = nullptr;
  std::vector<TVector2>* m_leaveOneOutAngleResiduals = nullptr;

  /// KF pulls with respect to the measurements
  std::vector<TVector2>* m_predictedHitPulls = nullptr;
  std::vector<TVector2>* m_filteredHitPulls = nullptr;
  std::vector<TVector2>* m_smoothedHitPulls = nullptr;

  std::vector<TVector2>* m_predictedAnglePulls = nullptr;
  std::vector<TVector2>* m_filteredAnglePulls = nullptr;
  std::vector<TVector2>* m_smoothedAnglePulls = nullptr;

  std::vector<TVector2>* m_leaveOneOutHitPulls = nullptr;
  std::vector<TVector2>* m_leaveOneOutAnglePulls = nullptr;

  /// KF states covariances
  std::vector<TMatrixD>* m_predictedTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_filteredTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_smoothedTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_leaveOneOutTrackStateCovs = nullptr;

  /// Guessed bound track parameters
  TVectorD* m_boundTrackParametersGuess = nullptr;
  TMatrixD* m_boundTrackCovGuess = nullptr;

  /// Geometry ids (extra) of the track reference surfaces
  std::vector<std::size_t>* m_referenceSurfaceGeometryIds = nullptr;

  /// Whether the track reached the reference surfaces
  std::vector<bool>* m_referenceSurfaceReached = nullptr;

  /// KF predicted bound track parameters at the reference surfaces
  std::vector<TVectorD>* m_boundTrackParametersEst = nullptr;
  std::vector<TMatrixD>* m_boundTrackCovEst = nullptr;

  /// Initial guess of the momentum at the IP
  TLorentzVector* m_originMomentumGuess = nullptr;

  /// Initial guess of the vertex at the IP
  TVector3* m_vertexGuess = nullptr;

  /// KF predicted momentum at the reference surfaces
  std::vector<TLorentzVector>* m_originMomentumEst = nullptr;

  /// KF predicted vertex at the reference surfaces
  std::vector<TVector3>* m_vertexEst = nullptr;

  /// Chi2 of the track
  /// with respect ot the
  /// measurement
  double m_chi2Predicted = 0;
  double m_chi2Filtered = 0;
  double m_chi2Smoothed = 0;

  /// Number of degrees of freedom
  /// of the track
  std::size_t m_ndf = 0;

  /// Track ID
  std::size_t m_trackId = 0;

  /// Event ID
  std::size_t m_eventId = 0;

  /// PDG ID
  int m_pdgId = 0;

  /// Charge
  int m_charge = 0;

  /// HT cell intersections count
  std::size_t m_xCount = 0;

  /// Mutex to protect the tree filling
  std::mutex m_mutex;
};

}  // namespace E320
