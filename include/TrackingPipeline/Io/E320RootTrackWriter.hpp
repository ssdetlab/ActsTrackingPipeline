#pragma once

#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackParameters.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstddef>
#include <vector>

#include "TFile.h"
#include "TLorentzVector.h"
#include "TMatrixD.h"
#include "TTree.h"
#include "TVector3.h"
#include "TVectorD.h"
#include "TrackingPipeline/EventData/ClusterMatrix.hpp"
#include "TrackingPipeline/EventData/E320EventMetaData.hpp"
#include "TrackingPipeline/EventData/E320IndexTrack.hpp"
#include "TrackingPipeline/Infrastructure/AlgorithmContext.hpp"
#include "TrackingPipeline/Infrastructure/DataHandle.hpp"
#include "TrackingPipeline/Infrastructure/IWriter.hpp"
#include "TrackingPipeline/Infrastructure/ProcessCode.hpp"
#include "TrackingPipeline/Infrastructure/TypeDefinitions.hpp"
#include "TrackingPipeline/MagneticField/MagneticFieldStore.hpp"

namespace E320 {

/// @brief E320-specific track writer
class E320RootTrackWriter : public IWriter {
 public:
  /// @brief Cluster pixel matrixset shorthand
  using ClusterMatrixSet = std::vector<ClusterMatrix<std::uint16_t>>;

  /// @brief nested configuration struct
  struct Config {
    /// Surface accessor
    Acts::SourceLinkSurfaceAccessor surfaceAccessor;
    /// Input track container
    std::string inputTrackContainer;
    /// Input track index containers
    std::string inputTracks;
    /// Input track container
    std::string inputTrackParametersGuesses;
    /// Input cluster matrices data
    std::string inputClusterMatrices;
    /// Input event meta data
    std::string inputEventMetaData;
    /// Input track-specific mag field configurations
    std::string inputMagneticFieldParameters;
    /// Output tree name
    std::string treeName;
    /// Output file path
    std::string filePath;
    /// Flag to extract the magnetic fields from the
    /// event magnetic field context
    bool mctxMagneticFields;
  };

  E320RootTrackWriter(const E320RootTrackWriter &) = delete;
  E320RootTrackWriter(const E320RootTrackWriter &&) = delete;

  /// @brief constructor
  ///
  /// @param config configuration struct
  /// @param level logging level
  E320RootTrackWriter(const Config &config, Acts::Logging::Level level);

  /// @brief finalize method
  ProcessCode finalize() override;

  /// @brief get writer name
  std::string name() const override { return "RootFittedTrackWriter"; }

  /// @brief write out data to the file
  ///
  /// @param ctx algorithm context of the event
  ///
  /// @return execution process code
  ProcessCode write(const AlgorithmContext &ctx) override;

  /// Readonly access to the config
  const Config &config() const { return m_cfg; }

 private:
  /// Private access to the logging instance
  const Acts::Logger &logger() const { return *m_logger; }

  /// The config class
  Config m_cfg;

  ReadDataHandle<KFFitterTrackContainer> m_inputTrackContainer{
      this, "InputTrackContainer"};

  ReadDataHandle<E320IndexTracks> m_inputTracks{this, "InputTracks"};

  ReadDataHandle<std::vector<Acts::CurvilinearTrackParameters>>
      m_inputTrackParametersGuesses{this, "InputTrackParametersGuesses"};

  ReadDataHandle<ClusterMatrixSet> m_inputClusterMatrices{
      this, "InputClusterMatrices"};

  ReadDataHandle<std::vector<std::shared_ptr<MagneticFieldStore>>>
      m_inputMagneticFieldParameters{this, "InputMagneticFieldParameters"};

  ReadDataHandle<EventMetaData> m_inputEventMetaData{this, "InputMetaData"};

  /// Logging instance
  std::unique_ptr<const Acts::Logger> m_logger;

  /// The output file
  TFile *m_file = nullptr;

  /// The output tree
  TTree *m_tree = nullptr;

 protected:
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

  /// Magnet configuration as seen by track
  double m_quad1Grad = 0;
  double m_quad2Grad = 0;
  double m_quad3Grad = 0;
  double m_xCorrectorStrength = 0;
  double m_dipoleStrength = 0;

  /// Measurement hits in the surface frame
  std::vector<TVector2> m_trackHitsLocal;

  /// Measurement hits in the global frame
  std::vector<TVector3> m_trackHitsGlobal;

  /// Direction measurements in the track frame
  std::vector<TVector3> m_onSurfaceTrackDirection;

  /// Covariances of the track hits
  std::vector<TMatrixD> m_trackHitCovs;

  /// Covariances of the track agnles
  std::vector<TMatrixD> m_trackAngleCovs;

  /// Measurements cluster matrices
  std::vector<TMatrixD> m_trackHitClusterMatrices;

  /// Cluster matrix of the measurements without clusters,
  /// e.g. the extended source links: 1x1 zero matrix
  const TMatrixD m_defaultClusterMatrix{1, 1};

  /// Measurements cluster matrices extents in local X
  std::vector<std::size_t> m_trackHitClusterMatrixLengthsX;

  /// Measurements cluster matrices extents in local Y
  std::vector<std::size_t> m_trackHitClusterMatrixLengthsY;

  /// Measurements cluster matrices pixel count
  std::vector<std::size_t> m_trackHitClusterMatrixSizes;

  /// Measurements cluster matrices shape IDs
  std::vector<std::size_t> m_trackHitClusterMatrixShapeIds;

  /// Measurements cluster matrices pixels
  std::vector<std::vector<std::pair<std::uint16_t, std::uint16_t>>>
      m_trackHitClusterMatrixPixels;

  /// Geometry ids of the track hits
  std::vector<std::size_t> m_geometryIds;

  /// KF predicted track hits in the surface frame
  std::vector<TVector2> m_predictedTrackHitsLocal;
  std::vector<TVector2> m_filteredTrackHitsLocal;
  std::vector<TVector2> m_smoothedTrackHitsLocal;

  std::vector<TVector2> m_leaveOneOutTrackHitsLocal;

  /// KF predicted track hits in the global frame
  std::vector<TVector3> m_predictedTrackHitsGlobal;
  std::vector<TVector3> m_filteredTrackHitsGlobal;
  std::vector<TVector3> m_smoothedTrackHitsGlobal;

  std::vector<TVector3> m_leaveOneOutTrackHitsGlobal;

  /// KF predicted on surface momenta in the track frame
  std::vector<TLorentzVector> m_predictedOnSurfaceMomentum;
  std::vector<TLorentzVector> m_filteredOnSurfaceMomentum;
  std::vector<TLorentzVector> m_smoothedOnSurfaceMomentum;

  /// KF residuals with respect to the measurements
  std::vector<TVector2> m_predictedHitResiduals;
  std::vector<TVector2> m_filteredHitResiduals;
  std::vector<TVector2> m_smoothedHitResiduals;

  std::vector<TVector2> m_predictedAngleResiduals;
  std::vector<TVector2> m_filteredAngleResiduals;
  std::vector<TVector2> m_smoothedAngleResiduals;

  std::vector<TVector2> m_leaveOneOutHitResiduals;
  std::vector<TVector2> m_leaveOneOutAngleResiduals;

  /// KF pulls with respect to the measurements
  std::vector<TVector2> m_predictedHitPulls;
  std::vector<TVector2> m_filteredHitPulls;
  std::vector<TVector2> m_smoothedHitPulls;

  std::vector<TVector2> m_predictedAnglePulls;
  std::vector<TVector2> m_filteredAnglePulls;
  std::vector<TVector2> m_smoothedAnglePulls;

  std::vector<TVector2> m_leaveOneOutHitPulls;
  std::vector<TVector2> m_leaveOneOutAnglePulls;

  /// KF states covariances
  std::vector<TMatrixD> m_predictedTrackStateCovs;
  std::vector<TMatrixD> m_filteredTrackStateCovs;
  std::vector<TMatrixD> m_smoothedTrackStateCovs;
  std::vector<TMatrixD> m_leaveOneOutTrackStateCovs;

  /// Guessed bound track parameters
  TVectorD m_boundTrackParametersGuess;
  TMatrixD m_boundTrackCovGuess;

  /// Geometry ids (extra) of the track reference surfaces
  std::vector<std::size_t> m_referenceSurfaceGeometryIds;

  /// Whether the track reached the reference surfaces
  std::vector<bool> m_referenceSurfaceReached;

  /// KF predicted bound track parameters at the reference surfaces
  std::vector<TVectorD> m_boundTrackParametersEst;
  std::vector<TMatrixD> m_boundTrackCovEst;

  /// Initial guess of the momentum at the IP
  TLorentzVector m_originMomentumGuess;

  /// Initial guess of the vertex at the IP
  TVector3 m_vertexGuess;

  /// KF predicted momentum at the reference surfaces
  std::vector<TLorentzVector> m_originMomentumEst;

  /// KF predicted vertex at the reference surfaces
  std::vector<TVector3> m_vertexEst;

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

  /// Number of KF iterations until the q/p convergence
  std::size_t m_nKFIterations = 0;

  /// Chi2 of the GX2 fit of the parameters estimation
  double m_gx2fChi2 = 0;

  /// Mutex to protect the tree filling
  std::mutex m_mutex;
};

}  // namespace E320
