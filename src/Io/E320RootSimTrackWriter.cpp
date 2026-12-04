#include "TrackingPipeline/Io/E320RootSimTrackWriter.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/TrackParametrization.hpp"
#include "Acts/EventData/TransformationHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <ranges>

#include "TrackingPipeline/EventData/ExtendedSourceLink.hpp"
#include "TrackingPipeline/EventData/SimpleSourceLink.hpp"
#include "TrackingPipeline/Geometry/E320GeometryOptions.hpp"
#include "TrackingPipeline/MagneticField/ConstantMagField.hpp"
#include "TrackingPipeline/MagneticField/E320MagneticFieldStore.hpp"
#include "TrackingPipeline/MagneticField/IdealQuadrupoleMagField.hpp"

E320::E320RootSimTrackWriter::E320RootSimTrackWriter(const Config& config,
                                                     Acts::Logging::Level level)
    : m_cfg(config), m_logger(Acts::getDefaultLogger(name(), level)) {
  if (m_cfg.filePath.empty()) {
    throw std::invalid_argument("Missing filename");
  }
  if (m_cfg.treeName.empty()) {
    throw std::invalid_argument("Missing tree name");
  }

  m_file = new TFile(m_cfg.filePath.c_str(), "RECREATE");
  m_tree = new TTree(m_cfg.treeName.c_str(), m_cfg.treeName.c_str());

  //------------------------------------------------------------------
  // Track tree branches
  int bufSize = 32000;
  int splitLvl = 0;

  // Quadrupole triplet focuing energy
  m_tree->Branch("quadTripletFocusingEnergy", &m_quadTripletFocusingEnergy,
                 bufSize, splitLvl);

  // Quadrupole triplet object z
  m_tree->Branch("quadTripletObjectZ", &m_quadTripletObjectZ, bufSize,
                 splitLvl);

  // Quadrupole triplet image z
  m_tree->Branch("quadTripletImageZ", &m_quadTripletImageZ, bufSize, splitLvl);

  // Quadrupole triplet M12 transport matrix element
  m_tree->Branch("quadTripletM12", &m_quadTripletM12, bufSize, splitLvl);

  // Quadrupole triplet M34 transport matrix element
  m_tree->Branch("quadTripletM34", &m_quadTripletM34, bufSize, splitLvl);

  // Magnet configuration as seen by track
  m_tree->Branch("quad1Grad", &m_quad1Grad, bufSize, splitLvl);
  m_tree->Branch("quad2Grad", &m_quad2Grad, bufSize, splitLvl);
  m_tree->Branch("quad3Grad", &m_quad3Grad, bufSize, splitLvl);
  m_tree->Branch("xCorrectorStrength", &m_xCorrectorStrength, bufSize,
                 splitLvl);
  m_tree->Branch("dipoleStrength", &m_dipoleStrength, bufSize, splitLvl);

  // True track hits in the surface frame
  m_tree->Branch("trueTrackHitsLocal", &m_trueTrackHitsLocal, bufSize,
                 splitLvl);

  // True track hits in the global frame
  m_tree->Branch("trueTrackHitsGlobal", &m_trueTrackHitsGlobal, bufSize,
                 splitLvl);

  // True track momentum on the surface in the track frame
  m_tree->Branch("onSurfaceMomentumTruth", &m_onSurfaceMomentumTruth, bufSize,
                 splitLvl);

  // Signal/background flag of the track's clusters
  m_tree->Branch("isSignal", &m_isSignal, bufSize, splitLvl);

  // Measurement hits in the surface frame
  m_tree->Branch("trackHitsLocal", &m_trackHitsLocal, bufSize, splitLvl);

  // Measurement hits in the global frame
  m_tree->Branch("trackHitsGlobal", &m_trackHitsGlobal, bufSize, splitLvl);

  // Direction measurements in the track frame
  m_tree->Branch("onSurfaceTrackDirection", &m_onSurfaceTrackDirection, bufSize,
                 splitLvl);

  // Covariances of the track hits
  m_tree->Branch("trackHitCovs", &m_trackHitCovs, bufSize, splitLvl);

  // Covariances of the track agnles
  m_tree->Branch("trackAngleCovs", &m_trackAngleCovs, bufSize, splitLvl);

  // Geometry ids of the track hits
  m_tree->Branch("geometryIds", &m_geometryIds, bufSize, splitLvl);

  // KF predicted track hits in the surface frame
  m_tree->Branch("predictedTrackHitsLocal", &m_predictedTrackHitsLocal, bufSize,
                 splitLvl);
  m_tree->Branch("filteredTrackHitsLocal", &m_filteredTrackHitsLocal, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedTrackHitsLocal", &m_smoothedTrackHitsLocal, bufSize,
                 splitLvl);

  m_tree->Branch("leaveOneOutTrackHitsLocal", &m_leaveOneOutTrackHitsLocal,
                 bufSize, splitLvl);

  // KF predicted track hits in the global frame
  m_tree->Branch("predictedTrackHitsGlobal", &m_predictedTrackHitsGlobal,
                 bufSize, splitLvl);
  m_tree->Branch("filteredTrackHitsGlobal", &m_filteredTrackHitsGlobal, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedTrackHitsGlobal", &m_smoothedTrackHitsGlobal, bufSize,
                 splitLvl);

  m_tree->Branch("leaveOneOutTrackHitsGlobal", &m_leaveOneOutTrackHitsGlobal,
                 bufSize, splitLvl);

  // KF predicted on surface momenta in the track frame
  m_tree->Branch("predictedOnSurfaceMomentum", &m_predictedOnSurfaceMomentum,
                 bufSize, splitLvl);
  m_tree->Branch("filteredOnSurfaceMomentum", &m_filteredOnSurfaceMomentum,
                 bufSize, splitLvl);
  m_tree->Branch("smoothedOnSurfaceMomentum", &m_smoothedOnSurfaceMomentum,
                 bufSize, splitLvl);

  // KF residuals with respect to the true hits
  m_tree->Branch("truePredictedHitResiduals", &m_truePredictedHitResiduals,
                 bufSize, splitLvl);
  m_tree->Branch("trueFilteredHitResiduals", &m_trueFilteredHitResiduals,
                 bufSize, splitLvl);
  m_tree->Branch("trueSmoothedHitResiduals", &m_trueSmoothedHitResiduals,
                 bufSize, splitLvl);

  m_tree->Branch("truePredictedAngleResiduals", &m_truePredictedAngleResiduals,
                 bufSize, splitLvl);
  m_tree->Branch("trueFilteredAngleResiduals", &m_trueFilteredAngleResiduals,
                 bufSize, splitLvl);
  m_tree->Branch("trueSmoothedAngleResiduals", &m_trueSmoothedAngleResiduals,
                 bufSize, splitLvl);

  m_tree->Branch("trueLeaveOneOutHitResiduals", &m_trueLeaveOneOutHitResiduals,
                 bufSize, splitLvl);
  m_tree->Branch("trueLeaveOneOutAngleResiduals",
                 &m_trueLeaveOneOutAngleResiduals, bufSize, splitLvl);

  // KF residuals with respect to the measurements
  m_tree->Branch("predictedHitResiduals", &m_predictedHitResiduals, bufSize,
                 splitLvl);
  m_tree->Branch("filteredHitResiduals", &m_filteredHitResiduals, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedHitResiduals", &m_smoothedHitResiduals, bufSize,
                 splitLvl);

  m_tree->Branch("predictedAngleResiduals", &m_predictedAngleResiduals, bufSize,
                 splitLvl);
  m_tree->Branch("filteredAngleResiduals", &m_filteredAngleResiduals, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedAngleResiduals", &m_smoothedAngleResiduals, bufSize,
                 splitLvl);

  m_tree->Branch("leaveOneOutHitResiduals", &m_leaveOneOutHitResiduals, bufSize,
                 splitLvl);
  m_tree->Branch("leaveOneOutAngleResiduals", &m_leaveOneOutAngleResiduals,
                 bufSize, splitLvl);

  // KF pulls with respect to the true hits
  m_tree->Branch("truePredictedHitPulls", &m_truePredictedHitPulls, bufSize,
                 splitLvl);
  m_tree->Branch("trueFilteredHitPulls", &m_trueFilteredHitPulls, bufSize,
                 splitLvl);
  m_tree->Branch("trueSmoothedHitPulls", &m_trueSmoothedHitPulls, bufSize,
                 splitLvl);

  m_tree->Branch("truePredictedAnglePulls", &m_truePredictedAnglePulls, bufSize,
                 splitLvl);
  m_tree->Branch("trueFilteredAnglePulls", &m_trueFilteredAnglePulls, bufSize,
                 splitLvl);
  m_tree->Branch("trueSmoothedAnglePulls", &m_trueSmoothedAnglePulls, bufSize,
                 splitLvl);

  m_tree->Branch("trueLeaveOneOutHitPulls", &m_trueLeaveOneOutHitPulls, bufSize,
                 splitLvl);
  m_tree->Branch("trueLeaveOneOutAnglePulls", &m_trueLeaveOneOutAnglePulls,
                 bufSize, splitLvl);

  // KF pulls with respect to the measurements
  m_tree->Branch("predictedHitPulls", &m_predictedHitPulls, bufSize, splitLvl);
  m_tree->Branch("filteredHitPulls", &m_filteredHitPulls, bufSize, splitLvl);
  m_tree->Branch("smoothedHitPulls", &m_smoothedHitPulls, bufSize, splitLvl);

  m_tree->Branch("predictedAnglePulls", &m_predictedAnglePulls, bufSize,
                 splitLvl);
  m_tree->Branch("filteredAnglePulls", &m_filteredAnglePulls, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedAnglePulls", &m_smoothedAnglePulls, bufSize,
                 splitLvl);

  m_tree->Branch("leaveOneOutHitPulls", &m_leaveOneOutHitPulls, bufSize,
                 splitLvl);
  m_tree->Branch("leaveOneOutAnglePulls", &m_leaveOneOutAnglePulls, bufSize,
                 splitLvl);

  // KF states covariances
  m_tree->Branch("predictedTrackStateCovs", &m_predictedTrackStateCovs, bufSize,
                 splitLvl);
  m_tree->Branch("filteredTrackStateCovs", &m_filteredTrackStateCovs, bufSize,
                 splitLvl);
  m_tree->Branch("smoothedTrackStateCovs", &m_smoothedTrackStateCovs, bufSize,
                 splitLvl);
  m_tree->Branch("leaveOneOutTrackStateCovs", &m_leaveOneOutTrackStateCovs,
                 bufSize, splitLvl);

  // Guessed bound track parameters
  m_tree->Branch("boundTrackParametersGuess", &m_boundTrackParametersGuess,
                 bufSize, splitLvl);
  m_tree->Branch("boundTrackCovGuess", &m_boundTrackCovGuess, bufSize,
                 splitLvl);

  // Geometry ids (extra) of the track reference surfaces
  m_tree->Branch("referenceSurfaceGeometryIds", &m_referenceSurfaceGeometryIds,
                 bufSize, splitLvl);

  // Whether the track reached the reference surfaces
  m_tree->Branch("referenceSurfaceReached", &m_referenceSurfaceReached,
                 bufSize, splitLvl);

  // KF predicted bound track parameters at the reference surfaces
  m_tree->Branch("boundTrackParametersEst", &m_boundTrackParametersEst, bufSize,
                 splitLvl);
  m_tree->Branch("boundTrackCovEst", &m_boundTrackCovEst, bufSize, splitLvl);

  // True bound track parameters
  m_tree->Branch("boundTrackParametersTruth", &m_boundTrackParametersTruth,
                 bufSize, splitLvl);
  m_tree->Branch("boundTrackCovTruth", &m_boundTrackCovTruth, bufSize,
                 splitLvl);

  // Initial guess of the momentum at the origin
  m_tree->Branch("originMomentumGuess", &m_originMomentumGuess, bufSize,
                 splitLvl);

  // Initial guess of the vertex at the origin
  m_tree->Branch("vertexGuess", &m_vertexGuess, bufSize, splitLvl);

  // KF predicted momentum at the reference surfaces
  m_tree->Branch("originMomentumEst", &m_originMomentumEst, bufSize, splitLvl);

  // KF predicted vertex at the reference surfaces
  m_tree->Branch("vertexEst", &m_vertexEst, bufSize, splitLvl);

  // True momentum at the origin
  m_tree->Branch("originMomentumTruth", &m_originMomentumTruth, bufSize,
                 splitLvl);

  // True vertex at the origin
  m_tree->Branch("vertexTruth", &m_vertexTruth, bufSize, splitLvl);

  // Chi2 of the track with respect ot the measurement
  m_tree->Branch("chi2Predicted", &m_chi2Predicted, bufSize, splitLvl);
  m_tree->Branch("chi2Filtered", &m_chi2Filtered, bufSize, splitLvl);
  m_tree->Branch("chi2Smoothed", &m_chi2Smoothed, bufSize, splitLvl);

  // Number of degrees of freedom of the track
  m_tree->Branch("ndf", &m_ndf, bufSize, splitLvl);

  // Track IDs of track states' sim clusters
  m_tree->Branch("stateTrackId", &m_stateTrackId, bufSize, splitLvl);
  m_tree->Branch("stateParentTrackId", &m_stateParentTrackId, bufSize,
                 splitLvl);
  m_tree->Branch("stateRunId", &m_stateRunId, bufSize, splitLvl);

  // Track IDs of the track selected as the majority among the clusters' track
  // IDs
  m_tree->Branch("trackId", &m_trackId, bufSize, splitLvl);
  m_tree->Branch("parentTrackId", &m_parentTrackId, bufSize, splitLvl);
  m_tree->Branch("runId", &m_runId, bufSize, splitLvl);

  // Event ID
  m_tree->Branch("eventId", &m_eventId, bufSize, splitLvl);

  // True number of clusters in the track
  m_tree->Branch("trueTrackSize", &m_trueTrackSize, bufSize, splitLvl);

  // Number of captured clusters in the track
  m_tree->Branch("capturedTrackSize", &m_capturedTrackSize, bufSize, splitLvl);

  // PDG ID
  m_tree->Branch("pdgId", &m_pdgId, bufSize, splitLvl);

  // Charge
  m_tree->Branch("charge", &m_charge, bufSize, splitLvl);

  // HT cell intersections count
  m_tree->Branch("xCount", &m_xCount, bufSize, splitLvl);

  // Number of KF iterations until the q/p convergence
  m_tree->Branch("nKFIterations", &m_nKFIterations, bufSize, splitLvl);

  // Chi2 of the GX2 fit of the parameters estimation
  m_tree->Branch("gx2fChi2", &m_gx2fChi2, bufSize, splitLvl);

  //------------------------------------------------------------------
  // Initialize the data handles
  m_inputTrackContainer.initialize(m_cfg.inputTrackContainer);
  m_inputTracks.initialize(m_cfg.inputTracks);
  m_inputTrackParametersGuesses.initialize(m_cfg.inputTrackParametersGuesses);
  m_inputSimClusters.initialize(m_cfg.inputSimClusters);

  // Initialize if magnetic fields are to be supplied as data
  if (!m_cfg.mctxMagneticFields) {
    m_inputMagneticFieldParameters.initialize(
        m_cfg.inputMagneticFieldParameters);
  }
}

ProcessCode E320::E320RootSimTrackWriter::finalize() {
  if (m_file != nullptr) {
    m_file->Write();
    m_file->Close();
  }
  return ProcessCode::SUCCESS;
}

ProcessCode E320::E320RootSimTrackWriter::write(const AlgorithmContext& ctx) {
  const auto& inputTrackContainer = m_inputTrackContainer(ctx);
  const auto& inputTracks = m_inputTracks(ctx);
  const auto& inputTrackParametersGuesses = m_inputTrackParametersGuesses(ctx);
  const auto& inputTruthClusters = m_inputSimClusters(ctx);

  // Initialize if magnetic fields are to be supplied as data
  std::vector<std::shared_ptr<MagneticFieldStore>> dummyMagFieldContainer = {};
  const std::vector<std::shared_ptr<MagneticFieldStore>>&
      inputMagFieldParameters =
          m_cfg.mctxMagneticFields ? dummyMagFieldContainer
                                   : m_inputMagneticFieldParameters(ctx);

  ACTS_DEBUG("Received " << inputTrackContainer.size() << " input tracks");
  ACTS_DEBUG("Received " << inputTracks.size() << " input track indices");
  ACTS_DEBUG("Received " << inputTrackParametersGuesses.size()
                         << " input track parameters guesses");

  std::lock_guard<std::mutex> lock(m_mutex);

  // Collect true track statistics
  auto trueTrackIds =
      inputTruthClusters |
      std::views::filter([](const auto& cl) { return cl.isSignal; }) |
      std::views::transform([](const auto& cl) { return cl.truthHits; }) |
      std::views::join | std::views::transform([](const auto& hit) -> TrackID {
        return {hit.trackId, hit.parentTrackId, hit.runId};
      });

  // Event meta data
  m_eventId = ctx.eventNumber;

  // Magnets info
  const auto& mctx = ctx.magFieldContext;
  const auto& goInst = *E320::GeometryOptions::instance();

  // Default values for the magnets event-level data
  m_quadTripletFocusingEnergy = goInst.quadTripletFocusingEnergy / 1_GeV;
  m_quadTripletObjectZ = goInst.quadTripletObjectZ / 1_mm;
  m_quadTripletImageZ = goInst.quadTripletImageZ / 1_mm;
  m_quadTripletM12 = goInst.quadTripletM12;
  m_quadTripletM34 = goInst.quadTripletM34;

  // Quad gradients T/m
  m_quad1Grad = goInst.quad1Gradient * 1_m / 1_T;
  m_quad2Grad = goInst.quad2Gradient * 1_m / 1_T;
  m_quad3Grad = goInst.quad3Gradient * 1_m / 1_T;

  // XCOR strength T
  m_xCorrectorStrength = goInst.xCorrectorFieldStrength / 1_T;

  // Dipole strength T
  m_dipoleStrength = goInst.dipoleFieldStrength / 1_T;

  if (m_cfg.mctxMagneticFields && mctx.hasValue()) {
    const auto& store = std::dynamic_pointer_cast<E320MagneticFieldStore>(
        mctx.get<std::shared_ptr<MagneticFieldStore>&>());

    m_quadTripletFocusingEnergy = store->quadTripletFocusingEnergy;
    m_quadTripletObjectZ = store->quadTripletObjectZ;
    m_quadTripletImageZ = store->quadTripletImageZ;
    m_quadTripletM12 = store->quadTripletM12;
    m_quadTripletM34 = store->quadTripletM34;

    if (store->store.contains(goInst.quad1Id)) {
      m_quad1Grad = store->store.at(goInst.quad1Id)
                        .as<IdealQuadrupoleMagField::Cache>()
                        .m_gradient *
                    1_m / 1_T;
    }
    if (store->store.contains(goInst.quad2Id)) {
      m_quad2Grad = store->store.at(goInst.quad2Id)
                        .as<IdealQuadrupoleMagField::Cache>()
                        .m_gradient *
                    1_m / 1_T;
    }
    if (store->store.contains(goInst.quad3Id)) {
      m_quad3Grad = store->store.at(goInst.quad3Id)
                        .as<IdealQuadrupoleMagField::Cache>()
                        .m_gradient *
                    1_m / 1_T;
    }
    if (store->store.contains(goInst.xCorrectorId)) {
      m_xCorrectorStrength = store->store.at(goInst.xCorrectorId)
                                 .as<ConstantMagField::Cache>()
                                 .m_field(goInst.xCorrectorDirIdx) /
                             1_T;
    }
    if (store->store.contains(goInst.dipoleId)) {
      m_dipoleStrength = store->store.at(goInst.dipoleId)
                             .as<ConstantMagField::Cache>()
                             .m_field(goInst.dipoleDirIdx) /
                         1_T;
    }
  }

  // Iterate over the fitted tracks
  for (std::size_t idx = 0; idx < inputTracks.size(); idx++) {
    // Get track indices
    const auto& trackIndices = inputTracks.at(idx);

    if (!m_cfg.mctxMagneticFields) {
      const auto& store = std::dynamic_pointer_cast<E320MagneticFieldStore>(
          inputMagFieldParameters.at(
              trackIndices.magneticFieldParametersIndex));

      m_quadTripletFocusingEnergy = store->quadTripletFocusingEnergy;
      m_quadTripletObjectZ = store->quadTripletObjectZ;
      m_quadTripletImageZ = store->quadTripletImageZ;
      m_quadTripletM12 = store->quadTripletM12;
      m_quadTripletM34 = store->quadTripletM34;

      if (store->store.contains(goInst.quad1Id)) {
        m_quad1Grad = store->store.at(goInst.quad1Id)
                          .as<IdealQuadrupoleMagField::Cache>()
                          .m_gradient *
                      1_m / 1_T;
      }
      if (store->store.contains(goInst.quad2Id)) {
        m_quad2Grad = store->store.at(goInst.quad2Id)
                          .as<IdealQuadrupoleMagField::Cache>()
                          .m_gradient *
                      1_m / 1_T;
      }
      if (store->store.contains(goInst.quad3Id)) {
        m_quad3Grad = store->store.at(goInst.quad3Id)
                          .as<IdealQuadrupoleMagField::Cache>()
                          .m_gradient *
                      1_m / 1_T;
      }
      if (store->store.contains(goInst.xCorrectorId)) {
        m_xCorrectorStrength = store->store.at(goInst.xCorrectorId)
                                   .as<ConstantMagField::Cache>()
                                   .m_field(goInst.xCorrectorDirIdx) /
                               1_T;
      }
      if (store->store.contains(goInst.dipoleId)) {
        m_dipoleStrength = store->store.at(goInst.dipoleId)
                               .as<ConstantMagField::Cache>()
                               .m_field(goInst.dipoleDirIdx) /
                           1_T;
      }
    }

    // Get the track object and the track id
    const auto& track = inputTrackContainer.getTrack(trackIndices.trackIndex);

    // Skip the tracks without reference surfaces
    if (track.nReferenceSurfaces() == 0) {
      ACTS_DEBUG("Track " << trackIndices.trackId
                          << " has no reference surfaces. Skip");
      continue;
    }

    std::size_t nStates = track.nTrackStates();

    // HT cell intersections count
    m_xCount = trackIndices.xCount;

    // Number of KF iterations until the q/p convergence
    m_nKFIterations = trackIndices.nKFIterations;

    // Chi2 of the GX2 fit of the parameters estimation
    m_gx2fChi2 = trackIndices.gx2fChi2;

    // True track hits in the surface frame
    m_trueTrackHitsLocal.clear();
    m_trueTrackHitsLocal.reserve(nStates);

    // True track hits in the global frame
    m_trueTrackHitsGlobal.clear();
    m_trueTrackHitsGlobal.reserve(nStates);

    // True track momentum on the surface in the track frame
    m_onSurfaceMomentumTruth.clear();
    m_onSurfaceMomentumTruth.reserve(nStates);

    // Signal/background flag of the track's clusters
    m_isSignal.clear();
    m_isSignal.reserve(nStates);

    // Measurement hits in the surface frame
    m_trackHitsLocal.clear();
    m_trackHitsLocal.reserve(nStates);

    // Measurement hits in the global frame
    m_trackHitsGlobal.clear();
    m_trackHitsGlobal.reserve(nStates);

    // Direction measurements in the track frame
    m_onSurfaceTrackDirection.clear();
    m_onSurfaceTrackDirection.reserve(nStates);

    // Covariances of the track hits
    m_trackHitCovs.clear();
    m_trackHitCovs.reserve(nStates);

    // Covariances of the track agnles
    m_trackAngleCovs.clear();
    m_trackAngleCovs.reserve(nStates);

    // Geometry ids of the track hits
    m_geometryIds.clear();
    m_geometryIds.reserve(nStates);

    // KF predicted track hits in the surface frame
    m_predictedTrackHitsLocal.clear();
    m_predictedTrackHitsLocal.reserve(nStates);

    m_filteredTrackHitsLocal.clear();
    m_filteredTrackHitsLocal.reserve(nStates);

    m_smoothedTrackHitsLocal.clear();
    m_smoothedTrackHitsLocal.reserve(nStates);

    m_leaveOneOutTrackHitsLocal.clear();
    m_leaveOneOutTrackHitsLocal.reserve(nStates);

    // KF predicted track hits in the global frame
    m_predictedTrackHitsGlobal.clear();
    m_predictedTrackHitsGlobal.reserve(nStates);

    m_filteredTrackHitsGlobal.clear();
    m_filteredTrackHitsGlobal.reserve(nStates);

    m_smoothedTrackHitsGlobal.clear();
    m_smoothedTrackHitsGlobal.reserve(nStates);

    m_leaveOneOutTrackHitsGlobal.clear();
    m_leaveOneOutTrackHitsGlobal.reserve(nStates);

    // KF predicted on surface momenta in the track frame
    m_predictedOnSurfaceMomentum.clear();
    m_predictedOnSurfaceMomentum.reserve(nStates);

    m_filteredOnSurfaceMomentum.clear();
    m_filteredOnSurfaceMomentum.reserve(nStates);

    m_smoothedOnSurfaceMomentum.clear();
    m_smoothedOnSurfaceMomentum.reserve(nStates);

    // KF residuals with respect to the true hits
    m_truePredictedHitResiduals.clear();
    m_truePredictedHitResiduals.reserve(nStates);

    m_trueFilteredHitResiduals.clear();
    m_trueFilteredHitResiduals.reserve(nStates);

    m_trueSmoothedHitResiduals.clear();
    m_trueSmoothedHitResiduals.reserve(nStates);

    m_truePredictedAngleResiduals.clear();
    m_truePredictedAngleResiduals.reserve(nStates);

    m_trueFilteredAngleResiduals.clear();
    m_trueFilteredAngleResiduals.reserve(nStates);

    m_trueSmoothedAngleResiduals.clear();
    m_trueSmoothedAngleResiduals.reserve(nStates);

    m_trueLeaveOneOutHitResiduals.clear();
    m_trueLeaveOneOutHitResiduals.reserve(nStates);

    m_trueLeaveOneOutAngleResiduals.clear();
    m_trueLeaveOneOutAngleResiduals.reserve(nStates);

    // KF residuals with respect to the measurements
    m_predictedHitResiduals.clear();
    m_predictedHitResiduals.reserve(nStates);

    m_filteredHitResiduals.clear();
    m_filteredHitResiduals.reserve(nStates);

    m_smoothedHitResiduals.clear();
    m_smoothedHitResiduals.reserve(nStates);

    m_predictedAngleResiduals.clear();
    m_predictedAngleResiduals.reserve(nStates);

    m_filteredAngleResiduals.clear();
    m_filteredAngleResiduals.reserve(nStates);

    m_smoothedAngleResiduals.clear();
    m_smoothedAngleResiduals.reserve(nStates);

    m_leaveOneOutHitResiduals.clear();
    m_leaveOneOutHitResiduals.reserve(nStates);

    m_leaveOneOutAngleResiduals.clear();
    m_leaveOneOutAngleResiduals.reserve(nStates);

    // KF pulls with respect to the true hits
    m_truePredictedHitPulls.clear();
    m_truePredictedHitPulls.reserve(nStates);

    m_trueFilteredHitPulls.clear();
    m_trueFilteredHitPulls.reserve(nStates);

    m_trueSmoothedHitPulls.clear();
    m_trueSmoothedHitPulls.reserve(nStates);

    m_truePredictedAnglePulls.clear();
    m_truePredictedAnglePulls.reserve(nStates);

    m_trueFilteredAnglePulls.clear();
    m_trueFilteredAnglePulls.reserve(nStates);

    m_trueSmoothedAnglePulls.clear();
    m_trueSmoothedAnglePulls.reserve(nStates);

    m_trueLeaveOneOutHitPulls.clear();
    m_trueLeaveOneOutHitPulls.reserve(nStates);

    m_trueLeaveOneOutAnglePulls.clear();
    m_trueLeaveOneOutAnglePulls.reserve(nStates);

    // KF pulls with respect to the measurements
    m_predictedHitPulls.clear();
    m_predictedHitPulls.reserve(nStates);

    m_filteredHitPulls.clear();
    m_filteredHitPulls.reserve(nStates);

    m_smoothedHitPulls.clear();
    m_smoothedHitPulls.reserve(nStates);

    m_predictedAnglePulls.clear();
    m_predictedAnglePulls.reserve(nStates);

    m_filteredAnglePulls.clear();
    m_filteredAnglePulls.reserve(nStates);

    m_smoothedAnglePulls.clear();
    m_smoothedAnglePulls.reserve(nStates);

    m_leaveOneOutHitPulls.clear();
    m_leaveOneOutHitPulls.reserve(nStates);

    m_leaveOneOutAnglePulls.clear();
    m_leaveOneOutAnglePulls.reserve(nStates);

    // KF states covariances
    m_predictedTrackStateCovs.clear();
    m_predictedTrackStateCovs.reserve(nStates);

    m_filteredTrackStateCovs.clear();
    m_filteredTrackStateCovs.reserve(nStates);

    m_smoothedTrackStateCovs.clear();
    m_smoothedTrackStateCovs.reserve(nStates);

    m_leaveOneOutTrackStateCovs.clear();
    m_leaveOneOutTrackStateCovs.reserve(nStates);

    // Track IDs of track states' sim clusters
    m_stateTrackId.clear();
    m_stateTrackId.reserve(nStates);

    m_stateParentTrackId.clear();
    m_stateParentTrackId.reserve(nStates);

    m_stateRunId.clear();
    m_stateRunId.reserve(nStates);

    // ----------------------------------------------
    // Guess track parameters

    const auto& originParametersGuess =
        inputTrackParametersGuesses.at(trackIndices.originParametersGuessIndex);

    // Guessed origin momentum
    const auto& originMomentumGuess = originParametersGuess.momentum();
    double particleMass = originParametersGuess.particleHypothesis().mass();
    m_originMomentumGuess.SetPxPyPzE(
        originMomentumGuess.x(), originMomentumGuess.y(),
        originMomentumGuess.z(),
        std::hypot(originMomentumGuess.norm(), particleMass));

    // Guessed vertex
    const auto& originPositionGuess =
        originParametersGuess.position(ctx.geoContext);
    m_vertexGuess = TVector3(originPositionGuess.x(), originPositionGuess.y(),
                             originPositionGuess.z());

    // Guessed bound track parameters
    Acts::BoundVector boundTrackParametersGuess =
        originParametersGuess.parameters();

    TArrayD boundTrackParsGuessData(Acts::eBoundSize);
    for (std::size_t i = 0; i < Acts::eBoundSize; i++) {
      boundTrackParsGuessData[i] = boundTrackParametersGuess(i);
    }
    m_boundTrackParametersGuess.Use(Acts::eBoundSize,
                                    boundTrackParsGuessData.GetArray());

    // Guessed bound errors
    Acts::BoundMatrix boundTrackCovGuess =
        originParametersGuess.covariance().value();
    TArrayD boundTrackCovGuessData(Acts::eBoundSize * Acts::eBoundSize);
    for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
      boundTrackCovGuessData[i] = boundTrackCovGuess(i);
    }
    m_boundTrackCovGuess.Use(Acts::eBoundSize, Acts::eBoundSize,
                             boundTrackCovGuessData.GetArray());

    // ----------------------------------------------
    // Estimated track parameters

    // Estimated track parameters at the reference surfaces, the entries of
    // the missed reference surfaces are zero
    std::size_t nReferenceSurfaces = track.nReferenceSurfaces();
    m_referenceSurfaceGeometryIds.clear();
    m_referenceSurfaceGeometryIds.reserve(nReferenceSurfaces);
    m_referenceSurfaceReached.clear();
    m_referenceSurfaceReached.reserve(nReferenceSurfaces);
    m_originMomentumEst.clear();
    m_originMomentumEst.reserve(nReferenceSurfaces);
    m_vertexEst.clear();
    m_vertexEst.reserve(nReferenceSurfaces);
    m_boundTrackParametersEst.clear();
    m_boundTrackParametersEst.reserve(nReferenceSurfaces);
    m_boundTrackCovEst.clear();
    m_boundTrackCovEst.reserve(nReferenceSurfaces);
    for (std::size_t iref = 0; iref < nReferenceSurfaces; iref++) {
      const Acts::Surface& referenceSurface = track.referenceSurfaceAt(iref);
      bool reached = track.referenceSurfaceReached(iref);

      // Reference surface geometry id and status
      m_referenceSurfaceGeometryIds.push_back(
          referenceSurface.geometryId().extra());
      m_referenceSurfaceReached.push_back(reached);

      // Zero entries for the missed reference surfaces
      if (!reached) {
        TVectorD boundTrackParsEst(Acts::eBoundSize);
        boundTrackParsEst.Zero();
        m_boundTrackParametersEst.push_back(boundTrackParsEst);

        TMatrixD boundTrackCovEstMatrix(Acts::eBoundSize, Acts::eBoundSize);
        boundTrackCovEstMatrix.Zero();
        m_boundTrackCovEst.push_back(boundTrackCovEstMatrix);

        m_originMomentumEst.emplace_back(0, 0, 0, 0);
        m_vertexEst.emplace_back(0, 0, 0);
        continue;
      }

      // KF predicted bound track parameters
      Acts::BoundVector boundTrackParametersEst =
          track.referenceParametersAt(iref);
      TVectorD boundTrackParsEst(Acts::eBoundSize);
      for (std::size_t i = 0; i < Acts::eBoundSize; i++) {
        boundTrackParsEst[i] = boundTrackParametersEst(i);
      }
      m_boundTrackParametersEst.push_back(boundTrackParsEst);

      // KF predicted bound errors
      Acts::BoundMatrix boundTrackCovEst = track.referenceCovarianceAt(iref);
      TMatrixD boundTrackCovEstMatrix(Acts::eBoundSize, Acts::eBoundSize);
      TArrayD boundTrackCovEstData(Acts::eBoundSize * Acts::eBoundSize);
      for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
        boundTrackCovEstData[i] = boundTrackCovEst(i);
      }
      boundTrackCovEstMatrix.Use(Acts::eBoundSize, Acts::eBoundSize,
                                 boundTrackCovEstData.GetArray());
      m_boundTrackCovEst.push_back(boundTrackCovEstMatrix);

      // Estimated momentum
      Acts::Vector3 originMomentumEst =
          track.createParametersAtReference(iref).momentum();
      m_originMomentumEst.emplace_back(
          originMomentumEst.x(), originMomentumEst.y(), originMomentumEst.z(),
          std::hypot(originMomentumEst.norm(), particleMass));

      // KF predicted vertex position
      Acts::Vector3 vertexEst = referenceSurface.localToGlobal(
          ctx.geoContext,
          {boundTrackParametersEst[Acts::eBoundLoc0],
           boundTrackParametersEst[Acts::eBoundLoc1]},
          originMomentumEst.normalized());
      m_vertexEst.emplace_back(vertexEst.x(), vertexEst.y(), vertexEst.z());
    }

    // Get PDG id
    m_pdgId = originParametersGuess.particleHypothesis().absolutePdg();

    // Get charge
    m_charge = originParametersGuess.charge();

    // Get DoFs
    m_ndf = track.nDoF();

    // Iterate over the track states
    std::map<TrackID, std::vector<int>> trackStateIds;
    m_chi2Predicted = 0;
    m_chi2Filtered = 0;
    m_chi2Smoothed = 0;
    for (const auto& state : track.trackStatesReversed()) {
      // Skip the states without meaningful information
      if (!state.hasProjector()) {
        continue;
      }

      Acts::SourceLink stateSourceLink = state.getUncalibratedSourceLink();
      bool extended = (stateSourceLink.type() == typeid(ExtendedSourceLink));

      // Get the state reference surface
      const auto& referenceSurface = state.referenceSurface();

      // Get the source link index and flags
      std::size_t sourceLinkIdx =
          extended ? stateSourceLink.get<ExtendedSourceLink>().index()
                   : stateSourceLink.get<SimpleSourceLink>().index();
      bool backwards =
          extended ? stateSourceLink.get<ExtendedSourceLink>().isBackwards()
                   : false;

      m_geometryIds.push_back(referenceSurface.geometryId().sensitive());

      const auto& cluster = inputTruthClusters.at(sourceLinkIdx);
      m_isSignal.push_back(static_cast<int>(cluster.isSignal));

      // Get the true hit info
      Acts::ActsDynamicVector calibratedPars = state.effectiveCalibrated();

      TrackID currentTrackId;
      Acts::BoundVector onSurfaceTruthParameters;
      if (cluster.truthHits.size() == 0 || !cluster.isSignal) {
        // No signal tracks in the cluster
        currentTrackId = std::make_tuple(-1, -1, -1);

        onSurfaceTruthParameters = Acts::BoundVector::Zero();
        onSurfaceTruthParameters.head(2) = calibratedPars.head(2);
        onSurfaceTruthParameters(Acts::eBoundQOverP) = -1;
      } else {
        // Found signal track in the cluster
        auto sig = std::ranges::find_if(cluster.truthHits, [](const auto& hit) {
          return (hit.trackId == 1);
        });
        onSurfaceTruthParameters = sig->truthParameters;
        currentTrackId =
            std::make_tuple(sig->trackId, sig->parentTrackId, sig->runId);
      }
      trackStateIds[currentTrackId].push_back(sourceLinkIdx);

      // Get true local track hit
      Acts::Vector2 trueTrackHit = onSurfaceTruthParameters.head(2);

      // Transform the hits to the global coordinates
      Acts::Vector3 trueHitGlobal =
          m_cfg.surfaceAccessor(cluster.sourceLink)
              ->localToGlobal(ctx.geoContext, trueTrackHit,
                              Acts::Vector3(1, 0, 0));

      // Get true local track angles
      Acts::Vector2 trueTrackAngle = onSurfaceTruthParameters.segment(2, 2);

      // ---------------------------------------------
      // Track hit info

      // Get the measurement hit
      Acts::Vector2 measHit = state.effectiveCalibrated().head(2);

      // Transform the hits to the global coordinates
      Acts::Vector3 measHitGlobal = referenceSurface.localToGlobal(
          ctx.geoContext, measHit, Acts::Vector3(1, 0, 0));

      // Get the measurement angles
      Acts::Vector2 measAngle = Acts::Vector2::Zero();
      if (extended) {
        measAngle = state.effectiveCalibrated().tail(2);
      }
      double measPhi = measAngle(0);
      double measTheta = measAngle(1);

      // Hit covariance
      Acts::ActsDynamicMatrix measCov = state.effectiveCalibratedCovariance();
      Acts::SquareMatrix2 measHitCov = measCov.topLeftCorner(2, 2);

      Acts::SquareMatrix2 measAngleCov = Acts::SquareMatrix2::Zero();
      if (extended) {
        measAngleCov = measCov.bottomRightCorner(2, 2);
      }

      // Store local measurement hits
      m_trackHitsLocal.emplace_back(measHit.x(), measHit.y());

      // Store global measurement hits
      m_trackHitsGlobal.emplace_back(measHitGlobal.x(), measHitGlobal.y(),
                                     measHitGlobal.z());

      // Store measurement direction
      m_onSurfaceTrackDirection.emplace_back(
          std::sin(measTheta) * std::cos(measPhi),
          std::sin(measTheta) * std::sin(measPhi), std::cos(measTheta));

      // Store measurement hit covariance
      TMatrixD trackHitCov(2, 2);
      TArrayD trackHitCovData(4);
      for (std::size_t i = 0; i < 4; i++) {
        trackHitCovData[i] = measHitCov(i);
      }
      trackHitCov.Use(2, 2, trackHitCovData.GetArray());
      m_trackHitCovs.push_back(trackHitCov);

      // Store measurement angle covariance
      TMatrixD trackAngleCov(2, 2);
      TArrayD trackAngleCovData(4);
      for (std::size_t i = 0; i < 4; i++) {
        trackAngleCovData[i] = measAngleCov(i);
      }
      trackAngleCov.Use(2, 2, trackAngleCovData.GetArray());
      m_trackAngleCovs.push_back(trackAngleCov);

      // ---------------------------------------------
      // Predicted state info
      Acts::BoundVector predictedPars = state.predicted();
      Acts::ActsDynamicMatrix effectiveProjector = state.effectiveProjector();
      Acts::BoundMatrix predictedStateCov = state.predictedCovariance();

      // Get the predicted measurement hit
      Acts::ActsDynamicVector predictedMeas =
          effectiveProjector * predictedPars;
      Acts::Vector2 predictedHit = predictedMeas.head(2);

      // Transform the predicted hits to the global coordinates
      Acts::Vector3 predictedHitGlobal = referenceSurface.localToGlobal(
          ctx.geoContext, predictedHit, Acts::Vector3(1, 0, 0));

      // Get the predicted angles and momentum
      Acts::Vector2 predictedAngle(predictedPars(Acts::eBoundPhi),
                                   predictedPars(Acts::eBoundTheta));
      double predictedOnSurfaceAbsMom =
          std::abs(1.0 / predictedPars(Acts::eBoundQOverP));

      // Get the residuals between the true and the predicted hits
      Acts::Vector2 truePredictedHitResidual = trueTrackHit - predictedHit;

      // Get the residuals between the true and the predicted angles
      if (m_cfg.applyPhiCorrection) {
        double measPhi = trueTrackAngle(0);
        double trackPhi = predictedPars(Acts::eBoundPhi);
        double phiDiff = measPhi - trackPhi;
        if (phiDiff < 0 && std::abs(phiDiff) > M_PI) {
          trueTrackAngle(0) += 2 * M_PI;
        }
        if (phiDiff > M_PI) {
          trueTrackAngle(0) -= 2 * M_PI;
        }
      }
      Acts::Vector2 truePredictedAngleResidual =
          trueTrackAngle - predictedAngle;

      // Get the residuals between the measurements and the predicted hits
      Acts::Vector2 predictedHitResidual = measHit - predictedHit;

      // Get the residuals between the measurements and the predicted angles
      // (no angle measurement for the non-extended source links)
      Acts::Vector2 predictedAngleResidual = Acts::Vector2::Zero();
      if (extended) {
        predictedAngleResidual = measAngle - predictedAngle;
      }

      // Covariance with respect to the true track hits
      Acts::ActsDynamicMatrix predictedMeasCovTruth =
          effectiveProjector * predictedStateCov *
          effectiveProjector.transpose();

      Acts::SquareMatrix2 predictedHitCovTruth =
          predictedMeasCovTruth.topLeftCorner(2, 2);
      // (the true angles exist for all the states)
      Acts::SquareMatrix2 predictedAngleCovTruth =
          predictedStateCov.block<2, 2>(Acts::eBoundPhi, Acts::eBoundPhi);

      // Covariance with respect to the measurement hits
      Acts::ActsDynamicMatrix predictedMeasCov =
          measCov + predictedMeasCovTruth;

      // Decomposition of the predicted residual covariance, also used for
      // the filtered and smoothed residual covariances below
      const Eigen::LDLT<Acts::ActsDynamicMatrix> predictedMeasCovLdlt(
          predictedMeasCov);

      Acts::SquareMatrix2 predictedHitCov =
          predictedMeasCov.topLeftCorner(2, 2);
      Acts::SquareMatrix2 predictedAngleCov = Acts::SquareMatrix2::Zero();
      if (extended) {
        predictedAngleCov = predictedMeasCov.bottomRightCorner(2, 2);
      }

      // Extract diagonals
      Acts::Vector2 predictedHitDiagTruth =
          predictedHitCovTruth.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
      Acts::Vector2 predictedAngleDiagTruth = predictedAngleCovTruth.cwiseAbs()
                                                  .diagonal()
                                                  .cwiseInverse()
                                                  .cwiseSqrt();

      Acts::Vector2 predictedHitDiag =
          predictedHitCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
      Acts::Vector2 predictedAngleDiag = Acts::Vector2::Zero();
      if (extended) {
        predictedAngleDiag =
            predictedAngleCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
      }

      // KF pulls with respect to the true hits
      Acts::Vector2 truePredictedHitPull =
          predictedHitDiagTruth.cwiseProduct(trueTrackHit - predictedHit);

      Acts::Vector2 truePredictedAnglePull =
          predictedAngleDiagTruth.cwiseProduct(trueTrackAngle - predictedAngle);

      // KF pulls with respect to the measurements
      Acts::Vector2 predictedHitPull =
          predictedHitDiag.cwiseProduct(measHit - predictedHit);

      Acts::Vector2 predictedAnglePull = Acts::Vector2::Zero();
      if (extended) {
        predictedAnglePull =
            predictedAngleDiag.cwiseProduct(predictedAngleResidual);
      }

      // Store the KF predicted local hits
      m_predictedTrackHitsLocal.emplace_back(predictedHit.x(),
                                             predictedHit.y());

      // Store the KF predicted global hits
      m_predictedTrackHitsGlobal.emplace_back(predictedHitGlobal.x(),
                                              predictedHitGlobal.y(),
                                              predictedHitGlobal.z());

      // Store the KF predicted on surface momentum
      m_predictedOnSurfaceMomentum.emplace_back(
          predictedOnSurfaceAbsMom * std::sin(predictedAngle(1)) *
              std::cos(predictedAngle(0)),
          predictedOnSurfaceAbsMom * std::sin(predictedAngle(1)) *
              std::sin(predictedAngle(0)),
          predictedOnSurfaceAbsMom * std::cos(predictedAngle(1)),
          std::hypot(predictedOnSurfaceAbsMom, particleMass));

      // Store the residuals with respect to the true hits
      m_truePredictedHitResiduals.emplace_back(truePredictedHitResidual.x(),
                                               truePredictedHitResidual.y());

      m_truePredictedAngleResiduals.emplace_back(truePredictedAngleResidual(0),
                                                 truePredictedAngleResidual(1));

      // Store the residuals with respect to the measurements
      m_predictedHitResiduals.emplace_back(predictedHitResidual.x(),
                                           predictedHitResidual.y());

      m_predictedAngleResiduals.emplace_back(predictedAngleResidual(0),
                                             predictedAngleResidual(1));

      // Store the pulls with respect to the true hits
      m_truePredictedHitPulls.emplace_back(truePredictedHitPull.x(),
                                           truePredictedHitPull.y());

      m_truePredictedAnglePulls.emplace_back(truePredictedAnglePull(0),
                                             truePredictedAnglePull(1));

      // Store the pulls with respect to the measurements
      m_predictedHitPulls.emplace_back(predictedHitPull.x(),
                                       predictedHitPull.y());

      m_predictedAnglePulls.emplace_back(predictedAnglePull(0),
                                         predictedAnglePull(1));

      // Store predicted state covariance
      TMatrixD predictedTrackStateCov(Acts::eBoundSize, Acts::eBoundSize);
      TArrayD predictedTrackStateCovData(Acts::eBoundSize * Acts::eBoundSize);
      for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
        predictedTrackStateCovData[i] = predictedStateCov(i);
      }
      predictedTrackStateCov.Use(Acts::eBoundSize, Acts::eBoundSize,
                                 predictedTrackStateCovData.GetArray());
      m_predictedTrackStateCovs.push_back(predictedTrackStateCov);

      // Add to the track chi2 with the full measurement covariance
      Acts::ActsDynamicVector predictedMeasResidual(measCov.rows());
      predictedMeasResidual.head(2) = predictedHitResidual;
      if (extended) {
        predictedMeasResidual.tail(2) = predictedAngleResidual;
      }
      m_chi2Predicted += predictedMeasResidual.dot(
          predictedMeasCovLdlt.solve(predictedMeasResidual));

      // ---------------------------------------------
      // Filtered state info
      if (state.hasFiltered()) {
        Acts::BoundVector filteredPars = state.filtered();
        Acts::ActsDynamicMatrix effectiveProjector = state.effectiveProjector();
        Acts::BoundMatrix filteredStateCov = state.filteredCovariance();

        // Get the filtered measurement hit
        Acts::ActsDynamicVector filteredMeas =
            effectiveProjector * filteredPars;
        Acts::Vector2 filteredHit = filteredMeas.head(2);

        // Transform the filtered hits to the global coordinates
        Acts::Vector3 filteredHitGlobal = referenceSurface.localToGlobal(
            ctx.geoContext, filteredHit, Acts::Vector3(1, 0, 0));

        // Get the filtered angles and momentum
        Acts::Vector2 filteredAngle(filteredPars(Acts::eBoundPhi),
                                    filteredPars(Acts::eBoundTheta));
        double filteredOnSurfaceAbsMom =
            std::abs(1.0 / filteredPars[Acts::eBoundQOverP]);

        // Get the residuals between the true and the filtered hits
        Acts::Vector2 trueFilteredHitResidual = trueTrackHit - filteredHit;

        // Get the residuals between the true and the filtered angles
        Acts::Vector2 trueFilteredAngleResidual =
            trueTrackAngle - filteredAngle;

        // Get the residuals between the measurements and the filtered hits
        Acts::Vector2 filteredHitResidual = measHit - filteredHit;

        // Get the residuals between the measurements and the filtered angles
        // (no angle measurement for the non-extended source links)
        Acts::Vector2 filteredAngleResidual = Acts::Vector2::Zero();
        if (extended) {
          filteredAngleResidual = measAngle - filteredAngle;
        }

        // Covariance with respect to the true track hits
        Acts::ActsDynamicMatrix filteredMeasCovTruth =
            effectiveProjector * filteredStateCov *
            effectiveProjector.transpose();

        Acts::SquareMatrix2 filteredHitCovTruth =
            filteredMeasCovTruth.topLeftCorner(2, 2);
        // (the true angles exist for all the states)
        Acts::SquareMatrix2 filteredAngleCovTruth =
            filteredStateCov.block<2, 2>(Acts::eBoundPhi, Acts::eBoundPhi);

        // Covariance with respect to the measurement hits
        //
        // V - H Pf H^T is evaluated as V S^-1 V, with V the measurement
        // covariance and S the predicted residual covariance: the two are
        // equal, but the latter is symmetric and positive definite by
        // construction and does not cancel when the measurement dominates
        // the prediction
        Acts::ActsDynamicMatrix filteredMeasCov =
            measCov * predictedMeasCovLdlt.solve(measCov);
        filteredMeasCov =
            0.5 * (filteredMeasCov + filteredMeasCov.transpose()).eval();

        Acts::SquareMatrix2 filteredHitCov =
            filteredMeasCov.topLeftCorner(2, 2);
        Acts::SquareMatrix2 filteredAngleCov = Acts::SquareMatrix2::Zero();
        if (extended) {
          filteredAngleCov = filteredMeasCov.bottomRightCorner(2, 2);
        }

        // Extract diagonals
        Acts::Vector2 filteredHitDiagTruth = filteredHitCovTruth.cwiseAbs()
                                                 .diagonal()
                                                 .cwiseInverse()
                                                 .cwiseSqrt();
        Acts::Vector2 filteredAngleDiagTruth = filteredAngleCovTruth.cwiseAbs()
                                                   .diagonal()
                                                   .cwiseInverse()
                                                   .cwiseSqrt();

        Acts::Vector2 filteredHitDiag =
            filteredHitCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
        Acts::Vector2 filteredAngleDiag = Acts::Vector2::Zero();
        if (extended) {
          filteredAngleDiag =
              filteredAngleCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
        }

        // KF pulls with respect to the true hits
        Acts::Vector2 trueFilteredHitPull =
            filteredHitDiagTruth.cwiseProduct(trueTrackHit - filteredHit);

        Acts::Vector2 trueFilteredAnglePull =
            filteredAngleDiagTruth.cwiseProduct(trueTrackAngle - filteredAngle);

        // KF pulls with respect to the measurements
        Acts::Vector2 filteredHitPull =
            filteredHitDiag.cwiseProduct(measHit - filteredHit);

        Acts::Vector2 filteredAnglePull = Acts::Vector2::Zero();
        if (extended) {
          filteredAnglePull =
              filteredAngleDiag.cwiseProduct(filteredAngleResidual);
        }

        // Store the KF filtered local hits
        m_filteredTrackHitsLocal.emplace_back(filteredHit.x(), filteredHit.y());

        // Store the KF filtered global hits
        m_filteredTrackHitsGlobal.emplace_back(filteredHitGlobal.x(),
                                               filteredHitGlobal.y(),
                                               filteredHitGlobal.z());

        // Store the KF filtered on surface momentum
        m_filteredOnSurfaceMomentum.emplace_back(
            filteredOnSurfaceAbsMom * std::sin(filteredAngle(1)) *
                std::cos(filteredAngle(0)),
            filteredOnSurfaceAbsMom * std::sin(filteredAngle(1)) *
                std::sin(filteredAngle(0)),
            filteredOnSurfaceAbsMom * std::cos(filteredAngle(1)),
            std::hypot(filteredOnSurfaceAbsMom, particleMass));

        // Store the residuals with respect to the true hits
        m_trueFilteredHitResiduals.emplace_back(trueFilteredHitResidual.x(),
                                                trueFilteredHitResidual.y());

        m_trueFilteredAngleResiduals.emplace_back(trueFilteredAngleResidual(0),
                                                  trueFilteredAngleResidual(1));

        // Store the residuals with respect to the measurements
        m_filteredHitResiduals.emplace_back(filteredHitResidual.x(),
                                            filteredHitResidual.y());

        m_filteredAngleResiduals.emplace_back(filteredAngleResidual(0),
                                              filteredAngleResidual(1));

        // Store the pulls with respect to the true hits
        m_trueFilteredHitPulls.emplace_back(trueFilteredHitPull.x(),
                                            trueFilteredHitPull.y());

        m_trueFilteredAnglePulls.emplace_back(trueFilteredAnglePull(0),
                                              trueFilteredAnglePull(1));

        // Store the pulls with respect to the measurements
        m_filteredHitPulls.emplace_back(filteredHitPull.x(),
                                        filteredHitPull.y());

        m_filteredAnglePulls.emplace_back(filteredAnglePull(0),
                                          filteredAnglePull(1));

        // Store filtered state covariance
        TMatrixD filteredTrackStateCov(Acts::eBoundSize, Acts::eBoundSize);
        TArrayD filteredTrackStateCovData(Acts::eBoundSize * Acts::eBoundSize);
        for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
          filteredTrackStateCovData[i] = filteredStateCov(i);
        }
        filteredTrackStateCov.Use(Acts::eBoundSize, Acts::eBoundSize,
                                  filteredTrackStateCovData.GetArray());
        m_filteredTrackStateCovs.push_back(filteredTrackStateCov);

        // Add to the track chi2 with the full measurement covariance
        Acts::ActsDynamicVector filteredMeasResidual(measCov.rows());
        filteredMeasResidual.head(2) = filteredHitResidual;
        if (extended) {
          filteredMeasResidual.tail(2) = filteredAngleResidual;
        }
        m_chi2Filtered += filteredMeasResidual.dot(
            filteredMeasCov.ldlt().solve(filteredMeasResidual));
      }

      // ---------------------------------------------
      // Smoothed state info
      if (state.hasSmoothed()) {
        Acts::BoundVector smoothedPars = state.smoothed();
        Acts::ActsDynamicMatrix effectiveProjector = state.effectiveProjector();
        Acts::BoundMatrix smoothedStateCov = state.smoothedCovariance();

        // Get the smoothed measurement hit
        Acts::ActsDynamicVector smoothedMeas =
            effectiveProjector * smoothedPars;
        Acts::Vector2 smoothedHit = smoothedMeas.head(2);

        // Transform the smoothed hits to the global coordinates
        Acts::Vector3 smoothedHitGlobal = referenceSurface.localToGlobal(
            ctx.geoContext, smoothedHit, Acts::Vector3(1, 0, 0));

        // Get the smoothed angles and momentum
        Acts::Vector2 smoothedAngle(smoothedPars(Acts::eBoundPhi),
                                    smoothedPars(Acts::eBoundTheta));
        double smoothedOnSurfaceAbsMom =
            std::abs(1.0 / smoothedPars[Acts::eBoundQOverP]);

        // Get the residuals between the true and the smoothed hits
        Acts::Vector2 trueSmoothedHitResidual = trueTrackHit - smoothedHit;

        // Get the residuals between the true and the smoothed angles
        Acts::Vector2 trueSmoothedAngleResidual =
            trueTrackAngle - smoothedAngle;

        // Get the residuals between the measurements and the smoothed hits
        Acts::Vector2 smoothedHitResidual = measHit - smoothedHit;

        // Get the residuals between the measurements and the smoothed angles
        // (no angle measurement for the non-extended source links)
        Acts::Vector2 smoothedAngleResidual = Acts::Vector2::Zero();
        if (extended) {
          smoothedAngleResidual = measAngle - smoothedAngle;
        }

        // Covariance with respect to the true track hits
        Acts::ActsDynamicMatrix smoothedMeasCovTruth =
            effectiveProjector * smoothedStateCov *
            effectiveProjector.transpose();

        Acts::SquareMatrix2 smoothedHitCovTruth =
            smoothedMeasCovTruth.topLeftCorner(2, 2);
        // (the true angles exist for all the states)
        Acts::SquareMatrix2 smoothedAngleCovTruth =
            smoothedStateCov.block<2, 2>(Acts::eBoundPhi, Acts::eBoundPhi);

        // Covariance with respect to the measurement hits
        //
        // V - H Ps H^T is evaluated as V S^-1 V + H (Pf - Ps) H^T: the first
        // term is the filtered residual covariance, the second one the
        // information from the measurements after this state, positive
        // semidefinite and exactly zero for the last measurement, where the
        // smoothed state is the filtered one
        Acts::ActsDynamicMatrix smoothedMeasCov =
            measCov * predictedMeasCovLdlt.solve(measCov) +
            effectiveProjector *
                (state.filteredCovariance() - smoothedStateCov) *
                effectiveProjector.transpose();
        smoothedMeasCov =
            0.5 * (smoothedMeasCov + smoothedMeasCov.transpose()).eval();

        Acts::SquareMatrix2 smoothedHitCov =
            smoothedMeasCov.topLeftCorner(2, 2);
        Acts::SquareMatrix2 smoothedAngleCov = Acts::SquareMatrix2::Zero();
        if (extended) {
          smoothedAngleCov = smoothedMeasCov.bottomRightCorner(2, 2);
        }

        // Extract diagonals
        Acts::Vector2 smoothedHitDiagTruth = smoothedHitCovTruth.cwiseAbs()
                                                 .diagonal()
                                                 .cwiseInverse()
                                                 .cwiseSqrt();
        Acts::Vector2 smoothedAngleDiagTruth = smoothedAngleCovTruth.cwiseAbs()
                                                   .diagonal()
                                                   .cwiseInverse()
                                                   .cwiseSqrt();

        Acts::Vector2 smoothedHitDiag =
            smoothedHitCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
        Acts::Vector2 smoothedAngleDiag = Acts::Vector2::Zero();
        if (extended) {
          smoothedAngleDiag =
              smoothedAngleCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
        }

        // KF pulls with respect to the true hits
        Acts::Vector2 trueSmoothedHitPull =
            smoothedHitDiagTruth.cwiseProduct(trueTrackHit - smoothedHit);

        Acts::Vector2 trueSmoothedAnglePull =
            smoothedAngleDiagTruth.cwiseProduct(trueTrackAngle - smoothedAngle);

        // KF pulls with respect to the measurements
        Acts::Vector2 smoothedHitPull =
            smoothedHitDiag.cwiseProduct(measHit - smoothedHit);

        Acts::Vector2 smoothedAnglePull = Acts::Vector2::Zero();
        if (extended) {
          smoothedAnglePull =
              smoothedAngleDiag.cwiseProduct(smoothedAngleResidual);
        }

        // Store the KF smoothed local hits
        m_smoothedTrackHitsLocal.emplace_back(smoothedHit.x(), smoothedHit.y());

        // Store the KF smoothed global hits
        m_smoothedTrackHitsGlobal.emplace_back(smoothedHitGlobal.x(),
                                               smoothedHitGlobal.y(),
                                               smoothedHitGlobal.z());

        // Store the KF smoothed on surface momentum
        m_smoothedOnSurfaceMomentum.emplace_back(
            smoothedOnSurfaceAbsMom * std::sin(smoothedAngle(1)) *
                std::cos(smoothedAngle(0)),
            smoothedOnSurfaceAbsMom * std::sin(smoothedAngle(1)) *
                std::sin(smoothedAngle(0)),
            smoothedOnSurfaceAbsMom * std::cos(smoothedAngle(1)),
            std::hypot(smoothedOnSurfaceAbsMom, particleMass));

        // Store the residuals with respect to the true hits
        m_trueSmoothedHitResiduals.emplace_back(trueSmoothedHitResidual.x(),
                                                trueSmoothedHitResidual.y());

        m_trueSmoothedAngleResiduals.emplace_back(trueSmoothedAngleResidual(0),
                                                  trueSmoothedAngleResidual(1));

        // Store the residuals with respect to the measurements
        m_smoothedHitResiduals.emplace_back(smoothedHitResidual.x(),
                                            smoothedHitResidual.y());

        m_smoothedAngleResiduals.emplace_back(smoothedAngleResidual(0),
                                              smoothedAngleResidual(1));

        // Store the pulls with respect to the true hits
        m_trueSmoothedHitPulls.emplace_back(trueSmoothedHitPull.x(),
                                            trueSmoothedHitPull.y());

        m_trueSmoothedAnglePulls.emplace_back(trueSmoothedAnglePull(0),
                                              trueSmoothedAnglePull(1));

        // Store the pulls with respect to the measurements
        m_smoothedHitPulls.emplace_back(smoothedHitPull.x(),
                                        smoothedHitPull.y());

        m_smoothedAnglePulls.emplace_back(smoothedAnglePull(0),
                                          smoothedAnglePull(1));

        // Store smoothed state covariance
        TMatrixD smoothedTrackStateCov(Acts::eBoundSize, Acts::eBoundSize);
        TArrayD smoothedTrackStateCovData(Acts::eBoundSize * Acts::eBoundSize);
        for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
          smoothedTrackStateCovData[i] = smoothedStateCov(i);
        }
        smoothedTrackStateCov.Use(Acts::eBoundSize, Acts::eBoundSize,
                                  smoothedTrackStateCovData.GetArray());
        m_smoothedTrackStateCovs.push_back(smoothedTrackStateCov);

        // Get residual with respect to the measurement
        Acts::ActsDynamicVector smoothedMeasResidual(measCov.rows());
        smoothedMeasResidual.head(2) = smoothedHitResidual;
        if (extended) {
          smoothedMeasResidual.tail(2) = smoothedAngleResidual;
        }

        // Remove the measurement from the smoothed state (gain form):
        // x_u = x_s - Ps H^T R^-1 r and Pu = Ps + Ps H^T R^-1 H Ps,
        // with r the smoothed residual and R its covariance
        const Eigen::LDLT<Acts::ActsDynamicMatrix> smoothedMeasCovLdlt(
            smoothedMeasCov);
        Acts::ActsDynamicMatrix smoothedProjStateCov =
            effectiveProjector * smoothedStateCov;
        Acts::ActsDynamicMatrix leaveOneOutGainTransposed =
            smoothedMeasCovLdlt.solve(smoothedProjStateCov);

        // Get leave-one-out track state covariance
        Acts::BoundMatrix leaveOneOutStateCov =
            smoothedStateCov +
            smoothedProjStateCov.transpose() * leaveOneOutGainTransposed;
        leaveOneOutStateCov =
            0.5 *
            (leaveOneOutStateCov + leaveOneOutStateCov.transpose()).eval();

        // Get leave-one-out track state
        Acts::BoundVector leaveOneOutStateEst =
            smoothedPars -
            leaveOneOutGainTransposed.transpose() * smoothedMeasResidual;

        // Get leave-one-out local hit
        Acts::ActsDynamicVector leaveOneOutMeas =
            effectiveProjector * leaveOneOutStateEst;
        Acts::Vector2 leaveOneOutHit = leaveOneOutMeas.head(2);

        // Get leave-one-out global hit
        Acts::Vector3 leaveOneOutHitGlobal = referenceSurface.localToGlobal(
            ctx.geoContext, leaveOneOutHit, Acts::Vector3(1, 0, 0));

        // Get leave-one-out angles
        Acts::Vector2 leaveOneOutAngle(leaveOneOutStateEst(Acts::eBoundPhi),
                                       leaveOneOutStateEst(Acts::eBoundTheta));

        // Get leave-one-out residuals with repspect to the true hit
        Acts::Vector2 trueLeaveOneOutHitResidual =
            trueTrackHit - leaveOneOutHit;

        // Get leave-one-out angle residuals with repspect to the true angles
        Acts::Vector2 trueLeaveOneOutAngleResidual =
            trueTrackAngle - leaveOneOutAngle;

        // Get leave-one-out residuals with repspect to the measurement
        Acts::Vector2 leaveOneOutHitResidual = measHit - leaveOneOutHit;

        // Get leave-one-out angle residuals with repspect to the measurement
        // (no angle measurement for the non-extended source links)
        Acts::Vector2 leaveOneOutAngleResidual = Acts::Vector2::Zero();
        if (extended) {
          leaveOneOutAngleResidual = measAngle - leaveOneOutAngle;
        }

        // Leave-one-out covariance with respect to the true track hits
        Acts::ActsDynamicMatrix leaveOneOutMeasCovTruth =
            effectiveProjector * leaveOneOutStateCov *
            effectiveProjector.transpose();

        Acts::SquareMatrix2 leaveOneOutHitCovTruth =
            leaveOneOutMeasCovTruth.topLeftCorner(2, 2);
        // (the true angles exist for all the states)
        Acts::SquareMatrix2 leaveOneOutAngleCovTruth =
            leaveOneOutStateCov.block<2, 2>(Acts::eBoundPhi, Acts::eBoundPhi);

        // Leave-one-out covariance with respect to the measurement
        Acts::ActsDynamicMatrix leaveOneOutMeasCov =
            measCov + leaveOneOutMeasCovTruth;

        Acts::SquareMatrix2 leaveOneOutHitCov =
            leaveOneOutMeasCov.topLeftCorner(2, 2);
        Acts::SquareMatrix2 leaveOneOutAngleCov = Acts::SquareMatrix2::Zero();
        if (extended) {
          leaveOneOutAngleCov = leaveOneOutMeasCov.bottomRightCorner(2, 2);
        }

        // Extract diagonals
        Acts::Vector2 leaveOneOutHitDiagTruth =
            leaveOneOutHitCovTruth.cwiseAbs()
                .diagonal()
                .cwiseInverse()
                .cwiseSqrt();
        Acts::Vector2 leaveOneOutAngleDiagTruth =
            leaveOneOutAngleCovTruth.cwiseAbs()
                .diagonal()
                .cwiseInverse()
                .cwiseSqrt();

        Acts::Vector2 leaveOneOutHitDiag =
            leaveOneOutHitCov.cwiseAbs().diagonal().cwiseInverse().cwiseSqrt();
        Acts::Vector2 leaveOneOutAngleDiag = Acts::Vector2::Zero();
        if (extended) {
          leaveOneOutAngleDiag = leaveOneOutAngleCov.cwiseAbs()
                                     .diagonal()
                                     .cwiseInverse()
                                     .cwiseSqrt();
        }

        // Get leave-one-out pulls with repspect to the true hit
        Acts::Vector2 trueLeaveOneOutHitPull =
            leaveOneOutHitDiagTruth.cwiseProduct(trueLeaveOneOutHitResidual);

        Acts::Vector2 trueLeaveOneOutAnglePull =
            leaveOneOutAngleDiagTruth.cwiseProduct(
                trueLeaveOneOutAngleResidual);

        // Get leave-one-out pulls with repspect to the measurement
        Acts::Vector2 leaveOneOutHitPull =
            leaveOneOutHitDiag.cwiseProduct(leaveOneOutHitResidual);

        Acts::Vector2 leaveOneOutAnglePull = Acts::Vector2::Zero();
        if (extended) {
          leaveOneOutAnglePull =
              leaveOneOutAngleDiag.cwiseProduct(leaveOneOutAngleResidual);
        }

        // Store leave-one-out local hit
        m_leaveOneOutTrackHitsLocal.emplace_back(leaveOneOutHit.x(),
                                                 leaveOneOutHit.y());

        // Store leave-one-out global hit
        m_leaveOneOutTrackHitsGlobal.emplace_back(leaveOneOutHitGlobal.x(),
                                                  leaveOneOutHitGlobal.y(),
                                                  leaveOneOutHitGlobal.z());

        // Store leave-one-out residuals with respect to the true hit
        m_trueLeaveOneOutHitResiduals.emplace_back(
            trueLeaveOneOutHitResidual.x(), trueLeaveOneOutHitResidual.y());

        m_trueLeaveOneOutAngleResiduals.emplace_back(
            trueLeaveOneOutAngleResidual(0), trueLeaveOneOutAngleResidual(1));

        // Store leave-one-out residuals with respect to the measurement
        m_leaveOneOutHitResiduals.emplace_back(leaveOneOutHitResidual.x(),
                                               leaveOneOutHitResidual.y());

        m_leaveOneOutAngleResiduals.emplace_back(leaveOneOutAngleResidual(0),
                                                 leaveOneOutAngleResidual(1));

        // Store leave-one-out pulls with respect to the true hit
        m_trueLeaveOneOutHitPulls.emplace_back(trueLeaveOneOutHitPull.x(),
                                               trueLeaveOneOutHitPull.y());

        m_trueLeaveOneOutAnglePulls.emplace_back(trueLeaveOneOutAnglePull(0),
                                                 trueLeaveOneOutAnglePull(1));

        // Store leave-one-out pulls with respect to the measurement
        m_leaveOneOutHitPulls.emplace_back(leaveOneOutHitPull.x(),
                                           leaveOneOutHitPull.y());

        m_leaveOneOutAnglePulls.emplace_back(leaveOneOutAnglePull(0),
                                             leaveOneOutAnglePull(1));

        // Store leave-one-out track state covariance
        TMatrixD leaveOneOutTrackStateCov(Acts::eBoundSize, Acts::eBoundSize);
        TArrayD leaveOneOutTrackStateCovData(Acts::eBoundSize *
                                             Acts::eBoundSize);
        for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
          leaveOneOutTrackStateCovData[i] = leaveOneOutStateCov(i);
        }
        leaveOneOutTrackStateCov.Use(Acts::eBoundSize, Acts::eBoundSize,
                                     leaveOneOutTrackStateCovData.GetArray());
        m_leaveOneOutTrackStateCovs.push_back(leaveOneOutTrackStateCov);

        // Add to the track chi2 with the full measurement covariance
        m_chi2Smoothed += smoothedMeasResidual.dot(
            smoothedMeasCovLdlt.solve(smoothedMeasResidual));
      }

      // Store the true local hits
      m_trueTrackHitsLocal.emplace_back(trueTrackHit.x(), trueTrackHit.y());

      // Store the true global hits
      m_trueTrackHitsGlobal.emplace_back(trueHitGlobal.x(), trueHitGlobal.y(),
                                         trueHitGlobal.z());

      // Store true on surface momentum
      TLorentzVector onSurfaceMomTruth;
      double trueOnSurfaceAbsMom =
          std::abs(1. / onSurfaceTruthParameters(Acts::eBoundQOverP));
      onSurfaceMomTruth.SetPxPyPzE(
          trueOnSurfaceAbsMom * std::sin(trueTrackAngle(1)) *
              std::cos(trueTrackAngle(0)),
          trueOnSurfaceAbsMom * std::sin(trueTrackAngle(1)) *
              std::sin(trueTrackAngle(0)),
          trueOnSurfaceAbsMom * std::cos(trueTrackAngle(1)),
          std::hypot(trueOnSurfaceAbsMom, particleMass));
      m_onSurfaceMomentumTruth.emplace_back(onSurfaceMomTruth);

      // Store state track ID
      m_stateTrackId.push_back(std::get<0>(currentTrackId));
      m_stateParentTrackId.push_back(std::get<1>(currentTrackId));
      m_stateRunId.push_back(std::get<2>(currentTrackId));
    }

    // Matching degree is computed with respect
    // to the most often occuring signal track
    auto refTrackId = std::ranges::max_element(
        trackStateIds, [](const auto& pairA, const auto& pairB) {
          if (std::get<0>(pairA.first) == -1 &&
              std::get<0>(pairB.first) != -1) {
            return true;
          } else if (std::get<0>(pairA.first) != -1 &&
                     std::get<0>(pairB.first) == -1) {
            return false;
          } else {
            return pairA.second.size() < pairB.second.size();
          }
        });

    // Truth buffers are used by the branches without copying,
    // so they have to stay alive until the tree is filled
    TArrayD boundTrackParsTruthData(Acts::eBoundSize);
    TArrayD boundTrackCovTruthData(Acts::eBoundSize * Acts::eBoundSize);
    if (std::get<0>(refTrackId->first) == -1) {
      for (std::size_t i = 0; i < Acts::eBoundSize; i++) {
        boundTrackParsTruthData[i] = 0;
      }
      for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
        boundTrackCovTruthData[i] = 0;
      }

      m_originMomentumTruth.SetPxPyPzE(0, 0, 0, 0);
      m_vertexTruth.SetXYZ(0, 0, 0);

      m_boundTrackParametersTruth.Use(Acts::eBoundSize,
                                      boundTrackParsTruthData.GetArray());
      m_boundTrackCovTruth.Use(Acts::eBoundSize, Acts::eBoundSize,
                               boundTrackCovTruthData.GetArray());

      m_trueTrackSize = 0;
      m_capturedTrackSize = 0;

      m_trackId = 0;
      m_parentTrackId = 0;
      m_runId = 0;
    } else {
      // Get the true origin parameters
      int refIndex = refTrackId->second.at(0);
      const auto& cluster = inputTruthClusters.at(refIndex);
      auto pivotHit =
          std::ranges::find_if(cluster.truthHits, [&](const auto& hit) {
            TrackID id{hit.trackId, hit.parentTrackId, hit.runId};
            return (id == refTrackId->first);
          });

      const auto& originParametersTruth = pivotHit->ipParameters;

      // Truth origin momentum
      const auto& originMomentumTruth = originParametersTruth.momentum();
      double particleMass = originParametersTruth.particleHypothesis().mass();
      m_originMomentumTruth.SetPxPyPzE(
          originMomentumTruth.x(), originMomentumTruth.y(),
          originMomentumTruth.z(),
          std::hypot(originMomentumTruth.norm(), particleMass));

      // Truth vertex
      const auto& originPositionTruth =
          originParametersTruth.position(ctx.geoContext);
      m_vertexTruth = TVector3(originPositionTruth.x(), originPositionTruth.y(),
                               originPositionTruth.z());

      // Truth bound track parameters
      Acts::BoundVector boundTrackParametersTruth =
          originParametersTruth.parameters();

      for (std::size_t i = 0; i < Acts::eBoundSize; i++) {
        boundTrackParsTruthData[i] = boundTrackParametersTruth(i);
      }
      m_boundTrackParametersTruth.Use(Acts::eBoundSize,
                                      boundTrackParsTruthData.GetArray());

      // Truth bound errors
      Acts::BoundMatrix boundTrackCovTruth =
          originParametersTruth.covariance().value();
      for (std::size_t i = 0; i < Acts::eBoundSize * Acts::eBoundSize; i++) {
        boundTrackCovTruthData[i] = boundTrackCovTruth(i);
      }
      m_boundTrackCovTruth.Use(Acts::eBoundSize, Acts::eBoundSize,
                               boundTrackCovTruthData.GetArray());

      // Compute matching degree
      m_trueTrackSize = std::ranges::count(trueTrackIds, refTrackId->first);
      m_capturedTrackSize = refTrackId->second.size();

      // Store the dominant track id
      m_trackId = std::get<0>(refTrackId->first);
      m_parentTrackId = std::get<1>(refTrackId->first);
      m_runId = std::get<2>(refTrackId->first);
    }

    // Fill the tree
    m_tree->Fill();
  }

  // Return success flag
  return ProcessCode::SUCCESS;
}
