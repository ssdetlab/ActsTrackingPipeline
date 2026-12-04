#include "Acts/Definitions/Algebra.hpp"
#include "Acts/EventData/VectorMultiTrajectory.hpp"
#include "Acts/EventData/VectorTrackContainer.hpp"
#include "Acts/Geometry/GeometryIdentifier.hpp"
#include "Acts/Navigation/DetectorNavigator.hpp"
#include "Acts/Plugins/Json/JsonMaterialDecorator.hpp"
#include "Acts/Plugins/Json/MaterialMapJsonConverter.hpp"
#include "Acts/Surfaces/PlaneSurface.hpp"
#include "Acts/Surfaces/RectangleBounds.hpp"
#include "Acts/TrackFitting/GainMatrixUpdater.hpp"
#include "Acts/TrackFitting/KalmanFitter.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cstddef>
#include <filesystem>
#include <iostream>
#include <memory>

#include <nlohmann/json.hpp>
#include <unistd.h>

#include "TrackingPipeline/Alignment/ActsAlignmentFunction.hpp"
#include "TrackingPipeline/Alignment/AlignmentContext.hpp"
#include "TrackingPipeline/Alignment/E320AlignmentAlgorithm.hpp"
#include "TrackingPipeline/Alignment/LocalAlignmentParametersSolverSVD.hpp"
#include "TrackingPipeline/Alignment/LocalAlignmentTransformUpdater.hpp"
#include "TrackingPipeline/Alignment/detail/AlignmentStoreBuilders.hpp"
#include "TrackingPipeline/EventData/MixedSourceLinkCalibrator.hpp"
#include "TrackingPipeline/EventData/MixedSourceLinkSurfaceAccessor.hpp"
#include "TrackingPipeline/EventData/SimpleSourceLink.hpp"
#include "TrackingPipeline/Geometry/E320Geometry.hpp"
#include "TrackingPipeline/Geometry/E320GeometryOptions.hpp"
#include "TrackingPipeline/Geometry/GeometryContextDecorator.hpp"
#include "TrackingPipeline/Infrastructure/Sequencer.hpp"
#include "TrackingPipeline/Infrastructure/TypeDefinitions.hpp"
#include "TrackingPipeline/Io/AlignmentParametersWriter.hpp"
#include "TrackingPipeline/Io/E320RootTrackReader.hpp"
#include "TrackingPipeline/Io/E320RootTrackWriter.hpp"
#include "TrackingPipeline/Propagation/FieldGradientEigenStepper.hpp"
#include "TrackingPipeline/TrackFinding/E320TrackParametersEstimator.hpp"
#include "TrackingPipeline/TrackFitting/E320KFTrackFittingAlgorithm.hpp"
#include "toml++/toml.hpp"

using namespace Acts::UnitLiterals;

std::unique_ptr<const E320::GeometryOptions> E320::GeometryOptions::m_instance =
    nullptr;

int main() {
  // Geometry constraints instance
  const auto& goInst = *E320::GeometryOptions::instance();

  // Load configuration
  const std::string pathToCfg =
      "/home/romanurmanov/work/TrackingPipeline/ActsTrackingPipeline/conf/"
      "runs/"
      "AlignmentLocalRunConfig.toml";
  auto runCfg = toml::parse_file(pathToCfg);

  auto getEntryDouble = [&runCfg](const std::string& section,
                                  const std::string& subsection) {
    return runCfg[section][subsection].value<double>().value();
  };
  auto getEntrySizeT = [&runCfg](const std::string& section,
                                 const std::string& subsection) {
    return runCfg[section][subsection].value<std::size_t>().value();
  };
  auto getEntryInt = [&runCfg](const std::string& section,
                               const std::string& subsection) {
    return runCfg[section][subsection].value<int>().value();
  };
  auto getEntryBool = [&runCfg](const std::string& section,
                                const std::string& subsection) {
    return runCfg[section][subsection].value<bool>().value();
  };
  auto getEntryStr = [&runCfg](const std::string& section,
                               const std::string& subsection) {
    return runCfg[section][subsection].value<std::string>().value();
  };

  // Set the log level
  Acts::Logging::Level logLevel =
      Acts::Logging::Level(getEntrySizeT("General", "logLevel"));

  // Initialize contexts
  Acts::GeometryContext gctx;

  // --------------------------------------------------------------
  // Detector setup

  // Material decorator
  Acts::MaterialMapJsonConverter::Config jsonMaterialConverterCfg;
  jsonMaterialConverterCfg.context = gctx;
  jsonMaterialConverterCfg.processSensitives =
      getEntryBool("MaterialMapJsonConverter", "processSensitives");
  jsonMaterialConverterCfg.processApproaches =
      getEntryBool("MaterialMapJsonConverter", "processApproaches");
  jsonMaterialConverterCfg.processRepresenting =
      getEntryBool("MaterialMapJsonConverter", "processRepresenting");
  jsonMaterialConverterCfg.processBoundaries =
      getEntryBool("MaterialMapJsonConverter", "processBoundaries");
  jsonMaterialConverterCfg.processVolumes =
      getEntryBool("MaterialMapJsonConverter", "processVolumes");
  jsonMaterialConverterCfg.processDenseVolumes =
      getEntryBool("MaterialMapJsonConverter", "processDenseVolumes");
  jsonMaterialConverterCfg.processNonMaterial =
      getEntryBool("MaterialMapJsonConverter", "processNonMaterial");

  auto materialDecorator = std::make_shared<Acts::JsonMaterialDecorator>(
      jsonMaterialConverterCfg,
      getEntryStr("JsonMaterialDecorator", "materialPath"), logLevel);

  // Construct detector
  auto detector = getEntryBool("Geometry", "materialDecorator")
                      ? E320::buildDetector(gctx, materialDecorator)
                      : E320::buildDetector(gctx, nullptr);

  // Set up surface maps for later use
  std::unordered_map<Acts::GeometryIdentifier, const Acts::Surface*>
      gx2FitterSurfaceMap;
  std::unordered_set<Acts::GeometryIdentifier> alignmentFitSurfaces;
  std::unordered_set<Acts::GeometryIdentifier> initialTrackStateFitSurfaces;
  for (const auto& vol : detector->volumes()) {
    for (const auto& surf : vol->surfaces()) {
      const auto& geoId = surf->geometryId();
      if (geoId.sensitive() != 0u) {
        if (geoId.sensitive() >= goInst.tcParameters.front().geoId &&
            geoId.sensitive() <= goInst.tcParameters.back().geoId) {
          gx2FitterSurfaceMap[geoId] = surf;
          initialTrackStateFitSurfaces.insert(geoId);
          alignmentFitSurfaces.insert(geoId);
        }
      }
    }
  }

  // Initialize alignment store
  auto aStore = detail::makeAlignmentStore(gctx, detector.get());

  Acts::Vector3 globalShifts(0,
                             getEntryDouble("Geometry", "globalShiftY") * 1_mm,
                             getEntryDouble("Geometry", "globalShiftZ") * 1_mm);
  std::unordered_map<int, Acts::Vector3> localShifts{
      {10,
       Acts::Vector3(0_mm, getEntryDouble("Geometry", "localShiftY10") * 1_um,
                     getEntryDouble("Geometry", "localShiftZ10") * 1_um)},
      {12,
       Acts::Vector3(0_mm, getEntryDouble("Geometry", "localShiftY12") * 1_um,
                     getEntryDouble("Geometry", "localShiftZ12") * 1_um)},
      {14,
       Acts::Vector3(0_mm, getEntryDouble("Geometry", "localShiftY14") * 1_um,
                     getEntryDouble("Geometry", "localShiftZ14") * 1_um)},
      {16,
       Acts::Vector3(0_mm, getEntryDouble("Geometry", "localShiftY16") * 1_um,
                     getEntryDouble("Geometry", "localShiftZ16") * 1_um)},
      {18,
       Acts::Vector3(0_mm, getEntryDouble("Geometry", "localShiftY18") * 1_um,
                     getEntryDouble("Geometry", "localShiftZ18") * 1_um)}};
  Acts::Vector3 globalAngles(
      0_rad, 0_rad, getEntryDouble("Geometry", "globalAngleZ") * 1_mrad);
  std::unordered_map<int, Acts::Vector3> localAngles{
      {10, Acts::Vector3(0_rad, 0_rad,
                         getEntryDouble("Geometry", "localAngleZ10") * 1_mrad)},
      {12, Acts::Vector3(0_rad, 0_rad,
                         getEntryDouble("Geometry", "localAngleZ12") * 1_mrad)},
      {14, Acts::Vector3(0_rad, 0_rad,
                         getEntryDouble("Geometry", "localAngleZ14") * 1_mrad)},
      {16, Acts::Vector3(0_rad, 0_rad,
                         getEntryDouble("Geometry", "localAngleZ16") * 1_mrad)},
      {18,
       Acts::Vector3(0_rad, 0_rad,
                     getEntryDouble("Geometry", "localAngleZ18") * 1_mrad)}};
  aStore = detail::makeAlignmentStore(gctx, detector.get(), globalShifts,
                                      localShifts, globalAngles, localAngles);

  // Initialize alignment context
  AlignmentContext alignCtx(aStore);

  // Print alignment parameters
  Acts::GeometryContext defaultGctx;
  Acts::GeometryContext testCtx{alignCtx};
  for (auto& v : detector->volumes()) {
    for (auto& s : v->surfaces()) {
      if (s->geometryId().sensitive() != 0u) {
        std::cout << "-----------------------------------\n";
        std::cout << "SURFACE " << s->geometryId() << "\n";
        std::cout << "CENTER " << s->center(testCtx).transpose() << " -- "
                  << s->center(defaultGctx).transpose() << "\n";
        std::cout << "DELTA "
                  << (s->center(testCtx) - s->center(defaultGctx)).transpose() *
                         1e3
                  << "\n";
        std::cout << "NORMAL "
                  << s->normal(testCtx, s->center(testCtx),
                               Acts::Vector3::UnitY())
                         .transpose()
                  << " -- "
                  << s->normal(testCtx, s->center(defaultGctx),
                               Acts::Vector3::UnitY())
                         .transpose()
                  << "\n";
        std::cout << "ROTATION \n"
                  << s->transform(testCtx).rotation() << " -- \n"
                  << "\n"
                  << s->transform(defaultGctx).rotation() << "\n";

        std::cout << "EXTENT "
                  << s->polyhedronRepresentation(testCtx, 1000).extent()
                  << "\n -- \n"
                  << s->polyhedronRepresentation(defaultGctx, 1000).extent()
                  << "\n";
      }
    }
  }
  // Add alignment context to the geometry context
  gctx = Acts::GeometryContext{alignCtx};

  // --------------------------------------------------------------
  // The magnetic field setup

  auto field = E320::buildMagField(gctx);

  // --------------------------------------------------------------
  // Event reading

  // Mixed surface accessor
  SimpleSourceLink::SurfaceAccessor simpleSurfaceAccessor{detector.get()};
  ExtendedSourceLink::SurfaceAccessor extendedSurfaceAccessor{detector.get()};
  MixedSourceLinkSurfaceAccessor mixedSurfaceAccessor;
  mixedSurfaceAccessor.connect<&SimpleSourceLink::SurfaceAccessor::operator(),
                               SimpleSourceLink>(&simpleSurfaceAccessor);
  mixedSurfaceAccessor.connect<&ExtendedSourceLink::SurfaceAccessor::operator(),
                               ExtendedSourceLink>(&extendedSurfaceAccessor);

  // Mixed calibrator
  MixedSourceLinkCalibrator<KFFitterTrajectory> mixedCalibrator;
  mixedCalibrator.connect<&simpleSourceLinkCalibrator<KFFitterTrajectory>,
                          SimpleSourceLink>();
  mixedCalibrator.connect<
      &extendedSourceLinkBackwardsPhiCorrectionCalibrator<KFFitterTrajectory>,
      ExtendedSourceLink>();

  // Setup the sequencer
  Sequencer::Config seqCfg;
  seqCfg.skip = getEntrySizeT("Sequencer", "skip");
  seqCfg.events = getEntrySizeT("Sequencer", "events");
  seqCfg.numThreads = getEntrySizeT("Sequencer", "numThreads");
  seqCfg.trackFpes = getEntryBool("Sequencer", "trackFpes");
  seqCfg.logLevel = logLevel;
  Sequencer sequencer(seqCfg);

  sequencer.addContextDecorator(
      std::make_shared<GeometryContextDecorator>(aStore));

  // Add the sim data reader
  E320::E320RootTrackReader::Constraints readerConstraints{};
  readerConstraints.requireEpicsParity =
      getEntryBool("E320RootTrackReader", "requireEpicsParity");
  readerConstraints.requiredEpicsParity = E320::EpicsParity(
      getEntrySizeT("E320RootTrackReader", "requiredEpicsParity"));
  readerConstraints.minXCount =
      getEntryDouble("E320RootTrackReader", "minXCount");
  readerConstraints.maxXCount =
      getEntryDouble("E320RootTrackReader", "maxXCount");
  readerConstraints.minPredictedChi2 =
      getEntryDouble("E320RootTrackReader", "minPredictedChi2");
  readerConstraints.maxPredictedChi2 =
      getEntryDouble("E320RootTrackReader", "maxPredictedChi2");
  readerConstraints.minFilteredChi2 =
      getEntryDouble("E320RootTrackReader", "minFilteredChi2");
  readerConstraints.maxFilteredChi2 =
      getEntryDouble("E320RootTrackReader", "maxFilteredChi2");
  readerConstraints.minSmoothedChi2 =
      getEntryDouble("E320RootTrackReader", "minSmoothedChi2");
  readerConstraints.maxSmoothedChi2 =
      getEntryDouble("E320RootTrackReader", "maxSmoothedChi2");

  readerConstraints.minVertexEstLong =
      getEntryDouble("E320RootTrackReader", "minVertexEstLong");
  readerConstraints.maxVertexEstLong =
      getEntryDouble("E320RootTrackReader", "maxVertexEstLong");
  readerConstraints.minVertexEstShort =
      getEntryDouble("E320RootTrackReader", "minVertexEstShort");
  readerConstraints.maxVertexEstShort =
      getEntryDouble("E320RootTrackReader", "maxVertexEstShort");

  readerConstraints.minAbsMomentumEst =
      getEntryDouble("E320RootTrackReader", "minAbsMomentumEst");
  readerConstraints.maxAbsMomentumEst =
      getEntryDouble("E320RootTrackReader", "maxAbsMomentumEst");
  readerConstraints.maxClusterSize =
      getEntrySizeT("E320RootTrackReader", "maxClusterSize");

  const auto* residualsRanges =
      runCfg["E320RootTrackReader"]["smoothedResidualsRange"].as_array();
  for (auto it = residualsRanges->begin(); it != residualsRanges->end(); it++) {
    const auto& entry = *it->as_table();
    readerConstraints.smoothedResidualsRanges.insert(
        {entry["geoId"].value<std::size_t>().value(),
         {
             entry["minSmoothedResidualX"].value<double>().value(),
             entry["maxSmoothedResidualX"].value<double>().value(),
             entry["minSmoothedResidualY"].value<double>().value(),
             entry["maxSmoothedResidualY"].value<double>().value(),
         }});
  }

  E320::E320RootTrackReader::Config readerCfg;
  readerCfg.treeName = getEntryStr("E320RootTrackReader", "treeName");
  readerCfg.outputSourceLinks =
      getEntryStr("E320RootTrackReader", "outputSourceLinks");
  readerCfg.outputClusterMatrices =
      getEntryStr("E320RootTrackReader", "outputClusterMatrices");
  readerCfg.outputSeedsGuess =
      getEntryStr("E320RootTrackReader", "outputSeedsGuess");
  readerCfg.outputTrackParametersGuess =
      getEntryStr("E320RootTrackReader", "outputTrackParametersGuess");
  readerCfg.outputSeedsEst =
      getEntryStr("E320RootTrackReader", "outputSeedsEst");
  readerCfg.outputTrackParametersEst =
      getEntryStr("E320RootTrackReader", "outputTrackParametersEst");
  readerCfg.outputMagneticFieldParameters =
      getEntryStr("E320RootTrackReader", "outputMagneticFieldParameters");
  readerCfg.outputEventMetaData =
      getEntryStr("E320RootTrackReader", "outputEventMetaData");
  readerCfg.constraints = readerConstraints;
  readerCfg.mergeIntoOneEvent =
      getEntryBool("E320RootTrackReader", "mergeIntoOneEvent");
  readerCfg.backwards = getEntryBool("E320RootTrackReader", "backwards");

  std::string inDirTracks = getEntryStr("E320RootTrackReader", "inDirTracks");

  // Get the paths to the files in the directory
  for (const auto& entry : std::filesystem::directory_iterator(inDirTracks)) {
    if (!entry.is_regular_file() || entry.path().extension() != ".root") {
      continue;
    }
    std::string pathToFile = entry.path();
    readerCfg.filePaths.push_back(pathToFile);
  }

  // Add the reader to the sequencer
  sequencer.addReader(
      std::make_shared<E320::E320RootTrackReader>(readerCfg, logLevel));

  // --------------------------------------------------------------
  // Reference surface for sampling the track
  double halfX = std::numeric_limits<double>::max();
  double halfY = std::numeric_limits<double>::max();

  Acts::RotationMatrix3 refSurfToWorldRotationX =
      Acts::AngleAxis3(goInst.toWorldAngleX, Acts::Vector3::UnitX())
          .toRotationMatrix();
  Acts::RotationMatrix3 refSurfToWorldRotationY =
      Acts::AngleAxis3(goInst.toWorldAngleY, Acts::Vector3::UnitY())
          .toRotationMatrix();
  Acts::RotationMatrix3 refSurfToWorldRotationZ =
      Acts::AngleAxis3(goInst.toWorldAngleZ, Acts::Vector3::UnitZ())
          .toRotationMatrix();

  // Reestimation reference surface
  Acts::Transform3 reestimationRefSurfTransform = Acts::Transform3::Identity();
  reestimationRefSurfTransform.translation() =
      Acts::Vector3(goInst.ipTcDistance - 0.1_mm, 0, 0);
  // Acts::Vector3(goInst.ipTcDistance + 4 * goInst.interChipDistance + 1_mm, 0,
  // 0);
  reestimationRefSurfTransform.rotate(refSurfToWorldRotationX);
  reestimationRefSurfTransform.rotate(refSurfToWorldRotationY);
  reestimationRefSurfTransform.rotate(refSurfToWorldRotationZ);

  auto reestimationRefSurface = Acts::Surface::makeShared<Acts::PlaneSurface>(
      reestimationRefSurfTransform,
      std::make_shared<Acts::RectangleBounds>(halfX, halfY));

  Acts::GeometryIdentifier reestimationRefSurfaceGeoId;
  reestimationRefSurfaceGeoId.setExtra(1);
  reestimationRefSurface->assignGeometryId(reestimationRefSurfaceGeoId);

  // Tracking reference surface
  Acts::Transform3 trackingRefSurfaceTransform = Acts::Transform3::Identity();
  trackingRefSurfaceTransform.translation() = Acts::Vector3(
      goInst.dipoleCenterPrimary + goInst.dipoleHalfPrimary + 0.01_mm, 0, 0);
  // goInst.ipTcDistance + 4 * goInst.interChipDistance + 1_mm, 0, 0);
  trackingRefSurfaceTransform.rotate(refSurfToWorldRotationX);
  trackingRefSurfaceTransform.rotate(refSurfToWorldRotationY);
  trackingRefSurfaceTransform.rotate(refSurfToWorldRotationZ);

  auto trackingRefSurface = Acts::Surface::makeShared<Acts::PlaneSurface>(
      trackingRefSurfaceTransform,
      std::make_shared<Acts::RectangleBounds>(halfX, halfY));

  Acts::GeometryIdentifier trackingRefSurfaceGeoId;
  trackingRefSurfaceGeoId.setExtra(2);
  trackingRefSurface->assignGeometryId(trackingRefSurfaceGeoId);

  // --------------------------------------------------------------
  // Alignment

  // Initialize track fitter extension
  KFFitterGainUpdater alignmentKFUpdater;
  KFFitterMbfSmoother alignmentKFSmoother;

  Acts::KalmanFitterExtensions<KFFitterTrajectory> alignmentExtensions;
  // Add calibrator
  alignmentExtensions.calibrator
      .connect<&MixedSourceLinkCalibrator<KFFitterTrajectory>::operator()>(
          &mixedCalibrator);
  // Add the updater
  alignmentExtensions.updater
      .connect<&KFFitterGainUpdater::operator()<KFFitterTrajectory>>(
          &alignmentKFUpdater);
  // Add the smoother
  alignmentExtensions.smoother
      .connect<&KFFitterMbfSmoother::operator()<KFFitterTrajectory>>(
          &alignmentKFSmoother);
  // Add the surface accessor
  alignmentExtensions.surfaceAccessor
      .connect<&MixedSourceLinkSurfaceAccessor::operator()>(
          &mixedSurfaceAccessor);

  // GX2 fitter setup
  Acts::GeometryIdentifier gx2StartSurfaceGeoId;
  gx2StartSurfaceGeoId.setSensitive(goInst.tcParameters.front().geoId);

  StraightLineGX2Fitter::Config gx2FitterCfg{};
  gx2FitterCfg.primaryIdx = goInst.primaryIdx;
  gx2FitterCfg.longIdx = goInst.longIdx;
  gx2FitterCfg.shortIdx = goInst.shortIdx;
  gx2FitterCfg.startSurfaceGeoId = gx2StartSurfaceGeoId;
  gx2FitterCfg.surfaceMap = gx2FitterSurfaceMap;

  auto gx2Fitter = std::make_shared<StraightLineGX2Fitter>(gx2FitterCfg);

  // Covariance prior
  Acts::BoundVector trackOriginStdDevPrior;
  trackOriginStdDevPrior[Acts::eBoundLoc0] = 100_mm;
  trackOriginStdDevPrior[Acts::eBoundLoc1] = 100_mm;
  trackOriginStdDevPrior[Acts::eBoundPhi] = 10_degree;
  trackOriginStdDevPrior[Acts::eBoundTheta] = 10_degree;
  trackOriginStdDevPrior[Acts::eBoundQOverP] = 1 / 0.01_GeV;
  trackOriginStdDevPrior[Acts::eBoundTime] = 1_fs;
  Acts::BoundMatrix trackOriginCov =
      trackOriginStdDevPrior.cwiseProduct(trackOriginStdDevPrior).asDiagonal();

  // Track parameters estimator
  E320::E320TrackParametersEstimator::Config trackParametersEstimatorCfg{};
  trackParametersEstimatorCfg.gx2Fitter = gx2Fitter;
  trackParametersEstimatorCfg.referenceSurface = reestimationRefSurface.get();
  trackParametersEstimatorCfg.originCov =
      trackOriginStdDevPrior.cwiseProduct(trackOriginStdDevPrior).asDiagonal();

  trackParametersEstimatorCfg.nIterations =
      getEntrySizeT("E320TrackParametersEstimator", "nIterations");
  trackParametersEstimatorCfg.maxChi2 =
      getEntryDouble("E320TrackParametersEstimator", "maxChi2");
  trackParametersEstimatorCfg.propDirection =
      E320::E320TrackParametersEstimator::PropagationDirection(
          getEntryInt("E320TrackParametersEstimator", "propDirection"));

  auto trackParametersEstimator =
      std::make_shared<E320::E320TrackParametersEstimator>(
          trackParametersEstimatorCfg);

  // Alignment mask
  ActsAlignment::AlignmentMask alignmentMask =
      ActsAlignment::AlignmentMask::None;
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskCenter0")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Center0;
  }
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskCenter1")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Center1;
  }
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskCenter2")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Center2;
  }
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskRotation0")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Rotation0;
  }
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskRotation1")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Rotation1;
  }
  if (getEntryBool("ActsAlignmentFunction", "alignmentMaskRotation2")) {
    alignmentMask |= ActsAlignment::AlignmentMask::Rotation2;
  }

  // Alignment transform updater
  LocalAlignmentTransformUpdater::Config alignmentUpdaterCfg{};
  alignmentUpdaterCfg.alignmentStore = aStore;
  LocalAlignmentTransformUpdater alignmentUpdater(alignmentUpdaterCfg,
                                                  logLevel);

  // Alignment parameters solver
  LocalAlignmentParametersSolverSVD::Config alignmentSolverCfg{};
  alignmentSolverCfg.alignmentMask = alignmentMask;
  alignmentSolverCfg.maxSingularValueTol = getEntryDouble(
      "LocalAlignmentParametersSolverSVD", "maxSingularValueTol");
  alignmentSolverCfg.singularValueGapTol = getEntryDouble(
      "LocalAlignmentParametersSolverSVD", "singularValueGapTol");
  LocalAlignmentParametersSolverSVD alignmentSolver(alignmentSolverCfg,
                                                    logLevel);

  // Alignment function
  ActsAlignmentFunction::Config alignmentFunctionCfg;
  alignmentFunctionCfg.maxKFSteps =
      getEntrySizeT("ActsAlignmentFunction", "maxKFSteps");
  alignmentFunctionCfg.kfMaxStepSize =
      getEntryDouble("ActsAlignmentFunction", "kfMaxStepSize") * 1_mm;
  alignmentFunctionCfg.chi2ONdfCutOff =
      getEntryDouble("ActsAlignmentFunction", "chi2ONdfCutOff");
  alignmentFunctionCfg.deltaChi2ONdfCutOff = {
      getEntrySizeT("ActsAlignmentFunction", "deltaChi2ONdfCutOffNSteps"),
      getEntryDouble("ActsAlignmentFunction", "deltaChi2ONdfCutOffDelta")};
  alignmentFunctionCfg.maxAlignmentFitNumIt =
      getEntrySizeT("ActsAlignmentFunction", "maxAlignmentFitNumIt");
  alignmentFunctionCfg.nRefittingIt =
      getEntrySizeT("ActsAlignmentFunction", "nRefittingIt");
  alignmentFunctionCfg.detector = detector.get();
  alignmentFunctionCfg.magneticField = field;
  alignmentFunctionCfg.kfExtensions = alignmentExtensions;
  alignmentFunctionCfg.kfReferenceSurfaces = {trackingRefSurface.get()};
  alignmentFunctionCfg.alignmentMask = alignmentMask;
  alignmentFunctionCfg.trackParametersEstimator = trackParametersEstimator;

  alignmentFunctionCfg.alignmentParametersSolver.connect<
      &LocalAlignmentParametersSolverSVD::calculateAlignmentParameters>(
      &alignmentSolver);

  alignmentFunctionCfg.alignmentTransformUpdater
      .connect<&LocalAlignmentTransformUpdater::updateAlignmentParameters>(
          &alignmentUpdater);

  for (auto& det : detector->detectorElements()) {
    const auto& surface = det->surface();
    const auto& geoId = surface.geometryId().sensitive();
    if (geoId != 0u &&
        surface.geometryId().sensitive() > goInst.tcParameters.front().geoId &&
        surface.geometryId().sensitive() < goInst.tcParameters.back().geoId) {
      alignmentFunctionCfg.alignedDetElements.push_back(det.get());
    }
  }

  auto alignmentFunction =
      std::make_shared<ActsAlignmentFunction>(alignmentFunctionCfg);

  // // Alignment function
  // E320::E320MinuitLocalAlignmentFunction::Config alignmentFunctionCfg;
  // alignmentFunctionCfg.detector = detector.get();
  // alignmentFunctionCfg.magneticField = field;
  // alignmentFunctionCfg.alignmentStore = aStore;
  // alignmentFunctionCfg.kfExtensions = alignmentExtensions;
  // alignmentFunctionCfg.kfReferenceSurface = trackingRefSurface.get();
  // alignmentFunctionCfg.maxKFSteps = 100000;
  // alignmentFunctionCfg.kfMaxStepSize = 100_mm;
  // alignmentFunctionCfg.trackParametersEstimator = trackParametersEstimator;
  // alignmentFunctionCfg.initialPars = Acts::ActsVector<12>::Zero();
  // alignmentFunctionCfg.initialParSteps =
  //     Acts::ActsVector<9>(10e-3, 10e-3, 1e-3, 10e-3, 10e-3, 1e-3, 10e-3,
  //     10e-3,
  //                          1e-3);
  // // 10e-3, 10e-3, 1e-3, 10e-3, 10e-3, 1e-3);
  // alignmentFunctionCfg.parLowBounds = Acts::ActsVector<9>(
  //     -5e-1, -5e-1, -1e-2, -5e-1, -5e-1, -1e-2, -5e-1, -5e-1, -1e-2);
  /// /  -5e-1,
  /// /      -5e-1, -1e-2, -5e-1, -5e-1, -1e-2);
  // alignmentFunctionCfg.parHighBounds =
  //     Acts::ActsVector<9>(5e-1, 5e-1, 1e-2, 5e-1, 5e-1, 1e-2, 5e-1, 5e-1,
  //     1e-2);
  //                          // 5e-1, 5e-1, 1e-2, 5e-1, 5e-1, 1e-2);
  // alignmentFunctionCfg.upLevel = 0.5;

  // for (auto& det : detector->detectorElements()) {
  //   const auto& surface = det->surface();
  //   const auto& geoId = surface.geometryId().sensitive();
  //   if (geoId != 0u &&
  //       surface.geometryId().sensitive() > goInst.tcParameters.front().geoId
  //       && surface.geometryId().sensitive() <
  //       goInst.tcParameters.back().geoId) {
  //     alignmentFunctionCfg.alignedDetElements.push_back(det.get());
  //   }
  // }

  // auto alignmentFunction =
  //     std::make_shared<E320::E320MinuitLocalAlignmentFunction>(
  //         alignmentFunctionCfg, logLevel);

  // Alignment algorithm
  E320::E320AlignmentAlgorithm::Config alignmentCfg;
  alignmentCfg.inputSourceLinks =
      getEntryStr("E320AlignmentAlgorithm", "inputSourceLinks");
  alignmentCfg.inputTrackCandidates =
      getEntryStr("E320AlignmentAlgorithm", "inputTrackCandidates");
  alignmentCfg.inputTrackParameters =
      getEntryStr("E320AlignmentAlgorithm", "inputTrackParameters");
  alignmentCfg.inputMagneticFieldParameters =
      getEntryStr("E320AlignmentAlgorithm", "inputMagneticFieldParameters");
  alignmentCfg.outputAlignmentParameters =
      getEntryStr("E320AlignmentAlgorithm", "outputAlignmentParameters");
  alignmentCfg.outputTrackParameters =
      getEntryStr("E320AlignmentAlgorithm", "outputTrackParameters");
  alignmentCfg.alignmentFunction = alignmentFunction;
  alignmentCfg.alignmentFitSurfaces = alignmentFitSurfaces;
  alignmentCfg.initialTrackStateFitSurfaces = initialTrackStateFitSurfaces;

  auto E320alignmentAlgorithm =
      std::make_shared<E320::E320AlignmentAlgorithm>(alignmentCfg, logLevel);
  sequencer.addAlgorithm(E320alignmentAlgorithm);

  // --------------------------------------------------------------
  // Track fitting
  KFFitterGainUpdater kfUpdater;
  KFFitterMbfSmoother kfSmoother;

  // Initialize track fitter extensions
  Acts::KalmanFitterExtensions<KFFitterTrajectory> kfExtensions;
  // Add calibrator
  kfExtensions.calibrator
      .connect<&MixedSourceLinkCalibrator<KFFitterTrajectory>::operator()>(
          &mixedCalibrator);
  // Add the updater
  kfExtensions.updater
      .connect<&KFFitterGainUpdater::operator()<KFFitterTrajectory>>(
          &kfUpdater);
  // Add the smoother
  kfExtensions.smoother
      .connect<&KFFitterMbfSmoother::operator()<KFFitterTrajectory>>(
          &kfSmoother);
  // Add the surface accessor
  kfExtensions.surfaceAccessor
      .connect<&MixedSourceLinkSurfaceAccessor::operator()>(
          &mixedSurfaceAccessor);

  Navigator::Config navigatorCfg;
  navigatorCfg.detector = detector.get();
  navigatorCfg.resolvePassive = false;
  navigatorCfg.resolveMaterial = true;
  navigatorCfg.resolveSensitive = true;
  Navigator kfNavigator(navigatorCfg,
                        Acts::getDefaultLogger("DetectorNavigator", logLevel));

  Stepper kfStepper(std::move(field));
  auto kfPropagator =
      Propagator(std::move(kfStepper), std::move(kfNavigator),
                 Acts::getDefaultLogger("Propagator", logLevel));

  const auto fitter = KFFitter(
      kfPropagator, Acts::getDefaultLogger("DetectorKalmanFilter", logLevel));

  // Add the track fitting algorithm to the sequencer
  E320::E320KFTrackFittingAlgorithm::Config fitterCfg{
      .inputTrackCandidates =
          getEntryStr("E320KFTrackFittingAlgorithm", "inputTrackCandidates"),
      .inputTrackParameters =
          getEntryStr("E320KFTrackFittingAlgorithm", "inputTrackParameters"),
      .inputSourceLinks =
          getEntryStr("E320KFTrackFittingAlgorithm", "inputSourceLinks"),
      .inputMagneticFieldParameters = getEntryStr(
          "E320KFTrackFittingAlgorithm", "inputMagneticFieldParameters"),
      .outputTrackContainer =
          getEntryStr("E320KFTrackFittingAlgorithm", "outputTrackContainer"),
      .outputTracks =
          getEntryStr("E320KFTrackFittingAlgorithm", "outputTracks"),
      .fitter = fitter,
      .maxSteps = getEntrySizeT("E320KFTrackFittingAlgorithm", "maxSteps"),
      .stepTolerance =
          getEntryDouble("E320KFTrackFittingAlgorithm", "stepTolerance"),
      .maxStepSize =
          getEntryDouble("E320KFTrackFittingAlgorithm", "maxStepSize") * 1_mm,
      .nMaxKFIterations =
          getEntrySizeT("E320KFTrackFittingAlgorithm", "nMaxKFIterations"),
      .qOverPTolerance =
          getEntryDouble("E320KFTrackFittingAlgorithm", "qOverPTolerance") *
          1_e / 1_GeV,
      .kfExtensions = kfExtensions,
      .referenceSurfaces = {trackingRefSurface.get()},
      .mctxMagneticFields =
          getEntryBool("E320KFTrackFittingAlgorithm", "mctxMagneticFields")};

  sequencer.addAlgorithm(
      std::make_shared<E320::E320KFTrackFittingAlgorithm>(fitterCfg, logLevel));

  // --------------------------------------------------------------
  // Event write out

  // Fitted track writer
  E320::E320RootTrackWriter::Config trackWriterCfg;
  trackWriterCfg.surfaceAccessor
      .connect<&MixedSourceLinkSurfaceAccessor::operator()>(
          &mixedSurfaceAccessor);
  trackWriterCfg.inputTrackContainer =
      getEntryStr("E320RootTrackWriter", "inputTrackContainer");
  trackWriterCfg.inputTracks =
      getEntryStr("E320RootTrackWriter", "inputTracks");
  trackWriterCfg.inputTrackParametersGuesses =
      getEntryStr("E320RootTrackWriter", "inputTrackParametersGuesses");
  trackWriterCfg.inputClusterMatrices =
      getEntryStr("E320RootTrackWriter", "inputClusterMatrices");
  trackWriterCfg.inputMagneticFieldParameters =
      getEntryStr("E320RootTrackWriter", "inputMagneticFieldParameters");
  trackWriterCfg.inputEventMetaData =
      getEntryStr("E320RootTrackWriter", "inputEventMetaData");
  trackWriterCfg.treeName = getEntryStr("E320RootTrackWriter", "treeName");
  trackWriterCfg.filePath = getEntryStr("E320RootTrackWriter", "filePath");
  trackWriterCfg.mctxMagneticFields =
      getEntryBool("E320RootTrackWriter", "mctxMagneticFields");

  sequencer.addWriter(
      std::make_shared<E320::E320RootTrackWriter>(trackWriterCfg, logLevel));

  // Alignment parameters writer
  AlignmentParametersWriter::Config alignmentWriterCfg;
  alignmentWriterCfg.inputAlignmentResults =
      getEntryStr("AlignmentParametersWriter", "inputAlignmentResults");
  alignmentWriterCfg.treeName =
      getEntryStr("AlignmentParametersWriter", "treeName");
  alignmentWriterCfg.filePath =
      getEntryStr("AlignmentParametersWriter", "filePath");

  sequencer.addWriter(std::make_shared<AlignmentParametersWriter>(
      alignmentWriterCfg, logLevel));

  sequencer.run();

  for (auto& v : detector->volumes()) {
    for (auto& s : v->surfaces()) {
      if (s->geometryId().sensitive() != 0u) {
        std::cout << "-----------------------------------\n";
        std::cout << "SURFACE " << s->geometryId() << "\n";
        std::cout << "CENTER " << s->center(gctx).transpose() << " -- "
                  << s->center(Acts::GeometryContext()).transpose() << "\n";
        std::cout << "DELTA "
                  << (s->center(testCtx) - s->center(Acts::GeometryContext()))
                             .transpose() *
                         1e3
                  << "\n";

        std::cout << "NORMAL "
                  << s->normal(gctx, s->center(gctx), Acts::Vector3::UnitY())
                         .transpose()
                  << " -- "
                  << s->normal(Acts::GeometryContext(),
                               s->center(Acts::GeometryContext()),
                               Acts::Vector3::UnitY())
                         .transpose()
                  << "\n";
        std::cout << "ROTATION \n"
                  << s->transform(gctx).rotation() << " -- \n"
                  << "\n"
                  << s->transform(Acts::GeometryContext()).rotation() << "\n";
        std::cout << "EXTENT "
                  << s->polyhedronRepresentation(gctx, 1000).extent()
                  << "\n -- \n"
                  << s->polyhedronRepresentation(Acts::GeometryContext(), 1000)
                         .extent()
                  << "\n";
      }
    }
  }

  return 0;
}
