#include "TrackingPipeline/Io/E320RootDataReader.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/EventData/ParticleHypothesis.hpp"
#include "Acts/EventData/SourceLink.hpp"

#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>

#include "TrackingPipeline/EventData/ClusterMatrix.hpp"
#include "TrackingPipeline/EventData/SimpleSourceLink.hpp"
#include "TrackingPipeline/Infrastructure/ProcessCode.hpp"
#include "TrackingPipeline/MagneticField/E320MagneticFieldStore.hpp"

E320::E320RootDataReader::E320RootDataReader(const Config& config,
                                             Acts::Logging::Level level)
    : IReader(),
      m_cfg(config),
      m_logger(Acts::getDefaultLogger(name(), level)) {
  if (m_cfg.filePaths.empty()) {
    throw std::invalid_argument("Missing input filenames");
  }
  if (m_cfg.treeName.empty()) {
    throw std::invalid_argument("Missing tree name");
  }

  if (m_cfg.filePaths.size() == 1) {
    m_file = new TFile(m_cfg.filePaths.at(0).c_str());
    m_tree = m_file->Get<TTree>(m_cfg.treeName.c_str());
  } else {
    m_chainOwner = new TChain(m_cfg.treeName.c_str());
    // Add the files to the chain
    for (const auto& path : m_cfg.filePaths) {
      m_chainOwner->Add(path.c_str());
    }
    m_tree = dynamic_cast<TTree*>(m_chainOwner);
  }

  m_outputSourceLinks.initialize(m_cfg.outputSourceLinks);
  m_outputClusterMatrices.initialize(m_cfg.outputClusterMatrices);
  m_outputDetSourceLinksIndices.initialize(m_cfg.outputDetSourceLinkIndices);
  m_outputConstraintSourceLinksIndices.initialize(
      m_cfg.outputConstraintSourceLinkIndices);
  m_outputEventMetaData.initialize(m_cfg.outputEventMetaData);

  // Set eventId branch
  m_tree->SetBranchAddress("eventId", &m_eventId);
  if (m_tree->GetBranch("eventId") == nullptr) {
    throw std::invalid_argument("Missing eventId branch");
  }
  m_tree->SetBranchStatus("eventId", true);
  auto nEntries = static_cast<std::size_t>(m_tree->GetEntries());

  // Add the first entry
  m_tree->GetEntry(0);
  m_eventMap.emplace_back(m_eventId, 0, 0);

  // Go through all entries and store the position of the events
  for (std::size_t i = 0; i < nEntries; ++i) {
    m_tree->GetEntry(i);
    if (m_eventId != std::get<0>(m_eventMap.back())) {
      std::get<2>(m_eventMap.back()) = i;
      m_eventMap.emplace_back(m_eventId, i, i);
    }
    if (i == nEntries - 1) {
      std::get<2>(m_eventMap.back()) = nEntries;
    }
  }

  // Sort by event id
  std::ranges::sort(m_eventMap, [](const auto& a, const auto& b) {
    return std::get<0>(a) < std::get<0>(b);
  });

  //------------------------------------------------------------------
  // Set the rest of the branches

  // Detector event
  m_tree->SetBranchAddress(m_cfg.eventKey.c_str(), &m_detEvent);

  // Estimated orbit position at the reference
  m_tree->SetBranchAddress("orbitReferencePositionEst",
                           &m_orbitReferencePositionEst);

  // Estimated orbit momentum at the reference
  m_tree->SetBranchAddress("orbitReferenceMomentumEst",
                           &m_orbitReferenceMomentumEst);

  // Estimated orbit fit covariance at the reference
  m_tree->SetBranchAddress("orbitReferenceCov", &m_orbitReferenceCov);

  // Beam bunch covariance at the reference
  m_tree->SetBranchAddress("orbitReferenceBeamBunchCov",
                           &m_orbitReferenceBeamBunchCov);

  // Estimated orbit covariance due to the alignment uncertainty
  m_tree->SetBranchAddress("orbitReferenceAlignmentCov",
                           &m_orbitReferenceAlignmentCov);

  // Estimated orbit covariance due to gradient-dependent mismodeling
  m_tree->SetBranchAddress("orbitReferenceGradientSystematicCov",
                           &m_orbitReferenceGradientSystematicCov);

  // Estimated orbit shifts for different alignment samples
  m_tree->SetBranchAddress("orbitReferenceAlignmentSampleShifts",
                           &m_orbitReferenceAlignmentSampleShifts);

  // Estimated orbit covariance due to the alignment sample uncertainty
  m_tree->SetBranchAddress("orbitReferenceAlignmentSampleCov",
                           &m_orbitReferenceAlignmentSampleCov);

  // Orbit fit chi2
  m_tree->SetBranchAddress("orbitReferenceFitChi2Est",
                           &m_orbitReferenceFitChi2Est);

  //------------------------------------------------------------------
  // Initialize geometry ids
  const auto& goInst = *E320::GeometryOptions::instance();
  m_geoIdMap = {{0, goInst.tcParameters.at(4).geoId},
                {2, goInst.tcParameters.at(3).geoId},
                {4, goInst.tcParameters.at(2).geoId},
                {6, goInst.tcParameters.at(1).geoId},
                {8, goInst.tcParameters.at(0).geoId},
                {3156, goInst.bpm0Parameters.geoId},
                {3218, goInst.bpm1Parameters.geoId},
                {3265, goInst.bpm2Parameters.geoId},
                {3315, goInst.bpm3Parameters.geoId}};
  m_orbitReferenceSurfaceGeoId.setSensitive(goInst.ipSurfaceParameters.geoId);
  if (m_orbitReferenceSurfaceGeoId.sensitive() >= m_cfg.minGeoId &&
      m_orbitReferenceSurfaceGeoId.sensitive() <= m_cfg.maxGeoId &&
      m_cfg.ipMeasurementBuilder == nullptr) {
    throw std::invalid_argument("Missing IP measurement builder");
  }

  // Initialize measurement error map
  m_allpixErrors = goInst.allpixErrors;

  ACTS_DEBUG("Event range: " << availableEvents().first << " - "
                             << availableEvents().second);
}

std::pair<std::size_t, std::size_t> E320::E320RootDataReader::availableEvents()
    const {
  return {std::get<0>(m_eventMap.front()), std::get<0>(m_eventMap.back()) + 1};
}

ProcessCode E320::E320RootDataReader::read(const AlgorithmContext& ctx) {
  auto it = std::ranges::find_if(m_eventMap, [&](const auto& a) {
    return std::get<0>(a) == ctx.eventNumber;
  });

  if (it == m_eventMap.end()) {
    // Explicitly warn if it happens for the first or last event as that might
    // indicate a human error
    if ((ctx.eventNumber == availableEvents().first) ||
        (ctx.eventNumber == availableEvents().second - 1)) {
      ACTS_WARNING("Reading empty event: " << ctx.eventNumber);
    } else {
      ACTS_DEBUG("Reading empty event: " << ctx.eventNumber);
    }

    m_outputSourceLinks(ctx, {});
    m_outputClusterMatrices(ctx, {});
    m_outputDetSourceLinksIndices(ctx, {});
    m_outputConstraintSourceLinksIndices(ctx, {});
    m_outputEventMetaData(ctx, {});

    // Return success flag
    return ProcessCode::SUCCESS;
  }

  // Lock the mutex
  std::lock_guard<std::mutex> lock(m_read_mutex);

  const auto& goInst = *E320::GeometryOptions::instance();

  ACTS_DEBUG("Reading event: " << std::get<0>(*it)
                               << " stored in entries: " << std::get<1>(*it)
                               << " - " << std::get<2>(*it));

  // Create the measurements
  std::vector<Acts::SourceLink> sourceLinks{};
  ClusterMatrixSet clusterMatrices{};
  std::vector<std::size_t> detSourceLinksIndices{};
  std::vector<std::size_t> constraintSourceLinkIndices{};
  EventMetaData eventMetaData{};

  std::size_t eventId = std::get<0>(*it);
  Acts::GeometryIdentifier geoId;
  for (auto entry = std::get<1>(*it); entry < std::get<2>(*it); entry++) {
    m_tree->GetEntry(entry);

    if (m_eventId % 40 != 0) {
      continue;
    }

    eventMetaData = EventMetaData{.eudaqTrgN = m_detEvent->trgN,
                                  .eudaqDAQNumber = m_detEvent->runNumber,
                                  .eudaqRunStartTs = m_detEvent->tsBegin,
                                  .eudaqRunEndTs = m_detEvent->tsEnd,
                                  .epicsParity = m_detEvent->epicsParity,
                                  .epicsPulseId = m_detEvent->epicsPID,
                                  .epicsDAQNumber = m_detEvent->epicsDAQNumber};
    if (m_cfg.requireEpicsParity &&
        m_detEvent->epicsParity != m_cfg.requiredEpicsParity) {
      m_outputSourceLinks(ctx, {});
      m_outputClusterMatrices(ctx, {});
      m_outputDetSourceLinksIndices(ctx, {});
      m_outputConstraintSourceLinksIndices(ctx, {});
      m_outputEventMetaData(ctx, std::move(eventMetaData));

      // Return success flag
      return ProcessCode::SUCCESS;
    }

    for (const auto& staveEv : m_detEvent->staveEventBuffer) {
      for (const auto& chipEv : staveEv.chipEventBuffer) {
        int sensitiveId = m_geoIdMap.at(chipEv.chipId);
        if (sensitiveId < m_cfg.minGeoId || sensitiveId > m_cfg.maxGeoId) {
          continue;
        }

        // Apply the Geometry ID convention
        geoId.setSensitive(sensitiveId);

        for (const auto& [hitX, hitY, sizeX, sizeY, size, pixels] :
             chipEv.hits) {
          ClusterMatrix pixelMatrix(pixels, m_cfg.maxClusterSize);
          std::size_t matrixShapeId = pixelMatrix.shapeId();
          clusterMatrices.push_back(pixelMatrix);

          Acts::Vector2 hitLoc{
              (hitX + 0.5) * goInst.pixelHalfX * 2 - goInst.chipHalfX,
              -(hitY + 0.5) * goInst.pixelHalfY * 2 + goInst.chipHalfY};

          Acts::Vector3 hitGlob = m_cfg.surfaceMap.at(geoId)->localToGlobal(
              ctx.geoContext, hitLoc, Acts::Vector3::UnitX());

          // Estimate error from the cluster size
          Acts::Vector2 stdDev = Acts::Vector2::Zero();
          if (m_cfg.measurementErrorModel == MeasurementErrorModel::Uniform) {
            stdDev =
                Acts::Vector2(2 * goInst.pixelHalfX / std::sqrt(12 * size),
                              2 * goInst.pixelHalfY / std::sqrt(12 * size));
          } else if (m_cfg.measurementErrorModel ==
                     MeasurementErrorModel::Allpix2) {
            auto [resX, resY] = m_allpixErrors.at(size);
            stdDev = Acts::Vector2(resX, resY);
          } else {
            throw std::runtime_error("Unknown measurement error model");
          }
          Acts::SquareMatrix2 cov = stdDev.cwiseProduct(stdDev).asDiagonal();

          // Fill the measurement
          SimpleSourceLink ssl(hitLoc, hitGlob, cov, geoId, eventId,
                               sourceLinks.size());
          detSourceLinksIndices.push_back(sourceLinks.size());
          sourceLinks.push_back(Acts::SourceLink(ssl));
        }
      }
    }
    if (detSourceLinksIndices.size() > m_cfg.maxOccupancy) {
      m_outputSourceLinks(ctx, {});
      m_outputClusterMatrices(ctx, {});
      m_outputDetSourceLinksIndices(ctx, {});
      m_outputConstraintSourceLinksIndices(ctx, {});
      m_outputEventMetaData(ctx, std::move(eventMetaData));

      // Return success flag
      return ProcessCode::SUCCESS;
    }

    if (m_orbitReferenceSurfaceGeoId.sensitive() < m_cfg.minGeoId ||
        m_orbitReferenceSurfaceGeoId.sensitive() > m_cfg.maxGeoId) {
      continue;
    }
    // Include the orbit measurement
    const auto* orbitRefSurface =
        m_cfg.surfaceMap.at(m_orbitReferenceSurfaceGeoId);

    Acts::Vector3 orbitHitGlobal(m_orbitReferencePositionEst->X(),
                                 m_orbitReferencePositionEst->Y(),
                                 m_orbitReferencePositionEst->Z());
    orbitHitGlobal(goInst.primaryIdx) =
        orbitRefSurface->center(ctx.geoContext)(goInst.primaryIdx);
    Acts::Vector2 orbitHitLoc =
        orbitRefSurface
            ->globalToLocal(ctx.geoContext, orbitHitGlobal,
                            Acts::Vector3::UnitX())
            .value();

    TVector3 onSurfaceDirection = m_orbitReferenceMomentumEst->Vect();
    onSurfaceDirection *= 1.0 / onSurfaceDirection.Mag();
    if (m_cfg.backwards) {
      onSurfaceDirection *= -1;
    }

    Acts::ActsVector<ExtendedLocalSize> measLoc(
        orbitHitLoc.x(), orbitHitLoc.y(), onSurfaceDirection.Phi(),
        onSurfaceDirection.Theta());

    Acts::ActsVector<ExtendedGlobalSize> measGlob(
        orbitHitGlobal.x(), orbitHitGlobal.y(), orbitHitGlobal.z(),
        onSurfaceDirection.X(), onSurfaceDirection.Y(), onSurfaceDirection.Z());

    IIPMeasurementBuilder::InputParameters ipPars;
    ipPars.orbitMeasLoc = measLoc;
    ipPars.orbitMeasGlob = measGlob;
    ipPars.beamEnergy = m_cfg.beamEnergy;

    // Quad triplet focusing energy as the positron energy estimate
    ipPars.positronEnergyEst = goInst.quadTripletFocusingEnergy;
    if (ctx.magFieldContext.hasValue()) {
      const auto& store = std::dynamic_pointer_cast<E320MagneticFieldStore>(
          ctx.magFieldContext.get<std::shared_ptr<MagneticFieldStore>&>());
      ipPars.positronEnergyEst = store->quadTripletFocusingEnergy;
    }
    for (std::size_t n = 0; n < 4; n++) {
      for (std::size_t m = 0; m < 4; m++) {
        ipPars.orbitFitCov(n, m) = (*m_orbitReferenceCov)(n, m);
        ipPars.orbitBeamBunchCov(n, m) = (*m_orbitReferenceBeamBunchCov)(n, m);
        ipPars.orbitAlignmentFitCov(n, m) =
            (*m_orbitReferenceAlignmentCov)(n, m);
        ipPars.orbitGradientSystematicCov(n, m) =
            (*m_orbitReferenceGradientSystematicCov)(n, m);
        ipPars.orbitAlignmentSampleCov(n, m) =
            (*m_orbitReferenceAlignmentSampleCov)(n, m);
      }
    }
    IIPMeasurementBuilder::Result ipMeas =
        m_cfg.ipMeasurementBuilder->getIPMeasurement(ipPars);
    if (m_cfg.backwards) {
      Acts::SquareMatrix4 backwardsJac =
          Acts::Vector4(1, 1, 1, -1).asDiagonal();
      ipMeas.measCov = backwardsJac * ipMeas.measCov * backwardsJac.transpose();
    }

    ExtendedSourceLink esl(ipMeas.measLoc, ipMeas.measGlob, ipMeas.measCov,
                           m_orbitReferenceSurfaceGeoId, eventId,
                           sourceLinks.size(), m_cfg.backwards);
    constraintSourceLinkIndices.push_back(sourceLinks.size());
    sourceLinks.push_back(Acts::SourceLink(esl));
  }

  ACTS_DEBUG("Sending " << sourceLinks.size() << " source links");
  ACTS_DEBUG("Sending " << detSourceLinksIndices.size()
                        << " det source link indices");
  ACTS_DEBUG("Sending " << constraintSourceLinkIndices.size()
                        << " constraint source link indices");
  m_outputSourceLinks(ctx, std::move(sourceLinks));
  m_outputClusterMatrices(ctx, std::move(clusterMatrices));
  m_outputDetSourceLinksIndices(ctx, std::move(detSourceLinksIndices));
  m_outputConstraintSourceLinksIndices(ctx,
                                       std::move(constraintSourceLinkIndices));
  m_outputEventMetaData(ctx, std::move(eventMetaData));

  // Return success flag
  return ProcessCode::SUCCESS;
}

E320::AlFoilPairProductionMeasurementBuilder::
    AlFoilPairProductionMeasurementBuilder(const Config& config)
    : m_cfg(config) {
  if (m_cfg.foilThickness <= 0) {
    throw std::invalid_argument("Non-positive foil thickness");
  }
  if (m_cfg.positronEnergyRelHalfWidth < 0 ||
      m_cfg.positronEnergyRelHalfWidth >= 1) {
    throw std::invalid_argument(
        "Relative positron energy half-width outside of [0, 1)");
  }
}

E320::E320RootDataReader::IIPMeasurementBuilder::Result
E320::AlFoilPairProductionMeasurementBuilder::getIPMeasurement(
    const InputParameters& pars) {
  using namespace Acts::UnitLiterals;

  // Al radiation length (PDG Atomic and Nuclear Properties)
  constexpr double alRadiationLength = 88.97_mm;

  // Emission angle scale of G4ModifiedTsai: per-plane variance
  // of the emission angle is (a1 m / E)^2
  constexpr double tsaiA1 = 1.6;

  // Highland formula scale (PDG Passage of particles through matter)
  constexpr double highlandScale = 13.6_MeV;
  constexpr double highlandLogCoef = 0.038;

  double electronMass = Acts::ParticleHypothesis::electron().mass();

  // <1/E^2> of the positron energy uniformly distributed
  // in [E (1 - r), E (1 + r)]
  double positronEnergyMin =
      pars.positronEnergyEst * (1 - m_cfg.positronEnergyRelHalfWidth);
  double positronEnergyMax =
      pars.positronEnergyEst * (1 + m_cfg.positronEnergyRelHalfWidth);
  double invPositronEnergy2 = 1 / (positronEnergyMin * positronEnergyMax);

  double invBeamEnergy2 = 1 / (pars.beamEnergy * pars.beamEnergy);

  // Bremsstrahlung (beam energy) and pair opening (positron energy) angles
  double emissionScale2 = tsaiA1 * tsaiA1 * electronMass * electronMass;

  // Multiple scattering of the beam electron before the bremsstrahlung
  // and of the positron after the conversion, both over the mean path
  // of foilThickness / 3
  double foilRadLengths = m_cfg.foilThickness / alRadiationLength;
  double highlandFactor =
      highlandScale * (1 + highlandLogCoef * std::log(foilRadLengths));
  double scatteringScale2 =
      highlandFactor * highlandFactor * foilRadLengths / 3;

  // Per-plane angular variance
  double angleVar = (emissionScale2 + scatteringScale2) *
                    (invPositronEnergy2 + invBeamEnergy2);

  // Transverse angles to the bound angles
  double sinTheta = std::sin(pars.orbitMeasLoc[Acts::eBoundTheta]);
  Acts::SquareMatrix4 processCov = Acts::SquareMatrix4::Zero();
  processCov(Acts::eBoundPhi, Acts::eBoundPhi) =
      angleVar / (sinTheta * sinTheta);
  processCov(Acts::eBoundTheta, Acts::eBoundTheta) = angleVar;

  Acts::SquareMatrix4 orbitMeasCov =
      pars.orbitFitCov + pars.orbitBeamBunchCov + pars.orbitAlignmentFitCov +
      pars.orbitGradientSystematicCov + pars.orbitAlignmentSampleCov;

  Result result;
  result.measLoc = pars.orbitMeasLoc;
  result.measGlob = pars.orbitMeasGlob;
  result.measCov = orbitMeasCov + processCov;
  return result;
}
