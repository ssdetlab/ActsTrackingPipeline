#include "TrackingPipeline/Alignment/E320MinuitGlobalAlignmentFunction.hpp"

#include "Acts/Definitions/Algebra.hpp"
#include "Acts/Utilities/Logger.hpp"

#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>

#include <Eigen/Core>

#include "Minuit2/FunctionMinimum.h"
#include "Minuit2/MnHesse.h"
#include "Minuit2/MnMinos.h"
#include "Minuit2/MnUserParameters.h"
#include "TrackingPipeline/Alignment/AlignmentContext.hpp"
#include "TrackingPipeline/MagneticField/E320MagneticFieldStore.hpp"

E320::E320MinuitGlobalAlignmentFunction::MinuitAlignmentFunctionImpl::
    MinuitAlignmentFunctionImpl(const Options& opt, Acts::Logging::Level level)
    : m_opt(opt),
      m_logger(Acts::getDefaultLogger("MinuitAlignmentFunctionImpl", level)) {
  // Initialize internal state
  m_state = std::make_unique<State>();

  // Compute detector COM
  m_com = Acts::Vector3::Zero();
  for (const auto* element : m_opt.functionCfg.alignedDetElements) {
    const auto& surf = element->surface();
    m_com += surf.center(m_opt.gctx);
  }
  m_com /= m_opt.functionCfg.alignedDetElements.size();

  for (const auto& element : m_opt.functionCfg.alignedDetElements) {
    const auto& surf = element->surface();
    m_leverArms[surf.geometryId()] = surf.center(m_opt.gctx) - m_com;
  }

  // Store nominal alignment parameters
  auto nominalAlignmentStore = *m_opt.functionCfg.alignmentStore;
  m_nominalGctx = Acts::GeometryContext(AlignmentContext(
      std::make_shared<AlignmentStore>(nominalAlignmentStore)));
}

const E320::E320MinuitGlobalAlignmentFunction::MinuitAlignmentFunctionImpl::
    State&
    E320::E320MinuitGlobalAlignmentFunction::MinuitAlignmentFunctionImpl::
        state() const {
  return *m_state;
}

double
E320::E320MinuitGlobalAlignmentFunction::MinuitAlignmentFunctionImpl::Up()
    const {
  return m_opt.functionCfg.upLevel;
}

double E320::E320MinuitGlobalAlignmentFunction::MinuitAlignmentFunctionImpl::
operator()(const std::vector<double>& pars) const {
  // Initialize KF options
  auto propOptions = KFFitterPropagatorOptions(m_opt.gctx, m_opt.mctx);
  propOptions.maxSteps = m_opt.functionCfg.maxKFSteps;
  propOptions.stepping.stepTolerance = m_opt.functionCfg.kfStepTolerance;
  propOptions.stepping.maxStepSize = m_opt.functionCfg.kfMaxStepSize;

  auto kfOptions = Acts::KalmanFitterOptions(
      m_opt.gctx, m_opt.mctx, m_opt.cctx, m_opt.functionCfg.kfExtensions,
      propOptions);
  kfOptions.referenceSurfaces = m_opt.functionCfg.kfReferenceSurfaces;

  double dy = pars.at(0);
  double dz = pars.at(1);
  double dThetaZ = pars.at(2);
  double dThetaY = pars.at(3);

  ACTS_INFO("-----------------------------------------");
  ACTS_INFO("dy = " << dy);
  ACTS_INFO("dz = " << dz);
  ACTS_INFO("dThetaZ = " << dThetaZ);
  ACTS_INFO("dThetaY = " << dThetaY);

  Acts::Vector3 deltaTranslation(0, dy, dz);
  Acts::Vector3 deltaAngles(0, dThetaY, dThetaZ);

  // Update alignment parameters
  for (const auto* element : m_opt.functionCfg.alignedDetElements) {
    const auto& surf = element->surface();
    const Acts::Transform3& nominalTransform = surf.transform(m_nominalGctx);
    const Acts::RotationMatrix3& nominalRotation = nominalTransform.rotation();

    Acts::RotationMatrix3 deltaRotation =
        Acts::AngleAxis3(deltaAngles(2), Acts::Vector3::UnitZ())
            .toRotationMatrix() *
        Acts::AngleAxis3(deltaAngles(1), Acts::Vector3::UnitY())
            .toRotationMatrix() *
        Acts::AngleAxis3(deltaAngles(0), Acts::Vector3::UnitX())
            .toRotationMatrix();

    Acts::Transform3 newTransform = Acts::Transform3::Identity();
    Acts::Vector3 newCenter = (m_com + deltaTranslation) +
                              deltaRotation * m_leverArms.at(surf.geometryId());
    Acts::RotationMatrix3 newRotation = deltaRotation * nominalRotation;

    newTransform.translation() = newCenter;
    newTransform.rotate(newRotation);

    m_opt.functionCfg.alignmentStore->store[element->surface().geometryId()] =
        newTransform;

    ACTS_INFO("-----------------------------------------");
    ACTS_INFO("Surface " << surf.geometryId());
    ACTS_INFO("Delta angles " << deltaAngles.transpose());
    ACTS_INFO("Delta translation " << deltaTranslation.transpose());
    ACTS_INFO("Center " << surf.center(m_opt.gctx).transpose());
    ACTS_INFO("Normal " << surf.normal(m_opt.gctx, surf.center(m_opt.gctx),
                                       Acts::Vector3::UnitX())
                               .transpose());
    ACTS_INFO("Rotation \n" << surf.transform(m_opt.gctx).rotation());
  }

  // Estimate the track parameters
  std::vector<Acts::GenericCurvilinearTrackParameters<Acts::ParticleHypothesis>>
      trackParameters;
  trackParameters.reserve(m_opt.initialTrackStateFitSourceLinkContainer.size());
  for (std::size_t j = 0;
       j < m_opt.initialTrackStateFitSourceLinkContainer.size(); j++) {
    const auto& candidateSourceLinks =
        m_opt.initialTrackStateFitSourceLinkContainer.at(j);
    const auto& originParameters = m_opt.trackParameters.at(j);
    Acts::MagneticFieldContext mctxCurrent(m_opt.magFieldParameters.at(j));

    trackParameters.push_back(
        m_opt.functionCfg.trackParametersEstimator
            ->estimateParameters(m_opt.gctx, mctxCurrent, candidateSourceLinks,
                                 originParameters.direction(),
                                 originParameters.position(m_opt.gctx))
            .value()
            .parameters);
  }

  // Run the KF fit
  std::size_t nTracks = m_opt.alignmentFitSourceLinkContainer.size();

  double chi2Filtered = 0;
  std::size_t measurementDim = 0;

  Acts::TrackContainer tracks{Acts::VectorTrackContainer{},
                              Acts::VectorMultiTrajectory{}};
  tracks.container().reserve(nTracks);

  std::unordered_map<std::size_t, double> meanAbsMoms;
  std::unordered_map<std::size_t, double> mean2AbsMoms;
  std::unordered_map<std::size_t, std::size_t> fEnergyCount;
  for (std::size_t iTraj = 0; iTraj < nTracks; iTraj++) {
    const auto& sls = m_opt.alignmentFitSourceLinkContainer.at(iTraj);
    const auto& sParameters = trackParameters.at(iTraj);
    const auto& mParameters = m_opt.magFieldParameters.at(iTraj);

    Acts::MagneticFieldContext trajMctx{mParameters};
    kfOptions.magFieldContext =
        std::reference_wrapper<const Acts::MagneticFieldContext>(trajMctx);

    // Iterate the fit to linearize the propagation around the fitted q/p.
    // Only the q/p is updated, the position, direction and the prior
    // covariance are kept from the estimated track parameters
    auto iterParameters = sParameters;
    bool iterationsOk = true;
    for (std::size_t it = 1; it < m_opt.functionCfg.nMaxKFIterations; it++) {
      Acts::TrackContainer iterTracks{Acts::VectorTrackContainer{},
                                      Acts::VectorMultiTrajectory{}};
      auto iterRes = m_opt.fitter->fit(sls.begin(), sls.end(), iterParameters,
                                       kfOptions, iterTracks);
      if (!iterRes.ok()) {
        iterationsOk = false;
        break;
      }
      // Take the q/p of the smoothed state closest to the start of the fit
      std::optional<double> qOverP;
      for (const auto& state : iterRes.value().trackStatesReversed()) {
        if (state.hasSmoothed()) {
          qOverP = state.smoothed()[Acts::eBoundQOverP];
        }
      }
      if (!qOverP.has_value()) {
        iterationsOk = false;
        break;
      }
      if (std::abs(iterParameters.qOverP() - qOverP.value()) <
          m_opt.functionCfg.kfQOverPTolerance) {
        break;
      }
      if (it == m_opt.functionCfg.nMaxKFIterations - 1) {
        iterationsOk = false;
      }
      iterParameters.parameters()[Acts::eBoundQOverP] = qOverP.value();
    }
    if (!iterationsOk) {
      std::cout << "Fit failure\n";
      continue;
    }

    // Perform the track fit
    auto fitRes = m_opt.fitter->fit(sls.begin(), sls.end(), iterParameters,
                                    kfOptions, tracks);
    if (!fitRes.ok()) {
      std::cout << "Fit failure\n";
      continue;
    }

    // Fit results
    const auto& track = fitRes.value();
    for (const auto& state : track.trackStatesReversed()) {
      // Skip the states without meaningful information
      if (!state.hasProjector()) {
        continue;
      }
      if (state.hasFiltered()) {
        Acts::ActsDynamicVector meas = state.effectiveCalibrated();
        Acts::ActsDynamicMatrix measCov = state.effectiveCalibratedCovariance();
        Acts::ActsDynamicMatrix effectiveProjector = state.effectiveProjector();

        // Residual between the measurement and the filtered state
        Acts::ActsDynamicVector filteredMeasResidual =
            meas - effectiveProjector * state.filtered();

        // Covariance of the predicted residual
        Acts::ActsDynamicMatrix predictedMeasCov =
            measCov + effectiveProjector * state.predictedCovariance() *
                          effectiveProjector.transpose();

        // Covariance of the filtered residual, V - H Pf H^T evaluated as
        // V S^-1 V, as in the track writer
        Acts::ActsDynamicMatrix filteredMeasCov =
            measCov * predictedMeasCov.ldlt().solve(measCov);
        filteredMeasCov =
            0.5 * (filteredMeasCov + filteredMeasCov.transpose()).eval();

        // Add to the track chi2 with the full measurement covariance, as in
        // the track writer
        chi2Filtered += filteredMeasResidual.dot(
            filteredMeasCov.ldlt().solve(filteredMeasResidual));
      }

      measurementDim += state.calibratedSize();
    }

    double focusingEnergy =
        std::dynamic_pointer_cast<E320MagneticFieldStore>(mParameters)
            ->quadTripletFocusingEnergy;
    std::size_t fEnergyKey =
        static_cast<std::size_t>(std::round(focusingEnergy * 1e6));

    // The focusing energy term uses the momentum at the primary reference
    // surface, tracks that missed it only enter the chi2
    if (track.nReferenceSurfaces() == 0 || !track.referenceSurfaceReached(0)) {
      continue;
    }
    double absMom = track.createParametersAtReference(0).absoluteMomentum();
    meanAbsMoms[fEnergyKey] += absMom;
    mean2AbsMoms[fEnergyKey] += absMom * absMom;
    fEnergyCount[fEnergyKey]++;
  }
  for (auto [fEnergyKey, meanAbsMom] : meanAbsMoms) {
    double mean2AbsMom = mean2AbsMoms[fEnergyKey];
    double focusingEnergy = fEnergyKey * 1e-6;
    std::size_t count = fEnergyCount[fEnergyKey];

    meanAbsMom /= count;
    mean2AbsMom /= count;
    double absMomEstVar = mean2AbsMom - meanAbsMom * meanAbsMom;
    double absMomMeanEstVar = absMomEstVar / count;

    std::cout << "FOCUSING ENERGY: " << focusingEnergy << "\n";
    std::cout << "MEAN ENERGY: " << meanAbsMom << "\n";
    std::cout << "ENERGY STD DEV: " << std::sqrt(absMomEstVar) << "\n";
    std::cout << "ENERGY MEAN STD DEV: " << std::sqrt(absMomMeanEstVar) << "\n";
    chi2Filtered += (meanAbsMom - focusingEnergy) *
                    (meanAbsMom - focusingEnergy) / absMomMeanEstVar;
  }
  ACTS_INFO("Chi2 per track: " << chi2Filtered / nTracks);

  // Update the function state
  m_state->chi2 = chi2Filtered;
  m_state->measurementDim = measurementDim;

  return chi2Filtered;
}

E320::E320MinuitGlobalAlignmentFunction::E320MinuitGlobalAlignmentFunction(
    const Config& cfg, Acts::Logging::Level level)
    : m_cfg(cfg),
      m_level(level),
      m_logger(
          Acts::getDefaultLogger("E320MinuitGlobalAlignmentFunction", level)) {
  Stepper stepper(m_cfg.magneticField);
  Navigator::Config navCfg;
  navCfg.detector = m_cfg.detector;
  navCfg.resolvePassive = false;
  navCfg.resolveMaterial = true;
  navCfg.resolveSensitive = true;
  Navigator navigator(navCfg,
                      Acts::getDefaultLogger("AlignmentDetectorNavigator",
                                             Acts::Logging::INFO));
  Propagator propagator(std::move(stepper), std::move(navigator));
  m_fitter = std::make_shared<KFFitter>(
      std::move(propagator),
      Acts::getDefaultLogger("AlignmentKalmanFilter", Acts::Logging::INFO));
}

AlignmentFunction::AlignmentResult
E320::E320MinuitGlobalAlignmentFunction::operator()(
    const Acts::GeometryContext& gctx, const Acts::MagneticFieldContext& mctx,
    const Acts::CalibrationContext& cctx,
    const SourceLinkContainer& alignmentFitSourceLinks,
    const SourceLinkContainer& initialTrackStateFitSourceLinks,
    const TrackParametersContainer& initialParameters,
    const MagneticFieldParametersContainer& magFieldParameters) const {
  // Set alignment options
  MinuitAlignmentFunctionImpl::Options alignmentFunctionCfg{
      .gctx = gctx,
      .mctx = mctx,
      .cctx = cctx,
      .alignmentFitSourceLinkContainer = alignmentFitSourceLinks,
      .initialTrackStateFitSourceLinkContainer =
          initialTrackStateFitSourceLinks,
      .trackParameters = initialParameters,
      .magFieldParameters = magFieldParameters,
      .fitter = m_fitter,
      .functionCfg = m_cfg};
  MinuitAlignmentFunctionImpl alignmentFunction(alignmentFunctionCfg, m_level);

  // Evaluate the FCN to get the initial state
  alignmentFunction({m_cfg.initialPars(0), m_cfg.initialPars(1),
                     m_cfg.initialPars(2), m_cfg.initialPars(3)});
  const auto& state = alignmentFunction.state();
  double initialChi2 = state.chi2;
  std::size_t measurementDim = state.measurementDim;

  // Create Minuit parameters with names
  ROOT::Minuit2::MnUserParameters userPars;
  userPars.Add("deltaGlobalY", m_cfg.initialPars(0), m_cfg.initialParSteps(0),
               m_cfg.parLowBounds(0), m_cfg.parHighBounds(0));
  userPars.Add("deltaGlobalZ", m_cfg.initialPars(1), m_cfg.initialParSteps(1),
               m_cfg.parLowBounds(1), m_cfg.parHighBounds(1));
  userPars.Add("deltaGlobalThetaZ", m_cfg.initialPars(2),
               m_cfg.initialParSteps(2), m_cfg.parLowBounds(2),
               m_cfg.parHighBounds(2));
  userPars.Add("deltaGlobalThetaY", m_cfg.initialPars(3),
               m_cfg.initialParSteps(3), m_cfg.parLowBounds(3),
               m_cfg.parHighBounds(3));

  // Fix the parameters that are not free at their initial values
  for (std::size_t i = 0; i < m_cfg.freePars.size(); i++) {
    if (!m_cfg.freePars.at(i)) {
      userPars.Fix(i);
    }
  }

  // Set the relative FCN precision
  if (m_cfg.minuitPrecision > 0) {
    userPars.SetPrecision(m_cfg.minuitPrecision);
  }

  // Create MIGRAD minimizer
  ROOT::Minuit2::MnMigrad migrad(alignmentFunction, userPars);
  // Minimize
  ROOT::Minuit2::FunctionMinimum min = migrad();

  // Create HESSE estimator
  ROOT::Minuit2::MnHesse hesse;
  hesse(alignmentFunction, min);

  // Output
  ACTS_INFO("Finished MIGRAD minimization with chi2: " << min.Fval());
  ACTS_INFO("HESSE min: " << min);

  // Evaluate the FCN at the minimum, HESSE leaves the alignment store
  // at its last evaluation point
  alignmentFunction(min.UserState().Params());

  // Estimate the track parameters
  std::vector<Acts::GenericCurvilinearTrackParameters<Acts::ParticleHypothesis>>
      trackParameters;
  trackParameters.reserve(initialTrackStateFitSourceLinks.size());
  for (std::size_t j = 0; j < initialTrackStateFitSourceLinks.size(); j++) {
    const auto& candidateSourceLinks = initialTrackStateFitSourceLinks.at(j);
    const auto& originParameters = initialParameters.at(j);
    Acts::MagneticFieldContext mctxCurrent(magFieldParameters.at(j));

    trackParameters.push_back(
        m_cfg.trackParametersEstimator
            ->estimateParameters(gctx, mctxCurrent, candidateSourceLinks,
                                 originParameters.direction(),
                                 originParameters.position(gctx))
            .value()
            .parameters);
  }

  // Store aligned transforms
  std::unordered_map<Acts::DetectorElementBase*, Acts::Transform3>
      alignedParameters;
  for (auto* element : m_cfg.alignedDetElements) {
    alignedParameters.emplace(element, element->surface().transform(gctx));
  }

  // Fill out alignment results struct
  double finalChi2 = min.Fval();

  AlignmentResult alignmentResult;
  alignmentResult.alignedParameters = alignedParameters;
  alignmentResult.averageChi2ONdf = finalChi2 / measurementDim;
  alignmentResult.deltaChi2 = initialChi2 - finalChi2;
  alignmentResult.chi2 = finalChi2;
  alignmentResult.measurementDim = measurementDim;
  // The covariance is defined for the free parameters only
  alignmentResult.alignmentDof = userPars.VariableParameters();
  alignmentResult.numTracks = initialParameters.size();
  alignmentResult.updatedInitialTrackStates = trackParameters;

  std::size_t nRows = min.UserCovariance().Nrow();
  alignmentResult.alignmentCovariance = Acts::ActsDynamicMatrix(nRows, nRows);
  for (std::size_t i = 0; i < nRows; i++) {
    for (std::size_t j = 0; j < nRows; j++) {
      alignmentResult.alignmentCovariance(i, j) = min.UserCovariance()(i, j);
    }
  }

  return alignmentResult;
}
