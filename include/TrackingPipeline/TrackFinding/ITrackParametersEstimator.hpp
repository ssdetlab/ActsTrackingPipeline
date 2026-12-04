#pragma once

#include "Acts/EventData/SourceLink.hpp"
#include "Acts/EventData/TrackParameters.hpp"
#include "Acts/MagneticField/MagneticFieldContext.hpp"
#include "Acts/Utilities/Result.hpp"

#include "TrackingPipeline/Utilities/NonOwningProjectionContainer.hpp"

/// @brief interface class for track parameters estimators
class ITrackParametersEstimator {
 public:
  /// Parameters estimation fit results
  struct FitResult {
    /// Estimated track parameters
    Acts::CurvilinearTrackParameters parameters;
    /// Chi2 of the GX2 fit
    double chi2;
  };

  /// Parameters estimation result
  using Result = Acts::Result<FitResult>;

  /// Source link container short hand
  using SourceLinkContainer =
      detail::NonOwningProjectionContainer<std::vector<Acts::SourceLink>>;

  /// @brief perform track parameters estimation
  ///
  /// @param gctx current geometry context
  /// @param mctx current magnetic field context
  /// @param sourceLinksContainer event source links collection
  /// @param dir initial guess for the track direction
  /// @param point initial guess for the track passing point
  ///
  /// @return esimtated track parameters and the GX2 fit chi2
  /// in a Result wrapper
  virtual Result estimateParameters(
      const Acts::GeometryContext& gctx, const Acts::MagneticFieldContext& mctx,
      const SourceLinkContainer& sourceLinkContainer, const Acts::Vector3& dir,
      const Acts::Vector3& point) const = 0;
};
