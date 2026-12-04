#pragma once

#include <cstddef>
#include <vector>

namespace E320 {

/// @brief index-based track container
struct E320IndexTrack {
  /// Index inside the acts track container
  std::size_t trackIndex;
  /// Index inside the guess origin parameters container
  std::size_t originParametersGuessIndex;
  /// Index inside the magnetic field parameters container
  std::size_t magneticFieldParametersIndex;
  /// Track ID
  int trackId;
  /// Number of HT cell intersection counts
  std::size_t xCount;
  /// Number of KF iterations until the q/p convergence,
  /// zero if the KF iterations are disabled
  std::size_t nKFIterations;
  /// Chi2 of the GX2 fit of the parameters estimation
  double gx2fChi2;
};

/// @brief collection of Tracks
using E320IndexTracks = std::vector<E320IndexTrack>;

}  // namespace E320
