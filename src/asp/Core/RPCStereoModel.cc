// __BEGIN_LICENSE__
//  Copyright (c) 2009-2013, United States Government as represented by the
//  Administrator of the National Aeronautics and Space Administration. All
//  rights reserved.
//
//  The NGT platform is licensed under the Apache License, Version 2.0 (the
//  "License"); you may not use this file except in compliance with the
//  License. You may obtain a copy of the License at
//  http://www.apache.org/licenses/LICENSE-2.0
//
//  Unless required by applicable law or agreed to in writing, software
//  distributed under the License is distributed on an "AS IS" BASIS,
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
//  See the License for the specific language governing permissions and
//  limitations under the License.
// __END_LICENSE__

#include <algorithm>

#include <vw/Core/Log.h>
#include <vw/Math/Functors.h>
#include <vw/Math/Matrix.h>
#include <vw/Math/LevenbergMarquardt.h>
#include <vw/Math/Vector.h>
#include <vw/Camera/CameraModel.h>
#include <vw/Cartography/Datum.h>

#include <asp/Core/RPCModel.h>
#include <asp/Core/RPCStereoModel.h>

// TODO(oalexan1): See if to wipe all this code as it is no longer in use.

using namespace vw;
namespace asp {

namespace {

  // RPCModel::image_to_ground() evaluates a ratio of cubic polynomials in
  // normalized lon/lat/height. That fit is only trustworthy within the
  // height band the RPC model was generated over (lonlatheight_offset()[2]
  // +/- lonlatheight_scale()[2]); outside of it the rational polynomial
  // extrapolates and can return wildly incorrect ground points (seen as
  // large spikes/pits in the output point cloud, especially for RPC models
  // fit over a narrow height range).

  // A model used with the Levenberg-Marquardt solver to find the heights
  // (one per camera, as they need not agree) at which the ground points
  // obtained by projecting pix1 and pix2 to the ground (with
  // RPCModel::image_to_ground) via the two RPC cameras are as close to
  // each other as possible. The "measurement" returned by this functor is
  // the vector between the two resulting ECEF ground points, and the
  // solver will drive this vector towards the zero observation vector.
  class RPCTriangulateLMA: public vw::LeastSquaresModelBase<RPCTriangulateLMA> {
    RPCModel const& m_rpc1;
    RPCModel const& m_rpc2;
    Vector2 m_pix1, m_pix2;
    double  m_min_height1, m_max_height1; // valid height band for rpc1
    double  m_min_height2, m_max_height2; // valid height band for rpc2

    // Cache the lonlat solutions found at the previous height so that the
    // Newton's method solver inside image_to_ground() can be warm-started.
    // This results in fewer Newton iterations as the height estimate
    // converges.
    mutable Vector2 m_lonlat_guess1, m_lonlat_guess2;

  public:
    typedef Vector<double, 2> domain_type;  // the two heights, one per camera
    typedef Vector<double, 3> result_type;  // ECEF point difference
    typedef Matrix<double>    jacobian_type; // computed numerically by the base class

    RPCTriangulateLMA(RPCModel const& rpc1, RPCModel const& rpc2,
                      Vector2 const& pix1, Vector2 const& pix2):
      m_rpc1(rpc1), m_rpc2(rpc2), m_pix1(pix1), m_pix2(pix2) {
      m_min_height1 = rpc1.lonlatheight_offset()[2] - rpc1.lonlatheight_scale()[2];
      m_max_height1 = rpc1.lonlatheight_offset()[2] + rpc1.lonlatheight_scale()[2];
      m_min_height2 = rpc2.lonlatheight_offset()[2] - rpc2.lonlatheight_scale()[2];
      m_max_height2 = rpc2.lonlatheight_offset()[2] + rpc2.lonlatheight_scale()[2];
    }

    // Clamp a candidate height to the range within which the given RPC
    // model is valid. This is applied both to each height the solver tries
    // (below) and to the final solved-for heights (in triangulate_pair()),
    // since an unconstrained search can otherwise wander (or end up) far
    // outside this range, particularly for RPC models fit over a narrow
    // height band, or for weak (near-parallel) stereo geometry where the
    // residual is not very sensitive to height.
    inline double clampHeight1(double height) const {
      return std::min(std::max(height, m_min_height1), m_max_height1);
    }
    inline double clampHeight2(double height) const {
      return std::min(std::max(height, m_min_height2), m_max_height2);
    }

    // True if height is at or within marginFrac of either end of the valid
    // height band for the given camera. A solved-for height can land here
    // either because it was clamped there (the raw, unconstrained solution
    // wanted to go outside the range where the RPC fit is valid, which
    // typically means the pixel pair is a bad/mismatched correspondence
    // rather than real terrain outside the known height range), or because
    // it converged naturally right at the edge. Either way,
    // image_to_ground()'s rational-polynomial fit is least reliable there,
    // so such heights should not be trusted. Note that clamping makes the
    // cost function flat right at the boundary, so the LM solver can
    // report a "converged" status for a pinned height that is not actually
    // meaningful; this check catches that case.
    inline bool nearBoundary1(double height, double marginFrac = 0.01) const {
      double margin = marginFrac * (m_max_height1 - m_min_height1);
      return (height <= m_min_height1 + margin) || (height >= m_max_height1 - margin);
    }
    inline bool nearBoundary2(double height, double marginFrac = 0.01) const {
      double margin = marginFrac * (m_max_height2 - m_min_height2);
      return (height <= m_min_height2 + margin) || (height >= m_max_height2 - margin);
    }

    inline result_type operator()(domain_type const& H) const {

      double height1 = clampHeight1(H[0]);
      double height2 = clampHeight2(H[1]);

      Vector2 lonlat1 = m_rpc1.image_to_ground(m_pix1, height1, m_lonlat_guess1);
      Vector2 lonlat2 = m_rpc2.image_to_ground(m_pix2, height2, m_lonlat_guess2);

      // Update the guesses for the next call.
      m_lonlat_guess1 = lonlat1;
      m_lonlat_guess2 = lonlat2;

      Vector3 xyz1 = m_rpc1.datum().geodetic_to_cartesian
        (Vector3(lonlat1[0], lonlat1[1], height1));
      Vector3 xyz2 = m_rpc2.datum().geodetic_to_cartesian
        (Vector3(lonlat2[0], lonlat2[1], height2));

      return xyz1 - xyz2;
    }
  };

} // end anonymous namespace

  Vector3 RPCStereoModel::operator()(std::vector<Vector2> const& pixVec,
                                     Vector3& errorVec) const {

    // Note: This is a re-implementation of StereoModel::operator().

    int num_cams = m_cameras.size();
    VW_ASSERT((int)pixVec.size() == num_cams,
              vw::ArgumentErr() << "the number of rays must match "
                                << "the number of cameras.\n");

    errorVec = Vector3();

    if (num_cams == 2) {
      const RPCModel *rpc_cam = dynamic_cast<const RPCModel*>(vw::unadjusted_model(m_cameras[0]));
      double heightEstimate = rpc_cam->lonlatheight_offset()[2];
      return triangulate_pair(pixVec[0], pixVec[1], heightEstimate, errorVec);
    }

    try {
      std::vector<Vector3> camDirs(num_cams), 
                      camCtrs(num_cams);
      std::vector<const RPCModel*> rpc_cams(num_cams);
      camDirs.clear(); 
      camCtrs.clear(); 
      rpc_cams.clear();

      // Pick the valid rays
      for (int p = 0; p < num_cams; p++){

        // Get the RPC pointer so we can call RPC specific functions on it
        const RPCModel *rpc_cam = dynamic_cast<const RPCModel*>(vw::unadjusted_model(m_cameras[p]));
        VW_ASSERT(rpc_cam != NULL,
                  vw::ArgumentErr() << "Camera models are not RPC.\n");
        rpc_cams.push_back(rpc_cam);

        Vector2 pix = pixVec[p];
        if (pix != pix || // i.e., NaN
            pix == vw::CameraModel::invalid_pixel())
          continue;

        // The base class function would call point_and_dir twice, but we only need to call it once!
        Vector3 ctr, dir;
        rpc_cam->point_and_dir(pix, ctr, dir);
        camDirs.push_back(dir);
        camCtrs.push_back(ctr);
      }


      // Not enough valid rays
      if (camDirs.size() < 2) 
          return Vector3();

      if (are_nearly_parallel(m_angle_tol, camDirs)) 
          return Vector3();

      // Determine range by triangulation
      Vector3 result = triangulate_point(camDirs, camCtrs, errorVec);

      // Reflect points that fall behind one of the two cameras
      bool reflect = false;
      for (int p = 0; p < (int)camCtrs.size(); p++)
        if (dot_prod(result - camCtrs[p], camDirs[p]) < 0) reflect = true;
      if (reflect)
        result = -result + 2*camCtrs[0];

      return result;

    } catch (const vw::PixelToRayErr& /*e*/) {}
    return Vector3();
  }

  Vector3 RPCStereoModel::operator()(vw::Vector2 const& pix1,
                                     vw::Vector2 const& pix2,
                                     double& error) const {
    return StereoModel::operator()(pix1, pix2, error);
  }

  Vector3 RPCStereoModel::triangulate_pair(Vector2 const& pix1, Vector2 const& pix2,
                                           double height_estimate, Vector3& errorVec) const {

    // Match the convention used by operator(): errorVec defaults to zero and
    // is only set to something else once we actually have two ground points
    // to compare.
    errorVec = Vector3();

    // Fetch the RPC camera models. This function needs the RPC-specific
    // image_to_ground() call, which is not part of the generic CameraModel
    // interface, so a plain ray/ray triangulation cannot be used here.
    const RPCModel *rpc_cam1
      = dynamic_cast<const RPCModel*>(vw::unadjusted_model(m_cameras[0]));
    const RPCModel *rpc_cam2
      = dynamic_cast<const RPCModel*>(vw::unadjusted_model(m_cameras[1]));
    VW_ASSERT(rpc_cam1 != NULL && rpc_cam2 != NULL,
              vw::ArgumentErr() << "Camera models are not RPC.\n");

    // Set up and run the solver. It will vary the two heights (one per
    // camera, since there is no reason to require them to be equal) until
    // the ground points obtained from image_to_ground() for the two
    // cameras are as close to each other as possible (ideally, coincide).
    // The model clamps every height it is asked to evaluate to the range
    // within which the corresponding RPC fit is valid, so the search
    // cannot wander into a region where image_to_ground() is extrapolating
    // and may return nonsensical values.
    RPCTriangulateLMA model(*rpc_cam1, *rpc_cam2, pix1, pix2);

    Vector<double, 2> seed;
    seed[0] = model.clampHeight1(height_estimate);
    seed[1] = model.clampHeight2(height_estimate);

    Vector<double, 3> observation(0, 0, 0); // Want the two ground points to agree

    int status = 0;
    Vector<double, 2> height_solution
      = vw::levenberg_marquardt(model, seed, observation, status);

    // If the solver failed to converge (status is eDidNotConverge or
    // eStatusUnknown, i.e. < 1, see vw::optimization::LM_STATUS_CODES),
    // the heights (and hence the ground points derived from them) cannot
    // be trusted, even after clamping. Bail out the same way operator()
    // does when it cannot triangulate a point, rather than returning a
    // clamped but possibly meaningless answer.
    if (status < 1) {
      errorVec = Vector3();
      return Vector3();
    }

    // Clamp the solved-for heights as well: the solver's internal
    // parameters can still end up outside the valid range even though
    // every function evaluation along the way was clamped (e.g. if the
    // residual is nearly insensitive to height, as happens with
    // weak/near-parallel stereo geometry, the Gauss-Newton step can keep
    // pushing the raw parameters outward without changing the clamped
    // evaluations much).
    double height1 = model.clampHeight1(height_solution[0]);
    double height2 = model.clampHeight2(height_solution[1]);

    // A height at or near either edge of its camera's valid band is not
    // trustworthy (see nearBoundary1()/nearBoundary2() above for why this
    // is not already caught by the status check), so treat it as a
    // triangulation failure rather than return a point derived from it.
    if (model.nearBoundary1(height1) || model.nearBoundary2(height2)) {
      errorVec = Vector3();
      return Vector3();
    }

    // Compute the ground points at the solved-for heights, report the
    // vector between them (same meaning as the errorVec computed by
    // operator(), namely the vector between the two closest/nearest points
    // found, one per camera), and return the point equidistant from
    // (halfway between) them.
    Vector2 lonlat1 = rpc_cam1->image_to_ground(pix1, height1);
    Vector2 lonlat2 = rpc_cam2->image_to_ground(pix2, height2);

    Vector3 xyz1 = rpc_cam1->datum().geodetic_to_cartesian
      (Vector3(lonlat1[0], lonlat1[1], height1));
    Vector3 xyz2 = rpc_cam2->datum().geodetic_to_cartesian
      (Vector3(lonlat2[0], lonlat2[1], height2));

    errorVec = xyz1 - xyz2;

    return 0.5 * (xyz1 + xyz2);
  }

} // namespace asp
