// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_MAT_HISTORY_TRANSFER_INTERPOLATOR_HPP
#define FOUR_C_MAT_HISTORY_TRANSFER_INTERPOLATOR_HPP

#include "4C_config.hpp"

#include "4C_fem_geometry_interpolation_weights.hpp"
#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_linalg_tensor.hpp"
#include "4C_utils_exceptions.hpp"

#include <optional>
#include <span>
#include <type_traits>
#include <variant>
#include <vector>

FOUR_C_NAMESPACE_OPEN

//! Transfer of history between meshes; the kind of a value determines how it is interpolated
namespace Mat::HistoryTransfer
{
  //! scalar without constraints
  struct Scalar
  {
    double value = 0.0;
  };

  //! non-negative scalar, e.g., an accumulated plastic strain
  struct NonnegativeScalar
  {
    double value = 0.0;
  };

  /*!
   * @brief Second-order tensor T = R U with positive determinant
   *
   * R and log(U) are interpolated separately: U stays positive definite, a common determinant of
   * all data is preserved (e.g., isochoric plasticity) and components zero in all data stay zero.
   */
  struct PositiveDeterminantTensor
  {
    Core::LinAlg::Tensor<double, 3, 3> value{};
  };

  //! a history value of any kind
  using Value = std::variant<Scalar, NonnegativeScalar, PositiveDeterminantTensor>;

  static_assert(std::is_trivially_copyable_v<Value>,
      "History values are communicated with the packing of trivially copyable types.");

  /*!
   * @brief Extract the first history value (in gather order), which must be of the given kind
   *
   * @param[in,out] history History values, from which the first one is removed
   * @return The extracted value
   */
  template <typename Kind>
  auto extract(std::span<const Value>& history)
  {
    FOUR_C_ASSERT_ALWAYS(!history.empty() && std::holds_alternative<Kind>(history.front()),
        "The next transferred history value is missing or of another kind.");
    const auto value = std::get<Kind>(history.front()).value;
    history = history.subspan(1);
    return value;
  }

  //! method of the interpolation of history values to a target point
  enum class Method
  {
    closest_point,
    //! with exponential weights
    moving_least_squares,
    //! piecewise linear in the Delaunay triangulation of the points
    delaunay,
  };

  //! parameters of the interpolation of history values
  struct Parameters
  {
    Method method = Method::delaunay;
    //! decay c of the weights exp(-c d^2) of moving least squares in the units of the locations
    double weight_decay = 10.0;
    //! distance below which a point coincides with the target, in the units of the locations
    double coincidence_tolerance = 1.0e-8;
  };

  /*!
   * @brief Interpolation of history values given at points to target points
   *
   * Each method computes weights of the points: scalars are summed, tensors are averaged in the
   * log-Euclidean sense (Core::LinAlg::log_euclidean_mean()). Data of a point coinciding with the
   * target is returned unchanged.
   *
   * Method::closest_point returns a consistent material state that is not smoothed by repeated
   * transfers.
   *
   * Method::moving_least_squares uses the shape functions of
   * Core::LinAlg::moving_least_squares_shape_functions() (Satheesh et al., CMAME 2024). Tensors are
   * not combined with their R-LOG scheme, whose eigenvector matching is ill-posed for nearly
   * isotropic stretches. Every transfer smooths the history.
   *
   * Method::delaunay uses the weights of Core::Geometry::DelaunayInterpolation: repeated transfers
   * neither smooth nor roughen.
   */
  template <unsigned dim>
  class Interpolator
  {
   public:
    /*!
     * @brief Prepare the interpolation (e.g., the Delaunay triangulation)
     *
     * @param data History values at the points, of the same kinds at all points
     * @param locations Locations of the points (e.g., Gauss points of an element patch)
     * @param parameters Method and parameters of the interpolation
     */
    Interpolator(std::vector<std::vector<Value>> data,
        std::vector<Core::LinAlg::Matrix<dim, 1>> locations, const Parameters& parameters);

    /*!
     * @brief Interpolate the history values
     *
     * @param target Target point
     * @return The interpolated history values at @p target
     */
    [[nodiscard]] std::vector<Value> interpolate(const Core::LinAlg::Matrix<dim, 1>& target) const;

   private:
    /*!
     * @brief Weighted combination of the history values of the points
     *
     * @param weights Weights of points sorted by point index, summing up to one
     * @return The combined history values, those of the point if only one is weighted
     */
    [[nodiscard]] std::vector<Value> combine(
        std::span<const Core::Geometry::PointWeight> weights) const;

    std::vector<std::vector<Value>> data_;
    std::vector<Core::LinAlg::Matrix<dim, 1>> locations_;
    Parameters parameters_;
    //! only for Method::delaunay
    std::optional<Core::Geometry::DelaunayInterpolation<dim>> delaunay_;
  };
}  // namespace Mat::HistoryTransfer

FOUR_C_NAMESPACE_CLOSE

#endif
