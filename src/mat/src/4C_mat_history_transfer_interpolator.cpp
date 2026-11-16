// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_mat_history_transfer_interpolator.hpp"

#include "4C_linalg_tensor_conversion.hpp"
#include "4C_linalg_utils_scalar_interpolation.hpp"
#include "4C_linalg_utils_tensor_interpolation.hpp"
#include "4C_utils_exceptions.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <span>
#include <utility>

FOUR_C_NAMESPACE_OPEN

namespace
{
  using namespace Mat::HistoryTransfer;

  //! whether two sets of history values have the same kinds in the same order
  bool same_kinds(std::span<const Value> a, std::span<const Value> b)
  {
    return std::ranges::equal(
        a, b, [](const Value& x, const Value& y) { return x.index() == y.index(); });
  }
}  // namespace

template <unsigned dim>
Mat::HistoryTransfer::Interpolator<dim>::Interpolator(std::vector<std::vector<Value>> data,
    std::vector<Core::LinAlg::Matrix<dim, 1>> locations, const Parameters& parameters)
    : data_(std::move(data)), locations_(std::move(locations)), parameters_(parameters)
{
  FOUR_C_ASSERT_ALWAYS(!data_.empty() && data_.size() == locations_.size(),
      "History transfer needs the same (nonzero) number of data sets and locations.");
  for (const auto& point_data : data_)
  {
    FOUR_C_ASSERT_ALWAYS(same_kinds(point_data, data_[0]),
        "The history values of all points must have the same kinds.");
    for (const Value& value : point_data)
    {
      const auto* tensor = std::get_if<PositiveDeterminantTensor>(&value);
      FOUR_C_ASSERT_ALWAYS(!tensor || Core::LinAlg::det(tensor->value) > 0.0,
          "The history transfer of tensors requires a positive determinant.");
    }
  }

  if (parameters_.method == Method::delaunay) delaunay_.emplace(locations_);
}

template <unsigned dim>
std::vector<Mat::HistoryTransfer::Value> Mat::HistoryTransfer::Interpolator<dim>::interpolate(
    const Core::LinAlg::Matrix<dim, 1>& target) const
{
  const std::size_t closest = Core::Geometry::closest_point<dim>(locations_, target);
  Core::LinAlg::Matrix<dim, 1> difference(locations_[closest]);
  difference.update(-1.0, target, 1.0);
  if (parameters_.method == Method::closest_point ||
      difference.norm2() < parameters_.coincidence_tolerance)
    return data_[closest];

  if (parameters_.method == Method::moving_least_squares)
  {
    Core::LinAlg::ScalarInterpolationParams weight_parameters;
    weight_parameters.exponential_decay_c = parameters_.weight_decay;
    const std::vector<double> exponential_weights =
        Core::LinAlg::calculate_normalized_weights(locations_, target,
            Core::LinAlg::ScalarInterpolationWeightingFunction::exponential, weight_parameters);

    // multilinear basis; too few points or a (numerically) singular moment matrix, recognized by
    // shape functions not summing up to one, fall back to the weighted mean
    constexpr unsigned num_coefficients = 1u << dim;
    std::optional<std::vector<double>> shape_functions;
    if (locations_.size() >= num_coefficients)
      shape_functions =
          Core::LinAlg::moving_least_squares_shape_functions<dim, 1, num_coefficients>(
              locations_, target, exponential_weights);
    if (shape_functions &&
        std::abs(std::accumulate(shape_functions->begin(), shape_functions->end(), 0.0) - 1.0) >=
            1.0e-8)
      shape_functions.reset();
    const std::vector<double>& values = shape_functions ? *shape_functions : exponential_weights;

    std::vector<Core::Geometry::PointWeight> weights;
    for (std::size_t j = 0; j < values.size(); ++j)
      weights.push_back({.point = static_cast<int>(j), .weight = values[j]});
    return combine(weights);
  }
  return combine(delaunay_->weights(target));
}

template <unsigned dim>
std::vector<Mat::HistoryTransfer::Value> Mat::HistoryTransfer::Interpolator<dim>::combine(
    std::span<const Core::Geometry::PointWeight> weights) const
{
  if (weights.size() == 1) return data_[weights[0].point];

  std::vector<double> weight_values;
  for (const Core::Geometry::PointWeight& weight : weights) weight_values.push_back(weight.weight);

  std::vector<Value> result;
  result.reserve(data_[0].size());
  for (std::size_t i = 0; i < data_[0].size(); ++i)
  {
    result.push_back(std::visit(
        [&]<typename Kind>(const Kind&) -> Value
        {
          if constexpr (std::is_same_v<Kind, PositiveDeterminantTensor>)
          {
            std::vector<Core::LinAlg::Matrix<3, 3>> matrices;
            matrices.reserve(weights.size());
            for (const Core::Geometry::PointWeight& weight : weights)
              matrices.push_back(
                  Core::LinAlg::make_matrix(std::get<Kind>(data_[weight.point][i]).value));
            return Kind{Core::LinAlg::make_tensor(
                Core::LinAlg::log_euclidean_mean(matrices, weight_values))};
          }
          else
          {
            double value = 0.0;
            for (const Core::Geometry::PointWeight& weight : weights)
              value += weight.weight * std::get<Kind>(data_[weight.point][i]).value;
            if constexpr (std::is_same_v<Kind, NonnegativeScalar>)
              return Kind{std::max(value, 0.0)};
            return Kind{value};
          }
        },
        data_[0][i]));
  }
  return result;
}

template class Mat::HistoryTransfer::Interpolator<2>;
template class Mat::HistoryTransfer::Interpolator<3>;

FOUR_C_NAMESPACE_CLOSE
