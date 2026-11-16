// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_linalg_tensor_conversion.hpp"
#include "4C_linalg_utils_tensor_interpolation.hpp"
#include "4C_mat_history_transfer_interpolator.hpp"
#include "4C_unittest_utils_assertions_test.hpp"

#include <cmath>

namespace
{
  using namespace FourC;
  using namespace Mat::HistoryTransfer;

  constexpr Parameters moving_least_squares{
      .method = Method::moving_least_squares, .weight_decay = 10.0};

  //! interpolated history values at the @p target from the values at the @p locations
  template <unsigned dim>
  std::vector<Value> interpolate(const std::vector<std::vector<Value>>& data,
      const std::vector<Core::LinAlg::Matrix<dim, 1>>& locations,
      const Core::LinAlg::Matrix<dim, 1>& target, const Parameters& parameters)
  {
    return Interpolator<dim>(data, locations, parameters).interpolate(target);
  }

  Core::LinAlg::Matrix<3, 1> make_vector(double x, double y, double z)
  {
    Core::LinAlg::Matrix<3, 1> v;
    v(0) = x;
    v(1) = y;
    v(2) = z;
    return v;
  }

  //! points of an element patch, e.g., Gauss points of 3x3x3 elements in units of the element size
  std::vector<Core::LinAlg::Matrix<3, 1>> patch_points()
  {
    std::vector<Core::LinAlg::Matrix<3, 1>> points;
    for (int k = -2; k <= 2; ++k)
      for (int j = -2; j <= 2; ++j)
        for (int i = -2; i <= 2; ++i) points.push_back(make_vector(0.6 * i, 0.6 * j, 0.6 * k));
    return points;
  }

  //! an isochoric tensor F = R * U depending on the location
  Core::LinAlg::Matrix<3, 3> isochoric_tensor(const Core::LinAlg::Matrix<3, 1>& x)
  {
    Core::LinAlg::Matrix<3, 1> rotation_vector = make_vector(0.3 * x(0), -0.2 * x(1), 0.4 * x(2));
    const Core::LinAlg::Matrix<3, 3> R =
        Core::LinAlg::calc_rot_matrix_from_rot_vect(rotation_vector);

    const double l1 = 1.2 + 0.1 * x(0);
    const double l2 = 0.9 + 0.05 * x(1);
    Core::LinAlg::Matrix<3, 3> U(Core::LinAlg::Initialization::zero);
    U(0, 0) = l1;
    U(1, 1) = l2;
    U(2, 2) = 1.0 / (l1 * l2);

    Core::LinAlg::Matrix<3, 3> F;
    F.multiply(R, U);
    return F;
  }

  Value tensor_value(const Core::LinAlg::Matrix<3, 3>& tensor)
  {
    return PositiveDeterminantTensor{Core::LinAlg::make_tensor(tensor)};
  }

  Core::LinAlg::Matrix<3, 3> tensor_of(const Value& value)
  {
    return Core::LinAlg::make_matrix(std::get<PositiveDeterminantTensor>(value).value);
  }

  double scalar_of(const Value& value)
  {
    return std::visit(
        []<typename Kind>(const Kind& v) -> double
        {
          if constexpr (std::is_same_v<Kind, PositiveDeterminantTensor>)
            return std::nan("");
          else
            return v.value;
        },
        value);
  }

  TEST(HistoryTransferTest, ExtractsValuesInOrder)
  {
    const std::vector<Value> values{Scalar{1.5}, NonnegativeScalar{3.0}};
    std::span<const Value> history = values;
    EXPECT_EQ(extract<Scalar>(history), 1.5);
    EXPECT_EQ(extract<NonnegativeScalar>(history), 3.0);
    EXPECT_TRUE(history.empty());
  }

  TEST(HistoryTransferTest, ReturnsDataAtCoincidentPoint)
  {
    const auto points = patch_points();
    std::vector<std::vector<Value>> data;
    data.reserve(points.size());
    for (const auto& point : points)
      data.push_back({tensor_value(isochoric_tensor(point)), Scalar{point(0) + 2.0 * point(1)}});

    const auto result = interpolate(data, points, points[17], moving_least_squares);
    ASSERT_EQ(result.size(), data[17].size());
    FOUR_C_EXPECT_NEAR(tensor_of(result[0]), tensor_of(data[17][0]), 0.0);
    EXPECT_EQ(scalar_of(result[1]), scalar_of(data[17][1]));
  }

  TEST(HistoryTransferTest, TakesDataOfClosestPoint)
  {
    const auto points = patch_points();
    std::vector<std::vector<Value>> data;
    data.reserve(points.size());
    for (const auto& point : points)
    {
      data.push_back({tensor_value(isochoric_tensor(point)), NonnegativeScalar{point(0) + 2.0},
          Scalar{static_cast<double>(data.size())}});
    }

    // a target between the points, closest to points[17] = (0, 0.6, -1.2)
    const auto result = interpolate(
        data, points, make_vector(0.1, 0.7, -1.1), Parameters{.method = Method::closest_point});
    ASSERT_EQ(result.size(), data[17].size());
    FOUR_C_EXPECT_NEAR(tensor_of(result[0]), tensor_of(data[17][0]), 0.0);
    EXPECT_EQ(scalar_of(result[1]), scalar_of(data[17][1]));
    EXPECT_EQ(scalar_of(result[2]), 17);
  }

  TEST(HistoryTransferTest, ClipsNonnegativeScalars)
  {
    const auto points = patch_points();
    std::vector<std::vector<Value>> data;
    data.reserve(points.size());
    for (const auto& point : points)
      data.push_back({NonnegativeScalar{std::max(0.0, 2.0 * point(0))}});

    // the linear extrapolation of the data would be negative far outside of the patch
    const auto result = interpolate(data, points, make_vector(-3, 0, 0), moving_least_squares);
    EXPECT_GE(scalar_of(result[0]), 0.0);
  }

  TEST(HistoryTransferTest, PreservesDeterminantOfIsochoricTensors)
  {
    const auto points = patch_points();
    std::vector<std::vector<Value>> data;
    data.reserve(points.size());
    for (const auto& point : points) data.push_back({tensor_value(isochoric_tensor(point))});

    for (const auto& target : {make_vector(0.1, 0.2, -0.1), make_vector(0.9, -0.4, 0.2)})
    {
      const Core::LinAlg::Matrix<3, 3> F =
          tensor_of(interpolate(data, points, target, moving_least_squares)[0]);
      EXPECT_NEAR(F.determinant(), 1.0, 1.0e-12);

      // the weighted average of the eigenvalues smooths the linearly varying stretch
      Core::LinAlg::Matrix<3, 3> error(isochoric_tensor(target));
      error.update(-1.0, F, 1.0);
      EXPECT_LT(error.norm2(), 0.06);
    }
  }

  //! a plane strain tensor F = R * U with a rotation about z and an in-plane stretch, whose
  //! eigenvalues pass the out-of-plane eigenvalue 1 across the patch
  Core::LinAlg::Matrix<3, 3> plane_strain_tensor(const Core::LinAlg::Matrix<3, 1>& x)
  {
    Core::LinAlg::Matrix<3, 1> rotation_vector = make_vector(0.0, 0.0, 0.2 * x(0));
    const Core::LinAlg::Matrix<3, 3> R =
        Core::LinAlg::calc_rot_matrix_from_rot_vect(rotation_vector);

    const double angle = 0.3 * x(1);
    const double l1 = 1.0 + 0.05 * x(0);
    const double l2 = 1.02 - 0.04 * x(1);
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    Core::LinAlg::Matrix<3, 3> U(Core::LinAlg::Initialization::zero);
    U(0, 0) = c * c * l1 + s * s * l2;
    U(1, 1) = s * s * l1 + c * c * l2;
    U(0, 1) = U(1, 0) = c * s * (l1 - l2);
    U(2, 2) = 1.0;

    Core::LinAlg::Matrix<3, 3> F;
    F.multiply(R, U);
    return F;
  }

  TEST(HistoryTransferTest, KeepsPlaneStrainTensorsPlane)
  {
    const auto points = patch_points();
    std::vector<std::vector<Value>> data;
    data.reserve(points.size());
    for (const auto& point : points) data.push_back({tensor_value(plane_strain_tensor(point))});

    for (const auto& target :
        {make_vector(0.1, 0.2, -0.1), make_vector(-0.7, 0.5, 0.3), make_vector(0.4, -0.9, 0.0)})
    {
      const Core::LinAlg::Matrix<3, 3> F =
          tensor_of(interpolate(data, points, target, moving_least_squares)[0]);
      EXPECT_NEAR(F(0, 2), 0.0, 1.0e-12);
      EXPECT_NEAR(F(1, 2), 0.0, 1.0e-12);
      EXPECT_NEAR(F(2, 0), 0.0, 1.0e-12);
      EXPECT_NEAR(F(2, 1), 0.0, 1.0e-12);
      EXPECT_NEAR(F(2, 2), 1.0, 1.0e-12);
    }
  }

  TEST(HistoryTransferTest, ReproducesLinearFields)
  {
    // the points of the patch lie on a grid, so the Delaunay triangulation is not unique
    const auto points = patch_points();

    // a linear scalar, and a tensor R_z(alpha) diag(exp(l)) with alpha and l linear: rotations
    // about a common axis and stretches with common eigenvectors commute, so the log-Euclidean mean
    // with weights that reproduce linear fields (barycentric coordinates or the shape functions of
    // moving least squares) is the tensor at the target
    const auto scalar = [](const Core::LinAlg::Matrix<3, 1>& x)
    { return 1.0 + 0.3 * x(0) - 0.2 * x(1) + 0.5 * x(2); };
    const auto tensor = [](const Core::LinAlg::Matrix<3, 1>& x)
    {
      const Core::LinAlg::Matrix<3, 3> R = Core::LinAlg::calc_rot_matrix_from_rot_vect(
          make_vector(0.0, 0.0, 0.2 * x(0) - 0.1 * x(2)));
      Core::LinAlg::Matrix<3, 3> U(Core::LinAlg::Initialization::zero);
      U(0, 0) = std::exp(0.1 * x(1));
      U(1, 1) = std::exp(-0.2 * x(0) + 0.1 * x(2));
      U(2, 2) = std::exp(0.05 * x(0));
      Core::LinAlg::Matrix<3, 3> F;
      F.multiply(R, U);
      return F;
    };
    std::vector<std::vector<Value>> data;
    for (const auto& point : points)
      data.push_back({NonnegativeScalar{scalar(point)}, tensor_value(tensor(point))});

    for (const Method method : {Method::delaunay, Method::moving_least_squares})
    {
      for (const auto& target :
          {make_vector(0.1, 0.2, -0.1), make_vector(-0.75, 0.33, 1.05), make_vector(0.3, 0.3, 0.3)})
      {
        const auto result = interpolate(data, points, target, Parameters{.method = method});
        EXPECT_NEAR(scalar_of(result[0]), scalar(target), 1.0e-12);
        FOUR_C_EXPECT_NEAR(tensor_of(result[1]), tensor(target), 1.0e-12);
      }
    }
  }

  TEST(HistoryTransferTest, ReproducesLinearFieldsWithLocalWeights)
  {
    // with a fast decay, the far points of the patch hardly contribute and the moment matrix of
    // moving least squares is badly conditioned
    const auto points = patch_points();
    const auto scalar = [](const Core::LinAlg::Matrix<3, 1>& x)
    { return 1.0 + 0.3 * x(0) - 0.2 * x(1) + 0.5 * x(2); };
    const Core::LinAlg::Matrix<3, 3> tensor = isochoric_tensor(make_vector(0.1, 0.2, 0.3));
    std::vector<std::vector<Value>> data;
    for (const auto& point : points)
      data.push_back({NonnegativeScalar{scalar(point)}, Scalar{1.0}, tensor_value(tensor)});

    for (const double weight_decay : {10.0, 20.0, 40.0})
    {
      for (const auto& target :
          {make_vector(0.1, 0.2, -0.1), make_vector(0.29, -0.31, 0.3), make_vector(-1.1, 0.5, 1.0)})
      {
        const auto result = interpolate(data, points, target,
            Parameters{.method = Method::moving_least_squares, .weight_decay = weight_decay});
        // up to the conditioning of the moment matrix; the constant is the sum of the shape
        // functions, which the weighted mean of the tensors requires to be one up to 1e-8
        EXPECT_NEAR(scalar_of(result[0]), scalar(target), 1.0e-8) << weight_decay;
        EXPECT_NEAR(scalar_of(result[1]), 1.0, 1.0e-8) << weight_decay;
        FOUR_C_EXPECT_NEAR(tensor_of(result[2]), tensor, 1.0e-8);
      }
    }
  }

  TEST(HistoryTransferTest, InterpolatesIn2D)
  {
    // points of a 2D element patch with a linear scalar and plane strain tensors
    std::vector<Core::LinAlg::Matrix<2, 1>> points;
    std::vector<std::vector<Value>> data;
    for (int j = -2; j <= 2; ++j)
    {
      for (int i = -2; i <= 2; ++i)
      {
        Core::LinAlg::Matrix<2, 1> point;
        point(0) = 0.6 * i;
        point(1) = 0.6 * j;
        points.push_back(point);
        data.push_back({Scalar{1.0 + 2.0 * point(0) - 3.0 * point(1)},
            tensor_value(plane_strain_tensor(make_vector(point(0), point(1), 0.0)))});
      }
    }

    Core::LinAlg::Matrix<2, 1> target;
    target(0) = 0.1;
    target(1) = -0.7;
    const auto result = interpolate(data, points, target, moving_least_squares);
    EXPECT_NEAR(scalar_of(result[0]), 1.0 + 2.0 * 0.1 + 3.0 * 0.7, 1.0e-12);
    const Core::LinAlg::Matrix<3, 3> F = tensor_of(result[1]);
    EXPECT_NEAR(F(0, 2), 0.0, 1.0e-12);
    EXPECT_NEAR(F(1, 2), 0.0, 1.0e-12);
    EXPECT_NEAR(F(2, 2), 1.0, 1.0e-12);
  }
}  // namespace
