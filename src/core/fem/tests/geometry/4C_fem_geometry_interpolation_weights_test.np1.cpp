// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_geometry_interpolation_weights.hpp"

#include <vector>

namespace
{
  using namespace FourC;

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

  //! interpolated value at the @p target from the @p values at the points
  double interpolate(const Core::Geometry::DelaunayInterpolation<3>& interpolation,
      const std::vector<double>& values, const Core::LinAlg::Matrix<3, 1>& target)
  {
    double value = 0.0;
    for (const auto& [point, weight] : interpolation.weights(target))
      value += weight * values[point];
    return value;
  }

  TEST(DelaunayInterpolationTest, InterpolatesLinearlyWithinTheRangeOfTheData)
  {
    const auto points = patch_points();
    const Core::Geometry::DelaunayInterpolation<3> interpolation(points);

    // checkerboard oscillating around 1
    std::vector<double> values;
    for (std::size_t i = 0; i < points.size(); ++i) values.push_back(i % 2 == 0 ? 1.5 : 0.5);

    for (const auto& target : {make_vector(0.1, 0.2, -0.1), make_vector(0.59, -0.61, 0.6)})
    {
      const double value = interpolate(interpolation, values, target);
      EXPECT_GE(value, 0.5);
      EXPECT_LE(value, 1.5);
    }
  }

  TEST(DelaunayInterpolationTest, InterpolatesLinearlyAtTheClosestPointOnTheConvexHull)
  {
    const auto points = patch_points();
    const Core::Geometry::DelaunayInterpolation<3> interpolation(points);
    std::vector<double> values;
    for (const auto& point : points) values.push_back(point(0) + point(1) + point(2));
    const auto value_at = [&](const Core::LinAlg::Matrix<3, 1>& target)
    { return interpolate(interpolation, values, target); };

    // outside of a face of the patch at x = -1.2, between the points of the face
    EXPECT_NEAR(value_at(make_vector(-1.5, 0.1, 0.2)), -1.2 + 0.1 + 0.2, 1.0e-12);
    // outside of an edge of the patch at x = y = -1.2
    EXPECT_NEAR(value_at(make_vector(-1.5, -1.3, 0.2)), -1.2 - 1.2 + 0.2, 1.0e-12);
    // outside of the corner (-1.2, -1.2, -1.2) of the patch
    EXPECT_NEAR(value_at(make_vector(-1.5, -1.3, -1.4)), -3.6, 1.0e-12);
  }
}  // namespace
