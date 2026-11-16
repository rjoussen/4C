// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_geometry_mesh_quality.hpp"

#include "4C_utils_exceptions.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <vector>

namespace
{
  using namespace FourC;

  constexpr auto cell_types = Core::FE::celltype_array<Core::Geo::MeshQuality::CellTypes>;

  //! the nodes of the element of the cell type with unit edges
  std::vector<double> ideal(const Core::FE::CellType celltype)
  {
    return Core::FE::cell_type_switch<Core::Geo::MeshQuality::CellTypes>(celltype,
        [](auto celltype_t)
        {
          constexpr int dim = Core::FE::dim<celltype_t()>;
          const auto U = Core::Geo::MeshQuality::unit_edge_jacobian<celltype_t()>();
          std::vector<double> x;
          for (const auto& node : Core::FE::get_element_nodes_in_parameter_space<celltype_t()>())
          {
            for (int i = 0; i < dim; ++i)
            {
              double xi = 0.0;
              for (int j = 0; j < dim; ++j) xi += U(i, j) * node[j];
              x.push_back(xi);
            }
          }
          return x;
        });
  }

  //! the nodes of @p x mapped by x -> F x + c, with the leading d x d block of F in d dimensions
  std::vector<double> affine_map(const Core::FE::CellType celltype, const std::vector<double>& x,
      const Core::LinAlg::Tensor<double, 3, 3>& F)
  {
    const int dim = Core::FE::get_dimension(celltype);
    const std::array<double, 3> c = {0.3, -1.2, 2.5};
    std::vector<double> y(x.size());
    for (std::size_t node = 0; node < x.size() / dim; ++node)
    {
      for (int i = 0; i < dim; ++i)
      {
        y[dim * node + i] = c[i];
        for (int j = 0; j < dim; ++j) y[dim * node + i] += F(i, j) * x[dim * node + j];
      }
    }
    return y;
  }

  double quality(const Core::FE::CellType celltype, const std::vector<double>& coordinates)
  {
    return Core::FE::cell_type_switch<Core::Geo::MeshQuality::CellTypes>(celltype,
        [&](auto celltype_t)
        {
          return Core::Geo::MeshQuality::element_shape_quality<celltype_t()>(
              std::span<const double>(coordinates));
        });
  }

  Core::LinAlg::Tensor<double, 3, 3> diagonal(double a, double b, double c)
  {
    return Core::LinAlg::Tensor<double, 3, 3>{{{a, 0.0, 0.0}, {0.0, b, 0.0}, {0.0, 0.0, c}}};
  }

  TEST(MeshQualityTest, ShapeMetricVanishesExactlyForScaledRotations)
  {
    // a scaled rotation by 90 degrees about z
    const Core::LinAlg::Tensor<double, 3, 3> scaled_rotation{
        {{0.0, -2.0, 0.0}, {2.0, 0.0, 0.0}, {0.0, 0.0, 2.0}}};
    EXPECT_NEAR(Core::Geo::MeshQuality::shape_metric(scaled_rotation), 0.0, 1.0e-14);

    // in 2D, mu_2 = |T|^2 / (2 det(T)) - 1
    const Core::LinAlg::Tensor<double, 2, 2> scaled_rotation_2d{{{0.0, -2.0}, {2.0, 0.0}}};
    EXPECT_NEAR(Core::Geo::MeshQuality::shape_metric(scaled_rotation_2d), 0.0, 1.0e-14);
  }

  TEST(MeshQualityTest, SizeMetricVanishesExactlyForTheTargetSize)
  {
    EXPECT_EQ(Core::Geo::MeshQuality::size_metric(1.0, false), 0.0);
    EXPECT_NEAR(Core::Geo::MeshQuality::size_metric(2.0, false), 0.5, 1.0e-14);
    EXPECT_NEAR(Core::Geo::MeshQuality::size_metric(0.5, false), 0.5, 1.0e-14);
    // for growth only, shrinking is not penalized
    EXPECT_EQ(Core::Geo::MeshQuality::size_metric(0.5, true), 0.0);
    EXPECT_NEAR(Core::Geo::MeshQuality::size_metric(2.0, true), 0.25, 1.0e-14);
  }

  TEST(MeshQualityTest, MetricIsABarrier)
  {
    const Core::Geo::MeshQuality::Parameters parameters{};
    EXPECT_GT(Core::Geo::MeshQuality::metric(diagonal(1.0, 1.0, 1.0e-6), parameters), 1.0e3);
    EXPECT_EQ(Core::Geo::MeshQuality::metric(diagonal(1.0, 1.0, 0.0), parameters),
        std::numeric_limits<double>::infinity());
    EXPECT_EQ(Core::Geo::MeshQuality::metric(diagonal(1.0, 1.0, -1.0), parameters),
        std::numeric_limits<double>::infinity());
  }

  TEST(MeshQualityTest, UnitEdgeJacobianGivesUnitEdges)
  {
    for (const auto celltype : cell_types)
    {
      const int dim = Core::FE::get_dimension(celltype);
      const std::vector<double> x = ideal(celltype);
      for (const auto& line : Core::FE::get_ele_node_numbering_lines(celltype))
      {
        double length_squared = 0.0;
        for (int i = 0; i < dim; ++i)
          length_squared += std::pow(x[dim * line[1] + i] - x[dim * line[0] + i], 2);
        EXPECT_NEAR(length_squared, 1.0, 1.0e-14) << Core::FE::cell_type_to_string(celltype);
      }
    }
  }

  TEST(MeshQualityTest, IdealElementsHaveUnitQualityForAnySizeAndOrientation)
  {
    // a rotation by 0.7 about z, scaled by 3
    const double c = 3.0 * std::cos(0.7), s = 3.0 * std::sin(0.7);
    const Core::LinAlg::Tensor<double, 3, 3> R{{{c, -s, 0.0}, {s, c, 0.0}, {0.0, 0.0, 3.0}}};
    for (const auto celltype : cell_types)
    {
      const std::vector<double> x = ideal(celltype);
      EXPECT_NEAR(quality(celltype, x), 1.0, 1.0e-12) << Core::FE::cell_type_to_string(celltype);
      EXPECT_NEAR(quality(celltype, affine_map(celltype, x, R)), 1.0, 1.0e-12)
          << Core::FE::cell_type_to_string(celltype);
    }
  }

  TEST(MeshQualityTest, AffineStretchGivesAnalyticValue)
  {
    // T = diag(2, 1, ...) at all nodes: the mean ratio d det(T)^(2/d) / |T|^2
    for (const auto celltype : cell_types)
    {
      const double d = Core::FE::get_dimension(celltype);
      const std::vector<double> x = affine_map(celltype, ideal(celltype), diagonal(2.0, 1.0, 1.0));
      EXPECT_NEAR(quality(celltype, x), d * std::pow(2.0, 2.0 / d) / (d + 3.0), 1.0e-12)
          << Core::FE::cell_type_to_string(celltype);
    }
  }

  TEST(MeshQualityTest, InvertedElementHasZeroQuality)
  {
    for (const auto celltype : cell_types)
    {
      const std::vector<double> mirrored =
          affine_map(celltype, ideal(celltype), diagonal(-1.0, 1.0, 1.0));
      EXPECT_EQ(quality(celltype, mirrored), 0.0) << Core::FE::cell_type_to_string(celltype);
    }
  }
}  // namespace
