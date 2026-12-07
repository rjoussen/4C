// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_fem_geometry_element_coordtrafo.hpp"

#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_linalg_fixedsizematrix.hpp"

#include <array>

namespace
{
  using namespace FourC;

  //! a distorted hex8 element of a shear cutting simulation (one element layer in z)
  Core::LinAlg::Matrix<3, 8> distorted_hex8()
  {
    const std::array<std::array<double, 2>, 4> corners = {{{40.86837808, -3.85666747},
        {40.86750196, -3.88064969}, {40.8375721, -3.873192856}, {40.85195005, -3.854891506}}};
    Core::LinAlg::Matrix<3, 8> xyze;
    for (int i = 0; i < 8; ++i)
    {
      xyze(0, i) = corners[i % 4][0];
      xyze(1, i) = corners[i % 4][1];
      xyze(2, i) = i < 4 ? 0.0 : -0.05;
    }
    return xyze;
  }

  TEST(ElementCoordTrafoTest, FindsTheCenterOfADistortedElement)
  {
    const Core::LinAlg::Matrix<3, 8> xyze = distorted_hex8();
    Core::LinAlg::Matrix<3, 1> center(Core::LinAlg::Initialization::zero);
    for (int i = 0; i < 8; ++i)
      for (int d = 0; d < 3; ++d) center(d) += xyze(d, i) / 8.0;

    const auto xi =
        Core::Geo::current_to_volume_element_coordinates(Core::FE::CellType::hex8, xyze, center);
    ASSERT_TRUE(xi.has_value());
    for (int d = 0; d < 3; ++d) EXPECT_NEAR((*xi)(d), 0.0, 1.0e-10);
  }

  TEST(ElementCoordTrafoTest, DoesNotConvergeWhereTheElementMapFolds)
  {
    // a point outside of the element, chosen such that the first Newton step from the element
    // center lands where the isoparametric map folds (singular Jacobian), as happened during a
    // mesh regularization
    Core::LinAlg::Matrix<3, 1> point;
    point(0) = 40.859474789770083;
    point(1) = -3.8325172559823266;
    point(2) = 0.0;

    EXPECT_FALSE(Core::Geo::current_to_volume_element_coordinates(
        Core::FE::CellType::hex8, distorted_hex8(), point));
  }

  TEST(ElementCoordTrafoTest, ParameterSpaceViolationVanishesAtTheVertices)
  {
    using CellTypes = Core::FE::CelltypeSequence<Core::FE::CellType::line2,
        Core::FE::CellType::quad4, Core::FE::CellType::tri3, Core::FE::CellType::hex8,
        Core::FE::CellType::tet4, Core::FE::CellType::wedge6, Core::FE::CellType::pyramid5>;
    for (const auto celltype : Core::FE::celltype_array<CellTypes>)
    {
      Core::FE::cell_type_switch<CellTypes>(celltype,
          [](auto celltype_t)
          {
            constexpr Core::FE::CellType ct = celltype_t();
            constexpr unsigned dim = Core::FE::dim<ct>;
            const auto center = Core::FE::get_local_center_position<dim>(ct);
            EXPECT_LT(Core::Geo::parameter_space_violation(center, ct), 0.0);
            // inside at the center, on the bounds at the vertices, outside beyond them
            for (const auto& vertex : Core::FE::get_element_nodes_in_parameter_space<ct>())
            {
              Core::LinAlg::Matrix<dim, 1> on_bound;
              Core::LinAlg::Matrix<dim, 1> beyond;
              for (unsigned d = 0; d < dim; ++d)
              {
                on_bound(d) = vertex[d];
                beyond(d) = center(d) + 1.1 * (vertex[d] - center(d));
              }
              EXPECT_NEAR(Core::Geo::parameter_space_violation(on_bound, ct), 0.0, 1.0e-14)
                  << Core::FE::cell_type_to_string(ct);
              EXPECT_GT(Core::Geo::parameter_space_violation(beyond, ct), 0.0)
                  << Core::FE::cell_type_to_string(ct);
            }
          });
    }
  }

  TEST(ElementCoordTrafoTest, LocatesPointsInBothHalvesOfAPyramid)
  {
    // the pyramid in its parameter space
    Core::LinAlg::Matrix<3, 5> xyze;
    const auto nodes =
        Core::FE::get_element_nodes_in_parameter_space<Core::FE::CellType::pyramid5>();
    for (int i = 0; i < 5; ++i)
      for (int d = 0; d < 3; ++d) xyze(d, i) = nodes[i][d];

    for (const double r : {-0.4, 0.4})
    {
      Core::LinAlg::Matrix<3, 1> point;
      point(0) = r;
      point(1) = 0.2;
      point(2) = 0.3;
      const auto xi = Core::Geo::current_to_volume_element_coordinates(
          Core::FE::CellType::pyramid5, xyze, point);
      ASSERT_TRUE(xi.has_value());
      for (int d = 0; d < 3; ++d) EXPECT_NEAR((*xi)(d), point(d), 1.0e-12);
    }
  }

  TEST(ElementCoordTrafoTest, InvertsTheMapOfSurfaceElementsIn2D)
  {
    using CellTypes =
        Core::FE::CelltypeSequence<Core::FE::CellType::quad4, Core::FE::CellType::quad8,
            Core::FE::CellType::quad9, Core::FE::CellType::tri3, Core::FE::CellType::tri6>;
    for (const auto celltype : Core::FE::celltype_array<CellTypes>)
    {
      Core::FE::cell_type_switch<CellTypes>(celltype,
          [](auto celltype_t)
          {
            constexpr Core::FE::CellType ct = celltype_t();
            constexpr int num_nodes = Core::FE::num_nodes(ct);
            // the nodes of the parameter space under a nonlinear map, in two dimensions
            Core::LinAlg::Matrix<2, num_nodes> xyze;
            const auto nodes = Core::FE::get_element_nodes_in_parameter_space<ct>();
            for (int i = 0; i < num_nodes; ++i)
            {
              const double r = nodes[i][0];
              const double s = nodes[i][1];
              xyze(0, i) = 5.0 + 1.3 * r + 0.2 * s + 0.1 * r * s;
              xyze(1, i) = -3.0 - 0.1 * r + 0.9 * s + 0.05 * s * s;
            }

            Core::LinAlg::Matrix<2, 1> xi_target;
            xi_target(0) =
                ct == Core::FE::CellType::tri3 || ct == Core::FE::CellType::tri6 ? 0.2 : 0.3;
            xi_target(1) =
                ct == Core::FE::CellType::tri3 || ct == Core::FE::CellType::tri6 ? 0.3 : -0.4;
            Core::LinAlg::Matrix<num_nodes, 1> shape_functions;
            Core::FE::shape_function<ct>(xi_target, shape_functions);
            Core::LinAlg::Matrix<3, 1> point(Core::LinAlg::Initialization::zero);
            for (int i = 0; i < num_nodes; ++i)
              for (int d = 0; d < 2; ++d) point(d) += shape_functions(i) * xyze(d, i);

            const auto xi = Core::Geo::current_to_volume_element_coordinates(ct, xyze, point);
            ASSERT_TRUE(xi.has_value()) << Core::FE::cell_type_to_string(ct);
            for (int d = 0; d < 2; ++d)
              EXPECT_NEAR((*xi)(d), xi_target(d), 1.0e-10) << Core::FE::cell_type_to_string(ct);
            EXPECT_EQ((*xi)(2), 0.0);
          });
    }
  }
}  // namespace
