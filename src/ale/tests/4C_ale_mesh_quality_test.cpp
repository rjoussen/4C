// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_ale_mesh_quality.hpp"

#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_fem_geometry_mesh_quality.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

namespace
{
  using namespace FourC;

  //! the value of the potential
  double energy(const Core::FE::CellType celltype, const std::vector<double>& reference,
      const std::vector<double>& displacement, const ALE::MeshQualityParameters& parameters,
      const std::vector<double>& target)
  {
    Core::LinAlg::SerialDenseVector residual;
    Core::LinAlg::SerialDenseMatrix stiffness;
    return ALE::evaluate_mesh_quality_potential(
        celltype, reference, displacement, parameters, residual, stiffness, target);
  }

  //! unit cube with node numbering of a hex8 element
  std::vector<double> unit_cube()
  {
    return {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
  }

  TEST(AleMeshQualityTest, DerivativesMatchFiniteDifferences)
  {
    // a distorted hexahedron and quadrilateral
    std::vector<double> hex = unit_cube();
    const std::vector<double> hex_perturbation{0.1, -0.05, 0.02, 0.3, 0.1, -0.1, -0.1, 0.2, 0.05,
        0.0, 0.1, -0.02, 0.2, 0.0, 0.1, 0.1, -0.1, 0.3, 0.0, 0.05, -0.1, -0.05, 0.1, 0.2};
    for (std::size_t i = 0; i < hex.size(); ++i) hex[i] += hex_perturbation[i];
    const std::vector<double> quad{0.1, -0.05, 1.3, 0.1, 0.9, 1.2, -0.1, 1.05};

    for (const auto& [celltype, reference] :
        {std::pair{Core::FE::CellType::hex8, hex}, std::pair{Core::FE::CellType::quad4, quad}})
    {
      const int num_dofs = static_cast<int>(reference.size());
      std::vector<double> displacement(num_dofs);
      for (int i = 0; i < num_dofs; ++i) displacement[i] = 0.01 * std::sin(1.0 + i);

      // the corners grow and shrink slightly, which also checks the size term for growth only
      for (bool growth_only : {false, true})
      {
        const ALE::MeshQualityParameters parameters{
            .size_weight = 0.7, .size_growth_only = growth_only, .limiting_weight = 0.3};
        Core::LinAlg::SerialDenseVector residual;
        Core::LinAlg::SerialDenseMatrix stiffness;
        ALE::evaluate_mesh_quality_potential(
            celltype, reference, displacement, parameters, residual, stiffness, reference);

        const double h = 1.0e-6;
        for (int j = 0; j < num_dofs; ++j)
        {
          std::vector<double> plus = displacement;
          std::vector<double> minus = displacement;
          plus[j] += h;
          minus[j] -= h;

          Core::LinAlg::SerialDenseVector residual_plus;
          Core::LinAlg::SerialDenseVector residual_minus;
          Core::LinAlg::SerialDenseMatrix unused;
          const double energy_plus = ALE::evaluate_mesh_quality_potential(
              celltype, reference, plus, parameters, residual_plus, unused, reference);
          const double energy_minus = ALE::evaluate_mesh_quality_potential(
              celltype, reference, minus, parameters, residual_minus, unused, reference);

          EXPECT_NEAR(residual(j), (energy_plus - energy_minus) / (2.0 * h), 1.0e-7);
          for (int i = 0; i < num_dofs; ++i)
            EXPECT_NEAR(
                stiffness(i, j), (residual_plus(i) - residual_minus(i)) / (2.0 * h), 1.0e-6);
        }
      }
    }
  }

  TEST(AleMeshQualityTest, LimitingTermMeasuresDisplacementInEdgeLengths)
  {
    // an element with unit edges as an affine image x = U xi of the parameter space
    const auto unit_edge_element = [](const Core::FE::CellType celltype)
    {
      constexpr double s3 = std::numbers::sqrt3;
      std::array<std::array<double, 3>, 3> U{};
      switch (celltype)
      {
        case Core::FE::CellType::tri3:
        case Core::FE::CellType::tri6:
        case Core::FE::CellType::wedge6:
        case Core::FE::CellType::wedge15:
          U = {{{1.0, 0.5, 0.0}, {0.0, s3 / 2.0, 0.0}, {0.0, 0.0, 0.5}}};
          break;
        case Core::FE::CellType::tet4:
        case Core::FE::CellType::tet10:
          U = {{{1.0, 0.5, 0.5}, {0.0, s3 / 2.0, s3 / 6.0}, {0.0, 0.0, std::sqrt(2.0 / 3.0)}}};
          break;
        case Core::FE::CellType::pyramid5:
          U = {{{0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, std::numbers::sqrt2 / 2.0}}};
          break;
        default:
          U = {{{0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.5}}};
      }
      return Core::FE::cell_type_switch<Core::Geo::MeshQuality::CellTypes>(celltype,
          [&](auto celltype_t)
          {
            constexpr int dim = Core::FE::dim<celltype_t()>;
            std::vector<double> x;
            for (const auto& xi : Core::FE::get_element_nodes_in_parameter_space<celltype_t()>())
            {
              for (int i = 0; i < dim; ++i)
              {
                x.push_back(0.0);
                for (int j = 0; j < dim; ++j) x.back() += U[i][j] * xi[j];
              }
            }
            return x;
          });
    };

    for (const auto celltype : Core::FE::celltype_array<Core::Geo::MeshQuality::CellTypes>)
    {
      const int dim = Core::FE::get_dimension(celltype);
      const std::vector<double> unit_edges = unit_edge_element(celltype);
      for (const auto& line : Core::FE::get_ele_node_numbering_lines(celltype))
      {
        double squared_length = 0.0;
        for (int i = 0; i < dim; ++i)
          squared_length +=
              std::pow(unit_edges[dim * line[1] + i] - unit_edges[dim * line[0] + i], 2);
        ASSERT_NEAR(squared_length, 1.0, 1.0e-14) << Core::FE::cell_type_to_string(celltype);
      }

      // a translation by d of an element with edge length 2 changes neither the shape nor the size,
      // the limiting term measures it in units of the edge length
      std::vector<double> x = unit_edges;
      for (double& coordinate : x) coordinate *= 2.0;
      const double d = 0.1;
      std::vector<double> translation(x.size(), 0.0);
      for (std::size_t i = 0; i < x.size(); i += dim) translation[i + 1] = d;
      EXPECT_NEAR(energy(celltype, x, translation, {.limiting_weight = 0.4}, x),
          0.4 * std::pow(d / 2.0, 2), 1.0e-12)
          << Core::FE::cell_type_to_string(celltype);
    }
  }

  TEST(AleMeshQualityTest, TargetConfigurationIsOptimal)
  {
    // a flat target for the unit cube: moving the cube into the target gives no energy and no
    // driving force
    std::vector<double> flat = unit_cube();
    for (int i = 0; i < 8; ++i) flat[3 * i + 2] *= 0.1;
    std::vector<double> displacement(24);
    for (int i = 0; i < 24; ++i) displacement[i] = flat[i] - unit_cube()[i];

    Core::LinAlg::SerialDenseVector residual;
    Core::LinAlg::SerialDenseMatrix stiffness;
    EXPECT_NEAR(ALE::evaluate_mesh_quality_potential(Core::FE::CellType::hex8, unit_cube(),
                    displacement, {.size_weight = 1.0}, residual, stiffness, flat),
        0.0, 1.0e-14);
    for (int i = 0; i < 24; ++i) EXPECT_NEAR(residual(i), 0.0, 1.0e-12);

    // the undeformed cube is not optimal for this target
    EXPECT_GT(
        energy(Core::FE::CellType::hex8, unit_cube(), std::vector<double>(24, 0.0), {}, flat), 0.0);
  }

  TEST(AleMeshQualityTest, PotentialOfInvertedElementIsInfinite)
  {
    std::vector<double> displacement(24, 0.0);
    displacement[3 * 6 + 2] = -1.5;
    Core::LinAlg::SerialDenseVector residual;
    Core::LinAlg::SerialDenseMatrix stiffness;
    EXPECT_EQ(ALE::evaluate_mesh_quality_potential(Core::FE::CellType::hex8, unit_cube(),
                  displacement, {}, residual, stiffness, unit_cube()),
        std::numeric_limits<double>::infinity());
    for (int i = 0; i < 24; ++i) EXPECT_EQ(residual(i), std::numeric_limits<double>::infinity());
  }
}  // namespace
