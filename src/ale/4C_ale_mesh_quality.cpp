// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_ale_mesh_quality.hpp"

#include "4C_fem_discretization.hpp"
#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_element.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_io_input_spec_builders.hpp"
#include "4C_linalg_tensor.hpp"
#include "4C_utils_exceptions.hpp"

#include <Sacado.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace
{
  template <typename T, std::size_t dim>
  using Matrix = Core::LinAlg::Tensor<T, dim, dim>;

  /*!
   * @brief See ALE::evaluate_mesh_quality_potential(), which has the same arguments
   *
   * The nodal metric depends on the displacements only through the nodal Jacobian J, linearly:
   * dJ(i,j) / dx(a,i) = dN_a / dxi_j. Differentiating with respect to the dim^2 entries of J and
   * applying the chain rule is much cheaper than differentiating with respect to all dofs.
   */
  template <Core::FE::CellType celltype>
  double evaluate_potential(std::span<const double> reference_coordinates,
      std::span<const double> displacements, std::span<const double> target_coordinates,
      const ALE::MeshQualityParameters& parameters, Core::LinAlg::SerialDenseVector& residual,
      Core::LinAlg::SerialDenseMatrix& stiffness)
  {
    constexpr int dim = Core::FE::dim<celltype>;
    constexpr int num_nodes = Core::FE::num_nodes(celltype);
    constexpr int num_dofs = dim * num_nodes;
    constexpr int num_entries = dim * dim;
    using FirstOrder = Sacado::Fad::SFad<double, num_entries>;
    using SecondOrder = Sacado::Fad::SFad<FirstOrder, num_entries>;

    std::array<double, num_dofs> coordinates;
    for (int i = 0; i < num_dofs; ++i) coordinates[i] = reference_coordinates[i] + displacements[i];
    const auto jacobians =
        Core::Geo::MeshQuality::nodal_jacobians<celltype>(std::span<const double>(coordinates));
    // the target matrices: the Jacobians of the target configuration at the nodes
    const auto target_jacobians =
        Core::Geo::MeshQuality::nodal_jacobians<celltype>(target_coordinates);
    const auto shape_derivatives =
        Core::Geo::MeshQuality::nodal_shape_function_derivatives<celltype>();

    const Core::Geo::MeshQuality::Parameters metric_parameters = parameters.metric();
    residual.size(num_dofs);
    stiffness.shape(num_dofs, num_dofs);
    double energy = 0.0;
    for (int n = 0; n < num_nodes; ++n)
    {
      FOUR_C_ASSERT_ALWAYS(Core::LinAlg::det(target_jacobians[n]) > 0.0,
          "The mesh quality is not defined relative to an inverted target configuration.");
      Matrix<SecondOrder, dim> jacobian;
      for (int i = 0; i < dim; ++i)
      {
        for (int j = 0; j < dim; ++j)
        {
          const int k = dim * i + j;
          jacobian(i, j) =
              SecondOrder(num_entries, k, FirstOrder(num_entries, k, jacobians[n](i, j)));
        }
      }
      const SecondOrder local =
          Core::Geo::MeshQuality::metric(
              jacobian * Core::LinAlg::inv(target_jacobians[n]), metric_parameters) /
          num_nodes;
      if (!std::isfinite(local.val().val()))
      {
        for (int i = 0; i < num_dofs; ++i) residual(i) = std::numeric_limits<double>::infinity();
        stiffness.shape(num_dofs, num_dofs);
        return std::numeric_limits<double>::infinity();
      }
      energy += local.val().val();

      // the Hessian with respect to J times the derivative of J with respect to the displacements
      const Core::LinAlg::Matrix<dim, num_nodes>& dN = shape_derivatives[n];
      std::array<std::array<double, num_dofs>, num_entries> hessian_times_dJ{};
      for (int ij = 0; ij < num_entries; ++ij)
        for (int b = 0; b < num_nodes; ++b)
          for (int k = 0; k < dim; ++k)
            for (int l = 0; l < dim; ++l)
              hessian_times_dJ[ij][dim * b + k] += local.dx(ij).dx(dim * k + l) * dN(l, b);

      for (int a = 0; a < num_nodes; ++a)
      {
        for (int i = 0; i < dim; ++i)
        {
          for (int j = 0; j < dim; ++j)
          {
            residual(dim * a + i) += local.dx(dim * i + j).val() * dN(j, a);
            for (int c = 0; c < num_dofs; ++c)
              stiffness(dim * a + i, c) += dN(j, a) * hessian_times_dJ[dim * i + j][c];
          }
        }
      }
    }

    if (parameters.limiting_weight != 0.0)
    {
      const Matrix<double, dim> U = Core::Geo::MeshQuality::unit_edge_jacobian<celltype>();
      for (int n = 0; n < num_nodes; ++n)
      {
        // the displacement of the node in units of the element size, S u with S = U W^-1: the term
        // is (w / number of nodes) |S u|^2 with the Hessian 2 (w / number of nodes) S^T S
        const Matrix<double, dim> scaling = U * Core::LinAlg::inv(target_jacobians[n]);
        const Matrix<double, dim> hessian = (2.0 * parameters.limiting_weight / num_nodes) *
                                            Core::LinAlg::transpose(scaling) * scaling;
        for (int i = 0; i < dim; ++i)
        {
          for (int j = 0; j < dim; ++j)
          {
            const double u_i = displacements[dim * n + i];
            const double u_j = displacements[dim * n + j];
            energy += 0.5 * u_i * hessian(i, j) * u_j;
            residual(dim * n + i) += hessian(i, j) * u_j;
            stiffness(dim * n + i, dim * n + j) += hessian(i, j);
          }
        }
      }
    }
    return energy;
  }
}  // namespace

Core::IO::InputSpec ALE::mesh_quality_spec(
    Core::IO::InputSpecBuilders::StoreFunction<MeshQualityParameters> store)
{
  using namespace Core::IO::InputSpecBuilders;
  return group<MeshQualityParameters>("MESH QUALITY",
      {
          parameter<double>("SIZE_WEIGHT",
              {.description =
                      "Weight w of the element size term relative to the element shape term. For "
                      "small deviations, the potential acts like a linear elastic material with "
                      "the Poisson ratio (9w - 2) / (2 (9w + 1)), e.g., 0 for w = 2/9 and 0.35 for "
                      "w = 1. This or LIMITING_WEIGHT has to be positive: the shape term alone "
                      "does not determine the element sizes.",
                  .default_value = 1.0,
                  .validator = Validators::positive_or_zero<double>(),
                  .store = in_struct(&MeshQualityParameters::size_weight)}),
          parameter<double>("LIMITING_WEIGHT",
              {.description =
                      "Weight of the limiting term relative to the element shape term: the squared "
                      "nodal displacement relative to the element size (Dobrev et al., SIAM J. "
                      "Sci. Comput. 41, 2019, Sec. 4.3.1). It keeps the nodes close to the "
                      "reference configuration (for solids: the current one). A small weight "
                      "(e.g., 0.001) without the size term makes the mesh movement unique while "
                      "element sizes adapt freely.",
                  .default_value = 0.0,
                  .validator = Validators::positive_or_zero<double>(),
                  .store = in_struct(&MeshQualityParameters::limiting_weight)}),
          parameter<bool>("SIZE_GROWTH_ONLY",
              {.description =
                      "Restrict the size term to elements larger than their target, as "
                      "(v - 1)^3 / v^2 of the volume ratio v > 1: elements may shrink freely. "
                      "Requires a positive LIMITING_WEIGHT for a unique mesh movement.",
                  .default_value = false,
                  .store = in_struct(&MeshQualityParameters::size_growth_only)}),
      },
      {.description = "Parameters of the mesh quality potential (target-matrix optimization)",
          .required = false,
          .store = std::move(store)});
}

double ALE::evaluate_mesh_quality_potential(const Core::FE::CellType celltype,
    std::span<const double> reference_coordinates, std::span<const double> displacements,
    const MeshQualityParameters& parameters, Core::LinAlg::SerialDenseVector& residual,
    Core::LinAlg::SerialDenseMatrix& stiffness, std::span<const double> target_coordinates)
{
  return Core::FE::cell_type_switch<Core::Geo::MeshQuality::CellTypes>(celltype,
      [&](auto celltype_t)
      {
        constexpr Core::FE::CellType cell = celltype_t();
        constexpr int num_dofs = Core::FE::dim<cell> * Core::FE::num_nodes(cell);
        FOUR_C_ASSERT_ALWAYS(std::cmp_equal(reference_coordinates.size(), num_dofs) &&
                                 std::cmp_equal(displacements.size(), num_dofs) &&
                                 std::cmp_equal(target_coordinates.size(), num_dofs),
            "Expected {} nodal coordinates and displacements.", num_dofs);

        return evaluate_potential<cell>(reference_coordinates, displacements, target_coordinates,
            parameters, residual, stiffness);
      });
}

void ALE::evaluate_mesh_quality_potential(const Core::Elements::Element& element,
    const Core::FE::Discretization& discretization, const std::vector<int>& lm,
    const Teuchos::ParameterList& params, Core::LinAlg::SerialDenseVector& residual,
    Core::LinAlg::SerialDenseMatrix& stiffness)
{
  // the metrics need square Jacobians: elements of a lower dimension than the space, e.g., surface
  // elements in 3D, would need metrics in their tangent spaces
  const int dim = Core::FE::get_dimension(element.shape());
  FOUR_C_ASSERT_ALWAYS(std::cmp_equal(dim, discretization.n_dim()),
      "The mesh quality requires elements of the dimension of the problem, but element {} is {}D "
      "in a {}D problem.",
      element.id(), dim, discretization.n_dim());
  std::vector<double> reference_coordinates;
  for (int i = 0; i < element.num_node(); ++i)
    for (int d = 0; d < dim; ++d) reference_coordinates.push_back(element.nodes()[i]->x()[d]);

  std::vector<double> target_coordinates = reference_coordinates;
  if (discretization.has_state("mesh quality target"))
  {
    const std::vector<double> target_displacements =
        Core::FE::extract_values(*discretization.get_state("mesh quality target"), lm);
    for (std::size_t i = 0; i < target_coordinates.size(); ++i)
      target_coordinates[i] += target_displacements[i];
  }

  evaluate_mesh_quality_potential(element.shape(), reference_coordinates,
      Core::FE::extract_values(*discretization.get_state("dispnp"), lm),
      params.get<MeshQualityParameters>(mesh_quality_parameters_name), residual, stiffness,
      target_coordinates);
}

FOUR_C_NAMESPACE_CLOSE
