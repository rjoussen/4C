// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_FEM_GEOMETRY_MESH_QUALITY_HPP
#define FOUR_C_FEM_GEOMETRY_MESH_QUALITY_HPP

#include "4C_config.hpp"

#include "4C_fem_general_cell_type.hpp"
#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_fem_general_utils_interpolation.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_linalg_tensor.hpp"
#include "4C_linalg_tensor_conversion.hpp"
#include "4C_linalg_vector.hpp"
#include "4C_utils_exceptions.hpp"
#include "4C_utils_fad.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <span>

FOUR_C_NAMESPACE_OPEN

namespace Core::FE
{
  class Discretization;
}  // namespace Core::FE

/*!
 * @brief Mesh quality in the target-matrix optimization paradigm (TMOP)
 *
 * A local metric mu(T) of the weighted Jacobian T = A W^-1 (A: Jacobian at a sample point, W:
 * target, e.g., of the initial mesh) measures how far T is from a rotation (Knupp, Eng. Comput.
 * 2012; Dobrev et al., SIAM J. Sci. Comput. 2019).
 */
namespace Core::Geo::MeshQuality
{
  //! Parameters of the local metric (see metric())
  struct Parameters
  {
    //! weight of the size metric relative to the shape metric
    double size_weight = 1.0;

    //! penalize only volume ratios above one
    bool size_growth_only = false;
  };

  using CellTypes = Core::FE::LagrangeCellTypes;

  /*!
   * @brief Shape metric |T|^2 / (d det(T)^(2/d)) - 1 (mu_2 in 2D, mu_303 in 3D of Dobrev et al.)
   *
   * @param t Weighted Jacobian T with det(T) > 0
   * @return Zero iff T is a scaled rotation; a barrier for det(T) -> 0
   */
  template <typename T, std::size_t dim>
  T shape_metric(const Core::LinAlg::Tensor<T, dim, dim>& t)
  {
    constexpr auto d = static_cast<double>(dim);
    return Core::LinAlg::ddot(t, t) / (d * std::pow(Core::LinAlg::det(t), 2.0 / d)) - 1.0;
  }

  /*!
   * @brief Size metric of the volume ratio tau = det(T)
   *
   * @param tau Volume ratio, > 0
   * @param growth_only Use (tau - 1)^3 / tau^2 for tau > 1 and zero otherwise (C^2 at tau = 1)
   * @return tau + 1/tau - 2 (a barrier for tau -> 0), or the growth-only variant
   */
  template <typename T>
  T size_metric(const T& tau, const bool growth_only)
  {
    if (!growth_only) return tau + 1.0 / tau - 2.0;
    if (!(Core::FADUtils::cast_to_double(tau) > 1.0)) return 0.0;
    const T excess = tau - 1.0;
    return excess * excess * excess / (tau * tau);
  }

  /*!
   * @brief Local size + shape metric, zero iff T is a rotation
   *
   * @param t Weighted Jacobian T
   * @param parameters Parameters of the metric
   * @return shape metric + size_weight * size metric, infinity for det(T) <= 0
   */
  template <typename T, std::size_t dim>
  T metric(const Core::LinAlg::Tensor<T, dim, dim>& t, const Parameters& parameters)
  {
    const T tau = Core::LinAlg::det(t);
    if (!(Core::FADUtils::cast_to_double(tau) > 0.0))
      return std::numeric_limits<double>::infinity();

    return shape_metric(t) + parameters.size_weight * size_metric(tau, parameters.size_growth_only);
  }

  /*!
   * @brief Shape function derivatives with respect to xi at the nodes (the sample points)
   *
   * @return For each node n, the matrix d N_a / d xi_j (j, a) at node n
   */
  template <Core::FE::CellType celltype>
  std::array<Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::num_nodes(celltype)>,
      Core::FE::num_nodes(celltype)>
  nodal_shape_function_derivatives()
  {
    constexpr int dim = Core::FE::dim<celltype>;
    constexpr int num_nodes = Core::FE::num_nodes(celltype);
    const auto nodes = Core::FE::get_element_nodes_in_parameter_space<celltype>();

    std::array<Core::LinAlg::Matrix<dim, num_nodes>, num_nodes> derivatives;
    for (int n = 0; n < num_nodes; ++n)
    {
      Core::LinAlg::Matrix<dim, 1> xi;
      for (int d = 0; d < dim; ++d) xi(d) = nodes[n][d];
      Core::FE::shape_function_deriv1<celltype>(xi, derivatives[n]);
    }
    return derivatives;
  }

  /*!
   * @brief Jacobians of the parameter space map at the nodes (e.g., the targets W)
   *
   * @param coordinates Nodal coordinates (the d coordinates of each node)
   * @return The Jacobian at each node
   */
  template <Core::FE::CellType celltype>
  std::array<Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>,
      Core::FE::num_nodes(celltype)>
  nodal_jacobians(std::span<const double> coordinates)
  {
    constexpr int dim = Core::FE::dim<celltype>;
    constexpr int num_nodes = Core::FE::num_nodes(celltype);
    FOUR_C_ASSERT_ALWAYS(static_cast<int>(coordinates.size()) == dim * num_nodes,
        "Expected the {} coordinates of {} nodes.", dim, num_nodes);
    const Core::LinAlg::Matrix<dim, num_nodes> x(coordinates.data());
    const auto derivatives = nodal_shape_function_derivatives<celltype>();

    std::array<Core::LinAlg::Tensor<double, dim, dim>, num_nodes> jacobians;
    for (int n = 0; n < num_nodes; ++n)
      Core::LinAlg::make_matrix_view(jacobians[n]).multiply_nt(x, derivatives[n]);
    return jacobians;
  }

  /*!
   * @brief Jacobian U of the element of the cell type with unit edges (constant in parameter space)
   *
   * The ideal element: a square or cube, an equilateral triangle or prism, a regular tetrahedron,
   * or a pyramid with edges of equal length.
   *
   * @return U, such that U W^-1 maps a displacement to edge lengths of an element with Jacobian W
   */
  template <Core::FE::CellType celltype>
  Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
  unit_edge_jacobian()
  {
    constexpr double s3 = std::numbers::sqrt3;
    // the parameter spaces of quadrilaterals and hexahedra have edge length 2
    if constexpr (Core::FE::is_quad<celltype>)
    {
      return {{{0.5, 0.0}, {0.0, 0.5}}};
    }
    else if constexpr (Core::FE::is_tri<celltype>)
    {
      return {{{1.0, 0.5}, {0.0, s3 / 2.0}}};
    }
    else if constexpr (Core::FE::is_hex<celltype>)
    {
      return {{{0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.5}}};
    }
    else if constexpr (Core::FE::is_tet<celltype>)
    {
      // columns (1,0,0), (1/2,sqrt(3)/2,0), (1/2,sqrt(3)/6,sqrt(2/3))
      return {{{1.0, 0.5, 0.5}, {0.0, s3 / 2.0, s3 / 6.0}, {0.0, 0.0, std::sqrt(2.0 / 3.0)}}};
    }
    else if constexpr (Core::FE::is_wedge<celltype>)
    {
      // the parameter space has height 2
      return {{{1.0, 0.5, 0.0}, {0.0, s3 / 2.0, 0.0}, {0.0, 0.0, 0.5}}};
    }
    else
    {
      // the parameter space has a square base with edge length 2 and height 1
      static_assert(Core::FE::is_pyramid<celltype>, "Unsupported cell type.");
      return {{{0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, std::numbers::sqrt2 / 2.0}}};
    }
  }

  /*!
   * @brief Shape quality of an element (Knupp, SIAM J. Sci. Comput. 23, 2001)
   *
   * The minimum over the nodes of 1 / (1 + mu) with the shape metric mu of T = A W^-1 relative to
   * the ideal element (see unit_edge_jacobian()), which is the mean ratio d det(T)^(2/d) / |T|^2
   * (Sec. 9 of Knupp; equal to d / kappa(T) in 2D). The minimum over the nodes follows Prop. 14.1
   * for non-simplicial elements, there with the condition number kappa. The Jacobians W of the
   * ideal element are evaluated like A, so that the 4C convention for the derivatives at a pyramid
   * apex enters both alike.
   *
   * @param coordinates Nodal coordinates (the d coordinates of each node)
   * @return One for an ideal element of any size and orientation, decreasing with the distortion,
   * zero if the element is degenerate or inverted at a node
   */
  template <Core::FE::CellType celltype>
  double element_shape_quality(std::span<const double> coordinates)
  {
    constexpr int dim = Core::FE::dim<celltype>;
    constexpr int num_nodes = Core::FE::num_nodes(celltype);
    const auto jacobians = nodal_jacobians<celltype>(coordinates);

    const auto U = unit_edge_jacobian<celltype>();
    const auto nodes = Core::FE::get_element_nodes_in_parameter_space<celltype>();
    std::array<double, dim * num_nodes> ideal_coordinates;
    for (int n = 0; n < num_nodes; ++n)
    {
      for (int i = 0; i < dim; ++i)
      {
        ideal_coordinates[dim * n + i] = 0.0;
        for (int j = 0; j < dim; ++j) ideal_coordinates[dim * n + i] += U(i, j) * nodes[n][j];
      }
    }
    const auto ideal_jacobians = nodal_jacobians<celltype>(ideal_coordinates);

    double quality = 1.0;
    for (int n = 0; n < num_nodes; ++n)
    {
      const auto t = jacobians[n] * Core::LinAlg::inv(ideal_jacobians[n]);
      if (!(Core::LinAlg::det(t) > 0.0)) return 0.0;
      quality = std::min(quality, 1.0 / (1.0 + shape_metric(t)));
    }
    return quality;
  }

  /*!
   * @brief Shape qualities of the row elements in the displaced configuration
   *
   * @param discretization Discretization
   * @param displacement Nodal displacement (the first dofs of each node)
   * @return Shape quality per row element (see element_shape_quality()); NaN for other cell types
   * or dimensions (e.g., beams)
   */
  Core::LinAlg::Vector<double> element_shape_qualities(
      const Core::FE::Discretization& discretization,
      const Core::LinAlg::Vector<double>& displacement);
}  // namespace Core::Geo::MeshQuality

FOUR_C_NAMESPACE_CLOSE

#endif
