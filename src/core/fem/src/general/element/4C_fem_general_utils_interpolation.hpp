// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_FEM_GENERAL_UTILS_INTERPOLATION_HPP
#define FOUR_C_FEM_GENERAL_UTILS_INTERPOLATION_HPP

#include "4C_config.hpp"

#include "4C_fem_general_cell_type.hpp"
#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_linalg_fixedsizematrix.hpp"

#include <span>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::FE
{
  //! 2D and 3D Lagrange cell types without the mixed-order quad6, hex16 and hex18
  using LagrangeCellTypes = CelltypeSequence<CellType::hex8, CellType::hex20, CellType::hex27,
      CellType::tet4, CellType::tet10, CellType::wedge6, CellType::wedge15, CellType::pyramid5,
      CellType::quad4, CellType::quad8, CellType::quad9, CellType::tri3, CellType::tri6>;

  /*!
   * @brief calculate and return the value of the quantity at position xi based on the
   * quantity node vector
   *
   * @tparam distype        discretization type of element
   * @param xi              position to project to in local coordinates
   * @param nodal_quantity  nodal vector of the quantity to be projected
   * @return quantities projected to position xi
   */
  template <CellType celltype>
  std::vector<double> interpolate_to_xi(const Core::LinAlg::Matrix<Core::FE::dim<celltype>, 1>& xi,
      std::span<const double> nodal_quantity)
  {
    constexpr int num_nodes = Core::FE::num_nodes(celltype);

    Core::LinAlg::Matrix<num_nodes, 1> shapefunct(Core::LinAlg::Initialization::zero);
    Core::FE::shape_function<celltype>(xi, shapefunct);

    const int num_dof_per_node = static_cast<int>(nodal_quantity.size()) / num_nodes;
    std::vector<double> projected_quantities(num_dof_per_node, 0.0);

    for (int dof = 0; dof < num_dof_per_node; ++dof)
    {
      for (int i = 0; i < num_nodes; ++i)
      {
        projected_quantities[dof] += nodal_quantity[i * num_dof_per_node + dof] * shapefunct(i);
      }
    }

    return projected_quantities;
  }

  /*!
   * @brief interpolate_to_xi() for a cell type given at runtime
   *
   * @param celltype Cell type (see LagrangeCellTypes)
   * @param xi Position in local coordinates, as many as the dimension of the cell type
   * @param nodal_quantity Nodal vector of the quantity
   * @return Quantities at xi
   */
  inline std::vector<double> interpolate_to_xi(
      CellType celltype, std::span<const double> xi, std::span<const double> nodal_quantity)
  {
    return cell_type_switch<LagrangeCellTypes>(celltype,
        [&](auto celltype_t)
        {
          constexpr CellType cell = celltype_t();
          return interpolate_to_xi<cell>(
              Core::LinAlg::Matrix<dim<cell>, 1>(xi.data()), nodal_quantity);
        });
  }
}  // namespace Core::FE

FOUR_C_NAMESPACE_CLOSE

#endif