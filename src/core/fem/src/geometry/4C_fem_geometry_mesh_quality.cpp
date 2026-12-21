// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_fem_geometry_mesh_quality.hpp"

#include "4C_fem_discretization.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_geometry_position_array.hpp"
#include "4C_linalg_utils_sparse_algebra_manipulation.hpp"

#include <limits>

FOUR_C_NAMESPACE_OPEN

Core::LinAlg::Vector<double> Core::Geo::MeshQuality::element_shape_qualities(
    const Core::FE::Discretization& discretization,
    const Core::LinAlg::Vector<double>& displacement)
{
  Core::LinAlg::Vector<double> col_displacement(*discretization.dof_col_map());
  Core::LinAlg::export_to(displacement, col_displacement);

  Core::LinAlg::Vector<double> qualities(*discretization.element_row_map());
  for (auto element_ref : discretization.my_row_element_range())
  {
    const Core::Elements::Element& element = *element_ref.user_element();
    qualities.get_values()[qualities.get_map().lid(element_ref.global_id())] =
        Core::FE::cell_type_switch<CellTypes>(
            element.shape(),
            [&](auto celltype_t)
            {
              constexpr Core::FE::CellType celltype = celltype_t();
              constexpr int dim = Core::FE::dim<celltype>;
              constexpr int num_nodes = Core::FE::num_nodes(celltype);
              if (dim != static_cast<int>(discretization.n_dim()))
                return std::numeric_limits<double>::quiet_NaN();

              Core::LinAlg::Matrix<dim, num_nodes> current;
              Core::Geo::fill_initial_position_array<celltype, dim>(&element, current);
              for (int node = 0; node < num_nodes; ++node)
              {
                const std::vector<double> u = Core::FE::extract_values(
                    col_displacement, discretization.dof(0, element.nodes()[node]));
                for (int d = 0; d < dim; ++d) current(d, node) += u[d];
              }
              return element_shape_quality<celltype>(
                  std::span<const double>(current.data(), dim * num_nodes));
            },
            [](auto) { return std::numeric_limits<double>::quiet_NaN(); });
  }
  return qualities;
}

FOUR_C_NAMESPACE_CLOSE
