// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_fem_geometry_evaluate_at_points.hpp"

#include "4C_fem_general_element.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_general_utils_interpolation.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_fem_geometry_element_coordtrafo.hpp"
#include "4C_geometric_search_bounding_volume.hpp"
#include "4C_geometric_search_distributed_tree.hpp"
#include "4C_linalg_serialdensematrix.hpp"

#include <algorithm>
#include <utility>

FOUR_C_NAMESPACE_OPEN

namespace
{
  /*!
   * @brief Factor s such that an element scaled by 1 + s v around its center contains all points
   * with a parameter space violation up to v
   *
   * The violation is the largest of linear inequalities that define the parameter space, so the
   * factor is the inverse depth of the center. Exact for affine elements. Such points lie at most
   * s v times the element diameter outside.
   *
   * @param celltype Cell type
   * @return Factor of the violation (e.g., 1 for hexahedra, 4 for tetrahedra)
   */
  double parameter_space_scaling(const Core::FE::CellType celltype)
  {
    return -1.0 / Core::Geo::parameter_space_violation(
                      Core::FE::get_local_center_position<3>(celltype), celltype);
  }
}  // namespace

double Core::Geo::bounding_box_diagonal(
    const Core::Elements::Element& element, const NodePositionFunction& node_position)
{
  Core::LinAlg::Matrix<3, 1> lower = node_position(*element.nodes()[0]);
  Core::LinAlg::Matrix<3, 1> upper = lower;
  for (int i = 1; i < element.num_node(); ++i)
  {
    const Core::LinAlg::Matrix<3, 1> x = node_position(*element.nodes()[i]);
    for (int d = 0; d < 3; ++d)
    {
      lower(d) = std::min(lower(d), x(d));
      upper(d) = std::max(upper(d), x(d));
    }
  }
  upper.update(-1.0, lower, 1.0);
  return upper.norm2();
}

std::optional<Core::Geo::PointInElement> Core::Geo::locate_point_in_elements(
    std::span<const Core::Elements::Element* const> elements,
    const Core::LinAlg::Matrix<3, 1>& point, const NodePositionFunction& node_position)
{
  std::optional<PointInElement> location;
  for (const Core::Elements::Element* element : elements)
  {
    FOUR_C_ASSERT_ALWAYS(Core::FE::get_dimension(element->shape()) >= 2,
        "Points cannot be located in the {} element {}; only 2D and 3D cells contain points "
        "(exclude others, e.g., with the accept function of evaluate_at_points()).",
        Core::FE::cell_type_to_string(element->shape()), element->id());

    Core::LinAlg::SerialDenseMatrix xyze(3, element->num_node());
    for (int i = 0; i < element->num_node(); ++i)
    {
      const Core::LinAlg::Matrix<3, 1> x = node_position(*element->nodes()[i]);
      for (int d = 0; d < 3; ++d) xyze(d, i) = x(d);
    }

    // not converged (e.g., the map folds outside of the element): not located here
    const auto xi = Core::Geo::current_to_volume_element_coordinates(element->shape(), xyze, point);
    if (!xi) continue;

    const double violation = Core::Geo::parameter_space_violation(*xi, element->shape());
    if (!location || violation < location->violation)
      location = PointInElement{.element = element, .xi = *xi, .violation = violation};
  }
  return location;
}

std::vector<std::vector<double>> Core::Geo::interpolate_nodal_values(
    const Core::FE::Discretization& discretization, const Core::Elements::Element& element,
    const Core::LinAlg::Matrix<3, 1>& xi, std::span<const Core::LinAlg::Vector<double>> col_vectors)
{
  std::vector<std::vector<int>> node_dofs;
  for (int i = 0; i < element.num_node(); ++i)
    node_dofs.push_back(discretization.dof(0, element.nodes()[i]));

  std::vector<std::vector<double>> interpolated;
  for (const auto& vector : col_vectors)
  {
    std::vector<double> values_at_nodes;
    for (const std::vector<int>& dofs : node_dofs)
    {
      const std::vector<double> values = Core::FE::extract_values(vector, dofs);
      values_at_nodes.insert(values_at_nodes.end(), values.begin(), values.end());
    }
    interpolated.push_back(Core::FE::interpolate_to_xi(element.shape(),
        std::span(xi.data(), Core::FE::get_dimension(element.shape())), values_at_nodes));
  }
  return interpolated;
}

std::vector<std::map<int, std::vector<int>>> Core::Geo::find_candidate_elements(
    const Core::FE::Discretization& discretization,
    std::span<const Core::LinAlg::Matrix<3, 1>> positions, const double max_violation,
    const NodePositionFunction& node_position)
{
  // row element boxes, extended by the largest distance of a point with the maximum violation from
  // the element (see parameter_space_scaling())
  std::vector<std::pair<int, Core::GeometricSearch::BoundingVolume>> element_boxes;
  for (auto element_ref : discretization.my_row_element_range())
  {
    const Core::Elements::Element& element = *element_ref.user_element();
    Core::GeometricSearch::BoundingVolume box;
    for (int i = 0; i < element.num_node(); ++i) box.add_point(node_position(*element.nodes()[i]));
    box.extend_boundaries(parameter_space_scaling(element.shape()) *
                              (max_violation + Core::Geo::TOL7) *
                              bounding_box_diagonal(element, node_position) +
                          1.0e-8);
    element_boxes.emplace_back(element.id(), box);
  }

  std::vector<std::pair<int, Core::GeometricSearch::BoundingVolume>> point_boxes;
  for (std::size_t p = 0; p < positions.size(); ++p)
  {
    Core::GeometricSearch::BoundingVolume box;
    box.add_point(positions[p]);
    point_boxes.emplace_back(static_cast<int>(p), box);
  }

  std::vector<std::map<int, std::vector<int>>> candidates(positions.size());
  for (const auto& collision : Core::GeometricSearch::global_collision_search(
           element_boxes, point_boxes, discretization.get_comm()))
  {
    candidates[collision.lid_predicate][collision.pid_primitive].push_back(collision.gid_primitive);
  }

  // deterministic order
  for (auto& point_candidates : candidates)
    for (auto& [processor, ids] : point_candidates) std::ranges::sort(ids);

  return candidates;
}

FOUR_C_NAMESPACE_CLOSE
