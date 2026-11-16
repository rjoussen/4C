// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_structure_new_mesh_regularization_transfer.hpp"

#include "4C_comm_exporter.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_discretization_utils.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_general_utils_interpolation.hpp"
#include "4C_fem_geometry_evaluate_at_points.hpp"
#include "4C_linalg_utils_sparse_algebra_manipulation.hpp"
#include "4C_mat_history_transfer_interpolator.hpp"
#include "4C_material_base.hpp"
#include "4C_material_parameter_base.hpp"
#include "4C_solid_ele.hpp"
#include "4C_utils_exceptions.hpp"

#include <Teuchos_TimeMonitor.hpp>

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <vector>

FOUR_C_NAMESPACE_OPEN

// Positions are 3D (zero beyond the dimension), as in the geometric search.
namespace
{
  using Discret::Elements::TransferredGaussPointValues;
  using Solid::MeshRegularization::material_id;

  //! largest parameter space violation of new points outside of the old mesh: the sliding keeps the
  //! boundary only in a weighted sense, so new points may lie slightly outside (up to 0.2 at
  //! corners forming in shear cutting); they are extrapolated
  constexpr double max_location_violation = 1.0;

  //! a point carrying the material of its new element, located among old elements of it (e.g., not
  //! in a body in contact)
  using OldStatePoint = Core::Geo::PointToEvaluate<int>;

  template <unsigned dim>
  Discret::Elements::Solid<dim>& cast_to_solid(Core::Elements::Element& element)
  {
    auto* solid = dynamic_cast<Discret::Elements::Solid<dim>*>(&element);
    FOUR_C_ASSERT_ALWAYS(solid != nullptr,
        "Mesh regularization only supports solid elements, but element {} is not one.",
        element.id());
    return *solid;
  }

  Core::LinAlg::Vector<double> column_vector(
      const Core::FE::Discretization& discretization, const Core::LinAlg::Vector<double>& vector)
  {
    Core::LinAlg::Vector<double> col_vector(*discretization.dof_col_map());
    Core::LinAlg::export_to(vector, col_vector);
    return col_vector;
  }

  //! displacement-like nodal values from a column vector (zero beyond the dimension)
  Core::LinAlg::Matrix<3, 1> nodal_values(const Core::FE::Discretization& discretization,
      const Core::Nodes::Node& node, const Core::LinAlg::Vector<double>& col_vector)
  {
    const std::vector<double> values =
        Core::FE::extract_values(col_vector, discretization.dof(0, &node));
    Core::LinAlg::Matrix<3, 1> x(Core::LinAlg::Initialization::zero);
    for (unsigned d = 0; d < discretization.n_dim(); ++d) x(d) = values[d];
    return x;
  }

  //! initial position of a node (zero beyond its dimension)
  Core::LinAlg::Matrix<3, 1> initial_position(const Core::Nodes::Node& node)
  {
    Core::LinAlg::Matrix<3, 1> x(Core::LinAlg::Initialization::zero);
    for (std::size_t d = 0; d < node.x().size(); ++d) x(d) = node.x()[d];
    return x;
  }

  //! Gauss point position in the configuration given by @p node_position
  template <unsigned dim>
  Core::LinAlg::Matrix<3, 1> gauss_point_position(const Discret::Elements::Solid<dim>& element,
      const int gp, const Core::Geo::NodePositionFunction& node_position)
  {
    std::vector<double> nodal_positions;
    for (int i = 0; i < element.num_node(); ++i)
    {
      const Core::LinAlg::Matrix<3, 1> x = node_position(*element.nodes()[i]);
      nodal_positions.insert(nodal_positions.end(), x.data(), x.data() + 3);
    }
    const std::vector<double> x = Core::FE::interpolate_to_xi(
        element.shape(), std::span(element.get_gauss_rule().point(gp), dim), nodal_positions);
    return Core::LinAlg::Matrix<3, 1>(x.data());
  }

  //! old state of the column elements and of the patches of the row elements
  struct OldStates
  {
    std::map<int, std::vector<int>> node_elements;
    std::map<int, int> materials;
    std::map<int, std::vector<Core::LinAlg::Matrix<3, 1>>> gauss_point_positions;
    //! only elements that support the transfer
    std::map<int, std::vector<TransferredGaussPointValues>> states;
  };

  /*!
   * @brief Gather the old state of the column elements and of the patches of the row elements
   *
   * @param discretization Solid discretization with the state "displacement"
   * @param old_position Current node positions of the old mesh
   * @return Old states, including those sent by the owners of off-processor patch elements
   */
  template <unsigned dim>
  OldStates gather_old_states(
      Core::FE::Discretization& discretization, const Core::Geo::NodePositionFunction& old_position)
  {
    OldStates old_states;
    old_states.node_elements = Core::FE::column_node_elements(discretization);
    for (auto element_ref : discretization.my_row_element_range())
    {
      // other elements have no state to transfer
      auto* element = dynamic_cast<Discret::Elements::Solid<dim>*>(element_ref.user_element());
      if (element == nullptr) continue;
      old_states.materials[element->id()] = material_id(*element);
      for (int gp = 0; gp < element->get_gauss_rule().num_points(); ++gp)
      {
        old_states.gauss_point_positions[element->id()].push_back(
            gauss_point_position(*element, gp, old_position));
      }
      if (auto state = element->gather_state_for_transfer(discretization))
        old_states.states[element->id()] = std::move(*state);
    }

    const Core::LinAlg::Map patch_elements =
        Core::FE::patch_element_map(discretization, old_states.node_elements);
    Core::Communication::Exporter element_exporter(
        *discretization.element_row_map(), patch_elements, discretization.get_comm());
    element_exporter.do_export(old_states.materials);
    element_exporter.do_export(old_states.gauss_point_positions);
    element_exporter.do_export(old_states.states);
    return old_states;
  }

  //! see make_patch()
  template <unsigned dim>
  struct Patch
  {
    int element;
    //! center of the Gauss points of the old element
    Core::LinAlg::Matrix<3, 1> center;
    double size;
    Mat::HistoryTransfer::Interpolator<dim> history;

    //! approximated state at a position in the old element
    [[nodiscard]] TransferredGaussPointValues approximate_state(
        const Core::LinAlg::Matrix<3, 1>& position) const
    {
      Core::LinAlg::Matrix<dim, 1> target;
      for (unsigned d = 0; d < dim; ++d) target(d) = (position(d) - center(d)) * (1.0 / size);
      return history.interpolate(target);
    }
  };


  //! old elements sharing a node with @p element
  std::set<int> node_neighbors(const OldStates& old_states, const Core::Elements::Element& element)
  {
    std::set<int> neighbors;
    for (int i = 0; i < element.num_node(); ++i)
    {
      const std::vector<int>& elements = old_states.node_elements.at(element.node_ids()[i]);
      neighbors.insert(elements.begin(), elements.end());
    }
    return neighbors;
  }

  /*!
   * @brief History at the Gauss points of the patch of an old element
   *
   * Positions are relative to the Gauss point center of @p old_element, scaled by its size.
   *
   * @param old_states Gathered old states
   * @param old_element Old element at the center of the patch
   * @param patch Ids of the patch elements; only those of the same material are used (the history
   * jumps across material interfaces)
   * @param old_position Current node positions of the old mesh
   * @param history_transfer Interpolation parameters
   * @return Patch with the interpolator of the history
   */
  template <unsigned dim>
  Patch<dim> make_patch(const OldStates& old_states, const Core::Elements::Element& old_element,
      const std::set<int>& patch, const Core::Geo::NodePositionFunction& old_position,
      const Mat::HistoryTransfer::Parameters& history_transfer)
  {
    const double h =
        Core::Geo::bounding_box_diagonal(old_element, old_position) / std::sqrt(double{dim});

    const std::vector<Core::LinAlg::Matrix<3, 1>>& own_positions =
        old_states.gauss_point_positions.at(old_element.id());
    Core::LinAlg::Matrix<3, 1> center(Core::LinAlg::Initialization::zero);
    for (const Core::LinAlg::Matrix<3, 1>& x : own_positions) center.update(1.0, x, 1.0);
    center.scale(1.0 / own_positions.size());

    std::vector<TransferredGaussPointValues> data;
    std::vector<Core::LinAlg::Matrix<dim, 1>> locations;
    for (int id : patch)
    {
      const auto state = old_states.states.find(id);
      if (state == old_states.states.end()) continue;
      if (old_states.materials.at(id) != material_id(old_element)) continue;

      const std::vector<Core::LinAlg::Matrix<3, 1>>& positions =
          old_states.gauss_point_positions.at(id);
      for (std::size_t gp = 0; gp < state->second.size(); ++gp)
      {
        data.push_back(state->second[gp]);
        Core::LinAlg::Matrix<dim, 1> x;
        for (unsigned d = 0; d < dim; ++d) x(d) = (positions[gp](d) - center(d)) * (1.0 / h);
        locations.push_back(x);
      }
    }

    return {.element = old_element.id(),
        .center = center,
        .size = h,
        .history = Mat::HistoryTransfer::Interpolator<dim>(
            std::move(data), std::move(locations), history_transfer)};
  }

  //! old and new node positions X + u and X + u + m of a mesh movement m
  struct NodeMovement
  {
    const Core::FE::Discretization& discretization;
    //! old displacement u and movement m on the column dofs
    Core::LinAlg::Vector<double> displacement;
    Core::LinAlg::Vector<double> movement;

    [[nodiscard]] Core::LinAlg::Matrix<3, 1> old_position(const Core::Nodes::Node& node) const
    {
      Core::LinAlg::Matrix<3, 1> x = initial_position(node);
      x.update(1.0, nodal_values(discretization, node, displacement), 1.0);
      return x;
    }

    [[nodiscard]] Core::LinAlg::Matrix<3, 1> new_position(const Core::Nodes::Node& node) const
    {
      Core::LinAlg::Matrix<3, 1> x = old_position(node);
      x.update(1.0, nodal_values(discretization, node, movement), 1.0);
      return x;
    }

    [[nodiscard]] bool moved(const Core::Nodes::Node& node) const
    {
      return nodal_values(discretization, node, movement).norm_inf() != 0.0;
    }

    [[nodiscard]] bool moved(const Core::Elements::Element& element) const
    {
      return std::ranges::any_of(std::span(element.nodes(), element.num_node()),
          [&](const auto* node) { return moved(*node); });
    }
  };

  bool same_material(const Core::Elements::Element& old_element, const int material)
  {
    return material_id(old_element) == material;
  }

  //! see Solid::MeshRegularization::transfer_gauss_point_states()
  template <unsigned dim>
  void transfer_states(Core::FE::Discretization& discretization,
      const Core::LinAlg::Vector<double>& displacement,
      const Core::LinAlg::Vector<double>& movement,
      const Mat::HistoryTransfer::Parameters& history_transfer)
  {
    std::optional<Teuchos::TimeMonitor> phase;
    phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 5.2 gather old state"));
    const NodeMovement nodes{discretization, column_vector(discretization, displacement),
        column_vector(discretization, movement)};
    const Core::Geo::NodePositionFunction old_position = [&](const Core::Nodes::Node& node)
    { return nodes.old_position(node); };
    const Core::Geo::NodePositionFunction new_position = [&](const Core::Nodes::Node& node)
    { return nodes.new_position(node); };
    discretization.clear_state();
    discretization.set_state(0, "displacement", displacement);
    const OldStates old_states = gather_old_states<dim>(discretization, old_position);

    phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 5.3 Gauss points"));
    // ghosted elements are evaluated as well, so they get the same state as their owners
    struct MovedElement
    {
      Discret::Elements::Solid<dim>* element;
      std::size_t first_gauss_point;
    };
    std::vector<MovedElement> moved_elements;
    std::vector<OldStatePoint> gauss_points;
    for (auto element : discretization.my_col_element_range())
    {
      if (!nodes.moved(*element.user_element())) continue;
      auto& solid = cast_to_solid<dim>(*element.user_element());
      FOUR_C_ASSERT_ALWAYS(old_states.states.contains(solid.id()),
          "The state of element {} cannot be transferred (by its material or its element "
          "technology), which is required since the mesh regularization moves its nodes. Exclude "
          "the element from the mesh movement with ALE Dirichlet conditions.",
          solid.id());

      moved_elements.push_back({.element = &solid, .first_gauss_point = gauss_points.size()});
      for (int gp = 0; gp < solid.get_gauss_rule().num_points(); ++gp)
      {
        gauss_points.push_back({.position = gauss_point_position(solid, gp, new_position),
            .data = material_id(solid)});
      }
    }

    // cache: consecutive points mostly lie in the same or neighboring old elements
    constexpr std::size_t recent_patch_count = 16;
    std::deque<Patch<dim>> recent_patches;
    const auto approximate_state = [&](const Core::Elements::Element& old_element,
                                       const Core::LinAlg::Matrix<3, 1>&,
                                       const Core::LinAlg::Matrix<3, 1>& position)
    {
      auto patch = std::ranges::find(recent_patches, old_element.id(), &Patch<dim>::element);
      if (patch == recent_patches.end())
      {
        if (recent_patches.size() == recent_patch_count) recent_patches.pop_back();
        recent_patches.push_front(make_patch<dim>(old_states, old_element,
            node_neighbors(old_states, old_element), old_position, history_transfer));
        patch = recent_patches.begin();
      }
      return patch->approximate_state(position);
    };
    const auto same_material_with_state =
        [&](const Core::Elements::Element& old_element, const int material)
    {
      return same_material(old_element, material) && old_states.states.contains(old_element.id());
    };

    std::vector<std::optional<TransferredGaussPointValues>> states_at_gauss_points =
        Core::Geo::evaluate_at_points(discretization, gauss_points, old_position, approximate_state,
            max_location_violation, same_material_with_state);

    phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 5.4 receive"));
    Core::LinAlg::Vector<double> new_displacement(displacement);
    new_displacement.update(1.0, movement, 1.0);
    discretization.clear_state();
    discretization.set_state(0, "displacement", new_displacement);
    for (const MovedElement& moved_element : moved_elements)
    {
      std::vector<TransferredGaussPointValues> states;
      for (int gp = 0; gp < moved_element.element->get_gauss_rule().num_points(); ++gp)
      {
        const std::size_t point = moved_element.first_gauss_point + gp;
        const Core::LinAlg::Matrix<3, 1>& x = gauss_points[point].position;
        FOUR_C_ASSERT_ALWAYS(states_at_gauss_points[point].has_value(),
            "Gauss point {} of element {} at ({}, {}, {}) lies outside of the old mesh with a "
            "parameter space violation above {}.",
            gp, moved_element.element->id(), x(0), x(1), x(2), max_location_violation);
        states.push_back(std::move(*states_at_gauss_points[point]));
      }
      moved_element.element->receive_transferred_state(discretization, states);
    }
    discretization.clear_state();
  }
}  // namespace

void Solid::MeshRegularization::transfer_nodal_fields(
    const Core::FE::Discretization& discretization,
    const Core::LinAlg::Vector<double>& displacement, const Core::LinAlg::Vector<double>& movement,
    const std::vector<Core::LinAlg::Vector<double>*>& nodal_fields)
{
  TEUCHOS_FUNC_TIME_MONITOR("Mesh regularization: 5.1 nodal fields");
  std::vector<Core::LinAlg::Vector<double>> old_fields;
  old_fields.reserve(nodal_fields.size());
  for (const auto* field : nodal_fields)
    old_fields.push_back(column_vector(discretization, *field));

  const NodeMovement nodes{discretization, column_vector(discretization, displacement),
      column_vector(discretization, movement)};
  const Core::Geo::NodePositionFunction old_position = [&](const Core::Nodes::Node& node)
  { return nodes.old_position(node); };

  std::vector<const Core::Nodes::Node*> moved_nodes;
  std::vector<OldStatePoint> node_points;
  for (auto node_ref : discretization.my_row_node_range())
  {
    const Core::Nodes::Node& node = *node_ref.user_node();
    if (!nodes.moved(node)) continue;
    moved_nodes.push_back(&node);
    node_points.push_back({.position = nodes.new_position(node),
        .data = material_id(*node.adjacent_elements()[0].user_element())});
  }

  const auto interpolate = [&](const Core::Elements::Element& old_element,
                               const Core::LinAlg::Matrix<3, 1>& xi,
                               const Core::LinAlg::Matrix<3, 1>&)
  { return Core::Geo::interpolate_nodal_values(discretization, old_element, xi, old_fields); };

  const std::vector<std::optional<std::vector<std::vector<double>>>> fields_at_nodes =
      Core::Geo::evaluate_at_points(discretization, node_points, old_position, interpolate,
          max_location_violation, same_material);

  for (std::size_t n = 0; n < moved_nodes.size(); ++n)
  {
    const Core::Nodes::Node& node = *moved_nodes[n];
    const Core::LinAlg::Matrix<3, 1>& x = node_points[n].position;
    if (!fields_at_nodes[n].has_value())
    {
      const Core::LinAlg::Matrix<3, 1> node_movement =
          nodal_values(discretization, node, nodes.movement);
      FOUR_C_THROW(
          "The new position ({}, {}, {}) of node {} lies outside of the old mesh with a parameter "
          "space violation above {}. The node moved by ({}, {}, {}).",
          x(0), x(1), x(2), node.id(), max_location_violation, node_movement(0), node_movement(1),
          node_movement(2));
    }

    const std::vector<int> dofs = discretization.dof(0, &node);
    for (std::size_t f = 0; f < nodal_fields.size(); ++f)
    {
      nodal_fields[f]->replace_global_values(
          static_cast<int>(dofs.size()), (*fields_at_nodes[n])[f].data(), dofs.data());
    }
  }
}

void Solid::MeshRegularization::transfer_gauss_point_states(
    Core::FE::Discretization& discretization, const Core::LinAlg::Vector<double>& displacement,
    const Core::LinAlg::Vector<double>& movement,
    const Mat::HistoryTransfer::Parameters& history_transfer)
{
  const auto transfer = discretization.n_dim() == 2 ? &transfer_states<2> : &transfer_states<3>;
  transfer(discretization, displacement, movement, history_transfer);
}

int Solid::MeshRegularization::material_id(const Core::Elements::Element& element)
{
  return element.material()->parameter()->id();
}

FOUR_C_NAMESPACE_CLOSE
