// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_FEM_GEOMETRY_EVALUATE_AT_POINTS_HPP
#define FOUR_C_FEM_GEOMETRY_EVALUATE_AT_POINTS_HPP

#include "4C_config.hpp"

#include "4C_comm_pack_helpers.hpp"
#include "4C_comm_remote_evaluation.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_geometry_intersection_math.hpp"
#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_linalg_vector.hpp"

#include <algorithm>
#include <concepts>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <span>
#include <tuple>
#include <type_traits>
#include <variant>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Geo
{
  //! An element containing a point and the parameter space coordinates of the point
  struct PointInElement
  {
    const Core::Elements::Element* element;
    Core::LinAlg::Matrix<3, 1> xi;
    //! see parameter_space_violation() (<= 0 inside)
    double violation;
  };

  //! Position of a node in the configuration in which points are located
  using NodePositionFunction = std::function<Core::LinAlg::Matrix<3, 1>(const Core::Nodes::Node&)>;

  /*!
   * @brief Size of an element for locating points
   *
   * @param element Element
   * @param node_position Position of a node
   * @return Diagonal of the axis-aligned bounding box of the element
   */
  double bounding_box_diagonal(
      const Core::Elements::Element& element, const NodePositionFunction& node_position);

  /*!
   * @brief Locate a point among 2D and 3D elements (e.g., the candidates of a bounding box search)
   *
   * @param elements Elements in which the point is searched
   * @param point Position of the point in the configuration of @p node_position
   * @param node_position Position of a node (e.g., in the current configuration)
   * @return The element containing the point, otherwise the one with the smallest violation (e.g.,
   * slightly outside of a curved boundary, first among equal ones), with the parameter space
   * coordinates; std::nullopt if the inverse map converges in none of the elements
   */
  std::optional<PointInElement> locate_point_in_elements(
      std::span<const Core::Elements::Element* const> elements,
      const Core::LinAlg::Matrix<3, 1>& point, const NodePositionFunction& node_position);

  //! A point at which a discretization is evaluated, with packable @p Data for accepting elements
  //! (none by default)
  template <typename Data = std::monostate>
  struct PointToEvaluate
  {
    Core::LinAlg::Matrix<3, 1> position{Core::LinAlg::Initialization::zero};

    Data data{};

    void pack(Core::Communication::PackBuffer& buffer) const
    {
      add_to_pack(buffer, position);
      if constexpr (!std::is_empty_v<Data>) add_to_pack(buffer, data);
    }

    void unpack(Core::Communication::UnpackBuffer& buffer)
    {
      extract_from_pack(buffer, position);
      if constexpr (!std::is_empty_v<Data>) extract_from_pack(buffer, data);
    }
  };

  /*!
   * @brief Interpolate nodal dof vectors at a point of an element with its shape functions
   *
   * @param discretization Discretization of the element
   * @param element Element containing the point
   * @param xi Parameter space coordinates of the point
   * @param col_vectors Vectors on the column dofs
   * @return For each vector, the interpolated dofs of a node
   */
  std::vector<std::vector<double>> interpolate_nodal_values(const Core::FE::Discretization& discretization,
      const Core::Elements::Element& element, const Core::LinAlg::Matrix<3, 1>& xi,
      std::span<const Core::LinAlg::Vector<double>> col_vectors);

  /*!
   * @brief Row elements near points, grouped by their owning processor. Collective.
   *
   * An element is a candidate of a point if the point lies in its bounding box, extended such that
   * it contains all points with a parameter space violation up to @p max_violation (exactly for
   * affine elements).
   *
   * @param discretization Discretization
   * @param positions Positions of the points of this processor
   * @param max_violation Largest parameter space violation of the points to be found
   * @param node_position Position of a node
   * @return For each point, the ids of the candidate elements by owning processor
   */
  std::vector<std::map<int, std::vector<int>>> find_candidate_elements(
      const Core::FE::Discretization& discretization,
      std::span<const Core::LinAlg::Matrix<3, 1>> positions, double max_violation,
      const NodePositionFunction& node_position);

  namespace Internal
  {
    //! a point with its candidate elements on the addressed processor
    template <typename Data>
    struct CandidateRequest
    {
      PointToEvaluate<Data> point;
      std::vector<int> candidates;

      void pack(Core::Communication::PackBuffer& buffer) const
      {
        add_to_pack(buffer, point);
        add_to_pack(buffer, candidates);
      }

      void unpack(Core::Communication::UnpackBuffer& buffer)
      {
        extract_from_pack(buffer, point);
        extract_from_pack(buffer, candidates);
      }
    };

    template <typename Answer>
    struct AnswerInElement
    {
      double violation = 0.0;
      int element = -1;
      Answer answer{};

      void pack(Core::Communication::PackBuffer& buffer) const
      {
        add_to_pack(buffer, violation);
        add_to_pack(buffer, element);
        add_to_pack(buffer, answer);
      }

      void unpack(Core::Communication::UnpackBuffer& buffer)
      {
        extract_from_pack(buffer, violation);
        extract_from_pack(buffer, element);
        extract_from_pack(buffer, answer);
      }
    };

    //! evaluate_at_points() for some of the points (@p point_ids) with one candidate search; the
    //! answers are written to @p result
    template <typename Answer, typename Data, typename EvaluateFunction>
    void evaluate_at_points(const Core::FE::Discretization& discretization,
        const std::vector<PointToEvaluate<Data>>& points, std::span<const std::size_t> point_ids,
        const NodePositionFunction& node_position, const EvaluateFunction& evaluate,
        const double max_violation,
        const std::function<bool(const Core::Elements::Element&, const Data&)>& accept,
        std::vector<std::optional<Answer>>& result)
    {
      std::vector<Core::LinAlg::Matrix<3, 1>> positions;
      positions.reserve(point_ids.size());
      for (const std::size_t p : point_ids) positions.push_back(points[p].position);

      std::vector<std::map<int, std::vector<int>>> candidates =
          find_candidate_elements(discretization, positions, max_violation, node_position);

      std::vector<Core::Communication::RemoteRequest<CandidateRequest<Data>>> requests;
      std::vector<std::size_t> request_points;
      for (std::size_t i = 0; i < point_ids.size(); ++i)
      {
        for (auto& [processor, ids] : candidates[i])
        {
          requests.push_back({.processor = processor,
              .data = {.point = points[point_ids[i]], .candidates = std::move(ids)}});
          request_points.push_back(point_ids[i]);
        }
      }

      using Located = std::optional<AnswerInElement<Answer>>;
      const auto answer = [&](const CandidateRequest<Data>& request) -> Located
      {
        std::vector<const Core::Elements::Element*> elements;
        for (const int id : request.candidates)
        {
          const Core::Elements::Element* element = discretization.g_element(id);
          if (!accept || accept(*element, request.point.data)) elements.push_back(element);
        }

        const auto location =
            locate_point_in_elements(elements, request.point.position, node_position);
        if (!location || location->violation > max_violation + Core::Geo::TOL7) return std::nullopt;

        return AnswerInElement<Answer>{.violation = location->violation,
            .element = location->element->id(),
            .answer = evaluate(*location->element, location->xi, request.point.position)};
      };

      std::vector<Located> answers =
          Core::Communication::answer_on_processors(discretization.get_comm(), requests, answer);

      std::map<std::size_t, AnswerInElement<Answer>> best;
      for (std::size_t r = 0; r < answers.size(); ++r)
      {
        if (!answers[r]) continue;
        auto [current, inserted] = best.try_emplace(request_points[r], *answers[r]);
        if (!inserted && std::tie(answers[r]->violation, answers[r]->element) <
                             std::tie(current->second.violation, current->second.element))
          current->second = std::move(*answers[r]);
      }
      for (auto& [p, located] : best) result[p] = std::move(located.answer);
    }
  }  // namespace Internal

  /*!
   * @brief Evaluate a discretization at points located among the row elements of all processors
   *
   * Candidates come from a global bounding box search (find_candidate_elements()); their owners
   * locate the point among the accepted ones (locate_point_in_elements()) and evaluate it, so the
   * points may lie anywhere, independent of the ghosting. Across processors, the smallest violation
   * wins, then the smallest element id. Points inside of elements are searched first with tight
   * boxes; only the others are searched again up to the maximum violation. Collective.
   *
   * @param discretization Discretization whose row elements contain the points
   * @param points Points of this processor
   * @param node_position Position of a node, called for the nodes of the row elements
   * @param evaluate Evaluation at xi of the point at a position, called on the owner of the element
   * containing the point
   * @param max_violation Largest parameter space violation (see parameter_space_violation()) with
   * which a point outside of all elements is evaluated in the nearest one; 0: only points inside
   * @param accept Whether an element may contain a point with the data (e.g., the same material, or
   * not lines among volumes); empty: all elements
   * @return For each point, the evaluation; std::nullopt if the point lies in no accepted element
   * (up to the maximum violation)
   */
  template <typename Data,
      std::invocable<const Core::Elements::Element&, const Core::LinAlg::Matrix<3, 1>&,
          const Core::LinAlg::Matrix<3, 1>&>
          EvaluateFunction,
      typename Answer =
          std::remove_cvref_t<std::invoke_result_t<EvaluateFunction, const Core::Elements::Element&,
              const Core::LinAlg::Matrix<3, 1>&, const Core::LinAlg::Matrix<3, 1>&>>>
  std::vector<std::optional<Answer>> evaluate_at_points(
      const Core::FE::Discretization& discretization,
      const std::vector<PointToEvaluate<Data>>& points, const NodePositionFunction& node_position,
      const EvaluateFunction& evaluate, const double max_violation = 0.0,
      const std::function<bool(const Core::Elements::Element&, const std::type_identity_t<Data>&)>&
          accept = {})
  {
    std::vector<std::optional<Answer>> result(points.size());

    std::vector<std::size_t> point_ids(points.size());
    std::iota(point_ids.begin(), point_ids.end(), 0);
    Internal::evaluate_at_points(
        discretization, points, point_ids, node_position, evaluate, 0.0, accept, result);
    if (max_violation == 0.0) return result;

    std::vector<std::size_t> outside;
    for (const std::size_t p : point_ids)
      if (!result[p]) outside.push_back(p);
    Internal::evaluate_at_points(
        discretization, points, outside, node_position, evaluate, max_violation, accept, result);
    return result;
  }
}  // namespace Core::Geo

FOUR_C_NAMESPACE_CLOSE

#endif
