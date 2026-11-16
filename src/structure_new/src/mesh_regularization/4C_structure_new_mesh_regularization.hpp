// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_HPP
#define FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_HPP

#include "4C_config.hpp"

#include "4C_ale_mesh_quality.hpp"
#include "4C_coupling_adapter.hpp"
#include "4C_linalg_vector.hpp"
#include "4C_structure_new_mesh_regularization_config.hpp"
#include "4C_structure_new_mesh_regularization_sliding.hpp"

#include <Teuchos_ParameterList.hpp>

#include <memory>
#include <optional>
#include <set>

FOUR_C_NAMESPACE_OPEN

namespace Core::FE
{
  class Discretization;
}

namespace Core::LinAlg
{
  class Map;
  class Solver;
  class SparseMatrix;
}  // namespace Core::LinAlg

namespace Global
{
  class Problem;
}

namespace Solid
{
  namespace ModelEvaluator
  {
    class Contact;
  }
  namespace TimeInt
  {
    class BaseDataGlobalState;
  }
}  // namespace Solid

namespace Solid::MeshRegularization
{
  /*!
   * @brief Row nodes of the mesh regularization regions that stay fixed
   *
   * Fixed are nodes with an element outside of the regions or with elements of different materials
   * (so outer elements keep their shape and material interfaces stay in place), and nodes of
   * lower-dimensional conditions, which belong to the material, except Dirichlet and contact.
   *
   * @param structure Solid discretization with the mesh regularization conditions
   * @return Global ids of the fixed row nodes
   */
  std::set<int> fixed_region_nodes(const Core::FE::Discretization& structure);

  /*!
   * @brief Regularizing movement of the nodes of a solid discretization and transfer of the state
   *
   * Minimizes the mesh quality potential (target: the initial mesh) of ALE elements cloned from the
   * mesh regularization regions by Newton's method with step halving. The ALE reference is the
   * current solid configuration, so the ALE displacement is the movement in the current
   * configuration. Boundary nodes slide along the boundary; Dirichlet dofs are fixed.
   */
  class MeshMovement
  {
   public:
    /*!
     * @brief Clone the ALE elements from the mesh regularization regions
     *
     * @param problem Global problem providing the linear solvers
     * @param structure Solid discretization
     * @param config Parameters of the mesh regularization
     */
    MeshMovement(
        Global::Problem& problem, Core::FE::Discretization& structure, const Config& config);

    ~MeshMovement();

    /*!
     * @brief Move the nodes and transfer the state if the mesh regularization is due
     *
     * Due after every INTERVAL-th step from START_STEP on, once per step (not again in a retried
     * step). The next step starts on the regularized mesh.
     *
     * @param global_state Global state of the solid, whose state at the old time is transferred
     * @param dirichlet_dofs Dofs of the solid with Dirichlet conditions, which are not moved
     * @param contact Contact model evaluator, whose friction state is transferred, or nullptr
     */
    void regularize_if_due(TimeInt::BaseDataGlobalState& global_state,
        const Core::LinAlg::Map& dirichlet_dofs, ModelEvaluator::Contact* contact);

    /*!
     * @brief Compute the movement of the nodes in the current configuration
     *
     * @param displacement Displacement of the solid (dof row map of the solid)
     * @param dirichlet_dofs Dofs of the solid with Dirichlet conditions, which are not moved
     * @return Movement (dof row map of the solid), or nothing if the minimization did not converge
     */
    std::optional<Core::LinAlg::Vector<double>> compute(
        const Core::LinAlg::Vector<double>& displacement, const Core::LinAlg::Map& dirichlet_dofs);

   private:
    //! move the ALE reference configuration to the current solid configuration
    void set_ale_reference_to_current_configuration(
        const Core::LinAlg::Vector<double>& displacement);

    //! ALE dofs of fixed region nodes and with ALE or solid Dirichlet conditions
    [[nodiscard]] std::shared_ptr<Core::LinAlg::Map> fixed_ale_dofs(
        const Core::LinAlg::Map& solid_dirichlet_dofs) const;

    /*!
     * @brief Minimize the mesh quality potential with the boundary nodes sliding
     *
     * @param[in,out] movement Movement (dof row map of the ALE elements), the start on input
     * @return Whether the iteration converged
     */
    bool minimize(Core::LinAlg::Vector<double>& movement);

    //! system matrix and residual, sliding constraints condensed and fixed dofs eliminated
    void evaluate(
        const Core::LinAlg::Vector<double>& movement, Core::LinAlg::Vector<double>& residual);

    Core::FE::Discretization& structure_;

    std::shared_ptr<Core::FE::Discretization> ale_discretization_;

    //! see fixed_region_nodes()
    std::set<int> fixed_region_nodes_;

    //! coupling of the matching nodes of the solid (target) and the ALE elements (source)
    Coupling::Adapter::Coupling structure_ale_coupling_;

    const Config config_;

    //! last regularized step, so that a retried step does not regularize again
    int last_regularized_step_ = -1;

    //! dofs of the ALE elements with ALE Dirichlet conditions
    std::shared_ptr<const Core::LinAlg::Map> ale_dirichlet_dofs_;

    std::shared_ptr<Core::LinAlg::SparseMatrix> system_matrix_;

    std::unique_ptr<Core::LinAlg::Solver> solver_;

    std::unique_ptr<BoundarySliding> sliding_;

    //! mesh quality target (the initial mesh) as displacement from the ALE reference
    std::shared_ptr<Core::LinAlg::Vector<double>> target_;
  };

}  // namespace Solid::MeshRegularization

FOUR_C_NAMESPACE_CLOSE

#endif
