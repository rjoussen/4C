// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_structure_new_mesh_regularization.hpp"

#include "4C_ale_mesh_quality.hpp"
#include "4C_ale_utils_clonestrategy.hpp"
#include "4C_comm_mpi_utils.hpp"
#include "4C_coupling_adapter.hpp"
#include "4C_fem_condition.hpp"
#include "4C_fem_condition_utils.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_discretization_nullspace.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_general_utils_createdis.hpp"
#include "4C_global_data.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_mapextractor.hpp"
#include "4C_linalg_sparsematrix.hpp"
#include "4C_linalg_utils_sparse_algebra_manipulation.hpp"
#include "4C_linear_solver_method_linalg.hpp"
#include "4C_material_base.hpp"
#include "4C_material_parameter_base.hpp"
#include "4C_structure_new_mesh_regularization_transfer.hpp"
#include "4C_structure_new_model_evaluator_contact.hpp"
#include "4C_structure_new_timint_basedataglobalstate.hpp"
#include "4C_utils_parameter_list.hpp"

#include <Teuchos_StandardParameterEntryValidators.hpp>
#include <Teuchos_TimeMonitor.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <map>
#include <set>
#include <string>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace
{
  //! the mesh quality potential needs no material
  constexpr int no_material = -1;

  //! creates ALE elements without material
  class MeshMovementCloneStrategy : public ALE::Utils::AleCloneStrategy
  {
   protected:
    void check_material_type(const int matid) {}

    void set_element_data(std::shared_ptr<Core::Elements::Element> newele,
        Core::Elements::Element* oldele, const int matid, const bool nurbsdis)
    {
    }
  };
}  // namespace

std::set<int> Solid::MeshRegularization::fixed_region_nodes(
    const Core::FE::Discretization& structure)
{
  std::set<int> region_elements;
  std::vector<const Core::Conditions::Condition*> regions;
  structure.get_condition(region_condition_name, regions);
  for (const auto* region : regions)
    for (const auto& [id, element] : region->geometry()) region_elements.insert(id);

  std::set<int> fixed;
  for (const auto& node : structure.my_row_node_range())
  {
    const auto elements = node.adjacent_elements();
    const bool in_regions = std::ranges::any_of(elements,
        [&](const auto& element) { return region_elements.contains(element.global_id()); });
    if (!in_regions) continue;

    const int material = material_id(*elements[0].user_element());
    const bool movable = std::ranges::all_of(elements,
        [&](const auto& element)
        {
          return region_elements.contains(element.global_id()) &&
                 material_id(*element.user_element()) == material;
        });
    if (!movable) fixed.insert(node.global_id());
  }

  // lower-dimensional conditions belong to the material, except Dirichlet conditions (fixed per
  // dof) and contact surfaces, along which the material flows
  const std::set<std::string> sliding_conditions = {
      "Dirichlet", "ALEDirichlet", "Contact", "mrtrsym", "mrtredge", "mrtrcorner"};
  std::vector<std::string> condition_names;
  structure.get_condition_names(condition_names);
  std::vector<const Core::Conditions::Condition*> material_conditions;
  for (const std::string& name : condition_names)
  {
    if (sliding_conditions.contains(name)) continue;
    std::vector<const Core::Conditions::Condition*> conditions;
    structure.get_condition(name, conditions);
    std::ranges::copy_if(conditions, std::back_inserter(material_conditions),
        [&](const Core::Conditions::Condition* condition)
        {
          return Core::Conditions::geometry_type_to_dim.at(condition->g_type()) < structure.n_dim();
        });
  }
  fixed.merge(Core::Conditions::find_conditioned_node_ids(
      structure, material_conditions, Core::Conditions::LookFor::locally_owned));
  return fixed;
}

Solid::MeshRegularization::MeshMovement::MeshMovement(
    Global::Problem& problem, Core::FE::Discretization& structure, const Config& config)
    : structure_(structure), config_(config)
{
#ifndef FOUR_C_WITH_ARBORX
  FOUR_C_THROW("The mesh regularization requires ArborX to locate points in the old mesh.");
#endif
  FOUR_C_ASSERT_ALWAYS(
      config_.mesh_quality.size_weight + config_.mesh_quality.limiting_weight > 0.0,
      "The mesh regularization requires a positive SIZE_WEIGHT or LIMITING_WEIGHT of its MESH "
      "QUALITY: the shape term alone does not determine the size of the elements, so that the "
      "mesh movement is not unique.");
  FOUR_C_ASSERT_ALWAYS(
      !config_.mesh_quality.size_growth_only || config_.mesh_quality.limiting_weight > 0.0,
      "The mesh regularization with SIZE_GROWTH_ONLY requires a positive LIMITING_WEIGHT of its "
      "MESH QUALITY: the size term does not determine the size of shrinking elements, so that the "
      "mesh movement is not unique.");

  // the ALE elements are the ones of the regions, the elements of all materials map to no material
  std::map<int, int> materials;
  for (int lid = 0; lid < structure.num_my_col_elements(); ++lid)
    materials[material_id(*structure.l_col_element(lid))] = no_material;
  ale_discretization_ =
      std::make_shared<Core::FE::Discretization>("ale", structure.get_comm(), structure.n_dim());
  ale_discretization_->fill_complete();
  Core::FE::DiscretizationCreator<MeshMovementCloneStrategy> creator;
  creator.create_matching_discretization_from_condition(
      structure, region_condition_name, *ale_discretization_, materials);
  ale_discretization_->fill_complete();
  FOUR_C_ASSERT_ALWAYS(ale_discretization_->num_global_elements() > 0,
      "The mesh regularization conditions contain no elements: a region consists of the elements "
      "whose nodes all belong to the condition.");
  fixed_region_nodes_ = fixed_region_nodes(structure);
  // the nodes of the regions coincide here, in the initial configuration
  structure_ale_coupling_.setup_coupling(structure, *ale_discretization_,
      *ale_discretization_->node_row_map(), *ale_discretization_->node_row_map(),
      static_cast<int>(structure.n_dim()));

  // ALE Dirichlet conditions are cloned as Dirichlet conditions
  Teuchos::ParameterList dirichlet_parameters;
  dirichlet_parameters.set("total time", 0.0);
  dirichlet_parameters.set<const Core::Utils::FunctionManager*>(
      "function_manager", &problem.function_manager());
  auto dirichlet_values =
      std::make_shared<Core::LinAlg::Vector<double>>(*ale_discretization_->dof_row_map(), true);
  auto dirichlet = std::make_shared<Core::LinAlg::MapExtractor>();
  ale_discretization_->evaluate_dirichlet(
      dirichlet_parameters, dirichlet_values, nullptr, nullptr, nullptr, dirichlet);
  ale_dirichlet_dofs_ = dirichlet->cond_map();

  system_matrix_ =
      std::make_shared<Core::LinAlg::SparseMatrix>(*ale_discretization_->dof_row_map(), 81);
  solver_ = std::make_unique<Core::LinAlg::Solver>(problem.solver_params(config.linear_solver),
      ale_discretization_->get_comm(), problem.solver_params_callback(),
      Teuchos::getIntegralValue<Core::IO::Verbositylevel>(problem.io_params(), "VERBOSITY"));
  Core::FE::compute_null_space_if_necessary(*ale_discretization_, solver_->params());

  sliding_ = std::make_unique<BoundarySliding>(
      problem, structure, ale_discretization_, config.feature_angle);
}

Solid::MeshRegularization::MeshMovement::~MeshMovement() = default;

void Solid::MeshRegularization::MeshMovement::set_ale_reference_to_current_configuration(
    const Core::LinAlg::Vector<double>& displacement)
{
  Core::LinAlg::Vector<double> displacement_col(*structure_.dof_col_map());
  Core::LinAlg::export_to(displacement, displacement_col);

  for (int lid = 0; lid < ale_discretization_->num_my_col_nodes(); ++lid)
  {
    Core::Nodes::Node* ale_node = ale_discretization_->l_col_node(lid);
    const Core::Nodes::Node* structure_node = structure_.g_node(ale_node->id());
    const std::vector<int> dofs = structure_.dof(0, structure_node);

    std::vector<double> position(structure_.n_dim());
    for (std::size_t d = 0; d < position.size(); ++d)
    {
      position[d] =
          structure_node->x()[d] +
          displacement_col.local_values_as_span()[displacement_col.get_map().lid(dofs[d])];
    }
    ale_node->set_pos(position);
  }
}

std::shared_ptr<Core::LinAlg::Map> Solid::MeshRegularization::MeshMovement::fixed_ale_dofs(
    const Core::LinAlg::Map& solid_dirichlet_dofs) const
{
  std::vector<int> fixed;
  for (int lid = 0; lid < ale_discretization_->num_my_row_nodes(); ++lid)
  {
    const Core::Nodes::Node* ale_node = ale_discretization_->l_row_node(lid);
    const std::vector<int> ale_dofs = ale_discretization_->dof(0, ale_node);
    const std::vector<int> solid_dofs = structure_.dof(0, structure_.g_node(ale_node->id()));
    const bool fixed_node = fixed_region_nodes_.contains(ale_node->id());
    for (std::size_t d = 0; d < ale_dofs.size(); ++d)
    {
      if (fixed_node || ale_dirichlet_dofs_->lid(ale_dofs[d]) >= 0 ||
          solid_dirichlet_dofs.lid(solid_dofs[d]) >= 0)
        fixed.push_back(ale_dofs[d]);
    }
  }
  return std::make_shared<Core::LinAlg::Map>(
      -1, static_cast<int>(fixed.size()), fixed.data(), 0, ale_discretization_->get_comm());
}

void Solid::MeshRegularization::MeshMovement::regularize_if_due(
    TimeInt::BaseDataGlobalState& global_state, const Core::LinAlg::Map& dirichlet_dofs,
    ModelEvaluator::Contact* contact)
{
  const int step = global_state.get_step_n();
  if (step < config_.start_step || (step - config_.start_step) % config_.interval != 0) return;
  if (step == last_regularized_step_) return;
  last_regularized_step_ = step;

  TEUCHOS_FUNC_TIME_MONITOR("Mesh regularization: 0 total");
  const bool is_root = Core::Communication::my_mpi_rank(structure_.get_comm()) == 0;
  if (is_root)
    Core::IO::cout << "====== Mesh regularization before step " << step + 1 << Core::IO::endl;

  const std::optional<Core::LinAlg::Vector<double>> movement =
      compute(*global_state.get_dis_n(), dirichlet_dofs);
  if (!movement)
  {
    if (is_root)
      Core::IO::cout << "Mesh regularization skipped: the mesh movement did not converge"
                     << Core::IO::endl;
    return;
  }

  // the stick tractions of penalty friction move with the material like the velocities
  Core::LinAlg::Vector<double> friction_tractions =
      contact ? contact->old_friction_tractions()
              : Core::LinAlg::Vector<double>(*structure_.dof_row_map(), true);
  Core::LinAlg::Vector<double>& displacement = *global_state.get_dis_n();
  transfer_nodal_fields(structure_, displacement, *movement,
      {global_state.get_vel_n().get(), global_state.get_acc_n().get(), &friction_tractions});
  transfer_gauss_point_states(structure_, displacement, *movement,
      {.method = config_.history_transfer, .weight_decay = config_.history_weight_decay});
  // the reference positions stay the initial ones, so moving the nodes only changes u
  displacement.update(1.0, *movement, 1.0);
  if (contact) contact->set_state_after_mesh_movement(friction_tractions);

  global_state.get_dis_np()->update(1.0, *global_state.get_dis_n(), 0.0);
  global_state.get_vel_np()->update(1.0, *global_state.get_vel_n(), 0.0);
  global_state.get_acc_np()->update(1.0, *global_state.get_acc_n(), 0.0);
}

std::optional<Core::LinAlg::Vector<double>> Solid::MeshRegularization::MeshMovement::compute(
    const Core::LinAlg::Vector<double>& displacement, const Core::LinAlg::Map& dirichlet_dofs)
{
  std::optional<Teuchos::TimeMonitor> phase;
  phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 1 ALE reference"));
  set_ale_reference_to_current_configuration(displacement);

  // the initial mesh is the current configuration minus the displacement
  Core::LinAlg::Vector<double> region_displacement(*structure_ale_coupling_.target_dof_map());
  Core::LinAlg::export_to(displacement, region_displacement);
  target_ = structure_ale_coupling_.target_to_source(region_displacement);
  target_->scale(-1.0);

  phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 2 sliding setup"));
  sliding_->setup(*fixed_ale_dofs(dirichlet_dofs));
  phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: 3 minimization"));
  Core::LinAlg::Vector<double> ale_movement(*ale_discretization_->dof_row_map(), true);
  // a mesh movement that does not converge may have moved the mesh arbitrarily far, it is discarded
  if (!minimize(ale_movement)) return std::nullopt;
  phase.reset();

  Core::LinAlg::Vector<double> movement(*structure_.dof_row_map(), true);
  Core::LinAlg::export_to(*structure_ale_coupling_.source_to_target(ale_movement), movement);
  return movement;
}

bool Solid::MeshRegularization::MeshMovement::minimize(Core::LinAlg::Vector<double>& movement)
{
  // a step is halved until it decreases the norm of the residual at least by this fraction of the
  // decrease predicted by the linearization (Armijo), which an inverted element (infinite
  // potential) or a slave face off the boundary (residual not a number) never does
  constexpr int max_step_halvings = 20;
  constexpr double sufficient_decrease = 1.0e-4;
  const Core::LinAlg::Map& dof_row_map = *ale_discretization_->dof_row_map();
  const auto scaled_norm = [](const Core::LinAlg::Vector<double>& vector)
  {
    double norm = 0.0;
    vector.norm_2(&norm);
    return norm / std::sqrt(vector.global_length());
  };

  Core::LinAlg::Vector<double> residual(dof_row_map, true);
  evaluate(movement, residual);
  // the mesh quality potential is defined only for meshes without inverted elements
  FOUR_C_ASSERT_ALWAYS(std::isfinite(scaled_norm(residual)),
      "The mesh movement starts from a mesh with an element that is inverted at a node. The "
      "mesh has to be regularized earlier (START_STEP) or more often (INTERVAL).");
  double increment_norm = 0.0;
  for (int iteration = 0;; ++iteration)
  {
    const double residual_norm = scaled_norm(residual);
    if (Core::Communication::my_mpi_rank(ale_discretization_->get_comm()) == 0)
    {
      Core::IO::cout << "Mesh regularization: iteration " << iteration << ", residual "
                     << residual_norm << ", increment " << increment_norm << Core::IO::endl;
    }
    if (residual_norm < config_.residual_tolerance && increment_norm < config_.increment_tolerance)
      return true;
    if (iteration == config_.max_iterations) return false;

    auto direction = std::make_shared<Core::LinAlg::Vector<double>>(dof_row_map, true);
    auto rhs = std::make_shared<Core::LinAlg::Vector<double>>(residual);
    rhs->scale(-1.0);
    {
      TEUCHOS_FUNC_TIME_MONITOR("Mesh regularization: linear solve");
      solver_->solve(system_matrix_, direction, rhs, {.refactor = true});
    }

    double previous_norm = 0.0;
    residual.norm_2(&previous_norm);
    const Core::LinAlg::Vector<double> previous(movement);
    double step = 1.0;
    for (int halvings = 0;; ++halvings, step *= 0.5)
    {
      if (halvings > max_step_halvings) return false;
      movement.update(1.0, previous, step, *direction, 0.0);
      evaluate(movement, residual);
      double norm = 0.0;
      residual.norm_2(&norm);
      // false for a non-finite norm
      if (norm <= (1.0 - sufficient_decrease * step) * previous_norm) break;
    }
    increment_norm = step * scaled_norm(*direction);
  }
}

void Solid::MeshRegularization::MeshMovement::evaluate(
    const Core::LinAlg::Vector<double>& movement, Core::LinAlg::Vector<double>& residual)
{
  {
    TEUCHOS_FUNC_TIME_MONITOR("Mesh regularization: element assembly");
    system_matrix_->zero();
    auto element_residual =
        std::make_shared<Core::LinAlg::Vector<double>>(*ale_discretization_->dof_row_map(), true);
    Teuchos::ParameterList parameters;
    parameters.set<std::string>("action", "calc_ale_mesh_quality");
    parameters.set(ALE::mesh_quality_parameters_name, config_.mesh_quality);
    ale_discretization_->clear_state();
    ale_discretization_->set_state("dispnp", movement);
    ale_discretization_->set_state("mesh quality target", *target_);
    ale_discretization_->evaluate(parameters, system_matrix_, element_residual);
    ale_discretization_->clear_state();
    system_matrix_->complete();
    residual = *element_residual;
  }
  // mortar sliding constraints with condensed multipliers, fixed dofs eliminated
  sliding_->condense(*system_matrix_, residual, movement);
}

FOUR_C_NAMESPACE_CLOSE
