// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_structure_new_mesh_regularization_sliding.hpp"

#include "4C_adapter_coupling_nonlin_mortar.hpp"
#include "4C_comm_mpi_utils.hpp"
#include "4C_contact_element.hpp"
#include "4C_contact_input.hpp"
#include "4C_contact_interface.hpp"
#include "4C_contact_node.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_fem_general_cell_type_traits.hpp"
#include "4C_fem_general_element.hpp"
#include "4C_fem_general_node.hpp"
#include "4C_fem_general_utils_boundary_integration.hpp"
#include "4C_fem_general_utils_fem_shapefunctions.hpp"
#include "4C_fem_general_utils_local_connectivity_matrices.hpp"
#include "4C_global_data.hpp"
#include "4C_io_pstream.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_sparsematrix.hpp"
#include "4C_linalg_utils_sparse_algebra_assemble.hpp"
#include "4C_linalg_utils_sparse_algebra_manipulation.hpp"
#include "4C_linalg_utils_sparse_algebra_math.hpp"
#include "4C_mortar_element.hpp"
#include "4C_mortar_input.hpp"
#include "4C_utils_exceptions.hpp"

#include <Teuchos_TimeMonitor.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <string>

FOUR_C_NAMESPACE_OPEN

namespace
{
  //! largest number of faces of an element, used to number faces globally
  constexpr int max_faces_per_element = 6;

  //! squared length below which the free part of a normal vanishes
  constexpr double free_normal_tolerance = 1.0e-12;

  /*!
   * @brief Node ids of a face with the opposite orientation
   *
   * The parameter space is mirrored at its diagonal (r <-> s; r -> -r for lines), which maps the
   * nodes onto each other.
   *
   * @param node_ids Node ids of the face
   * @param shape Shape of the face
   * @return Node ids with the opposite orientation
   */
  std::vector<int> reversed(const std::vector<int>& node_ids, const Core::FE::CellType shape)
  {
    const Core::LinAlg::SerialDenseMatrix xi =
        Core::FE::get_ele_node_numbering_nodes_paramspace(shape);
    const auto mirrored = [&](int i, int d)
    { return xi.num_rows() == 1 ? -xi(0, i) : xi(1 - d, i); };

    std::vector<int> result;
    result.reserve(node_ids.size());
    for (int i = 0; i < xi.num_cols(); ++i)
    {
      for (int j = 0; j < xi.num_cols(); ++j)
      {
        bool same = true;
        for (int d = 0; d < xi.num_rows(); ++d)
          same = same && std::abs(xi(d, j) - mirrored(i, d)) < 1.0e-12;
        if (same) result.push_back(node_ids[j]);
      }
    }
    FOUR_C_ASSERT_ALWAYS(result.size() == node_ids.size(), "Unsupported face {}.",
        Core::FE::cell_type_to_string(shape));
    return result;
  }

  /*!
   * @brief Unit normal at the center of a line in 2D or a surface in 3D
   *
   * @param shape Shape of the face
   * @param x Positions of the nodes of the face
   * @return Normal, zero beyond the dimension
   */
  std::array<double, 3> face_normal(
      const Core::FE::CellType shape, const std::vector<std::span<const double>>& x)
  {
    std::array<double, 3> n{};
    Core::FE::cell_type_switch<Core::FE::CelltypeSequence<Core::FE::CellType::line2,
        Core::FE::CellType::line3, Core::FE::CellType::quad4, Core::FE::CellType::quad8,
        Core::FE::CellType::quad9, Core::FE::CellType::tri3, Core::FE::CellType::tri6>>(shape,
        [&](auto celltype_t)
        {
          constexpr Core::FE::CellType celltype = celltype_t();
          constexpr int face_dim = Core::FE::dim<celltype>;
          constexpr int num_nodes = Core::FE::num_nodes(celltype);
          Core::LinAlg::Matrix<face_dim + 1, num_nodes> xyze;
          for (int i = 0; i < num_nodes; ++i)
            for (int d = 0; d <= face_dim; ++d) xyze(d, i) = x[i][d];
          Core::LinAlg::Matrix<face_dim, num_nodes> derivatives;
          Core::FE::shape_function_deriv1<celltype>(
              Core::FE::get_local_center_position<face_dim>(celltype), derivatives);
          Core::LinAlg::Matrix<face_dim, face_dim> metric;
          double area = 0.0;
          Core::LinAlg::Matrix<face_dim + 1, 1> normal;
          Core::FE::compute_metric_tensor_for_boundary_ele<celltype, face_dim + 1>(
              xyze, derivatives, metric, area, true, &normal);
          for (int d = 0; d <= face_dim; ++d) n[d] = normal(d);
        });
    return n;
  }

  /*!
   * @brief Mortar parameters of the sliding, independent of other contact or mortar settings
   *
   * Cartesian constraint directions allow removing fixed directions from the normals.
   *
   * @param problem Problem with the general mortar and contact parameters
   * @return Parameters of the mortar couplings
   */
  Teuchos::ParameterList sliding_parameters(const Global::Problem& problem)
  {
    Teuchos::ParameterList parameters;
    parameters.setParameters(problem.mortar_coupling_params());
    parameters.setParameters(problem.contact_dynamic_params());
    parameters.setParameters(problem.wear_params());
    parameters.set<Mortar::ShapeFcn>("LM_SHAPEFCN", Mortar::shape_dual);
    parameters.set<Mortar::AlgorithmType>("ALGORITHM", Mortar::algorithm_mortar);
    parameters.set<Mortar::IntType>("INTTYPE", Mortar::inttype_segments);
    parameters.set<bool>("CROSSPOINTS", false);
    // the segments of matching slave and master faces are cocircular, which the Delaunay
    // triangulation does not handle robustly
    parameters.set<Mortar::Triangulation>("TRIANGULATION", Mortar::triangulation_center);
    parameters.set<CONTACT::ConstraintDirection>(
        "CONSTRAINT_DIRECTIONS", CONTACT::ConstraintDirection::xyz);
    parameters.set<CONTACT::FrictionType>("FRICTION", CONTACT::FrictionType::none);
    parameters.set<bool>("NONSMOOTH_GEOMETRIES", false);
    parameters.set<CONTACT::Problemtype>("PROBTYPE", CONTACT::Problemtype::other);
    parameters.set<bool>("NURBS", false);
    parameters.set<int>("DIMENSION", problem.n_dim());
    parameters.set<bool>("Two_half_pass", false);
    // the interfaces are small and rebuilt for each mesh movement
    parameters.sublist("PARALLEL REDISTRIBUTION")
        .set<Mortar::ParallelRedist>("PARALLEL_REDIST", Mortar::ParallelRedist::redist_none);
    return parameters;
  }

  //! add the entries in the columns of the mesh movement (dropping the fixed boundary)
  void add_mesh_movement_columns(const Core::LinAlg::SparseMatrix& source,
      Core::LinAlg::SparseMatrix& target, const int max_mesh_movement_dof)
  {
    for (int lid = 0; lid < source.row_map().num_my_elements(); ++lid)
    {
      int num_entries = 0;
      double* values = nullptr;
      int* indices = nullptr;
      source.extract_my_row_view(lid, num_entries, values, indices);
      const int row = source.row_map().gid(lid);
      for (int i = 0; i < num_entries; ++i)
      {
        const int column = source.col_map().gid(indices[i]);
        if (column <= max_mesh_movement_dof) target.assemble(values[i], row, column);
      }
    }
  }
}  // namespace

Solid::MeshRegularization::BoundarySliding::BoundarySliding(Global::Problem& problem,
    const Core::FE::Discretization& structure,
    std::shared_ptr<Core::FE::Discretization> discretization, const double feature_angle)
    : problem_(problem),
      discretization_(std::move(discretization)),
      feature_angle_cosine_(std::cos(feature_angle * std::numbers::pi / 180.0))
{
  // boundary faces with a row node occur in one column element of the solid only, which numbers
  // them globally; faces between the mesh movement and the rest of the solid are interior
  struct FaceCount
  {
    int count = 0;
    int id = -1;
    Face face;
  };
  std::map<std::vector<int>, FaceCount> face_count;
  for (int lid = 0; lid < structure.num_my_col_elements(); ++lid)
  {
    const Core::Elements::Element* element = structure.l_col_element(lid);
    const std::vector<std::vector<int>> faces =
        Core::FE::get_ele_node_numbering_faces(element->shape());
    for (std::size_t s = 0; s < faces.size(); ++s)
    {
      Face face{.node_ids = {},
          .shape = Core::FE::get_ele_face_shape_type(element->shape(), static_cast<unsigned>(s))};
      for (int i : faces[s]) face.node_ids.push_back(element->node_ids()[i]);
      std::vector<int> key = face.node_ids;
      std::ranges::sort(key);
      FaceCount& entry = face_count[key];
      ++entry.count;
      entry.id = element->id() * max_faces_per_element + static_cast<int>(s);
      entry.face = face;
    }
  }

  const Core::LinAlg::Map& node_row_map = *discretization_->node_row_map();
  for (const auto& [key, entry] : face_count)
  {
    if (entry.count != 1) continue;
    if (!discretization_->have_global_element(entry.id / max_faces_per_element)) continue;
    if (std::ranges::none_of(key, [&](int id) { return node_row_map.lid(id) >= 0; })) continue;
    faces_[entry.id] = entry.face;
    for (int id : entry.face.node_ids)
      if (node_row_map.lid(id) >= 0) node_faces_[id].push_back(entry.id);
  }

  group_into_patches();
}

void Solid::MeshRegularization::BoundarySliding::group_into_patches()
{
  // each processor finds the smooth pairs at its row nodes; patches are connected components
  std::vector<std::pair<int, int>> pairs;
  for (const auto& [node_id, face_ids] : node_faces_)
  {
    for (std::size_t i = 0; i < face_ids.size(); ++i)
    {
      for (std::size_t j = i + 1; j < face_ids.size(); ++j)
      {
        const Face& a = faces_.at(face_ids[i]);
        const Face& b = faces_.at(face_ids[j]);
        const auto shared = std::ranges::count_if(a.node_ids,
            [&](int id) { return std::ranges::find(b.node_ids, id) != b.node_ids.end(); });
        // faces share an edge in 3D, a corner in 2D
        if (shared < static_cast<int>(discretization_->n_dim()) - 1) continue;
        const std::array<double, 3> n_a = normal(a);
        const std::array<double, 3> n_b = normal(b);
        if (std::abs(n_a[0] * n_b[0] + n_a[1] * n_b[1] + n_a[2] * n_b[2]) >= feature_angle_cosine_)
          pairs.emplace_back(face_ids[i], face_ids[j]);
      }
    }
  }
  pairs = Core::Communication::all_reduce(pairs, discretization_->get_comm());

  // union-find with the smallest face id as the root of a patch
  std::map<int, int> parent;
  const auto root = [&](int id)
  {
    while (parent.contains(id) && parent.at(id) != id) id = parent.at(id);
    return id;
  };
  for (const auto& [a, b] : pairs)
  {
    const int root_a = root(a);
    const int root_b = root(b);
    parent[std::max(root_a, root_b)] = std::min(root_a, root_b);
  }
  for (auto& [id, face] : faces_) face.patch = root(id);
}

Solid::MeshRegularization::BoundarySliding::~BoundarySliding() = default;

std::array<double, 3> Solid::MeshRegularization::BoundarySliding::normal(const Face& face) const
{
  std::vector<std::span<const double>> x;
  for (int id : face.node_ids) x.push_back(discretization_->g_node(id)->x());
  return face_normal(face.shape, x);
}

std::vector<int> Solid::MeshRegularization::BoundarySliding::patches(const int node_id) const
{
  std::set<int> node_patches;
  if (node_faces_.contains(node_id))
    for (int face_id : node_faces_.at(node_id)) node_patches.insert(faces_.at(face_id).patch);
  return {node_patches.begin(), node_patches.end()};
}

void Solid::MeshRegularization::BoundarySliding::setup(const Core::LinAlg::Map& dirichlet_dofs)
{
  couplings_.clear();
  fixed_boundary_.reset();

  MPI_Comm comm = discretization_->get_comm();
  const int dim = static_cast<int>(discretization_->n_dim());
  const Core::LinAlg::Map& dof_row_map = *discretization_->dof_row_map();
  const auto is_fixed = [&](const Core::Nodes::Node* node)
  {
    const std::vector<int> dofs = discretization_->dof(0, node);
    std::array<bool, 3> fixed{};
    for (int d = 0; d < dim; ++d) fixed[d] = dirichlet_dofs.lid(dofs[d]) >= 0;
    return fixed;
  };
  const auto free_normal_part = [](const std::array<double, 3>& n, const std::array<bool, 3>& fixed)
  {
    double squared = 0.0;
    for (int d = 0; d < 3; ++d)
      if (!fixed[d]) squared += n[d] * n[d];
    return squared;
  };

  // a patch is coupled unless its normal directions are fixed at all of its nodes
  std::set<int> coupled_patches;
  for (const auto& [node_id, face_ids] : node_faces_)
  {
    const std::array<bool, 3> fixed = is_fixed(discretization_->g_node(node_id));
    for (int face_id : face_ids)
    {
      const Face& face = faces_.at(face_id);
      if (free_normal_part(normal(face), fixed) > free_normal_tolerance)
        coupled_patches.insert(face.patch);
    }
  }
  coupled_patches = Core::Communication::all_reduce(coupled_patches, comm);

  // nodes on several coupled patches are fixed; at nodes on one, fixed directions are removed from
  // the normal unless it lies in the fixed directions or all directions are fixed
  std::vector<int> fixed_dofs;
  int num_feature_nodes = 0;
  Core::LinAlg::Vector<double> symmetry_dofs(dof_row_map, true);
  for (int lid = 0; lid < discretization_->num_my_row_nodes(); ++lid)
  {
    const Core::Nodes::Node* node = discretization_->l_row_node(lid);
    const std::vector<int> dofs = discretization_->dof(0, node);
    const std::array<bool, 3> fixed = is_fixed(node);
    std::vector<int> node_patches;
    for (int patch : patches(node->id()))
      if (coupled_patches.contains(patch)) node_patches.push_back(patch);

    if (node_patches.size() > 1)
    {
      fixed_dofs.insert(fixed_dofs.end(), dofs.begin(), dofs.begin() + dim);
      ++num_feature_nodes;
      continue;
    }
    for (int d = 0; d < dim; ++d)
      if (fixed[d]) fixed_dofs.push_back(dofs[d]);

    const int num_fixed = static_cast<int>(std::ranges::count(fixed, true));
    if (node_patches.size() != 1 || num_fixed == 0 || num_fixed == dim) continue;
    std::array<double, 3> patch_normal{};
    std::array<double, 3> first{};
    for (int face_id : node_faces_.at(node->id()))
    {
      const Face& face = faces_.at(face_id);
      if (face.patch != node_patches.front()) continue;
      const std::array<double, 3> n = normal(face);
      if (first == std::array<double, 3>{}) first = n;
      const double sign = n[0] * first[0] + n[1] * first[1] + n[2] * first[2] >= 0.0 ? 1.0 : -1.0;
      for (int d = 0; d < 3; ++d) patch_normal[d] += sign * n[d];
    }
    if (free_normal_part(patch_normal, fixed) > free_normal_tolerance)
      for (int d = 0; d < dim; ++d)
        if (fixed[d]) symmetry_dofs.get_values()[dof_row_map.lid(dofs[d])] = 1.0;
  }
  num_feature_nodes = Core::Communication::sum_all(num_feature_nodes, comm);
  if (Core::Communication::my_mpi_rank(comm) == 0)
    Core::IO::cout << "Boundary sliding: " << num_feature_nodes
                   << " nodes on feature edges and corners are fixed" << Core::IO::endl;
  fixed_dofs_ = std::make_shared<Core::LinAlg::Map>(
      -1, static_cast<int>(fixed_dofs.size()), fixed_dofs.data(), 0, comm);

  // fixed copies of the coupled faces, owned by the owner of their smallest node, with offset ids
  // and reversed orientation (facing the slave faces as in contact)
  const int node_offset = discretization_->node_row_map()->max_all_gid() + 1;
  const int face_offset =
      max_faces_per_element * (discretization_->element_row_map()->max_all_gid() + 1);
  fixed_boundary_ = std::make_shared<Core::FE::Discretization>(
      "mesh regularization fixed boundary", comm, discretization_->n_dim());
  struct PatchInterface
  {
    std::map<int, Core::Nodes::Node*> master_nodes;
    std::map<int, std::shared_ptr<Core::Elements::Element>> master_elements;
    std::map<int, Core::Nodes::Node*> slave_nodes;
    std::map<int, std::shared_ptr<Core::Elements::Element>> slave_elements;
  };
  std::map<int, PatchInterface> patch_interfaces;
  for (const auto& [face_id, face] : faces_)
  {
    if (!coupled_patches.contains(face.patch)) continue;
    PatchInterface& patch = patch_interfaces[face.patch];

    std::vector<int> copied_ids;
    for (int id : reversed(face.node_ids, face.shape))
    {
      copied_ids.push_back(id + node_offset);
      if (!fixed_boundary_->have_global_node(id + node_offset))
      {
        const Core::Nodes::Node* node = discretization_->g_node(id);
        fixed_boundary_->add_node(node->x(), id + node_offset,
            std::make_shared<CONTACT::Node>(id + node_offset, node->x(), node->owner(),
                std::vector<int>(dim, -1), false, false));
      }
      patch.slave_nodes[id] = discretization_->g_node(id);
      patch.master_nodes[id + node_offset] = fixed_boundary_->g_node(id + node_offset);
    }
    const int owner = discretization_->g_node(std::ranges::min(face.node_ids))->owner();
    auto copied_face = std::make_shared<CONTACT::Element>(face_id + face_offset, owner, face.shape,
        static_cast<int>(copied_ids.size()), copied_ids.data(), false);
    fixed_boundary_->add_element(copied_face);
    patch.master_elements[face_id + face_offset] = copied_face;
    patch.slave_elements[face_id] = std::make_shared<CONTACT::Element>(face_id, owner, face.shape,
        static_cast<int>(face.node_ids.size()), face.node_ids.data(), true);
  }
  fixed_boundary_->fill_complete(
      {.assign_degrees_of_freedom = true, .init_elements = false, .do_boundary_conditions = false});
  const int max_mesh_movement_dof = dof_row_map.max_all_gid();
  FOUR_C_ASSERT_ALWAYS(fixed_boundary_->dof_row_map()->num_global_elements() == 0 ||
                           fixed_boundary_->dof_row_map()->min_all_gid() > max_mesh_movement_dof,
      "The dofs of the fixed boundary have to follow the dofs of the mesh movement.");

  // one mortar coupling per coupled patch, in the same order on all processors
  const Teuchos::ParameterList parameters = sliding_parameters(problem_);
  for (int patch : coupled_patches)
  {
    PatchInterface& patch_interface = patch_interfaces[patch];

    auto coupling = std::make_unique<Adapter::CouplingNonLinMortar>(
        problem_, problem_.n_dim(), parameters, parameters, problem_.spatial_approximation_type());
    coupling->setup_from_nodes_and_elements(fixed_boundary_, discretization_,
        std::vector<int>(dim, 1), std::move(patch_interface.master_nodes),
        std::move(patch_interface.master_elements), std::move(patch_interface.slave_nodes),
        std::move(patch_interface.slave_elements), parameters);

    // mortar symmetry conditions (the interface may be distributed differently)
    Core::LinAlg::Vector<double> symmetry_dofs_col(*coupling->interface()->source_col_dofs());
    Core::LinAlg::export_to(symmetry_dofs, symmetry_dofs_col);
    const Core::FE::Discretization& interface_discretization = coupling->interface()->discret();
    for (int lid = 0; lid < interface_discretization.num_my_col_nodes(); ++lid)
    {
      auto* node = dynamic_cast<CONTACT::Node*>(interface_discretization.l_col_node(lid));
      if (!node->is_source()) continue;
      for (int d = 0; d < dim; ++d)
      {
        node->dbc_dofs()[d] =
            symmetry_dofs_col
                .local_values_as_span()[symmetry_dofs_col.get_map().lid(node->dofs()[d])] == 1.0;
      }
    }
    couplings_.push_back(std::move(coupling));
  }

  state_map_ = Core::LinAlg::merge_map(dof_row_map, *fixed_boundary_->dof_row_map(), false);
}

void Solid::MeshRegularization::BoundarySliding::condense(Core::LinAlg::SparseMatrix& matrix,
    Core::LinAlg::Vector<double>& residual, const Core::LinAlg::Vector<double>& displacement)
{
  const Core::LinAlg::Map& dof_row_map = *discretization_->dof_row_map();
  const int max_mesh_movement_dof = dof_row_map.max_all_gid();
  std::optional<Teuchos::TimeMonitor> phase;
  phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: sliding mortar"));

  // multipliers D z = -r_s balance the forces of the potential (exact at the solution); fixed
  // directions are included, as -T r_s contains their reactions where a tangent tilts into them
  auto displacement_state = std::make_shared<Core::LinAlg::Vector<double>>(*state_map_, true);
  auto multiplier_state = std::make_shared<Core::LinAlg::Vector<double>>(*state_map_, true);
  Core::LinAlg::assemble_my_vector(0.0, *displacement_state, 1.0, displacement);
  Core::LinAlg::assemble_my_vector(0.0, *multiplier_state, -1.0, residual);

  Core::LinAlg::SparseMatrix gap_linearization(dof_row_map, 81, true, true);
  Core::LinAlg::SparseMatrix tangents(dof_row_map, 3, true, true);
  Core::LinAlg::SparseMatrix tangent_linearization(dof_row_map, 81, true, true);
  Core::LinAlg::Vector<double> weights(dof_row_map, true);
  Core::LinAlg::Vector<double> gap(dof_row_map, true);
  // a slave face lies within the largest slave node movement from the faces it overlaps (large
  // when sliding along curved boundaries), so the search boxes are enlarged by it
  double largest_movement = 0.0;
  for (const auto& [node_id, face_ids] : node_faces_)
  {
    const std::vector<int> dofs = discretization_->dof(0, discretization_->g_node(node_id));
    double squared = 0.0;
    for (const int dof : dofs)
    {
      const double u = displacement.local_values_as_span()[dof_row_map.lid(dof)];
      squared += u * u;
    }
    largest_movement = std::max(largest_movement, std::sqrt(squared));
  }
  largest_movement = Core::Communication::max_all(largest_movement, discretization_->get_comm());

  bool uncovered = false;
  for (const auto& coupling : couplings_)
  {
    coupling->interface()->set_search_margin(largest_movement);
    coupling->evaluate_sliding("displacement", displacement_state, multiplier_state);
    add_mesh_movement_columns(*coupling->n_matrix(), gap_linearization, max_mesh_movement_dof);
    add_mesh_movement_columns(*coupling->t_matrix(), tangents, max_mesh_movement_dof);
    add_mesh_movement_columns(*coupling->h_matrix(), tangent_linearization, max_mesh_movement_dof);

    const Core::LinAlg::SparseMatrix& d = *coupling->get_mortar_matrix_d();
    Core::LinAlg::Vector<double> d_diagonal(d.row_map(), true);
    d.extract_diagonal_copy(d_diagonal);
    for (int lid = 0; lid < d_diagonal.local_length(); ++lid)
    {
      // fixed dofs need no constraint, e.g., at a corner
      if (d_diagonal.local_values_as_span()[lid] > 0.0 ||
          fixed_dofs_->lid(d_diagonal.get_map().gid(lid)) >= 0)
        continue;
      uncovered = true;
    }
    Core::LinAlg::assemble_my_vector(1.0, weights, 1.0, d_diagonal);
    Core::LinAlg::assemble_my_vector(1.0, gap, 1.0, *coupling->gap());
  }
  // an uncovered slave face is inadmissible: a NaN residual makes Newton halve the step
  if (Core::Communication::sum_all(uncovered ? 1 : 0, discretization_->get_comm()) > 0)
  {
    residual.put_scalar(std::numeric_limits<double>::quiet_NaN());
    return;
  }
  phase.emplace(*Teuchos::TimeMonitor::getNewTimer("Mesh regularization: sliding condensation"));
  gap_linearization.complete();
  tangents.complete();
  tangent_linearization.complete();

  // slave rows: -T (r_s + K_s du) + H du + N du + g = 0 (see header)
  Core::LinAlg::SparseMatrix row_operator(dof_row_map, 3, true, true);
  for (int lid = 0; lid < dof_row_map.num_my_elements(); ++lid)
    if (weights.local_values_as_span()[lid] == 0.0)
      row_operator.assemble(1.0, dof_row_map.gid(lid), dof_row_map.gid(lid));
  row_operator.add(tangents, false, -1.0, 1.0);
  row_operator.complete();

  std::unique_ptr<Core::LinAlg::SparseMatrix> condensed =
      Core::LinAlg::matrix_multiply(row_operator, false, matrix, false, false, false, true);
  Core::LinAlg::SparseMatrix system(dof_row_map, 81, true, true);
  system.add(*condensed, false, 1.0, 0.0);
  system.add(tangent_linearization, false, 1.0, 1.0);
  system.add(gap_linearization, false, 1.0, 1.0);
  system.complete();
  system.apply_dirichlet(*fixed_dofs_, true);
  matrix.assign(Core::LinAlg::DataAccess::Copy, system);

  Core::LinAlg::Vector<double> condensed_residual(dof_row_map, true);
  row_operator.multiply(false, residual, condensed_residual);
  // the weighted gaps vanish initially: the fixed boundary is the initial slave boundary
  condensed_residual.update(1.0, gap, 1.0);
  Core::LinAlg::apply_dirichlet_to_system(condensed_residual, displacement, *fixed_dofs_);
  residual = condensed_residual;
}

FOUR_C_NAMESPACE_CLOSE
