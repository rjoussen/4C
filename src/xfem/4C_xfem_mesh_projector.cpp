// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_xfem_mesh_projector.hpp"

#include "4C_fem_discretization.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_fem_geometry_evaluate_at_points.hpp"
#include "4C_io_pstream.hpp"
#include "4C_xfem_discretization.hpp"

FOUR_C_NAMESPACE_OPEN

XFEM::MeshProjector::MeshProjector(std::shared_ptr<const Core::FE::Discretization> sourcedis,
    std::shared_ptr<const Core::FE::Discretization> targetdis,
    std::shared_ptr<const Core::LinAlg::Vector<double>> sourcedisp)
    : sourcedis_(sourcedis), targetdis_(targetdis)
{
  set_source_position_vector(sourcedisp);
}

void XFEM::MeshProjector::set_source_position_vector(
    std::shared_ptr<const Core::LinAlg::Vector<double>> sourcedisp)
{
  src_nodepositions_n_.clear();
  // set position of source nodes
  // we run over the col nodes, as we need the full src_nodepositions
  // for all nodes of an element on each proc
  for (int lid = 0; lid < sourcedis_->num_my_col_nodes(); ++lid)
  {
    const Core::Nodes::Node* node = sourcedis_->l_col_node(lid);
    std::vector<int> src_dofs(4);
    std::vector<double> mydisp(3, 0.0);

    if (sourcedisp != nullptr)
    {
      // get the current displacement
      sourcedis_->dof(node, 0, src_dofs);
      mydisp = Core::FE::extract_values(*sourcedisp, src_dofs);
    }

    for (int d = 0; d < 3; ++d) src_nodepositions_n_[node->id()](d) = node->x()[d] + mydisp.at(d);
  }
}

void XFEM::MeshProjector::project(std::map<int, std::set<int>>& projection_nodeToDof,
    std::vector<std::shared_ptr<Core::LinAlg::Vector<double>>> target_statevecs,
    std::shared_ptr<const Core::LinAlg::Vector<double>> targetdisp)
{
  // TEUCHOS_FUNC_TIME_MONITOR( "XFEM::MeshProjector::Project" );

  // size of a fluid dofset
  const unsigned numdofperset = 4;

  // target nodes at their current positions
  std::vector<int> node_ids;
  std::vector<Core::Geo::PointToEvaluate<>> points;
  points.reserve(projection_nodeToDof.size());
  for (const auto& [node_id, dofsets] : projection_nodeToDof)
  {
    const Core::Nodes::Node* node = targetdis_->g_node(node_id);

    std::vector<int> tar_dofs(4);
    std::vector<double> mydisp(4, 0.0);
    if (targetdisp != nullptr)
    {
      // get the current displacement
      targetdis_->dof(node, 0, tar_dofs);
      mydisp = Core::FE::extract_values(*targetdisp, tar_dofs);
    }

    Core::LinAlg::Matrix<3, 1> position;
    for (int d = 0; d < 3; ++d) position(d) = node->x()[d] + mydisp.at(d);
    node_ids.push_back(node_id);
    points.push_back({.position = position});
  }

  std::vector<Core::LinAlg::Vector<double>> source_vectors;
  for (const auto& vector : source_statevecs_)
    if (vector != nullptr) source_vectors.push_back(*vector);

  const auto source_position = [&](const Core::Nodes::Node& node)
  { return src_nodepositions_n_.at(node.id()); };
  const auto interpolate = [&](const Core::Elements::Element& element,
                               const Core::LinAlg::Matrix<3, 1>& xi,
                               const Core::LinAlg::Matrix<3, 1>&)
  { return Core::Geo::interpolate_nodal_values(*sourcedis_, element, xi, source_vectors); };

  // values only for nodes inside of a source element
  const auto interpolated_vecs =
      Core::Geo::evaluate_at_points(*sourcedis_, points, source_position, interpolate);

  for (std::size_t ni = 0; ni < points.size(); ++ni)
  {
    const int node_id = node_ids[ni];
    const Core::Nodes::Node* node = targetdis_->g_node(node_id);

    const auto& values = interpolated_vecs[ni];
    if (!values)
    {
#ifdef FOUR_C_ENABLE_ASSERTIONS
      if (Core::Communication::my_mpi_rank(targetdis_->get_comm()) == 0)
        Core::IO::cout << "WARNING: Found no parent for node: " << node_id << Core::IO::endl;
#endif
      continue;
    }

    const std::set<int>& dofsets = projection_nodeToDof.at(node_id);
    std::size_t source_vector = 0;
    for (size_t iv = 0; iv < target_statevecs.size(); ++iv)
    {
      if (target_statevecs[iv] == nullptr) continue;

      std::vector<int> dofs;
      dofs.reserve(dofsets.size() * numdofperset);

      for (std::set<int>::const_iterator iset = dofsets.begin(); iset != dofsets.end(); ++iset)
      {
        targetdis_->dof(dofs, node, 0, *iset);

        for (unsigned isd = 0; isd < numdofperset; ++isd)
        {
          (*target_statevecs[iv]).get_values()[target_statevecs[iv]->get_map().lid(dofs[isd])] =
              (*values)[source_vector][isd];
        }
        dofs.clear();
      }
      ++source_vector;
    }
    // if projection was successful, remove the node from the projection map
    projection_nodeToDof.erase(node_id);
  }
}

void XFEM::MeshProjector::project_in_full_target_discretization(
    std::vector<std::shared_ptr<Core::LinAlg::Vector<double>>> target_statevecs,
    std::shared_ptr<const Core::LinAlg::Vector<double>> targetdisp)
{
  // this routine supports only non-XFEM discretizations!
  std::shared_ptr<const XFEM::DiscretizationXFEM> xdiscret =
      std::dynamic_pointer_cast<const XFEM::DiscretizationXFEM>(targetdis_);
  if (xdiscret != nullptr)
    FOUR_C_THROW(
        "Value projection for between different mesh deformation states does not support "
        "DiscretizationXFEM.");
  std::map<int, std::set<int>> projection_nodeToDof;
  for (int ni = 0; ni < targetdis_->num_my_row_nodes(); ++ni)
  {
    const Core::Nodes::Node* node = targetdis_->l_row_node(ni);
    // set of dofset indices
    std::set<int> dofsets;
    dofsets.insert(0);

    projection_nodeToDof[node->id()] = dofsets;
  }

  project(projection_nodeToDof, target_statevecs, targetdisp);
}

FOUR_C_NAMESPACE_CLOSE
