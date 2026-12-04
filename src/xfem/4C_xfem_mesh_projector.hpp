// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_XFEM_MESH_PROJECTOR_HPP
#define FOUR_C_XFEM_MESH_PROJECTOR_HPP

#include "4C_config.hpp"

#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_linalg_vector.hpp"

#include <map>
#include <memory>
#include <set>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::FE
{
  class Discretization;
}  // namespace Core::FE

namespace XFEM
{
  class MeshProjector
  {
   public:
    //! ctor
    MeshProjector(std::shared_ptr<const Core::FE::Discretization> sourcedis,
        std::shared_ptr<const Core::FE::Discretization> targetdis,
        std::shared_ptr<const Core::LinAlg::Vector<double>> sourcedisp = nullptr);

    //! set current displacements of source discretization
    void set_source_position_vector(
        std::shared_ptr<const Core::LinAlg::Vector<double>> sourcedisp = nullptr);

    //! set state vectors - mandatory for interpolation
    void set_source_state_vectors(
        std::vector<std::shared_ptr<const Core::LinAlg::Vector<double>>> source_statevecs)
    {
      source_statevecs_ = source_statevecs;
    }

    //! main projection routine (pass a map of the target node ids)
    void project(std::map<int, std::set<int>>&
                     projection_nodeToDof,  //< node-to-dof map of target nodes demanding projection
        std::vector<std::shared_ptr<Core::LinAlg::Vector<double>>>
            target_statevecs,  //< state vectors of target discretization
        std::shared_ptr<const Core::LinAlg::Vector<double>> targetdisp = nullptr);

    //! projection routine for projection for all nodes of the target discretization
    void project_in_full_target_discretization(
        std::vector<std::shared_ptr<Core::LinAlg::Vector<double>>> target_statevecs,
        std::shared_ptr<const Core::LinAlg::Vector<double>> targetdisp = nullptr);

   private:
    std::shared_ptr<const Core::FE::Discretization> sourcedis_;
    std::shared_ptr<const Core::FE::Discretization> targetdis_;

    //! map of source node to coordinates (including possible displacements)
    std::map<int, Core::LinAlg::Matrix<3, 1>> src_nodepositions_n_;

    //! state vectors from projection source
    std::vector<std::shared_ptr<const Core::LinAlg::Vector<double>>> source_statevecs_;
  };
}  // namespace XFEM


FOUR_C_NAMESPACE_CLOSE

#endif
