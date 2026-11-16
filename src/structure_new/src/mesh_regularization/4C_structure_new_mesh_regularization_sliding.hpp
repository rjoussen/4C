// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_SLIDING_HPP
#define FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_SLIDING_HPP

#include "4C_config.hpp"

#include "4C_fem_general_cell_type.hpp"
#include "4C_linalg_vector.hpp"

#include <array>
#include <map>
#include <memory>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Adapter
{
  class CouplingNonLinMortar;
}

namespace Core::FE
{
  class Discretization;
}

namespace Core::LinAlg
{
  class Map;
  class SparseMatrix;
}  // namespace Core::LinAlg

namespace Global
{
  class Problem;
}

namespace Solid::MeshRegularization
{
  /*!
   * @brief Sliding of boundary nodes along the boundary during the mesh movement
   *
   * The solid boundary faces of the mesh movement are grouped into smooth patches (normals within
   * the feature angle) in the initial configuration. Before each mesh movement, they are copied
   * into a fixed discretization, and the nodes of each patch slide on its copy via a mortar
   * coupling with condensed dual multipliers. Patches whose normal directions are fixed at all
   * nodes (e.g., symmetry planes) are not coupled; nodes on several coupled patches (feature edges
   * and corners) are fixed; other fixed directions are removed from the normals.
   */
  class BoundarySliding
  {
   public:
    /*!
     * @brief Detect the boundary faces and their patches in the initial configuration (collective)
     *
     * @param problem Problem with the parameters of the mortar coupling
     * @param structure Solid, whose column elements contain all elements adjacent to row nodes
     * @param discretization Discretization of the mesh movement, a part of @p structure
     * @param feature_angle Angle in degrees above which adjacent faces belong to different patches
     */
    BoundarySliding(Global::Problem& problem, const Core::FE::Discretization& structure,
        std::shared_ptr<Core::FE::Discretization> discretization, double feature_angle);

    ~BoundarySliding();

    /*!
     * @brief Set up the mortar couplings in the current reference configuration (collective)
     *
     * @param dirichlet_dofs Fixed dofs of the mesh movement
     */
    void setup(const Core::LinAlg::Map& dirichlet_dofs);

    /*!
     * @brief Add the sliding constraints to the linearized mesh movement (collective)
     *
     * The multipliers z = -D^{-1} (r_s + K_s du) are condensed: the slave rows become the
     * tangential equilibrium -T (r_s + K_s du) + H du = 0 and the weighted normal gap N du + g = 0,
     * with H the linearization of T contracted with D z = -r_s. Fixed dofs get unit rows. If a
     * slave face does not overlap the fixed boundary, the residual is NaN (inadmissible
     * displacement).
     *
     * @param[in,out] matrix Tangent of the mesh quality potential, replaced by the condensed one
     * @param[in,out] residual Residual of the potential, replaced by the condensed one
     * @param displacement Current movement of the mesh
     */
    void condense(Core::LinAlg::SparseMatrix& matrix, Core::LinAlg::Vector<double>& residual,
        const Core::LinAlg::Vector<double>& displacement);

    //! The patches of the boundary faces at a row node (sorted global ids)
    [[nodiscard]] std::vector<int> patches(int node_id) const;

   private:
    struct Face
    {
      std::vector<int> node_ids;
      Core::FE::CellType shape;
      //! patch of the face: the smallest id of its faces
      int patch = -1;
    };

    //! unit normal of a face in the current reference configuration
    [[nodiscard]] std::array<double, 3> normal(const Face& face) const;

    //! group adjacent faces with normals within the feature angle into patches
    void group_into_patches();

    Global::Problem& problem_;

    std::shared_ptr<Core::FE::Discretization> discretization_;

    //! boundary faces with a row node (by global id)
    std::map<int, Face> faces_;

    double feature_angle_cosine_;

    //! boundary faces adjacent to each row node (by node id)
    std::map<int, std::vector<int>> node_faces_;

    //! copies of the coupled faces in the current reference configuration, with offset ids
    std::shared_ptr<Core::FE::Discretization> fixed_boundary_;

    //! mortar coupling of each coupled patch
    std::vector<std::unique_ptr<Adapter::CouplingNonLinMortar>> couplings_;

    //! dofs of the mesh movement and the fixed boundary (mortar states)
    std::shared_ptr<Core::LinAlg::Map> state_map_;

    //! fixed dofs of the mesh movement: Dirichlet dofs and nodes on feature edges and corners
    std::shared_ptr<Core::LinAlg::Map> fixed_dofs_;
  };

}  // namespace Solid::MeshRegularization

FOUR_C_NAMESPACE_CLOSE

#endif
