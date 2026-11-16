// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_TRANSFER_HPP
#define FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_TRANSFER_HPP

#include "4C_config.hpp"

#include "4C_linalg_vector.hpp"
#include "4C_mat_history_transfer_interpolator.hpp"

#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::FE
{
  class Discretization;
}

namespace Core::Elements
{
  class Element;
}

namespace Solid::MeshRegularization
{
  /*!
   * @brief Interpolate nodal fields at the moved node positions
   *
   * The reference positions stay the initial ones, so moving the nodes by m in the current
   * configuration only changes the displacement u to u + m, which the caller does. Nodal fields
   * are interpolated with the shape functions of the old element containing the new position.
   *
   * @param discretization Solid discretization
   * @param displacement Displacement u before the movement (dof row map)
   * @param movement Movement m of the nodes in the current configuration (dof row map)
   * @param nodal_fields Nodal fields (e.g., velocities, dof row map) that are transferred
   */
  void transfer_nodal_fields(const Core::FE::Discretization& discretization,
      const Core::LinAlg::Vector<double>& displacement,
      const Core::LinAlg::Vector<double>& movement,
      const std::vector<Core::LinAlg::Vector<double>*>& nodal_fields);

  /*!
   * @brief Transfer the state at the Gauss points of moved elements to the moved mesh
   *
   * Moved elements correct their reference configuration at the Gauss points (see
   * Discret::Elements::material_kinematics()). Material deformation gradient and history are
   * interpolated (see Mat::HistoryTransfer::Interpolator) from the old element containing the new
   * Gauss point and its node neighbors of the same material. Elements without moved nodes keep
   * their state exactly.
   *
   * @param discretization Solid discretization
   * @param displacement Displacement u before the movement (dof row map)
   * @param movement Movement m of the nodes in the current configuration (dof row map)
   * @param history_transfer Interpolation parameters, distances in units of the element size
   */
  void transfer_gauss_point_states(Core::FE::Discretization& discretization,
      const Core::LinAlg::Vector<double>& displacement,
      const Core::LinAlg::Vector<double>& movement,
      const Mat::HistoryTransfer::Parameters& history_transfer);

  //! id of the material of an element, whose state is only transferred between equal materials
  int material_id(const Core::Elements::Element& element);
}  // namespace Solid::MeshRegularization

FOUR_C_NAMESPACE_CLOSE

#endif
