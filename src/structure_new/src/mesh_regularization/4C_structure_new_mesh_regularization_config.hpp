// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_CONFIG_HPP
#define FOUR_C_STRUCTURE_NEW_MESH_REGULARIZATION_CONFIG_HPP

#include "4C_config.hpp"

#include "4C_ale_mesh_quality.hpp"
#include "4C_mat_history_transfer_interpolator.hpp"

FOUR_C_NAMESPACE_OPEN

namespace Solid::MeshRegularization
{
  //! name of the conditions of the mesh regularization regions
  constexpr const char* region_condition_name = "MeshRegularization";

  //! Parameters of the mesh regularization (STRUCTURAL DYNAMIC/MESH REGULARIZATION)
  struct Config
  {
    //! regularize after every interval-th time step
    int interval = 1;
    //! first time step after which the mesh is regularized
    int start_step = 1;
    //! angle in degrees between boundary faces above which they form a feature edge
    double feature_angle = 30.0;
    //! interpolation of the material history (distances in units of the element size)
    Mat::HistoryTransfer::Method history_transfer = Mat::HistoryTransfer::Method::delaunay;
    double history_weight_decay = 10.0;
    //! Newton iterations and tolerances of the mesh movement
    int max_iterations = 30;
    double residual_tolerance = 1.0e-6;
    double increment_tolerance = 1.0e-6;
    //! linear solver of the mesh movement
    int linear_solver = -1;
    //! the potential minimized by the mesh movement
    ALE::MeshQualityParameters mesh_quality;
  };
}  // namespace Solid::MeshRegularization

FOUR_C_NAMESPACE_CLOSE

#endif
