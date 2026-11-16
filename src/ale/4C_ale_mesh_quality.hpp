// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_ALE_MESH_QUALITY_HPP
#define FOUR_C_ALE_MESH_QUALITY_HPP

#include "4C_config.hpp"

#include "4C_fem_general_cell_type.hpp"
#include "4C_fem_geometry_mesh_quality.hpp"
#include "4C_io_input_spec.hpp"
#include "4C_io_input_spec_storage.hpp"
#include "4C_linalg_serialdensematrix.hpp"
#include "4C_linalg_serialdensevector.hpp"

#include <Teuchos_ParameterList.hpp>

#include <span>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Elements
{
  class Element;
}

namespace Core::FE
{
  class Discretization;
}

namespace ALE
{
  //! parameters of the mesh quality potential
  struct MeshQualityParameters
  {
    //! weight of the size term relative to the shape term
    double size_weight = 1.0;

    //! whether the size term penalizes only elements that are larger than their target
    bool size_growth_only = false;

    //! weight of the limiting term relative to the shape term
    double limiting_weight = 0.0;

    //! parameters of the local metric
    [[nodiscard]] Core::Geo::MeshQuality::Parameters metric() const
    {
      return {.size_weight = size_weight, .size_growth_only = size_growth_only};
    }
  };

  /*!
   * @brief Input group MESH QUALITY (ALE DYNAMIC and mesh regularization of solids)
   *
   * @param store Store function; without one, the parameters are stored under the group name
   * @return Input spec of the group
   */
  Core::IO::InputSpec mesh_quality_spec(
      Core::IO::InputSpecBuilders::StoreFunction<MeshQualityParameters> store = {});

  //! name of the parameters of the mesh quality potential in the parameters of the elements
  inline constexpr const char* mesh_quality_parameters_name = "mesh quality parameters";

  /*!
   * @brief Evaluate the mesh quality potential of an element relative to a target configuration
   *
   * The potential is the nodal mean of Core::Geo::MeshQuality::metric() of A W^-1 (the
   * target-matrix objective, eq. (2.3) of Dobrev et al.) plus a limiting term, the nodal mean of |U
   * W^-1 u|^2 with the nodal displacement u, the target matrix W and the Jacobian U of the
   * unit-edge element of the cell type, i.e., (|u| / h)^2 for such an element of size h. Like the
   * restricted node movement of Dobrev et al. (SIAM J. Sci. Comput. 41, 2019, Sec. 4.3.1), but
   * independent of units and mesh size. It makes the optimum unique where the metrics are
   * indifferent (sliding along flat boundaries, shrinking with growth only) by selecting the mesh
   * closest to the reference configuration.
   *
   * @param celltype Cell type (see Core::Geo::MeshQuality::CellTypes)
   * @param reference_coordinates Nodal coordinates of the reference configuration (d per node)
   * @param displacements Nodal displacements of the mesh movement
   * @param parameters Parameters of the potential
   * @param residual Gradient of the potential with respect to the displacements
   * @param stiffness Hessian of the potential with respect to the displacements
   * @param target_coordinates Nodal coordinates of the target configuration
   * @return The potential; infinity (infinite residual, zero stiffness) if inverted at a node
   */
  double evaluate_mesh_quality_potential(Core::FE::CellType celltype,
      std::span<const double> reference_coordinates, std::span<const double> displacements,
      const MeshQualityParameters& parameters, Core::LinAlg::SerialDenseVector& residual,
      Core::LinAlg::SerialDenseMatrix& stiffness, std::span<const double> target_coordinates);

  /*!
   * @brief Evaluate the mesh quality potential of an element with the state "dispnp"
   *
   * The target is the state "mesh quality target" (a displacement from the reference
   * configuration) if given, otherwise the reference configuration.
   *
   * @param element Element of the dimension of the problem
   * @param discretization Discretization with the states
   * @param lm Location vector of the element
   * @param params Contains the MeshQualityParameters as mesh_quality_parameters_name
   * @param residual Gradient of the potential with respect to the displacements
   * @param stiffness Hessian of the potential with respect to the displacements
   */
  void evaluate_mesh_quality_potential(const Core::Elements::Element& element,
      const Core::FE::Discretization& discretization, const std::vector<int>& lm,
      const Teuchos::ParameterList& params, Core::LinAlg::SerialDenseVector& residual,
      Core::LinAlg::SerialDenseMatrix& stiffness);
}  // namespace ALE

FOUR_C_NAMESPACE_CLOSE

#endif
