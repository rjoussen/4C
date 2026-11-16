// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_SOLID_ELE_CALC_LIB_PLANE_HPP
#define FOUR_C_SOLID_ELE_CALC_LIB_PLANE_HPP

#include "4C_config.hpp"

#include "4C_fem_general_cell_type.hpp"
#include "4C_solid_ele_calc_lib.hpp"

#include <Teuchos_ParameterList.hpp>

FOUR_C_NAMESPACE_OPEN

namespace Discret::Elements
{
  //! the in-plane part of a 3D tensor
  inline Core::LinAlg::Tensor<double, 2, 2> extract_2d_part(
      const Core::LinAlg::Tensor<double, 3, 3>& tensor_3d)
  {
    return Core::LinAlg::Tensor<double, 2, 2>{
        {{tensor_3d(0, 0), tensor_3d(0, 1)}, {tensor_3d(1, 0), tensor_3d(1, 1)}}};
  }

  //! the in-plane part of a 3D tensor
  inline Core::LinAlg::SymmetricTensor<double, 2, 2> extract_2d_part(
      const Core::LinAlg::SymmetricTensor<double, 3, 3>& tensor_3d)
  {
    return Core::LinAlg::assume_symmetry(Core::LinAlg::Tensor<double, 2, 2>{
        {{tensor_3d(0, 0), tensor_3d(0, 1)}, {tensor_3d(1, 0), tensor_3d(1, 1)}}});
  }

  //! the in-plane part of a 3D tensor
  inline Core::LinAlg::SymmetricTensor<double, 2, 2, 2, 2> extract_2d_part(
      const Core::LinAlg::SymmetricTensor<double, 3, 3, 3, 3>& tensor_3d)
  {
    Core::LinAlg::SymmetricTensor<double, 2, 2, 2, 2> result{};

    for (int i = 0; i < 2; ++i)
      for (int j = i; j < 2; ++j)
        for (int k = 0; k < 2; ++k)
          for (int l = k; l < 2; ++l) result(i, j, k, l) = tensor_3d(i, j, k, l);

    return result;
  }

  //! a 3D tensor with the in-plane part of a 2D tensor and the given out-of-plane diagonal value
  inline Core::LinAlg::Tensor<double, 3, 3> make_3d_tensor(
      const Core::LinAlg::Tensor<double, 2, 2>& tensor_2d, double diagonal_value = 0.0)
  {
    return Core::LinAlg::Tensor<double, 3, 3>{{
        {tensor_2d(0, 0), tensor_2d(0, 1), 0},
        {tensor_2d(1, 0), tensor_2d(1, 1), 0},
        {0, 0, diagonal_value},
    }};
  }

  //! a 3D tensor with the in-plane part of a 2D tensor and the given out-of-plane diagonal value
  inline Core::LinAlg::SymmetricTensor<double, 3, 3> make_3d_tensor(
      const Core::LinAlg::SymmetricTensor<double, 2, 2>& tensor_2d, double diagonal_value = 0.0)
  {
    return Core::LinAlg::assume_symmetry(Core::LinAlg::Tensor<double, 3, 3>{{
        {tensor_2d(0, 0), tensor_2d(0, 1), 0},
        {tensor_2d(1, 0), tensor_2d(1, 1), 0},
        {0, 0, diagonal_value},
    }});
  }

  template <Core::FE::CellType celltype>
    requires(Core::FE::dim<celltype> == 2)
  void transform_to_3d(Mat::So3Material& material,
      const ElementProperties<celltype>& element_properties,
      const Core::LinAlg::Tensor<double, 2, 2>& defgrd,
      const Core::LinAlg::SymmetricTensor<double, 2, 2>& gl_strain, Teuchos::ParameterList& params,
      const Mat::EvaluationContext<2>& context, int gp, int eleGID,
      const std::function<void(const Core::LinAlg::Tensor<double, 3, 3>&,
          const Core::LinAlg::SymmetricTensor<double, 3, 3>&, const Mat::EvaluationContext<3>&)>&
          funct);

  template <Core::FE::CellType celltype>
    requires(Core::FE::dim<celltype> == 2)
  Stress<celltype> evaluate_material_stress(Mat::So3Material& material,
      const ElementProperties<celltype>& element_properties,
      const Core::LinAlg::Tensor<double, 2, 2>& defgrd,
      const Core::LinAlg::SymmetricTensor<double, 2, 2>& gl_strain, Teuchos::ParameterList& params,
      const Mat::EvaluationContext<2>& context, const int gp, const int eleGID);

  template <Core::FE::CellType celltype>
    requires(Core::FE::dim<celltype> == 2)
  void update_material(Mat::So3Material& material,
      const ElementProperties<celltype>& element_properties,
      const Core::LinAlg::Tensor<double, 2, 2>& defgrd, Teuchos::ParameterList& params,
      const Mat::EvaluationContext<2>& context, const int gp, const int eleGID);

  template <Core::FE::CellType celltype>
    requires(Core::FE::dim<celltype> == 2)
  [[nodiscard]] double evaluate_material_strain_energy(Mat::So3Material& material,
      const ElementProperties<celltype>& element_properties,
      const Core::LinAlg::SymmetricTensor<double, 2, 2>& gl_strain, Teuchos::ParameterList& params,
      const Mat::EvaluationContext<2>& context, const int gp, const int eleGID);

}  // namespace Discret::Elements

FOUR_C_NAMESPACE_CLOSE

#endif