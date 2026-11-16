// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_SOLID_ELE_CALC_LIB_REFERENCE_CORRECTION_HPP
#define FOUR_C_SOLID_ELE_CALC_LIB_REFERENCE_CORRECTION_HPP

#include "4C_config.hpp"

#include "4C_linalg_symmetric_tensor.hpp"
#include "4C_linalg_tensor.hpp"
#include "4C_linalg_tensor_symmetric_einstein.hpp"
#include "4C_mat_history_transfer_interpolator.hpp"
#include "4C_solid_ele_calc_lib.hpp"
#include "4C_solid_ele_calc_lib_plane.hpp"

#include <vector>

FOUR_C_NAMESPACE_OPEN

/*!
 * @name Correction of the reference configuration of an element
 *
 * If nodes move without following the material (mesh regularization), a correction F_0 at each
 * Gauss point maps the material reference configuration to the element's: the material is
 * evaluated with F = F_e F_0, the element integrates over its own reference configuration.
 */
//@{
namespace Discret::Elements
{
  //! Values transferred to a Gauss point: the material deformation gradient, then the history
  //! (see Mat::So3Material::gather_history_for_transfer())
  using TransferredGaussPointValues = std::vector<Mat::HistoryTransfer::Value>;

  /*!
   * @brief Transform the material stress response to the reference configuration of the element
   *
   * S_e = F_0 S F_0^T / det F_0, (C_e)_ijkl = (F_0)_ia (F_0)_jb (F_0)_kc (F_0)_ld C_abcd / det F_0:
   * the derivative of the energy per element reference volume w.r.t. the element strain.
   *
   * @param stress PK2 stress and linearization of the material, transformed in place
   * @param correction Correction F_0
   */
  template <Core::FE::CellType celltype>
  void transform_stress_to_element_reference(Stress<celltype>& stress,
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>&
          correction)
  {
    const auto& F_0 = correction;
    const double scale = 1.0 / Core::LinAlg::det(F_0);
    stress.pk2_ =
        Core::LinAlg::assume_symmetry(scale * F_0 * stress.pk2_ * Core::LinAlg::transpose(F_0));
    stress.cmat_ = scale * Core::LinAlg::einsum_sym<"ia", "jb", "kc", "ld", "abcd">(
                               F_0, F_0, F_0, F_0, stress.cmat_);
  }

  //! deformation gradient and Green-Lagrange strain of the material
  template <Core::FE::CellType celltype>
  struct MaterialKinematics
  {
    Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
        deformation_gradient;
    Core::LinAlg::SymmetricTensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
        gl_strain;
  };

  /*!
   * @brief Kinematics of the material from the ones of the element
   *
   * @param deformation_gradient Deformation gradient F_e of the element
   * @param gl_strain Green-Lagrange strain of the element
   * @param correction Correction F_0, or nullptr if not corrected
   * @return F = F_e F_0 and its Green-Lagrange strain
   */
  template <Core::FE::CellType celltype>
  MaterialKinematics<celltype> material_kinematics(
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>&
          deformation_gradient,
      const Core::LinAlg::SymmetricTensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>&
          gl_strain,
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>*
          correction)
  {
    if (correction == nullptr) return {deformation_gradient, gl_strain};
    const auto material_deformation_gradient = deformation_gradient * *correction;
    return {material_deformation_gradient,
        evaluate_green_lagrange_strain(
            Core::LinAlg::assume_symmetry(Core::LinAlg::transpose(material_deformation_gradient) *
                                          material_deformation_gradient))};
  }

  //! ratio of the reference volume of the material to the one of the element
  template <Core::FE::CellType celltype>
  double material_volume_fraction(
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>*
          correction)
  {
    return correction == nullptr ? 1.0 : 1.0 / Core::LinAlg::det(*correction);
  }

  /*!
   * @brief Evaluate the material with the corrected kinematics
   *
   * @param correction Correction F_0, or nullptr if not corrected; other parameters as in
   * evaluate_material_stress()
   * @return Stress response w.r.t. the element strain in its reference configuration
   */
  template <Core::FE::CellType celltype>
  Stress<celltype> evaluate_material_stress_for_element(Mat::So3Material& material,
      const ElementProperties<celltype>& element_properties,
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>&
          deformation_gradient,
      const Core::LinAlg::SymmetricTensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>&
          gl_strain,
      Teuchos::ParameterList& params,
      const Mat::EvaluationContext<Core::FE::dim<celltype>>& context, const int gp,
      const int ele_id,
      const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>*
          correction)
  {
    const MaterialKinematics<celltype> kinematics =
        material_kinematics<celltype>(deformation_gradient, gl_strain, correction);
    Stress<celltype> stress = evaluate_material_stress<celltype>(material, element_properties,
        kinematics.deformation_gradient, kinematics.gl_strain, params, context, gp, ele_id);
    if (correction != nullptr) transform_stress_to_element_reference(stress, *correction);
    return stress;
  }

}  // namespace Discret::Elements
//@}

FOUR_C_NAMESPACE_CLOSE

#endif
