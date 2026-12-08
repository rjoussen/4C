// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_MAT_TRAIT_PLASTIC_HPP
#define FOUR_C_MAT_TRAIT_PLASTIC_HPP

#include "4C_config.hpp"

FOUR_C_NAMESPACE_OPEN

namespace Mat::Trait
{
  /*!
   * @brief Interface of plastic materials to the quantities of their plastic flow, e.g., to drive
   * damage
   *
   * All quantities are the ones of the last evaluation at a Gauss point and are only valid until
   * the next update. The stresses are the ones of the yield function, i.e., of the Mandel stress
   * (or of the Kirchhoff stress, which has the same invariants for isotropic elasticity).
   */
  class Plastic
  {
   public:
    virtual ~Plastic() = default;

    //! Return the equivalent plastic strain at Gauss point @p gp
    [[nodiscard]] virtual double equivalent_plastic_strain(int gp) const = 0;

    //! Return the equivalent stress of the yield function at Gauss point @p gp
    [[nodiscard]] virtual double equivalent_stress(int gp) const = 0;

    //! Return the mean stress, i.e., a third of the trace of the Mandel stress, at Gauss point
    //! @p gp
    [[nodiscard]] virtual double mean_stress(int gp) const = 0;
  };
}  // namespace Mat::Trait

FOUR_C_NAMESPACE_CLOSE

#endif
