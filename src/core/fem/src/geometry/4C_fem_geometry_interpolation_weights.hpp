// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_FEM_GEOMETRY_INTERPOLATION_WEIGHTS_HPP
#define FOUR_C_FEM_GEOMETRY_INTERPOLATION_WEIGHTS_HPP

#include "4C_config.hpp"

#include "4C_linalg_fixedsizematrix.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Geometry
{
  //! weight of a point in an interpolation
  struct PointWeight
  {
    int point;
    double weight;
  };

  /*!
   * @brief Index of the point closest to the target
   *
   * @param points Points, at least one
   * @param target Target point
   * @return Index of the closest point (the first one if several are equally close)
   */
  template <unsigned dim>
  std::size_t closest_point(std::span<const Core::LinAlg::Matrix<dim, 1>> points,
      const Core::LinAlg::Matrix<dim, 1>& target);

  /*!
   * @brief Piecewise linear interpolation in the Delaunay triangulation of points
   *
   * The weights are the barycentric coordinates in the simplex containing the target: the
   * interpolation passes through the data and stays within the range of the simplex. Outside of
   * the convex hull, the closest point on the hull is used.
   */
  template <unsigned dim>
  class DelaunayInterpolation
  {
   public:
    /*!
     * @brief Triangulate the points
     *
     * @param points Points to interpolate between
     */
    explicit DelaunayInterpolation(std::vector<Core::LinAlg::Matrix<dim, 1>> points);

    /*!
     * @brief Interpolation weights of the points at a target
     *
     * @param target Target point
     * @return Weights of the points of the containing simplex (or of the closest facet on the hull,
     * or of the closest point without a hull), summing up to one and sorted by point index
     */
    [[nodiscard]] std::vector<PointWeight> weights(
        const Core::LinAlg::Matrix<dim, 1>& target) const;

   private:
    //! Delaunay simplex with the inverse of the matrix of its edges
    struct Simplex
    {
      std::array<int, dim + 1> points;
      Core::LinAlg::Matrix<dim, dim> inverse_edges;
    };

    /*!
     * @brief Barycentric coordinates of the target in the simplex that contains it
     *
     * @param target Target point
     * @return Weights of the simplex points, empty outside of the hull
     */
    [[nodiscard]] std::vector<PointWeight> barycentric_weights(
        const Core::LinAlg::Matrix<dim, 1>& target) const;

    /*!
     * @brief Barycentric coordinates of the closest point on the convex hull
     *
     * @param target Target point outside of the hull
     * @return Weights of the points of the closest facet
     */
    [[nodiscard]] std::vector<PointWeight> hull_projection_weights(
        const Core::LinAlg::Matrix<dim, 1>& target) const;

    std::vector<Core::LinAlg::Matrix<dim, 1>> points_;
    //! triangulation without flat simplices
    std::vector<Simplex> simplices_;
    //! facets on the convex hull, with sorted point indices
    std::vector<std::array<int, dim>> hull_facets_;
  };
}  // namespace Core::Geometry

FOUR_C_NAMESPACE_CLOSE

#endif
